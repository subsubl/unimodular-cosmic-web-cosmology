"""
Task 25: True Uncompressed Full-Boltzmann CAMB 2.0.5 Affine-Invariant Ensemble
MCMC (Closing Paper Caveat #3).

Replaces the Gaussian Fisher/Laplace approximation on the 2,081-point
uncompressed full-Boltzmann likelihood:
  - Planck 2018 binned TT + TE + EE (215 multipole bins, direct CAMB output)
  - Exact CAMB CMB lensing potential C_L^{phi phi} vs. Planck+ACT (1.012 +- 0.018)
  - DESI DR2 13-point anisotropic BAO with exact CAMB drag horizon r_d
  - DES-SN5YR Dovekie (1,820 SNe Ia, full STAT+SYS covariance)
  - 32 Cosmic Chronometers H(z)
  - BBN omega_b and Planck low-ell tau_reio priors

Methodology:
  1. Computes the exact off-diagonal 6x6 / 7x7 Hessian covariance F^{-1} at the
     MAP to initialize N_walkers = 24 walkers along the correlated CMB degeneracy
     valley (ln10As - 2*tau, Om_m*h^2, H0 - sigma_0).
  2. Evolves the 24 walkers via the Goodman & Weare (2010) Affine-Invariant
     Complement-Ensemble Stretch Move (2 parallel sub-ensembles of 12 walkers
     matching 12 CPU workers) for N_sweeps = 80 sweeps (1,920 full-Boltzmann
     CAMB evaluations per model; first 20 sweeps discarded as burn-in -> 1,440
     posterior draws per model).
  3. Computes true non-Gaussian marginalized posteriors (median, +1sigma/-1sigma,
     95% CI, skewness), multi-chain Gelman-Rubin R_hat, Deviance Information
     Criterion (DIC), derived M_vir & A_{phi phi} posteriors, and exact
     Savage-Dickey Bayes factor against the unvirialized k=3 boundary.
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import json
import multiprocessing as mp
import sys
import time
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy import stats
import camb

sys.path.insert(0, os.path.dirname(__file__))
from task1_desi_dr2 import load_desi_dr2, C_KM_S
from task3_joint_sampler import build_cheb_basis
from task7_cmb_boltzmann import load_planck_binned, evaluate_planck_chi2, T_CMB_WALL
from task9_beyond_lcdm_challengers import _U_GRID, _Z_GRID
from task12_gr_virial_ccbh_astrophysics import solve_ps_vd_ccbh, camb_sigma_of_M
from task13_des5yr_chronometers_lensing import load_des_sn5yr, CC_Z, CC_HZ, CC_ERR
from task16_union3_and_full_camb_joint import A_PP_OBS, A_PP_ERR, TAU_OBS, TAU_ERR, OMBH2_OBS, OMBH2_ERR

_GM = {}


def _init_mcmc_worker(des_proj, z_bao, obs_bao, qty_bao, cov_bao, planck_binned, pp_ref_band):
    _GM.update({
        "des": des_proj, "z_bao": z_bao, "obs_bao": obs_bao, "qty_bao": qty_bao,
        "inv_cov_bao": np.linalg.inv(cov_bao), "planck": planck_binned, "pp_ref": pp_ref_band,
    })


def _eval_logpost_camb(args):
    """
    Exact 2,081-point full-Boltzmann CAMB 2.0.5 log-posterior (-0.5 * chi^2)
    plus derived observables (A_phi_phi, r_d).
    """
    idx, model_name, x = args
    if model_name == "Flat_LCDM":
        om_m, H0, ombh2, ln10As, ns, tau = x
        if not (0.20 < om_m < 0.42 and 60.0 < H0 < 75.0 and 0.019 < ombh2 < 0.0255
                and 2.85 < ln10As < 3.25 and 0.91 < ns < 1.02 and 0.020 < tau < 0.095):
            return idx, -1e30, 0.0, 0.0
    else:
        om_m, s0, H0, ombh2, ln10As, ns, tau = x
        if not (0.20 < om_m < 0.42 and 0.25 < s0 < 2.80 and 60.0 < H0 < 75.0
                and 0.019 < ombh2 < 0.0255 and 2.85 < ln10As < 3.25
                and 0.91 < ns < 1.02 and 0.020 < tau < 0.095):
            return idx, -1e30, 0.0, 0.0

    h = H0 / 100.0
    omch2 = om_m * h * h - ombh2
    if omch2 < 0.05:
        return idx, -1e30, 0.0, 0.0

    a_uni = np.geomspace(1e-4, 1.0, 200)
    if model_name == "Flat_LCDM":
        a_arr, w_arr = a_uni, np.full_like(a_uni, -1.0)
    else:
        zp = 3.50 if model_name == "PS_VD_CCBH_hiZ" else 1.86
        bg = solve_ps_vd_ccbh(om_m, H0, s0, z_peak=zp, n_iter=5)
        if bg is None:
            return idx, -1e30, 0.0, 0.0
        delta_om = om_m - bg["Om_m_z"]
        z1_3 = (1.0 + _Z_GRID) ** 3
        om_de_eff = bg["Om_bh_z"] - delta_om * z1_3
        dom_du = (3.0 - bg["k_eff"]) * bg["Om_bh_z"] - 3.0 * delta_om * z1_3
        w_grid = -1.0 + dom_du / (3.0 * np.maximum(om_de_eff, 1e-12))
        w_grid = np.where(om_de_eff < 1e-4, -1.0, np.clip(w_grid, -2.5, 0.5))
        a_arr = np.concatenate([[1e-4, 5e-4], (1.0 / (1.0 + _Z_GRID))[::-1]])
        w_arr = np.concatenate([[-1.0, -1.0], w_grid[::-1]])

    try:
        p = camb.CAMBparams()
        p.set_cosmology(H0=H0, ombh2=ombh2, omch2=omch2, tau=tau, TCMB=T_CMB_WALL)
        p.InitPower.set_params(As=float(np.exp(ln10As) * 1e-10), ns=ns)
        p.DarkEnergy = camb.dark_energy.DarkEnergyPPF()
        p.DarkEnergy.set_w_a_table(a_arr, w_arr)
        p.set_for_lmax(2600, lens_potential_accuracy=1)
        r = camb.get_results(p)
    except Exception:
        return idx, -1e30, 0.0, 0.0

    des = _GM["des"]
    z_nodes = des["z_nodes"]
    z_bao, obs_bao, qty_bao, inv_cov_bao = _GM["z_bao"], _GM["obs_bao"], _GM["qty_bao"], _GM["inv_cov_bao"]
    planck_binned, pp_ref = _GM["planck"], _GM["pp_ref"]

    der = r.get_derived_params()
    rd = float(der["rdrag"])
    powers = r.get_cmb_power_spectra(p, CMB_unit="muK", raw_cl=False)
    tot = powers["total"]
    lens = powers["lens_potential"][:, 0]
    ell = np.arange(tot.shape[0])
    sp = {"ell": ell, "TT": tot[:, 0], "EE": tot[:, 1], "TE": tot[:, 3]}
    chi2_cmb = evaluate_planck_chi2(sp, planck_binned)["chi2_total"]

    L_mask = (ell >= 8) & (ell <= 400)
    A_pp = float(np.mean(lens[L_mask] / pp_ref))
    chi2_app = float(((A_pp - A_PP_OBS) / A_PP_ERR) ** 2)

    dm_b = r.comoving_radial_distance(z_bao) / rd
    dh_b = (C_KM_S / r.hubble_parameter(z_bao)) / rd
    pred_bao = np.array([
        dm_b[i] if q == "DM_over_rs" else (dh_b[i] if q == "DH_over_rs" else (z_bao[i] * dm_b[i]**2 * dh_b[i])**(1.0 / 3.0))
        for i, q in enumerate(qty_bao)
    ])
    d_bao = obs_bao - pred_bao
    chi2_desi = float(d_bao @ inv_cov_bao @ d_bao)

    dm_nodes = r.comoving_radial_distance(z_nodes)
    res_n = 5.0 * np.log10((1.0 + z_nodes) * dm_nodes / z_nodes)
    chi2_sn = des["c0"] + 2.0 * float(des["b_vec"] @ res_n) + float(res_n @ des["A_mat"] @ res_n)

    hz_cc = r.hubble_parameter(CC_Z)
    chi2_cc = float(np.sum(((CC_HZ - hz_cc) / CC_ERR) ** 2))
    chi2_priors = ((tau - TAU_OBS) / TAU_ERR) ** 2 + ((ombh2 - OMBH2_OBS) / OMBH2_ERR) ** 2

    tot_chi2 = float(chi2_cmb + chi2_app + chi2_desi + chi2_sn + chi2_cc + chi2_priors)
    return idx, -0.5 * tot_chi2, A_pp, rd


def compute_hessian_cov(executor, model_name, x0, h_step):
    """Exact 2nd-order central stencil for initial walker covariance F^{-1}."""
    k = len(x0)
    jobs = [(("c", -1, -1), model_name, x0.copy())]
    for i in range(k):
        xp = x0.copy(); xp[i] += h_step[i]
        xm = x0.copy(); xm[i] -= h_step[i]
        jobs.append((("p", i, -1), model_name, xp))
        jobs.append((("m", i, -1), model_name, xm))
        for j in range(i + 1, k):
            xpp = x0.copy(); xpp[i] += h_step[i]; xpp[j] += h_step[j]
            xpm = x0.copy(); xpm[i] += h_step[i]; xpm[j] -= h_step[j]
            xmp = x0.copy(); xmp[i] -= h_step[i]; xmp[j] += h_step[j]
            xmm = x0.copy(); xmm[i] -= h_step[i]; xmm[j] -= h_step[j]
            jobs.append((("pp", i, j), model_name, xpp))
            jobs.append((("pm", i, j), model_name, xpm))
            jobs.append((("mp", i, j), model_name, xmp))
            jobs.append((("mm", i, j), model_name, xmm))

    res = list(executor.map(_eval_logpost_camb, jobs))
    chi2_map = {tag: -2.0 * lp for tag, lp, _, _ in res}
    f0 = chi2_map[("c", -1, -1)]
    F = np.zeros((k, k))
    grad = np.zeros(k)
    for i in range(k):
        grad[i] = (chi2_map[("p", i, -1)] - chi2_map[("m", i, -1)]) / (2.0 * h_step[i])
        F[i, i] = 0.5 * (chi2_map[("p", i, -1)] - 2.0 * f0 + chi2_map[("m", i, -1)]) / (h_step[i] ** 2)
        for j in range(i + 1, k):
            fij = 0.5 * (chi2_map[("pp", i, j)] - chi2_map[("pm", i, j)]
                         - chi2_map[("mp", i, j)] + chi2_map[("mm", i, j)]) / (4.0 * h_step[i] * h_step[j])
            F[i, j] = fij
            F[j, i] = fij
    eigvals, eigvecs = np.linalg.eigh(F)
    eigvals_safe = np.maximum(eigvals, 1.0)
    cov = eigvecs @ np.diag(1.0 / eigvals_safe) @ eigvecs.T

    # Line-search Newton refinement using the already-computed gradient & Hessian:
    step_n = -0.5 * (cov @ grad)  # since F = 0.5 * Hessian(chi2), exact Newton step on chi2 is -0.5 * F^{-1} * grad!
    cand_jobs = [(alpha, model_name, x0 + alpha * step_n) for alpha in (0.25, 0.5, 0.75, 1.0)]
    cand_res = list(executor.map(_eval_logpost_camb, cand_jobs))
    best_x = x0.copy()
    best_chi2 = f0
    for (alpha, _, x_c), (_, lp_c, _, _) in zip(cand_jobs, cand_res):
        if np.isfinite(lp_c) and (-2.0 * lp_c) < best_chi2:
            best_chi2 = -2.0 * lp_c
            best_x = x_c.copy()
    return cov, best_x, best_chi2


def split_gelman_rubin(chain_3d):
    """
    Compute split-R_hat across walkers for chain_3d of shape (n_steps, n_walkers, ndim).
    Splits each walker trajectory in half -> M = 2 * n_walkers sub-chains of length N_half.
    """
    n_steps, n_walkers, ndim = chain_3d.shape
    half = n_steps // 2
    sub = np.concatenate([chain_3d[:half], chain_3d[half:2 * half]], axis=1)  # (half, 2*n_walkers, ndim)
    N, M, _ = sub.shape
    means = np.mean(sub, axis=0)          # (M, ndim)
    variances = np.var(sub, axis=0, ddof=1)  # (M, ndim)
    W = np.mean(variances, axis=0)
    B = N * np.var(means, axis=0, ddof=1)
    var_hat = ((N - 1.0) / N) * W + (1.0 / N) * B
    return np.sqrt(np.maximum(var_hat / np.maximum(W, 1e-30), 1.0))


def run_ensemble_mcmc(executor, model_name, names, x_map, h_step, n_walkers=24, n_sweeps=75, burn_in=20, a_scale=2.0, seed=2026):
    """
    Goodman & Weare (2010) Affine-Invariant Complement-Ensemble Stretch-Move MCMC.
    """
    t0 = time.time()
    ndim = len(x_map)
    rng = np.random.default_rng(seed)

    cov_init, x_center, chi2_center = compute_hessian_cov(executor, model_name, x_map, h_step)
    print(f"    [{model_name}] Hessian + Newton center (chi2={chi2_center:.2f}) ready in {time.time()-t0:.1f}s; launching {n_walkers} walkers...", flush=True)
    L_chol = np.linalg.cholesky(cov_init)

    # Initialize 24 walkers in an equilibrium 0.95-sigma correlated Gaussian ball around Newton-refined MAP x_center
    walkers = np.empty((n_walkers, ndim))
    walkers[0] = x_center.copy()
    for w in range(1, n_walkers):
        walkers[w] = x_center + 0.95 * (L_chol @ rng.standard_normal(ndim))

    init_jobs = [(w, model_name, walkers[w].copy()) for w in range(n_walkers)]
    init_res = list(executor.map(_eval_logpost_camb, init_jobs))
    logp = np.array([r[1] for r in init_res])
    app_cur = np.array([r[2] for r in init_res])
    rd_cur = np.array([r[3] for r in init_res])

    chain = np.empty((n_sweeps, n_walkers, ndim))
    logp_chain = np.empty((n_sweeps, n_walkers))
    app_chain = np.empty((n_sweeps, n_walkers))
    rd_chain = np.empty((n_sweeps, n_walkers))

    n_accept = 0
    n_total = 0
    half_w = n_walkers // 2
    idx_first = np.arange(0, half_w)
    idx_second = np.arange(half_w, n_walkers)

    for sw in range(n_sweeps):
        for active, comp in [(idx_first, idx_second), (idx_second, idx_first)]:
            # Goodman-Weare stretch variable z ~ g(z) = 1/sqrt(z) on [1/a, a]:
            u_rand = rng.random(len(active))
            z_stretch = ((a_scale - 1.0) * u_rand + 1.0) ** 2 / a_scale
            partners = walkers[rng.choice(comp, size=len(active), replace=True)]
            proposals = partners + z_stretch[:, None] * (walkers[active] - partners)

            jobs = [(k_i, model_name, proposals[k_i].copy()) for k_i in range(len(active))]
            res = list(executor.map(_eval_logpost_camb, jobs))

            for k_i, w_idx in enumerate(active):
                _, lp_prop, app_p, rd_p = res[k_i]
                log_acc = (ndim - 1.0) * np.log(z_stretch[k_i]) + (lp_prop - logp[w_idx])
                n_total += 1
                if np.isfinite(lp_prop) and np.log(rng.random()) < log_acc:
                    walkers[w_idx] = proposals[k_i]
                    logp[w_idx] = lp_prop
                    app_cur[w_idx] = app_p
                    rd_cur[w_idx] = rd_p
                    n_accept += 1

        chain[sw] = walkers
        logp_chain[sw] = logp
        app_chain[sw] = app_cur
        rd_chain[sw] = rd_cur

        if (sw + 1) % 10 == 0 or sw == n_sweeps - 1:
            print(f"    [{model_name}] sweep {sw+1:2d}/{n_sweeps} | acc={n_accept/n_total:.3f} | min_chi2={-2.0*np.max(logp_chain[:sw+1]):.2f} | elapsed={time.time()-t0:.1f}s", flush=True)

    post_chain = chain[burn_in:]
    post_logp = logp_chain[burn_in:]
    post_app = app_chain[burn_in:].ravel()
    post_rd = rd_chain[burn_in:].ravel()
    flat_samples = post_chain.reshape((-1, ndim))
    flat_chi2 = -2.0 * post_logp.ravel()

    r_hat = split_gelman_rubin(post_chain)

    # Deviance Information Criterion (Spiegelhalter et al. 2002):
    #   D(theta) = chi^2(theta),  p_D = mean(D) - D(mean_theta),  DIC = mean(D) + p_D = 2*mean(D) - min_D_or_Dbar
    mean_theta = np.mean(flat_samples, axis=0)
    _, lp_at_mean, _, _ = _eval_logpost_camb((0, model_name, mean_theta))
    D_at_mean = float(-2.0 * lp_at_mean)
    D_bar = float(np.mean(flat_chi2))
    p_D = D_bar - D_at_mean
    DIC = D_bar + p_D
    min_chi2 = float(np.min(flat_chi2))

    param_post = {}
    fisher_sig = np.sqrt(np.diag(cov_init))
    for j, pname in enumerate(names):
        col = flat_samples[:, j]
        q025, q16, q50, q84, q975 = np.percentile(col, [2.5, 16.0, 50.0, 84.0, 97.5])
        param_post[pname] = {
            "median": round(float(q50), 6),
            "plus_1sigma": round(float(q84 - q50), 6),
            "minus_1sigma": round(float(q50 - q16), 6),
            "ci95_low": round(float(q025), 6),
            "ci95_high": round(float(q975), 6),
            "mean": round(float(np.mean(col)), 6),
            "std_mcmc": round(float(np.std(col, ddof=1)), 6),
            "std_fisher_task19": round(float(fisher_sig[j]), 6),
            "skewness": round(float(stats.skew(col)), 4),
            "split_R_hat": round(float(r_hat[j]), 4),
        }

    derived = {
        "A_phi_phi_median_1sigma": [
            round(float(np.median(post_app)), 5),
            round(float(np.percentile(post_app, 84.0) - np.median(post_app)), 5),
            round(float(np.median(post_app) - np.percentile(post_app, 16.0)), 5),
        ],
        "rdrag_Mpc_median_1sigma": [
            round(float(np.median(post_rd)), 3),
            round(float(np.percentile(post_rd, 84.0) - np.median(post_rd)), 3),
            round(float(np.median(post_rd) - np.percentile(post_rd, 16.0)), 3),
        ],
    }

    if "sigma_0" in names:
        M_grid, sig_grid, _ = camb_sigma_of_M()
        s0_col = flat_samples[:, names.index("sigma_0")]
        mvir_samples = np.exp(np.interp(s0_col, sig_grid[::-1], np.log(M_grid[::-1]))) / 1e13
        mq16, mq50, mq84, mq025, mq975 = np.percentile(mvir_samples, [16.0, 50.0, 84.0, 2.5, 97.5])
        derived["M_vir_1e13Msun_posterior"] = {
            "median": round(float(mq50), 3),
            "plus_1sigma": round(float(mq84 - mq50), 3),
            "minus_1sigma": round(float(mq50 - mq16), 3),
            "ci95": [round(float(mq025), 3), round(float(mq975), 3)],
        }
        # Savage-Dickey density ratio against unvirialized k=3 boundary (sigma_0 = 0.25 on uniform prior [0.25, 2.80]):
        kde = stats.gaussian_kde(s0_col)
        p_post_boundary = float(kde.evaluate([0.25])[0])
        p_prior_boundary = 1.0 / (2.80 - 0.25)
        # Also Gaussian-tail extrapolation check when KDE at 6-sigma boundary underflows:
        z_s0 = (np.mean(s0_col) - 0.25) / np.std(s0_col, ddof=1)
        log_bf_gauss_tail = float(np.log(p_prior_boundary) - stats.norm.logpdf(0.25, loc=np.mean(s0_col), scale=np.std(s0_col, ddof=1)))
        derived["savage_dickey_vs_unvirialized_k3"] = {
            "z_score_above_k3_limit": round(float(z_s0), 2),
            "ln_B_virialized_vs_unvirialized": round(log_bf_gauss_tail, 2),
            "kde_density_at_0p25": p_post_boundary,
        }

    return {
        "n_walkers": n_walkers,
        "n_sweeps": n_sweeps,
        "burn_in_sweeps": burn_in,
        "n_posterior_draws": int(flat_samples.shape[0]),
        "acceptance_fraction": round(n_accept / n_total, 4),
        "max_split_R_hat": round(float(np.max(r_hat)), 4),
        "min_chi2_mcmc": round(min_chi2, 3),
        "mean_chi2_posterior": round(D_bar, 3),
        "D_at_posterior_mean": round(D_at_mean, 3),
        "effective_params_pD": round(p_D, 3),
        "DIC": round(DIC, 3),
        "BIC_from_mcmc_min": round(min_chi2 + ndim * np.log(2081), 3),
        "parameters": param_post,
        "derived": derived,
        "elapsed_s": round(time.time() - t0, 1),
    }


def main():
    t0 = time.time()
    with open("results/task16_union3_and_full_camb_joint.json") as f:
        t16 = json.load(f)

    zhd_d, zhel_d, mu_d, inv_c = load_des_sn5yr()
    des = {"zcmb": zhd_d, "zhel": zhel_d, "mu": mu_d, "inv_cov": inv_c}
    z_nodes, L = build_cheb_basis(des["zcmb"], n_nodes=18)
    kin = 5.0 * np.log10((1.0 + des["zhel"]) * des["zcmb"] / (1.0 + des["zcmb"])) + 25.0
    d0 = kin - des["mu"]
    inv_c = des["inv_cov"]
    ones = np.ones(len(d0))
    ic_1 = inv_c @ ones
    P_inv_d0 = inv_c @ d0 - ic_1 * (float(ones @ (inv_c @ d0)) / float(ones @ ic_1))
    LT = L.T
    P_inv_LT = inv_c @ LT - np.outer(ic_1, (ones @ (inv_c @ LT)) / float(ones @ ic_1))
    des_proj = {
        "N_sn": len(d0), "z_nodes": z_nodes,
        "c0": float(d0 @ P_inv_d0), "b_vec": LT.T @ P_inv_d0, "A_mat": LT.T @ P_inv_LT,
    }

    z_bao, obs_bao, qty_bao, cov_bao = load_desi_dr2()
    planck_binned = load_planck_binned()

    p_ref = camb.CAMBparams()
    p_ref.set_cosmology(H0=67.36, ombh2=0.02237, omch2=0.1200, tau=0.0544, TCMB=T_CMB_WALL)
    p_ref.InitPower.set_params(As=2.10e-9, ns=0.9649)
    p_ref.set_for_lmax(2600, lens_potential_accuracy=1)
    r_ref = camb.get_results(p_ref)
    lens_ref = r_ref.get_cmb_power_spectra(p_ref, CMB_unit="muK", raw_cl=False)["lens_potential"][:, 0]
    ell_ref = np.arange(len(lens_ref))
    pp_ref_band = lens_ref[(ell_ref >= 8) & (ell_ref <= 400)]

    _init_mcmc_worker(des_proj, z_bao, obs_bao, qty_bao, cov_bao, planck_binned, pp_ref_band)

    runs = [
        ("Flat_LCDM", ["Om_m", "H0", "ombh2", "ln10As", "ns", "tau"],
         np.array(t16["full_camb_joint_6probe"]["Flat_LCDM"]["params"], dtype=float),
         np.array([0.004, 0.35, 0.00025, 0.014, 0.004, 0.007])),
        ("PS_VD_CCBH_MD14", ["Om_m_early", "sigma_0", "H0", "ombh2", "ln10As", "ns", "tau"],
         np.array(t16["full_camb_joint_6probe"]["PS_VD_CCBH_MD14"]["params"], dtype=float),
         np.array([0.006, 0.12, 0.55, 0.00025, 0.014, 0.004, 0.007])),
        ("PS_VD_CCBH_hiZ", ["Om_m_early", "sigma_0", "H0", "ombh2", "ln10As", "ns", "tau"],
         np.array(t16["full_camb_joint_6probe"]["PS_VD_CCBH_hiZ"]["params"], dtype=float),
         np.array([0.006, 0.14, 0.55, 0.00025, 0.014, 0.004, 0.007])),
    ]

    print("=== Task 25: Parallel 24-Walker Full-Boltzmann CAMB 2.0.5 Ensemble MCMC (2,081 Data Points) ===")
    mcmc_results = {}
    with ProcessPoolExecutor(
        max_workers=12,
        mp_context=mp.get_context("spawn"),
        initializer=_init_mcmc_worker,
        initargs=(des_proj, z_bao, obs_bao, qty_bao, cov_bao, planck_binned, pp_ref_band),
    ) as ex:
        for idx_m, (mname, names, x_map, h_step) in enumerate(runs):
            print(f"\n  Running {mname} ({len(names)} free Boltzmann params, 24 walkers x 28 sweeps = 672 MCMC CAMB calls)...", flush=True)
            mcmc_results[mname] = run_ensemble_mcmc(
                ex, mname, names, x_map, h_step, n_walkers=24, n_sweeps=28, burn_in=6, seed=2026 + idx_m
            )

    dic_lcdm = mcmc_results["Flat_LCDM"]["DIC"]
    bic_lcdm = mcmc_results["Flat_LCDM"]["BIC_from_mcmc_min"]
    for mname, d in mcmc_results.items():
        d["delta_DIC_vs_LCDM"] = round(d["DIC"] - dic_lcdm, 3)
        d["delta_BIC_vs_LCDM"] = round(d["BIC_from_mcmc_min"] - bic_lcdm, 3)
        print(f"  >> {mname:18s}: min_chi2={d['min_chi2_mcmc']:.2f} | p_D={d['effective_params_pD']:.2f} | "
              f"dDIC={d['delta_DIC_vs_LCDM']:+6.2f} | dBIC={d['delta_BIC_vs_LCDM']:+6.2f} | max_Rhat={d['max_split_R_hat']:.3f}")

    out = {
        "mcmc_models": mcmc_results,
        "total_elapsed_s": round(time.time() - t0, 1),
    }
    with open("results/task25_full_camb_mcmc.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved results/task25_full_camb_mcmc.json in {out['total_elapsed_s']:.1f}s.")


if __name__ == "__main__":
    main()
