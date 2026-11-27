"""
Task 16: Triple-SN-Survey Completion (Union3 + DESI DR2 + Planck) AND
True Full-Boltzmann CAMB 2.0.5 Joint Optimization (Solving Caveat #2).

Part A (Union3 + DESI DR2 + Planck):
  Full dynesty nested sampling on Union3 (Rubin et al. 2023; 22 binned distance
  moduli with full 22x22 covariance, analytic M-marginalization) + DESI DR2
  13-pt BAO + Planck 2018 (theta_* & omega_m), completing the triple-SN-survey
  sweep (Pantheon+ / DES-SN5YR Dovekie / Union3).

Part B (True Full-Boltzmann CAMB Joint Optimization — Solving Caveat #2):
  Jointly optimizes ALL cosmological + primordial parameters
    (Om_m, H0, ombh2, ln10As, ns, tau) + (sigma_0 or w0, wa)
  DIRECTLY inside CAMB 2.0.5 (DarkEnergyPPF) against the uncompressed 6-probe
  likelihood (N_tot = 2,081 data points):
    - Full 215-bin Planck 2018 TT+TE+EE (direct CAMB output, NO compressed prior!)
    - Exact CAMB CMB lensing potential A_{phi phi} vs. Planck+ACT (1.012 +- 0.018)
    - DESI DR2 13-pt BAO with exact CAMB r_d
    - DES-SN5YR Dovekie (1,820 SNe Ia, full STAT+SYS covariance)
    - 32 Cosmic Chronometers H(z)
    - Gaussian priors: tau = 0.0544 +- 0.0073, ombh2 = 0.02237 +- 0.00037 (BBN).
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import json
import sys
import time
import warnings
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy import optimize
import dynesty
import camb

sys.path.insert(0, os.path.dirname(__file__))
from task1_desi_dr2 import load_desi_dr2, C_KM_S
from task3_joint_sampler import (
    build_cheb_basis,
    flrw_chi_vec,
    flrw_dm_zstar,
    flrw_bao_pred,
    rs_eh98,
    THETA_STAR_OBS,
    THETA_STAR_ERR,
    RS_PHYS_PLANCK,
    RD_PHYS_PLANCK,
)
from task7_cmb_boltzmann import load_planck_binned, evaluate_planck_chi2, OMBH2_BBN, T_CMB_WALL
from task9_beyond_lcdm_challengers import _U_GRID, _Z_GRID, OMEGA_M_PLANCK, OMEGA_M_ERR, eval_generic_observables
from task11_virial_decoupled_ccbh import solve_vd_ccbh
from task12_gr_virial_ccbh_astrophysics import solve_ps_vd_ccbh, camb_sigma_of_M
from task13_des5yr_chronometers_lensing import load_des_sn5yr, CC_Z, CC_HZ, CC_ERR

A_PP_OBS, A_PP_ERR = 1.012, 0.018
TAU_OBS, TAU_ERR = 0.0544, 0.0073
OMBH2_OBS, OMBH2_ERR = 0.02237, 0.00037


def load_union3():
    """Load Union3 22 binned distance moduli and exact 22x22 covariance."""
    zcmb, zhel, mb = [], [], []
    with open("data/union3/lcparam_full.txt") as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            p = line.split()
            zcmb.append(float(p[1]))
            zhel.append(float(p[2]))
            mb.append(float(p[4]))
    zcmb, zhel, mb = np.array(zcmb), np.array(zhel), np.array(mb)
    raw = np.loadtxt("data/union3/mag_covmat.txt")
    n = int(raw[0])
    assert n == len(mb)
    cov = raw[1:].reshape((n, n))
    inv_cov = np.linalg.inv(cov)
    return zcmb, zhel, mb, inv_cov


# ======================================================================
# PART A: Union3 + DESI DR2 + Planck Nested Sampler
# ======================================================================
_GU = {}


def _init_u3(zcmb, zhel, mb, inv_cov, z_bao, obs_bao, qty_bao, cov_bao):
    ones = np.ones(len(mb))
    ic_1 = inv_cov @ ones
    C_sum = float(ones @ ic_1)
    const_term = np.log(C_sum / (2.0 * np.pi))
    _GU.update({
        "zcmb": zcmb, "zhel": zhel, "mb": mb, "inv_cov": inv_cov,
        "ones": ones, "ic_1": ic_1, "C_sum": C_sum, "const_term": const_term,
        "z_bao": z_bao, "obs_bao": obs_bao, "qty_bao": qty_bao,
        "inv_cov_bao": np.linalg.inv(cov_bao),
    })


def _run_u3(model_name):
    warnings.filterwarnings("error", category=UserWarning, module="dynesty")
    zcmb, zhel, mb = _GU["zcmb"], _GU["zhel"], _GU["mb"]
    inv_cov, ones, ic_1, C_sum, const_term = _GU["inv_cov"], _GU["ones"], _GU["ic_1"], _GU["C_sum"], _GU["const_term"]
    z_bao, obs_bao, qty_bao, inv_cov_bao = _GU["z_bao"], _GU["obs_bao"], _GU["qty_bao"], _GU["inv_cov_bao"]
    N_tot = len(mb) + len(obs_bao) + 2

    def sn_ll(mu_mod):
        d = mu_mod - mb
        ic_d = inv_cov @ d
        chi2 = float(d @ ic_d) - (float(ones @ ic_d) ** 2) / C_sum
        return -0.5 * (chi2 + const_term)

    if model_name == "Flat_LCDM":
        names, bounds = ["Om0", "H0"], [(0.15, 0.50), (55.0, 80.0)]

        def ll_fn(theta):
            om0, H0 = theta
            h = H0 / 100.0
            om_h2 = om0 * h * h
            rd = rs_eh98(om_h2)
            rs_cmb = rd * (RS_PHYS_PLANCK / RD_PHYS_PLANCK)
            pred_bao = flrw_bao_pred(z_bao, qty_bao, om0, 0.0, -1.0, 0.0, H0, rd)
            if pred_bao is None: return -1e30
            d_bao = obs_bao - pred_bao
            ll_bao = -0.5 * float(d_bao @ inv_cov_bao @ d_bao)
            dm_cmb = flrw_dm_zstar(om0, 0.0, -1.0, 0.0, H0)
            if np.isnan(dm_cmb): return -1e30
            ll_cmb = -0.5 * ((rs_cmb / dm_cmb - THETA_STAR_OBS) / THETA_STAR_ERR) ** 2 \
                     - 0.5 * ((om_h2 - OMEGA_M_PLANCK) / OMEGA_M_ERR) ** 2
            chi_sn = flrw_chi_vec(zcmb, om0, 0.0, -1.0, 0.0)
            mu_mod = 5.0 * np.log10((1.0 + zhel) * (C_KM_S / H0) * chi_sn) + 25.0
            return sn_ll(mu_mod) + ll_bao + ll_cmb

    elif model_name == "w0waCDM":
        names, bounds = ["Om0", "w0", "wa", "H0"], [(0.15, 0.50), (-1.8, -0.2), (-3.0, 1.5), (55.0, 80.0)]

        def ll_fn(theta):
            om0, w0, wa, H0 = theta
            h = H0 / 100.0
            om_h2 = om0 * h * h
            rd = rs_eh98(om_h2)
            rs_cmb = rd * (RS_PHYS_PLANCK / RD_PHYS_PLANCK)
            pred_bao = flrw_bao_pred(z_bao, qty_bao, om0, 0.0, w0, wa, H0, rd)
            if pred_bao is None: return -1e30
            d_bao = obs_bao - pred_bao
            ll_bao = -0.5 * float(d_bao @ inv_cov_bao @ d_bao)
            dm_cmb = flrw_dm_zstar(om0, 0.0, w0, wa, H0)
            if np.isnan(dm_cmb): return -1e30
            ll_cmb = -0.5 * ((rs_cmb / dm_cmb - THETA_STAR_OBS) / THETA_STAR_ERR) ** 2 \
                     - 0.5 * ((om_h2 - OMEGA_M_PLANCK) / OMEGA_M_ERR) ** 2
            chi_sn = flrw_chi_vec(zcmb, om0, 0.0, w0, wa)
            if chi_sn is None: return -1e30
            mu_mod = 5.0 * np.log10((1.0 + zhel) * (C_KM_S / H0) * chi_sn) + 25.0
            return sn_ll(mu_mod) + ll_bao + ll_cmb

    elif model_name in ("PS_VD_CCBH_MD14", "PS_VD_CCBH_hiZ", "VD_CCBH_7p"):
        is_vd = (model_name == "VD_CCBH_7p")
        names = ["Om_early", "delta_k" if is_vd else "sigma_0", "H0"]
        bounds = [(0.15, 0.50), (0.0, 2.5) if is_vd else (0.3, 3.5), (55.0, 80.0)]
        zp = 3.50 if model_name == "PS_VD_CCBH_hiZ" else 1.86

        def ll_fn(theta):
            om_e, p1, H0 = theta
            bg = solve_vd_ccbh(om_e, H0, p1, z_v=0.70, z_peak=1.86, pbh_only=False, n_iter=4) if is_vd \
                 else solve_ps_vd_ccbh(om_e, H0, p1, z_peak=zp, n_iter=4)
            if bg is None: return -1e30
            pred_bao, th, om_h2, _ = eval_generic_observables(bg, H0, om_e, z_bao, qty_bao, zcmb[:2])
            d_bao = obs_bao - pred_bao
            ll_bao = -0.5 * float(d_bao @ inv_cov_bao @ d_bao)
            ll_cmb = -0.5 * ((th - THETA_STAR_OBS) / THETA_STAR_ERR) ** 2 \
                     - 0.5 * ((om_h2 - OMEGA_M_PLANCK) / OMEGA_M_ERR) ** 2
            chi_sn = np.interp(np.log1p(zcmb), _U_GRID, bg["chi"])
            mu_mod = 5.0 * np.log10((1.0 + zhel) * (C_KM_S / H0) * chi_sn) + 25.0
            return sn_ll(mu_mod) + ll_bao + ll_cmb

    ndim = len(bounds)
    lo = np.array([b[0] for b in bounds])
    span = np.array([b[1] - b[0] for b in bounds])
    t_s = time.time()
    sampler = dynesty.NestedSampler(
        ll_fn, lambda u: lo + span * u, ndim=ndim, nlive=250,
        sample="rslice", slices=3, bootstrap=0, rstate=np.random.default_rng(42),
    )
    sampler.run_nested(dlogz=0.10, print_progress=False)
    res = sampler.results
    logZ, logZ_err, max_ll = float(res.logz[-1]), float(res.logzerr[-1]), float(np.max(res.logl))
    w = np.exp(res.logwt - res.logz[-1])
    post = {names[j]: [float(q[1]), float(q[2]-q[1]), float(q[1]-q[0])]
            for j, q in enumerate([dynesty.utils.quantile(res.samples[:, j], [0.16, 0.50, 0.84], weights=w) for j in range(ndim)])}
    bic = -2.0 * max_ll + ndim * np.log(N_tot)
    return model_name, {
        "logZ": logZ, "logZ_err": logZ_err, "max_logL": max_ll, "BIC": bic,
        "k_cosmo": ndim, "N_tot": N_tot, "elapsed_s": round(time.time() - t_s, 2), "posteriors": post,
    }


# ======================================================================
# PART B: Full-Boltzmann CAMB 2.0.5 Joint 6-Probe Optimization
# ======================================================================
_GC = {}


def _init_camb_worker(des_proj, z_bao, obs_bao, qty_bao, cov_bao, planck_binned, pp_ref_band):
    _GC.update({
        "des": des_proj, "z_bao": z_bao, "obs_bao": obs_bao, "qty_bao": qty_bao,
        "inv_cov_bao": np.linalg.inv(cov_bao), "planck": planck_binned, "pp_ref": pp_ref_band,
    })


def _optimize_full_camb(args):
    model_name, x0 = args
    des = _GC["des"]
    z_nodes = des["z_nodes"]
    z_bao, obs_bao, qty_bao, inv_cov_bao = _GC["z_bao"], _GC["obs_bao"], _GC["qty_bao"], _GC["inv_cov_bao"]
    planck_binned, pp_ref = _GC["planck"], _GC["pp_ref"]
    a_uni = np.geomspace(1e-4, 1.0, 200)

    def eval_full(x):
        if model_name == "Flat_LCDM":
            om_m, H0, ombh2, ln10As, ns, tau = x
            extra = ()
        elif model_name == "w0waCDM":
            om_m, w0, wa, H0, ombh2, ln10As, ns, tau = x
            if not (-1.8 < w0 < -0.2 and -3.0 < wa < 1.5): return 1e12, None
            extra = (w0, wa)
        else:
            om_m, s0, H0, ombh2, ln10As, ns, tau = x
            if not (0.3 < s0 < 3.5): return 1e12, None
            extra = (s0,)

        if not (0.18 < om_m < 0.45 and 58.0 < H0 < 76.0 and 0.018 < ombh2 < 0.026
                and 2.8 < ln10As < 3.3 and 0.90 < ns < 1.03 and 0.02 < tau < 0.10):
            return 1e12, None

        h = H0 / 100.0
        omch2 = om_m * h * h - ombh2
        if omch2 < 0.05: return 1e12, None

        if model_name == "Flat_LCDM":
            a_arr, w_arr = a_uni, np.full_like(a_uni, -1.0)
        elif model_name == "w0waCDM":
            w0, wa = extra
            a_arr, w_arr = a_uni, w0 + wa * (1.0 - a_uni)
        else:
            s0 = extra[0]
            zp = 3.50 if model_name == "PS_VD_CCBH_hiZ" else 1.86
            bg = solve_ps_vd_ccbh(om_m, H0, s0, z_peak=zp, n_iter=4)
            if bg is None: return 1e12, None
            om_de_eff = bg["Om_bh_z"] - (om_m - bg["Om_m_z"]) * ((1.0 + _Z_GRID) ** 3)
            om_de_safe = np.maximum(om_de_eff, 1e-12)
            w_grid = -1.0 + (1.0 / 3.0) * np.gradient(np.log(om_de_safe), _U_GRID)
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
            return 1e12, None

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

        # Exact CAMB BAO & SN & CC distances!
        dm_b = r.comoving_radial_distance(z_bao) / rd
        dh_b = (C_KM_S / r.hubble_parameter(z_bao)) / rd
        pred_bao = np.array([
            dm_b[i] if q == "DM_over_rs" else (dh_b[i] if q == "DH_over_rs" else (z_bao[i] * dm_b[i]**2 * dh_b[i])**(1/3))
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
        tot_chi2 = chi2_cmb + chi2_app + chi2_desi + chi2_sn + chi2_cc + chi2_priors
        meta = {
            "tot_chi2": float(tot_chi2),
            "chi2_CMB_215": float(chi2_cmb),
            "A_phi_phi": float(A_pp),
            "chi2_A_pp": float(chi2_app),
            "chi2_DESI_13": float(chi2_desi),
            "chi2_DES5YR_1820": float(chi2_sn),
            "chi2_CC_32": float(chi2_cc),
            "chi2_priors": float(chi2_priors),
            "rdrag_Mpc": rd,
            "100_theta_star": float(der["thetastar"]),
        }
        return tot_chi2, meta

    t_s = time.time()
    res = optimize.minimize(
        lambda x: eval_full(x)[0], x0, method="Powell",
        options={"xtol": 1e-3, "ftol": 0.05, "maxiter": 60, "maxfev": 220},
    )
    tot_chi2, meta = eval_full(res.x)
    meta["params"] = [float(v) for v in res.x]
    meta["k_total"] = len(res.x)
    meta["elapsed_s"] = round(time.time() - t_s, 1)
    return model_name, meta


def main():
    t0 = time.time()
    z_bao, obs_bao, qty_bao, cov_bao = load_desi_dr2()
    zcmb_u3, zhel_u3, mb_u3, ic_u3 = load_union3()
    print(f"Loaded Union3: N={len(mb_u3)} binned SNe, z in [{zcmb_u3.min():.2f}, {zcmb_u3.max():.2f}]")

    # Part A: Union3 + DESI DR2 + Planck nested sampling
    u3_models = ["Flat_LCDM", "w0waCDM", "PS_VD_CCBH_MD14", "PS_VD_CCBH_hiZ", "VD_CCBH_7p"]
    with ProcessPoolExecutor(
        max_workers=5,
        initializer=_init_u3,
        initargs=(zcmb_u3, zhel_u3, mb_u3, ic_u3, z_bao, obs_bao, qty_bao, cov_bao),
    ) as ex:
        u3_list = list(ex.map(_run_u3, u3_models))

    out = {"union3_desi_planck": {}, "full_camb_joint_6probe": {}}
    for m, res in u3_list:
        out["union3_desi_planck"][m] = res
    z0_u3 = out["union3_desi_planck"]["Flat_LCDM"]["logZ"]
    b0_u3 = out["union3_desi_planck"]["Flat_LCDM"]["BIC"]
    M_grid, sig_grid, _ = camb_sigma_of_M()

    print("\n=== Task 16A: Union3 (22 bins, full cov) + DESI DR2 + Planck (theta_* & omega_m) ===")
    for m in u3_models:
        v = out["union3_desi_planck"][m]
        p = v["posteriors"]
        extra = ", ".join(f"{k}={p[k][0]:.3f}" for k in p)
        if "sigma_0" in p:
            mvir = float(np.interp(p["sigma_0"][0], sig_grid[::-1], M_grid[::-1]))
            extra += f" (M_vir={mvir:.2e})"
        print(f"  [{m:16s}] k={v['k_cosmo']} ({v['elapsed_s']:4.1f}s) logZ={v['logZ']:7.2f}+-{v['logZ_err']:.2f} | "
              f"d_lnZ={v['logZ']-z0_u3:+6.2f} | d_BIC={v['BIC']-b0_u3:+6.2f} | {extra}")

    # Part B: Full-Boltzmann CAMB 2.0.5 Joint 6-Probe Optimization (NO compressed CMB!)
    print("\n=== Task 16B: Full-Boltzmann CAMB 2.0.5 Joint Optimization (All 6-8 Params Free Inside CAMB!) ===")
    zhd, zhel, mu_des, ic_des = load_des_sn5yr()
    ones = np.ones(len(mu_des))
    ic_1 = ic_des @ ones
    C_sum = float(ones @ ic_1)
    z_nodes, L = build_cheb_basis(zhd, n_nodes=16)
    kin_minus_mu = (5.0 * np.log10(zhd * (1.0 + zhel) / (1.0 + zhd)) + 25.0) - mu_des
    ic_d0 = ic_des @ kin_minus_mu
    P_d0 = ic_d0 - ic_1 * (float(ones @ ic_d0) / C_sum)
    ic_LT = ic_des @ L.T
    P_LT = ic_LT - np.outer(ic_1, (ones @ ic_LT) / C_sum)
    des_proj = {"z_nodes": z_nodes, "c0": float(kin_minus_mu @ P_d0), "b_vec": L @ P_d0, "A_mat": L @ P_LT}

    planck_binned = load_planck_binned()
    # Reference Planck LCDM lensing band
    p_ref = camb.CAMBparams()
    p_ref.set_cosmology(H0=67.36, ombh2=0.02237, omch2=0.1200, tau=0.0544, TCMB=T_CMB_WALL)
    p_ref.InitPower.set_params(As=2.10e-9, ns=0.9649)
    p_ref.set_for_lmax(2600, lens_potential_accuracy=1)
    r_ref = camb.get_results(p_ref)
    lens_ref = r_ref.get_cmb_power_spectra(p_ref, CMB_unit="muK", raw_cl=False)["lens_potential"][:, 0]
    ell_ref = np.arange(len(lens_ref))
    pp_ref_band = lens_ref[(ell_ref >= 8) & (ell_ref <= 400)]

    with open("results/task13_des5yr_chronometers.json") as f:
        t13 = json.load(f)
    p_l = t13["des5yr_desi_planck"]["Flat_LCDM"]["posteriors"]
    p_w = t13["des5yr_desi_planck"]["w0waCDM"]["posteriors"]
    p_m = t13["des5yr_desi_planck"]["PS_VD_CCBH_MD14"]["posteriors"]
    p_h = t13["des5yr_desi_planck"]["PS_VD_CCBH_hiZ"]["posteriors"]

    camb_tasks = [
        ("Flat_LCDM", [p_l["Om0"][0], p_l["H0"][0], 0.02237, 3.044, 0.9649, 0.0544]),
        ("w0waCDM", [p_w["Om0"][0], p_w["w0"][0], p_w["wa"][0], p_w["H0"][0], 0.02237, 3.044, 0.9649, 0.0544]),
        ("PS_VD_CCBH_MD14", [p_m["Om_early"][0], p_m["sigma_0"][0], p_m["H0"][0], 0.02237, 3.044, 0.9649, 0.0544]),
        ("PS_VD_CCBH_hiZ", [p_h["Om_early"][0], p_h["sigma_0"][0], p_h["H0"][0], 0.02237, 3.044, 0.9649, 0.0544]),
    ]

    with ProcessPoolExecutor(
        max_workers=4,
        initializer=_init_camb_worker,
        initargs=(des_proj, z_bao, obs_bao, qty_bao, cov_bao, planck_binned, pp_ref_band),
    ) as ex:
        camb_list = list(ex.map(_optimize_full_camb, camb_tasks))

    N_full = 1820 + 13 + 215 + 1 + 32  # 2,081 data points!
    for m, meta in camb_list:
        meta["BIC_full"] = meta["tot_chi2"] + meta["k_total"] * np.log(N_full)
        out["full_camb_joint_6probe"][m] = meta

    c0 = out["full_camb_joint_6probe"]["Flat_LCDM"]["tot_chi2"]
    b0 = out["full_camb_joint_6probe"]["Flat_LCDM"]["BIC_full"]
    for m in ["Flat_LCDM", "w0waCDM", "PS_VD_CCBH_MD14", "PS_VD_CCBH_hiZ"]:
        v = out["full_camb_joint_6probe"][m]
        print(f"  [{m:16s}] k={v['k_total']} ({v['elapsed_s']:5.1f}s) tot_chi2={v['tot_chi2']:7.2f} (d_chi2={v['tot_chi2']-c0:+6.2f}, d_BIC={v['BIC_full']-b0:+6.2f}) | "
              f"CMB={v['chi2_CMB_215']:5.1f} | A_pp={v['A_phi_phi']:.4f} | DESI={v['chi2_DESI_13']:4.1f} | SN={v['chi2_DES5YR_1820']:6.1f} | CC={v['chi2_CC_32']:4.1f}")

    os.makedirs("results", exist_ok=True)
    with open("results/task16_union3_and_full_camb_joint.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved results/task16_union3_and_full_camb_joint.json in {time.time() - t0:.1f}s.")


if __name__ == "__main__":
    main()
