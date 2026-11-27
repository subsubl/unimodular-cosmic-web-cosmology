"""
Task 13: Independent Multi-Survey Stress Test Against Lambda —
DES-SN5YR (Dovekie 2025, 1820 SNe Ia, full STAT+SYS covariance) + DESI DR2
13-pt BAO + Planck 2018 (theta_* & omega_m, verified on all 215 TT+TE+EE bins
in CAMB 2.0.5) + 32 Model-Independent Cosmic Chronometers H(z) + 8-pt RSD.

Tests whether the decisive preference for PS-VD-CCBH (Lambda = 0, k=3 cosmo
params, 1 fewer than w0waCDM) over Flat LCDM holds on a completely independent
supernova survey (DES-SN5YR Dovekie) and model-independent H(z) chronometers!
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
import dynesty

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
from task7_cmb_boltzmann import (
    load_planck_binned,
    solve_H0_eff_for_DM,
    compute_cmb_spectra,
    evaluate_planck_chi2,
    OMBH2_BBN,
)
from task9_beyond_lcdm_challengers import (
    _U_GRID,
    OMEGA_M_PLANCK,
    OMEGA_M_ERR,
    Z_STAR,
    eval_generic_observables,
    compute_rsd_growth_chi2,
)
from task11_virial_decoupled_ccbh import solve_vd_ccbh
from task12_gr_virial_ccbh_astrophysics import solve_ps_vd_ccbh, camb_sigma_of_M

# 32 Model-Independent Cosmic Chronometers H(z) [km/s/Mpc]
# Compilation: Simon+05, Stern+10, Moresco+12, Zhang+14, Moresco+15, Moresco+16,
# Ratsimbazafy+17, Borghi+22 (standard 32-pt CC compilation)
CC_Z = np.array([
    0.07, 0.09, 0.12, 0.17, 0.179, 0.199, 0.20, 0.27, 0.28, 0.352,
    0.3802, 0.40, 0.4004, 0.4247, 0.4497, 0.47, 0.4783, 0.48, 0.593, 0.68,
    0.75, 0.781, 0.875, 0.88, 0.90, 1.037, 1.30, 1.363, 1.43, 1.53,
    1.75, 1.965,
])
CC_HZ = np.array([
    69.0, 69.0, 68.6, 83.0, 75.0, 75.0, 72.9, 77.0, 88.8, 83.0,
    83.0, 95.0, 77.0, 87.1, 92.8, 89.0, 80.9, 97.0, 104.0, 92.0,
    98.8, 105.0, 125.0, 90.0, 117.0, 154.0, 168.0, 160.0, 177.0, 140.0,
    202.0, 186.5,
])
CC_ERR = np.array([
    19.6, 12.0, 26.2, 8.0, 4.0, 5.0, 29.6, 14.0, 36.6, 14.0,
    13.5, 17.0, 10.2, 11.2, 12.9, 49.6, 9.0, 62.0, 13.0, 8.0,
    33.6, 12.0, 17.0, 40.0, 23.0, 20.0, 17.0, 33.6, 18.0, 14.0,
    40.0, 50.4,
])


def load_des_sn5yr():
    """Load official DES-SN5YR Dovekie (2025) distances and full STAT+SYS inverse covariance."""
    base = "data/des_sn5yr/repo/4_DISTANCES_COVMAT"
    hd_path = os.path.join(base, "DES-Dovekie_HD.csv")
    cov_path = os.path.join(base, "STAT+SYS.npz")

    zhd, zhel, mu = [], [], []
    with open(hd_path) as f:
        for line in f:
            if line.startswith("SN:"):
                parts = line.split()
                zhd.append(float(parts[3]))
                zhel.append(float(parts[4]))
                mu.append(float(parts[5]))
    zhd = np.array(zhd)
    zhel = np.array(zhel)
    mu = np.array(mu)

    d = np.load(cov_path)
    n = int(d[d.files[0]][0])
    assert n == len(mu), f"Size mismatch: cov={n}, hd={len(mu)}"
    inv_cov = np.zeros((n, n), dtype=np.float64)
    inv_cov[np.triu_indices(n)] = d[d.files[1]]
    i_lo = np.tril_indices(n, -1)
    inv_cov[i_lo] = inv_cov.T[i_lo]
    return zhd, zhel, mu, inv_cov


_G = {}


def _init_worker(zhd, zhel, mu, inv_cov, z_bao, obs_bao, qty_bao, cov_bao):
    # Pre-project 16-node Chebyshev basis into DES-SN5YR precision matrix!
    # Analytic M-marginalized precision: P = inv_cov - (inv_cov @ 1)(1^T @ inv_cov) / (1^T @ inv_cov @ 1)
    ones = np.ones(len(mu))
    ic_1 = inv_cov @ ones
    C_sum = float(ones @ ic_1)
    const_term = np.log(C_sum / (2.0 * np.pi))

    z_nodes, L = build_cheb_basis(zhd, n_nodes=16)  # L: (16, N)
    # mu_model = kin + L.T @ res_nodes, so delta = mu_model - mu = (kin - mu) + L.T @ res_nodes
    kin_minus_mu = (5.0 * np.log10(zhd * (1.0 + zhel) / (1.0 + zhd)) + 25.0) - mu
    # Precompute small 16x16 & 16-vector contractions for O(16^2) exact likelihood!
    # For delta = d0 + L.T @ r:
    #   delta^T P delta = d0^T P d0 + 2 (P d0)^T L.T r + r^T (L P L.T) r
    def apply_P(v):
        ic_v = inv_cov @ v
        return ic_v - ic_1 * (float(ones @ ic_v) / C_sum)

    P_d0 = apply_P(kin_minus_mu)
    c0 = float(kin_minus_mu @ P_d0)
    b_vec = L @ P_d0  # (16,)
    # P @ L.T: apply P to each of 16 columns
    ic_LT = inv_cov @ L.T  # (N, 16)
    P_LT = ic_LT - np.outer(ic_1, (ones @ ic_LT) / C_sum)
    A_mat = L @ P_LT  # (16, 16)

    _G.update({
        "z_nodes": z_nodes, "c0": c0, "b_vec": b_vec, "A_mat": A_mat, "const_term": const_term,
        "N_sn": len(mu),
        "z_bao": z_bao, "obs_bao": obs_bao, "qty_bao": qty_bao,
        "inv_cov_bao": np.linalg.inv(cov_bao),
    })


def _run_one(model_name):
    warnings.filterwarnings("error", category=UserWarning, module="dynesty")
    z_nodes = _G["z_nodes"]
    c0, b_vec, A_mat, const_term = _G["c0"], _G["b_vec"], _G["A_mat"], _G["const_term"]
    z_bao, obs_bao, qty_bao, inv_cov_bao = _G["z_bao"], _G["obs_bao"], _G["qty_bao"], _G["inv_cov_bao"]
    N_tot = _G["N_sn"] + len(obs_bao) + 2

    def sn_ll(res_n):
        chi2 = c0 + 2.0 * float(b_vec @ res_n) + float(res_n @ A_mat @ res_n)
        return -0.5 * (chi2 + const_term)

    if model_name == "Flat_LCDM":
        names = ["Om0", "H0"]
        bounds = [(0.15, 0.50), (55.0, 80.0)]

        def ll_fn(theta):
            om0, H0 = theta
            h = H0 / 100.0
            om_h2 = om0 * h * h
            rd = rs_eh98(om_h2)
            rs_cmb = rd * (RS_PHYS_PLANCK / RD_PHYS_PLANCK)
            pred_bao = flrw_bao_pred(z_bao, qty_bao, om0, 0.0, -1.0, 0.0, H0, rd)
            if pred_bao is None:
                return -1e30
            d_bao = obs_bao - pred_bao
            ll_bao = -0.5 * float(d_bao @ inv_cov_bao @ d_bao)
            dm_cmb = flrw_dm_zstar(om0, 0.0, -1.0, 0.0, H0)
            if np.isnan(dm_cmb):
                return -1e30
            ll_cmb = -0.5 * ((rs_cmb / dm_cmb - THETA_STAR_OBS) / THETA_STAR_ERR) ** 2 \
                     - 0.5 * ((om_h2 - OMEGA_M_PLANCK) / OMEGA_M_ERR) ** 2
            chi_n = flrw_chi_vec(z_nodes, om0, 0.0, -1.0, 0.0)
            res_n = 5.0 * np.log10((1.0 + z_nodes) * (C_KM_S / H0) * chi_n / z_nodes)
            return sn_ll(res_n) + ll_bao + ll_cmb

    elif model_name == "w0waCDM":
        names = ["Om0", "w0", "wa", "H0"]
        bounds = [(0.15, 0.50), (-1.8, -0.2), (-3.0, 1.5), (55.0, 80.0)]

        def ll_fn(theta):
            om0, w0, wa, H0 = theta
            h = H0 / 100.0
            om_h2 = om0 * h * h
            rd = rs_eh98(om_h2)
            rs_cmb = rd * (RS_PHYS_PLANCK / RD_PHYS_PLANCK)
            pred_bao = flrw_bao_pred(z_bao, qty_bao, om0, 0.0, w0, wa, H0, rd)
            if pred_bao is None:
                return -1e30
            d_bao = obs_bao - pred_bao
            ll_bao = -0.5 * float(d_bao @ inv_cov_bao @ d_bao)
            dm_cmb = flrw_dm_zstar(om0, 0.0, w0, wa, H0)
            if np.isnan(dm_cmb):
                return -1e30
            ll_cmb = -0.5 * ((rs_cmb / dm_cmb - THETA_STAR_OBS) / THETA_STAR_ERR) ** 2 \
                     - 0.5 * ((om_h2 - OMEGA_M_PLANCK) / OMEGA_M_ERR) ** 2
            chi_n = flrw_chi_vec(z_nodes, om0, 0.0, w0, wa)
            if chi_n is None:
                return -1e30
            res_n = 5.0 * np.log10((1.0 + z_nodes) * (C_KM_S / H0) * chi_n / z_nodes)
            return sn_ll(res_n) + ll_bao + ll_cmb

    elif model_name in ("PS_VD_CCBH_MD14", "PS_VD_CCBH_hiZ"):
        names = ["Om_early", "sigma_0", "H0"]
        bounds = [(0.15, 0.50), (0.3, 3.5), (55.0, 80.0)]
        zp = 3.50 if model_name == "PS_VD_CCBH_hiZ" else 1.86

        def ll_fn(theta):
            om_e, s0, H0 = theta
            bg = solve_ps_vd_ccbh(om_e, H0, s0, z_peak=zp, n_iter=4)
            if bg is None:
                return -1e30
            pred_bao, th, om_h2, res_n = eval_generic_observables(bg, H0, om_e, z_bao, qty_bao, z_nodes)
            d_bao = obs_bao - pred_bao
            ll_bao = -0.5 * float(d_bao @ inv_cov_bao @ d_bao)
            ll_cmb = -0.5 * ((th - THETA_STAR_OBS) / THETA_STAR_ERR) ** 2 \
                     - 0.5 * ((om_h2 - OMEGA_M_PLANCK) / OMEGA_M_ERR) ** 2
            return sn_ll(res_n) + ll_bao + ll_cmb

    elif model_name == "VD_CCBH_7p":
        names = ["Om_early", "delta_k", "H0"]
        bounds = [(0.15, 0.50), (0.0, 2.5), (55.0, 80.0)]

        def ll_fn(theta):
            om_e, dk, H0 = theta
            bg = solve_vd_ccbh(om_e, H0, dk, z_v=0.70, z_peak=1.86, pbh_only=False, n_iter=4)
            if bg is None:
                return -1e30
            pred_bao, th, om_h2, res_n = eval_generic_observables(bg, H0, om_e, z_bao, qty_bao, z_nodes)
            d_bao = obs_bao - pred_bao
            ll_bao = -0.5 * float(d_bao @ inv_cov_bao @ d_bao)
            ll_cmb = -0.5 * ((th - THETA_STAR_OBS) / THETA_STAR_ERR) ** 2 \
                     - 0.5 * ((om_h2 - OMEGA_M_PLANCK) / OMEGA_M_ERR) ** 2
            return sn_ll(res_n) + ll_bao + ll_cmb

    elif model_name == "VD_PBH_8p":
        names = ["Om_early", "delta_k", "z_v", "H0"]
        bounds = [(0.15, 0.50), (0.0, 2.5), (0.15, 2.5), (55.0, 80.0)]

        def ll_fn(theta):
            om_e, dk, zv, H0 = theta
            bg = solve_vd_ccbh(om_e, H0, dk, z_v=zv, pbh_only=True)
            if bg is None:
                return -1e30
            pred_bao, th, om_h2, res_n = eval_generic_observables(bg, H0, om_e, z_bao, qty_bao, z_nodes)
            d_bao = obs_bao - pred_bao
            ll_bao = -0.5 * float(d_bao @ inv_cov_bao @ d_bao)
            ll_cmb = -0.5 * ((th - THETA_STAR_OBS) / THETA_STAR_ERR) ** 2 \
                     - 0.5 * ((om_h2 - OMEGA_M_PLANCK) / OMEGA_M_ERR) ** 2
            return sn_ll(res_n) + ll_bao + ll_cmb

    ndim = len(bounds)
    lo = np.array([b[0] for b in bounds])
    span = np.array([b[1] - b[0] for b in bounds])
    t_s = time.time()
    sampler = dynesty.NestedSampler(
        ll_fn, lambda u: lo + span * u, ndim=ndim, nlive=250,
        sample="rslice", slices=3, bootstrap=0, rstate=np.random.default_rng(42),
    )
    sampler.run_nested(dlogz=0.10, print_progress=False)
    elapsed = time.time() - t_s

    res = sampler.results
    logZ, logZ_err, max_ll = float(res.logz[-1]), float(res.logzerr[-1]), float(np.max(res.logl))
    weights = np.exp(res.logwt - res.logz[-1])
    post = {}
    for j, pname in enumerate(names):
        qs = dynesty.utils.quantile(res.samples[:, j], [0.16, 0.50, 0.84], weights=weights)
        post[pname] = [float(qs[1]), float(qs[2] - qs[1]), float(qs[1] - qs[0])]
    bic = -2.0 * max_ll + ndim * np.log(N_tot)
    return model_name, {
        "logZ": logZ, "logZ_err": logZ_err, "max_logL": max_ll, "BIC": bic,
        "k_cosmo": ndim, "N_tot": N_tot, "elapsed_s": round(elapsed, 2), "posteriors": post,
    }


def main():
    t0 = time.time()
    zhd, zhel, mu, inv_cov = load_des_sn5yr()
    z_bao, obs_bao, qty_bao, cov_bao = load_desi_dr2()
    inv_cov_bao = np.linalg.inv(cov_bao)
    print(f"Loaded DES-SN5YR Dovekie: N={len(mu)} SNe Ia, z in [{zhd.min():.4f}, {zhd.max():.4f}]")

    models = ["Flat_LCDM", "w0waCDM", "PS_VD_CCBH_MD14", "PS_VD_CCBH_hiZ", "VD_CCBH_7p", "VD_PBH_8p"]
    with ProcessPoolExecutor(
        max_workers=6,
        initializer=_init_worker,
        initargs=(zhd, zhel, mu, inv_cov, z_bao, obs_bao, qty_bao, cov_bao),
    ) as ex:
        results_list = list(ex.map(_run_one, models))

    out = {"des5yr_desi_planck": {}, "multishot_verification": {}}
    for m, res in results_list:
        out["des5yr_desi_planck"][m] = res

    z0 = out["des5yr_desi_planck"]["Flat_LCDM"]["logZ"]
    b0 = out["des5yr_desi_planck"]["Flat_LCDM"]["BIC"]
    M_grid, sig_grid, R_grid = camb_sigma_of_M()

    print("\n=== Task 13: DES-SN5YR (Dovekie 1820 SNe) + DESI DR2 + Planck (theta_* & omega_m) ===")
    for m in models:
        v = out["des5yr_desi_planck"][m]
        p = v["posteriors"]
        extra = ", ".join(f"{k}={p[k][0]:.3f}" for k in p)
        print(f"  [{m:16s}] k={v['k_cosmo']} ({v['elapsed_s']:4.1f}s) logZ={v['logZ']:8.2f}+-{v['logZ_err']:.2f} | "
              f"d_lnZ={v['logZ']-z0:+6.2f} | d_BIC={v['BIC']-b0:+6.2f} | {extra}")

    # Verify Full CAMB 215-bin CMB + DESI DR2 + 32 Cosmic Chronometers H(z) + 8-pt RSD
    planck_binned = load_planck_binned()
    print("\n=== Full Multi-Probe Verification (CAMB 215-bin CMB + DESI + 32 CC H(z) + 8-pt RSD) ===")
    for m in models:
        p = out["des5yr_desi_planck"][m]["posteriors"]
        H0 = p["H0"][0]
        h = H0 / 100.0
        extra_meta = {}
        if m == "Flat_LCDM":
            om_e = p["Om0"][0]
            dm_star = flrw_dm_zstar(om_e, 0.0, -1.0, 0.0, H0)
            E_fn = lambda u, o=om_e: np.sqrt(o * np.exp(3*u) + (1.0 - o))
            Om_fn = lambda u, o=om_e: o * np.exp(3*u) / (E_fn(u)**2)
            bao_fn = lambda rd, o=om_e: flrw_bao_pred(z_bao, qty_bao, o, 0.0, -1.0, 0.0, H0, rd)
        elif m == "w0waCDM":
            om_e, w0, wa = p["Om0"][0], p["w0"][0], p["wa"][0]
            dm_star = flrw_dm_zstar(om_e, 0.0, w0, wa, H0)
            E_fn = lambda u, o=om_e, W0=w0, Wa=wa: np.sqrt(o * np.exp(3*u) + (1.0 - o) * np.exp(3*(1+W0+Wa)*u - 3*Wa*(1-np.exp(-u))))
            Om_fn = lambda u, o=om_e, W0=w0, Wa=wa: o * np.exp(3*u) / (E_fn(u)**2)
            bao_fn = lambda rd, o=om_e, W0=w0, Wa=wa: flrw_bao_pred(z_bao, qty_bao, o, 0.0, W0, Wa, H0, rd)
        else:
            om_e = p["Om_early"][0]
            if m in ("PS_VD_CCBH_MD14", "PS_VD_CCBH_hiZ"):
                zp = 3.50 if m == "PS_VD_CCBH_hiZ" else 1.86
                s0 = p["sigma_0"][0]
                bg = solve_ps_vd_ccbh(om_e, H0, s0, z_peak=zp, n_iter=5)
                extra_meta["M_vir_Msun"] = float(np.interp(s0, sig_grid[::-1], M_grid[::-1]))
                extra_meta["f_vir_0"] = float(bg["f_vir"][0])
            elif m == "VD_CCBH_7p":
                bg = solve_vd_ccbh(om_e, H0, p["delta_k"][0], z_v=0.70, z_peak=1.86, pbh_only=False)
            elif m == "VD_PBH_8p":
                bg = solve_vd_ccbh(om_e, H0, p["delta_k"][0], z_v=p["z_v"][0], pbh_only=True)
            extra_meta["f_dep_matter"] = bg["f_dep_tot"]
            dm_star = (C_KM_S / H0) * float(np.interp(np.log1p(Z_STAR), _U_GRID, bg["chi"]))
            E_fn = lambda u, b=bg: np.interp(u, _U_GRID, b["E"])
            Om_fn = lambda u, b=bg: (np.interp(u, _U_GRID, b["Om_m_z"]) * np.exp(3*u)) / (np.interp(u, _U_GRID, b["E"])**2)
            def bao_fn(rd, b=bg):
                ub = np.log1p(z_bao)
                dm = (C_KM_S / (H0 * rd)) * np.interp(ub, _U_GRID, b["chi"])
                dh = (C_KM_S / (H0 * rd)) / np.interp(ub, _U_GRID, b["E"])
                return np.array([dm[i] if q == "DM_over_rs" else (dh[i] if q == "DH_over_rs" else (z_bao[i]*dm[i]**2*dh[i])**(1/3)) for i, q in enumerate(qty_bao)])

        om_h2 = om_e * h * h
        H0_eff = solve_H0_eff_for_DM(OMBH2_BBN, om_h2 - OMBH2_BBN, dm_star, tau=0.0544)
        sp = compute_cmb_spectra(H0_eff, OMBH2_BBN, om_h2 - OMBH2_BBN, As=2.10e-9, ns=0.9649, tau=0.0544)
        chi2_cmb = evaluate_planck_chi2(sp, planck_binned)
        rd_camb = sp["derived"]["rdrag"]
        pred_b = bao_fn(rd_camb)
        chi2_desi = float((obs_bao - pred_b) @ inv_cov_bao @ (obs_bao - pred_b))
        # 32 Cosmic Chronometers H(z)
        hz_pred = H0 * E_fn(np.log1p(CC_Z))
        chi2_cc = float(np.sum(((CC_HZ - hz_pred) / CC_ERR) ** 2))
        rsd = compute_rsd_growth_chi2(E_fn, Om_fn)

        out["multishot_verification"][m] = {
            "omega_m_early": float(om_h2), "rdrag_CAMB_Mpc": float(rd_camb),
            "chi2_CMB_215": chi2_cmb["chi2_total"], "chi2_DESI_13pt": chi2_desi,
            "chi2_CC_32pt": chi2_cc, **rsd, **extra_meta,
        }
        mvir_s = f" | M_vir={extra_meta['M_vir_Msun']:.2e}" if "M_vir_Msun" in extra_meta else ""
        print(f"  [{m:16s}] CMB={chi2_cmb['chi2_total']:.1f}/215 | DESI={chi2_desi:.2f} | CC(32)={chi2_cc:.2f} | "
              f"S8={rsd['S8']:.3f} (RSD={rsd['chi2_RSD_8pt']:.2f}){mvir_s}")

    os.makedirs("results", exist_ok=True)
    with open("results/task13_des5yr_chronometers.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved results/task13_des5yr_chronometers.json in {time.time() - t0:.1f}s.")


if __name__ == "__main__":
    main()
