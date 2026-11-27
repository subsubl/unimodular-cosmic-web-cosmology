"""
Task 10: Joint (k_coup, z_peak) Cosmologically Coupled Black Holes (CCBH, Lambda = 0)
Testing whether high-z (Pop III / JWST) BH formation (z_peak in [1.0, 8.0]) with
NEC-satisfying coupling k_coup in [0.5, 3.0] can simultaneously:
  1. Beat Flat LCDM decisively on P+1690 + DESI DR2 13-pt + Planck 2018 (theta_* & omega_m),
  2. Fit full 215-bin Planck 2018 TT+TE+EE (CAMB 2.0.5) & DESI DR2 BAO,
  3. Stay strictly within the BBN baryon budget (f_dep <= Omega_b/Omega_m = 0.157), AND
  4. Match 8-pt SDSS/BOSS/eBOSS RSD f*sigma_8 growth (S_8 ~ 0.76-0.80, chi2_RSD ~ 7-9).

Tests two models (k=8, same parameter count as w0waCDM, Lambda_bare = 0, NEC-satisfying):
  - CCBH_kz        : free (Om_early, k_coup, z_peak, H0) + SALT2 nuisance
  - CCBH_kz_baryon : same, with hard physical prior f_dep <= 0.157 (baryon-only BH formation)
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
import pandas as pd
import dynesty

sys.path.insert(0, os.path.dirname(__file__))
from task1_desi_dr2 import load_desi_dr2, C_KM_S
from task2_pantheon_sweep import FastDiracLikelihood, FastMuInterp
from task3_joint_sampler import build_cheb_basis, THETA_STAR_OBS, THETA_STAR_ERR
from task7_cmb_boltzmann import (
    load_planck_binned,
    solve_H0_eff_for_DM,
    compute_cmb_spectra,
    evaluate_planck_chi2,
    OMBH2_BBN,
)
from task9_beyond_lcdm_challengers import (
    _U_GRID,
    _Z_GRID,
    OMEGA_M_PLANCK,
    OMEGA_M_ERR,
    Z_STAR,
    solve_ccbh_background,
    eval_generic_observables,
    compute_rsd_growth_chi2,
)

BARYON_FRAC_MAX = 0.157  # Planck BBN Omega_b / Omega_m

_G = {}


def _init_worker(zcmb, zhel, mB, x1, c, COVd, z_bao, obs_bao, qty_bao, cov_bao):
    _G.update({
        "zcmb": zcmb, "zhel": zhel, "mB": mB, "x1": x1, "c": c, "COVd": COVd,
        "z_bao": z_bao, "obs_bao": obs_bao, "qty_bao": qty_bao, "cov_bao": cov_bao,
    })


def _run_one(args):
    warnings.filterwarnings("error", category=UserWarning, module="dynesty")
    z_min, model_name = args
    baryon_only = (model_name == "CCBH_kz_baryon")

    zcmb_all = _G["zcmb"]
    imin = int(np.argmax(zcmb_all >= z_min))
    N_sn = len(zcmb_all) - imin
    sub_cov = _G["COVd"][3 * imin:, 3 * imin:]
    zcmb, zhel = zcmb_all[imin:], _G["zhel"][imin:]
    mB, x1, c = _G["mB"][imin:], _G["x1"][imin:], _G["c"][imin:]

    dummy = FastMuInterp(np.array([0.5, 0.8]), np.zeros((2, N_sn)))
    base_ll = FastDiracLikelihood(mB, x1, c, sub_cov, dummy)
    QT, lam, const_log = base_ll.QT, base_ll.lam, base_ll.const_log
    q_mB, q_1, q_x1, q_c = QT @ mB, QT @ np.ones(N_sn), QT @ x1, QT @ c
    z_nodes, L = build_cheb_basis(zcmb, n_nodes=16)
    q_kin = QT @ (5.0 * np.log10(zcmb * (1.0 + zhel) / (1.0 + zcmb)) + 25.0)
    QT_LT = np.ascontiguousarray(QT @ L.T)

    z_bao, obs_bao, qty_bao = _G["z_bao"], _G["obs_bao"], _G["qty_bao"]
    inv_cov_bao = np.linalg.inv(_G["cov_bao"])
    N_tot = N_sn + len(obs_bao) + 2

    names = ["Om_early", "k_coup", "z_peak", "H0", "alpha", "beta", "M", "log10_VM"]
    bounds = [
        (0.15, 0.50), (0.5, 3.0), (1.0, 8.0), (55.0, 80.0),
        (0.0, 1.0), (0.0, 7.0), (-20.3, -18.3), (-10.0, 4.0),
    ]
    lo = np.array([b[0] for b in bounds])
    span = np.array([b[1] - b[0] for b in bounds])

    def ll_fn(theta):
        om_e, kc, zp, H0, alpha, beta, M, lvm = theta
        bg = solve_ccbh_background(om_e, H0, z_peak=zp, k_coup=kc, n_iter=4)
        if bg is None:
            return -1e30
        if baryon_only and bg["f_dep_tot"] > BARYON_FRAC_MAX:
            return -1e30
        pred_bao, th, om_h2, res_n = eval_generic_observables(bg, H0, om_e, z_bao, qty_bao, z_nodes)
        d_bao = obs_bao - pred_bao
        ll_bao = -0.5 * float(d_bao @ inv_cov_bao @ d_bao)
        ll_cmb = -0.5 * ((th - THETA_STAR_OBS) / THETA_STAR_ERR) ** 2 \
                 - 0.5 * ((om_h2 - OMEGA_M_PLANCK) / OMEGA_M_ERR) ** 2
        q_mu = q_kin + QT_LT @ res_n
        proj = q_mB - q_mu - M * q_1 + alpha * q_x1 - beta * q_c
        denom = lam + 10.0 ** lvm
        ll_sn = -0.5 * (const_log + np.sum(np.log(denom)) + np.sum((proj**2) / denom))
        return ll_sn + ll_bao + ll_cmb

    t_s = time.time()
    sampler = dynesty.NestedSampler(
        ll_fn, lambda u: lo + span * u, ndim=8, nlive=200,
        sample="rslice", slices=3, bootstrap=0, rstate=np.random.default_rng(42),
    )
    sampler.run_nested(dlogz=0.15, print_progress=False)
    elapsed = time.time() - t_s

    res = sampler.results
    logZ, logZ_err, max_ll = float(res.logz[-1]), float(res.logzerr[-1]), float(np.max(res.logl))
    weights = np.exp(res.logwt - res.logz[-1])
    post = {}
    for j, pname in enumerate(names):
        qs = dynesty.utils.quantile(res.samples[:, j], [0.16, 0.50, 0.84], weights=weights)
        post[pname] = [float(qs[1]), float(qs[2] - qs[1]), float(qs[1] - qs[0])]
    bic = -2.0 * max_ll + 8 * np.log(N_tot)
    return z_min, model_name, {
        "logZ": logZ, "logZ_err": logZ_err, "max_logL": max_ll, "BIC": bic,
        "k": 8, "N_tot": N_tot, "elapsed_s": round(elapsed, 2), "posteriors": post,
    }


def main():
    t0 = time.time()
    df = pd.read_csv("data/zenodo_12729746/full_input.csv")
    if "Unnamed: 0" in df.columns:
        df = df.drop(columns=["Unnamed: 0"])
    order = np.argsort(df["zCMB"].to_numpy())
    df = df.iloc[order].reset_index(drop=True)
    COVd = np.load("data/zenodo_12729746/PP_1690_COVd.npy")
    ind3 = np.column_stack([3 * order, 3 * order + 1, 3 * order + 2]).ravel()
    COVd = COVd[np.ix_(ind3, ind3)]

    zcmb, zhel = df["zCMB"].to_numpy(), df["zHEL"].to_numpy()
    mB, x1, c = df["mB"].to_numpy(), df["x1"].to_numpy(), df["c"].to_numpy()
    z_bao, obs_bao, qty_bao, cov_bao = load_desi_dr2()
    inv_cov_bao = np.linalg.inv(cov_bao)

    with open("results/task9_beyond_lcdm_challengers.json") as f:
        t9 = json.load(f)

    models = ["CCBH_kz", "CCBH_kz_baryon"]
    tasks = [(zc, m) for zc in [0.055, 0.075] for m in models]

    print(f"Running {len(tasks)} joint (k_coup, z_peak) CCBH nested-sampling tasks across 4 workers...")
    with ProcessPoolExecutor(
        max_workers=4,
        initializer=_init_worker,
        initargs=(zcmb, zhel, mB, x1, c, COVd, z_bao, obs_bao, qty_bao, cov_bao),
    ) as ex:
        results_list = list(ex.map(_run_one, tasks))

    for zc, m, res in results_list:
        t9[f"zmin_{zc:.3f}"][m] = res
        z0 = t9[f"zmin_{zc:.3f}"]["Flat_LCDM"]["logZ"]
        b0 = t9[f"zmin_{zc:.3f}"]["Flat_LCDM"]["BIC"]
        p = res["posteriors"]
        print(f"[z_min={zc:.3f} {m:14s}] ({res['elapsed_s']:5.1f}s) logZ={res['logZ']:.2f}+-{res['logZ_err']:.2f} | "
              f"d_lnZ={res['logZ']-z0:+.2f} | d_BIC={res['BIC']-b0:+.2f} | "
              f"Om_e={p['Om_early'][0]:.3f}, k={p['k_coup'][0]:.3f}, z_p={p['z_peak'][0]:.2f}, H0={p['H0'][0]:.2f}")

    # Full CAMB 215-bin CMB + DESI + exact Om_m(z) RSD verification at z_min=0.055 medians
    planck_binned = load_planck_binned()
    print("\n=== Full CAMB 215-Bin Planck TT+TE+EE & Exact RSD Verification (z_min=0.055 medians) ===")
    for m in models:
        p = t9["zmin_0.055"][m]["posteriors"]
        om_e, kc, zp, H0 = p["Om_early"][0], p["k_coup"][0], p["z_peak"][0], p["H0"][0]
        bg = solve_ccbh_background(om_e, H0, z_peak=zp, k_coup=kc, n_iter=5)
        dm_star = (C_KM_S / H0) * float(np.interp(np.log1p(Z_STAR), _U_GRID, bg["chi"]))
        om_h2 = om_e * ((H0 / 100.0) ** 2)
        H0_eff = solve_H0_eff_for_DM(OMBH2_BBN, om_h2 - OMBH2_BBN, dm_star, tau=0.0544)
        sp = compute_cmb_spectra(H0_eff, OMBH2_BBN, om_h2 - OMBH2_BBN, As=2.10e-9, ns=0.9649, tau=0.0544)
        chi2_cmb = evaluate_planck_chi2(sp, planck_binned)
        rd_camb = sp["derived"]["rdrag"]
        ub = np.log1p(z_bao)
        dm = (C_KM_S / (H0 * rd_camb)) * np.interp(ub, _U_GRID, bg["chi"])
        dh = (C_KM_S / (H0 * rd_camb)) / np.interp(ub, _U_GRID, bg["E"])
        pred_b = np.array([
            dm[i] if q == "DM_over_rs" else (dh[i] if q == "DH_over_rs" else (z_bao[i] * dm[i]**2 * dh[i])**(1/3))
            for i, q in enumerate(qty_bao)
        ])
        chi2_desi = float((obs_bao - pred_b) @ inv_cov_bao @ (obs_bao - pred_b))
        rsd = compute_rsd_growth_chi2(
            lambda u, b=bg: np.interp(u, _U_GRID, b["E"]),
            lambda u, b=bg: (np.interp(u, _U_GRID, b["Om_m_z"]) * np.exp(3.0 * u)) / (np.interp(u, _U_GRID, b["E"]) ** 2),
        )
        w_eff = -1.0 + (1.0 / 3.0) * np.gradient(np.log(np.maximum(bg["Om_bh_z"], 1e-30)), _U_GRID)
        w0_e = float(w_eff[0])
        w1_e = float(np.interp(np.log(2.0), _U_GRID, w_eff))
        w2_e = float(np.interp(np.log(3.0), _U_GRID, w_eff))

        t9["camb_and_rsd_verification"][m] = {
            "omega_m_early": float(om_h2),
            "rdrag_CAMB_Mpc": float(rd_camb),
            "100_theta_star_CAMB": float(100.0 * sp["derived"]["rstar"] / dm_star),
            "chi2_CMB_215": chi2_cmb["chi2_total"],
            "chi2_DESI_13pt_CAMB_rd": chi2_desi,
            "f_dep_matter": bg["f_dep_tot"],
            "w_eff_z0": w0_e, "w_eff_z1": w1_e, "w_eff_z2": w2_e,
            **rsd,
        }
        print(f"  [{m:14s}] om_m={om_h2:.4f} | r_d={rd_camb:.2f} | CMB={chi2_cmb['chi2_total']:.1f}/215 | "
              f"DESI={chi2_desi:.2f} | S8={rsd['S8']:.3f} (RSD={rsd['chi2_RSD_8pt']:.2f}) | "
              f"f_dep={bg['f_dep_tot']*100:.2f}% | w_eff(0,1,2)=({w0_e:.2f},{w1_e:.2f},{w2_e:.2f})")

    with open("results/task9_beyond_lcdm_challengers.json", "w") as f:
        json.dump(t9, f, indent=2)
    print(f"\nUpdated results/task9_beyond_lcdm_challengers.json in {time.time() - t0:.1f}s.")


if __name__ == "__main__":
    main()
