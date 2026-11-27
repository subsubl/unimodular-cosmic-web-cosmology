"""
Task 11: Virialization-Decoupled Cosmologically Coupled Black Holes (VD-CCBH)
and Primordial Black Hole (VD-PBH) Models — Unifying Tidal-Torque Wall
Virialization with Lambda_bare = 0 Dark Energy.

Physical Mechanism:
  - At early times (z >> 1), Lambda_bare = 0 and the universe is exact flat FLRW
    (omega_m = 0.1424, r_d = 147.1 Mpc -> exact Planck 2018 TT+TE+EE fit).
  - Black holes embedded in the unvirialized expanding flow couple at k = 3
    (M_BH ~ a^3), giving massive (1+z_f)^3 leverage so only ~1-5% of baryons
    (or < 0.01% PBHs) are needed to generate Omega_BH,0 ~ 0.70.
  - At late times (z < z_v ~ 0.5-1.5), adiabatic tidal torque virializes the
    cosmic web walls; BHs residing inside virialized, non-expanding walls
    partially decouple from the Hubble flow, suppressing their effective
    coupling exponent smoothly below 3:
        k(z) = 3 - Delta_k / [1 + (z / z_v)^2],   Delta_k in [0, 2.5].
  - Exact energy conservation in u = ln(1+z):
        d(Om_BH)/du - [3 - k(u)] Om_BH = -C_xi * (1+z)^3 * psi(z) / E(z),
        d(Om_m)/du  = +C_xi * psi(z) / E(z).

Models tested (all Lambda_bare = 0, strictly NEC-satisfying k(z) <= 3):
  1. VD_CCBH_7p  (k=7, 1 fewer param than w0waCDM): fixed MD14 SFRD (z_p=1.86)
     and fixed wall-virialization scale z_v=0.70; free Delta_k.
  2. VD_CCBH_8p  (k=8, same param count as w0waCDM): fixed MD14 SFRD, free
     (Delta_k, z_v).
  3. VD_CCBH_hiZ (k=8): high-z Pop III / JWST BH formation (z_p=3.5 fixed),
     free (Delta_k, z_v) — drives f_dep down to ~1-2%!
  4. VD_PBH_8p   (k=8): primordial BHs (psi=0 at z<20, f_dep ~ 0%), coupling
     k=3 at z >> z_v and decoupling to 3 - Delta_k at z < z_v (pure thawing).

Confronted via full dynesty nested sampling on Pantheon+ P+1690 (z_min=0.055 &
0.075) + DESI DR2 13-pt + Planck (theta_* & omega_m), plus exact CAMB 2.0.5
215-bin TT+TE+EE and 8-pt RSD f*sigma_8 verification!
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
from scipy import integrate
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
    _Z1_GRID,
    OMEGA_M_PLANCK,
    OMEGA_M_ERR,
    OMEGA_R_WALL,
    Z_STAR,
    sfrd_md14,
    eval_generic_observables,
    compute_rsd_growth_chi2,
)


def solve_vd_ccbh(om_m_early, H0, delta_k, z_v=0.70, z_peak=1.86, pbh_only=False, n_iter=5):
    """
    Exact Virialization-Decoupled CCBH / PBH background solver.
    k(z) = 3 - delta_k / (1 + (z / z_v)^2).
    Integrating factor: Phi(u) = exp(-int_0^u [3 - k(s)] ds).
    """
    h = H0 / 100.0
    or0 = OMEGA_R_WALL / (h * h)
    if om_m_early <= 0.05 or om_m_early >= 0.95 or delta_k < 0.0 or delta_k > 2.8 or z_v <= 0.05:
        return None

    three_minus_k = delta_k / (1.0 + (_Z_GRID / z_v) ** 2)
    int_3mk = integrate.cumulative_trapezoid(three_minus_k, _U_GRID, initial=0.0)
    phi = np.exp(-int_3mk)

    if pbh_only:
        # Pure primordial BHs formed at z >> 10: f_dep = 0 at z < 1090,
        # Om_BH(z) = (1 - om_m_early - or0) / Phi(u) = Om_BH0 * exp(+int_0^u [3-k(s)] ds)
        Om_bh0 = 1.0 - om_m_early - or0
        if Om_bh0 <= 0.01:
            return None
        Om_bh_z = Om_bh0 / phi
        Om_m_z = np.full_like(_Z_GRID, om_m_early)
        E2 = Om_m_z * (_Z1_GRID ** 3) + or0 * (_Z1_GRID ** 4) + Om_bh_z
        if np.any(E2 <= 0):
            return None
        E = np.sqrt(E2)
        chi = integrate.cumulative_trapezoid(_Z1_GRID / E, _U_GRID, initial=0.0)
        return {
            "E": E, "chi": chi, "Om_m_z": Om_m_z, "Om_bh_z": Om_bh_z,
            "Om_m0": float(om_m_early), "Om_bh0": float(Om_bh0), "f_dep_tot": 0.0,
        }

    psi = sfrd_md14(_Z_GRID, z_peak=z_peak)
    E = np.sqrt(om_m_early * (_Z1_GRID ** 3) + or0 * (_Z1_GRID ** 4) + (1.0 - om_m_early - or0))
    for _ in range(n_iter):
        f_bh = phi * (_Z1_GRID ** 3) * psi / E
        f_dep = psi / E
        I_bh_raw = integrate.cumulative_trapezoid(f_bh[::-1], _U_GRID[::-1], initial=0.0)[::-1] * (-1.0)
        I_bh = I_bh_raw / phi
        I_dep = integrate.cumulative_trapezoid(f_dep[::-1], _U_GRID[::-1], initial=0.0)[::-1] * (-1.0)
        denom = I_bh[0] - I_dep[0]
        if denom <= 0:
            return None
        C_xi = (1.0 - om_m_early - or0) / denom
        Om_m_z = om_m_early - C_xi * I_dep
        Om_bh_z = C_xi * I_bh
        if np.any(Om_m_z <= 0.01):
            return None
        E2 = Om_m_z * (_Z1_GRID ** 3) + or0 * (_Z1_GRID ** 4) + Om_bh_z
        if np.any(E2 <= 0):
            return None
        E = np.sqrt(E2)

    chi = integrate.cumulative_trapezoid(_Z1_GRID / E, _U_GRID, initial=0.0)
    return {
        "E": E, "chi": chi, "Om_m_z": Om_m_z, "Om_bh_z": Om_bh_z,
        "Om_m0": float(Om_m_z[0]), "Om_bh0": float(Om_bh_z[0]),
        "f_dep_tot": float(C_xi * I_dep[0] / om_m_early),
    }


_G = {}


def _init_worker(zcmb, zhel, mB, x1, c, COVd, z_bao, obs_bao, qty_bao, cov_bao):
    _G.update({
        "zcmb": zcmb, "zhel": zhel, "mB": mB, "x1": x1, "c": c, "COVd": COVd,
        "z_bao": z_bao, "obs_bao": obs_bao, "qty_bao": qty_bao, "cov_bao": cov_bao,
    })


def _run_one(args):
    warnings.filterwarnings("error", category=UserWarning, module="dynesty")
    z_min, model_name = args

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

    if model_name == "VD_CCBH_7p":
        names = ["Om_early", "delta_k", "H0", "alpha", "beta", "M", "log10_VM"]
        bounds = [(0.15, 0.50), (0.0, 2.5), (55.0, 80.0), (0.0, 1.0), (0.0, 7.0), (-20.3, -18.3), (-10.0, 4.0)]

        def get_bg(theta):
            return solve_vd_ccbh(theta[0], theta[2], theta[1], z_v=0.70, z_peak=1.86, pbh_only=False)
        idx_H0, idx_sn = 2, 3

    elif model_name == "VD_CCBH_8p":
        names = ["Om_early", "delta_k", "z_v", "H0", "alpha", "beta", "M", "log10_VM"]
        bounds = [(0.15, 0.50), (0.0, 2.5), (0.15, 2.5), (55.0, 80.0), (0.0, 1.0), (0.0, 7.0), (-20.3, -18.3), (-10.0, 4.0)]

        def get_bg(theta):
            return solve_vd_ccbh(theta[0], theta[3], theta[1], z_v=theta[2], z_peak=1.86, pbh_only=False)
        idx_H0, idx_sn = 3, 4

    elif model_name == "VD_CCBH_hiZ":
        names = ["Om_early", "delta_k", "z_v", "H0", "alpha", "beta", "M", "log10_VM"]
        bounds = [(0.15, 0.50), (0.0, 2.5), (0.15, 2.5), (55.0, 80.0), (0.0, 1.0), (0.0, 7.0), (-20.3, -18.3), (-10.0, 4.0)]

        def get_bg(theta):
            return solve_vd_ccbh(theta[0], theta[3], theta[1], z_v=theta[2], z_peak=3.50, pbh_only=False)
        idx_H0, idx_sn = 3, 4

    elif model_name == "VD_PBH_8p":
        names = ["Om_early", "delta_k", "z_v", "H0", "alpha", "beta", "M", "log10_VM"]
        bounds = [(0.15, 0.50), (0.0, 2.5), (0.15, 2.5), (55.0, 80.0), (0.0, 1.0), (0.0, 7.0), (-20.3, -18.3), (-10.0, 4.0)]

        def get_bg(theta):
            return solve_vd_ccbh(theta[0], theta[3], theta[1], z_v=theta[2], pbh_only=True)
        idx_H0, idx_sn = 3, 4

    ndim = len(bounds)
    lo = np.array([b[0] for b in bounds])
    span = np.array([b[1] - b[0] for b in bounds])

    def ll_fn(theta):
        bg = get_bg(theta)
        if bg is None:
            return -1e30
        om_e = theta[0]
        H0 = theta[idx_H0]
        alpha, beta, M, lvm = theta[idx_sn:]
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
        ll_fn, lambda u: lo + span * u, ndim=ndim, nlive=200,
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
    bic = -2.0 * max_ll + ndim * np.log(N_tot)
    return z_min, model_name, {
        "logZ": logZ, "logZ_err": logZ_err, "max_logL": max_ll, "BIC": bic,
        "k": ndim, "N_tot": N_tot, "elapsed_s": round(elapsed, 2), "posteriors": post,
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

    models = ["VD_CCBH_7p", "VD_CCBH_8p", "VD_CCBH_hiZ", "VD_PBH_8p"]
    tasks = [(zc, m) for zc in [0.055, 0.075] for m in models]

    print(f"Running {len(tasks)} Virialization-Decoupled CCBH/PBH tasks across 8 workers...")
    with ProcessPoolExecutor(
        max_workers=8,
        initializer=_init_worker,
        initargs=(zcmb, zhel, mB, x1, c, COVd, z_bao, obs_bao, qty_bao, cov_bao),
    ) as ex:
        results_list = list(ex.map(_run_one, tasks))

    out = {"zmin_0.055": {}, "zmin_0.075": {}, "camb_and_rsd_verification": {}}
    for zc, m, res in results_list:
        out[f"zmin_{zc:.3f}"][m] = res
        z0 = t9[f"zmin_{zc:.3f}"]["Flat_LCDM"]["logZ"]
        b0 = t9[f"zmin_{zc:.3f}"]["Flat_LCDM"]["BIC"]
        p = res["posteriors"]
        extra = ", ".join(f"{k}={p[k][0]:.3f}" for k in list(p.keys())[:-4])
        print(f"[z_min={zc:.3f} {m:12s}] k={res['k']} ({res['elapsed_s']:5.1f}s) logZ={res['logZ']:.2f}+-{res['logZ_err']:.2f} | "
              f"d_lnZ={res['logZ']-z0:+.2f} | d_BIC={res['BIC']-b0:+.2f} | {extra}")

    planck_binned = load_planck_binned()
    print("\n=== Full CAMB 215-Bin Planck TT+TE+EE & Exact RSD Verification (z_min=0.055 medians) ===")
    for m in models:
        p = out["zmin_0.055"][m]["posteriors"]
        om_e = p["Om_early"][0]
        dk = p["delta_k"][0]
        zv = 0.70 if m == "VD_CCBH_7p" else p["z_v"][0]
        zp = 3.50 if m == "VD_CCBH_hiZ" else 1.86
        H0 = p["H0"][0]
        bg = solve_vd_ccbh(om_e, H0, dk, z_v=zv, z_peak=zp, pbh_only=(m == "VD_PBH_8p"))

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

        out["camb_and_rsd_verification"][m] = {
            "omega_m_early": float(om_h2),
            "rdrag_CAMB_Mpc": float(rd_camb),
            "100_theta_star_CAMB": float(100.0 * sp["derived"]["rstar"] / dm_star),
            "chi2_CMB_215": chi2_cmb["chi2_total"],
            "chi2_DESI_13pt_CAMB_rd": chi2_desi,
            "f_dep_matter": bg["f_dep_tot"],
            "w_eff_z0": w0_e, "w_eff_z1": w1_e, "w_eff_z2": w2_e,
            **rsd,
        }
        print(f"  [{m:12s}] om_m={om_h2:.4f} | r_d={rd_camb:.2f} | CMB={chi2_cmb['chi2_total']:.1f}/215 | "
              f"DESI={chi2_desi:.2f} | S8={rsd['S8']:.3f} (RSD={rsd['chi2_RSD_8pt']:.2f}) | "
              f"f_dep={bg['f_dep_tot']*100:.2f}% | w_eff(0,1,2)=({w0_e:.2f},{w1_e:.2f},{w2_e:.2f})")

    with open("results/task11_virial_decoupled_ccbh.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved results/task11_virial_decoupled_ccbh.json in {time.time() - t0:.1f}s.")


if __name__ == "__main__":
    main()
