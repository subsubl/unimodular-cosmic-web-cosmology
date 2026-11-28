"""
Task 21: Grand Rival-Model Graveyard & Head-to-Head Cosmological Shootout.

Confronts Matic Subelj's 1-extra-parameter virialization-decoupled law
(PS-VD-CCBH, Lambda_bare = 0, k_cosmo = 3) head-to-head against 9 rival
Lambda = 0 and Lambda != 0 cosmologies across BOTH independent joint datasets:
  Dataset I  (N = 1,867): DES-SN5YR Dovekie (1,820 SNe, full STAT+SYS) +
                          DESI DR2 (13 BAO) + Planck (theta_*, omega_m) + 32 CC
  Dataset II (N = 1,079): Pantheon+ P+1690 (z >= 0.055, 1,032 SNe, 3N x 3N SALT2) +
                          DESI DR2 (13 BAO) + Planck (theta_*, omega_m) + 32 CC

Models tested:
  1. Flat_LCDM          (k_cosmo=2, Lambda != 0): baseline
  2. Rh_ct_late_only    (k_cosmo=2, Lambda = 0) : Melia coasting E(z)=1+z (generously given free r_d & zero CMB penalty!)
  3. oCDM_no_Lambda     (k_cosmo=2, Lambda = 0) : Pure open matter universe (Omega_k0 = 1 - Omega_m0)
  4. DGP_self_accel     (k_cosmo=2, Lambda = 0) : Dvali-Gabadadze-Porrati self-accelerating braneworld
  5. CCBH_univ_k3       (k_cosmo=2, Lambda = 0) : Unvirialized constant k=3 CCBH (MD14 SFRD)
  6. oLCDM_curved       (k_cosmo=3, Lambda != 0): Non-flat curved LambdaCDM (Omega_k0 free)
  7. wCDM_const_w       (k_cosmo=3, DE fluid)   : Constant-w quintessence/phantom (same k as PS-VD-CCBH!)
  8. GCG_unified        (k_cosmo=3, Lambda = 0) : Unified Generalized Chaplygin Gas (Bento+02, freezing fluid)
  9. w0waCDM_CPL        (k_cosmo=4, phantom)    : Chevallier-Polarski-Linder evolving dark energy
 10. PS_VD_CCBH_MD14    (k_cosmo=3, Lambda = 0) : Virialization-decoupled coupling (MD14 z_p=1.86)
 11. PS_VD_CCBH_hiZ     (k_cosmo=3, Lambda = 0) : Virialization-decoupled coupling (Pop III/JWST z_p=3.50)
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import pandas as pd
from scipy import integrate, optimize

sys.path.insert(0, os.path.dirname(__file__))
from task1_desi_dr2 import load_desi_dr2, C_KM_S
from task2_pantheon_sweep import FastDiracLikelihood, FastMuInterp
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
from task7_cmb_boltzmann import OMBH2_BBN
from task9_beyond_lcdm_challengers import (
    _U_GRID,
    _Z_GRID,
    _Z1_GRID,
    OMEGA_M_PLANCK,
    OMEGA_M_ERR,
    OMEGA_R_WALL,
    Z_STAR,
    solve_ccbh_background,
    eval_generic_observables,
)
from task12_gr_virial_ccbh_astrophysics import solve_ps_vd_ccbh
from task13_des5yr_chronometers_lensing import load_des_sn5yr, CC_Z, CC_HZ, CC_ERR


def solve_dgp_background(om_m0, H0):
    """Exact flat self-accelerating DGP braneworld background (Lambda = 0)."""
    if not (0.05 < om_m0 < 0.90 and 50.0 < H0 < 85.0):
        return None
    h = H0 / 100.0
    or0 = OMEGA_R_WALL / (h * h)
    sqrt_orc = 0.5 * (1.0 - om_m0 - or0)
    if sqrt_orc <= 0.0:
        return None
    orc = sqrt_orc ** 2
    E = np.sqrt(om_m0 * (_Z1_GRID ** 3) + or0 * (_Z1_GRID ** 4) + orc) + sqrt_orc
    chi = integrate.cumulative_trapezoid(_Z1_GRID / E, _U_GRID, initial=0.0)
    return {"E": E, "chi": chi, "om_m_early": float(om_m0)}


def solve_gcg_unified_background(As_cg, alpha_cg, H0):
    """
    Exact flat Unified Generalized Chaplygin Gas (Bento+02, Lambda = 0):
      p = -A / rho^alpha, with BBN baryons Omega_b0 = ombh2 / h^2:
      E^2(z) = Om_b0*(1+z)^3 + Om_r0*(1+z)^4
               + (1 - Om_b0 - Om_r0) * [As + (1 - As)*(1+z)^(3*(1+alpha))]^(1/(1+alpha)).
    At z >> 1, reproduces dust CDM+baryons with:
      Om_m_early = Om_b0 + (1 - Om_b0 - Om_r0) * (1 - As)^(1/(1+alpha)).
    """
    if not (0.05 < As_cg < 0.995 and -0.90 < alpha_cg < 3.0 and 50.0 < H0 < 85.0):
        return None
    h = H0 / 100.0
    ob0 = OMBH2_BBN / (h * h)
    or0 = OMEGA_R_WALL / (h * h)
    om_udm0 = 1.0 - ob0 - or0
    if om_udm0 <= 0.1:
        return None
    op_a = 1.0 + alpha_cg
    # Compute in log-space at high z to avoid overflow when alpha_cg is large
    log_z1 = _U_GRID
    # term = As + (1 - As) * exp(3 * op_a * u)
    exponent = 3.0 * op_a * log_z1
    # Use log-sum-exp stability:
    log_b = np.log(1.0 - As_cg) + exponent
    log_a = np.log(As_cg)
    m_max = np.maximum(log_a, log_b)
    log_bracket = m_max + np.log(np.exp(log_a - m_max) + np.exp(log_b - m_max))
    udm_term = om_udm0 * np.exp(log_bracket / op_a)
    E2 = ob0 * (_Z1_GRID ** 3) + or0 * (_Z1_GRID ** 4) + udm_term
    if np.any(E2 <= 0) or not np.all(np.isfinite(E2)):
        return None
    E = np.sqrt(E2)
    chi = integrate.cumulative_trapezoid(_Z1_GRID / E, _U_GRID, initial=0.0)
    om_m_early = ob0 + om_udm0 * ((1.0 - As_cg) ** (1.0 / op_a))
    return {"E": E, "chi": chi, "om_m_early": float(om_m_early)}


_GS = {}


def _init_shootout(des_proj, pp_proj, z_bao, obs_bao, qty_bao, cov_bao):
    _GS.update({
        "des": des_proj, "pp": pp_proj,
        "z_bao": z_bao, "obs_bao": obs_bao, "qty_bao": qty_bao,
        "inv_cov_bao": np.linalg.inv(cov_bao),
    })


def _eval_dataset_model(args):
    dataset_name, model_name = args
    z_bao, obs_bao, qty_bao, inv_cov_bao = _GS["z_bao"], _GS["obs_bao"], _GS["qty_bao"], _GS["inv_cov_bao"]

    if dataset_name == "DES5YR_joint":
        des = _GS["des"]
        z_nodes = des["z_nodes"]
        N_tot = des["N_sn"] + len(obs_bao) + 2 + len(CC_Z)

        def sn_chi2_from_res(res_n, _nuis=None):
            return des["c0"] + 2.0 * float(des["b_vec"] @ res_n) + float(res_n @ des["A_mat"] @ res_n)

        nuis_init = []
    else:
        pp = _GS["pp"]
        z_nodes = pp["z_nodes"]
        N_tot = pp["N_sn"] + len(obs_bao) + 2 + len(CC_Z)

        def sn_chi2_from_res(res_n, nuis):
            a, b, M, lvm = nuis
            if not (0.0 < a < 1.0 and 0.0 < b < 7.0 and -20.5 < M < -18.0 and -10.0 < lvm < 4.0):
                return 1e30
            q_mu = pp["q_kin"] + pp["QT_LT"] @ res_n
            denom = pp["lam"] + (10.0 ** lvm)
            proj = pp["q_mB"] - q_mu - M * pp["q_1"] + a * pp["q_x1"] - b * pp["q_c"]
            return float(pp["const_log"] + np.sum(np.log(denom)) + np.sum((proj ** 2) / denom))

        nuis_init = [0.119, 2.44, -19.39, -1.67]

    def flrw_eval(om0, ok0, w0, wa, H0, nuis):
        if not (0.02 < om0 < 0.70 and -0.4 < ok0 < 0.95 and -2.2 < w0 < 0.0 and -3.5 < wa < 1.5 and 50.0 < H0 < 85.0):
            return 1e30, None
        om_h2 = om0 * ((H0 / 100.0) ** 2)
        rd = rs_eh98(om_h2)
        rs_cmb = rd * (RS_PHYS_PLANCK / RD_PHYS_PLANCK)
        pred_bao = flrw_bao_pred(z_bao, qty_bao, om0, ok0, w0, wa, H0, rd)
        dm_cmb = flrw_dm_zstar(om0, ok0, w0, wa, H0)
        if pred_bao is None or np.isnan(dm_cmb) or dm_cmb <= 0:
            return 1e30, None
        d_bao = obs_bao - pred_bao
        chi2_bao = float(d_bao @ inv_cov_bao @ d_bao)
        chi2_cmb = ((rs_cmb / dm_cmb - THETA_STAR_OBS) / THETA_STAR_ERR) ** 2 \
                   + ((om_h2 - OMEGA_M_PLANCK) / OMEGA_M_ERR) ** 2

        chi_n = flrw_chi_vec(z_nodes, om0, ok0, w0, wa)
        if chi_n is None:
            return 1e30, None
        dH = C_KM_S / H0
        if abs(ok0) < 1e-6:
            dm_n = dH * chi_n
        elif ok0 > 0:
            q = np.sqrt(ok0)
            dm_n = dH * np.sinh(q * chi_n) / q
        else:
            q = np.sqrt(-ok0)
            dm_n = dH * np.sin(q * chi_n) / q
        res_n = 5.0 * np.log10((1.0 + z_nodes) * dm_n / z_nodes)
        chi2_sn = sn_chi2_from_res(res_n, nuis)

        a_cc = 1.0 / (1.0 + CC_Z)
        ol0 = 1.0 - om0 - ok0
        de_cc = (a_cc ** (-3.0 * (1.0 + w0 + wa))) * np.exp(-3.0 * wa * (1.0 - a_cc))
        e2_cc = om0 * ((1.0 + CC_Z) ** 3) + ok0 * ((1.0 + CC_Z) ** 2) + ol0 * de_cc
        if np.any(e2_cc <= 0):
            return 1e30, None
        chi2_cc = float(np.sum(((CC_HZ - H0 * np.sqrt(e2_cc)) / CC_ERR) ** 2))
        tot = chi2_sn + chi2_bao + chi2_cmb + chi2_cc
        return tot, {"chi2_SN": chi2_sn, "chi2_DESI": chi2_bao, "chi2_CMB": float(chi2_cmb), "chi2_CC": chi2_cc}

    def generic_bg_eval(bg, H0, nuis):
        if bg is None:
            return 1e30, None
        om_e = bg["om_m_early"] if "om_m_early" in bg else bg.get("Om_m0", 0.3)
        pred_bao, th_s, om_h2, res_n = eval_generic_observables(bg, H0, om_e, z_bao, qty_bao, z_nodes)
        d_bao = obs_bao - pred_bao
        chi2_bao = float(d_bao @ inv_cov_bao @ d_bao)
        chi2_cmb = ((th_s - THETA_STAR_OBS) / THETA_STAR_ERR) ** 2 \
                   + ((om_h2 - OMEGA_M_PLANCK) / OMEGA_M_ERR) ** 2
        chi2_sn = sn_chi2_from_res(res_n, nuis)
        hz_cc = H0 * np.interp(np.log1p(CC_Z), _U_GRID, bg["E"])
        chi2_cc = float(np.sum(((CC_HZ - hz_cc) / CC_ERR) ** 2))
        tot = chi2_sn + chi2_bao + chi2_cmb + chi2_cc
        return tot, {"chi2_SN": chi2_sn, "chi2_DESI": chi2_bao, "chi2_CMB": float(chi2_cmb), "chi2_CC": chi2_cc}

    if model_name == "Flat_LCDM":
        k_cosmo = 2
        x0 = [0.303, 68.1] + nuis_init
        eval_fn = lambda x: flrw_eval(x[0], 0.0, -1.0, 0.0, x[1], x[2:])
    elif model_name == "Rh_ct_late_only":
        k_cosmo = 2  # H0 and free r_d, zero CMB penalty (pure late-time test!)
        x0 = [63.0, 147.0] + nuis_init

        def eval_rhct(x):
            H0, rd = x[0], x[1]
            if not (45.0 < H0 < 85.0 and 90.0 < rd < 220.0):
                return 1e30, None
            c_hrd = C_KM_S / (H0 * rd)
            dm_b = c_hrd * np.log1p(z_bao)
            dh_b = c_hrd / (1.0 + z_bao)
            pred_b = np.array([
                dm_b[i] if q == "DM_over_rs" else (dh_b[i] if q == "DH_over_rs" else (z_bao[i] * dm_b[i]**2 * dh_b[i])**(1.0 / 3.0))
                for i, q in enumerate(qty_bao)
            ])
            d_b = obs_bao - pred_b
            chi2_bao = float(d_b @ inv_cov_bao @ d_b)
            dm_n = (C_KM_S / H0) * np.log1p(z_nodes)
            res_n = 5.0 * np.log10((1.0 + z_nodes) * dm_n / z_nodes)
            chi2_sn = sn_chi2_from_res(res_n, x[2:])
            chi2_cc = float(np.sum(((CC_HZ - H0 * (1.0 + CC_Z)) / CC_ERR) ** 2))
            tot = chi2_sn + chi2_bao + chi2_cc
            return tot, {"chi2_SN": chi2_sn, "chi2_DESI": chi2_bao, "chi2_CMB": 0.0, "chi2_CC": chi2_cc}

        eval_fn = eval_rhct
    elif model_name == "oCDM_no_Lambda":
        k_cosmo = 2
        x0 = [0.25, 62.0] + nuis_init
        eval_fn = lambda x: flrw_eval(x[0], 1.0 - x[0], -1.0, 0.0, x[1], x[2:])
    elif model_name == "DGP_self_accel":
        k_cosmo = 2
        x0 = [0.29, 64.5] + nuis_init
        eval_fn = lambda x: generic_bg_eval(solve_dgp_background(x[0], x[1]), x[1], x[2:])
    elif model_name == "CCBH_univ_k3":
        k_cosmo = 2
        x0 = [0.295, 69.8] + nuis_init

        def eval_k3(x):
            bg = solve_ccbh_background(x[0], x[1], z_peak=1.86, k_coup=3.0, n_iter=5)
            if bg is not None:
                bg["om_m_early"] = float(x[0])
            return generic_bg_eval(bg, x[1], x[2:])

        eval_fn = eval_k3
    elif model_name == "oLCDM_curved":
        k_cosmo = 3
        x0 = [0.305, 0.002, 68.0] + nuis_init
        eval_fn = lambda x: flrw_eval(x[0], x[1], -1.0, 0.0, x[2], x[3:])
    elif model_name == "wCDM_const_w":
        k_cosmo = 3
        x0 = [0.305, -0.92, 67.2] + nuis_init
        eval_fn = lambda x: flrw_eval(x[0], 0.0, x[1], 0.0, x[2], x[3:])
    elif model_name == "GCG_unified":
        k_cosmo = 3
        x0 = [0.73, 0.05, 67.5] + nuis_init
        eval_fn = lambda x: generic_bg_eval(solve_gcg_unified_background(x[0], x[1], x[2]), x[2], x[3:])
    elif model_name == "w0waCDM_CPL":
        k_cosmo = 4
        x0 = [0.320, -0.72, -0.85, 66.5] + nuis_init
        eval_fn = lambda x: flrw_eval(x[0], 0.0, x[1], x[2], x[3], x[4:])
    elif model_name in ("PS_VD_CCBH_MD14", "PS_VD_CCBH_hiZ"):
        k_cosmo = 3
        zp = 3.50 if model_name == "PS_VD_CCBH_hiZ" else 1.86
        s0_i = 1.15 if model_name == "PS_VD_CCBH_hiZ" else 1.35
        x0 = [0.315, s0_i, 66.8] + nuis_init

        def eval_ps(x):
            bg = solve_ps_vd_ccbh(x[0], x[2], x[1], z_peak=zp, n_iter=5)
            if bg is not None:
                bg["om_m_early"] = float(x[0])
            return generic_bg_eval(bg, x[2], x[3:])

        eval_fn = eval_ps

    obj = lambda x: eval_fn(x)[0]
    r1 = optimize.minimize(obj, x0, method="Powell", options={"xtol": 1e-4, "ftol": 1e-4, "maxfev": 3500})
    r2 = optimize.minimize(obj, r1.x, method="Nelder-Mead", options={"xatol": 1e-4, "fatol": 1e-4, "maxfev": 2500})
    bx = r1.x if r1.fun <= r2.fun else r2.x
    best_chi2, parts = eval_fn(bx)
    k_tot = k_cosmo + len(nuis_init)
    bic = best_chi2 + k_tot * np.log(N_tot)
    return dataset_name, model_name, {
        "k_cosmo": k_cosmo,
        "k_tot": k_tot,
        "N_tot": N_tot,
        "chi2_tot": float(best_chi2),
        "BIC": float(bic),
        "cosmo_params": [float(v) for v in bx[:k_cosmo]],
        "breakdown": parts,
    }


def main():
    t0 = time.time()
    z_bao, obs_bao, qty_bao, cov_bao = load_desi_dr2()

    # Prepare DES-SN5YR Dovekie quadratic projection
    zhd, zhel, mu_des, ic_des = load_des_sn5yr()
    ones = np.ones(len(mu_des))
    ic_1 = ic_des @ ones
    C_sum = float(ones @ ic_1)
    z_nodes_des, L_des = build_cheb_basis(zhd, n_nodes=16)
    kin_minus_mu = (5.0 * np.log10(zhd * (1.0 + zhel) / (1.0 + zhd)) + 25.0) - mu_des
    ic_d0 = ic_des @ kin_minus_mu
    P_d0 = ic_d0 - ic_1 * (float(ones @ ic_d0) / C_sum)
    ic_LT = ic_des @ L_des.T
    P_LT = ic_LT - np.outer(ic_1, (ones @ ic_LT) / C_sum)
    des_proj = {
        "N_sn": len(mu_des), "z_nodes": z_nodes_des,
        "c0": float(kin_minus_mu @ P_d0), "b_vec": L_des @ P_d0, "A_mat": L_des @ P_LT,
    }

    # Prepare Pantheon+ P+1690 (z >= 0.055) Schur eigenbasis
    df = pd.read_csv("data/zenodo_12729746/full_input.csv")
    if "Unnamed: 0" in df.columns:
        df = df.drop(columns=["Unnamed: 0"])
    order = np.argsort(df["zCMB"].to_numpy())
    df = df.iloc[order].reset_index(drop=True)
    COVd = np.load("data/zenodo_12729746/PP_1690_COVd.npy")
    ind3 = np.column_stack([3 * order, 3 * order + 1, 3 * order + 2]).ravel()
    COVd = COVd[np.ix_(ind3, ind3)]
    zcmb_all = df["zCMB"].to_numpy()
    imin = int(np.argmax(zcmb_all >= 0.055))
    zcmb, zhel_pp = zcmb_all[imin:], df["zHEL"].to_numpy()[imin:]
    mB, x1, c = df["mB"].to_numpy()[imin:], df["x1"].to_numpy()[imin:], df["c"].to_numpy()[imin:]
    N_pp = len(zcmb)
    sub_cov = COVd[3 * imin:, 3 * imin:]
    dummy = FastMuInterp(np.array([0.5, 0.8]), np.zeros((2, N_pp)))
    base_ll = FastDiracLikelihood(mB, x1, c, sub_cov, dummy)
    QT = base_ll.QT
    z_nodes_pp, L_pp = build_cheb_basis(zcmb, n_nodes=16)
    pp_proj = {
        "N_sn": N_pp, "z_nodes": z_nodes_pp,
        "lam": base_ll.lam, "const_log": base_ll.const_log,
        "q_mB": QT @ mB, "q_1": QT @ np.ones(N_pp), "q_x1": QT @ x1, "q_c": QT @ c,
        "q_kin": QT @ (5.0 * np.log10(zcmb * (1.0 + zhel_pp) / (1.0 + zcmb)) + 25.0),
        "QT_LT": np.ascontiguousarray(QT @ L_pp.T),
    }

    models = [
        "Flat_LCDM",
        "Rh_ct_late_only",
        "oCDM_no_Lambda",
        "DGP_self_accel",
        "CCBH_univ_k3",
        "oLCDM_curved",
        "wCDM_const_w",
        "GCG_unified",
        "w0waCDM_CPL",
        "PS_VD_CCBH_MD14",
        "PS_VD_CCBH_hiZ",
    ]
    jobs = [(ds, m) for ds in ["DES5YR_joint", "PantheonPlus_joint"] for m in models]

    print(f"=== Task 21: Running {len(jobs)} Rival-Model Shootout Fits Across 11 CPU Workers ===")
    with ProcessPoolExecutor(
        max_workers=11,
        initializer=_init_shootout,
        initargs=(des_proj, pp_proj, z_bao, obs_bao, qty_bao, cov_bao),
    ) as ex:
        raw = list(ex.map(_eval_dataset_model, jobs))

    out = {"DES5YR_joint": {}, "PantheonPlus_joint": {}}
    for ds, m, d in raw:
        out[ds][m] = d

    for ds in ["DES5YR_joint", "PantheonPlus_joint"]:
        c0 = out[ds]["Flat_LCDM"]["chi2_tot"]
        b0 = out[ds]["Flat_LCDM"]["BIC"]
        print(f"\n--- {ds} (vs. Flat_LCDM) ---")
        for m in models:
            r = out[ds][m]
            r["delta_chi2_vs_LCDM"] = float(r["chi2_tot"] - c0)
            r["delta_BIC_vs_LCDM"] = float(r["BIC"] - b0)
            bd = r["breakdown"]
            print(f"  [{m:18s}] k={r['k_cosmo']} | d_chi2={r['delta_chi2_vs_LCDM']:+8.2f} | "
                  f"d_BIC={r['delta_BIC_vs_LCDM']:+8.2f} | "
                  f"DESI={bd['chi2_DESI']:6.1f}, CC={bd['chi2_CC']:5.1f}, CMB={bd['chi2_CMB']:6.1f}")

    out["elapsed_s"] = round(time.time() - t0, 1)
    os.makedirs("results", exist_ok=True)
    with open("results/task21_rival_models_shootout.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved results/task21_rival_models_shootout.json in {out['elapsed_s']:.1f}s.")


if __name__ == "__main__":
    main()
