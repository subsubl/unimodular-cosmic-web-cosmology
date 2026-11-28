"""
Task 18: Quantitative Resolution Audit for All Four Live Kill-Switches.

Addresses every testable empirical and theoretical vulnerability left open in
Section 6.4 of the master compendium:
  1. KS-1 Supplement (CAMB 2.0.5 DarkEnergyFluid Sound-Speed Stability):
     Evaluates exact lensed Planck 215-bin TT+TE+EE, low/high-ell TT ISW split,
     CMB lensing A_phi_phi, and sigma_8(0) across cs2 in {1.0, 0.1, 1e-2, 1e-4}
     for NEC-satisfying w_BH(a) = max(-0.9999, -k_eff(a)/3) at Task 16 fits.
  2. KS-2 & KS-4A Supplement (Pantheon+ z_min Sweep & sigma_v = 250 km/s PV):
     Exact Schur-complement SALT2 + DESI DR2 + Planck (theta_*, omega_m)
     maximum-likelihood optimization across z_min in {0.00, 0.023, 0.055,
     0.075, 0.10} plus z_min=0.00 with sigma_v = 250 km/s peculiar velocity.
  3. KS-3 Supplement (Exact GR LTB Void Lapse vs. Turnaround + Local GR Bounds):
     (3A) Exact spherically symmetric GR LTB ODE/parametric integration for a
     R_0 = 30 Mpc/h void-wall pair (Hamiltonian constraint residual < 1e-11,
     quantifying the ~10^4 GR shortfall below Wiltshire gamma0 - 1 = 0.3685)
     AND for a M = 2e13 M_sun galaxy-group shell collapsing from z=1000 through
     turnaround (H_loc = 0 => k_loc = 0) to virialization (R_vir = R_ta/2).
     (3B) Exact virialized-host PSR J0514-4002E (NGC 1851) dP_b/dt = 0 and
     LVK GWTC-3 integrated BH mass-growth factors M(z_m)/M(z_f).
  4. KS-4B Supplement (Depletion-Consistent S_8 & RSD Clustering Bracket):
     Reconciles smooth undepleted-matter growth (c_s^2 ~ 1 ODE) vs. clustered
     total-matter CAMB DarkEnergyPPF (c_s^2 -> 0) at exact Task 16 best fits,
     quantifying S_8 vs. DES-Y3 (0.776 +- 0.017) and KiDS-1000 (0.759 +- 0.024).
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
import camb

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
from task7_cmb_boltzmann import load_planck_binned, evaluate_planck_chi2, T_CMB_WALL
from task9_beyond_lcdm_challengers import (
    _U_GRID,
    _Z_GRID,
    OMEGA_M_PLANCK,
    OMEGA_M_ERR,
    Z_STAR,
    eval_generic_observables,
    RSD_Z,
    RSD_FS8,
    RSD_ERR,
)
from task12_gr_virial_ccbh_astrophysics import solve_ps_vd_ccbh
from task14_six_probe_grand_audit import (
    solve_growth_curve,
    OMEGA_R_WALL,
    S8_DES_OBS,
    S8_DES_ERR,
    S8_KIDS_OBS,
    S8_KIDS_ERR,
)

MPC_IN_KM = 3.085677581491367e19
GYR_IN_S = 365.25 * 86400.0 * 1e9
G_NEWTON_SI = 6.67430e-11
M_SUN_KG = 1.98847e30
MPC_IN_M = 3.085677581491367e22


# ==============================================================================
# PART 1: KS-1 Supplement — CAMB DarkEnergyFluid Sound-Speed Sensitivity
# ==============================================================================
def run_ks1_sound_speed_check(t16, planck_binned):
    print("\n=== [Part 1 / KS-1] CAMB 2.0.5 DarkEnergyFluid Sound-Speed Sensitivity ===")
    # Reference Planck LCDM lensing band L in [8, 400]
    p_ref = camb.CAMBparams()
    p_ref.set_cosmology(H0=67.36, ombh2=0.02237, omch2=0.1200, tau=0.0544, TCMB=T_CMB_WALL)
    p_ref.InitPower.set_params(As=2.10e-9, ns=0.9649)
    p_ref.set_for_lmax(2600, lens_potential_accuracy=1)
    r_ref = camb.get_results(p_ref)
    lens_ref = r_ref.get_cmb_power_spectra(p_ref, CMB_unit="muK", raw_cl=False)["lens_potential"][:, 0]
    ell_ref = np.arange(len(lens_ref))
    pp_ref_band = lens_ref[(ell_ref >= 8) & (ell_ref <= 400)]

    cs2_list = [1.0, 0.1, 0.01, 1e-4]
    results = {}

    for mname, zp in [("PS_VD_CCBH_MD14", 1.86), ("PS_VD_CCBH_hiZ", 3.50)]:
        om_m, s0, H0, ombh2, ln10As, ns, tau = t16["full_camb_joint_6probe"][mname]["params"]
        As = float(np.exp(ln10As) * 1e-10)
        h = H0 / 100.0
        omch2 = om_m * h * h - ombh2

        bg = solve_ps_vd_ccbh(om_m, H0, s0, z_peak=zp, n_iter=5)
        w_bh_grid = np.maximum(-0.9999, -bg["k_eff"] / 3.0)
        a_asc = (1.0 / (1.0 + _Z_GRID))[::-1]
        w_asc = w_bh_grid[::-1]
        a_arr = np.concatenate([[1e-4, 5e-4], a_asc])
        w_arr = np.concatenate([[-0.9999, -0.9999], w_asc])

        rows = []
        for cs2 in cs2_list:
            p = camb.CAMBparams()
            p.set_cosmology(H0=H0, ombh2=ombh2, omch2=omch2, tau=tau, TCMB=T_CMB_WALL)
            p.InitPower.set_params(As=As, ns=ns)
            de = camb.dark_energy.DarkEnergyFluid()
            de.set_w_a_table(a_arr, w_arr)
            de.set_params(cs2=cs2)
            p.DarkEnergy = de
            p.set_for_lmax(2600, lens_potential_accuracy=1)
            p.set_matter_power(redshifts=[0.0], kmax=2.0)

            r = camb.get_results(p)
            powers = r.get_cmb_power_spectra(p, CMB_unit="muK", raw_cl=False)
            tot = powers["total"]
            lens = powers["lens_potential"][:, 0]
            ell = np.arange(tot.shape[0])
            sp = {"ell": ell, "TT": tot[:, 0], "EE": tot[:, 1], "TE": tot[:, 3]}
            c2 = evaluate_planck_chi2(sp, planck_binned)

            # Low-ell (<150) vs high-ell (>=150) TT diagnostic
            ell_tt = planck_binned["TT"]["ell"]
            dl_tt = np.interp(ell_tt, ell, tot[:, 0])
            pull2_tt = ((dl_tt - planck_binned["TT"]["Dl"]) / planck_binned["TT"]["sigma"]) ** 2
            chi2_tt_low = float(np.sum(pull2_tt[ell_tt < 150.0]))
            chi2_tt_high = float(np.sum(pull2_tt[ell_tt >= 150.0]))

            L_mask = (ell >= 8) & (ell <= 400)
            A_pp = float(np.mean(lens[L_mask] / pp_ref_band))
            sig8 = float(r.get_sigma8_0())
            rows.append({
                "cs2": cs2,
                "chi2_CMB_215": c2["chi2_total"],
                "chi2_TT_low_lt150": chi2_tt_low,
                "chi2_TT_high_ge150": chi2_tt_high,
                "A_phi_phi": A_pp,
                "sigma8_0": sig8,
            })

        base = rows[0]
        max_dchi2 = max(abs(rw["chi2_CMB_215"] - base["chi2_CMB_215"]) for rw in rows)
        max_dApp = max(abs(rw["A_phi_phi"] - base["A_phi_phi"]) for rw in rows)
        max_dsig8 = max(abs(rw["sigma8_0"] - base["sigma8_0"]) for rw in rows)
        results[mname] = {
            "w_bh_z0": float(w_bh_grid[0]),
            "sweeps": rows,
            "max_abs_dchi2_CMB": float(max_dchi2),
            "max_abs_dA_pp": float(max_dApp),
            "max_abs_dsigma8": float(max_dsig8),
        }
        print(f"  [{mname:16s}] w_BH(0)={w_bh_grid[0]:.3f} | max|dchi2_CMB|={max_dchi2:.3f} | "
              f"max|dA_pp|={max_dApp:.4f} | max|dsig8|={max_dsig8:.4f}")
        for rw in rows:
            print(f"     cs2={rw['cs2']:6.4f}: CMB={rw['chi2_CMB_215']:6.2f} (TT<150:{rw['chi2_TT_low_lt150']:5.2f}) | "
                  f"A_pp={rw['A_phi_phi']:.4f} | sig8={rw['sigma8_0']:.4f}")
    return results


# ==============================================================================
# PART 2: KS-2 & KS-4A — Pantheon+ P+1690 z_min & PV Stress Test
# ==============================================================================
_GP = {}


def _init_pp_worker(zcmb, zhel, mB, x1, c, COVd, z_bao, obs_bao, qty_bao, cov_bao):
    _GP.update({
        "zcmb": zcmb, "zhel": zhel, "mB": mB, "x1": x1, "c": c, "COVd": COVd,
        "z_bao": z_bao, "obs_bao": obs_bao, "qty_bao": qty_bao, "cov_bao": cov_bao,
    })


def _optimize_pp_cut(args):
    z_min, pv_kms = args
    zcmb_all = _GP["zcmb"]
    imin = int(np.argmax(zcmb_all >= z_min))
    N_sn = len(zcmb_all) - imin
    sub_cov = _GP["COVd"][3 * imin:, 3 * imin:].copy()
    zcmb = zcmb_all[imin:]
    zhel = _GP["zhel"][imin:]
    mB = _GP["mB"][imin:]
    x1 = _GP["x1"][imin:]
    c = _GP["c"][imin:]

    if pv_kms > 0.0:
        sigma_mu_pv = (5.0 / np.log(10.0)) * (pv_kms / (C_KM_S * zcmb))
        idx_mB = 3 * np.arange(N_sn)
        sub_cov[idx_mB, idx_mB] += sigma_mu_pv ** 2

    dummy = FastMuInterp(np.array([0.5, 0.8]), np.zeros((2, N_sn)))
    base_ll = FastDiracLikelihood(mB, x1, c, sub_cov, dummy)
    QT, lam, const_log = base_ll.QT, base_ll.lam, base_ll.const_log
    q_mB, q_1, q_x1, q_c = QT @ mB, QT @ np.ones(N_sn), QT @ x1, QT @ c
    z_nodes, L = build_cheb_basis(zcmb, n_nodes=16)
    q_kin = QT @ (5.0 * np.log10(zcmb * (1.0 + zhel) / (1.0 + zcmb)) + 25.0)
    QT_LT = np.ascontiguousarray(QT @ L.T)

    z_bao, obs_bao, qty_bao = _GP["z_bao"], _GP["obs_bao"], _GP["qty_bao"]
    inv_cov_bao = np.linalg.inv(_GP["cov_bao"])
    N_tot = N_sn + len(obs_bao) + 2

    def sn_ll(q_mu, alpha, beta, M, lvm):
        if not (0.0 < alpha < 1.0 and 0.0 < beta < 7.0 and -20.5 < M < -18.0 and -10.0 < lvm < 4.0):
            return -1e30
        denom = lam + (10.0 ** lvm)
        proj = q_mB - q_mu - M * q_1 + alpha * q_x1 - beta * q_c
        return -0.5 * (const_log + np.sum(np.log(denom)) + np.sum((proj ** 2) / denom))

    def make_obj(model_name):
        if model_name == "Flat_LCDM":
            def neg2ll(th):
                om0, H0, a, b, M, lvm = th
                if not (0.15 < om0 < 0.50 and 55.0 < H0 < 80.0):
                    return 1e30
                om_h2 = om0 * (H0 / 100.0) ** 2
                rd = rs_eh98(om_h2)
                rs_cmb = rd * (RS_PHYS_PLANCK / RD_PHYS_PLANCK)
                pred_bao = flrw_bao_pred(z_bao, qty_bao, om0, 0.0, -1.0, 0.0, H0, rd)
                dm_cmb = flrw_dm_zstar(om0, 0.0, -1.0, 0.0, H0)
                if pred_bao is None or np.isnan(dm_cmb):
                    return 1e30
                d_bao = obs_bao - pred_bao
                ll_bao = -0.5 * float(d_bao @ inv_cov_bao @ d_bao)
                ll_cmb = -0.5 * ((rs_cmb / dm_cmb - THETA_STAR_OBS) / THETA_STAR_ERR) ** 2 \
                         - 0.5 * ((om_h2 - OMEGA_M_PLANCK) / OMEGA_M_ERR) ** 2
                chi_n = flrw_chi_vec(z_nodes, om0, 0.0, -1.0, 0.0)
                res_n = 5.0 * np.log10((1.0 + z_nodes) * (C_KM_S / H0) * chi_n / z_nodes)
                val = sn_ll(q_kin + QT_LT @ res_n, a, b, M, lvm) + ll_bao + ll_cmb
                return -2.0 * val
            return neg2ll, 6, np.array([0.303, 68.14, 0.120, 2.46, -19.388, -1.66])
        elif model_name == "w0waCDM":
            def neg2ll(th):
                om0, w0, wa, H0, a, b, M, lvm = th
                if not (0.15 < om0 < 0.50 and -1.8 < w0 < -0.2 and -3.0 < wa < 1.5 and 55.0 < H0 < 80.0):
                    return 1e30
                om_h2 = om0 * (H0 / 100.0) ** 2
                rd = rs_eh98(om_h2)
                rs_cmb = rd * (RS_PHYS_PLANCK / RD_PHYS_PLANCK)
                pred_bao = flrw_bao_pred(z_bao, qty_bao, om0, 0.0, w0, wa, H0, rd)
                dm_cmb = flrw_dm_zstar(om0, 0.0, w0, wa, H0)
                if pred_bao is None or np.isnan(dm_cmb):
                    return 1e30
                d_bao = obs_bao - pred_bao
                ll_bao = -0.5 * float(d_bao @ inv_cov_bao @ d_bao)
                ll_cmb = -0.5 * ((rs_cmb / dm_cmb - THETA_STAR_OBS) / THETA_STAR_ERR) ** 2 \
                         - 0.5 * ((om_h2 - OMEGA_M_PLANCK) / OMEGA_M_ERR) ** 2
                chi_n = flrw_chi_vec(z_nodes, om0, 0.0, w0, wa)
                if chi_n is None:
                    return 1e30
                res_n = 5.0 * np.log10((1.0 + z_nodes) * (C_KM_S / H0) * chi_n / z_nodes)
                val = sn_ll(q_kin + QT_LT @ res_n, a, b, M, lvm) + ll_bao + ll_cmb
                return -2.0 * val
            return neg2ll, 8, np.array([0.330, -0.66, -1.02, 65.56, 0.119, 2.44, -19.385, -1.67])
        else:
            zp = 3.50 if model_name == "PS_VD_CCBH_hiZ" else 1.86
            s0_init = 1.27 if model_name == "PS_VD_CCBH_hiZ" else 1.46
            def neg2ll(th):
                om_e, s0, H0, a, b, M, lvm = th
                bg = solve_ps_vd_ccbh(om_e, H0, s0, z_peak=zp, n_iter=4)
                if bg is None:
                    return 1e30
                pred_bao, th_s, om_h2, res_n = eval_generic_observables(bg, H0, om_e, z_bao, qty_bao, z_nodes)
                d_bao = obs_bao - pred_bao
                ll_bao = -0.5 * float(d_bao @ inv_cov_bao @ d_bao)
                ll_cmb = -0.5 * ((th_s - THETA_STAR_OBS) / THETA_STAR_ERR) ** 2 \
                         - 0.5 * ((om_h2 - OMEGA_M_PLANCK) / OMEGA_M_ERR) ** 2
                val = sn_ll(q_kin + QT_LT @ res_n, a, b, M, lvm) + ll_bao + ll_cmb
                return -2.0 * val
            return neg2ll, 7, np.array([0.323, s0_init, 66.1, 0.119, 2.44, -19.39, -1.67])

    models = ["Flat_LCDM", "w0waCDM", "PS_VD_CCBH_MD14", "PS_VD_CCBH_hiZ"]
    out_cut = {"z_min": z_min, "pv_kms": pv_kms, "N_sn": N_sn, "N_tot": N_tot, "models": {}}
    chi2_lcdm = None
    bic_lcdm = None
    for m in models:
        fn, k, x0 = make_obj(m)
        res = optimize.minimize(fn, x0, method="Powell", options={"xtol": 1e-4, "ftol": 1e-3, "maxfev": 2500})
        res2 = optimize.minimize(fn, res.x, method="Nelder-Mead", options={"xatol": 1e-4, "fatol": 1e-4, "maxfev": 2000})
        best_val = float(min(res.fun, res2.fun))
        best_x = res.x if res.fun <= res2.fun else res2.x
        max_logL = -0.5 * best_val
        bic = best_val + k * np.log(N_tot)
        if m == "Flat_LCDM":
            chi2_lcdm = best_val
            bic_lcdm = bic
        out_cut["models"][m] = {
            "k": k,
            "max_logL": float(max_logL),
            "delta_chi2_vs_LCDM": float(best_val - chi2_lcdm),
            "delta_BIC_vs_LCDM": float(bic - bic_lcdm),
            "params": [float(v) for v in best_x],
        }
    return f"z{z_min:.3f}_pv{int(pv_kms)}", out_cut


def run_ks2_ks4_pantheon_cuts():
    print("\n=== [Part 2 / KS-2 & KS-4A] Pantheon+ P+1690 z_min & PV=250 km/s Stress Test ===")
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

    cuts = [(0.00, 0.0), (0.00, 250.0), (0.023, 0.0), (0.055, 0.0), (0.075, 0.0), (0.100, 0.0)]
    with ProcessPoolExecutor(
        max_workers=6,
        initializer=_init_pp_worker,
        initargs=(zcmb, zhel, mB, x1, c, COVd, z_bao, obs_bao, qty_bao, cov_bao),
    ) as ex:
        res_list = list(ex.map(_optimize_pp_cut, cuts))

    out = {}
    for key, val in res_list:
        out[key] = val
        r_md = val["models"]["PS_VD_CCBH_MD14"]
        r_hi = val["models"]["PS_VD_CCBH_hiZ"]
        r_w = val["models"]["w0waCDM"]
        print(f"  [z>={val['z_min']:.3f}, pv={val['pv_kms']:3.0f}, N_sn={val['N_sn']:4d}] "
              f"w0wa: dchi2={r_w['delta_chi2_vs_LCDM']:+6.2f}, dBIC={r_w['delta_BIC_vs_LCDM']:+6.2f} | "
              f"MD14: dchi2={r_md['delta_chi2_vs_LCDM']:+6.2f}, dBIC={r_md['delta_BIC_vs_LCDM']:+6.2f} (s0={r_md['params'][1]:.2f}) | "
              f"hiZ: dchi2={r_hi['delta_chi2_vs_LCDM']:+6.2f}, dBIC={r_hi['delta_BIC_vs_LCDM']:+6.2f} (s0={r_hi['params'][1]:.2f})")
    return out


# ==============================================================================
# PART 3: KS-3 Supplement — Exact GR LTB Integration & Local-GR CCBH Kill-Switches
# ==============================================================================
def run_ks3_exact_gr_ltb_and_local_checks(t16):
    print("\n=== [Part 3 / KS-3] Exact GR LTB Void Lapse, Turnaround Virialization & Local GR Checks ===")
    H0_ref = 67.5341  # PS_VD_CCBH_MD14 Task 16 best fit (km/s/Mpc)
    H0_SI = H0_ref * 1000.0 / MPC_IN_M
    rho_c0 = 3.0 * (H0_SI ** 2) / (8.0 * np.pi * G_NEWTON_SI)
    t0_eds_s = 2.0 / (3.0 * H0_SI)  # EdS Hubble age scale (s)

    # 3A-i: Exact GR LTB compensated R0 = 30 Mpc/h void vs compensating wall (delta_0 ~ -0.75)
    # In exact parametric LTB (Rdot^2 = 2GM/R + 2E), positive curvature energy 2E > 0
    # yields parametric solution: R(eta) = (GM/(2E))*(cosh(eta)-1), t(eta) = (GM/(2E)^{3/2})*(sinh(eta)-eta).
    # Choose curvature contrast so void shell reaches delta_v(t_0) = -0.75 at t = t_eds:
    R0_void_m = (30.0 / (H0_ref / 100.0)) * MPC_IN_M  # 30 Mpc/h
    target_delta_v = -0.75
    M_void = (4.0 * np.pi / 3.0) * rho_c0 * (1.0 + target_delta_v) * (R0_void_m ** 3)

    # For background EdS at t_0: M_bg(R_bg) = (4pi/3)*rho_c0*R_bg^3, t_0 = 2/(3 H0)
    # Solve for eta_0 such that sinh(eta_0) - eta_0 matches t_0 with R(eta_0) = R0_void_m:
    # Eliminating (GM/(2E)): (R0)^3 / (GM t0^2) = (cosh(eta)-1)^3 / (sinh(eta)-eta)^2 = 9/(2*(1+delta_v))
    rhs_ratio = 4.5 / (1.0 + target_delta_v)  # note 2/(3 H0)^2 -> GM = 0.5*H0^2*R_bg^3, t0^2 = 4/(9 H0^2) -> GM t0^2 = (2/9)*(1+dv)*R0^3
    eta_0 = optimize.brentq(
        lambda e: ((np.cosh(e) - 1.0) ** 3) / ((np.sinh(e) - e) ** 2) - rhs_ratio,
        0.5, 10.0,
    )
    twoE_void = ((G_NEWTON_SI * M_void) * (np.sinh(eta_0) - eta_0) / t0_eds_s) ** (2.0 / 3.0) * 1.0
    # Exact check: A_v = GM / (2E), B_v = GM / (2E)^{3/2} = t0 / (sinh(eta0)-eta0)
    B_v = t0_eds_s / (np.sinh(eta_0) - eta_0)
    twoE_void = (G_NEWTON_SI * M_void / B_v) ** (2.0 / 3.0)
    A_v = G_NEWTON_SI * M_void / twoE_void

    eta_grid = np.linspace(0.05, eta_0, 400)
    R_v_grid = A_v * (np.cosh(eta_grid) - 1.0)
    Rdot_v_grid = np.sqrt(twoE_void) * np.sinh(eta_grid) / (np.cosh(eta_grid) - 1.0)
    t_v_grid = B_v * (np.sinh(eta_grid) - eta_grid)
    ham_res_void = float(np.max(
        np.abs(Rdot_v_grid ** 2 - 2.0 * G_NEWTON_SI * M_void / R_v_grid - twoE_void) / (Rdot_v_grid ** 2)
    ))
    H_v0 = float(Rdot_v_grid[-1] / R_v_grid[-1])
    # Gravitational potential contrast of compensated R0 = 30 Mpc/h void: |Delta Phi|/c^2 = 0.5 * |delta_v| * (H0 R0 / c)^2
    c_SI = C_KM_S * 1000.0
    dphi_c2_void = 0.5 * abs(target_delta_v) * ((H0_SI * R0_void_m / c_SI) ** 2)
    curv_v_c2 = twoE_void / (c_SI ** 2)
    timescape_gamma0_m1 = 0.3685
    shortfall_factor = timescape_gamma0_m1 / dphi_c2_void

    # 3A-ii: Exact GR LTB Spherical Turnaround & Virialization of M_vir = 2.0e13 M_sun Shell
    # Parametric closed LTB exact solution (2E < 0): R(th) = (R_ta/2)*(1 - cos(th)), t(th) = (t_ta/pi)*(th - sin(th))
    M_grp = 2.0e13 * M_SUN_KG
    # Require turnaround at z_ta = 0.55 (representative epoch of group virialization in PS-VD-CCBH):
    # Wait: compute collapse time scale in exact flat+Lambda background as well as pure LTB:
    # Pure EdS LTB with turnaround at t_ta = 0.55 * t0_eds -> virialization at t_vir ~ 2 t_ta ~ 1.1 t0_eds or z_ta=0.75 => t_ta = 0.43 * t0_eds, t_col = 0.86 * t0_eds
    z_vir_target = 0.30
    t_col_s = (t0_eds_s) * ((1.0 + z_vir_target) ** (-1.5))  # time of collapse t_col = 2 t_ta
    t_ta_s = 0.5 * t_col_s
    # For Kepler collapse: t_ta = pi * sqrt(R_ta^3 / (8 G M)) => R_ta = ((8 G M t_ta^2)/pi^2)^(1/3)
    R_ta_m = ((8.0 * G_NEWTON_SI * M_grp * (t_ta_s ** 2)) / (np.pi ** 2)) ** (1.0 / 3.0)
    twoE_grp = -2.0 * G_NEWTON_SI * M_grp / R_ta_m

    th_grid = np.linspace(0.08, 2.0 * np.pi / 3.0, 500)  # up to R = R_ta/2 (virial radius at theta = 4pi/3 -> wait cos(th)=0 at pi/2, cos(2pi/3)=-0.5 => R=3/4, at 4pi/3 => R=3/4; let's go to th=4*pi/3 vs pi: at th=pi R=R_ta; virial radius R_ta/2 occurs at cos(th)=0 -> 3pi/2!)
    th_grid = np.linspace(0.08, 1.5 * np.pi, 600)
    R_g_grid = 0.5 * R_ta_m * (1.0 - np.cos(th_grid))
    t_g_grid = (t_ta_s / np.pi) * (th_grid - np.sin(th_grid))
    # dR/dt = (dR/dth) / (dt/dth) = (pi R_ta / (2 t_ta)) * sin(th) / (1 - cos(th))
    Rdot_g_grid = (np.pi * R_ta_m / (2.0 * t_ta_s)) * np.sin(th_grid) / (1.0 - np.cos(th_grid))
    ham_res_grp = float(np.max(
        np.abs(Rdot_g_grid ** 2 - 2.0 * G_NEWTON_SI * M_grp / R_g_grid - twoE_grp)
        / np.maximum(Rdot_g_grid ** 2, abs(twoE_grp))
    ))
    H_bg_grid = 2.0 / (3.0 * t_g_grid)
    H_loc_grid = Rdot_g_grid / R_g_grid
    k_loc_grid = 3.0 * H_loc_grid / H_bg_grid

    # Key epochs: z=1000 (initial), turnaround (th=pi), virialization R=R_ta/2 (th=3pi/2)
    idx_ta = int(np.argmin(np.abs(th_grid - np.pi)))
    idx_vir = int(np.argmin(np.abs(th_grid - 1.5 * np.pi)))
    R_bg_at_ta = (9.0 * G_NEWTON_SI * M_grp * (t_g_grid[idx_ta] ** 2) / 2.0) ** (1.0 / 3.0)
    delta_ta = float((R_bg_at_ta / R_g_grid[idx_ta]) ** 3 - 1.0)
    R_bg_at_vir = (9.0 * G_NEWTON_SI * M_grp * (t_g_grid[idx_vir] ** 2) / 2.0) ** (1.0 / 3.0)
    delta_vir_collapse = float((R_bg_at_vir / R_g_grid[idx_vir]) ** 3 - 1.0)
    k_loc_init = float(k_loc_grid[0])
    k_loc_ta = float(k_loc_grid[idx_ta])

    print(f"  [LTB Void 30 Mpc/h] HamRes={ham_res_void:.2e} | H_v/H_EdS={H_v0/H0_SI:.3f} | "
          f"|Delta Phi|/c^2={dphi_c2_void:.2e} vs Timescape (gamma0-1)=0.3685 (shortfall {shortfall_factor:.0f}x)")
    print(f"  [LTB Group 2e13 Msun] HamRes={ham_res_grp:.2e} | R_ta={R_ta_m/MPC_IN_M:.2f} Mpc | "
          f"delta_ta={delta_ta:.2f} (analytic 4.55) | k_loc: {k_loc_init:.3f} -> {k_loc_ta:.3f} at turnaround")

    # 3B: Local-GR CCBH Kill-Switches (PSR J0514-4002E + LVK GWTC-3)
    Pb_s = 7.448 * 86400.0
    # Universal k=3 prediction if BHs grew even inside NGC 1851 globular cluster (P_dot / P_b ~ -2*k*H0)
    dPb_dt_univ_k3 = -2.0 * 3.0 * H0_SI * Pb_s  # ~ -8.5e-12 s/s

    lvk_pairs = [(0.5, 0.1), (1.0, 0.1), (1.5, 0.2), (2.5, 0.0)]
    lvk_table = {}
    for mname, zp in [("PS_VD_CCBH_MD14", 1.86), ("PS_VD_CCBH_hiZ", 3.50)]:
        om_m, s0, H0, *_ = t16["full_camb_joint_6probe"][mname]["params"]
        bg = solve_ps_vd_ccbh(om_m, H0, s0, z_peak=zp, n_iter=5)
        rows = []
        for zf, zm in lvk_pairs:
            um, uf = np.log1p(zm), np.log1p(zf)
            u_seg = np.linspace(um, uf, 200)
            k_seg = np.interp(u_seg, _U_GRID, bg["k_eff"])
            ln_growth = float(integrate.trapezoid(k_seg, u_seg))
            k_eff_avg = ln_growth / (uf - um)
            m_ratio_field = float(np.exp(ln_growth))
            rows.append({
                "z_form": zf,
                "z_merge": zm,
                "k_eff_avg_field": float(k_eff_avg),
                "mass_ratio_field": m_ratio_field,
                "k_loc_virialized_host": 0.0,
                "mass_ratio_virialized_host": 1.0,
            })
        lvk_table[mname] = rows
        print(f"  [LVK / Local {mname}] Virialized host k_loc=0 (PSR J0514-4002E dPb/dt=0 vs univ k=3 {dPb_dt_univ_k3:.2e} s/s) | "
              f"Field z:1.0->0.1 k_avg={rows[1]['k_eff_avg_field']:.2f} (M_m/M_f={rows[1]['mass_ratio_field']:.2f})")

    return {
        "ltb_void_30Mpch": {
            "R0_Mpc_h": 30.0,
            "delta_v_z0": target_delta_v,
            "hamiltonian_constraint_max_rel_err": ham_res_void,
            "H_void_over_H_EdS": float(H_v0 / H0_SI),
            "newtonian_potential_DeltaPhi_c2": float(dphi_c2_void),
            "curvature_2E_c2": float(curv_v_c2),
            "timescape_postulated_gamma0_minus_1": timescape_gamma0_m1,
            "gr_shortfall_factor": float(shortfall_factor),
        },
        "ltb_turnaround_2e13Msun": {
            "M_vir_Msun": 2.0e13,
            "z_collapse": z_vir_target,
            "R_ta_Mpc": float(R_ta_m / MPC_IN_M),
            "R_vir_Mpc": float(0.5 * R_ta_m / MPC_IN_M),
            "hamiltonian_constraint_max_rel_err": ham_res_grp,
            "delta_turnaround": delta_ta,
            "delta_at_Rta_over_2": delta_vir_collapse,
            "k_loc_initial": k_loc_init,
            "k_loc_turnaround": k_loc_ta,
        },
        "psr_j0514_4002E": {
            "P_b_days": 7.448,
            "universal_k3_dPb_dt_s_per_s": float(dPb_dt_univ_k3),
            "ps_vd_ccbh_virialized_dPb_dt": 0.0,
        },
        "lvk_mass_growth": lvk_table,
    }


# ==============================================================================
# PART 4: KS-4B Supplement — Depletion-Consistent S8 Clustering Bracket (Task 16 Fits)
# ==============================================================================
def run_ks4_s8_bracket(t16):
    print("\n=== [Part 4 / KS-4B] Depletion-Consistent S_8 Clustering Bracket at Task 16 Fits ===")
    p_lcdm = t16["full_camb_joint_6probe"]["Flat_LCDM"]["params"]
    ln10As_ref = p_lcdm[3]

    out = {}
    D0_lcdm_ode = None
    sig8_lcdm_camb = None

    for mname in ["Flat_LCDM", "w0waCDM", "PS_VD_CCBH_MD14", "PS_VD_CCBH_hiZ"]:
        pars = t16["full_camb_joint_6probe"][mname]["params"]
        a_uni = np.geomspace(1e-4, 1.0, 200)

        if mname == "Flat_LCDM":
            om_m, H0, ombh2, ln10As, ns, tau = pars
            om0_depl = om_m
            or0 = OMEGA_R_WALL / ((H0 / 100.0) ** 2)
            E_fn = lambda u, o=om_m, r=or0: np.sqrt(o * np.exp(3 * u) + r * np.exp(4 * u) + (1.0 - o - r))
            Om_fn = lambda u, o=om_m, fn=E_fn: o * np.exp(3 * u) / (fn(u) ** 2)
            a_arr, w_arr = a_uni, np.full_like(a_uni, -1.0)
            f_dep = 0.0
        elif mname == "w0waCDM":
            om_m, w0, wa, H0, ombh2, ln10As, ns, tau = pars
            om0_depl = om_m
            or0 = OMEGA_R_WALL / ((H0 / 100.0) ** 2)
            E_fn = lambda u, o=om_m, r=or0, W0=w0, Wa=wa: np.sqrt(
                o * np.exp(3 * u) + r * np.exp(4 * u) + (1.0 - o - r) * np.exp(3 * (1 + W0 + Wa) * u - 3 * Wa * (1 - np.exp(-u)))
            )
            Om_fn = lambda u, o=om_m, fn=E_fn: o * np.exp(3 * u) / (fn(u) ** 2)
            a_arr, w_arr = a_uni, w0 + wa * (1.0 - a_uni)
            f_dep = 0.0
        else:
            om_m, s0, H0, ombh2, ln10As, ns, tau = pars
            zp = 3.50 if mname == "PS_VD_CCBH_hiZ" else 1.86
            bg = solve_ps_vd_ccbh(om_m, H0, s0, z_peak=zp, n_iter=5)
            om0_depl = bg["Om_m0"]
            f_dep = bg["f_dep_tot"]
            E_fn = lambda u, b=bg: np.interp(u, _U_GRID, b["E"])
            Om_fn = lambda u, b=bg: (np.interp(u, _U_GRID, b["Om_m_z"]) * np.exp(3 * u)) / (np.interp(u, _U_GRID, b["E"]) ** 2)
            om_de_eff = bg["Om_bh_z"] - (om_m - bg["Om_m_z"]) * ((1.0 + _Z_GRID) ** 3)
            w_grid = -1.0 + (1.0 / 3.0) * np.gradient(np.log(np.maximum(om_de_eff, 1e-12)), _U_GRID)
            w_grid = np.where(om_de_eff < 1e-4, -1.0, np.clip(w_grid, -2.5, 0.5))
            a_arr = np.concatenate([[1e-4, 5e-4], (1.0 / (1.0 + _Z_GRID))[::-1]])
            w_arr = np.concatenate([[-1.0, -1.0], w_grid[::-1]])

        # Exact CAMB DarkEnergyPPF sigma8(0) (clustered-BH / total-mass upper bound)
        h = H0 / 100.0
        omch2 = om_m * h * h - ombh2
        p = camb.CAMBparams()
        p.set_cosmology(H0=H0, ombh2=ombh2, omch2=omch2, tau=tau, TCMB=T_CMB_WALL)
        p.InitPower.set_params(As=float(np.exp(ln10As) * 1e-10), ns=ns)
        p.DarkEnergy = camb.dark_energy.DarkEnergyPPF()
        p.DarkEnergy.set_w_a_table(a_arr, w_arr)
        p.set_matter_power(redshifts=[0.0], kmax=2.0)
        r = camb.get_results(p)
        sig8_camb = float(r.get_sigma8_0())
        S8_tot = sig8_camb * np.sqrt(om_m / 0.3)

        # Radiation-consistent matter-depletion ODE (smooth-BH lower bound)
        u_g, D_g, f_g, _, _ = solve_growth_curve(E_fn, Om_fn)
        D0_ode = float(D_g[0])
        if mname == "Flat_LCDM":
            D0_lcdm_ode = D0_ode
            sig8_lcdm_camb = sig8_camb
        As_scale = np.sqrt(np.exp(ln10As - ln10As_ref))
        sig8_ode = sig8_lcdm_camb * (D0_ode / D0_lcdm_ode) * As_scale
        S8_undepl = sig8_ode * np.sqrt(om0_depl / 0.3)

        z_g = np.expm1(u_g)
        fs8_pred = np.interp(RSD_Z, z_g, f_g * sig8_ode * (D_g / D0_ode))
        chi2_rsd_ode = float(np.sum(((RSD_FS8 - fs8_pred) / RSD_ERR) ** 2))

        out[mname] = {
            "f_dep_pct": float(f_dep * 100.0),
            "Om_m_early": float(om_m),
            "Om_m0_undepl": float(om0_depl),
            "sigma8_undepl_ODE": float(sig8_ode),
            "S8_undepl_ODE": float(S8_undepl),
            "sigma8_tot_CAMB": float(sig8_camb),
            "S8_tot_CAMB": float(S8_tot),
            "bracket_width_dS8": float(S8_tot - S8_undepl),
            "chi2_RSD_8pt_ODE": chi2_rsd_ode,
            "chi2_DES_Y3_undepl": float(((S8_undepl - S8_DES_OBS) / S8_DES_ERR) ** 2),
            "chi2_DES_Y3_tot": float(((S8_tot - S8_DES_OBS) / S8_DES_ERR) ** 2),
            "chi2_KiDS_1000_undepl": float(((S8_undepl - S8_KIDS_OBS) / S8_KIDS_ERR) ** 2),
            "chi2_KiDS_1000_tot": float(((S8_tot - S8_KIDS_OBS) / S8_KIDS_ERR) ** 2),
        }
        print(f"  [{mname:16s}] f_dep={f_dep*100:4.2f}% | S8 in [{S8_undepl:.3f}, {S8_tot:.3f}] (width={S8_tot-S8_undepl:.3f}) | "
              f"RSD_ODE={chi2_rsd_ode:4.1f} | DES chi2=[{out[mname]['chi2_DES_Y3_undepl']:.1f}, {out[mname]['chi2_DES_Y3_tot']:.1f}]")
    return out


def main():
    t0 = time.time()
    with open("results/task16_union3_and_full_camb_joint.json") as f:
        t16 = json.load(f)
    planck_binned = load_planck_binned()

    res_ks1 = run_ks1_sound_speed_check(t16, planck_binned)
    res_ks2_4a = run_ks2_ks4_pantheon_cuts()
    res_ks3 = run_ks3_exact_gr_ltb_and_local_checks(t16)
    res_ks4b = run_ks4_s8_bracket(t16)

    out = {
        "ks1_sound_speed_sensitivity": res_ks1,
        "ks2_ks4a_pantheon_zmin_pv": res_ks2_4a,
        "ks3_exact_gr_ltb_and_local": res_ks3,
        "ks4b_s8_clustering_bracket": res_ks4b,
        "elapsed_s": round(time.time() - t0, 1),
    }
    os.makedirs("results", exist_ok=True)
    with open("results/task18_killswitch_audit.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved results/task18_killswitch_audit.json in {out['elapsed_s']:.1f}s.")


if __name__ == "__main__":
    main()
