"""
Task 24: Blind Out-of-Sample Predictive Cross-Validation (Zero-Shot Cosmology Tests).

Tests genuine physical predictive power vs. in-sample curve-fitting across
Flat_LCDM (k=2), wCDM (k=3), w0waCDM (k=4), PS_VD_CCBH_MD14 (k=3), and
PS_VD_CCBH_hiZ (k=3) on FOUR strict blind train -> test splits where all
cosmological parameters are LOCKED on D_train and evaluated ZERO-SHOT on D_test:

  Split 1 (No-SN -> Zero-Shot Triple-SN Prediction):
    Train: Planck (theta_*, omega_m) + DESI DR2 13-pt BAO + 32 Cosmic Chronometers (ZERO SNe!)
    Test : DES-SN5YR Dovekie (1,820 SNe) + Union3 (22 bins) + Pantheon+ Hubble diagram!

  Split 2 (Low-Redshift z < 0.55 -> Zero-Shot High-Redshift z >= 0.55 & CMB theta_*):
    Train: DES-SN5YR (z < 0.55) + DESI DR2 (z < 0.55) + CC (z < 0.55) + early omega_m
    Test : Unseen high-z DES-SN5YR (z >= 0.55) + high-z DESI DR2 BAO (0.7 <= z <= 2.33, 10 pts) + Planck theta_*!

  Split 3 (High-Redshift z >= 0.55 -> Zero-Shot Low-Redshift z < 0.55 Thawing):
    Train: Planck (theta_*, omega_m) + high-z DESI DR2 (z >= 0.55) + high-z DES-SN5YR (z >= 0.55)
    Test : Unseen low-z DES-SN5YR (z < 0.55) + low-z DESI DR2 (z < 0.55) + low-z CC (z < 0.55)!

  Split 4 (Cross-Survey Supernova Transfer):
    4A: Train on Pantheon+ + DESI + Planck -> Zero-Shot Test on DES-SN5YR (1,820 SNe) + Union3 (22 bins)
    4B: Train on DES-SN5YR + DESI + Planck -> Zero-Shot Test on Union3 (22 bins) + Pantheon+!
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import json
import sys
import time
import numpy as np
import pandas as pd
from scipy import optimize

sys.path.insert(0, os.path.dirname(__file__))
from task1_desi_dr2 import load_desi_dr2, C_KM_S
from task2_pantheon_sweep import FastDiracLikelihood, FastMuInterp
from task3_joint_sampler import (
    build_cheb_basis, flrw_chi_vec, flrw_dm_zstar, flrw_bao_pred, rs_eh98,
    THETA_STAR_OBS, THETA_STAR_ERR, RS_PHYS_PLANCK, RD_PHYS_PLANCK,
)
from task9_beyond_lcdm_challengers import _U_GRID, OMEGA_M_PLANCK, OMEGA_M_ERR, eval_generic_observables
from task12_gr_virial_ccbh_astrophysics import solve_ps_vd_ccbh
from task13_des5yr_chronometers_lensing import load_des_sn5yr, CC_Z, CC_HZ, CC_ERR
from task16_union3_and_full_camb_joint import load_union3


def analytic_marginalized_sn_chi2(mu_theory, mu_obs, inv_cov):
    """Exact analytic M_B zero-point marginalized chi^2 for distance-modulus compilations."""
    d = mu_theory - mu_obs
    ones = np.ones(len(mu_obs))
    ic_1 = inv_cov @ ones
    ic_d = inv_cov @ d
    return float(d @ ic_d) - (float(ones @ ic_d) ** 2) / float(ones @ ic_1)


def build_sub_des(des, mask):
    cov_full = np.linalg.inv(des["inv_cov"])
    sub_cov = cov_full[np.ix_(mask, mask)]
    sub_inv = np.linalg.inv(sub_cov)
    return {
        "zcmb": des["zcmb"][mask],
        "zhel": des["zhel"][mask],
        "mu": des["mu"][mask],
        "inv_cov": sub_inv,
        "N": int(np.sum(mask)),
    }


def model_predictions(mname, x_cosmo, z_sn_list, z_bao, qty_bao, z_cc):
    """
    Compute exact distance moduli (up to additive M_B), BAO observables, CC H(z),
    theta_*, and omega_m for a given cosmological parameter vector x_cosmo.
    """
    if mname == "Flat_LCDM":
        om0, H0 = x_cosmo
        w0, wa = -1.0, 0.0
        is_flrw = True
    elif mname == "wCDM":
        om0, w0, H0 = x_cosmo
        wa = 0.0
        is_flrw = True
    elif mname == "w0waCDM":
        om0, w0, wa, H0 = x_cosmo
        is_flrw = True
    else:
        om0, s0, H0 = x_cosmo
        is_flrw = False

    if not (0.12 < om0 < 0.55 and 54.0 < H0 < 82.0):
        return None

    if is_flrw:
        if not (-2.5 < w0 < -0.15 and -4.0 < wa < 2.0):
            return None
        om_h2 = om0 * ((H0 / 100.0) ** 2)
        rd = rs_eh98(om_h2)
        rs_cmb = rd * (RS_PHYS_PLANCK / RD_PHYS_PLANCK)
        dm_cmb = flrw_dm_zstar(om0, 0.0, w0, wa, H0)
        if np.isnan(dm_cmb) or dm_cmb <= 0:
            return None
        th_star = rs_cmb / dm_cmb
        pred_bao = flrw_bao_pred(z_bao, qty_bao, om0, 0.0, w0, wa, H0, rd) if len(z_bao) > 0 else np.array([])
        if pred_bao is None:
            return None
        a_cc = 1.0 / (1.0 + z_cc)
        de_cc = (a_cc ** (-3.0 * (1.0 + w0 + wa))) * np.exp(-3.0 * wa * (1.0 - a_cc))
        e2_cc = om0 * ((1.0 + z_cc) ** 3) + (1.0 - om0) * de_cc
        if np.any(e2_cc <= 0):
            return None
        hz_cc = H0 * np.sqrt(e2_cc)
        mu_sets = []
        for zc, zh in z_sn_list:
            chi = flrw_chi_vec(zc, om0, 0.0, w0, wa)
            if chi is None or np.any(chi <= 0):
                return None
            mu_sets.append(5.0 * np.log10((1.0 + zh) * (C_KM_S / H0) * chi) + 25.0)
        return {"mu_sets": mu_sets, "bao": pred_bao, "hz_cc": hz_cc, "theta_star": float(th_star), "om_h2": float(om_h2)}
    else:
        if not (0.25 < s0 < 3.8):
            return None
        zp = 3.50 if mname == "PS_VD_CCBH_hiZ" else 1.86
        bg = solve_ps_vd_ccbh(om0, H0, s0, z_peak=zp, n_iter=5)
        if bg is None:
            return None
        z_dummy = np.array([0.1, 0.5])
        pred_bao_full, th_star, om_h2, _ = eval_generic_observables(
            bg, H0, om0, z_bao if len(z_bao) > 0 else np.array([0.5]),
            qty_bao if len(z_bao) > 0 else ["DM_over_rs"], z_dummy
        )
        pred_bao = pred_bao_full if len(z_bao) > 0 else np.array([])
        hz_cc = H0 * np.interp(np.log1p(z_cc), _U_GRID, bg["E"])
        mu_sets = []
        for zc, zh in z_sn_list:
            chi = np.interp(np.log1p(zc), _U_GRID, bg["chi"])
            mu_sets.append(5.0 * np.log10((1.0 + zh) * (C_KM_S / H0) * chi) + 25.0)
        return {"mu_sets": mu_sets, "bao": pred_bao, "hz_cc": hz_cc, "theta_star": float(th_star), "om_h2": float(om_h2)}


def fit_best(obj_fn, x0):
    r1 = optimize.minimize(obj_fn, x0, method="Nelder-Mead", options={"maxiter": 1600, "xatol": 1e-5, "fatol": 1e-5})
    r2 = optimize.minimize(obj_fn, r1.x, method="Powell", options={"maxiter": 900, "xtol": 1e-5, "ftol": 1e-6})
    return (r2.x, float(r2.fun)) if r2.fun < r1.fun else (r1.x, float(r1.fun))


def main():
    t0 = time.time()
    zhd_d, zhel_d, mu_d, ic_d = load_des_sn5yr()
    des = {"zcmb": zhd_d, "zhel": zhel_d, "mu": mu_d, "inv_cov": ic_d}
    z_u3, zh_u3, mb_u3, ic_u3 = load_union3()
    z_bao, obs_bao, qty_bao, cov_bao = load_desi_dr2()
    ic_bao = np.linalg.inv(cov_bao)

    # Pantheon+ Hubble-diagram distance moduli (official Pantheon+SH0ES.dat MU_SH0ES with z_HD >= 0.055
    # OR exact SALT2 nuisance-fixed distance moduli from P+1690):
    # Use P+1690 exact SALT2 Schur-complement likelihood!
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
    zc_pp, zh_pp = zcmb_all[imin:], df["zHEL"].to_numpy()[imin:]
    mB_pp, x1_pp, c_pp = df["mB"].to_numpy()[imin:], df["x1"].to_numpy()[imin:], df["c"].to_numpy()[imin:]
    N_pp = len(zc_pp)
    base_pp = FastDiracLikelihood(mB_pp, x1_pp, c_pp, COVd[3 * imin:, 3 * imin:], FastMuInterp(np.array([0.5, 0.8]), np.zeros((2, N_pp))))
    q_mB, q_1, q_x1, q_c = base_pp.QT @ mB_pp, base_pp.QT @ np.ones(N_pp), base_pp.QT @ x1_pp, base_pp.QT @ c_pp

    def pp_profiled_chi2(mu_pp):
        """Profile SALT2 standardization nuisances (alpha, beta, M, lvm) for a fixed cosmology mu_pp."""
        q_mu = base_pp.QT @ mu_pp
        def n_obj(nu):
            a, b, M, lvm = nu
            if not (0.02 < a < 0.5 and 0.5 < b < 5.5 and -20.3 < M < -18.3 and -6.0 < lvm < 1.0):
                return 1e30
            den = base_pp.lam + (10.0 ** lvm)
            proj = q_mB - q_mu - M * q_1 + a * q_x1 - b * q_c
            return float(base_pp.const_log + np.sum(np.log(den)) + np.sum((proj ** 2) / den))
        r = optimize.minimize(n_obj, [0.119, 2.44, -19.39, -1.67], method="Nelder-Mead", options={"maxiter": 400, "xatol": 1e-4, "fatol": 1e-4})
        return float(r.fun)

    models = [
        ("Flat_LCDM", [0.303, 68.1]),
        ("wCDM", [0.308, -0.95, 67.3]),
        ("w0waCDM", [0.315, -0.78, -0.75, 66.8]),
        ("PS_VD_CCBH_MD14", [0.312, 1.28, 67.2]),
        ("PS_VD_CCBH_hiZ", [0.310, 1.08, 67.3]),
    ]

    results = {}

    # ==================================================================
    # SPLIT 1: Train on Planck + DESI DR2 BAO + 32 CC (ZERO Supernovae!)
    #          -> Zero-Shot Predict DES-SN5YR + Union3 + Pantheon+!
    # ==================================================================
    print("=== Split 1: Train on Planck + DESI BAO + CC (0 SNe) -> Zero-Shot Predict All 3 SN Surveys ===")
    s1 = {}
    for mname, x0 in models:
        def train1(x):
            pr = model_predictions(mname, x, [], z_bao, qty_bao, CC_Z)
            if pr is None:
                return 1e30
            d_b = obs_bao - pr["bao"]
            return float(d_b @ ic_bao @ d_b) \
                   + ((pr["theta_star"] - THETA_STAR_OBS) / THETA_STAR_ERR) ** 2 \
                   + ((pr["om_h2"] - OMEGA_M_PLANCK) / OMEGA_M_ERR) ** 2 \
                   + float(np.sum(((CC_HZ - pr["hz_cc"]) / CC_ERR) ** 2))

        bx, c2_tr = fit_best(train1, x0)
        pr_te = model_predictions(mname, bx, [(des["zcmb"], des["zhel"]), (z_u3, zh_u3), (zc_pp, zh_pp)], np.array([]), [], CC_Z[:1])
        c2_des = analytic_marginalized_sn_chi2(pr_te["mu_sets"][0], des["mu"], des["inv_cov"])
        c2_u3 = analytic_marginalized_sn_chi2(pr_te["mu_sets"][1], mb_u3, ic_u3)
        c2_pp = pp_profiled_chi2(pr_te["mu_sets"][2])
        s1[mname] = {
            "train_chi2_no_SN": round(c2_tr, 3),
            "test_DES5YR_chi2": round(c2_des, 3),
            "test_Union3_chi2": round(c2_u3, 3),
            "test_PantheonPlus_chi2": round(c2_pp, 3),
            "test_total_3SN_chi2": round(c2_des + c2_u3 + c2_pp, 3),
            "locked_params": [round(float(v), 5) for v in bx],
        }
    base1 = s1["Flat_LCDM"]["test_total_3SN_chi2"]
    for mname, _ in models:
        s1[mname]["delta_test_chi2_vs_LCDM"] = round(s1[mname]["test_total_3SN_chi2"] - base1, 3)
        print(f"  [{mname:18s}] train(no-SN)={s1[mname]['train_chi2_no_SN']:6.2f} | ZERO-SHOT 3-SN dChi2 vs LCDM = {s1[mname]['delta_test_chi2_vs_LCDM']:+7.2f} "
              f"(DES:{s1[mname]['test_DES5YR_chi2']-s1['Flat_LCDM']['test_DES5YR_chi2']:+6.2f}, U3:{s1[mname]['test_Union3_chi2']-s1['Flat_LCDM']['test_Union3_chi2']:+5.2f}, PP:{s1[mname]['test_PantheonPlus_chi2']-s1['Flat_LCDM']['test_PantheonPlus_chi2']:+6.2f})")
    results["split1_no_SN_to_all_3_SN"] = s1

    # ==================================================================
    # SPLIT 2 & SPLIT 3: Redshift Split at z_cut = 0.55
    # ==================================================================
    z_cut = 0.55
    des_low = build_sub_des(des, des["zcmb"] < z_cut)
    des_high = build_sub_des(des, des["zcmb"] >= z_cut)
    m_bao_low = z_bao < z_cut
    m_bao_high = z_bao >= z_cut
    ic_bao_low = np.linalg.inv(cov_bao[np.ix_(m_bao_low, m_bao_low)])
    ic_bao_high = np.linalg.inv(cov_bao[np.ix_(m_bao_high, m_bao_high)])
    m_cc_low = CC_Z < z_cut
    m_cc_high = CC_Z >= z_cut

    print(f"\n=== Split 2: Train ONLY on Low-z (z < {z_cut}) + Early omega_m -> Zero-Shot Predict High-z (z >= {z_cut}) + CMB theta_* ===")
    s2 = {}
    for mname, x0 in models:
        def train2(x):
            pr = model_predictions(mname, x, [(des_low["zcmb"], des_low["zhel"])], z_bao[m_bao_low], [qty_bao[i] for i in np.where(m_bao_low)[0]], CC_Z[m_cc_low])
            if pr is None:
                return 1e30
            d_b = obs_bao[m_bao_low] - pr["bao"]
            return analytic_marginalized_sn_chi2(pr["mu_sets"][0], des_low["mu"], des_low["inv_cov"]) \
                   + float(d_b @ ic_bao_low @ d_b) \
                   + float(np.sum(((CC_HZ[m_cc_low] - pr["hz_cc"]) / CC_ERR[m_cc_low]) ** 2)) \
                   + ((pr["om_h2"] - OMEGA_M_PLANCK) / OMEGA_M_ERR) ** 2

        bx, c2_tr = fit_best(train2, x0)
        pr_te = model_predictions(mname, bx, [(des_high["zcmb"], des_high["zhel"])], z_bao[m_bao_high], [qty_bao[i] for i in np.where(m_bao_high)[0]], CC_Z[m_cc_high])
        d_bh = obs_bao[m_bao_high] - pr_te["bao"]
        c2_sn_h = analytic_marginalized_sn_chi2(pr_te["mu_sets"][0], des_high["mu"], des_high["inv_cov"])
        c2_bao_h = float(d_bh @ ic_bao_high @ d_bh)
        c2_cc_h = float(np.sum(((CC_HZ[m_cc_high] - pr_te["hz_cc"]) / CC_ERR[m_cc_high]) ** 2))
        c2_th = float(((pr_te["theta_star"] - THETA_STAR_OBS) / THETA_STAR_ERR) ** 2)
        tot_te = c2_sn_h + c2_bao_h + c2_cc_h + c2_th
        s2[mname] = {
            "train_lowz_chi2": round(c2_tr, 3),
            "test_highz_SN_chi2": round(c2_sn_h, 3),
            "test_highz_BAO_chi2": round(c2_bao_h, 3),
            "test_CMB_thetastar_chi2": round(c2_th, 3),
            "test_highz_total_chi2": round(tot_te, 3),
            "locked_params": [round(float(v), 5) for v in bx],
        }
    base2 = s2["Flat_LCDM"]["test_highz_total_chi2"]
    for mname, _ in models:
        s2[mname]["delta_test_chi2_vs_LCDM"] = round(s2[mname]["test_highz_total_chi2"] - base2, 3)
        print(f"  [{mname:18s}] ZERO-SHOT High-z+CMB dChi2 vs LCDM = {s2[mname]['delta_test_chi2_vs_LCDM']:+9.2f} "
              f"(BAO_high:{s2[mname]['test_highz_BAO_chi2']:6.2f}, theta*:{s2[mname]['test_CMB_thetastar_chi2']:8.2f})")
    results["split2_lowz_to_highz_and_CMB"] = s2

    print(f"\n=== Split 3: Train ONLY on High-z (z >= {z_cut}) + Planck -> Zero-Shot Predict Low-z Thawing (z < {z_cut}) ===")
    s3 = {}
    for mname, x0 in models:
        def train3(x):
            pr = model_predictions(mname, x, [(des_high["zcmb"], des_high["zhel"])], z_bao[m_bao_high], [qty_bao[i] for i in np.where(m_bao_high)[0]], CC_Z[m_cc_high])
            if pr is None:
                return 1e30
            d_b = obs_bao[m_bao_high] - pr["bao"]
            return analytic_marginalized_sn_chi2(pr["mu_sets"][0], des_high["mu"], des_high["inv_cov"]) \
                   + float(d_b @ ic_bao_high @ d_b) \
                   + float(np.sum(((CC_HZ[m_cc_high] - pr["hz_cc"]) / CC_ERR[m_cc_high]) ** 2)) \
                   + ((pr["theta_star"] - THETA_STAR_OBS) / THETA_STAR_ERR) ** 2 \
                   + ((pr["om_h2"] - OMEGA_M_PLANCK) / OMEGA_M_ERR) ** 2

        bx, c2_tr = fit_best(train3, x0)
        pr_te = model_predictions(mname, bx, [(des_low["zcmb"], des_low["zhel"])], z_bao[m_bao_low], [qty_bao[i] for i in np.where(m_bao_low)[0]], CC_Z[m_cc_low])
        d_bl = obs_bao[m_bao_low] - pr_te["bao"]
        c2_sn_l = analytic_marginalized_sn_chi2(pr_te["mu_sets"][0], des_low["mu"], des_low["inv_cov"])
        c2_bao_l = float(d_bl @ ic_bao_low @ d_bl)
        c2_cc_l = float(np.sum(((CC_HZ[m_cc_low] - pr_te["hz_cc"]) / CC_ERR[m_cc_low]) ** 2))
        tot_te = c2_sn_l + c2_bao_l + c2_cc_l
        s3[mname] = {
            "train_highz_chi2": round(c2_tr, 3),
            "test_lowz_SN_chi2": round(c2_sn_l, 3),
            "test_lowz_BAO_chi2": round(c2_bao_l, 3),
            "test_lowz_total_chi2": round(tot_te, 3),
            "locked_params": [round(float(v), 5) for v in bx],
        }
    base3 = s3["Flat_LCDM"]["test_lowz_total_chi2"]
    for mname, _ in models:
        s3[mname]["delta_test_chi2_vs_LCDM"] = round(s3[mname]["test_lowz_total_chi2"] - base3, 3)
        print(f"  [{mname:18s}] ZERO-SHOT Low-z dChi2 vs LCDM = {s3[mname]['delta_test_chi2_vs_LCDM']:+8.2f} "
              f"(SN_low:{s3[mname]['test_lowz_SN_chi2']-s3['Flat_LCDM']['test_lowz_SN_chi2']:+6.2f}, BAO_low:{s3[mname]['test_lowz_BAO_chi2']:5.2f})")
    results["split3_highz_to_lowz_thawing"] = s3

    # ==================================================================
    # SPLIT 4: Cross-Survey Supernova Transfer (Pantheon+ <-> DES5YR & Union3)
    # ==================================================================
    print("\n=== Split 4: Cross-Survey Zero-Shot Transfer (Pantheon+ <-> DES-SN5YR & Union3) ===")
    with open("results/task21_rival_models_shootout.json") as f:
        t21 = json.load(f)
    map_t21 = {"Flat_LCDM": "Flat_LCDM", "wCDM": "wCDM_const_w", "w0waCDM": "w0waCDM_CPL",
               "PS_VD_CCBH_MD14": "PS_VD_CCBH_MD14", "PS_VD_CCBH_hiZ": "PS_VD_CCBH_hiZ"}
    s4 = {}
    for mname, _ in models:
        k21 = map_t21[mname]
        # 4A: Locked on Pantheon+ joint -> zero-shot on DES-SN5YR + Union3
        p_from_pp = t21["PantheonPlus_joint"][k21]["cosmo_params"]
        pr_4a = model_predictions(mname, p_from_pp, [(des["zcmb"], des["zhel"]), (z_u3, zh_u3)], np.array([]), [], CC_Z[:1])
        c2_4a = analytic_marginalized_sn_chi2(pr_4a["mu_sets"][0], des["mu"], des["inv_cov"]) \
                + analytic_marginalized_sn_chi2(pr_4a["mu_sets"][1], mb_u3, ic_u3)

        # 4B: Locked on DES5YR joint -> zero-shot on Pantheon+ + Union3
        p_from_des = t21["DES5YR_joint"][k21]["cosmo_params"]
        pr_4b = model_predictions(mname, p_from_des, [(zc_pp, zh_pp), (z_u3, zh_u3)], np.array([]), [], CC_Z[:1])
        c2_4b = pp_profiled_chi2(pr_4b["mu_sets"][0]) \
                + analytic_marginalized_sn_chi2(pr_4b["mu_sets"][1], mb_u3, ic_u3)
        s4[mname] = {
            "pp_trained_predict_DES_plus_U3_chi2": round(c2_4a, 3),
            "des_trained_predict_PP_plus_U3_chi2": round(c2_4b, 3),
        }
    b4a = s4["Flat_LCDM"]["pp_trained_predict_DES_plus_U3_chi2"]
    b4b = s4["Flat_LCDM"]["des_trained_predict_PP_plus_U3_chi2"]
    for mname, _ in models:
        s4[mname]["delta_4A_vs_LCDM"] = round(s4[mname]["pp_trained_predict_DES_plus_U3_chi2"] - b4a, 3)
        s4[mname]["delta_4B_vs_LCDM"] = round(s4[mname]["des_trained_predict_PP_plus_U3_chi2"] - b4b, 3)
        s4[mname]["sum_out_of_sample_delta_chi2_all_splits"] = round(
            s1[mname]["delta_test_chi2_vs_LCDM"] + s2[mname]["delta_test_chi2_vs_LCDM"]
            + s3[mname]["delta_test_chi2_vs_LCDM"] + s4[mname]["delta_4A_vs_LCDM"] + s4[mname]["delta_4B_vs_LCDM"], 3
        )
        print(f"  [{mname:18s}] PP->(DES+U3) dChi2={s4[mname]['delta_4A_vs_LCDM']:+7.2f} | DES->(PP+U3) dChi2={s4[mname]['delta_4B_vs_LCDM']:+7.2f} | "
              f"TOTAL 5-Way Zero-Shot dChi2 = {s4[mname]['sum_out_of_sample_delta_chi2_all_splits']:+8.2f}")
    results["split4_cross_survey_SN_transfer"] = s4
    results["elapsed_s"] = round(time.time() - t0, 2)

    with open("results/task24_blind_cross_validation.json", "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nSaved results/task24_blind_cross_validation.json in {results['elapsed_s']:.1f}s.")


if __name__ == "__main__":
    main()
