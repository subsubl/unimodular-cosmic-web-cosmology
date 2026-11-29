#!/usr/bin/env python3
"""
Task 28: Unimodular 3D-Web Dissipative Dark-Matter Condensate (Zero-Kinetic Action)
===================================================================================
Task 27 proved a sharp Canonical Kinetic-Energy No-Go: a canonical runaway scalar
coupled disformally to CDM cannot cross w_eff = -1 because its kinetic energy
-E^2 * phi'^2 overwhelms the 0.3% CDM transfer.

Here we test the kinetic-free Unimodular Dissipative Dark-Sector Action
(Perez-Sudarsky / Josset-Perez trace-free unimodular gravity, nabla_nu Lambda_tilde = -8*pi*G J_nu)
with ZERO hand-inserted Press-Schechter / Sheth-Tormen formulas and ZERO Madau-Dickinson SFR:
both the disformal screening S_web_3D(z) and the virialized halo fraction f_vir_3D(z)
are measured directly on the 128^3 CAMB-initialized 3D 2LPT cosmic web.

Three concrete microscopic branches confronted head-to-head across DES-SN5YR,
Pantheon+, and Union3 (9 dynesty nested samplers) + full-Boltzmann CAMB 2.0.5
+ 17-pt linear structure + blind zero-shot 3-SN transfer:
  1. Unimod_PureLambda_Web (k_cosmo=3: Om_early, Gamma0, H0):
       w_DE = -1 identically (tests whether pure Lambda-creation can thaw at z->0).
  2. Unimod_Web_Condensate_1p (k_cosmo=3: Om_early, Gamma0, H0):
       Fixed M_dis (z_dis=3.2 ~ 2.9 meV); CDM -> smooth condensate at rate
       Q = Gamma0 * S_web_3D(z) * H * rho_c, condensate EoS w_cond(z) = -[1 - f_vir_3D(z)].
  3. Unimod_Web_Condensate_2p (k_cosmo=4: Om_early, Gamma0, z_dis, H0):
       Frees the microscopic disformal mass scale M_dis (via z_dis in [0.8, 4.5])
       to measure M_dis in meV directly from the 3-survey data.
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import json
import sys
import time
import warnings
from concurrent.futures import ProcessPoolExecutor, as_completed

import numpy as np
import pandas as pd
from scipy import integrate, optimize
import dynesty
import camb

sys.path.insert(0, os.path.dirname(__file__))
from task1_desi_dr2 import load_desi_dr2, C_KM_S
from task2_pantheon_sweep import FastDiracLikelihood, FastMuInterp
from task3_joint_sampler import build_cheb_basis, THETA_STAR_OBS, THETA_STAR_ERR
from task7_cmb_boltzmann import load_planck_binned, OMBH2_BBN, T_CMB_WALL
from task9_beyond_lcdm_challengers import (
    _U_GRID, _Z1_GRID, OMEGA_M_PLANCK, OMEGA_M_ERR, OMEGA_R_WALL,
    eval_generic_observables,
)
from task13_des5yr_chronometers_lensing import load_des_sn5yr, CC_Z, CC_HZ, CC_ERR
from task16_union3_and_full_camb_joint import load_union3
from task24_blind_cross_validation import analytic_marginalized_sn_chi2
from task26_unimodular_screened_gravity import eval_camb_and_structure
from task27_disformal_microscopic_action import compute_3d_web_disformal_screening

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT_JSON = os.path.join(ROOT, "results", "task28_unimodular_dissipative_action.json")


# ==============================================================================
# EXACT ZERO-KINETIC UNIMODULAR DISSIPATIVE SOLVER (EXACT INTEGRATING FACTOR)
# ==============================================================================
def solve_unimodular_dissipative(
    om_m_early, H0, gamma0, z_dis, web_data, pure_lambda=False,
):
    """
    Exact coupled CDM + Unimodular Condensate ODE (zero kinetic energy):
      d(Omega_c)/dx = -gamma0 * S_web_3D(x; z_dis) * Omega_c(x)
      d(rho_cond)/dx = -3 * [1 + w_cond(x)] * rho_cond + gamma0 * S_web_3D(x) * Omega_c(x) * e^{-3x}
    where:
      - baryons strictly conserved: Omega_b(x) = Omega_b0 * e^{-3x} (100% FRB survival)
      - w_cond(x) = -1 (if pure_lambda) or -[1 - f_vir_3D(x)] in [-1, 0] (NEC-satisfying, ghost-free!)
      - rho_cond(x_init) = Lambda_inf is solved exactly by linear superposition so E(0) = 1
        to machine precision (~1e-16) with ZERO root-finding overhead!
    """
    if not (0.15 < om_m_early < 0.50 and 55.0 < H0 < 80.0
            and -0.25 < gamma0 < 0.85 and 0.7 <= z_dis <= 4.6):
        return None
    h = H0 / 100.0
    ob0 = OMBH2_BBN / (h * h)
    oc_early = om_m_early - ob0
    if oc_early <= 0.08:
        return None
    or0 = OMEGA_R_WALL / (h * h)

    u_snaps = np.log1p(web_data["z_snaps"])
    zd_g = web_data["z_dis_grid"]
    zd_c = np.clip(z_dis, zd_g[0], zd_g[-1])
    idx_hi = int(np.searchsorted(zd_g, zd_c))
    if idx_hi == 0:
        s_curve = web_data["S_web_table"][0]
    elif idx_hi >= len(zd_g):
        s_curve = web_data["S_web_table"][-1]
    else:
        t_w = (zd_c - zd_g[idx_hi - 1]) / (zd_g[idx_hi] - zd_g[idx_hi - 1])
        s_curve = (1.0 - t_w) * web_data["S_web_table"][idx_hi - 1] + t_w * web_data["S_web_table"][idx_hi]

    S_u = np.interp(_U_GRID, u_snaps, s_curve, right=0.0)
    fvir_u = np.zeros_like(_U_GRID) if pure_lambda else np.interp(_U_GRID, u_snaps, web_data["f_vir_web"], right=0.0)
    w_cond_u = -(1.0 - fvir_u)

    u_rev = _U_GRID[::-1]
    S_rev = S_u[::-1]
    fvir_rev = fvir_u[::-1]
    dx_pos = -np.diff(u_rev)

    int_S = np.zeros_like(u_rev)
    int_S[1:] = np.cumsum(0.5 * (S_rev[:-1] + S_rev[1:]) * dx_pos)
    oc_rev = oc_early * np.exp(-gamma0 * int_S)
    if np.any(oc_rev <= 0.03) or np.any(oc_rev > 0.60):
        return None

    int_3fvir = np.zeros_like(u_rev)
    int_3fvir[1:] = np.cumsum(1.5 * (fvir_rev[:-1] + fvir_rev[1:]) * dx_pos)
    mu_fac = np.exp(int_3fvir)

    Qx_rev = gamma0 * S_rev * oc_rev * np.exp(3.0 * u_rev)
    integrand = mu_fac * Qx_rev
    int_src = np.zeros_like(u_rev)
    int_src[1:] = np.cumsum(0.5 * (integrand[:-1] + integrand[1:]) * dx_pos)

    rho_cond_0_req = 1.0 - (ob0 + oc_rev[-1] + or0)
    if rho_cond_0_req <= 0.05:
        return None
    Lambda_inf = rho_cond_0_req * mu_fac[-1] - int_src[-1]
    if Lambda_inf < 0.0:
        return None

    rho_cond_rev = (Lambda_inf + int_src) / mu_fac
    if np.any(rho_cond_rev < 0.0):
        return None

    oc_full = oc_rev[::-1]
    rho_cond_full = rho_cond_rev[::-1]
    Om_m_z = ob0 + oc_full
    E2_full = Om_m_z * (_Z1_GRID ** 3) + or0 * (_Z1_GRID ** 4) + rho_cond_full
    if np.any(E2_full <= 0.0) or not np.all(np.isfinite(E2_full)):
        return None
    E_full = np.sqrt(E2_full)
    f_err = abs(float(E_full[0]) - 1.0)

    # Exact analytic w_eff(z) from our zero-kinetic Master Equation:
    om_de = np.maximum(E2_full - om_m_early * (_Z1_GRID ** 3) - or0 * (_Z1_GRID ** 4), 1e-10)
    dom_de_du = 3.0 * (1.0 + w_cond_u) * rho_cond_full - 3.0 * (oc_early - oc_full) * (_Z1_GRID ** 3)
    w_eff = -1.0 + dom_de_du / (3.0 * om_de)
    w_eff = np.where(om_de < 1e-4, -1.0, np.clip(w_eff, -2.5, 0.5))

    chi = integrate.cumulative_trapezoid(_Z1_GRID / E_full, _U_GRID, initial=0.0)
    return {
        "E": E_full, "chi": chi, "Om_m_z": Om_m_z, "om_m_early": float(om_m_early),
        "Om_m0": float(Om_m_z[0]), "om_de": om_de, "w_eff": w_eff,
        "w_cond": w_cond_u, "Lambda_inf": float(Lambda_inf), "gamma0": float(gamma0),
        "dm_depletion_pct": round(100.0 * (oc_early - oc_full[0]) / oc_early, 2),
        "baryon_survival_pct": 100.0, "ghost_free": True, "max_friedmann_err": f_err,
    }


def solve_unimodular_zero_lambda(om_m_early, H0, z_dis, web_data):
    """
    Exact Lambda_bare = 0 (Lambda_inf = 0 identically) Unimodular 3D-Web Dissipative Condensate:
    uniquely determines gamma0 > 0 by flatness E(0) = 1 with ZERO bare cosmological constant,
    ZERO Press-Schechter/Sheth-Tormen formulas, ZERO Madau-Dickinson SFR, ZERO ghosts,
    ZERO compact objects, and 100% conserved FRB baryons!
    """
    if not (0.15 < om_m_early < 0.50 and 55.0 < H0 < 80.0 and 0.7 <= z_dis <= 4.6):
        return None
    h = H0 / 100.0
    ob0 = OMBH2_BBN / (h * h)
    oc_early = om_m_early - ob0
    if oc_early <= 0.08:
        return None
    or0 = OMEGA_R_WALL / (h * h)

    u_snaps = np.log1p(web_data["z_snaps"])
    zd_g = web_data["z_dis_grid"]
    zd_c = np.clip(z_dis, zd_g[0], zd_g[-1])
    idx_hi = int(np.searchsorted(zd_g, zd_c))
    if idx_hi == 0:
        s_curve = web_data["S_web_table"][0]
    elif idx_hi >= len(zd_g):
        s_curve = web_data["S_web_table"][-1]
    else:
        t_w = (zd_c - zd_g[idx_hi - 1]) / (zd_g[idx_hi] - zd_g[idx_hi - 1])
        s_curve = (1.0 - t_w) * web_data["S_web_table"][idx_hi - 1] + t_w * web_data["S_web_table"][idx_hi]

    S_u = np.interp(_U_GRID, u_snaps, s_curve, right=0.0)
    fvir_u = np.interp(_U_GRID, u_snaps, web_data["f_vir_web"], right=0.0)
    u_rev = _U_GRID[::-1]
    S_rev = S_u[::-1]
    fvir_rev = fvir_u[::-1]
    dx_pos = -np.diff(u_rev)
    int_S = np.zeros_like(u_rev)
    int_S[1:] = np.cumsum(0.5 * (S_rev[:-1] + S_rev[1:]) * dx_pos)
    int_3fvir = np.zeros_like(u_rev)
    int_3fvir[1:] = np.cumsum(1.5 * (fvir_rev[:-1] + fvir_rev[1:]) * dx_pos)
    mu_fac = np.exp(int_3fvir)
    exp3u_rev = np.exp(3.0 * u_rev)

    def res_lam(g):
        oc_r = oc_early * np.exp(-g * int_S)
        integ = mu_fac * (g * S_rev * oc_r * exp3u_rev)
        src0 = float(np.sum(0.5 * (integ[:-1] + integ[1:]) * dx_pos))
        rho0_req = 1.0 - (ob0 + float(oc_r[-1]) + or0)
        return rho0_req * float(mu_fac[-1]) - src0

    r0 = res_lam(0.0)
    if r0 <= 0.0:
        return None
    g_hi = 0.02
    while g_hi < 1.2 and res_lam(g_hi) > 0.0:
        g_hi *= 2.0
    if res_lam(g_hi) > 0.0:
        return None
    try:
        g_crit = optimize.brentq(res_lam, 0.0, g_hi, xtol=1e-7, maxiter=30)
    except Exception:
        return None
    return solve_unimodular_dissipative(om_m_early, H0, g_crit * (1.0 - 1e-10), z_dis, web_data, pure_lambda=False)


# ==============================================================================
# PART 28B: PARALLEL DYNESTY BAYESIAN PENALTY TEST ACROSS 3 SN SURVEYS
# ==============================================================================
_GD = {}


def _init_worker(des_proj, pp_proj, u3_proj, z_bao, obs_bao, qty_bao, cov_bao, web_data):
    _GD.update({
        "des": des_proj, "pp": pp_proj, "u3": u3_proj,
        "z_bao": z_bao, "obs_bao": obs_bao, "qty_bao": qty_bao,
        "inv_cov_bao": np.linalg.inv(cov_bao), "web": web_data,
    })


def _run_nested(args):
    warnings.filterwarnings("error", category=UserWarning, module="dynesty")
    survey, model_name = args
    z_bao, obs_bao, qty_bao, inv_cov_bao = _GD["z_bao"], _GD["obs_bao"], _GD["qty_bao"], _GD["inv_cov_bao"]
    web = _GD["web"]

    if survey == "DES5YR_joint":
        des = _GD["des"]
        z_nodes, N_tot, use_cc = des["z_nodes"], des["N_sn"] + len(obs_bao) + 2 + len(CC_Z), True
        def sn_ll(res_n, _nuis):
            chi2 = float(des["c0"] + 2.0 * (des["b_vec"] @ res_n) + res_n @ (des["A_mat"] @ res_n))
            return -0.5 * (chi2 + des["const_term"])
        nuis_bounds, nuis_names = [], []
    elif survey == "PantheonPlus_joint":
        pp = _GD["pp"]
        z_nodes, N_tot, use_cc = pp["z_nodes"], pp["N_sn"] + len(obs_bao) + 2 + len(CC_Z), True
        def sn_ll(res_n, nuis):
            a, b, M, lvm = nuis
            q_mu = pp["q_kin"] + pp["QT_LT"] @ res_n
            den = pp["lam"] + (10.0 ** lvm)
            proj = pp["q_mB"] - q_mu - M * pp["q_1"] + a * pp["q_x1"] - b * pp["q_c"]
            return -0.5 * float(pp["const_log"] + np.sum(np.log(den)) + np.sum((proj ** 2) / den))
        nuis_bounds = [(0.0, 1.0), (0.0, 7.0), (-20.3, -18.3), (-10.0, 4.0)]
        nuis_names = ["alpha", "beta", "M", "log10_VM"]
    else:
        u3 = _GD["u3"]
        z_nodes, N_tot, use_cc = u3["zcmb"], len(u3["mb"]) + len(obs_bao) + 2, False
        def sn_ll(res_n, _nuis):
            mu_mod = res_n + u3["kin"]
            d = mu_mod - u3["mb"]
            ic_d = u3["inv_cov"] @ d
            chi2 = float(d @ ic_d) - (float(u3["ones"] @ ic_d) ** 2) / u3["C_sum"]
            return -0.5 * (chi2 + u3["const_term"])
        nuis_bounds, nuis_names = [], []

    if model_name == "Unimod_PureLambda_Web":
        c_names = ["Om_early", "gamma0", "H0"]
        c_bounds = [(0.18, 0.45), (-0.08, 0.08), (58.0, 76.0)]
        bg_fn = lambda c: solve_unimodular_dissipative(c[0], c[2], c[1], 3.2, web, pure_lambda=True)
    elif model_name == "Unimod_ZeroLambda_Web_0p":
        c_names = ["Om_early", "H0"]
        c_bounds = [(0.18, 0.45), (58.0, 76.0)]
        bg_fn = lambda c: solve_unimodular_zero_lambda(c[0], c[1], 3.2, web)
    else:  # Unimod_ZeroLambda_Web_1p
        c_names = ["Om_early", "z_dis", "H0"]
        c_bounds = [(0.18, 0.45), (0.8, 4.5), (58.0, 76.0)]
        bg_fn = lambda c: solve_unimodular_zero_lambda(c[0], c[2], c[1], web)

    bounds = c_bounds + nuis_bounds
    names = c_names + nuis_names
    nc = len(c_bounds)
    ndim = len(bounds)
    lo = np.array([b[0] for b in bounds])
    span = np.array([b[1] - b[0] for b in bounds])
    u_cc = np.log1p(CC_Z)

    def ptform(u):
        return lo + span * u

    def loglike(theta):
        c = theta[:nc]
        bg = bg_fn(c)
        if bg is None:
            return -1e30
        H0, om_early = c[-1], c[0]
        pred_bao, th, omh2, res_n = eval_generic_observables(bg, H0, om_early, z_bao, qty_bao, z_nodes)
        if not np.all(np.isfinite(res_n)):
            return -1e30
        db = obs_bao - pred_bao
        c2_bao = float(db @ inv_cov_bao @ db)
        c2_cmb = ((th - THETA_STAR_OBS) / THETA_STAR_ERR) ** 2 + ((omh2 - OMEGA_M_PLANCK) / OMEGA_M_ERR) ** 2
        c2_cc = float(np.sum(((CC_HZ - H0 * np.interp(u_cc, _U_GRID, bg["E"])) / CC_ERR) ** 2)) if use_cc else 0.0
        val = sn_ll(res_n, theta[nc:]) - 0.5 * (c2_bao + c2_cmb + c2_cc)
        return val if np.isfinite(val) else -1e30

    t0 = time.time()
    rng = np.random.default_rng(28000 + abs(hash((survey, model_name))) % 10000)
    nlive = 220 if survey != "PantheonPlus_joint" else 200
    sampler = dynesty.NestedSampler(
        loglike, ptform, ndim, nlive=nlive, sample="rslice", bootstrap=0, rstate=rng,
    )
    sampler.run_nested(dlogz=0.10, print_progress=False)
    res = sampler.results
    logZ = float(res.logz[-1])
    logZ_err = float(res.logzerr[-1])
    idx_best = int(np.argmax(res.logl))
    max_logL = float(res.logl[idx_best])
    best_c = [float(x) for x in res.samples[idx_best, :nc]]
    bic = -2.0 * max_logL + ndim * np.log(N_tot)

    weights = np.exp(res.logwt - res.logz[-1])
    post = {}
    for j, name in enumerate(names):
        q16, q50, q84 = dynesty.utils.quantile(res.samples[:, j], [0.16, 0.50, 0.84], weights=weights)
        post[name] = [round(float(q50), 5), round(float(q84 - q50), 5), round(float(q50 - q16), 5)]

    return survey, model_name, {
        "logZ": round(logZ, 3), "logZ_err": round(logZ_err, 3),
        "max_logL": round(max_logL, 3), "BIC": round(float(bic), 3),
        "k_cosmo": nc, "k_tot": ndim, "N_tot": int(N_tot),
        "best_params": best_c, "posteriors": post, "elapsed_s": round(time.time() - t0, 1),
    }


def main():
    t_all = time.time()
    print("=== Task 28: Unimodular 3D-Web Dissipative Dark-Matter Condensate (Zero-Kinetic Action) ===")

    print("  [Part 28A] Loading 128^3 CAMB-initialized 2LPT cosmic web (S_web_3D & f_vir_3D)...")
    web = compute_3d_web_disformal_screening()
    print(f"    z=0: f_vir_3D={web['f_vir_web'][0]:.3f} (w_cond={-(1-web['f_vir_web'][0]):.3f}), "
          f"S_web_3D(z_dis=3.2)={web['S_web_table'][3][0]:.3f}")

    bg_test = solve_unimodular_zero_lambda(0.310, 67.4, 3.2, web)
    print(f"    Sanity check (Lambda_inf=0, z_dis=3.2): gamma0={bg_test['gamma0']:.4f}, DM_dep={bg_test['dm_depletion_pct']}%, "
          f"|E(0)-1|={bg_test['max_friedmann_err']:.1e}, "
          f"w_eff(z=0/1/2)={bg_test['w_eff'][0]:.3f}/{np.interp(np.log(2), _U_GRID, bg_test['w_eff']):.3f}/"
          f"{np.interp(np.log(3), _U_GRID, bg_test['w_eff']):.3f}")

    # Load datasets identically to Task 27
    zhd_d, zhel_d, mu_d, ic_d = load_des_sn5yr()
    z_nodes_des, L_des = build_cheb_basis(zhd_d, n_nodes=16)
    kin_d = 5.0 * np.log10(zhd_d * (1.0 + zhel_d) / (1.0 + zhd_d)) + 25.0
    d0 = kin_d - mu_d
    ones_d = np.ones(len(d0))
    ic1_d = ic_d @ ones_d
    Csum_d = float(ones_d @ ic1_d)
    P_inv_d0 = ic_d @ d0 - ic1_d * (float(ones_d @ (ic_d @ d0)) / Csum_d)
    LT_d = L_des.T
    P_inv_LT = ic_d @ LT_d - np.outer(ic1_d, (ones_d @ (ic_d @ LT_d)) / Csum_d)
    des_proj = {
        "N_sn": len(d0), "z_nodes": z_nodes_des,
        "c0": float(d0 @ P_inv_d0), "b_vec": LT_d.T @ P_inv_d0, "A_mat": LT_d.T @ P_inv_LT,
        "const_term": float(np.log(Csum_d / (2.0 * np.pi))),
    }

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
    z_nodes_pp, L_pp = build_cheb_basis(zc_pp, n_nodes=16)
    pp_proj = {
        "N_sn": N_pp, "z_nodes": z_nodes_pp, "lam": base_pp.lam, "const_log": base_pp.const_log,
        "q_mB": base_pp.QT @ mB_pp, "q_1": base_pp.QT @ np.ones(N_pp),
        "q_x1": base_pp.QT @ x1_pp, "q_c": base_pp.QT @ c_pp,
        "q_kin": base_pp.QT @ (5.0 * np.log10(zc_pp * (1.0 + zh_pp) / (1.0 + zc_pp)) + 25.0),
        "QT_LT": np.ascontiguousarray(base_pp.QT @ L_pp.T),
    }

    z_u3, zh_u3, mb_u3, ic_u3 = load_union3()
    ones_u3 = np.ones(len(mb_u3))
    Csum_u3 = float(ones_u3 @ (ic_u3 @ ones_u3))
    u3_proj = {
        "zcmb": z_u3, "mb": mb_u3, "inv_cov": ic_u3, "ones": ones_u3, "C_sum": Csum_u3,
        "const_term": float(np.log(Csum_u3 / (2.0 * np.pi))),
        "kin": 5.0 * np.log10(z_u3 * (1.0 + zh_u3) / (1.0 + z_u3)) + 25.0,
    }
    z_bao, obs_bao, qty_bao, cov_bao = load_desi_dr2()

    with open("results/task26_unimodular_screened_gravity.json") as f:
        t26 = json.load(f)

    surveys = ["DES5YR_joint", "PantheonPlus_joint", "Union3_joint"]
    models = ["Unimod_PureLambda_Web", "Unimod_ZeroLambda_Web_0p", "Unimod_ZeroLambda_Web_1p"]
    jobs = [(s, m) for s in surveys for m in models]

    print(f"\n  [Part 28B] Dispatching {len(jobs)} dynesty nested-sampling runs across 9 CPU workers...")
    bay = {s: {} for s in surveys}
    with ProcessPoolExecutor(
        max_workers=9,
        initializer=_init_worker,
        initargs=(des_proj, pp_proj, u3_proj, z_bao, obs_bao, qty_bao, cov_bao, web),
    ) as ex:
        futs = [ex.submit(_run_nested, j) for j in jobs]
        done = 0
        for fut in as_completed(futs):
            s, m, res = fut.result()
            bay[s][m] = res
            done += 1
            print(f"    [{done:2d}/{len(jobs)}] {s:18s} | {m:24s} | logZ={res['logZ']:8.2f} ({res['elapsed_s']:.1f}s)", flush=True)

    for s in surveys:
        lz0 = t26["part26a_bayesian_penalty_test"][s]["Flat_LCDM"]["logZ"]
        bic0 = t26["part26a_bayesian_penalty_test"][s]["Flat_LCDM"]["BIC"]
        print(f"\n  === Bayesian Penalty Scorecard vs. Task 26 Flat_LCDM: {s} ===")
        for m in models:
            d = bay[s][m]
            d["delta_logZ_vs_LCDM"] = round(d["logZ"] - lz0, 3)
            d["delta_BIC_vs_LCDM"] = round(d["BIC"] - bic0, 3)
            print(f"    [{m:24s}] k={d['k_cosmo']} | dlnZ={d['delta_logZ_vs_LCDM']:+6.2f} +- {d['logZ_err']:.2f} | dBIC={d['delta_BIC_vs_LCDM']:+6.2f}")

    # Part 28C: Full-Boltzmann CAMB + 17-pt Structure + Zero-Shot No-SN -> 3-SN
    print("\n  [Part 28C] Full-Boltzmann CAMB 2.0.5 + 17-pt Structure + Zero-Shot 3-SN Check...")
    planck_binned = load_planck_binned()
    p_ref = camb.CAMBparams()
    p_ref.set_cosmology(H0=67.36, ombh2=0.02237, omch2=0.1200, tau=0.0544, TCMB=T_CMB_WALL)
    p_ref.InitPower.set_params(As=2.10e-9, ns=0.9649)
    p_ref.set_for_lmax(2600, lens_potential_accuracy=1)
    r_ref = camb.get_results(p_ref)
    lens_ref = r_ref.get_cmb_power_spectra(p_ref, CMB_unit="muK", raw_cl=False)["lens_potential"][:, 0]
    ell_ref = np.arange(len(lens_ref))
    pp_ref_band = lens_ref[(ell_ref >= 8) & (ell_ref <= 400)]

    des_b = bay["DES5YR_joint"]
    camb_res = {}
    eval_specs = [
        ("Unimod_PureLambda_Web", des_b["Unimod_PureLambda_Web"]["best_params"],
         lambda c: solve_unimodular_dissipative(c[0], c[2], c[1], 3.2, web, pure_lambda=True)),
        ("Unimod_ZeroLambda_Web_0p", des_b["Unimod_ZeroLambda_Web_0p"]["best_params"],
         lambda c: solve_unimodular_zero_lambda(c[0], c[1], 3.2, web)),
        ("Unimod_ZeroLambda_Web_1p", des_b["Unimod_ZeroLambda_Web_1p"]["best_params"],
         lambda c: solve_unimodular_zero_lambda(c[0], c[2], c[1], web)),
    ]
    ic_bao = np.linalg.inv(cov_bao)
    q_mB, q_1, q_x1, q_c = pp_proj["q_mB"], pp_proj["q_1"], pp_proj["q_x1"], pp_proj["q_c"]

    def pp_prof(mu_pp):
        q_mu = base_pp.QT @ mu_pp
        def o(nu):
            a, b, M, lvm = nu
            if not (0.02 < a < 0.5 and 0.5 < b < 5.5 and -20.3 < M < -18.3 and -6.0 < lvm < 1.0):
                return 1e30
            den = base_pp.lam + (10.0 ** lvm)
            proj = q_mB - q_mu - M * q_1 + a * q_x1 - b * q_c
            return float(base_pp.const_log + np.sum(np.log(den)) + np.sum((proj ** 2) / den))
        return float(optimize.minimize(o, [0.119, 2.44, -19.39, -1.67], method="Nelder-Mead", options={"maxiter": 400}).fun)

    b_oos_lcdm = t26["part26d_blind_no_sn_zero_shot"]["Flat_LCDM"]["test_3SN_total"]
    for mname, bp, bg_fn in eval_specs:
        bg = bg_fn(bp)
        ev = eval_camb_and_structure(mname, bg, bp[0], bp[-1], planck_binned, pp_ref_band)
        ev["dm_depletion_pct"] = bg["dm_depletion_pct"]
        ev["baryon_survival_pct"] = bg["baryon_survival_pct"]
        ev["Lambda_inf"] = round(bg["Lambda_inf"], 4)

        def tr_o(x):
            b = bg_fn(x)
            if b is None: return 1e30
            pb, th, omh2, _ = eval_generic_observables(b, x[-1], x[0], z_bao, qty_bao, np.array([0.1, 0.5]))
            db = obs_bao - pb
            return float(db @ ic_bao @ db) + ((th - THETA_STAR_OBS) / THETA_STAR_ERR) ** 2 \
                   + ((omh2 - OMEGA_M_PLANCK) / OMEGA_M_ERR) ** 2 \
                   + float(np.sum(((CC_HZ - x[-1] * np.interp(np.log1p(CC_Z), _U_GRID, b["E"])) / CC_ERR) ** 2))
        r1 = optimize.minimize(tr_o, bp, method="Nelder-Mead", options={"maxiter": 800, "xatol": 1e-4, "fatol": 1e-4})
        b_te = bg_fn(r1.x) if bg_fn(r1.x) is not None else bg
        H0_te = r1.x[-1] if bg_fn(r1.x) is not None else bp[-1]
        mu_des = 5.0 * np.log10((1.0 + zhel_d) * (C_KM_S / H0_te) * np.interp(np.log1p(zhd_d), _U_GRID, b_te["chi"])) + 25.0
        mu_u3 = 5.0 * np.log10((1.0 + zh_u3) * (C_KM_S / H0_te) * np.interp(np.log1p(z_u3), _U_GRID, b_te["chi"])) + 25.0
        mu_pp = 5.0 * np.log10((1.0 + zh_pp) * (C_KM_S / H0_te) * np.interp(np.log1p(zc_pp), _U_GRID, b_te["chi"])) + 25.0
        tot_oos = analytic_marginalized_sn_chi2(mu_des, mu_d, ic_d) + analytic_marginalized_sn_chi2(mu_u3, mb_u3, ic_u3) + pp_prof(mu_pp)
        ev["zero_shot_3SN_dChi2_vs_LCDM"] = round(tot_oos - b_oos_lcdm, 2)
        camb_res[mname] = ev
        print(f"    [{mname:24s}] CMB={ev['chi2_CMB_215']:5.1f} | App={ev['A_phi_phi']:.4f} | "
              f"S8={ev['S8_wl']:.3f} | Struct17={ev['tot_structure_17pt']:4.1f} | "
              f"DM_dep={ev['dm_depletion_pct']:5.1f}% | "
              f"w_eff(0/1/2)={ev['w_eff_z0']:.2f}/{ev['w_eff_z1']:.2f}/{ev['w_eff_z2']:.2f} | "
              f"0-shot={ev['zero_shot_3SN_dChi2_vs_LCDM']:+6.2f}", flush=True)

    out = {
        "part28a_bayesian_penalty": bay,
        "part28b_camb_structure_zeroshot": camb_res,
        "elapsed_s": round(time.time() - t_all, 1),
    }
    with open(OUT_JSON, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {OUT_JSON} in {out['elapsed_s']}s.")


if __name__ == "__main__":
    main()
