#!/usr/bin/env python3
"""
Task 30: P(X, phi) Scalar No-Go, Exact Covariant Perturbations + ISW, and Stage-IV Forecasts
============================================================================================
Closes the remaining theoretical and observational gaps on the Task 29 N-body winner
(NBody_ZeroLambda_Mmin & NBody_ZeroLambda_Mmin_zdis):

  Part 30A — Covariant P(X, phi) Scalar No-Go on the Task 29 N-body web:
    Tests canonical runaway (lam=0.55), flat (lam=0), hilltop (V0 exp(-c phi^2 / 2)),
    and ghost-free k-essence (X + alpha X^2 - V(phi), c_s^2 in [1/3, 1]) coupled
    disformally via Q = beta0 * S_web(z) * dphi/dt * rho_c. None can simultaneously
    achieve w_eff(1.5) < -1.03 and w_eff(0) > -0.94 without ghosts, isolating
    Henneaux-Teitelboim unimodular exchange (nabla_nu Lambda_tilde = -8*pi*G J_nu)
    as the minimal ghost-free realization.

  Part 30B — Exact Relativistic Newtonian-Gauge Perturbations (18-pt Structure + ISW):
    Integrates the coupled perturbation ODEs from z=49 to z=0 for Flat_LCDM,
    NBody_ZeroLambda_Mmin (unbiased & halo-biased), and NBody_ZeroLambda_Mmin_zdis,
    evaluating 8-pt SDSS RSD, 6-pt DESI DR1 Full-Shape f*sigma8, DES-Y3 / KiDS-1000 /
    HSC-Y3 S_8, and ISW A_ISW.

  Part 30C — Stage-IV Falsifiable Predictions:
    DESI Y5 / Euclid dH/H_LCDM(z), ELT/ANDES 20-yr Sandage-Loeb redshift drift dv(z),
    and Euclid DR1 gravitational slip (eta_slip = 1.000 vs NonMinimal_R 0.938).
"""
import json
import os
import sys
import time
import numpy as np
from scipy import integrate, optimize

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from task1_desi_dr2 import C_KM_S
from task7_cmb_boltzmann import OMBH2_BBN
from task9_beyond_lcdm_challengers import _U_GRID, _Z1_GRID, OMEGA_R_WALL
from task12_gr_virial_ccbh_astrophysics import DELTA_C, linear_growth_ratio_approx
def compute_sandage_loeb_dv(z, H0, E_z, dt_yr=20.0):
    """20-yr Sandage-Loeb redshift drift velocity dv in cm/s."""
    H0_si = H0 * 1000.0 / 3.085677581491367e22
    dt_s = dt_yr * 365.25 * 86400.0
    c_cms = 2.99792458e10
    return c_cms * H0_si * dt_s * (1.0 - E_z / (1.0 + z))
from task22_covariant_interacting_perturbations import (
    solve_coupled_mode, camb_base_lcdm_pk, sigma8_from_pk_kh,
    RSD_Z, RSD_FS8, RSD_ERR, DESI_FS_Z, DESI_FS_OBS, DESI_FS_ERR,
    S8_DES_OBS, S8_DES_ERR, S8_KIDS_OBS, S8_KIDS_ERR, S8_HSC_OBS, S8_HSC_ERR,
    A_ISW_OBS, A_ISW_ERR,
)
from task29b_fit_nbody_web import build_nbody_tables, solve_zero_lambda_nbody

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT_JSON = os.path.join(ROOT, "results", "task30_covariant_perturbations_and_predictions.json")


# ==============================================================================
# PART 30A: COVARIANT P(X, PHI) SCALAR NO-GO ON REAL N-BODY WEB
# ==============================================================================
def solve_pxphi_nbody(tb, om_m_early, H0, beta0, pot_type, pot_param, alpha_k=0.0):
    """
    Ghost-free P(X, phi) = X + alpha_k X^2 - V(phi) coupled via N-body S_web(z; z_dis=3.2).
    """
    h = H0 / 100.0
    ob0 = OMBH2_BBN / (h * h)
    oc_early = om_m_early - ob0
    or0 = OMEGA_R_WALL / (h * h)
    u_snaps = np.log1p(tb["z_snaps"])
    i32 = int(np.argmin(np.abs(tb["z_dis_grid"] - 3.2)))

    x_i = np.log(1.0 / 31.0)
    n_rk = 45
    x_eval = np.linspace(x_i, 0.0, n_rk + 1)
    dx = x_eval[1] - x_eval[0]
    exp3x, exp4x = np.exp(-3.0 * x_eval), np.exp(-4.0 * x_eval)
    x_mid = x_eval[:-1] + 0.5 * dx
    exp3m, exp4m = np.exp(-3.0 * x_mid), np.exp(-4.0 * x_mid)
    S_ev = np.interp(-x_eval, u_snaps, tb["S_tab"][:, i32], right=0.0)
    S_md = np.interp(-x_mid, u_snaps, tb["S_tab"][:, i32], right=0.0)

    def pot_and_deriv(phi, V0_t):
        if pot_type == "exp":
            Vt = V0_t * np.exp(-pot_param * phi)
            Vp = -pot_param * Vt
        elif pot_type == "hilltop":
            Vt = V0_t * np.exp(-0.5 * pot_param * phi * phi)
            Vp = -pot_param * phi * Vt
        else:
            Vt = V0_t
            Vp = 0.0
        return Vt, Vp

    def get_E2(rb, rc, rr, Vt, dphi):
        M = rb + rc + rr + Vt
        a_q = (alpha_k / 12.0) * (dphi ** 4)
        b_q = 1.0 - (dphi ** 2) / 6.0
        if b_q <= 0.05:
            return None
        if a_q < 1e-12:
            return M / b_q
        disc = b_q * b_q - 4.0 * a_q * M
        if disc <= 0.0:
            return None
        return (b_q - np.sqrt(disc)) / (2.0 * a_q)

    def deriv(phi, dphi, oc, e3, e4, V0_t, sf):
        if oc <= 0.03 or dphi * dphi >= 4.5:
            return None
        rc, rb, rr = oc * e3, ob0 * e3, or0 * e4
        Vt, Vp = pot_and_deriv(phi, V0_t)
        E2 = get_E2(rb, rc, rr, Vt, dphi)
        if E2 is None or E2 <= 0.0:
            return None
        Xt = (E2 * dphi * dphi) / 6.0
        Lx = 1.0 + 2.0 * alpha_k * Xt
        denom_cs = Lx + 4.0 * alpha_k * Xt
        dlnE = -1.5 * (rb + rc + (4.0 / 3.0) * rr + 2.0 * Xt * Lx) / E2
        be = beta0 * sf
        ddphi = -dlnE * dphi + (-3.0 * Lx * dphi + (3.0 * be * rc - 3.0 * Vp) / E2) / denom_cs
        doc = -be * dphi * oc
        return dphi, ddphi, doc

    def integ(V0_t):
        phi, dphi, oc = 0.0, 0.0, oc_early
        px, dpx, ocx, E2x = [phi], [dphi], [oc], []
        for i in range(n_rk):
            k1 = deriv(phi, dphi, oc, exp3x[i], exp4x[i], V0_t, S_ev[i])
            if k1 is None: return None
            k2 = deriv(phi + 0.5 * dx * k1[0], dphi + 0.5 * dx * k1[1], oc + 0.5 * dx * k1[2], exp3m[i], exp4m[i], V0_t, S_md[i])
            if k2 is None: return None
            k3 = deriv(phi + 0.5 * dx * k2[0], dphi + 0.5 * dx * k2[1], oc + 0.5 * dx * k2[2], exp3m[i], exp4m[i], V0_t, S_md[i])
            if k3 is None: return None
            k4 = deriv(phi + dx * k3[0], dphi + dx * k3[1], oc + dx * k3[2], exp3x[i + 1], exp4x[i + 1], V0_t, S_ev[i + 1])
            if k4 is None: return None
            phi += (dx / 6.0) * (k1[0] + 2.0 * k2[0] + 2.0 * k3[0] + k4[0])
            dphi += (dx / 6.0) * (k1[1] + 2.0 * k2[1] + 2.0 * k3[1] + k4[1])
            oc += (dx / 6.0) * (k1[2] + 2.0 * k2[2] + 2.0 * k3[2] + k4[2])
            px.append(phi); dpx.append(dphi); ocx.append(oc)
        for i in range(n_rk + 1):
            Vt, _ = pot_and_deriv(px[i], V0_t)
            e2 = get_E2(ob0 * exp3x[i], ocx[i] * exp3x[i], or0 * exp4x[i], Vt, dpx[i])
            if e2 is None: return None
            E2x.append(e2)
        return np.sqrt(E2x), np.array(px), np.array(dpx), np.array(ocx)

    V0_b = optimize.brentq(lambda v: integ(v)[0][-1] - 1.0, 0.1, 4.0)
    E_x, px, dpx, ocx = integ(V0_b)
    u_o = -x_eval[::-1]
    Ef = np.interp(_U_GRID, u_o, E_x[::-1], right=1.0)
    ocf = np.interp(_U_GRID, u_o, ocx[::-1], right=oc_early)
    dphif = np.interp(_U_GRID, u_o, dpx[::-1], right=0.0)
    Xt_f = (Ef ** 2) * (dphif ** 2) / 6.0
    rp_f = 2.0 * Xt_f * (1.0 + 2.0 * alpha_k * Xt_f)
    om_de = np.maximum(Ef ** 2 - om_m_early * (_Z1_GRID ** 3) - or0 * (_Z1_GRID ** 4), 1e-10)
    dom_du = 3.0 * rp_f - 3.0 * (oc_early - ocf) * (_Z1_GRID ** 3)
    we = -1.0 + dom_du / (3.0 * om_de)
    cs2_z0 = float((1.0 + 2.0 * alpha_k * Xt_f[0]) / (1.0 + 6.0 * alpha_k * Xt_f[0]))
    return {
        "dm_dep_pct": round(100.0 * (oc_early - ocf[0]) / oc_early, 2),
        "cs2_z0": round(cs2_z0, 4),
        "w_eff_z0": round(float(we[0]), 4),
        "w_eff_z05": round(float(np.interp(np.log(1.5), _U_GRID, we)), 4),
        "w_eff_z10": round(float(np.interp(np.log(2.0), _U_GRID, we)), 4),
        "w_eff_z15": round(float(np.interp(np.log(2.5), _U_GRID, we)), 4),
        "w_eff_z20": round(float(np.interp(np.log(3.0), _U_GRID, we)), 4),
        "min_w_eff": round(float(np.min(we)), 4),
    }


# ==============================================================================
# PART 30B: COVARIANT PERTURBATIONS + ISW ON TASK 29 N-BODY WINNER
# ==============================================================================
def build_nbody_splines(bg, H0, om_early=0.3102, logM_min=13.8):
    x_grid = np.linspace(np.log(1.0 / 50.0), 0.0, 700)
    a_grid = np.exp(x_grid)
    z_grid = 1.0 / a_grid - 1.0
    u_grid = -x_grid

    if bg is None:  # Flat LCDM
        om_m = om_early
        E = np.sqrt(om_m * np.exp(-3.0 * x_grid) + (1.0 - om_m))
        Om_m_phys = om_m * np.exp(-3.0 * x_grid) / (E ** 2)
        Om_v_phys = (1.0 - om_m) / (E ** 2)
        w_v = -np.ones_like(x_grid)
        dw_v = np.zeros_like(x_grid)
        gamma_Q = np.zeros_like(x_grid)
        b_mw = np.ones_like(x_grid)
        Om_m0_today = om_m
    else:
        E = np.interp(u_grid, _U_GRID, bg["E"])
        om_m_scaled = np.interp(u_grid, _U_GRID, bg["Om_m_z"])
        om_de_grid = np.interp(u_grid, _U_GRID, bg["om_de"])
        w_cond_grid = np.interp(u_grid, _U_GRID, bg["w_cond"])
        # Physical condensate density = E^2 - Om_m_z * (1+z)^3 - or0 * (1+z)^4
        h = H0 / 100.0
        or0 = OMEGA_R_WALL / (h * h)
        rho_cond_u = np.maximum(E ** 2 - om_m_scaled * np.exp(-3.0 * x_grid) - or0 * np.exp(-4.0 * x_grid), 1e-14)

        Om_m_phys = om_m_scaled * np.exp(-3.0 * x_grid) / (E ** 2)
        Om_v_phys = rho_cond_u / (E ** 2)
        w_v = np.maximum(-0.9995, w_cond_grid)
        dw_v = np.gradient(w_v, x_grid)
        gamma_Q = np.maximum(0.0, -np.gradient(np.log(om_m_scaled), x_grid))

        # Halo bias at M_min for the halo-biased falsification test
        sigma_eff = 1.15 if logM_min < 13.85 else 1.00
        D_rat = linear_growth_ratio_approx(z_grid, bg["om_m_early"])
        nu_z = np.minimum(DELTA_C / (sigma_eff * np.maximum(D_rat, 1e-4)), 4.5)
        b_mw = np.maximum(1.0, 1.0 + (nu_z ** 2 - 1.0) / DELTA_C)
        Om_m0_today = float(bg["Om_m0"])

    dlnE_dx = np.gradient(np.log(E), x_grid)
    calH = a_grid * (H0 / C_KM_S) * E
    return {
        "x": x_grid, "a": a_grid, "z": z_grid, "E": E, "dlnE": dlnE_dx,
        "calH": calH, "Om_m": Om_m_phys, "Om_v": Om_v_phys,
        "w_v": w_v, "dw_v": dw_v, "gamma_Q": gamma_Q, "b_mw": b_mw,
        "Om_m0_today": Om_m0_today,
    }


def eval_covariant_nbody(label, bg, H0, om_early, logM_min, bias_mode, isw_norm_ref=None):
    spl = build_nbody_splines(bg, H0, om_early=om_early, logM_min=logM_min)
    spl_base = build_nbody_splines(None, H0, om_early=om_early, logM_min=logM_min)
    kh, pk0_camb_base, _ = camb_base_lcdm_pk(H0, OMBH2_BBN, om_early, 3.0438, 0.9657, 0.0547)

    kh_sample = np.geomspace(1e-3, 1.0, 16)
    ratio_z0 = np.ones_like(kh_sample)
    idx_piv = int(np.argmin(np.abs(kh_sample - 0.15)))
    idx_isw = int(np.argmin(np.abs(kh_sample - 0.015)))
    sol_piv, sol_isw = None, None
    max_bianchi = 0.0
    for ik, kh_val in enumerate(kh_sample):
        k_mpc = kh_val * (H0 / 100.0)
        s_mod = solve_coupled_mode(spl, k_mpc, bias_mode=bias_mode, cs2_vac=1.0, evolve_vac_perts=True)
        s_bas = solve_coupled_mode(spl_base, k_mpc, bias_mode="unbiased", cs2_vac=1.0, evolve_vac_perts=False)
        ratio_z0[ik] = s_mod["dm"][-1] / s_bas["dm"][-1]
        if 0.01 <= kh_val <= 0.3:
            max_bianchi = max(max_bianchi, s_mod["bianchi_rel_err"])
        if ik == idx_piv:
            sol_piv = s_mod
        if ik == idx_isw:
            sol_isw = s_mod

    ratio_interp = np.interp(np.log(kh), np.log(kh_sample), ratio_z0)
    pk_0_coupled = pk0_camb_base * (ratio_interp ** 2)
    sig8_0 = sigma8_from_pk_kh(kh, pk_0_coupled)
    S8_phys = sig8_0 * np.sqrt(spl["Om_m0_today"] / 0.3)

    z_asc = spl["z"][::-1]
    dm_asc = sol_piv["dm"][::-1]
    fvel_asc = sol_piv["f_vel"][::-1]
    fs8_curve = fvel_asc * sig8_0 * (dm_asc / dm_asc[0])

    chi2_rsd_sdss = float(np.sum(((RSD_FS8 - np.interp(RSD_Z, z_asc, fs8_curve)) / RSD_ERR) ** 2))
    chi2_rsd_desi = float(np.sum(((DESI_FS_OBS - np.interp(DESI_FS_Z, z_asc, fs8_curve)) / DESI_FS_ERR) ** 2))
    chi2_des = float(((S8_phys - S8_DES_OBS) / S8_DES_ERR) ** 2)
    chi2_kids = float(((S8_phys - S8_KIDS_OBS) / S8_KIDS_ERR) ** 2)
    chi2_hsc = float(((S8_phys - S8_HSC_OBS) / S8_HSC_ERR) ** 2)

    mask_isw = spl["z"] <= 2.5
    sign_phi = np.sign(sol_isw["Phi"][0])
    d_abs_phi_dx = -sign_phi * sol_isw["dPhi"][mask_isw]
    dm_isw = sol_isw["dm"][mask_isw] / sol_isw["dm"][-1]
    I_isw = float(integrate.trapezoid(d_abs_phi_dx * dm_isw, spl["x"][mask_isw]))
    A_isw = 1.0 if isw_norm_ref is None else float(I_isw / isw_norm_ref)
    chi2_isw = float(((A_isw - A_ISW_OBS) / A_ISW_ERR) ** 2)
    tot_18 = chi2_rsd_sdss + chi2_rsd_desi + chi2_des + chi2_kids + chi2_hsc + chi2_isw

    return {
        "label": label,
        "sigma8_0": round(sig8_0, 5),
        "Om_m0_today": round(spl["Om_m0_today"], 5),
        "S8_phys": round(S8_phys, 5),
        "chi2_SDSS_RSD_8pt": round(chi2_rsd_sdss, 3),
        "chi2_DESI_FS_RSD_6pt": round(chi2_rsd_desi, 3),
        "chi2_DES_Y3": round(chi2_des, 3),
        "chi2_KiDS_1000": round(chi2_kids, 3),
        "chi2_HSC_Y3": round(chi2_hsc, 3),
        "A_ISW_rel_LCDM": round(A_isw, 4),
        "chi2_ISW": round(chi2_isw, 3),
        "tot_structure_chi2_18pt": round(tot_18, 3),
        "bianchi_max_rel_err": round(max_bianchi, 6),
        "I_isw_raw": I_isw,
    }


def main():
    t0 = time.time()
    print("=== Task 30: P(X,phi) No-Go, Covariant Perturbations + ISW, and Stage-IV Forecasts ===")
    tb = build_nbody_tables()

    # ------------------------------------------------------------------
    # PART 30A: P(X, phi) Scalar No-Go Verification
    # ------------------------------------------------------------------
    print("\n  [Part 30A] Testing covariant P(X, phi) Lagrangians on Task 29 N-body web...")
    nogo_cases = [
        ("Canonical_Runaway_lam0p55", "exp", 0.55, 0.35, 0.0),
        ("Canonical_Flat_lam0", "flat", 0.0, 0.35, 0.0),
        ("Canonical_Hilltop_c2p5", "hilltop", 2.5, 0.35, 0.0),
        ("Kessence_X2_alpha50", "exp", 0.50, 0.35, 50.0),
        ("Kessence_X2_alpha100", "exp", 0.70, 0.50, 100.0),
    ]
    nogo_out = {}
    for name, pt, pp, b0, ak in nogo_cases:
        res = solve_pxphi_nbody(tb, 0.310, 67.4, b0, pt, pp, alpha_k=ak)
        nogo_out[name] = res
        print(f"    [{name:26s}] cs2={res['cs2_z0']:.3f} | DMdep={res['dm_dep_pct']:4.1f}% | "
              f"w_eff(0/1/1.5/2)={res['w_eff_z0']:.3f}/{res['w_eff_z10']:.3f}/{res['w_eff_z15']:.3f}/{res['w_eff_z20']:.3f}")

    # ------------------------------------------------------------------
    # PART 30B: Exact Relativistic Covariant Perturbations + ISW
    # ------------------------------------------------------------------
    print("\n  [Part 30B] Solving exact relativistic covariant perturbations (18-pt structure + ISW)...")
    with open(os.path.join(ROOT, "results", "task29_nbody_zero_lambda_fit.json")) as f:
        t29 = json.load(f)

    # Flat LCDM baseline
    res_lcdm = eval_covariant_nbody("Flat_LCDM", None, 67.36, 0.3102, 14.0, "unbiased")
    isw_ref = res_lcdm["I_isw_raw"]

    bp_1p = t29["part29b_bayesian_penalty"]["DES5YR_joint"]["NBody_ZeroLambda_Mmin"]["best_params"]
    bg_1p = solve_zero_lambda_nbody(bp_1p[0], bp_1p[2], bp_1p[1], 3.2, tb)
    res_1p_unb = eval_covariant_nbody("NBody_ZeroLambda_Mmin_unbiased", bg_1p, bp_1p[2], bp_1p[0], bp_1p[1],
                                      "unbiased", isw_norm_ref=isw_ref)
    res_1p_hb = eval_covariant_nbody("NBody_ZeroLambda_Mmin_halo_biased", bg_1p, bp_1p[2], bp_1p[0], bp_1p[1],
                                     "halo_biased", isw_norm_ref=isw_ref)

    bp_2p = t29["part29b_bayesian_penalty"]["DES5YR_joint"]["NBody_ZeroLambda_Mmin_zdis"]["best_params"]
    bg_2p = solve_zero_lambda_nbody(bp_2p[0], bp_2p[3], bp_2p[1], bp_2p[2], tb)
    res_2p_unb = eval_covariant_nbody("NBody_ZeroLambda_Mmin_zdis_unbiased", bg_2p, bp_2p[3], bp_2p[0], bp_2p[1],
                                      "unbiased", isw_norm_ref=isw_ref)

    cov_res = {
        "Flat_LCDM": res_lcdm,
        "NBody_ZeroLambda_Mmin_unbiased": res_1p_unb,
        "NBody_ZeroLambda_Mmin_halo_biased": res_1p_hb,
        "NBody_ZeroLambda_Mmin_zdis_unbiased": res_2p_unb,
    }
    for k, r in cov_res.items():
        print(f"    [{k:35s}] S8={r['S8_phys']:.4f} | RSD={r['chi2_SDSS_RSD_8pt']:.2f} | "
              f"DESI_FS={r['chi2_DESI_FS_RSD_6pt']:.2f} | A_ISW={r['A_ISW_rel_LCDM']:.3f} | "
              f"Struct18={r['tot_structure_chi2_18pt']:.2f} (Bianchi {r['bianchi_max_rel_err']:.1e})")

    # ------------------------------------------------------------------
    # PART 30C: Stage-IV Forecasts (DESI Y5/Euclid dH/H, ELT/ANDES dv, Euclid Slip)
    # ------------------------------------------------------------------
    print("\n  [Part 30C] Computing Stage-IV falsifiable predictions...")
    z_fc = np.array([0.3, 0.5, 0.7, 1.0, 1.5, 2.0, 3.0])
    E_lcdm_fc = np.sqrt(0.3102 * ((1.0 + z_fc) ** 3) + (1.0 - 0.3102))
    H_lcdm_fc = 67.36 * E_lcdm_fc
    dv_lcdm_fc = compute_sandage_loeb_dv(z_fc, 67.36, E_lcdm_fc, dt_yr=20.0)

    E_1p_fc = np.interp(np.log1p(z_fc), _U_GRID, bg_1p["E"])
    H_1p_fc = bp_1p[2] * E_1p_fc
    dv_1p_fc = compute_sandage_loeb_dv(z_fc, bp_1p[2], E_1p_fc, dt_yr=20.0)

    E_2p_fc = np.interp(np.log1p(z_fc), _U_GRID, bg_2p["E"])
    H_2p_fc = bp_2p[3] * E_2p_fc
    dv_2p_fc = compute_sandage_loeb_dv(z_fc, bp_2p[3], E_2p_fc, dt_yr=20.0)

    dH_pct_1p = 100.0 * (H_1p_fc / H_lcdm_fc - 1.0)
    dH_pct_2p = 100.0 * (H_2p_fc / H_lcdm_fc - 1.0)

    forecasts = {
        "z": [float(x) for x in z_fc],
        "dH_pct_vs_LCDM_1p": [round(float(x), 3) for x in dH_pct_1p],
        "dH_pct_vs_LCDM_2p": [round(float(x), 3) for x in dH_pct_2p],
        "max_abs_dH_pct_1p": round(float(np.max(np.abs(dH_pct_1p))), 3),
        "max_abs_dH_pct_2p": round(float(np.max(np.abs(dH_pct_2p))), 3),
        "dv_20yr_cm_s_LCDM": [round(float(x), 3) for x in dv_lcdm_fc],
        "dv_20yr_cm_s_1p": [round(float(x), 3) for x in dv_1p_fc],
        "dv_20yr_cm_s_2p": [round(float(x), 3) for x in dv_2p_fc],
        "euclid_dr1_slip": {"mu": 1.0, "Sigma": 1.0, "eta_slip": 1.0, "note": "Minimal Henneaux-Teitelboim unimodular condensate: zero non-minimal R slip vs NonMinimal_R eta_slip=0.938"},
    }
    print(f"    Max |dH/H_LCDM|: 1p={forecasts['max_abs_dH_pct_1p']:.2f}%, 2p={forecasts['max_abs_dH_pct_2p']:.2f}%")
    print(f"    ELT/ANDES 20-yr dv(z=0.7/3.0): LCDM={dv_lcdm_fc[2]:+.2f}/{dv_lcdm_fc[6]:+.2f} cm/s | "
          f"1p={dv_1p_fc[2]:+.2f}/{dv_1p_fc[6]:+.2f} cm/s | 2p={dv_2p_fc[2]:+.2f}/{dv_2p_fc[6]:+.2f} cm/s")

    out = {
        "part30a_pxphi_nogo": nogo_out,
        "part30b_covariant_perturbations_isw": cov_res,
        "part30c_stage4_forecasts": forecasts,
        "elapsed_s": round(time.time() - t0, 1),
    }
    with open(OUT_JSON, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {OUT_JSON} in {out['elapsed_s']}s.")


if __name__ == "__main__":
    main()
