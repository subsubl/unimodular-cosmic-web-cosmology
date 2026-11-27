"""
Task 9: Testing Physically Motivated Lambda = 0 / Beyond-LCDM Challengers
Against Flat LCDM on Pantheon+ P+1690 + DESI DR2 13-pt BAO + Full Planck 2018
(215-bin TT+TE+EE via CAMB 2.0.5) + 8-pt SDSS/BOSS/eBOSS RSD.

Following the falsification of two-domain Buchert-Timescape (Tasks 7-8), we
confront two genuinely Lambda_bare = 0 physical mechanisms that preserve the
exact Planck 2018 early universe (omega_m = 0.1424, r_d = 147.1 Mpc) against
Flat LCDM and phenomenological w0waCDM:

  1. CCBH_MD14 (Cosmologically Coupled Black Holes, k=3 Kerr-de Sitter / GEODEs;
     Croker et al. 2024, JCAP 10, 094):
     Fixed Madau-Dickinson (2014) cosmic star-formation rate density psi(z).
     ZERO extra cosmological parameters over Flat LCDM (k=6)!
     Matter converts into k=3 vacuum-interior BHs with physical density:
       rho_BH(z) = Xi * int_z^inf (1+z')^2 psi(z') / H(z') dz',
     and exact comoving matter conservation:
       Om_m(z) = Om_m_early - (Xi / rho_c0) * int_z^inf psi(z') / [(1+z') H(z')] dz'.
     (Baryon/matter depletion is small ~1-5% due to the (1+z_f)^3 mass-gain
     factor, and is tracked self-consistently!)

  2. CCBH_free (Cosmologically Coupled Black Holes with free SFRD turnover
     redshift z_peak in [1.0, 6.0], k=7):
     Tests whether shifting the BH formation peak (e.g. Pop III / high-z JWST
     black holes) improves the joint fit further.

  3. Collapse_Morphon (Structure-Triggered Backreaction Morphon, Lambda_bare = 0,
     k=7):
     Effective negative-pressure dark-energy density turns on proportionally to
     the Press-Schechter collapsed nonlinear fraction f_coll(z) = erfc(nu_0 * (1+z) / sqrt(2))
     with 1 extra structural parameter nu_0 (collapse threshold scale).

  Benchmarks:
  4. Flat_LCDM (k=6)
  5. w0waCDM (k=8)

All models are evaluated with:
  - Exact dynesty nested sampling (sample='rslice', bootstrap=0) on
    Pantheon+ P+1690 (z_min = 0.055 and 0.075) + DESI DR2 13-pt BAO + Planck
    (100*theta_* = 1.04109 +- 0.00030 AND omega_m_early = 0.1424 +- 0.0012).
  - Exact CAMB 2.0.5 full 215-bin Planck 2018 TT+TE+EE power-spectrum check
    and 8-pt RSD f*sigma_8(z) linear growth ODE check at each posterior peak.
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
from scipy import integrate, optimize, special
import dynesty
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
from task7_cmb_boltzmann import (
    load_planck_binned,
    solve_H0_eff_for_DM,
    compute_cmb_spectra,
    evaluate_planck_chi2,
    extract_peak_diagnostics,
    OMBH2_BBN,
    T_CMB_WALL,
)

OMEGA_M_PLANCK = 0.1424
OMEGA_M_ERR = 0.0012
OMEGA_R_WALL = 4.1834e-5
Z_STAR = 1089.92

# 8-point SDSS/BOSS/eBOSS RSD f*sigma_8 compilation (same as Task 5)
RSD_Z = np.array([0.02, 0.15, 0.38, 0.51, 0.61, 0.85, 1.48, 0.70])
RSD_FS8 = np.array([0.398, 0.490, 0.497, 0.458, 0.436, 0.315, 0.462, 0.473])
RSD_ERR = np.array([0.065, 0.145, 0.045, 0.038, 0.034, 0.095, 0.045, 0.041])

# Log-spaced z-grid from 0 to 1200 for fast exact background integration
_U_GRID = np.linspace(0.0, np.log(1.0 + 1200.0), 320)
_Z_GRID = np.expm1(_U_GRID)
_Z1_GRID = 1.0 + _Z_GRID


def sfrd_md14(z, z_peak=1.86):
    """
    Madau & Dickinson (2014) cosmic star-formation rate density shape
    (normalized to 1 at peak; z_peak=1.86 corresponds to denominator scale 2.9).
    """
    zp_scale = 2.9 * ((1.0 + z_peak) / 2.86)
    z1 = 1.0 + z
    return (z1 ** 2.7) / (1.0 + (z1 / zp_scale) ** 5.6)


def solve_ccbh_background(om_m_early, H0, z_peak=1.86, k_coup=3.0, n_iter=5):
    """
    Self-consistent flat (Omega_k = 0, Lambda_bare = 0) CCBH background with
    general coupling exponent k_coup in (0, 3] (M_BH ~ a^k_coup):
      E^2(z) = Om_m(z)*(1+z)^3 + Om_r0*(1+z)^4 + Om_BH(z)
    where:
      Om_BH(z) = C_xi * (1+z)^(3-k_coup) * int_u^{u_max} (1+z')^k_coup * psi(z') / E(z') du'
      Om_m(z)  = om_m_early - C_xi * int_u^{u_max} psi(z') / E(z') du'
    with C_xi uniquely fixed by spatial flatness E^2(0) = 1.
    """
    h = H0 / 100.0
    or0 = OMEGA_R_WALL / (h * h)
    if om_m_early <= 0.05 or om_m_early >= 0.95:
        return None

    psi = sfrd_md14(_Z_GRID, z_peak=z_peak)
    E = np.sqrt(om_m_early * (_Z1_GRID ** 3) + or0 * (_Z1_GRID ** 4) + (1.0 - om_m_early - or0))

    for _ in range(n_iter):
        f_bh = (_Z1_GRID ** k_coup) * psi / E
        f_dep = psi / E
        I_bh_raw = integrate.cumulative_trapezoid(f_bh[::-1], _U_GRID[::-1], initial=0.0)[::-1] * (-1.0)
        I_bh = (_Z1_GRID ** (3.0 - k_coup)) * I_bh_raw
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
        "E": E,
        "chi": chi,
        "Om_m_z": Om_m_z,
        "Om_bh_z": Om_bh_z,
        "Om_m0": float(Om_m_z[0]),
        "Om_bh0": float(Om_bh_z[0]),
        "f_dep_tot": float(C_xi * I_dep[0] / om_m_early),
    }


def solve_collapse_morphon_background(om_m0, H0, nu_0):
    """
    Structure-Triggered Backreaction Morphon (Lambda_bare = 0, flat early universe):
      Om_morph(z) = (1 - om_m0 - or0) * erfc(nu_0 * (1+z) / sqrt(2)) / erfc(nu_0 / sqrt(2))
    Turns on smoothly as nonlinear halos collapse (Press-Schechter fraction),
    vanishing exponentially at early times so Planck early universe is exact!
    """
    h = H0 / 100.0
    or0 = OMEGA_R_WALL / (h * h)
    if om_m0 <= 0.05 or om_m0 >= 0.95 or nu_0 <= 0.05 or nu_0 > 3.0:
        return None
    f0 = float(special.erfc(nu_0 / np.sqrt(2.0)))
    if f0 < 1e-12:
        return None
    f_coll = special.erfc(nu_0 * _Z1_GRID / np.sqrt(2.0)) / f0
    Om_morph = (1.0 - om_m0 - or0) * f_coll
    E2 = om_m0 * (_Z1_GRID ** 3) + or0 * (_Z1_GRID ** 4) + Om_morph
    if np.any(E2 <= 0):
        return None
    E = np.sqrt(E2)
    chi = integrate.cumulative_trapezoid(_Z1_GRID / E, _U_GRID, initial=0.0)
    return {"E": E, "chi": chi, "Om_m0": float(om_m0)}


def eval_generic_observables(bg, H0, om_m_early, z_bao, qty_bao, z_nodes):
    """Compute BAO vector, DM(z_*), and Chebyshev SN residuals from a background dict."""
    h = H0 / 100.0
    om_h2_early = om_m_early * (h * h)
    rd = rs_eh98(om_h2_early)
    rs_cmb = rd * (RS_PHYS_PLANCK / RD_PHYS_PLANCK)

    u_bao = np.log1p(z_bao)
    chi_b = np.interp(u_bao, _U_GRID, bg["chi"])
    E_b = np.interp(u_bao, _U_GRID, bg["E"])
    c_over_H0rd = C_KM_S / (H0 * rd)
    dm_b = c_over_H0rd * chi_b
    dh_b = c_over_H0rd / E_b
    pred_bao = np.empty(len(z_bao))
    for i, q in enumerate(qty_bao):
        if q == "DM_over_rs":
            pred_bao[i] = dm_b[i]
        elif q == "DH_over_rs":
            pred_bao[i] = dh_b[i]
        else:
            pred_bao[i] = (z_bao[i] * (dm_b[i] ** 2) * dh_b[i]) ** (1.0 / 3.0)

    dm_cmb = (C_KM_S / H0) * float(np.interp(np.log1p(Z_STAR), _U_GRID, bg["chi"]))
    theta_star = rs_cmb / dm_cmb

    u_nodes = np.log1p(z_nodes)
    chi_nodes = np.interp(u_nodes, _U_GRID, bg["chi"])
    dm_nodes = (C_KM_S / H0) * chi_nodes
    res_nodes = 5.0 * np.log10((1.0 + z_nodes) * dm_nodes / z_nodes)
    return pred_bao, theta_star, om_h2_early, res_nodes


def compute_rsd_growth_chi2(E_func_u, Om_m_func_u, sigma8_lcdm_anchor=0.811):
    """
    Solve linear perturbation growth ODE in lna = -u from z=500 to z=0:
      D'' + (2 + dlnE/dlna) D' - 1.5 * Omega_m(a) * D = 0
    anchored to the same early-universe Planck A_s (D(a_i) = a_i at z=500).
    """
    lna_grid = np.linspace(np.log(1.0 / 501.0), 0.0, 1200)
    u_g = -lna_grid
    E_g = E_func_u(u_g)
    Om_g = Om_m_func_u(u_g)
    dlnE_dlna = np.gradient(np.log(E_g), lna_grid)

    def rhs(lna, y):
        D, dD = y
        dlE = float(np.interp(lna, lna_grid, dlnE_dlna))
        Om = float(np.interp(lna, lna_grid, Om_g))
        return [dD, -(2.0 + dlE) * dD + 1.5 * Om * D]

    a_i = np.exp(lna_grid[0])
    sol = integrate.solve_ivp(rhs, (lna_grid[0], 0.0), [a_i, a_i], t_eval=lna_grid, rtol=1e-8, atol=1e-10)
    D = sol.y[0]
    f_arr = sol.y[1] / D
    # Compare against Planck flat LCDM (Om0=0.315) D_lcdm(0) = 0.7793
    D_lcdm_0 = 0.7793
    sig8_0 = sigma8_lcdm_anchor * (D[-1] / D_lcdm_0)
    fs8_arr = f_arr * sig8_0 * (D / D[-1])
    z_g = np.expm1(-lna_grid)
    fs8_pred = np.interp(RSD_Z, z_g[::-1], fs8_arr[::-1])
    chi2 = float(np.sum(((RSD_FS8 - fs8_pred) / RSD_ERR) ** 2))
    return {"sigma8_0": float(sig8_0), "S8": float(sig8_0 * np.sqrt(Om_g[-1] / 0.3)), "chi2_RSD_8pt": chi2}


_G = {}


def _init_worker(zcmb, zhel, mB, x1, c, COVd, z_bao, obs_bao, qty_bao, cov_bao):
    _G.update({
        "zcmb": zcmb, "zhel": zhel, "mB": mB, "x1": x1, "c": c, "COVd": COVd,
        "z_bao": z_bao, "obs_bao": obs_bao, "qty_bao": qty_bao, "cov_bao": cov_bao,
    })


def _run_one_task(args):
    warnings.filterwarnings("error", category=UserWarning, module="dynesty")
    z_min, model_name = args
    zcmb_all = _G["zcmb"]
    imin = int(np.argmax(zcmb_all >= z_min))
    N_sn = len(zcmb_all) - imin
    sub_cov = _G["COVd"][3 * imin:, 3 * imin:]

    zcmb = zcmb_all[imin:]
    zhel = _G["zhel"][imin:]
    mB = _G["mB"][imin:]
    x1 = _G["x1"][imin:]
    c = _G["c"][imin:]

    dummy = FastMuInterp(np.array([0.5, 0.8]), np.zeros((2, N_sn)))
    base_ll = FastDiracLikelihood(mB, x1, c, sub_cov, dummy)
    QT = base_ll.QT
    lam = base_ll.lam
    const_log = base_ll.const_log
    q_mB = QT @ mB
    q_1 = QT @ np.ones(N_sn)
    q_x1 = QT @ x1
    q_c = QT @ c

    z_nodes, L = build_cheb_basis(zcmb, n_nodes=16)
    q_kin = QT @ (5.0 * np.log10(zcmb * (1.0 + zhel) / (1.0 + zcmb)) + 25.0)
    QT_LT = np.ascontiguousarray(QT @ L.T)

    z_bao = _G["z_bao"]
    obs_bao = _G["obs_bao"]
    qty_bao = _G["qty_bao"]
    inv_cov_bao = np.linalg.inv(_G["cov_bao"])
    N_tot = N_sn + len(obs_bao) + 2  # +2 for Planck theta_* and omega_m

    def sn_ll(q_mu, alpha, beta, M, log10_VM):
        VM = 10.0 ** log10_VM
        proj = q_mB - q_mu - M * q_1 + alpha * q_x1 - beta * q_c
        denom = lam + VM
        return -0.5 * (const_log + np.sum(np.log(denom)) + np.sum((proj**2) / denom))

    if model_name == "Flat_LCDM":
        names = ["Om0", "H0", "alpha", "beta", "M", "log10_VM"]
        bounds = [(0.15, 0.50), (55.0, 80.0), (0.0, 1.0), (0.0, 7.0), (-20.3, -18.3), (-10.0, 4.0)]

        def ll_fn(theta):
            om0, H0, alpha, beta, M, lvm = theta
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
            return sn_ll(q_kin + QT_LT @ res_n, alpha, beta, M, lvm) + ll_bao + ll_cmb

    elif model_name == "w0waCDM":
        names = ["Om0", "w0", "wa", "H0", "alpha", "beta", "M", "log10_VM"]
        bounds = [(0.15, 0.50), (-1.8, -0.2), (-3.0, 1.5), (55.0, 80.0), (0.0, 1.0), (0.0, 7.0), (-20.3, -18.3), (-10.0, 4.0)]

        def ll_fn(theta):
            om0, w0, wa, H0, alpha, beta, M, lvm = theta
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
            return sn_ll(q_kin + QT_LT @ res_n, alpha, beta, M, lvm) + ll_bao + ll_cmb

    elif model_name == "CCBH_MD14":
        names = ["Om_early", "H0", "alpha", "beta", "M", "log10_VM"]
        bounds = [(0.15, 0.50), (55.0, 80.0), (0.0, 1.0), (0.0, 7.0), (-20.3, -18.3), (-10.0, 4.0)]

        def ll_fn(theta):
            om_e, H0, alpha, beta, M, lvm = theta
            bg = solve_ccbh_background(om_e, H0, z_peak=1.86)
            if bg is None:
                return -1e30
            pred_bao, th, om_h2, res_n = eval_generic_observables(bg, H0, om_e, z_bao, qty_bao, z_nodes)
            d_bao = obs_bao - pred_bao
            ll_bao = -0.5 * float(d_bao @ inv_cov_bao @ d_bao)
            ll_cmb = -0.5 * ((th - THETA_STAR_OBS) / THETA_STAR_ERR) ** 2 \
                     - 0.5 * ((om_h2 - OMEGA_M_PLANCK) / OMEGA_M_ERR) ** 2
            return sn_ll(q_kin + QT_LT @ res_n, alpha, beta, M, lvm) + ll_bao + ll_cmb

    elif model_name == "CCBH_free_zpeak":
        names = ["Om_early", "z_peak", "H0", "alpha", "beta", "M", "log10_VM"]
        bounds = [(0.15, 0.50), (0.5, 6.0), (55.0, 80.0), (0.0, 1.0), (0.0, 7.0), (-20.3, -18.3), (-10.0, 4.0)]

        def ll_fn(theta):
            om_e, zp, H0, alpha, beta, M, lvm = theta
            bg = solve_ccbh_background(om_e, H0, z_peak=zp)
            if bg is None:
                return -1e30
            pred_bao, th, om_h2, res_n = eval_generic_observables(bg, H0, om_e, z_bao, qty_bao, z_nodes)
            d_bao = obs_bao - pred_bao
            ll_bao = -0.5 * float(d_bao @ inv_cov_bao @ d_bao)
            ll_cmb = -0.5 * ((th - THETA_STAR_OBS) / THETA_STAR_ERR) ** 2 \
                     - 0.5 * ((om_h2 - OMEGA_M_PLANCK) / OMEGA_M_ERR) ** 2
            return sn_ll(q_kin + QT_LT @ res_n, alpha, beta, M, lvm) + ll_bao + ll_cmb

    elif model_name == "CCBH_general_k":
        names = ["Om_early", "k_coup", "H0", "alpha", "beta", "M", "log10_VM"]
        bounds = [(0.15, 0.50), (0.5, 3.0), (55.0, 80.0), (0.0, 1.0), (0.0, 7.0), (-20.3, -18.3), (-10.0, 4.0)]

        def ll_fn(theta):
            om_e, kc, H0, alpha, beta, M, lvm = theta
            bg = solve_ccbh_background(om_e, H0, z_peak=1.86, k_coup=kc)
            if bg is None:
                return -1e30
            pred_bao, th, om_h2, res_n = eval_generic_observables(bg, H0, om_e, z_bao, qty_bao, z_nodes)
            d_bao = obs_bao - pred_bao
            ll_bao = -0.5 * float(d_bao @ inv_cov_bao @ d_bao)
            ll_cmb = -0.5 * ((th - THETA_STAR_OBS) / THETA_STAR_ERR) ** 2 \
                     - 0.5 * ((om_h2 - OMEGA_M_PLANCK) / OMEGA_M_ERR) ** 2
            return sn_ll(q_kin + QT_LT @ res_n, alpha, beta, M, lvm) + ll_bao + ll_cmb

    elif model_name == "Collapse_Morphon":
        names = ["Om0", "nu_0", "H0", "alpha", "beta", "M", "log10_VM"]
        bounds = [(0.15, 0.50), (0.10, 2.50), (55.0, 80.0), (0.0, 1.0), (0.0, 7.0), (-20.3, -18.3), (-10.0, 4.0)]

        def ll_fn(theta):
            om0, nu0, H0, alpha, beta, M, lvm = theta
            bg = solve_collapse_morphon_background(om0, H0, nu0)
            if bg is None:
                return -1e30
            pred_bao, th, om_h2, res_n = eval_generic_observables(bg, H0, om0, z_bao, qty_bao, z_nodes)
            d_bao = obs_bao - pred_bao
            ll_bao = -0.5 * float(d_bao @ inv_cov_bao @ d_bao)
            ll_cmb = -0.5 * ((th - THETA_STAR_OBS) / THETA_STAR_ERR) ** 2 \
                     - 0.5 * ((om_h2 - OMEGA_M_PLANCK) / OMEGA_M_ERR) ** 2
            return sn_ll(q_kin + QT_LT @ res_n, alpha, beta, M, lvm) + ll_bao + ll_cmb

    ndim = len(bounds)
    lo = np.array([b[0] for b in bounds])
    span = np.array([b[1] - b[0] for b in bounds])
    rstate = np.random.default_rng(42)

    t_s = time.time()
    sampler = dynesty.NestedSampler(
        ll_fn, lambda u: lo + span * u, ndim=ndim, nlive=200,
        sample="rslice", slices=3, bootstrap=0, rstate=rstate,
    )
    sampler.run_nested(dlogz=0.15, print_progress=False)
    elapsed = time.time() - t_s

    res = sampler.results
    logZ = float(res.logz[-1])
    logZ_err = float(res.logzerr[-1])
    max_ll = float(np.max(res.logl))
    weights = np.exp(res.logwt - res.logz[-1])
    post = {}
    for j, pname in enumerate(names):
        qs = dynesty.utils.quantile(res.samples[:, j], [0.16, 0.50, 0.84], weights=weights)
        post[pname] = [float(qs[1]), float(qs[2] - qs[1]), float(qs[1] - qs[0])]
    bic = -2.0 * max_ll + ndim * np.log(N_tot)
    return z_min, model_name, {
        "logZ": logZ, "logZ_err": logZ_err, "max_logL": max_ll, "BIC": bic,
        "k": ndim, "N_tot": N_tot, "elapsed_s": round(elapsed, 2),
        "posteriors": post,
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

    zcmb = df["zCMB"].to_numpy()
    zhel = df["zHEL"].to_numpy()
    mB = df["mB"].to_numpy()
    x1 = df["x1"].to_numpy()
    c = df["c"].to_numpy()
    z_bao, obs_bao, qty_bao, cov_bao = load_desi_dr2()
    inv_cov_bao = np.linalg.inv(cov_bao)

    models = ["Flat_LCDM", "w0waCDM", "CCBH_MD14", "CCBH_free_zpeak", "CCBH_general_k", "Collapse_Morphon"]
    tasks = [(zc, m) for zc in [0.055, 0.075] for m in models]

    print(f"Running {len(tasks)} joint nested-sampling tasks (Pantheon+ + DESI DR2 + Planck theta_* & omega_m)...")
    with ProcessPoolExecutor(
        max_workers=10,
        initializer=_init_worker,
        initargs=(zcmb, zhel, mB, x1, c, COVd, z_bao, obs_bao, qty_bao, cov_bao),
    ) as ex:
        results_list = list(ex.map(_run_one_task, tasks))

    out = {"zmin_0.055": {}, "zmin_0.075": {}, "camb_and_rsd_verification": {}}
    for zc, m, res in results_list:
        out[f"zmin_{zc:.3f}"][m] = res

    for zc in [0.055, 0.075]:
        res = out[f"zmin_{zc:.3f}"]
        z0 = res["Flat_LCDM"]["logZ"]
        b0 = res["Flat_LCDM"]["BIC"]
        print(f"\n=== Task 9 Joint Sampler (P+1690 z_min={zc:.3f} + DESI DR2 + Planck theta_* & omega_m) ===")
        for m in models:
            v = res[m]
            p = v["posteriors"]
            extra = ", ".join(f"{k}={p[k][0]:.3f}" for k in list(p.keys())[:-4])
            print(f"  [{m:16s}] k={v['k']} ({v['elapsed_s']:5.1f}s) logZ={v['logZ']:8.2f}+-{v['logZ_err']:.2f} | "
                  f"d_lnZ={v['logZ']-z0:+6.2f} | d_BIC={v['BIC']-b0:+6.2f} | {extra}")

    # Full CAMB 215-bin Planck TT+TE+EE & 8-pt RSD verification at z_min=0.055 posterior medians
    print("\n=== Full CAMB 215-Bin Planck TT+TE+EE & 8-pt RSD Verification (z_min=0.055 medians) ===")
    planck_binned = load_planck_binned()
    for m in models:
        p = out["zmin_0.055"][m]["posteriors"]
        H0 = p["H0"][0]
        h = H0 / 100.0
        if m == "Flat_LCDM":
            om_e = p["Om0"][0]
            dm_star = flrw_dm_zstar(om_e, 0.0, -1.0, 0.0, H0)
            E_fn = lambda u: np.sqrt(om_e * np.exp(3*u) + (1.0 - om_e))
            Om_fn = lambda u: om_e * np.exp(3*u) / (E_fn(u)**2)
            bao_fn = lambda rd: flrw_bao_pred(z_bao, qty_bao, om_e, 0.0, -1.0, 0.0, H0, rd)
        elif m == "w0waCDM":
            om_e, w0, wa = p["Om0"][0], p["w0"][0], p["wa"][0]
            dm_star = flrw_dm_zstar(om_e, 0.0, w0, wa, H0)
            E_fn = lambda u: np.sqrt(om_e * np.exp(3*u) + (1.0 - om_e) * np.exp(3*(1+w0+wa)*u - 3*wa*(1-np.exp(-u))))
            Om_fn = lambda u: om_e * np.exp(3*u) / (E_fn(u)**2)
            bao_fn = lambda rd: flrw_bao_pred(z_bao, qty_bao, om_e, 0.0, w0, wa, H0, rd)
        elif m in ("CCBH_MD14", "CCBH_free_zpeak", "CCBH_general_k"):
            om_e = p["Om_early"][0]
            zp = p["z_peak"][0] if m == "CCBH_free_zpeak" else 1.86
            kc = p["k_coup"][0] if m == "CCBH_general_k" else 3.0
            bg = solve_ccbh_background(om_e, H0, z_peak=zp, k_coup=kc)
            dm_star = (C_KM_S / H0) * float(np.interp(np.log1p(Z_STAR), _U_GRID, bg["chi"]))
            E_fn = lambda u, b=bg: np.interp(u, _U_GRID, b["E"])
            Om_fn = lambda u, b=bg: (np.interp(u, _U_GRID, b["Om_m_z"]) * np.exp(3*u)) / (np.interp(u, _U_GRID, b["E"])**2)
            def bao_fn(rd, b=bg):
                ub = np.log1p(z_bao)
                dm = (C_KM_S / (H0 * rd)) * np.interp(ub, _U_GRID, b["chi"])
                dh = (C_KM_S / (H0 * rd)) / np.interp(ub, _U_GRID, b["E"])
                return np.array([dm[i] if q == "DM_over_rs" else (dh[i] if q == "DH_over_rs" else (z_bao[i]*dm[i]**2*dh[i])**(1/3)) for i, q in enumerate(qty_bao)])
        elif m == "Collapse_Morphon":
            om_e, nu0 = p["Om0"][0], p["nu_0"][0]
            bg = solve_collapse_morphon_background(om_e, H0, nu0)
            dm_star = (C_KM_S / H0) * float(np.interp(np.log1p(Z_STAR), _U_GRID, bg["chi"]))
            E_fn = lambda u, b=bg: np.interp(u, _U_GRID, b["E"])
            Om_fn = lambda u, b=bg, oe=om_e: (oe * np.exp(3*u)) / (np.interp(u, _U_GRID, b["E"])**2)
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
        rsd = compute_rsd_growth_chi2(E_fn, Om_fn)

        out["camb_and_rsd_verification"][m] = {
            "omega_m_early": float(om_h2),
            "rdrag_CAMB_Mpc": float(rd_camb),
            "100_theta_star_CAMB": float(100.0 * sp["derived"]["rstar"] / dm_star),
            "chi2_CMB_215": chi2_cmb["chi2_total"],
            "chi2_DESI_13pt_CAMB_rd": chi2_desi,
            **rsd,
        }
        print(f"  [{m:16s}] om_m={om_h2:.4f} | r_d={rd_camb:.2f} | 100*theta*={100*sp['derived']['rstar']/dm_star:.5f} | "
              f"CMB={chi2_cmb['chi2_total']:.1f}/215 | DESI={chi2_desi:.2f} | S8={rsd['S8']:.3f} (RSD chi2={rsd['chi2_RSD_8pt']:.2f})")

    os.makedirs("results", exist_ok=True)
    with open("results/task9_beyond_lcdm_challengers.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved results/task9_beyond_lcdm_challengers.json in {time.time() - t0:.1f}s.")


if __name__ == "__main__":
    main()
