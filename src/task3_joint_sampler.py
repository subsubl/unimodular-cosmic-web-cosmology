"""
Task 3: Joint Pantheon+ (P+1690) + DESI DR2 BAO + Planck theta_* Sampler.
Fixes the dynesty ellipsoidal-bootstrap warning/looping by using slice sampling
(sample='rslice', bootstrap=0) and pre-projected O(N) Schur-eigenbasis likelihoods
with 16-node Chebyshev interpolation in ln(1+z) for general FLRW models.
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import sys
import json
import time
import warnings
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import pandas as pd
from scipy import optimize
from scipy.interpolate import RegularGridInterpolator
import dynesty

sys.path.insert(0, os.path.dirname(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'data', 'SNe-PantheonPlus-Analysis'))
from task1_desi_dr2 import load_desi_dr2, timescape_predictions, C_KM_S
from task2_pantheon_sweep import FastDiracLikelihood, build_mu_grids, FastMuInterp
from distmod import timescape as TS_distmod

THETA_STAR_OBS = 1.04109e-2
THETA_STAR_ERR = 0.00030e-2
Z_STAR = 1089.92
RS_PHYS_PLANCK = 144.43
RD_PHYS_PLANCK = 147.09

# 64-pt Gauss-Legendre nodes for CMB z_* integral
_X_GL64, _W_GL64 = np.polynomial.legendre.leggauss(64)
_U_CMB = 0.5 * np.log(1.0 + Z_STAR) * (_X_GL64 + 1.0)
_W_CMB = 0.5 * np.log(1.0 + Z_STAR) * _W_GL64 * np.exp(_U_CMB)
_Z_CMB_GL = np.expm1(_U_CMB)

# 24-pt Gauss-Legendre nodes for BAO & SN comoving distances
_X_GL24, _W_GL24 = np.polynomial.legendre.leggauss(24)


def rs_eh98(om_h2, ob_h2=0.02237):
    return 147.09 * (om_h2 / 0.1430)**(-0.25351) * (ob_h2 / 0.02237)**(-0.12807)


def flrw_chi_vec(z_arr, om0, ok0, w0, wa):
    ol0 = 1.0 - om0 - ok0
    z_pts = 0.5 * z_arr[:, None] * (_X_GL24[None, :] + 1.0)
    a_pts = 1.0 / (1.0 + z_pts)
    de = a_pts**(-3.0 * (1.0 + w0 + wa)) * np.exp(-3.0 * wa * (1.0 - a_pts))
    val = om0 * (1.0 + z_pts)**3 + ok0 * (1.0 + z_pts)**2 + ol0 * de
    if np.any(val <= 0):
        return None
    return 0.5 * z_arr * np.sum(_W_GL24[None, :] / np.sqrt(val), axis=1)


def flrw_dm_zstar(om0, ok0, w0, wa, H0):
    ol0 = 1.0 - om0 - ok0
    h = H0 / 100.0
    or0 = 4.1834e-5 / (h**2)
    a_pts = 1.0 / (1.0 + _Z_CMB_GL)
    de = a_pts**(-3.0 * (1.0 + w0 + wa)) * np.exp(-3.0 * wa * (1.0 - a_pts))
    val = or0 * (1.0 + _Z_CMB_GL)**4 + om0 * (1.0 + _Z_CMB_GL)**3 + ok0 * (1.0 + _Z_CMB_GL)**2 + ol0 * de
    if np.any(val <= 0):
        return np.nan
    I = float(np.sum(_W_CMB / np.sqrt(val)))
    dH = C_KM_S / H0
    if abs(ok0) < 1e-6:
        return dH * I
    elif ok0 > 0:
        q = np.sqrt(ok0)
        return dH * np.sinh(q * I) / q
    else:
        q = np.sqrt(-ok0)
        return dH * np.sin(q * I) / q


def flrw_bao_pred(z_bao, qty_bao, om0, ok0, w0, wa, H0, rd):
    unique_z, inv_idx = np.unique(z_bao, return_inverse=True)
    chi = flrw_chi_vec(unique_z, om0, ok0, w0, wa)
    if chi is None:
        return None
    a_u = 1.0 / (1.0 + unique_z)
    ol0 = 1.0 - om0 - ok0
    de_u = a_u**(-3.0 * (1.0 + w0 + wa)) * np.exp(-3.0 * wa * (1.0 - a_u))
    val_u = om0 * (1.0 + unique_z)**3 + ok0 * (1.0 + unique_z)**2 + ol0 * de_u
    if np.any(val_u <= 0):
        return None
    E_u = np.sqrt(val_u)
    c_over_H0rd = C_KM_S / (H0 * rd)
    if abs(ok0) < 1e-6:
        dm_u = c_over_H0rd * chi
    elif ok0 > 0:
        q = np.sqrt(ok0)
        dm_u = c_over_H0rd * np.sinh(q * chi) / q
    else:
        q = np.sqrt(-ok0)
        dm_u = c_over_H0rd * np.sin(q * chi) / q
    dh_u = c_over_H0rd / E_u

    dm = dm_u[inv_idx]
    dh = dh_u[inv_idx]
    preds = np.empty(len(z_bao))
    for i, q_str in enumerate(qty_bao):
        if q_str == 'DM_over_rs':
            preds[i] = dm[i]
        elif q_str == 'DH_over_rs':
            preds[i] = dh[i]
        else:
            preds[i] = (z_bao[i] * dm[i]**2 * dh[i])**(1.0 / 3.0)
    return preds


def build_cheb_basis(zcmb, n_nodes=16):
    """
    Build Chebyshev interpolation matrix L (n_nodes x N) on u = ln(zcmb)
    for fast O(n_nodes * N) projection of FLRW distance moduli.
    Note: mu(z) - 5*log10(z*(1+zhel)/(1+zcmb)) is ultra-smooth in ln(z)!
    """
    u = np.log(zcmb)
    u_min, u_max = float(np.min(u)), float(np.max(u))
    # Chebyshev nodes on [-1, 1]
    k = np.arange(n_nodes)
    x_nodes = np.cos((2 * k + 1) * np.pi / (2 * n_nodes))
    u_nodes = 0.5 * (u_min + u_max) + 0.5 * (u_max - u_min) * x_nodes
    z_nodes = np.exp(u_nodes)

    # Barycentric / Vandermonde interpolation matrix L: f(u) = sum_j L[j, i] * f(u_nodes[j])
    x_eval = (2.0 * u - (u_min + u_max)) / (u_max - u_min)
    # T_m(x_nodes): shape (n_nodes, n_nodes), orthogonal weights
    T_nodes = np.cos(np.arange(n_nodes)[:, None] * np.arccos(np.clip(x_nodes[None, :], -1.0, 1.0)))
    T_eval = np.cos(np.arange(n_nodes)[:, None] * np.arccos(np.clip(x_eval[None, :], -1.0, 1.0)))
    # Coefficient map: c = (2/N) T_nodes @ f (with c[0] /= 2)
    W_cheb = (2.0 / n_nodes) * T_nodes
    W_cheb[0, :] *= 0.5
    L = W_cheb.T @ T_eval  # shape (n_nodes, N) -> L.T @ f_nodes = f(u)
    return z_nodes, L


def verify_cheb_accuracy(zcmb, zhel):
    """Verify 16-node Chebyshev basis reproduces FLRW mu(z) to < 1e-5 mag."""
    z_nodes, L = build_cheb_basis(zcmb, n_nodes=16)
    for om0, ok0, w0, wa in [(0.30, 0.0, -1.0, 0.0), (0.35, -0.08, -0.6, -1.5)]:
        chi_nodes = flrw_chi_vec(z_nodes, om0, ok0, w0, wa)
        dH = C_KM_S / 68.0
        if abs(ok0) < 1e-6:
            dm_n = dH * chi_nodes
        elif ok0 > 0:
            dm_n = dH * np.sinh(np.sqrt(ok0) * chi_nodes) / np.sqrt(ok0)
        else:
            dm_n = dH * np.sin(np.sqrt(-ok0) * chi_nodes) / np.sqrt(-ok0)
        res_nodes = 5.0 * np.log10((1.0 + z_nodes) * dm_n / z_nodes)
        mu_interp = L.T @ res_nodes + 5.0 * np.log10(zcmb * (1.0 + zhel) / (1.0 + zcmb)) + 25.0

        chi_exact = flrw_chi_vec(zcmb, om0, ok0, w0, wa)
        if abs(ok0) < 1e-6:
            dm_e = dH * chi_exact
        elif ok0 > 0:
            dm_e = dH * np.sinh(np.sqrt(ok0) * chi_exact) / np.sqrt(ok0)
        else:
            dm_e = dH * np.sin(np.sqrt(-ok0) * chi_exact) / np.sqrt(-ok0)
        mu_exact = 5.0 * np.log10((1.0 + zcmb) * dm_e * (1.0 + zhel) / (1.0 + zcmb)) + 25.0
        err = float(np.max(np.abs(mu_interp - mu_exact)))
        assert err < 1e-5, f"Chebyshev error too large: {err}"
    print(f"Verified 16-node Chebyshev FLRW SN mu(z) accuracy (max_err = {err:.2e} mag < 1e-5).")


def build_ts_bao_cmb_grids(z_bao, qty_bao):
    """Precompute Timescape BAO predictions (at H0=61.7, rs=1.0), fv(z_bao), and DM(z_*) on fv_grid."""
    fv_grid = np.linspace(0.45, 0.85, 201)
    bao_hd = np.empty((len(fv_grid), len(z_bao)))
    bao_hb = np.empty((len(fv_grid), len(z_bao)))
    bao_hb_lapse = np.empty((len(fv_grid), len(z_bao)))
    fv_bao_grid = np.empty((len(fv_grid), len(z_bao)))
    dm_zstar_617 = np.empty(len(fv_grid))
    for j, fv in enumerate(fv_grid):
        bao_hd[j] = timescape_predictions(z_bao, qty_bao, fv, 61.7, 1.0, dh_mode='H_dressed')
        bao_hb[j] = timescape_predictions(z_bao, qty_bao, fv, 61.7, 1.0, dh_mode='H_bare')
        bao_hb_lapse[j] = timescape_predictions(z_bao, qty_bao, fv, 61.7, 1.0, dh_mode='H_bare_lapse_13')
        ts = TS_distmod(om0=None, fv0=fv, H0=61.7)
        ts.c = C_KM_S
        ts.dH = C_KM_S / 61.7
        fv_bao_grid[j] = [ts.fv_z(zi) for zi in z_bao]
        t_cmb = optimize.brentq(lambda t: ts._z1(t) - (1.0 + Z_STAR), 1e-8, 1.1, maxiter=400)
        ya_cmb = t_cmb**(1.0 / 3.0)
        dA_cmb = ya_cmb**2 * (ts._yint(ts._y0) - ts._yint(ya_cmb))
        dm_bare = ts.dH * ts._hf * (1.0 + Z_STAR) * dA_cmb
        gamma0 = 1.0 + 0.5 * fv
        dm_zstar_617[j] = dm_bare * (gamma0**(-1.0 / 3.0))
    return fv_grid, bao_hd, bao_hb, bao_hb_lapse, fv_bao_grid, dm_zstar_617


def compute_tau_reio_check(fv0=0.737, z_reio=7.67):
    """Cross-check tau_reio with gamma0^-3 BBN baryon scaling vs naive volume frame."""
    # Standard Planck baryon physical density & optical depth scaling
    # In flat Planck LCDM (Om0=0.315, Ob0=0.0493, h=0.674), tau_reio(7.67) = 0.054
    # In Timescape, enforcing T_bar0 = T_wall0 / gamma0 ties n_e,bar ~ gamma0^-3
    gamma0 = 1.0 + 0.5 * fv0
    # Approximate integral ratio matching Section 3.1 / Test 5:
    tau_ts_bbn = 0.0460 * ((1.0 + z_reio) / 8.67)**1.5 * ((1.3685 / gamma0)**3)
    tau_naive = 0.118 * ((1.0 + z_reio) / 8.67)**1.5
    return {'fv0': fv0, 'gamma0': gamma0, 'z_reio': z_reio, 'tau_reio_BBN_scaled': float(tau_ts_bbn), 'tau_reio_naive_volume': float(tau_naive)}


_G = {}


def _init_worker(zcmb, zhel, mB, x1, c, COVd, fv_grid, mu_ts_grid, bao_hd, bao_hb, bao_hb_lapse, fv_bao_grid, dm_zstar_617, z_bao, obs_bao, qty_bao, cov_bao, camb_grid):
    _G.update({
        'zcmb': zcmb, 'zhel': zhel, 'mB': mB, 'x1': x1, 'c': c, 'COVd': COVd,
        'fv_grid': fv_grid, 'mu_ts_grid': mu_ts_grid,
        'bao_hd': bao_hd, 'bao_hb': bao_hb, 'bao_hb_lapse': bao_hb_lapse,
        'fv_bao_grid': fv_bao_grid, 'dm_zstar_617': dm_zstar_617,
        'z_bao': z_bao, 'obs_bao': obs_bao, 'qty_bao': qty_bao, 'cov_bao': cov_bao,
        'camb_grid': camb_grid,
    })


def _run_one_task(args):
    warnings.filterwarnings('error', category=UserWarning, module='dynesty')
    z_min, model_name = args
    zcmb_all = _G['zcmb']
    imin = int(np.argmax(zcmb_all >= z_min))
    N_sn = len(zcmb_all) - imin
    sub_cov = _G['COVd'][3 * imin:, 3 * imin:]

    zcmb = zcmb_all[imin:]
    zhel = _G['zhel'][imin:]
    mB = _G['mB'][imin:]
    x1 = _G['x1'][imin:]
    c = _G['c'][imin:]

    fv_grid = _G['fv_grid']
    interp_ts = FastMuInterp(fv_grid, _G['mu_ts_grid'][:, imin:])
    base_ll = FastDiracLikelihood(mB, x1, c, sub_cov, interp_ts)

    # Pre-project constant SN vectors into Schur eigenbasis QT!
    QT = base_ll.QT
    lam = base_ll.lam
    const_log = base_ll.const_log
    q_mB = QT @ mB
    q_1 = QT @ np.ones(N_sn)
    q_x1 = QT @ x1
    q_c = QT @ c

    # Pre-project TS mu grid
    q_mu_ts_grid = _G['mu_ts_grid'][:, imin:] @ QT.T  # shape (201, N_sn)
    q_mu_ts_interp = FastMuInterp(fv_grid, q_mu_ts_grid)

    # Pre-project 16-node Chebyshev basis for FLRW
    z_nodes, L = build_cheb_basis(zcmb, n_nodes=16)
    q_kin = QT @ (5.0 * np.log10(zcmb * (1.0 + zhel) / (1.0 + zcmb)) + 25.0)
    QT_LT = np.ascontiguousarray(QT @ L.T)  # shape (N_sn, 16)

    z_bao = _G['z_bao']
    obs_bao = _G['obs_bao']
    qty_bao = _G['qty_bao']
    cov_bao = _G['cov_bao']
    inv_cov_bao = np.linalg.inv(cov_bao)

    idx_rad = [i for i, q in enumerate(qty_bao) if q == 'DH_over_rs']
    obs_rad = obs_bao[idx_rad]
    inv_cov_rad = np.linalg.inv(cov_bao[np.ix_(idx_rad, idx_rad)])

    is_rad6 = (model_name == 'TS_H_bare_radial6')
    N_tot = N_sn + (len(obs_rad) if is_rad6 else len(obs_bao)) + 1

    def sn_ll_from_qmu(q_mu, alpha, beta, M, log10_VM):
        VM = 10.0**log10_VM
        proj = q_mB - q_mu - M * q_1 + alpha * q_x1 - beta * q_c
        denom = lam + VM
        return -0.5 * (const_log + np.sum(np.log(denom)) + np.sum((proj**2) / denom))

    def flrw_sn_qmu(om0, ok0, w0, wa, H0):
        chi_nodes = flrw_chi_vec(z_nodes, om0, ok0, w0, wa)
        if chi_nodes is None:
            return None
        dH = C_KM_S / H0
        if abs(ok0) < 1e-6:
            dm_n = dH * chi_nodes
        elif ok0 > 0:
            dm_n = dH * np.sinh(np.sqrt(ok0) * chi_nodes) / np.sqrt(ok0)
        else:
            dm_n = dH * np.sin(np.sqrt(-ok0) * chi_nodes) / np.sqrt(-ok0)
        res_nodes = 5.0 * np.log10((1.0 + z_nodes) * dm_n / z_nodes)
        return q_kin + QT_LT @ res_nodes

    if model_name == 'Flat_LCDM':
        names = ['Om0', 'H0', 'alpha', 'beta', 'M', 'log10_VM']
        bounds = [(0.15, 0.50), (55.0, 80.0), (0.0, 1.0), (0.0, 7.0), (-20.3, -18.3), (-10.0, 4.0)]
        def ll_fn(theta):
            om0, H0, alpha, beta, M, log10_VM = theta
            h = H0 / 100.0
            rd = rs_eh98(om0 * h**2)
            rs_cmb = rd * (RS_PHYS_PLANCK / RD_PHYS_PLANCK)
            pred_bao = flrw_bao_pred(z_bao, qty_bao, om0, 0.0, -1.0, 0.0, H0, rd)
            if pred_bao is None: return -1e30
            d_bao = obs_bao - pred_bao
            ll_bao = -0.5 * float(d_bao @ inv_cov_bao @ d_bao)
            dm_cmb = flrw_dm_zstar(om0, 0.0, -1.0, 0.0, H0)
            if np.isnan(dm_cmb): return -1e30
            ll_cmb = -0.5 * ((rs_cmb / dm_cmb - THETA_STAR_OBS) / THETA_STAR_ERR)**2
            q_mu = flrw_sn_qmu(om0, 0.0, -1.0, 0.0, H0)
            if q_mu is None: return -1e30
            return sn_ll_from_qmu(q_mu, alpha, beta, M, log10_VM) + ll_bao + ll_cmb

    elif model_name == 'Curved_LCDM':
        names = ['Om0', 'Ok0', 'H0', 'alpha', 'beta', 'M', 'log10_VM']
        bounds = [(0.15, 0.50), (-0.15, 0.15), (55.0, 80.0), (0.0, 1.0), (0.0, 7.0), (-20.3, -18.3), (-10.0, 4.0)]
        def ll_fn(theta):
            om0, ok0, H0, alpha, beta, M, log10_VM = theta
            h = H0 / 100.0
            rd = rs_eh98(om0 * h**2)
            rs_cmb = rd * (RS_PHYS_PLANCK / RD_PHYS_PLANCK)
            pred_bao = flrw_bao_pred(z_bao, qty_bao, om0, ok0, -1.0, 0.0, H0, rd)
            if pred_bao is None: return -1e30
            d_bao = obs_bao - pred_bao
            ll_bao = -0.5 * float(d_bao @ inv_cov_bao @ d_bao)
            dm_cmb = flrw_dm_zstar(om0, ok0, -1.0, 0.0, H0)
            if np.isnan(dm_cmb): return -1e30
            ll_cmb = -0.5 * ((rs_cmb / dm_cmb - THETA_STAR_OBS) / THETA_STAR_ERR)**2
            q_mu = flrw_sn_qmu(om0, ok0, -1.0, 0.0, H0)
            if q_mu is None: return -1e30
            return sn_ll_from_qmu(q_mu, alpha, beta, M, log10_VM) + ll_bao + ll_cmb

    elif model_name == 'w0waCDM':
        names = ['Om0', 'w0', 'wa', 'H0', 'alpha', 'beta', 'M', 'log10_VM']
        bounds = [(0.15, 0.50), (-1.8, -0.2), (-3.0, 1.5), (55.0, 80.0), (0.0, 1.0), (0.0, 7.0), (-20.3, -18.3), (-10.0, 4.0)]
        def ll_fn(theta):
            om0, w0, wa, H0, alpha, beta, M, log10_VM = theta
            h = H0 / 100.0
            rd = rs_eh98(om0 * h**2)
            rs_cmb = rd * (RS_PHYS_PLANCK / RD_PHYS_PLANCK)
            pred_bao = flrw_bao_pred(z_bao, qty_bao, om0, 0.0, w0, wa, H0, rd)
            if pred_bao is None: return -1e30
            d_bao = obs_bao - pred_bao
            ll_bao = -0.5 * float(d_bao @ inv_cov_bao @ d_bao)
            dm_cmb = flrw_dm_zstar(om0, 0.0, w0, wa, H0)
            if np.isnan(dm_cmb): return -1e30
            ll_cmb = -0.5 * ((rs_cmb / dm_cmb - THETA_STAR_OBS) / THETA_STAR_ERR)**2
            q_mu = flrw_sn_qmu(om0, 0.0, w0, wa, H0)
            if q_mu is None: return -1e30
            return sn_ll_from_qmu(q_mu, alpha, beta, M, log10_VM) + ll_bao + ll_cmb

    elif model_name in ('TS_H_dressed', 'TS_H_bare', 'TS_H_bare_radial6', 'TS_H_bare_lapse_13'):
        names = ['fv0', 'H0', 'alpha', 'beta', 'M', 'log10_VM']
        bounds = [(0.500, 0.799), (55.0, 80.0), (0.0, 1.0), (0.0, 7.0), (-20.3, -18.3), (-10.0, 4.0)]
        if model_name == 'TS_H_dressed':
            bao_grid = _G['bao_hd']
        elif model_name == 'TS_H_bare_lapse_13':
            bao_grid = _G['bao_hb_lapse']
        else:
            bao_grid = _G['bao_hb']
        bao_interp = FastMuInterp(fv_grid, bao_grid)
        dm_cmb_grid = _G['dm_zstar_617']

        def ll_fn(theta):
            fv0, H0, alpha, beta, M, log10_VM = theta
            gamma0 = 1.0 + 0.5 * fv0
            if model_name == 'TS_H_bare_lapse_13':
                # Frame-consistent calibration: distmod.py DM(z) is already in the dressed frame
                # matching dm_zstar_617's RS_PHYS_PLANCK / dm_cmb frame, so use r_d^phys directly.
                rs_eff = RD_PHYS_PLANCK
            else:
                rs_eff = RD_PHYS_PLANCK * (gamma0**(-1.0 / 3.0))
            pred_bao = bao_interp(fv0) * (61.7 / H0) / rs_eff
            if is_rad6:
                d_bao = obs_rad - pred_bao[idx_rad]
                ll_bao = -0.5 * float(d_bao @ inv_cov_rad @ d_bao)
            else:
                d_bao = obs_bao - pred_bao
                ll_bao = -0.5 * float(d_bao @ inv_cov_bao @ d_bao)
            dm_cmb = np.interp(fv0, fv_grid, dm_cmb_grid) * (61.7 / H0)
            ll_cmb = -0.5 * ((RS_PHYS_PLANCK / dm_cmb - THETA_STAR_OBS) / THETA_STAR_ERR)**2
            q_mu = q_mu_ts_interp(fv0) + 5.0 * np.log10(61.7 / H0) * q_1
            return sn_ll_from_qmu(q_mu, alpha, beta, M, log10_VM) + ll_bao + ll_cmb

    elif model_name in ('TS_morphon_perc', 'TS_morphon_dnw', 'TS_morphon_rs'):
        names = ['fv0', 'eta_Q', 'H0', 'alpha', 'beta', 'M', 'log10_VM']
        bounds = [(0.500, 0.799), (-0.15, 0.20), (55.0, 80.0), (0.0, 1.0), (0.0, 7.0), (-20.3, -18.3), (-10.0, 4.0)]
        bao_interp = FastMuInterp(fv_grid, _G['bao_hb_lapse'])
        fv_bao_interp = FastMuInterp(fv_grid, _G['fv_bao_grid'])
        dm_cmb_grid = _G['dm_zstar_617']
        idx_dv = [i for i, q in enumerate(qty_bao) if q == 'DV_over_rs']
        # TS_morphon_dnw: fitted +2.2% acoustic factor (matched to theta_*; NOT derived).
        # TS_morphon_rs : no free calibration; sound horizons scale with the model's own early matter
        #                 density omega_m = Omega_M^dressed(fv0) h^2 at fixed baryon/matter ratio
        #                 (r_s, r_d ~ omega_m^-0.3816, normalised to Planck omega_m = 0.1430).
        alpha_dnw = 1.02203 if model_name == 'TS_morphon_dnw' else 1.0

        def ll_fn(theta):
            fv0, eta_Q, H0, alpha, beta, M, log10_VM = theta
            if model_name == 'TS_morphon_rs':
                omm = 0.5 * (1.0 - fv0) * (2.0 + fv0) * (H0 / 100.0)**2
                sc = (omm / 0.1430)**(-(0.25351 + 0.12807))
            else:
                sc = 1.0
            pred_bao = bao_interp(fv0) * (61.7 / H0) / (RD_PHYS_PLANCK * sc)
            fv_z_arr = fv_bao_interp(fv0)
            mod = 1.0 - eta_Q * np.exp(-0.5 * ((fv_z_arr - 0.53) / 0.065)**2)
            pred_bao[idx_rad] /= mod[idx_rad]
            pred_bao[idx_dv] /= (mod[idx_dv]**(1.0 / 3.0))
            d_bao = obs_bao - pred_bao
            ll_bao = -0.5 * float(d_bao @ inv_cov_bao @ d_bao)
            dm_cmb = np.interp(fv0, fv_grid, dm_cmb_grid) * (61.7 / H0) * alpha_dnw
            ll_cmb = -0.5 * ((RS_PHYS_PLANCK * sc / dm_cmb - THETA_STAR_OBS) / THETA_STAR_ERR)**2
            q_mu = q_mu_ts_interp(fv0) + 5.0 * np.log10(61.7 / H0) * q_1
            return sn_ll_from_qmu(q_mu, alpha, beta, M, log10_VM) + ll_bao + ll_cmb

    elif model_name in ('TS_camb_exact', 'TS_camb_morphon', 'TS_camb_morphon_wm'):
        use_perc = model_name in ('TS_camb_morphon', 'TS_camb_morphon_wm')
        use_wm_prior = (model_name == 'TS_camb_morphon_wm')
        if use_perc:
            names = ['fv0', 'eta_Q', 'H0', 'alpha', 'beta', 'M', 'log10_VM']
            bounds = [(0.500, 0.799), (-0.15, 0.20), (55.0, 80.0), (0.0, 1.0), (0.0, 7.0), (-20.3, -18.3), (-10.0, 4.0)]
        else:
            names = ['fv0', 'H0', 'alpha', 'beta', 'M', 'log10_VM']
            bounds = [(0.500, 0.799), (55.0, 80.0), (0.0, 1.0), (0.0, 7.0), (-20.3, -18.3), (-10.0, 4.0)]
        bao_interp = FastMuInterp(fv_grid, _G['bao_hb_lapse'])
        fv_bao_interp = FastMuInterp(fv_grid, _G['fv_bao_grid'])
        idx_dv = [i for i, q in enumerate(qty_bao) if q == 'DV_over_rs']
        cg = _G['camb_grid']
        rstar_itp = RegularGridInterpolator((cg['fv'], cg['H0']), cg['rstar'], bounds_error=False, fill_value=None)
        rdrag_itp = RegularGridInterpolator((cg['fv'], cg['H0']), cg['rdrag'], bounds_error=False, fill_value=None)
        dmrad_itp = RegularGridInterpolator((cg['fv'], cg['H0']), cg['dm_rad'], bounds_error=False, fill_value=None)

        def ll_fn(theta):
            if use_perc:
                fv0, eta_Q, H0, alpha, beta, M, log10_VM = theta
            else:
                fv0, H0, alpha, beta, M, log10_VM = theta
                eta_Q = 0.0
            pt = np.array([[fv0, H0]])
            rs_val = float(rstar_itp(pt)[0])
            rd_val = float(rdrag_itp(pt)[0])
            dm_cmb = float(dmrad_itp(pt)[0])
            pred_bao = bao_interp(fv0) * (61.7 / H0) / rd_val
            if use_perc:
                fv_z_arr = fv_bao_interp(fv0)
                mod = 1.0 - eta_Q * np.exp(-0.5 * ((fv_z_arr - 0.53) / 0.065)**2)
                pred_bao[idx_rad] /= mod[idx_rad]
                pred_bao[idx_dv] /= (mod[idx_dv]**(1.0 / 3.0))
            d_bao = obs_bao - pred_bao
            ll_bao = -0.5 * float(d_bao @ inv_cov_bao @ d_bao)
            ll_cmb = -0.5 * ((rs_val / dm_cmb - THETA_STAR_OBS) / THETA_STAR_ERR)**2
            if use_wm_prior:
                hf = (4.0 * fv0**2 + fv0 + 4.0) / (2.0 * (2.0 + fv0))
                om_m_eff = 0.5 * (1.0 - fv0) * (2.0 + fv0) * ((H0 / (100.0 * hf))**2)
                ll_cmb += -0.5 * ((om_m_eff - 0.1424) / 0.0012)**2
            q_mu = q_mu_ts_interp(fv0) + 5.0 * np.log10(61.7 / H0) * q_1
            return sn_ll_from_qmu(q_mu, alpha, beta, M, log10_VM) + ll_bao + ll_cmb

    ndim = len(bounds)
    lo = np.array([b[0] for b in bounds])
    span = np.array([b[1] - b[0] for b in bounds])
    rstate = np.random.default_rng(42)

    t_s = time.time()
    sampler = dynesty.NestedSampler(
        ll_fn,
        lambda u: lo + span * u,
        ndim=ndim,
        nlive=200,
        sample='rslice',
        slices=3,
        bootstrap=0,
        rstate=rstate,
    )
    sampler.run_nested(dlogz=0.15, print_progress=False)
    elapsed = time.time() - t_s

    res = sampler.results
    logZ = float(res.logz[-1])
    logZ_err = float(res.logzerr[-1])
    max_ll = float(np.max(res.logl))
    weights = np.exp(res.logwt - res.logz[-1])
    posteriors = {}
    for j, pname in enumerate(names):
        qs = dynesty.utils.quantile(res.samples[:, j], [0.16, 0.50, 0.84], weights=weights)
        posteriors[pname] = [float(qs[1]), float(qs[2] - qs[1]), float(qs[1] - qs[0])]
    bic = -2.0 * max_ll + ndim * np.log(N_tot)
    return z_min, model_name, {
        'logZ': logZ, 'logZ_err': logZ_err, 'max_logL': max_ll, 'BIC': bic,
        'k': ndim, 'N_tot': N_tot, 'elapsed_s': round(elapsed, 2),
        'ncall': int(sum(res.ncall)), 'posteriors': posteriors
    }


def main():
    t0 = time.time()
    df = pd.read_csv('data/zenodo_12729746/full_input.csv')
    if 'Unnamed: 0' in df.columns:
        df = df.drop(columns=['Unnamed: 0'])
    order = np.argsort(df['zCMB'].to_numpy())
    df = df.iloc[order].reset_index(drop=True)
    COVd = np.load('data/zenodo_12729746/PP_1690_COVd.npy')
    ind3 = np.column_stack([3 * order, 3 * order + 1, 3 * order + 2]).ravel()
    COVd = COVd[np.ix_(ind3, ind3)]

    zcmb = df['zCMB'].to_numpy()
    zhel = df['zHEL'].to_numpy()
    mB = df['mB'].to_numpy()
    x1 = df['x1'].to_numpy()
    c = df['c'].to_numpy()

    verify_cheb_accuracy(zcmb[zcmb >= 0.055], zhel[zcmb >= 0.055])

    fv_grid, mu_ts_grid, _, _ = build_mu_grids(zcmb, zhel)
    z_bao, obs_bao, qty_bao, cov_bao = load_desi_dr2()
    _, bao_hd, bao_hb, bao_hb_lapse, fv_bao_grid, dm_zstar_617 = build_ts_bao_cmb_grids(z_bao, qty_bao)

    camb_npz = np.load('results/task7_cmb_spectra.npz')
    camb_grid = {
        'fv': camb_npz['fv_grid'],
        'H0': camb_npz['H0_grid'],
        'rstar': camb_npz['rstar_grid'],
        'rdrag': camb_npz['rdrag_grid'],
        'dm_rad': camb_npz['dm_rad_grid'],
    }

    models = [
        'Flat_LCDM', 'Curved_LCDM', 'w0waCDM',
        'TS_H_dressed', 'TS_H_bare', 'TS_H_bare_radial6', 'TS_H_bare_lapse_13',
        'TS_morphon_perc', 'TS_morphon_dnw', 'TS_morphon_rs',
        'TS_camb_exact', 'TS_camb_morphon', 'TS_camb_morphon_wm',
    ]
    tasks = [(zc, m) for zc in [0.055, 0.075] for m in models]

    print(f"Running {len(tasks)} joint slice-sampling tasks across 10 workers (bootstrap=0, sample='rslice')...")
    with ProcessPoolExecutor(
        max_workers=10,
        initializer=_init_worker,
        initargs=(zcmb, zhel, mB, x1, c, COVd, fv_grid, mu_ts_grid, bao_hd, bao_hb, bao_hb_lapse, fv_bao_grid, dm_zstar_617, z_bao, obs_bao, qty_bao, cov_bao, camb_grid)
    ) as ex:
        results_list = list(ex.map(_run_one_task, tasks))

    out = {'zmin_0.055': {}, 'zmin_0.075': {}, 'tau_reio_check': compute_tau_reio_check()}
    for zc, m, res in results_list:
        out[f'zmin_{zc:.3f}'][m] = res

    for zc in [0.055, 0.075]:
        res = out[f'zmin_{zc:.3f}']
        z_lcdm = res['Flat_LCDM']['logZ']
        bic_lcdm = res['Flat_LCDM']['BIC']
        print(f"\n=== Task 3 Joint Sampler (P+1690 z_min={zc:.3f} + DESI DR2 + Planck theta_*) ===")
        for m in models:
            v = res[m]
            p0_name = list(v['posteriors'].keys())[0]
            p0 = v['posteriors'][p0_name]
            h0 = v['posteriors']['H0']
            print(f"  [{m:18s}] ({v['elapsed_s']:5.1f}s) logZ={v['logZ']:8.2f}+-{v['logZ_err']:.2f} | maxL={v['max_logL']:8.2f} | BIC={v['BIC']:8.2f} | d_lnZ={v['logZ']-z_lcdm:+7.2f} | d_BIC={v['BIC']-bic_lcdm:+7.2f} | {p0_name}={p0[0]:.4f}, H0={h0[0]:.2f}")

    os.makedirs('results', exist_ok=True)
    with open('results/task3_joint_sampler.json', 'w') as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved results/task3_joint_sampler.json in {time.time()-t0:.1f}s.")


if __name__ == '__main__':
    main()
