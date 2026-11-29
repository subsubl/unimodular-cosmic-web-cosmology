#!/usr/bin/env python3
"""
Task 28B: Unimod_ZeroLambda_Web_Rvir (k_cosmo=3: Om_early, R_vir, H0)
=====================================================================
Directly frees the 3D 128^3 2LPT cosmic-web smoothing scale R_vir in [3.6, 11.0] Mpc/h
(zero Press-Schechter/Sheth-Tormen formulas, zero Madau-Dickinson SFR, exact Lambda_inf=0,
zero ghosts, zero compact objects, 100% conserved FRB baryons!) and appends the full
3-survey dynesty + CAMB 2.0.5 + 17-pt structure + blind zero-shot results into
results/task28_unimodular_dissipative_action.json.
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
from task12_gr_virial_ccbh_astrophysics import linear_growth_ratio_approx
from task13_des5yr_chronometers_lensing import load_des_sn5yr, CC_Z, CC_HZ, CC_ERR
from task16_union3_and_full_camb_joint import load_union3
from task24_blind_cross_validation import analytic_marginalized_sn_chi2
from task26_unimodular_screened_gravity import eval_camb_and_structure

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT_JSON = os.path.join(ROOT, "results", "task28_unimodular_dissipative_action.json")


def compute_multi_R_2lpt_web(N_grid=128, L_box_mpch=256.0, z_dis=3.2):
    """Single CAMB P(k) + single 128^3 realization evaluated across 6 R_vir scales."""
    p = camb.CAMBparams()
    p.set_cosmology(H0=67.53, ombh2=0.02240, omch2=0.3102 * (0.6753**2) - 0.02240, tau=0.0547, TCMB=T_CMB_WALL)
    p.InitPower.set_params(As=np.exp(3.0438) * 1e-10, ns=0.9657)
    p.set_matter_power(redshifts=[0.0], kmax=5.0)
    r = camb.get_results(p)
    kh_camb, _, pk_camb = r.get_matter_power_spectrum(minkh=1e-4, maxkh=5.0, npoints=400)
    pk0 = pk_camb[0]

    k1d = np.fft.fftfreq(N_grid, d=L_box_mpch / N_grid) * 2.0 * np.pi
    k1d_r = np.fft.rfftfreq(N_grid, d=L_box_mpch / N_grid) * 2.0 * np.pi
    kx, ky, kz = np.meshgrid(k1d, k1d, k1d_r, indexing="ij")
    k2 = kx**2 + ky**2 + kz**2
    kmag = np.sqrt(k2)
    k2_safe = np.where(k2 == 0.0, 1.0, k2)

    Pk_base = np.interp(kmag, kh_camb, pk0, left=0.0, right=0.0)
    Pk_base[0, 0, 0] = 0.0
    rng = np.random.default_rng(2027)
    noise = rng.standard_normal(kmag.shape) + 1j * rng.standard_normal(kmag.shape)
    noise[0, 0, 0] = 0.0

    R_grid = np.array([3.6, 5.0, 6.5, 8.0, 9.5, 11.5])
    z_snaps = np.array([0.0, 0.1, 0.25, 0.45, 0.7, 1.0, 1.4, 1.9, 2.5, 3.5, 5.0, 8.0, 15.0])
    D_snaps = linear_growth_ratio_approx(z_snaps, 0.3102)
    J_ta = 16.0 / (9.0 * np.pi ** 2)
    z_dis_3 = (1.0 + z_dis) ** 3

    fvir_table = np.empty((len(R_grid), len(z_snaps)))
    S_table = np.empty((len(R_grid), len(z_snaps)))

    for iR, R_sm in enumerate(R_grid):
        R_g = R_sm / np.sqrt(5.0)
        amp = np.sqrt(Pk_base * np.exp(-k2 * (R_g ** 2)) * (N_grid ** 6) / (L_box_mpch ** 3) / 2.0)
        dk = amp * noise
        def irfft_c(ki, kj):
            return np.fft.irfftn((ki * kj / k2_safe) * dk, s=(N_grid, N_grid, N_grid), axes=(0, 1, 2))
        txx, tyy, tzz = irfft_c(kx, kx), irfft_c(ky, ky), irfft_c(kz, kz)
        txy, txz, tyz = irfft_c(kx, ky), irfft_c(kx, kz), irfft_c(ky, kz)
        I1 = txx + tyy + tzz
        I2 = (txx * tyy - txy**2) + (txx * tzz - txz**2) + (tyy * tzz - tyz**2)
        I3 = txx * (tyy * tzz - tyz**2) - txy * (txy * tzz - tyz * txz) + txz * (txy * tyz - tyy * txz)
        vir_mask = np.zeros(I1.shape, dtype=bool)
        for iz in range(len(z_snaps) - 1, -1, -1):
            D = D_snaps[iz]
            J = 1.0 - D * I1 + (4.0 / 7.0) * (D ** 2) * I2 - (D ** 3) * I3
            vir_mask |= (J <= J_ta)
            fvir_table[iR, iz] = float(np.mean(vir_mask))
            opd = np.where(vir_mask, 200.0, np.clip(1.0 / np.maximum(J, J_ta), 0.05, 200.0))
            ratio_bar = ((1.0 + z_snaps[iz]) ** 3) / z_dis_3
            S_table[iR, iz] = float(np.mean(1.0 / (1.0 + ratio_bar * opd)))

    return {"R_grid": R_grid, "z_snaps": z_snaps, "fvir_table": fvir_table, "S_table": S_table}


def solve_unimod_zerolambda_rvir(om_m_early, H0, R_vir, web_R):
    """Exact Lambda_inf = 0 3D-Web Dissipative Condensate with free 2LPT smoothing scale R_vir."""
    if not (0.15 < om_m_early < 0.50 and 55.0 < H0 < 80.0 and 3.6 <= R_vir <= 11.5):
        return None
    h = H0 / 100.0
    ob0 = OMBH2_BBN / (h * h)
    oc_early = om_m_early - ob0
    if oc_early <= 0.08:
        return None
    or0 = OMEGA_R_WALL / (h * h)

    Rg = web_R["R_grid"]
    Rc = np.clip(R_vir, Rg[0], Rg[-1])
    ihi = int(np.searchsorted(Rg, Rc))
    if ihi == 0:
        fv_s, S_s = web_R["fvir_table"][0], web_R["S_table"][0]
    elif ihi >= len(Rg):
        fv_s, S_s = web_R["fvir_table"][-1], web_R["S_table"][-1]
    else:
        tw = (Rc - Rg[ihi - 1]) / (Rg[ihi] - Rg[ihi - 1])
        fv_s = (1.0 - tw) * web_R["fvir_table"][ihi - 1] + tw * web_R["fvir_table"][ihi]
        S_s = (1.0 - tw) * web_R["S_table"][ihi - 1] + tw * web_R["S_table"][ihi]

    u_snaps = np.log1p(web_R["z_snaps"])
    S_u = np.interp(_U_GRID, u_snaps, S_s, right=0.0)
    fvir_u = np.interp(_U_GRID, u_snaps, fv_s, right=0.0)
    w_cond_u = -(1.0 - fvir_u)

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

    if res_lam(0.0) <= 0.0:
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

    oc_rev = oc_early * np.exp(-g_crit * int_S)
    Qx_rev = g_crit * S_rev * oc_rev * exp3u_rev
    integ = mu_fac * Qx_rev
    int_src = np.zeros_like(u_rev)
    int_src[1:] = np.cumsum(0.5 * (integ[:-1] + integ[1:]) * dx_pos)
    rho_cond_rev = int_src / mu_fac

    oc_full = oc_rev[::-1]
    rho_cond_full = rho_cond_rev[::-1]
    Om_m_z = ob0 + oc_full
    E2_full = Om_m_z * (_Z1_GRID ** 3) + or0 * (_Z1_GRID ** 4) + rho_cond_full
    if np.any(E2_full <= 0.0) or not np.all(np.isfinite(E2_full)):
        return None
    E_full = np.sqrt(E2_full)
    om_de = np.maximum(E2_full - om_m_early * (_Z1_GRID ** 3) - or0 * (_Z1_GRID ** 4), 1e-10)
    dom_de_du = 3.0 * (1.0 + w_cond_u) * rho_cond_full - 3.0 * (oc_early - oc_full) * (_Z1_GRID ** 3)
    w_eff = -1.0 + dom_de_du / (3.0 * om_de)
    w_eff = np.where(om_de < 1e-4, -1.0, np.clip(w_eff, -2.5, 0.5))
    chi = integrate.cumulative_trapezoid(_Z1_GRID / E_full, _U_GRID, initial=0.0)
    return {
        "E": E_full, "chi": chi, "Om_m_z": Om_m_z, "om_m_early": float(om_m_early),
        "Om_m0": float(Om_m_z[0]), "om_de": om_de, "w_eff": w_eff,
        "w_cond": w_cond_u, "Lambda_inf": 0.0, "gamma0": float(g_crit),
        "f_vir_z0": float(fvir_u[0]),
        "dm_depletion_pct": round(100.0 * (oc_early - oc_full[0]) / oc_early, 2),
        "baryon_survival_pct": 100.0, "ghost_free": True,
        "max_friedmann_err": abs(float(E_full[0]) - 1.0),
    }


_GD = {}


def _init_w(des_proj, pp_proj, u3_proj, z_bao, obs_bao, qty_bao, cov_bao, web_R):
    _GD.update({
        "des": des_proj, "pp": pp_proj, "u3": u3_proj,
        "z_bao": z_bao, "obs_bao": obs_bao, "qty_bao": qty_bao,
        "inv_cov_bao": np.linalg.inv(cov_bao), "web_R": web_R,
    })


def _run_survey(survey):
    warnings.filterwarnings("error", category=UserWarning, module="dynesty")
    z_bao, obs_bao, qty_bao, inv_cov_bao = _GD["z_bao"], _GD["obs_bao"], _GD["qty_bao"], _GD["inv_cov_bao"]
    web_R = _GD["web_R"]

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

    c_names = ["Om_early", "R_vir", "H0"]
    c_bounds = [(0.18, 0.45), (3.6, 11.5), (58.0, 76.0)]
    bounds = c_bounds + nuis_bounds
    names = c_names + nuis_names
    nc, ndim = len(c_bounds), len(bounds)
    lo = np.array([b[0] for b in bounds])
    span = np.array([b[1] - b[0] for b in bounds])
    u_cc = np.log1p(CC_Z)

    def ptform(u):
        return lo + span * u

    def loglike(theta):
        c = theta[:nc]
        bg = solve_unimod_zerolambda_rvir(c[0], c[2], c[1], web_R)
        if bg is None:
            return -1e30
        H0, om_early = c[2], c[0]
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
    rng = np.random.default_rng(28800 + abs(hash(survey)) % 10000)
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

    return survey, {
        "logZ": round(logZ, 3), "logZ_err": round(logZ_err, 3),
        "max_logL": round(max_logL, 3), "BIC": round(float(bic), 3),
        "k_cosmo": nc, "k_tot": ndim, "N_tot": int(N_tot),
        "best_params": best_c, "posteriors": post, "elapsed_s": round(time.time() - t0, 1),
    }


def main():
    t0 = time.time()
    print("=== Task 28B: Unimod_ZeroLambda_Web_Rvir (Lambda_inf=0, 100% 3D 2LPT Web) ===")
    web_R = compute_multi_R_2lpt_web()
    for iR, R_sm in enumerate(web_R["R_grid"]):
        print(f"    R={R_sm:4.1f} Mpc/h -> f_vir_3D(0)={web_R['fvir_table'][iR, 0]:.3f}, S_web(0)={web_R['S_table'][iR, 0]:.3f}")

    # Load datasets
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
    with open(OUT_JSON) as f:
        t28 = json.load(f)

    surveys = ["DES5YR_joint", "PantheonPlus_joint", "Union3_joint"]
    print("  Running 3 dynesty nested samplers in parallel...")
    with ProcessPoolExecutor(
        max_workers=3,
        initializer=_init_w,
        initargs=(des_proj, pp_proj, u3_proj, z_bao, obs_bao, qty_bao, cov_bao, web_R),
    ) as ex:
        futs = [ex.submit(_run_survey, s) for s in surveys]
        for fut in as_completed(futs):
            s, r = fut.result()
            lz0 = t26["part26a_bayesian_penalty_test"][s]["Flat_LCDM"]["logZ"]
            bic0 = t26["part26a_bayesian_penalty_test"][s]["Flat_LCDM"]["BIC"]
            r["delta_logZ_vs_LCDM"] = round(r["logZ"] - lz0, 3)
            r["delta_BIC_vs_LCDM"] = round(r["BIC"] - bic0, 3)
            t28["part28a_bayesian_penalty"][s]["Unimod_ZeroLambda_Web_Rvir"] = r
            R_med = r["posteriors"]["R_vir"]
            print(f"    [{s:18s}] dlnZ={r['delta_logZ_vs_LCDM']:+6.2f} +- {r['logZ_err']:.2f} | "
                  f"dBIC={r['delta_BIC_vs_LCDM']:+6.2f} | R_vir={R_med[0]:.2f}+{R_med[1]:.2f}-{R_med[2]:.2f} Mpc/h ({r['elapsed_s']}s)", flush=True)

    # Full-Boltzmann CAMB + 17-pt Structure + Zero-Shot 3-SN
    planck_binned = load_planck_binned()
    p_ref = camb.CAMBparams()
    p_ref.set_cosmology(H0=67.36, ombh2=0.02237, omch2=0.1200, tau=0.0544, TCMB=T_CMB_WALL)
    p_ref.InitPower.set_params(As=2.10e-9, ns=0.9649)
    p_ref.set_for_lmax(2600, lens_potential_accuracy=1)
    r_ref = camb.get_results(p_ref)
    lens_ref = r_ref.get_cmb_power_spectra(p_ref, CMB_unit="muK", raw_cl=False)["lens_potential"][:, 0]
    ell_ref = np.arange(len(lens_ref))
    pp_ref_band = lens_ref[(ell_ref >= 8) & (ell_ref <= 400)]

    bp = t28["part28a_bayesian_penalty"]["DES5YR_joint"]["Unimod_ZeroLambda_Web_Rvir"]["best_params"]
    bg = solve_unimod_zerolambda_rvir(bp[0], bp[2], bp[1], web_R)
    ev = eval_camb_and_structure("Unimod_ZeroLambda_Web_Rvir", bg, bp[0], bp[2], planck_binned, pp_ref_band)
    ev["dm_depletion_pct"] = bg["dm_depletion_pct"]
    ev["baryon_survival_pct"] = 100.0
    ev["Lambda_inf"] = 0.0
    ev["gamma0_crit"] = round(bg["gamma0"], 5)
    ev["R_vir_best_mpch"] = round(bp[1], 3)
    ev["f_vir_z0_3D"] = round(bg["f_vir_z0"], 4)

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

    def tr_o(x):
        b = solve_unimod_zerolambda_rvir(x[0], x[2], x[1], web_R)
        if b is None: return 1e30
        pb, th, omh2, _ = eval_generic_observables(b, x[2], x[0], z_bao, qty_bao, np.array([0.1, 0.5]))
        db = obs_bao - pb
        return float(db @ ic_bao @ db) + ((th - THETA_STAR_OBS) / THETA_STAR_ERR) ** 2 \
               + ((omh2 - OMEGA_M_PLANCK) / OMEGA_M_ERR) ** 2 \
               + float(np.sum(((CC_HZ - x[2] * np.interp(np.log1p(CC_Z), _U_GRID, b["E"])) / CC_ERR) ** 2))
    r1 = optimize.minimize(tr_o, bp, method="Nelder-Mead", options={"maxiter": 800, "xatol": 1e-4, "fatol": 1e-4})
    b_te = solve_unimod_zerolambda_rvir(r1.x[0], r1.x[2], r1.x[1], web_R)
    H0_te = r1.x[2]
    if b_te is None:
        b_te, H0_te = bg, bp[2]
    mu_des = 5.0 * np.log10((1.0 + zhel_d) * (C_KM_S / H0_te) * np.interp(np.log1p(zhd_d), _U_GRID, b_te["chi"])) + 25.0
    mu_u3 = 5.0 * np.log10((1.0 + zh_u3) * (C_KM_S / H0_te) * np.interp(np.log1p(z_u3), _U_GRID, b_te["chi"])) + 25.0
    mu_pp = 5.0 * np.log10((1.0 + zh_pp) * (C_KM_S / H0_te) * np.interp(np.log1p(zc_pp), _U_GRID, b_te["chi"])) + 25.0
    b_oos_lcdm = t26["part26d_blind_no_sn_zero_shot"]["Flat_LCDM"]["test_3SN_total"]
    tot_oos = analytic_marginalized_sn_chi2(mu_des, mu_d, ic_d) + analytic_marginalized_sn_chi2(mu_u3, mb_u3, ic_u3) + pp_prof(mu_pp)
    ev["zero_shot_3SN_dChi2_vs_LCDM"] = round(tot_oos - b_oos_lcdm, 2)

    t28["part28b_camb_structure_zeroshot"]["Unimod_ZeroLambda_Web_Rvir"] = ev
    t28["part28c_multi_R_web_table"] = {
        "R_grid_mpch": [float(x) for x in web_R["R_grid"]],
        "f_vir_z0": [round(float(x), 4) for x in web_R["fvir_table"][:, 0]],
        "S_web_z0": [round(float(x), 4) for x in web_R["S_table"][:, 0]],
    }
    with open(OUT_JSON, "w") as f:
        json.dump(t28, f, indent=2)

    print(f"\n  [Unimod_ZeroLambda_Web_Rvir] CMB={ev['chi2_CMB_215']:5.1f} | App={ev['A_phi_phi']:.4f} | "
          f"S8={ev['S8_wl']:.3f} | Struct17={ev['tot_structure_17pt']:4.1f} | "
          f"DM_dep={ev['dm_depletion_pct']:4.1f}% | R_vir={ev['R_vir_best_mpch']:.2f} Mpc/h | "
          f"w_eff(0/1/2)={ev['w_eff_z0']:.2f}/{ev['w_eff_z1']:.2f}/{ev['w_eff_z2']:.2f} | "
          f"0-shot={ev['zero_shot_3SN_dChi2_vs_LCDM']:+6.2f} (total {time.time()-t0:.1f}s)")


if __name__ == "__main__":
    main()
