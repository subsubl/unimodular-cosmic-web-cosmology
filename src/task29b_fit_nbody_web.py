#!/usr/bin/env python3
"""
Task 29B: Refit the zero-Lambda dissipative condensate with N-BODY-measured web inputs
======================================================================================
Replaces the Task 28 2LPT toy (free smoothing scale R_vir + hand-set 200*rho_bar rule) by the
PM N-body measurements of Task 29A:
   S_web(z; z_dis)   <- mass-averaged 1/(1+rho_loc/rho_dis) from the evolved particle density
   f_vir(z; M_min)   <- FoF (b=0.2) halo mass fraction above M_min  (M_min in Msun/h)
Two models (each Lambda_inf = 0, 100% baryons, zero ghosts, zero Press-Schechter/Sheth-Tormen):
   NBody_ZeroLambda_Mmin      k_cosmo=3: Om_early, log10 M_min, H0     (z_dis = 3.2 fixed)
   NBody_ZeroLambda_Mmin_zdis k_cosmo=4: Om_early, log10 M_min, z_dis, H0
M_min is the only halo-physics parameter and is directly comparable to the Task 12/19 PS mass scale.
Three surveys x two models = 6 dynesty runs, then CAMB + 17-pt structure + blind zero-shot.
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import json
import sys
import time
import warnings
import zlib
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
    _U_GRID, _Z1_GRID, OMEGA_M_PLANCK, OMEGA_M_ERR, OMEGA_R_WALL, eval_generic_observables,
)
from task13_des5yr_chronometers_lensing import load_des_sn5yr, CC_Z, CC_HZ, CC_ERR
from task16_union3_and_full_camb_joint import load_union3
from task24_blind_cross_validation import analytic_marginalized_sn_chi2
from task26_unimodular_screened_gravity import eval_camb_and_structure

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
IN_JSON = os.path.join(ROOT, "results", "task29_nbody_web.json")
IN_NPZ = os.path.join(ROOT, "results", "task29_fof_group_sizes.npz")
OUT_JSON = os.path.join(ROOT, "results", "task29_nbody_zero_lambda_fit.json")

LOGM_FINE = np.round(np.arange(13.5, 14.81, 0.1), 2)
LOGM_LO, LOGM_HI = 13.5, 14.8


def build_nbody_tables():
    with open(IN_JSON) as f:
        d = json.load(f)
    npz = np.load(IN_NPZ)
    z_desc = d["z_snaps"]
    order = np.argsort(z_desc)  # ascending z
    z_asc = np.array(z_desc)[order]
    m_part = d["setup"]["m_part_msun_h"]
    npart = d["setup"]["N_part"] ** 3
    S_tab = np.array([d["snapshots"][i]["S_m128"] for i in order])      # (nz, nzdis)
    S64_tab = np.array([d["snapshots"][i]["S_m64"] for i in order])
    fv = np.zeros((len(LOGM_FINE), len(z_asc)))
    for j, z in enumerate(z_asc):
        sizes = npz[f"z{z:g}"]
        for i, lm in enumerate(LOGM_FINE):
            nmin = 10 ** lm / m_part
            fv[i, j] = sizes[sizes >= nmin].sum() / npart
    return {"z_snaps": z_asc, "z_dis_grid": np.array(d["z_dis_grid"]), "S_tab": S_tab,
            "S64_tab": S64_tab, "logM": LOGM_FINE, "fv_tab": fv}


def solve_zero_lambda_nbody(om_m_early, H0, logM, z_dis, tb, use64=False):
    if not (0.15 < om_m_early < 0.50 and 55.0 < H0 < 80.0 and LOGM_LO <= logM <= LOGM_HI and 0.8 <= z_dis <= 4.5):
        return None
    h = H0 / 100.0
    ob0 = OMBH2_BBN / (h * h)
    oc_early = om_m_early - ob0
    if oc_early <= 0.08:
        return None
    or0 = OMEGA_R_WALL / (h * h)

    zg = tb["z_dis_grid"]
    Stab = tb["S64_tab"] if use64 else tb["S_tab"]
    ihi = int(np.clip(np.searchsorted(zg, z_dis), 1, len(zg) - 1))
    tw = (z_dis - zg[ihi - 1]) / (zg[ihi] - zg[ihi - 1])
    S_s = (1.0 - tw) * Stab[:, ihi - 1] + tw * Stab[:, ihi]
    Ms = tb["logM"]
    jhi = int(np.clip(np.searchsorted(Ms, logM), 1, len(Ms) - 1))
    tm = (logM - Ms[jhi - 1]) / (Ms[jhi] - Ms[jhi - 1])
    fv_s = (1.0 - tm) * tb["fv_tab"][jhi - 1] + tm * tb["fv_tab"][jhi]

    u_snaps = np.log1p(tb["z_snaps"])
    S_u = np.interp(_U_GRID, u_snaps, S_s, right=0.0)
    fvir_u = np.interp(_U_GRID, u_snaps, fv_s, right=0.0)
    w_cond_u = -(1.0 - fvir_u)

    u_rev = _U_GRID[::-1]
    S_rev = S_u[::-1]
    fvir_rev = fvir_u[::-1]
    dx_pos = -np.diff(u_rev)
    int_S = np.zeros_like(u_rev)
    int_S[1:] = np.cumsum(0.5 * (S_rev[:-1] + S_rev[1:]) * dx_pos)
    int_3f = np.zeros_like(u_rev)
    int_3f[1:] = np.cumsum(1.5 * (fvir_rev[:-1] + fvir_rev[1:]) * dx_pos)
    mu_fac = np.exp(int_3f)
    exp3u = np.exp(3.0 * u_rev)

    def res_lam(g):
        oc_r = oc_early * np.exp(-g * int_S)
        integ = mu_fac * (g * S_rev * oc_r * exp3u)
        src0 = float(np.sum(0.5 * (integ[:-1] + integ[1:]) * dx_pos))
        return (1.0 - (ob0 + float(oc_r[-1]) + or0)) * float(mu_fac[-1]) - src0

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
    integ = mu_fac * (g_crit * S_rev * oc_rev * exp3u)
    int_src = np.zeros_like(u_rev)
    int_src[1:] = np.cumsum(0.5 * (integ[:-1] + integ[1:]) * dx_pos)
    rho_cond_full = (int_src / mu_fac)[::-1]
    oc_full = oc_rev[::-1]
    Om_m_z = ob0 + oc_full
    E2 = Om_m_z * (_Z1_GRID ** 3) + or0 * (_Z1_GRID ** 4) + rho_cond_full
    if np.any(E2 <= 0.0) or not np.all(np.isfinite(E2)):
        return None
    E = np.sqrt(E2)
    om_de = np.maximum(E2 - om_m_early * (_Z1_GRID ** 3) - or0 * (_Z1_GRID ** 4), 1e-10)
    dom = 3.0 * (1.0 + w_cond_u) * rho_cond_full - 3.0 * (oc_early - oc_full) * (_Z1_GRID ** 3)
    w_eff = np.where(om_de < 1e-4, -1.0, np.clip(-1.0 + dom / (3.0 * om_de), -2.5, 0.5))
    chi = integrate.cumulative_trapezoid(_Z1_GRID / E, _U_GRID, initial=0.0)
    return {"E": E, "chi": chi, "Om_m_z": Om_m_z, "om_m_early": float(om_m_early),
            "Om_m0": float(Om_m_z[0]), "om_de": om_de, "w_eff": w_eff, "w_cond": w_cond_u,
            "Lambda_inf": 0.0, "gamma0": float(g_crit), "f_vir_z0": float(fvir_u[0]),
            "S_z0": float(S_u[0]),
            "dm_depletion_pct": round(100.0 * (oc_early - oc_full[0]) / oc_early, 2),
            "baryon_survival_pct": 100.0, "ghost_free": True,
            "max_friedmann_err": abs(float(E[0]) - 1.0)}


def make_bg_fn(model, tb):
    u64 = model.endswith("_m64")
    if "zdis" in model:
        return lambda c: solve_zero_lambda_nbody(c[0], c[3], c[1], c[2], tb, use64=u64)
    return lambda c: solve_zero_lambda_nbody(c[0], c[2], c[1], 3.2, tb, use64=u64)


_GD = {}


def _init_w(des_proj, pp_proj, u3_proj, z_bao, obs_bao, qty_bao, cov_bao, tb):
    _GD.update({"des": des_proj, "pp": pp_proj, "u3": u3_proj, "z_bao": z_bao, "obs_bao": obs_bao,
                "qty_bao": qty_bao, "inv_cov_bao": np.linalg.inv(cov_bao), "tb": tb})


def _run(args):
    warnings.filterwarnings("error", category=UserWarning, module="dynesty")
    survey, model = args
    z_bao, obs_bao, qty_bao, inv_cov_bao, tb = (_GD[k] for k in ("z_bao", "obs_bao", "qty_bao", "inv_cov_bao", "tb"))
    if survey == "DES5YR_joint":
        des = _GD["des"]
        z_nodes, N_tot, use_cc = des["z_nodes"], des["N_sn"] + len(obs_bao) + 2 + len(CC_Z), True
        def sn_ll(res_n, _n):
            chi2 = float(des["c0"] + 2.0 * (des["b_vec"] @ res_n) + res_n @ (des["A_mat"] @ res_n))
            return -0.5 * (chi2 + des["const_term"])
        nb, nn = [], []
    elif survey == "PantheonPlus_joint":
        pp = _GD["pp"]
        z_nodes, N_tot, use_cc = pp["z_nodes"], pp["N_sn"] + len(obs_bao) + 2 + len(CC_Z), True
        def sn_ll(res_n, nuis):
            a, b, M, lvm = nuis
            q_mu = pp["q_kin"] + pp["QT_LT"] @ res_n
            den = pp["lam"] + (10.0 ** lvm)
            proj = pp["q_mB"] - q_mu - M * pp["q_1"] + a * pp["q_x1"] - b * pp["q_c"]
            return -0.5 * float(pp["const_log"] + np.sum(np.log(den)) + np.sum((proj ** 2) / den))
        nb = [(0.0, 1.0), (0.0, 7.0), (-20.3, -18.3), (-10.0, 4.0)]
        nn = ["alpha", "beta", "M", "log10_VM"]
    else:
        u3 = _GD["u3"]
        z_nodes, N_tot, use_cc = u3["zcmb"], len(u3["mb"]) + len(obs_bao) + 2, False
        def sn_ll(res_n, _n):
            d = res_n + u3["kin"] - u3["mb"]
            ic_d = u3["inv_cov"] @ d
            chi2 = float(d @ ic_d) - (float(u3["ones"] @ ic_d) ** 2) / u3["C_sum"]
            return -0.5 * (chi2 + u3["const_term"])
        nb, nn = [], []

    if "zdis" not in model:
        cn, cb = ["Om_early", "log10_Mmin", "H0"], [(0.18, 0.45), (LOGM_LO, LOGM_HI), (58.0, 76.0)]
    else:
        cn, cb = ["Om_early", "log10_Mmin", "z_dis", "H0"], [(0.18, 0.45), (LOGM_LO, LOGM_HI), (0.8, 4.5), (58.0, 76.0)]
    bg_fn = make_bg_fn(model, tb)
    bounds, names = cb + nb, cn + nn
    nc, ndim = len(cb), len(cb) + len(nb)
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
        pred, th, omh2, res_n = eval_generic_observables(bg, H0, om_early, z_bao, qty_bao, z_nodes)
        if not np.all(np.isfinite(res_n)):
            return -1e30
        db = obs_bao - pred
        c2 = float(db @ inv_cov_bao @ db) + ((th - THETA_STAR_OBS) / THETA_STAR_ERR) ** 2 \
            + ((omh2 - OMEGA_M_PLANCK) / OMEGA_M_ERR) ** 2
        if use_cc:
            c2 += float(np.sum(((CC_HZ - H0 * np.interp(u_cc, _U_GRID, bg["E"])) / CC_ERR) ** 2))
        v = sn_ll(res_n, theta[nc:]) - 0.5 * c2
        return v if np.isfinite(v) else -1e30

    t0 = time.time()
    rng = np.random.default_rng(29000 + zlib.crc32(f"{survey}|{model}".encode()) % 10000)
    sam = dynesty.NestedSampler(loglike, ptform, ndim, nlive=200 if survey == "PantheonPlus_joint" else 220,
                                sample="rslice", bootstrap=0, rstate=rng)
    sam.run_nested(dlogz=0.10, print_progress=False)
    res = sam.results
    ib = int(np.argmax(res.logl))
    w = np.exp(res.logwt - res.logz[-1])
    post = {}
    for j, nm in enumerate(names):
        q16, q50, q84 = dynesty.utils.quantile(res.samples[:, j], [0.16, 0.5, 0.84], weights=w)
        post[nm] = [round(float(q50), 5), round(float(q84 - q50), 5), round(float(q50 - q16), 5)]
    return survey, model, {
        "logZ": round(float(res.logz[-1]), 3), "logZ_err": round(float(res.logzerr[-1]), 3),
        "max_logL": round(float(res.logl[ib]), 3),
        "BIC": round(float(-2.0 * res.logl[ib] + ndim * np.log(N_tot)), 3),
        "k_cosmo": nc, "k_tot": ndim, "N_tot": int(N_tot),
        "best_params": [float(x) for x in res.samples[ib, :nc]], "posteriors": post,
        "elapsed_s": round(time.time() - t0, 1),
    }


def main():
    t0 = time.time()
    print("=== Task 29B: zero-Lambda dissipative condensate with N-BODY web inputs ===")
    tb = build_nbody_tables()
    i32 = int(np.argmin(np.abs(tb["z_dis_grid"] - 3.2)))
    print(f"    N-body S_web(z=0; z_dis=3.2): m128={tb['S_tab'][0, i32]:.3f} m64={tb['S64_tab'][0, i32]:.3f} "
          f"(2LPT toy: 0.764..0.93 depending on R)")
    for lm in (13.5, 14.0, 14.4, 14.8):
        j = int(np.argmin(np.abs(tb["logM"] - lm)))
        print(f"    N-body f_vir(z=0; M>10^{lm}): {tb['fv_tab'][j, 0]:.3f}")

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
    des_proj = {"N_sn": len(d0), "z_nodes": z_nodes_des, "c0": float(d0 @ P_inv_d0),
                "b_vec": LT_d.T @ P_inv_d0, "A_mat": LT_d.T @ P_inv_LT,
                "const_term": float(np.log(Csum_d / (2.0 * np.pi)))}

    df = pd.read_csv("data/zenodo_12729746/full_input.csv")
    if "Unnamed: 0" in df.columns:
        df = df.drop(columns=["Unnamed: 0"])
    order = np.argsort(df["zCMB"].to_numpy())
    df = df.iloc[order].reset_index(drop=True)
    COVd = np.load("data/zenodo_12729746/PP_1690_COVd.npy")
    ind3 = np.column_stack([3 * order, 3 * order + 1, 3 * order + 2]).ravel()
    COVd = COVd[np.ix_(ind3, ind3)]
    zc_all = df["zCMB"].to_numpy()
    imin = int(np.argmax(zc_all >= 0.055))
    zc_pp, zh_pp = zc_all[imin:], df["zHEL"].to_numpy()[imin:]
    mB_pp, x1_pp, c_pp = df["mB"].to_numpy()[imin:], df["x1"].to_numpy()[imin:], df["c"].to_numpy()[imin:]
    N_pp = len(zc_pp)
    base_pp = FastDiracLikelihood(mB_pp, x1_pp, c_pp, COVd[3 * imin:, 3 * imin:],
                                  FastMuInterp(np.array([0.5, 0.8]), np.zeros((2, N_pp))))
    z_nodes_pp, L_pp = build_cheb_basis(zc_pp, n_nodes=16)
    pp_proj = {"N_sn": N_pp, "z_nodes": z_nodes_pp, "lam": base_pp.lam, "const_log": base_pp.const_log,
               "q_mB": base_pp.QT @ mB_pp, "q_1": base_pp.QT @ np.ones(N_pp),
               "q_x1": base_pp.QT @ x1_pp, "q_c": base_pp.QT @ c_pp,
               "q_kin": base_pp.QT @ (5.0 * np.log10(zc_pp * (1.0 + zh_pp) / (1.0 + zc_pp)) + 25.0),
               "QT_LT": np.ascontiguousarray(base_pp.QT @ L_pp.T)}
    z_u3, zh_u3, mb_u3, ic_u3 = load_union3()
    ones_u3 = np.ones(len(mb_u3))
    Csum_u3 = float(ones_u3 @ (ic_u3 @ ones_u3))
    u3_proj = {"zcmb": z_u3, "mb": mb_u3, "inv_cov": ic_u3, "ones": ones_u3, "C_sum": Csum_u3,
               "const_term": float(np.log(Csum_u3 / (2.0 * np.pi))),
               "kin": 5.0 * np.log10(z_u3 * (1.0 + zh_u3) / (1.0 + z_u3)) + 25.0}
    z_bao, obs_bao, qty_bao, cov_bao = load_desi_dr2()
    with open("results/task26_unimodular_screened_gravity.json") as f:
        t26 = json.load(f)
    with open("results/task28_unimodular_dissipative_action.json") as f:
        t28 = json.load(f)

    surveys = ["DES5YR_joint", "PantheonPlus_joint", "Union3_joint"]
    models = ["NBody_ZeroLambda_Mmin", "NBody_ZeroLambda_Mmin_zdis", "NBody_ZeroLambda_Mmin_m64"]
    jobs = [(s, m) for s in surveys for m in models]
    bay = {s: {} for s in surveys}
    print(f"\n  Dispatching {len(jobs)} dynesty runs (m64 = coarse 4 Mpc/h density-mesh resolution test)...")
    with ProcessPoolExecutor(max_workers=9, initializer=_init_w,
                             initargs=(des_proj, pp_proj, u3_proj, z_bao, obs_bao, qty_bao, cov_bao, tb)) as ex:
        futs = [ex.submit(_run, j) for j in jobs]
        for fut in as_completed(futs):
            s, m, r = fut.result()
            ref = t26["part26a_bayesian_penalty_test"][s]["Flat_LCDM"]
            r["delta_logZ_vs_LCDM"] = round(r["logZ"] - ref["logZ"], 3)
            r["delta_BIC_vs_LCDM"] = round(r["BIC"] - ref["BIC"], 3)
            bay[s][m] = r
            lm = r["posteriors"]["log10_Mmin"]
            print(f"    [{s:18s}|{m:27s}] dlnZ={r['delta_logZ_vs_LCDM']:+6.2f}+-{r['logZ_err']:.2f} "
                  f"dBIC={r['delta_BIC_vs_LCDM']:+7.2f} log10Mmin={lm[0]:.2f}+{lm[1]:.2f}-{lm[2]:.2f} ({r['elapsed_s']}s)", flush=True)

    # ---------- CAMB + structure + zero-shot (same recipe as Task 28)
    planck_binned = load_planck_binned()
    p_ref = camb.CAMBparams()
    p_ref.set_cosmology(H0=67.36, ombh2=0.02237, omch2=0.1200, tau=0.0544, TCMB=T_CMB_WALL)
    p_ref.InitPower.set_params(As=2.10e-9, ns=0.9649)
    p_ref.set_for_lmax(2600, lens_potential_accuracy=1)
    r_ref = camb.get_results(p_ref)
    lens_ref = r_ref.get_cmb_power_spectra(p_ref, CMB_unit="muK", raw_cl=False)["lens_potential"][:, 0]
    ell_ref = np.arange(len(lens_ref))
    pp_ref_band = lens_ref[(ell_ref >= 8) & (ell_ref <= 400)]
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
    camb_res = {}
    for m in models:
        bp = bay["DES5YR_joint"][m]["best_params"]
        bg_fn = make_bg_fn(m, tb)
        bg = bg_fn(bp)
        H0b = bp[-1]
        ev = eval_camb_and_structure(m, bg, bp[0], H0b, planck_binned, pp_ref_band)
        ev.update({"dm_depletion_pct": bg["dm_depletion_pct"], "baryon_survival_pct": 100.0, "Lambda_inf": 0.0,
                   "gamma0_crit": round(bg["gamma0"], 5), "f_vir_z0": round(bg["f_vir_z0"], 4),
                   "S_web_z0": round(bg["S_z0"], 4), "log10_Mmin_best": round(bp[1], 3)})

        def tr_o(x):
            b = bg_fn(x)
            if b is None:
                return 1e30
            pb, th, omh2, _ = eval_generic_observables(b, x[-1], x[0], z_bao, qty_bao, np.array([0.1, 0.5]))
            db = obs_bao - pb
            return float(db @ ic_bao @ db) + ((th - THETA_STAR_OBS) / THETA_STAR_ERR) ** 2 \
                + ((omh2 - OMEGA_M_PLANCK) / OMEGA_M_ERR) ** 2 \
                + float(np.sum(((CC_HZ - x[-1] * np.interp(np.log1p(CC_Z), _U_GRID, b["E"])) / CC_ERR) ** 2))
        r1 = optimize.minimize(tr_o, bp, method="Nelder-Mead", options={"maxiter": 800, "xatol": 1e-4, "fatol": 1e-4})
        b_te = bg_fn(r1.x)
        H0_te = r1.x[-1]
        if b_te is None:
            b_te, H0_te = bg, H0b
        mu_des = 5.0 * np.log10((1.0 + zhel_d) * (C_KM_S / H0_te) * np.interp(np.log1p(zhd_d), _U_GRID, b_te["chi"])) + 25.0
        mu_u3 = 5.0 * np.log10((1.0 + zh_u3) * (C_KM_S / H0_te) * np.interp(np.log1p(z_u3), _U_GRID, b_te["chi"])) + 25.0
        mu_pp = 5.0 * np.log10((1.0 + zh_pp) * (C_KM_S / H0_te) * np.interp(np.log1p(zc_pp), _U_GRID, b_te["chi"])) + 25.0
        tot = analytic_marginalized_sn_chi2(mu_des, mu_d, ic_d) + analytic_marginalized_sn_chi2(mu_u3, mb_u3, ic_u3) + pp_prof(mu_pp)
        ev["zero_shot_3SN_dChi2_vs_LCDM"] = round(tot - b_oos_lcdm, 2)
        camb_res[m] = ev
        print(f"    [{m:27s}] CMB={ev['chi2_CMB_215']:5.1f} App={ev['A_phi_phi']:.4f} S8={ev['S8_wl']:.3f} "
              f"Struct17={ev['tot_structure_17pt']:4.1f} DMdep={ev['dm_depletion_pct']:4.1f}% "
              f"w_eff(0/1/2)={ev['w_eff_z0']:.2f}/{ev['w_eff_z1']:.2f}/{ev['w_eff_z2']:.2f} 0-shot={ev['zero_shot_3SN_dChi2_vs_LCDM']:+.2f}", flush=True)

    out = {"nbody_inputs": {"S_web_z0_zdis3p2_m128": float(tb["S_tab"][0, i32]),
                            "S_web_z0_zdis3p2_m64": float(tb["S64_tab"][0, i32])},
           "task28_2lpt_reference": {s: t28["part28a_bayesian_penalty"][s]["Unimod_ZeroLambda_Web_Rvir"]["delta_logZ_vs_LCDM"]
                                     for s in surveys},
           "part29b_bayesian_penalty": bay, "part29b_camb_structure_zeroshot": camb_res,
           "elapsed_s": round(time.time() - t0, 1)}
    with open(OUT_JSON, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {OUT_JSON} in {out['elapsed_s']}s")


if __name__ == "__main__":
    main()
