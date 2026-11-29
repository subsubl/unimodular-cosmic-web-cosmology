#!/usr/bin/env python3
"""
Task 31: Official Cobaya Planck 2018 (Commander lowT + SimAll lowE + Plik-lite TTTEEE + Lensing)
         + DESI DR2 + DES-SN5YR Dovekie + 32 Cosmic Chronometers Joint Audit
==============================================================================================
Replaces the earlier 215-bin compressed Planck proxy and Gaussian tau prior with the
official Cobaya 3.6.2 Planck 2018 likelihood suite:
  - planck_2018_lowl.TT (Commander, ell=2..29)
  - planck_2018_lowl.EE (SimAll, ell=2..29 — real optical-depth tau constraint!)
  - planck_2018_highl_plik.TTTEEE_lite_native (613-bin foreground-marginalized TT+TE+EE, ell=30..2508)
  - planck_2018_lensing.native (official Planck 2018 CMB lensing C_L^{phi phi})
  + A_planck calibration nuisance with Planck Gaussian prior 1.0005 +- 0.0025

Confronts 5 models jointly across all cosmological + primordial + A_planck parameters:
  1. Flat_LCDM (k=7)
  2. w0waCDM (k=9)
  3. PS_VD_CCBH_MD14 (k=8)
  4. NBody_ZeroLambda_Mmin (k=8, Task 29 N-body winner, Lambda_bare=0)
  5. NBody_ZeroLambda_Mmin_zdis (k=9, Task 29 N-body 2p, Lambda_bare=0)
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "2")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import json
import multiprocessing as mp
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed

import camb
import numpy as np
from scipy import optimize
from cobaya.model import get_model

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from task1_desi_dr2 import load_desi_dr2, C_KM_S
from task3_joint_sampler import build_cheb_basis
from task9_beyond_lcdm_challengers import _U_GRID, eval_generic_observables
from task12_gr_virial_ccbh_astrophysics import solve_ps_vd_ccbh
from task13_des5yr_chronometers_lensing import load_des_sn5yr, CC_Z, CC_HZ, CC_ERR
from task29b_fit_nbody_web import build_nbody_tables, solve_zero_lambda_nbody

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT_JSON = os.path.join(ROOT, "results", "task31_cobaya_planck_plik.json")


def _fit_one_model(args):
    model_name, des_proj, z_bao, obs_bao, qty_bao, cov_bao, nb_tb = args
    t0 = time.time()
    inv_cov_bao = np.linalg.inv(cov_bao)
    z_nodes = des_proj["z_nodes"]
    u_cc = np.log1p(CC_Z)

    # Initialize official Cobaya Planck 2018 likelihoods once per worker
    info = {
        "likelihood": {
            "planck_2018_lowl.TT": None,
            "planck_2018_lowl.EE": None,
            "planck_2018_highl_plik.TTTEEE_lite_native": None,
            "planck_2018_lensing.native": None,
        },
        "theory": {"camb": {"extra_args": {"lens_potential_accuracy": 1}}},
        "params": {
            "H0": 67.36, "ombh2": 0.02237, "omch2": 0.1200,
            "tau": 0.0544, "As": 2.10e-9, "ns": 0.9649, "A_planck": 1.0005,
        },
        "packages_path": os.path.join(ROOT, "data", "cobaya_packages"),
    }
    cob_model = get_model(info)
    cl_box = {}
    cob_model.provider.get_Cl = lambda ell_factor=True, units="muK2", lensed=True: cl_box["cl"]

    def eval_chi2(x):
        if model_name == "Flat_LCDM":
            H0, ombh2, om_m, ln10As, ns, tau, A_pl = x
            w0, wa = -1.0, 0.0
            extra_ok = True
            de_mode = "lcdm"
        elif model_name == "w0waCDM":
            H0, ombh2, om_m, ln10As, ns, tau, A_pl, w0, wa = x
            extra_ok = (-2.2 < w0 < -0.2 and -3.0 < wa < 1.5 and (w0 + wa) < 0.2)
            de_mode = "cpl"
        elif model_name == "PS_VD_CCBH_MD14":
            H0, ombh2, om_m, ln10As, ns, tau, A_pl, s0 = x
            extra_ok = (0.4 < s0 < 2.2)
            de_mode = "ppf_tab"
        elif model_name == "NBody_ZeroLambda_Mmin":
            H0, ombh2, om_m, ln10As, ns, tau, A_pl, logM = x
            extra_ok = (13.5 <= logM <= 14.8)
            de_mode = "ppf_tab"
        else:  # NBody_ZeroLambda_Mmin_zdis
            H0, ombh2, om_m, ln10As, ns, tau, A_pl, logM, z_dis = x
            extra_ok = (13.5 <= logM <= 14.8 and 0.8 <= z_dis <= 4.5)
            de_mode = "ppf_tab"

        if not (extra_ok and 58.0 < H0 < 76.0 and 0.019 < ombh2 < 0.025
                and 0.22 < om_m < 0.42 and 2.8 < ln10As < 3.3
                and 0.90 < ns < 1.03 and 0.02 < tau < 0.12
                and 0.985 < A_pl < 1.015):
            return 1e12, None

        h = H0 / 100.0
        omch2 = om_m * (h * h) - ombh2
        if omch2 <= 0.05:
            return 1e12, None

        if de_mode in ("lcdm", "cpl"):
            # Build background on _U_GRID for BAO / SN / CC
            z1 = np.exp(_U_GRID)
            a_u = 1.0 / z1
            de_fac = (a_u ** (-3.0 * (1.0 + w0 + wa))) * np.exp(-3.0 * wa * (1.0 - a_u))
            or0 = 4.183e-5 / (h * h)
            E = np.sqrt(om_m * (z1 ** 3) + or0 * (z1 ** 4) + (1.0 - om_m - or0) * de_fac)
            from scipy import integrate
            chi = integrate.cumulative_trapezoid(z1 / E, _U_GRID, initial=0.0)
            bg = {"E": E, "chi": chi, "om_m_early": om_m}
        elif model_name == "PS_VD_CCBH_MD14":
            bg = solve_ps_vd_ccbh(om_m, H0, s0, z_peak=1.86, n_iter=6)
        elif model_name == "NBody_ZeroLambda_Mmin":
            bg = solve_zero_lambda_nbody(om_m, H0, logM, 3.2, nb_tb)
        else:
            bg = solve_zero_lambda_nbody(om_m, H0, logM, z_dis, nb_tb)

        if bg is None:
            return 1e12, None

        # 1. BAO + DES-SN5YR + 32 CC
        pred_bao, _, _, res_n = eval_generic_observables(bg, H0, om_m, z_bao, qty_bao, z_nodes)
        if not np.all(np.isfinite(res_n)):
            return 1e12, None
        db = obs_bao - pred_bao
        c2_bao = float(db @ inv_cov_bao @ db)
        c2_sn = float(des_proj["c0"] + 2.0 * (des_proj["b_vec"] @ res_n) + res_n @ (des_proj["A_mat"] @ res_n))
        c2_cc = float(np.sum(((CC_HZ - H0 * np.interp(u_cc, _U_GRID, bg["E"])) / CC_ERR) ** 2))

        # 2. Full CAMB + Official Cobaya Planck 2018 Likelihoods
        try:
            p = camb.CAMBparams()
            p.set_cosmology(H0=H0, ombh2=ombh2, omch2=omch2, tau=tau, TCMB=2.7255)
            p.InitPower.set_params(As=np.exp(ln10As) * 1e-10, ns=ns)
            if de_mode == "cpl":
                p.set_dark_energy(w=w0, wa=wa, dark_energy_model="ppf")
            elif de_mode == "ppf_tab":
                a_tab = np.exp(-_U_GRID)[::-1]
                if "w_eff" in bg:
                    w_eff_u = bg["w_eff"]
                else:
                    om_de_u = np.maximum(bg["E"] ** 2 - om_m * (np.exp(_U_GRID) ** 3) - (4.183e-5 / (h * h)) * (np.exp(_U_GRID) ** 4), 1e-10)
                    w_eff_u = np.where(om_de_u < 1e-4, -1.0, np.clip(-1.0 + (1.0 / 3.0) * np.gradient(np.log(om_de_u), _U_GRID), -2.5, 0.5))
                w_tab = w_eff_u[::-1]
                p.set_dark_energy(dark_energy_model="ppf", w=-1.0)
                p.DarkEnergy.set_w_a_table(a_tab, w_tab)
            p.set_for_lmax(2550, lens_potential_accuracy=1)
            p.set_matter_power(redshifts=[0.0], kmax=0.5)
            r = camb.get_results(p)
            cls = r.get_cmb_power_spectra(p, CMB_unit="muK", raw_cl=False)
            tot = cls["total"]
            cl_box["cl"] = {
                "ell": np.arange(tot.shape[0]),
                "tt": tot[:, 0], "ee": tot[:, 1], "bb": tot[:, 2], "te": tot[:, 3],
                "pp": cls["lens_potential"][:, 0],
            }
            ll_lowT = float(cob_model.likelihood["planck_2018_lowl.TT"].logp(A_planck=A_pl))
            ll_lowE = float(cob_model.likelihood["planck_2018_lowl.EE"].logp(A_planck=A_pl))
            ll_plik = float(cob_model.likelihood["planck_2018_highl_plik.TTTEEE_lite_native"].logp(A_planck=A_pl))
            ll_lens = float(cob_model.likelihood["planck_2018_lensing.native"].logp(A_planck=A_pl))
            sig8 = float(r.get_sigma8()[-1])
        except Exception:
            return 1e12, None

        c2_lowT = -2.0 * ll_lowT
        c2_lowE = -2.0 * ll_lowE
        c2_plik = -2.0 * ll_plik
        c2_lens = -2.0 * ll_lens
        c2_Apl = ((A_pl - 1.0005) / 0.0025) ** 2
        tot_chi2 = c2_lowT + c2_lowE + c2_plik + c2_lens + c2_Apl + c2_bao + c2_sn + c2_cc

        bk = {
            "tot_chi2": round(tot_chi2, 3),
            "chi2_lowT": round(c2_lowT, 2),
            "chi2_lowE": round(c2_lowE, 2),
            "chi2_plik_TTTEEE": round(c2_plik, 2),
            "chi2_lensing": round(c2_lens, 2),
            "chi2_Aplanck_prior": round(c2_Apl, 2),
            "chi2_DESI_13": round(c2_bao, 2),
            "chi2_DES5YR_1820": round(c2_sn, 2),
            "chi2_CC_32": round(c2_cc, 2),
            "sigma8": round(sig8, 4),
            "S8": round(sig8 * np.sqrt((bg.get("Om_m0", om_m)) / 0.3), 4),
        }
        return tot_chi2, bk

    if model_name == "Flat_LCDM":
        x0 = np.array([67.85, 0.02248, 0.3082, 3.046, 0.9675, 0.0560, 1.0005])
        steps = np.array([0.35, 0.0002, 0.004, 0.015, 0.005, 0.005, 0.0025])
        pnames = ["H0", "ombh2", "om_m", "ln10As", "ns", "tau", "A_planck"]
    elif model_name == "w0waCDM":
        x0 = np.array([67.50, 0.02242, 0.3130, 3.043, 0.9655, 0.0540, 1.0005, -0.78, -0.75])
        steps = np.array([0.35, 0.0002, 0.004, 0.015, 0.005, 0.005, 0.0025, 0.08, 0.25])
        pnames = ["H0", "ombh2", "om_m", "ln10As", "ns", "tau", "A_planck", "w0", "wa"]
    elif model_name == "PS_VD_CCBH_MD14":
        x0 = np.array([67.53, 0.02240, 0.3102, 3.044, 0.9657, 0.0547, 1.0005, 1.224])
        steps = np.array([0.35, 0.0002, 0.004, 0.015, 0.005, 0.005, 0.0025, 0.06])
        pnames = ["H0", "ombh2", "om_m", "ln10As", "ns", "tau", "A_planck", "sigma0"]
    elif model_name == "NBody_ZeroLambda_Mmin":
        x0 = np.array([67.55, 0.02242, 0.3095, 3.044, 0.9660, 0.0545, 1.0005, 13.95])
        steps = np.array([0.35, 0.0002, 0.004, 0.015, 0.005, 0.005, 0.0025, 0.12])
        pnames = ["H0", "ombh2", "om_m", "ln10As", "ns", "tau", "A_planck", "log10_Mmin"]
    else:
        x0 = np.array([67.70, 0.02244, 0.3090, 3.044, 0.9660, 0.0545, 1.0005, 13.90, 2.20])
        steps = np.array([0.35, 0.0002, 0.004, 0.015, 0.005, 0.005, 0.0025, 0.12, 0.35])
        pnames = ["H0", "ombh2", "om_m", "ln10As", "ns", "tau", "A_planck", "log10_Mmin", "z_dis"]

    eval_cnt = [0]
    best_seen = [1e12]

    def obj(z):
        val, _ = eval_chi2(z)
        eval_cnt[0] += 1
        if val < best_seen[0]:
            best_seen[0] = val
        if eval_cnt[0] % 60 == 0:
            print(f"    ... [{model_name:26s}] eval={eval_cnt[0]:3d} best_chi2={best_seen[0]:8.2f} ({time.time()-t0:.0f}s)", flush=True)
        return val

    sim0 = np.vstack([x0] + [x0 + np.eye(len(x0))[i] * steps[i] for i in range(len(x0))])
    r1 = optimize.minimize(obj, x0, method="Nelder-Mead",
                           options={"initial_simplex": sim0, "maxiter": 160, "xatol": 1e-3, "fatol": 0.02})
    sim1 = np.vstack([r1.x] + [r1.x + np.eye(len(x0))[i] * (0.4 * steps[i]) for i in range(len(x0))])
    r2 = optimize.minimize(obj, r1.x, method="Nelder-Mead",
                           options={"initial_simplex": sim1, "maxiter": 90, "xatol": 5e-4, "fatol": 0.005})
    _, bk = eval_chi2(r2.x)
    bk["k_params"] = len(pnames)
    bk["params"] = {nm: round(float(v), 5) for nm, v in zip(pnames, r2.x)}
    bk["elapsed_s"] = round(time.time() - t0, 1)
    return model_name, bk


def main():
    t0 = time.time()
    print("=== Task 31: Official Cobaya Planck 2018 (lowT + lowE + Plik-lite + Lensing) + DESI DR2 + DES5YR + CC ===")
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
                "b_vec": LT_d.T @ P_inv_d0, "A_mat": LT_d.T @ P_inv_LT}
    z_bao, obs_bao, qty_bao, cov_bao = load_desi_dr2()
    nb_tb = build_nbody_tables()

    models = [
        "Flat_LCDM",
        "w0waCDM",
        "PS_VD_CCBH_MD14",
        "NBody_ZeroLambda_Mmin",
        "NBody_ZeroLambda_Mmin_zdis",
    ]
    N_eff = 30 + 30 + 613 + 9 + len(d0) + len(obs_bao) + len(CC_Z)
    jobs = [(m, des_proj, z_bao, obs_bao, qty_bao, cov_bao, nb_tb) for m in models]

    results = {}
    ctx = mp.get_context("spawn")
    with ProcessPoolExecutor(max_workers=5, mp_context=ctx) as ex:
        futs = [ex.submit(_fit_one_model, j) for j in jobs]
        for fut in as_completed(futs):
            m, bk = fut.result()
            results[m] = bk
            print(f"    [{m:26s}] tot={bk['tot_chi2']:8.2f} | lowT={bk['chi2_lowT']:5.1f} lowE={bk['chi2_lowE']:5.1f} "
                  f"Plik={bk['chi2_plik_TTTEEE']:6.1f} Lens={bk['chi2_lensing']:4.1f} "
                  f"DESI={bk['chi2_DESI_13']:4.1f} DES5YR={bk['chi2_DES5YR_1820']:6.1f} "
                  f"tau={bk['params']['tau']:.4f} S8={bk['S8']:.4f} ({bk['elapsed_s']}s)", flush=True)

    ref_c2 = results["Flat_LCDM"]["tot_chi2"]
    ref_k = results["Flat_LCDM"]["k_params"]
    print(f"\n  === Official Cobaya Planck 2018 + DESI DR2 + DES-SN5YR + CC Scorecard (N_eff={N_eff}) ===")
    for m in models:
        r = results[m]
        dc2 = round(r["tot_chi2"] - ref_c2, 2)
        dbic = round(dc2 + (r["k_params"] - ref_k) * np.log(N_eff), 2)
        r["delta_chi2_vs_LCDM"] = dc2
        r["delta_BIC_vs_LCDM"] = dbic
        print(f"    [{m:26s}] k={r['k_params']} | dChi2={dc2:+6.2f} | dBIC={dbic:+6.2f}")

    out = {"N_eff": int(N_eff), "models": results, "elapsed_s": round(time.time() - t0, 1)}
    with open(OUT_JSON, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {OUT_JSON} in {out['elapsed_s']}s.")


if __name__ == "__main__":
    main()
