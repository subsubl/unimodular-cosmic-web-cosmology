"""
Task 12: First-Principles GR Derivation of Virialization-Decoupled CCBH
(PS-VD-CCBH) & Direct Confrontation with Astrophysical Black Hole Bounds.

First-Principles GR Coupling Law (Croker & Weiner 2019; Cadoni et al. 2023):
  A vacuum-interior black hole embedded in a local metric with expansion rate
  H_loc(t) grows as:
      d(ln M_BH)/dt = 3 * H_loc(t) = 3 * (H_loc / H_bar) * H_bar(t)
                    = k_eff(t) * H_bar(t).
  Splitting cosmic black holes into:
    - Unvirialized expanding filaments/field (H_loc = H_bar -> k_loc = 3),
    - Virialized tidal-torque walls / groups / clusters (H_loc = 0 -> k_loc = 0),
  yields a ZERO-FUDGE-FACTOR population-averaged coupling law:
      k_eff(z) = 3 * [1 - f_vir^PS(z; sigma_0)],
  where f_vir^PS(z; sigma_0) = erfc(delta_c / [sqrt(2) * sigma_0 * D(z)/D(0)])
  is the exact Press-Schechter collapsed halo fraction above virialization
  mass M_vir (with delta_c = 1.686 and sigma_0 = sigma(M_vir, z=0)).

Key astrophysical consequences tested directly here:
  1. Only ONE physical parameter (sigma_0, equivalently M_vir via CAMB P(k)),
     so k_params = 7 (1 FEWER parameter than w0waCDM, Lambda_bare = 0, NEC).
  2. Inside virialized hosts (Milky Way Gaia BH1/BH2, NGC 3201 globular
     cluster), H_loc = 0 => k_loc = 0 identically (resolving Andrae & El-Badry
     2023 and Rodriguez 2023!).
  3. At z in [0, 2.5], the integrated effective coupling k_bar(0->2.5) is
     compared directly against Farrah et al. (2023, ApJL 944, L31:
     k = 3.11 +1.19/-1.33, 90% CL) and Amendola et al. (2024) / Ghodla et al.
     (2023) GWTC-3 low-z binary bounds (k < 2.1 at 2 sigma).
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
from scipy import integrate, special
import dynesty
import camb

sys.path.insert(0, os.path.dirname(__file__))
from task1_desi_dr2 import load_desi_dr2, C_KM_S
from task2_pantheon_sweep import FastDiracLikelihood, FastMuInterp
from task3_joint_sampler import build_cheb_basis, THETA_STAR_OBS, THETA_STAR_ERR
from task7_cmb_boltzmann import (
    load_planck_binned,
    solve_H0_eff_for_DM,
    compute_cmb_spectra,
    evaluate_planck_chi2,
    OMBH2_BBN,
)
from task9_beyond_lcdm_challengers import (
    _U_GRID,
    _Z_GRID,
    _Z1_GRID,
    OMEGA_M_PLANCK,
    OMEGA_M_ERR,
    OMEGA_R_WALL,
    Z_STAR,
    sfrd_md14,
    eval_generic_observables,
    compute_rsd_growth_chi2,
)

DELTA_C = 1.686


def linear_growth_ratio_approx(z_arr, om_m0):
    """
    Fast, accurate Carroll-Press-Turner (1992) linear growth ratio D(z)/D(0)
    (accurate to < 1% across z in [0, 100]) for Press-Schechter f_vir(z).
    """
    om_l0 = 1.0 - om_m0
    z1 = 1.0 + z_arr
    e2 = om_m0 * (z1 ** 3) + om_l0
    om_z = om_m0 * (z1 ** 3) / e2
    ol_z = om_l0 / e2
    g_z = 2.5 * om_z / (om_z ** (4.0 / 7.0) - ol_z + (1.0 + 0.5 * om_z) * (1.0 + ol_z / 70.0))
    g_0 = 2.5 * om_m0 / (om_m0 ** (4.0 / 7.0) - om_l0 + (1.0 + 0.5 * om_m0) * (1.0 + om_l0 / 70.0))
    return (g_z / g_0) / z1


def solve_ps_vd_ccbh(om_m_early, H0, sigma_0, z_peak=1.86, n_iter=5):
    """
    Exact Press-Schechter GR Virialization-Decoupled CCBH background:
      k_eff(z) = 3 * [1 - erfc(delta_c / (sqrt(2) * sigma_0 * D(z)/D(0)))]
      3 - k_eff(z) = 3 * erfc(delta_c / (sqrt(2) * sigma_0 * D(z)/D(0))).
    """
    h = H0 / 100.0
    or0 = OMEGA_R_WALL / (h * h)
    if om_m_early <= 0.05 or om_m_early >= 0.95 or sigma_0 <= 0.2 or sigma_0 > 5.0:
        return None

    D_ratio = linear_growth_ratio_approx(_Z_GRID, om_m_early)
    f_vir = special.erfc(DELTA_C / (np.sqrt(2.0) * sigma_0 * np.maximum(D_ratio, 1e-8)))
    three_minus_k = 3.0 * f_vir
    int_3mk = integrate.cumulative_trapezoid(three_minus_k, _U_GRID, initial=0.0)
    phi = np.exp(-int_3mk)

    psi = sfrd_md14(_Z_GRID, z_peak=z_peak)
    E = np.sqrt(om_m_early * (_Z1_GRID ** 3) + or0 * (_Z1_GRID ** 4) + (1.0 - om_m_early - or0))
    for _ in range(n_iter):
        f_bh = phi * (_Z1_GRID ** 3) * psi / E
        f_dep = psi / E
        I_bh_raw = integrate.cumulative_trapezoid(f_bh[::-1], _U_GRID[::-1], initial=0.0)[::-1] * (-1.0)
        I_bh = I_bh_raw / phi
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
        "E": E, "chi": chi, "Om_m_z": Om_m_z, "Om_bh_z": Om_bh_z,
        "f_vir": f_vir, "k_eff": 3.0 - three_minus_k,
        "Om_m0": float(Om_m_z[0]), "Om_bh0": float(Om_bh_z[0]),
        "f_dep_tot": float(C_xi * I_dep[0] / om_m_early),
    }


def camb_sigma_of_M(H0=66.0, ombh2=OMBH2_BBN, omch2=0.1190):
    """Compute exact CAMB linear matter variance sigma(M) at z=0 for M in [1e10, 1e16] M_sun."""
    p = camb.CAMBparams()
    p.set_cosmology(H0=H0, ombh2=ombh2, omch2=omch2, tau=0.0544)
    p.InitPower.set_params(As=2.10e-9, ns=0.9649)
    p.set_matter_power(redshifts=[0.0], kmax=10.0)
    r = camb.get_results(p)
    kh, _, pk = r.get_matter_power_spectrum(minkh=1e-4, maxkh=10.0, npoints=400)
    # kh in h/Mpc, pk in (Mpc/h)^3
    h = H0 / 100.0
    Om_m0 = (ombh2 + omch2) / (h * h)
    # Critical density rho_c0 = 2.775366e11 h^2 M_sun / Mpc^3 -> rho_m0 = 2.775366e11 * Om_m0 M_sun / (Mpc/h)^3
    rho_m0_h = 2.775366e11 * Om_m0  # M_sun / (Mpc/h)^3 * h^-1 -> M in M_sun: M = (4pi/3) R^3 * rho_m0_h / h
    R_grid = np.geomspace(0.3, 40.0, 200)  # Mpc/h
    M_grid = (4.0 * np.pi / 3.0) * (R_grid ** 3) * (rho_m0_h / h)  # M_sun
    sig_grid = np.empty_like(R_grid)
    for i, R in enumerate(R_grid):
        x = kh * R
        W = 3.0 * (np.sin(x) - x * np.cos(x)) / (x ** 3)
        sig2 = integrate.trapezoid((kh ** 2) * pk[0] * (W ** 2), kh) / (2.0 * np.pi ** 2)
        sig_grid[i] = np.sqrt(sig2)
    return M_grid, sig_grid, R_grid


_G = {}


def _init_worker(zcmb, zhel, mB, x1, c, COVd, z_bao, obs_bao, qty_bao, cov_bao):
    _G.update({
        "zcmb": zcmb, "zhel": zhel, "mB": mB, "x1": x1, "c": c, "COVd": COVd,
        "z_bao": z_bao, "obs_bao": obs_bao, "qty_bao": qty_bao, "cov_bao": cov_bao,
    })


def _run_one(args):
    warnings.filterwarnings("error", category=UserWarning, module="dynesty")
    z_min, model_name = args
    z_peak = 3.50 if model_name == "PS_VD_CCBH_hiZ" else 1.86

    zcmb_all = _G["zcmb"]
    imin = int(np.argmax(zcmb_all >= z_min))
    N_sn = len(zcmb_all) - imin
    sub_cov = _G["COVd"][3 * imin:, 3 * imin:]
    zcmb, zhel = zcmb_all[imin:], _G["zhel"][imin:]
    mB, x1, c = _G["mB"][imin:], _G["x1"][imin:], _G["c"][imin:]

    dummy = FastMuInterp(np.array([0.5, 0.8]), np.zeros((2, N_sn)))
    base_ll = FastDiracLikelihood(mB, x1, c, sub_cov, dummy)
    QT, lam, const_log = base_ll.QT, base_ll.lam, base_ll.const_log
    q_mB, q_1, q_x1, q_c = QT @ mB, QT @ np.ones(N_sn), QT @ x1, QT @ c
    z_nodes, L = build_cheb_basis(zcmb, n_nodes=16)
    q_kin = QT @ (5.0 * np.log10(zcmb * (1.0 + zhel) / (1.0 + zcmb)) + 25.0)
    QT_LT = np.ascontiguousarray(QT @ L.T)

    z_bao, obs_bao, qty_bao = _G["z_bao"], _G["obs_bao"], _G["qty_bao"]
    inv_cov_bao = np.linalg.inv(_G["cov_bao"])
    N_tot = N_sn + len(obs_bao) + 2

    names = ["Om_early", "sigma_0", "H0", "alpha", "beta", "M", "log10_VM"]
    bounds = [(0.15, 0.50), (0.3, 3.5), (55.0, 80.0), (0.0, 1.0), (0.0, 7.0), (-20.3, -18.3), (-10.0, 4.0)]
    lo = np.array([b[0] for b in bounds])
    span = np.array([b[1] - b[0] for b in bounds])

    def ll_fn(theta):
        om_e, s0, H0, alpha, beta, M, lvm = theta
        bg = solve_ps_vd_ccbh(om_e, H0, s0, z_peak=z_peak, n_iter=4)
        if bg is None:
            return -1e30
        pred_bao, th, om_h2, res_n = eval_generic_observables(bg, H0, om_e, z_bao, qty_bao, z_nodes)
        d_bao = obs_bao - pred_bao
        ll_bao = -0.5 * float(d_bao @ inv_cov_bao @ d_bao)
        ll_cmb = -0.5 * ((th - THETA_STAR_OBS) / THETA_STAR_ERR) ** 2 \
                 - 0.5 * ((om_h2 - OMEGA_M_PLANCK) / OMEGA_M_ERR) ** 2
        q_mu = q_kin + QT_LT @ res_n
        proj = q_mB - q_mu - M * q_1 + alpha * q_x1 - beta * q_c
        denom = lam + 10.0 ** lvm
        ll_sn = -0.5 * (const_log + np.sum(np.log(denom)) + np.sum((proj**2) / denom))
        return ll_sn + ll_bao + ll_cmb

    t_s = time.time()
    sampler = dynesty.NestedSampler(
        ll_fn, lambda u: lo + span * u, ndim=7, nlive=200,
        sample="rslice", slices=3, bootstrap=0, rstate=np.random.default_rng(42),
    )
    sampler.run_nested(dlogz=0.15, print_progress=False)
    elapsed = time.time() - t_s

    res = sampler.results
    logZ, logZ_err, max_ll = float(res.logz[-1]), float(res.logzerr[-1]), float(np.max(res.logl))
    weights = np.exp(res.logwt - res.logz[-1])
    post = {}
    for j, pname in enumerate(names):
        qs = dynesty.utils.quantile(res.samples[:, j], [0.16, 0.50, 0.84], weights=weights)
        post[pname] = [float(qs[1]), float(qs[2] - qs[1]), float(qs[1] - qs[0])]
    bic = -2.0 * max_ll + 7 * np.log(N_tot)
    return z_min, model_name, {
        "logZ": logZ, "logZ_err": logZ_err, "max_logL": max_ll, "BIC": bic,
        "k": 7, "N_tot": N_tot, "elapsed_s": round(elapsed, 2), "posteriors": post,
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

    zcmb, zhel = df["zCMB"].to_numpy(), df["zHEL"].to_numpy()
    mB, x1, c = df["mB"].to_numpy(), df["x1"].to_numpy(), df["c"].to_numpy()
    z_bao, obs_bao, qty_bao, cov_bao = load_desi_dr2()
    inv_cov_bao = np.linalg.inv(cov_bao)

    with open("results/task9_beyond_lcdm_challengers.json") as f:
        t9 = json.load(f)

    models = ["PS_VD_CCBH_MD14", "PS_VD_CCBH_hiZ"]
    tasks = [(zc, m) for zc in [0.055, 0.075] for m in models]

    print("Running 4 first-principles Press-Schechter GR VD-CCBH nested-sampling tasks (k=7)...")
    with ProcessPoolExecutor(
        max_workers=4,
        initializer=_init_worker,
        initargs=(zcmb, zhel, mB, x1, c, COVd, z_bao, obs_bao, qty_bao, cov_bao),
    ) as ex:
        results_list = list(ex.map(_run_one, tasks))

    M_grid, sig_grid, R_grid = camb_sigma_of_M()
    out = {"zmin_0.055": {}, "zmin_0.075": {}, "verification_and_astrophysics": {}}
    for zc, m, res in results_list:
        out[f"zmin_{zc:.3f}"][m] = res
        z0 = t9[f"zmin_{zc:.3f}"]["Flat_LCDM"]["logZ"]
        b0 = t9[f"zmin_{zc:.3f}"]["Flat_LCDM"]["BIC"]
        p = res["posteriors"]
        s0 = p["sigma_0"][0]
        # Map sigma_0 -> virialization mass M_vir (note sig_grid is decreasing with M_grid)
        M_vir = float(np.interp(s0, sig_grid[::-1], M_grid[::-1]))
        R_vir = float(np.interp(s0, sig_grid[::-1], R_grid[::-1]))
        print(f"[z_min={zc:.3f} {m:16s}] k=7 ({res['elapsed_s']:5.1f}s) logZ={res['logZ']:.2f}+-{res['logZ_err']:.2f} | "
              f"d_lnZ={res['logZ']-z0:+.2f} | d_BIC={res['BIC']-b0:+.2f} | "
              f"Om_e={p['Om_early'][0]:.3f}, sigma_0={s0:.3f} (M_vir={M_vir:.2e} Msun, R={R_vir:.2f} Mpc/h), H0={p['H0'][0]:.2f}")

    planck_binned = load_planck_binned()
    print("\n=== Full CAMB 215-Bin CMB, DESI, RSD & Astrophysical k(z) Verification ===")
    for m in models:
        p = out["zmin_0.055"][m]["posteriors"]
        om_e, s0, H0 = p["Om_early"][0], p["sigma_0"][0], p["H0"][0]
        zp = 3.50 if m == "PS_VD_CCBH_hiZ" else 1.86
        bg = solve_ps_vd_ccbh(om_e, H0, s0, z_peak=zp, n_iter=5)

        dm_star = (C_KM_S / H0) * float(np.interp(np.log1p(Z_STAR), _U_GRID, bg["chi"]))
        om_h2 = om_e * ((H0 / 100.0) ** 2)
        H0_eff = solve_H0_eff_for_DM(OMBH2_BBN, om_h2 - OMBH2_BBN, dm_star, tau=0.0544)
        sp = compute_cmb_spectra(H0_eff, OMBH2_BBN, om_h2 - OMBH2_BBN, As=2.10e-9, ns=0.9649, tau=0.0544)
        chi2_cmb = evaluate_planck_chi2(sp, planck_binned)
        rd_camb = sp["derived"]["rdrag"]
        ub = np.log1p(z_bao)
        dm = (C_KM_S / (H0 * rd_camb)) * np.interp(ub, _U_GRID, bg["chi"])
        dh = (C_KM_S / (H0 * rd_camb)) / np.interp(ub, _U_GRID, bg["E"])
        pred_b = np.array([
            dm[i] if q == "DM_over_rs" else (dh[i] if q == "DH_over_rs" else (z_bao[i] * dm[i]**2 * dh[i])**(1/3))
            for i, q in enumerate(qty_bao)
        ])
        chi2_desi = float((obs_bao - pred_b) @ inv_cov_bao @ (obs_bao - pred_b))
        rsd = compute_rsd_growth_chi2(
            lambda u, b=bg: np.interp(u, _U_GRID, b["E"]),
            lambda u, b=bg: (np.interp(u, _U_GRID, b["Om_m_z"]) * np.exp(3.0 * u)) / (np.interp(u, _U_GRID, b["E"]) ** 2),
        )

        # Astrophysical k(z) diagnostics:
        # Integrated effective k across Farrah et al. (2023) baseline z=0..2.5:
        #   ln(M(0)/M(z)) = int_0^{ln(1+z)} k_eff(u) du => k_bar = (1/ln(1+z)) * int k_eff du
        u25 = np.log(3.5)
        mask25 = _U_GRID <= u25
        k_bar_0_25 = float(integrate.trapezoid(bg["k_eff"][mask25], _U_GRID[mask25]) / _U_GRID[mask25][-1])
        u05 = np.log(1.5)
        mask05 = _U_GRID <= u05
        k_bar_0_05 = float(integrate.trapezoid(bg["k_eff"][mask05], _U_GRID[mask05]) / _U_GRID[mask05][-1])
        k_z0 = float(bg["k_eff"][0])
        f_vir0 = float(bg["f_vir"][0])
        M_vir = float(np.interp(s0, sig_grid[::-1], M_grid[::-1]))
        R_vir = float(np.interp(s0, sig_grid[::-1], R_grid[::-1]))

        out["verification_and_astrophysics"][m] = {
            "omega_m_early": float(om_h2),
            "rdrag_CAMB_Mpc": float(rd_camb),
            "chi2_CMB_215": chi2_cmb["chi2_total"],
            "chi2_DESI_13pt_CAMB_rd": chi2_desi,
            "f_dep_matter": bg["f_dep_tot"],
            "f_vir_z0": f_vir0,
            "M_vir_Msun": M_vir,
            "R_vir_Mpc_h": R_vir,
            "k_eff_z0": k_z0,
            "k_bar_0_to_0p5": k_bar_0_05,
            "k_bar_0_to_2p5": k_bar_0_25,
            "k_loc_virialized_hosts": 0.0,
            **rsd,
        }
        print(f"  [{m:16s}] CMB={chi2_cmb['chi2_total']:.1f}/215 | DESI={chi2_desi:.2f} | S8={rsd['S8']:.3f} (RSD={rsd['chi2_RSD_8pt']:.2f}) | "
              f"f_dep={bg['f_dep_tot']*100:.2f}% | f_vir(0)={f_vir0*100:.1f}% | M_vir={M_vir:.2e} Msun")
        print(f"     -> k_eff(0)={k_z0:.2f}, k_bar(0->0.5)={k_bar_0_05:.2f} (GWTC-3 <2.1), k_bar(0->2.5)={k_bar_0_25:.2f} (Farrah 2023: 3.11+1.19/-1.33)")

    out["camb_sigma_M_curve"] = {
        "M_Msun": M_grid[::10].tolist(),
        "sigma_0": sig_grid[::10].tolist(),
        "R_Mpc_h": R_grid[::10].tolist(),
    }
    os.makedirs("results", exist_ok=True)
    with open("results/task12_gr_virial_ccbh_astrophysics.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved results/task12_gr_virial_ccbh_astrophysics.json in {time.time() - t0:.1f}s.")


if __name__ == "__main__":
    main()
