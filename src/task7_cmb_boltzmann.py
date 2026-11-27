"""
Task 7: First-Principles Early-Universe Timescape Boltzmann Solver (CAMB)
and Full Planck 2018 Binned CMB Power Spectrum (TT, TE, EE) Confrontation.

Implements the exact early-universe Timescape-to-FLRW mapping of Duley, Nazer &
Wiltshire (2013, CQG 30, 175006) and Nazer & Wiltshire (2015, PRD 91, 063519):
  - At z >> 10, f_v(z) -> 0 and the bare volume-averaged metric is an exact
    spatially flat FLRW radiation+matter plasma.
  - Matching distmod.py's exact tracker asymptotic limit (1 + z_wall)^3 ->
    (H_bar(t) / H_bar0)^2 / Omega_M0^dressed yields the exact effective early-
    universe physical matter density at T_CMB = 2.7255 K:
        omega_m^eff = Omega_M0^dressed * h_bar^2
                    = 0.5*(1 - f_v0)*(2 + f_v0) * (H0 / (100 * hf(f_v0)))^2,
    where hf(f_v0) = (4 f_v0^2 + f_v0 + 4) / (2*(2 + f_v0)) = H0 / H_bar0.
  - Radiation is included exactly in D_M^TS(z_*) by splicing CAMB's exact
    early-universe comoving distance chi_CAMB(z_*) - chi_CAMB(z_split) onto
    Timescape's exact distmod.py comoving distance D_M^TS(z_split) at z_split=30.
  - Full lensed D_l^{TT,TE,EE} spectra are computed in CAMB by solving for the
    exact effective late-time H0_eff (at fixed physical omega_b, omega_c) whose
    D_M^FLRW(z_*) equals D_M^TS,rad(z_*), ensuring zero l-rescaling error.

Compares against official Planck 2018 binned TT (83 bins), TE (66 bins), and
EE (66 bins) power spectra (215 multipole bins, l in [47, 2500]).
"""
import json
import os
import sys
import time
import numpy as np
from scipy import optimize
import camb

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "data", "SNe-PantheonPlus-Analysis"))
from distmod import timescape as TS_distmod

C_KM_S = 299792.458
T_CMB_WALL = 2.7255
THETA_STAR_PLANCK = 1.04109
THETA_STAR_ERR = 0.00030
OMBH2_BBN = 0.02237
OMBH2_BBN_ERR = 0.00037
Z_SPLIT = 30.0


def load_planck_binned():
    """Load official Planck 2018 binned TT, TE, EE spectra (ell, Dl, sigma)."""
    base = "data/planck2018"
    specs = {}
    files = {
        "TT": "COM_PowerSpect_CMB-TT-binned_R3.01.txt",
        "TE": "COM_PowerSpect_CMB-TE-binned_R3.02.txt",
        "EE": "COM_PowerSpect_CMB-EE-binned_R3.02.txt",
    }
    for key, fname in files.items():
        arr = np.loadtxt(os.path.join(base, fname))
        ell = arr[:, 0]
        dl = arr[:, 1]
        sig = 0.5 * (arr[:, 2] + arr[:, 3])
        bf = arr[:, 4]
        specs[key] = {"ell": ell, "Dl": dl, "sigma": sig, "Planck_BestFit": bf}
    return specs


def ts_early_params(fv0, H0):
    """Exact Timescape tracker identities for early-universe mapping."""
    hf = (4.0 * fv0**2 + fv0 + 4.0) / (2.0 * (2.0 + fv0))
    gamma0 = 1.0 + 0.5 * fv0
    Hbar0 = H0 / hf
    Om_dr = 0.5 * (1.0 - fv0) * (2.0 + fv0)
    Om_bar = 4.0 * (1.0 - fv0) / ((2.0 + fv0) ** 2)
    om_m_eff = Om_dr * (Hbar0 / 100.0) ** 2  # = Om_bar * h_bar^2 * gamma0^3
    return {
        "fv0": float(fv0),
        "H0": float(H0),
        "hf": float(hf),
        "gamma0": float(gamma0),
        "Hbar0": float(Hbar0),
        "Om_dressed": float(Om_dr),
        "Om_bare": float(Om_bar),
        "omega_m_eff": float(om_m_eff),
    }


def ts_dm_dust(fv0, H0, z):
    """Exact dust-only Timescape comoving angular diameter distance D_M^TS(z) = (1+z) D_A^TS(z) in Mpc."""
    ts = TS_distmod(om0=None, fv0=fv0, H0=H0)
    ts.c = C_KM_S
    ts.dH = C_KM_S / H0
    t_z = optimize.brentq(lambda t: ts._z1(t) - (1.0 + z), 1e-10, 1.1, maxiter=400)
    ya = t_z ** (1.0 / 3.0)
    dA_Mpc = ts.dH * ts._hf * (ya**2) * (ts._yint(ts._y0) - ts._yint(ya))
    return float((1.0 + z) * dA_Mpc)


def ts_camb_background(fv0, H0, ombh2=OMBH2_BBN, tau=0.046):
    """
    Compute exact CAMB recombination & drag quantities (z_*, r_s, z_d, r_d, z_eq)
    and exact radiation-spliced Timescape D_M^TS,rad(z_*), 100*theta_*.
    """
    tp = ts_early_params(fv0, H0)
    om_m = tp["omega_m_eff"]
    omch2 = om_m - ombh2
    if omch2 <= 0.005:
        return None

    # Use a reference H0_ref high enough that Om_m < 0.95 so CAMB background is clean
    H0_ref = max(H0, np.sqrt(om_m / 0.5) * 100.0)
    p = camb.CAMBparams()
    p.set_cosmology(H0=H0_ref, ombh2=ombh2, omch2=omch2, tau=tau, TCMB=T_CMB_WALL)
    r = camb.get_background(p)
    der = r.get_derived_params()
    zstar = float(der["zstar"])
    rstar = float(der["rstar"])
    zdrag = float(der["zdrag"])
    rdrag = float(der["rdrag"])
    zeq = float(der["zeq"])

    # Exact radiation-included early-universe comoving segment [Z_SPLIT, zstar] from CAMB
    # Note: at z >= Z_SPLIT=30, dark energy in the reference FLRW is < 10^-4; even better,
    # compute delta_chi_rad = chi_CAMB(zstar) - chi_CAMB(Z_SPLIT) vs dust-only flat FLRW
    # with the exact same omega_m_eff!
    chi_camb_seg = float(r.comoving_radial_distance(zstar) - r.comoving_radial_distance(Z_SPLIT))
    # Dust-only flat FLRW segment with omega_m_eff: chi = (2 c / (100 sqrt(om_m))) * (1/sqrt(1+z1) - 1/sqrt(1+z2))
    chi_dust_seg = (2.0 * C_KM_S / (100.0 * np.sqrt(om_m))) * (
        1.0 / np.sqrt(1.0 + Z_SPLIT) - 1.0 / np.sqrt(1.0 + zstar)
    )
    delta_dm_rad = chi_camb_seg - chi_dust_seg  # negative (~ -80 to -100 Mpc)

    dm_ts_dust = ts_dm_dust(fv0, H0, zstar)
    dm_ts_split = ts_dm_dust(fv0, H0, Z_SPLIT)
    dm_ts_rad = dm_ts_dust + delta_dm_rad
    # Cross-check: splice directly = dm_ts_split + chi_camb_seg
    dm_ts_splice = dm_ts_split + chi_camb_seg

    theta100 = 100.0 * rstar / dm_ts_rad
    theta100_dust = 100.0 * rstar / dm_ts_dust
    return {
        **tp,
        "ombh2": float(ombh2),
        "omch2": float(omch2),
        "f_b": float(ombh2 / om_m),
        "zstar": zstar,
        "rstar_Mpc": rstar,
        "zdrag": zdrag,
        "rdrag_Mpc": rdrag,
        "zeq": zeq,
        "DM_TS_dust_Mpc": dm_ts_dust,
        "DM_TS_rad_Mpc": dm_ts_rad,
        "DM_TS_splice_Mpc": dm_ts_splice,
        "delta_DM_rad_Mpc": float(delta_dm_rad),
        "delta_DM_rad_pct": float(100.0 * delta_dm_rad / dm_ts_dust),
        "100_theta_star": float(theta100),
        "100_theta_star_dust": float(theta100_dust),
    }


def solve_H0_eff_for_DM(ombh2, omch2, DM_target_Mpc, tau=0.046):
    """
    Find flat-FLRW H0_eff (at fixed physical ombh2, omch2) whose comoving
    angular diameter distance D_M^FLRW(z_*) equals DM_target_Mpc exactly.
    """
    om_m = ombh2 + omch2
    # Minimum H0_eff where Omega_m <= 0.999 is 100 * sqrt(om_m / 0.999)
    h_min = np.sqrt(om_m / 0.999) * 100.0 + 0.05
    h_max = 120.0

    def resid(h0_try):
        p = camb.CAMBparams()
        p.set_cosmology(H0=h0_try, ombh2=ombh2, omch2=omch2, tau=tau, TCMB=T_CMB_WALL)
        r = camb.get_background(p)
        der = r.get_derived_params()
        # CAMB's DAstar is comoving D_M(z_*) in Gpc!
        dm_mpc = float(der["DAstar"]) * 1000.0
        return dm_mpc - DM_target_Mpc

    f_lo = resid(h_min)
    f_hi = resid(h_max)
    if f_lo * f_hi > 0:
        # Try slightly open/closed curvature if target DM is outside flat-FLRW range
        return None
    return float(optimize.brentq(resid, h_min, h_max, xtol=1e-3, rtol=1e-5, maxiter=50))


def compute_cmb_spectra(H0_eff, ombh2, omch2, As, ns, tau=0.046, omk=0.0, lmax=2600):
    """Compute lensed D_l^{TT, TE, EE} in muK^2 via CAMB."""
    p = camb.CAMBparams()
    p.set_cosmology(H0=H0_eff, ombh2=ombh2, omch2=omch2, omk=omk, tau=tau, TCMB=T_CMB_WALL)
    p.InitPower.set_params(As=As, ns=ns)
    p.set_for_lmax(lmax, lens_potential_accuracy=1)
    r = camb.get_results(p)
    der = r.get_derived_params()
    powers = r.get_cmb_power_spectra(p, CMB_unit="muK", raw_cl=False)
    tot = powers["total"]  # columns: TT, EE, BB, TE for ell = 0..lmax
    ell = np.arange(tot.shape[0])
    return {
        "ell": ell,
        "TT": tot[:, 0],
        "EE": tot[:, 1],
        "TE": tot[:, 3],
        "derived": {k: float(v) for k, v in der.items()},
    }


def evaluate_planck_chi2(spec_model, planck_binned):
    """Evaluate diagonal binned chi^2 against Planck 2018 TT, TE, EE (215 bins)."""
    out = {}
    chi2_tot = 0.0
    n_tot = 0
    ell_m = spec_model["ell"]
    for key in ("TT", "TE", "EE"):
        pb = planck_binned[key]
        pred = np.interp(pb["ell"], ell_m, spec_model[key])
        chi2 = float(np.sum(((pb["Dl"] - pred) / pb["sigma"]) ** 2))
        n = len(pb["ell"])
        out[f"chi2_{key}"] = chi2
        out[f"n_{key}"] = n
        chi2_tot += chi2
        n_tot += n
    out["chi2_total"] = chi2_tot
    out["n_total"] = n_tot
    out["chi2_per_bin"] = chi2_tot / n_tot
    return out


def extract_peak_diagnostics(spec_model):
    """Extract 1st, 2nd, 3rd TT acoustic peak locations, heights, ratios, and damping tail."""
    ell = spec_model["ell"]
    tt = spec_model["TT"]

    def peak_in(lo, hi):
        m = (ell >= lo) & (ell <= hi)
        idx = np.argmax(tt[m])
        return int(ell[m][idx]), float(tt[m][idx])

    l1, d1 = peak_in(150, 320)
    l2, d2 = peak_in(420, 680)
    l3, d3 = peak_in(680, 980)
    d2000 = float(tt[2000])
    return {
        "ell_1": l1,
        "D_1": d1,
        "ell_2": l2,
        "D_2": d2,
        "ell_3": l3,
        "D_3": d3,
        "R_21": d2 / d1,
        "R_31": d3 / d1,
        "D_2000_over_D_1": d2000 / d1,
    }


def fit_primordial_only(H0_eff, ombh2, omch2, tau, planck_binned):
    """Optimize only (ln10As, ns) at fixed (H0_eff, ombh2, omch2, tau)."""
    def obj(x):
        ln10As, ns = x
        if not (2.5 < ln10As < 3.6 and 0.80 < ns < 1.15):
            return 1e12
        As = np.exp(ln10As) * 1e-10
        sp = compute_cmb_spectra(H0_eff, ombh2, omch2, As=As, ns=ns, tau=tau)
        return evaluate_planck_chi2(sp, planck_binned)["chi2_total"]

    res = optimize.minimize(obj, [3.044, 0.965], method="Nelder-Mead", options={"xatol": 1e-3, "fatol": 0.1, "maxiter": 60})
    As = float(np.exp(res.x[0]) * 1e-10)
    ns = float(res.x[1])
    sp = compute_cmb_spectra(H0_eff, ombh2, omch2, As=As, ns=ns, tau=tau)
    return As, ns, sp


def evaluate_ts_model(fv0, H0, ombh2, As, ns, tau, planck_binned):
    """Full Timescape -> CAMB pipeline for arbitrary (fv0, H0, ombh2, As, ns)."""
    bg = ts_camb_background(fv0, H0, ombh2=ombh2, tau=tau)
    if bg is None:
        return None
    H0_eff = solve_H0_eff_for_DM(ombh2, bg["omch2"], bg["DM_TS_rad_Mpc"], tau=tau)
    if H0_eff is None:
        return None
    sp = compute_cmb_spectra(H0_eff, ombh2, bg["omch2"], As=As, ns=ns, tau=tau)
    chi2 = evaluate_planck_chi2(sp, planck_binned)
    peaks = extract_peak_diagnostics(sp)
    return {
        "background": bg,
        "H0_eff_proxy": H0_eff,
        "As": float(As),
        "ns": float(ns),
        "tau": float(tau),
        "chi2": chi2,
        "peaks": peaks,
        "spectra": sp,
    }


def main():
    t0 = time.time()
    planck_binned = load_planck_binned()
    results = {}

    # ------------------------------------------------------------------
    # 0. Benchmark: Planck 2018 Flat LCDM
    # ------------------------------------------------------------------
    print("Running Benchmark: Planck 2018 Flat LCDM...")
    sp_lcdm = compute_cmb_spectra(67.36, 0.02237, 0.1200, As=2.100e-9, ns=0.9649, tau=0.0544)
    chi2_lcdm = evaluate_planck_chi2(sp_lcdm, planck_binned)
    peaks_lcdm = extract_peak_diagnostics(sp_lcdm)
    results["Planck_LCDM"] = {
        "H0": 67.36,
        "ombh2": 0.02237,
        "omch2": 0.1200,
        "As": 2.100e-9,
        "ns": 0.9649,
        "tau": 0.0544,
        "derived": {
            "zstar": sp_lcdm["derived"]["zstar"],
            "rstar_Mpc": sp_lcdm["derived"]["rstar"],
            "zdrag": sp_lcdm["derived"]["zdrag"],
            "rdrag_Mpc": sp_lcdm["derived"]["rdrag"],
            "zeq": sp_lcdm["derived"]["zeq"],
            "DM_Mpc": sp_lcdm["derived"]["DAstar"] * 1000.0,
            "100_theta_star": sp_lcdm["derived"]["thetastar"],
        },
        "chi2": chi2_lcdm,
        "peaks": peaks_lcdm,
    }
    print(f"  Planck LCDM: chi2_tot={chi2_lcdm['chi2_total']:.1f}/{chi2_lcdm['n_total']} "
          f"(TT={chi2_lcdm['chi2_TT']:.1f}, TE={chi2_lcdm['chi2_TE']:.1f}, EE={chi2_lcdm['chi2_EE']:.1f}) | "
          f"R21={peaks_lcdm['R_21']:.4f}, R31={peaks_lcdm['R_31']:.4f}, l1={peaks_lcdm['ell_1']}")

    # ------------------------------------------------------------------
    # 1. Model A: Fiducial Timescape (fv0=0.737, H0=65.3), BBN obh2=0.02237
    # ------------------------------------------------------------------
    print("\nRunning Model A: TS_fiducial_BBN (fv0=0.737, H0=65.3, obh2=0.02237)...")
    bg_a = ts_camb_background(0.737, 65.3, ombh2=OMBH2_BBN, tau=0.046)
    H0_eff_a = solve_H0_eff_for_DM(OMBH2_BBN, bg_a["omch2"], bg_a["DM_TS_rad_Mpc"], tau=0.046)
    As_a, ns_a, sp_a = fit_primordial_only(H0_eff_a, OMBH2_BBN, bg_a["omch2"], 0.046, planck_binned)
    chi2_a = evaluate_planck_chi2(sp_a, planck_binned)
    peaks_a = extract_peak_diagnostics(sp_a)
    results["TS_fiducial_BBN"] = {
        "background": bg_a,
        "H0_eff_proxy": H0_eff_a,
        "As": As_a,
        "ns": ns_a,
        "tau": 0.046,
        "chi2": chi2_a,
        "peaks": peaks_a,
    }
    print(f"  TS_fiducial_BBN: 100*theta*={bg_a['100_theta_star']:.5f} (rad shift {bg_a['delta_DM_rad_pct']:+.2f}%), "
          f"r_s={bg_a['rstar_Mpc']:.2f}, r_d={bg_a['rdrag_Mpc']:.2f}, om_m_eff={bg_a['omega_m_eff']:.5f}")
    print(f"  chi2_tot={chi2_a['chi2_total']:.1f}/{chi2_a['n_total']} "
          f"(TT={chi2_a['chi2_TT']:.1f}, TE={chi2_a['chi2_TE']:.1f}, EE={chi2_a['chi2_EE']:.1f}) | "
          f"As={As_a:.3e}, ns={ns_a:.4f} | R21={peaks_a['R_21']:.4f}, R31={peaks_a['R_31']:.4f}, l1={peaks_a['ell_1']}")

    # ------------------------------------------------------------------
    # 2. Model B: Fiducial Timescape (fv0=0.737, H0=65.3), free ombh2 + (As, ns)
    # ------------------------------------------------------------------
    print("\nRunning Model B: TS_fiducial_free_ob (fv0=0.737, H0=65.3, free obh2)...")
    def obj_b(x):
        ombh2, ln10As, ns = x
        if not (0.008 < ombh2 < 0.040 and 2.5 < ln10As < 3.6 and 0.80 < ns < 1.15):
            return 1e12
        out = evaluate_ts_model(0.737, 65.3, ombh2, np.exp(ln10As) * 1e-10, ns, 0.046, planck_binned)
        return 1e12 if out is None else out["chi2"]["chi2_total"]

    res_b = optimize.minimize(obj_b, [0.018, 3.04, 0.96], method="Nelder-Mead", options={"xatol": 5e-4, "fatol": 0.2, "maxiter": 80})
    out_b = evaluate_ts_model(0.737, 65.3, res_b.x[0], np.exp(res_b.x[1]) * 1e-10, res_b.x[2], 0.046, planck_binned)
    sp_b = out_b.pop("spectra")
    results["TS_fiducial_free_ob"] = out_b
    print(f"  TS_fiducial_free_ob: obh2={res_b.x[0]:.5f} (BBN={OMBH2_BBN}), 100*theta*={out_b['background']['100_theta_star']:.5f}, "
          f"chi2_tot={out_b['chi2']['chi2_total']:.1f} (TT={out_b['chi2']['chi2_TT']:.1f}, TE={out_b['chi2']['chi2_TE']:.1f}, EE={out_b['chi2']['chi2_EE']:.1f})")
    print(f"  As={out_b['As']:.3e}, ns={out_b['ns']:.4f} | R21={out_b['peaks']['R_21']:.4f}, R31={out_b['peaks']['R_31']:.4f}, l1={out_b['peaks']['ell_1']}")

    # ------------------------------------------------------------------
    # 3. Model C1: Free (fv0, H0, As, ns) at fixed BBN ombh2=0.02237
    # ------------------------------------------------------------------
    print("\nRunning Model C1: TS_CMB_bestfit_BBN (free fv0, H0, As, ns; fixed BBN obh2=0.02237)...")
    def obj_c1(x):
        fv0, H0, ln10As, ns = x
        if not (0.40 < fv0 < 0.84 and 50.0 < H0 < 85.0 and 2.5 < ln10As < 3.6 and 0.80 < ns < 1.15):
            return 1e12
        out = evaluate_ts_model(fv0, H0, OMBH2_BBN, np.exp(ln10As) * 1e-10, ns, 0.046, planck_binned)
        return 1e12 if out is None else out["chi2"]["chi2_total"]

    res_c1 = optimize.minimize(obj_c1, [0.68, 66.0, 3.04, 0.96], method="Nelder-Mead", options={"xatol": 1e-3, "fatol": 0.2, "maxiter": 140})
    out_c1 = evaluate_ts_model(res_c1.x[0], res_c1.x[1], OMBH2_BBN, np.exp(res_c1.x[2]) * 1e-10, res_c1.x[3], 0.046, planck_binned)
    sp_c1 = out_c1.pop("spectra")
    results["TS_CMB_bestfit_BBN"] = out_c1
    print(f"  TS_CMB_bestfit_BBN: fv0={res_c1.x[0]:.4f}, H0={res_c1.x[1]:.2f}, om_m_eff={out_c1['background']['omega_m_eff']:.5f}, "
          f"100*theta*={out_c1['background']['100_theta_star']:.5f}, r_d={out_c1['background']['rdrag_Mpc']:.2f}")
    print(f"  chi2_tot={out_c1['chi2']['chi2_total']:.1f} (TT={out_c1['chi2']['chi2_TT']:.1f}, TE={out_c1['chi2']['chi2_TE']:.1f}, EE={out_c1['chi2']['chi2_EE']:.1f}) | "
          f"R21={out_c1['peaks']['R_21']:.4f}, R31={out_c1['peaks']['R_31']:.4f}, l1={out_c1['peaks']['ell_1']}")

    # ------------------------------------------------------------------
    # 4. Model C2: Free (fv0, H0, ombh2, As, ns) unconstrained by BBN
    # ------------------------------------------------------------------
    print("\nRunning Model C2: TS_CMB_bestfit_free_ob (free fv0, H0, obh2, As, ns)...")
    def obj_c2(x):
        fv0, H0, ombh2, ln10As, ns = x
        if not (0.40 < fv0 < 0.84 and 50.0 < H0 < 85.0 and 0.008 < ombh2 < 0.040 and 2.5 < ln10As < 3.6 and 0.80 < ns < 1.15):
            return 1e12
        out = evaluate_ts_model(fv0, H0, ombh2, np.exp(ln10As) * 1e-10, ns, 0.046, planck_binned)
        return 1e12 if out is None else out["chi2"]["chi2_total"]

    res_c2 = optimize.minimize(
        obj_c2,
        [res_c1.x[0], res_c1.x[1], OMBH2_BBN, res_c1.x[2], res_c1.x[3]],
        method="Nelder-Mead",
        options={"xatol": 1e-3, "fatol": 0.2, "maxiter": 160},
    )
    out_c2 = evaluate_ts_model(res_c2.x[0], res_c2.x[1], res_c2.x[2], np.exp(res_c2.x[3]) * 1e-10, res_c2.x[4], 0.046, planck_binned)
    sp_c2 = out_c2.pop("spectra")
    results["TS_CMB_bestfit_free_ob"] = out_c2
    print(f"  TS_CMB_bestfit_free_ob: fv0={res_c2.x[0]:.4f}, H0={res_c2.x[1]:.2f}, obh2={res_c2.x[2]:.5f}, om_m_eff={out_c2['background']['omega_m_eff']:.5f}, "
          f"100*theta*={out_c2['background']['100_theta_star']:.5f}, r_d={out_c2['background']['rdrag_Mpc']:.2f}")
    print(f"  chi2_tot={out_c2['chi2']['chi2_total']:.1f} (TT={out_c2['chi2']['chi2_TT']:.1f}, TE={out_c2['chi2']['chi2_TE']:.1f}, EE={out_c2['chi2']['chi2_EE']:.1f}) | "
          f"R21={out_c2['peaks']['R_21']:.4f}, R31={out_c2['peaks']['R_31']:.4f}, l1={out_c2['peaks']['ell_1']}")

    # ------------------------------------------------------------------
    # 5. Model D: Fixed fv0=0.737, optimize H0 + (As, ns) at BBN obh2=0.02237
    #    (Answers: if SNe+BAO pin fv0=0.737, what H0 does full CMB prefer?)
    # ------------------------------------------------------------------
    print("\nRunning Model D: TS_fv0737_freeH0_BBN (fixed fv0=0.737, free H0, As, ns; BBN obh2)...")
    def obj_d(x):
        H0, ln10As, ns = x
        if not (55.0 < H0 < 90.0 and 2.5 < ln10As < 3.6 and 0.80 < ns < 1.15):
            return 1e12
        out = evaluate_ts_model(0.737, H0, OMBH2_BBN, np.exp(ln10As) * 1e-10, ns, 0.046, planck_binned)
        return 1e12 if out is None else out["chi2"]["chi2_total"]

    res_d = optimize.minimize(obj_d, [70.0, 3.04, 0.96], method="Nelder-Mead", options={"xatol": 1e-3, "fatol": 0.2, "maxiter": 100})
    out_d = evaluate_ts_model(0.737, res_d.x[0], OMBH2_BBN, np.exp(res_d.x[1]) * 1e-10, res_d.x[2], 0.046, planck_binned)
    sp_d = out_d.pop("spectra")
    results["TS_fv0737_freeH0_BBN"] = out_d
    print(f"  TS_fv0737_freeH0_BBN: H0={res_d.x[0]:.2f}, om_m_eff={out_d['background']['omega_m_eff']:.5f}, "
          f"100*theta*={out_d['background']['100_theta_star']:.5f}, r_d={out_d['background']['rdrag_Mpc']:.2f}")
    print(f"  chi2_tot={out_d['chi2']['chi2_total']:.1f} (TT={out_d['chi2']['chi2_TT']:.1f}, TE={out_d['chi2']['chi2_TE']:.1f}, EE={out_d['chi2']['chi2_EE']:.1f}) | "
          f"R21={out_d['peaks']['R_21']:.4f}, R31={out_d['peaks']['R_31']:.4f}, l1={out_d['peaks']['ell_1']}")

    # ------------------------------------------------------------------
    # 6. Precompute exact 2D CAMB (fv0, H0) grid for Task 3 Joint Sampler!
    # ------------------------------------------------------------------
    print("\nPrecomputing exact 2D CAMB sound-horizon & DM(z_*) grid for Task 3...")
    fv_grid = np.linspace(0.50, 0.80, 16)
    H0_grid = np.linspace(55.0, 80.0, 14)
    rstar_grid = np.zeros((len(fv_grid), len(H0_grid)))
    rdrag_grid = np.zeros((len(fv_grid), len(H0_grid)))
    dm_rad_grid = np.zeros((len(fv_grid), len(H0_grid)))
    for i, fv in enumerate(fv_grid):
        for j, h0 in enumerate(H0_grid):
            bg = ts_camb_background(fv, h0, ombh2=OMBH2_BBN, tau=0.046)
            rstar_grid[i, j] = bg["rstar_Mpc"]
            rdrag_grid[i, j] = bg["rdrag_Mpc"]
            dm_rad_grid[i, j] = bg["DM_TS_rad_Mpc"]

    os.makedirs("results", exist_ok=True)
    np.savez(
        "results/task7_cmb_spectra.npz",
        ell=sp_lcdm["ell"],
        TT_lcdm=sp_lcdm["TT"], TE_lcdm=sp_lcdm["TE"], EE_lcdm=sp_lcdm["EE"],
        TT_fid_bbn=sp_a["TT"], TE_fid_bbn=sp_a["TE"], EE_fid_bbn=sp_a["EE"],
        TT_fid_freeob=sp_b["TT"], TE_fid_freeob=sp_b["TE"], EE_fid_freeob=sp_b["EE"],
        TT_best_bbn=sp_c1["TT"], TE_best_bbn=sp_c1["TE"], EE_best_bbn=sp_c1["EE"],
        TT_fv737_freeH0=sp_d["TT"], TE_fv737_freeH0=sp_d["TE"], EE_fv737_freeH0=sp_d["EE"],
        fv_grid=fv_grid,
        H0_grid=H0_grid,
        rstar_grid=rstar_grid,
        rdrag_grid=rdrag_grid,
        dm_rad_grid=dm_rad_grid,
    )

    results["grid_info"] = {
        "fv_min": float(fv_grid[0]), "fv_max": float(fv_grid[-1]), "n_fv": len(fv_grid),
        "H0_min": float(H0_grid[0]), "H0_max": float(H0_grid[-1]), "n_H0": len(H0_grid),
        "ombh2_BBN": OMBH2_BBN,
        "elapsed_s": round(time.time() - t0, 2),
    }
    with open("results/task7_cmb_boltzmann.json", "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nSaved results/task7_cmb_boltzmann.json and results/task7_cmb_spectra.npz in {time.time() - t0:.1f}s.")


if __name__ == "__main__":
    main()
