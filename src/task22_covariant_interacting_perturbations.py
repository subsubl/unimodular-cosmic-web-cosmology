"""
Task 22: Exact Relativistic Covariant Interacting Perturbation Equations
(nabla_nu T^{mu nu}_{(m)} = -Q^mu, nabla_nu T^{mu nu}_{(vac)} = +Q^mu, Q^mu = Q u^mu_{(m)})
Beyond Effective CAMB DarkEnergyPPF.

Tests whether solving the exact Newtonian-gauge coupled linear perturbation
equations (Valiviita, Majerotto & Maartens 2008, JCAP 0807, 020) with:
  1. Unbiased density-proportional conversion: delta Q / Q = delta_m (b_form = 1), and
  2. Parameter-free Mo-White (1996) Press-Schechter halo-biased conversion:
       b_form(z) = 1 + (nu_vir(z)^2 - 1) / delta_c,
     where collapsing filaments/halos convert a higher fraction of dust into
     smooth vacuum condensate than voids do,
passes or fails across ALL linear-structure probes simultaneously:
  - 8-point SDSS/BOSS/eBOSS f*sigma_8(z) RSD compilation
  - 6-point DESI DR1 Full-Shape (2024, arXiv:2411.12021) f*sigma_8(z) compilation
  - All 3 Stage-III Weak Lensing S_8 surveys: DES-Y3 (0.776+-0.017),
    KiDS-1000 (0.759+-0.024), and Subaru HSC-Y3 (0.769+-0.031)
  - Late-time Integrated Sachs-Wolfe (ISW) cross-correlation amplitude A_ISW
    vs. Planck 2018 XIX (1.00 +- 0.25) and Einstein constraint Bianchi check.
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import json
import sys
import time
import numpy as np
from scipy import integrate
import camb

sys.path.insert(0, os.path.dirname(__file__))
from task1_desi_dr2 import C_KM_S
from task7_cmb_boltzmann import T_CMB_WALL
from task9_beyond_lcdm_challengers import _U_GRID, _Z_GRID, RSD_Z, RSD_FS8, RSD_ERR, OMEGA_R_WALL
from task12_gr_virial_ccbh_astrophysics import solve_ps_vd_ccbh, DELTA_C, linear_growth_ratio_approx
from task14_six_probe_grand_audit import S8_DES_OBS, S8_DES_ERR, S8_KIDS_OBS, S8_KIDS_ERR

S8_HSC_OBS, S8_HSC_ERR = 0.769, 0.031

# DESI DR1 Full-Shape Consensus f*sigma_8(z) (DESI Collaboration 2024 V, arXiv:2411.12021):
DESI_FS_Z = np.array([0.295, 0.510, 0.706, 0.930, 1.317, 1.491])
DESI_FS_OBS = np.array([0.440, 0.462, 0.450, 0.431, 0.378, 0.395])
DESI_FS_ERR = np.array([0.080, 0.049, 0.045, 0.038, 0.041, 0.065])

A_ISW_OBS, A_ISW_ERR = 1.00, 0.25
Z_INIT = 49.0
A_INIT = 1.0 / (1.0 + Z_INIT)


def camb_base_lcdm_pk(H0, ombh2, om_m_early, ln10As, ns, tau):
    """
    Exact CAMB linear matter power spectrum P_m(k, z=0) (including 0.06 eV
    massive neutrino free streaming and baryon acoustic features) for an
    uncoupled LCDM reference sharing the exact early-universe parameters.
    """
    h = H0 / 100.0
    omch2 = om_m_early * (h ** 2) - ombh2
    p = camb.CAMBparams()
    p.set_cosmology(H0=H0, ombh2=ombh2, omch2=omch2, tau=tau, TCMB=T_CMB_WALL)
    p.InitPower.set_params(As=float(np.exp(ln10As) * 1e-10), ns=ns)
    p.set_matter_power(redshifts=[Z_INIT, 0.0], kmax=5.0)
    r = camb.get_results(p)
    kh, z_out, pk = r.get_matter_power_spectrum(minkh=1e-4, maxkh=5.0, npoints=300)
    idx_0 = int(np.argmin(np.abs(np.array(z_out) - 0.0)))
    sig8_camb_0 = float(r.get_sigma8()[-1])  # CAMB get_sigma8() orders high-z to low-z
    return kh, pk[idx_0], sig8_camb_0


def sigma8_from_pk_kh(kh, pk_h):
    x = kh * 8.0
    W = 3.0 * (np.sin(x) - x * np.cos(x)) / (x ** 3)
    sig2 = integrate.trapezoid((kh ** 2) * pk_h * (W ** 2), kh) / (2.0 * np.pi ** 2)
    return float(np.sqrt(sig2))


def build_background_splines(model_type, params, z_peak=1.86):
    x_grid = np.linspace(np.log(A_INIT), 0.0, 1000)
    a_grid = np.exp(x_grid)
    z_grid = 1.0 / a_grid - 1.0
    u_grid = -x_grid

    if model_type == "Flat_LCDM":
        om_m, H0 = params["om_m"], params["H0"]
        or0 = OMEGA_R_WALL / ((H0 / 100.0) ** 2)
        ol0 = 1.0 - om_m - or0
        E = np.sqrt(om_m * np.exp(-3.0 * x_grid) + or0 * np.exp(-4.0 * x_grid) + ol0)
        Om_m_phys = om_m * np.exp(-3.0 * x_grid) / (E ** 2)
        Om_v_phys = np.maximum(ol0 / (E ** 2), 1e-14)
        w_v = np.full_like(x_grid, -0.9999)
        dw_v = np.zeros_like(x_grid)
        gamma_Q = np.zeros_like(x_grid)
        b_mw = np.ones_like(x_grid)
        Om_m0_today = float(om_m)
    elif model_type == "w0waCDM":
        om_m, w0, wa, H0 = params["om_m"], params["w0"], params["wa"], params["H0"]
        or0 = OMEGA_R_WALL / ((H0 / 100.0) ** 2)
        ol0 = 1.0 - om_m - or0
        de_evol = (a_grid ** (-3.0 * (1.0 + w0 + wa))) * np.exp(-3.0 * wa * (1.0 - a_grid))
        E = np.sqrt(om_m * np.exp(-3.0 * x_grid) + or0 * np.exp(-4.0 * x_grid) + ol0 * de_evol)
        Om_m_phys = om_m * np.exp(-3.0 * x_grid) / (E ** 2)
        Om_v_phys = np.maximum(ol0 * de_evol / (E ** 2), 1e-14)
        w_v = w0 + wa * (1.0 - a_grid)
        dw_v = -wa * a_grid
        gamma_Q = np.zeros_like(x_grid)
        b_mw = np.ones_like(x_grid)
        Om_m0_today = float(om_m)
    else:
        om_m, s0, H0 = params["om_m"], params["s0"], params["H0"]
        bg = solve_ps_vd_ccbh(om_m, H0, s0, z_peak=z_peak, n_iter=6)
        E = np.interp(u_grid, _U_GRID, bg["E"])
        om_m_scaled = np.interp(u_grid, _U_GRID, bg["Om_m_z"])
        om_bh_grid = np.interp(u_grid, _U_GRID, bg["Om_bh_z"])
        k_eff_grid = np.interp(u_grid, _U_GRID, bg["k_eff"])

        Om_m_phys = om_m_scaled * np.exp(-3.0 * x_grid) / (E ** 2)
        Om_v_phys = np.maximum(om_bh_grid / (E ** 2), 1e-14)
        w_v = np.maximum(-0.9995, -k_eff_grid / 3.0)
        dw_v = np.gradient(w_v, x_grid)
        gamma_Q = np.maximum(0.0, -np.gradient(np.log(om_m_scaled), x_grid))

        # Parameter-free Mo & White (1996) Eulerian halo bias at virialization scale sigma_0:
        D_rat = linear_growth_ratio_approx(z_grid, om_m)
        nu_z = np.minimum(DELTA_C / (s0 * np.maximum(D_rat, 1e-4)), 4.5)
        b_mw = np.maximum(1.0, 1.0 + (nu_z ** 2 - 1.0) / DELTA_C)
        Om_m0_today = float(bg["Om_m0"])

    dlnE_dx = np.gradient(np.log(E), x_grid)
    calH = a_grid * (params["H0"] / C_KM_S) * E  # Mpc^-1
    return {
        "x": x_grid, "a": a_grid, "z": z_grid, "E": E, "dlnE": dlnE_dx,
        "calH": calH, "Om_m": Om_m_phys, "Om_v": Om_v_phys,
        "w_v": w_v, "dw_v": dw_v, "gamma_Q": gamma_Q, "b_mw": b_mw,
        "Om_m0_today": Om_m0_today,
    }


def solve_coupled_mode(spl, k_mpc, bias_mode="unbiased", cs2_vac=1.0, evolve_vac_perts=True):
    """
    Exact Newtonian-gauge relativistic perturbation system from z=49 to z=0.
      (0,0) Comoving Poisson equation:
        -kappa^2 * Phi = 1.5 * [Om_m*(delta_m - 3*u_m/kappa^2) + Om_v*(delta_v - 3*(1+w_v)*u_v/kappa^2)]
      (0,i) Momentum Einstein constraint:
        Phi' = -Phi + 1.5 * [Om_m*u_m + Om_v*(1+w_v)*u_v] / kappa^2.
    For deep sub-Jeans vacuum modes (cs_vac * kappa > 35), rapid acoustic waves
    average out (|delta_v| ~ (calH / cs*k)^2 |delta_m| < 10^-3 |delta_m|),
    avoiding unnecessary high-frequency acoustic timesteps while keeping exact
    near-horizon and super-horizon relativistic vacuum perturbations!
    """
    xg = spl["x"]
    calH_g, dlnE_g = spl["calH"], spl["dlnE"]
    Omm_g, Omv_g = spl["Om_m"], spl["Om_v"]
    wv_g, dwv_g = spl["w_v"], spl["dw_v"]
    gQ_g, bmw_g = spl["gamma_Q"], spl["b_mw"]
    cs_sqrt = np.sqrt(max(cs2_vac, 1e-8))

    def potential_and_deriv(x_val, dm, um, dv, uv):
        calH = float(np.interp(x_val, xg, calH_g))
        Omm = float(np.interp(x_val, xg, Omm_g))
        Omv = float(np.interp(x_val, xg, Omv_g))
        wv = float(np.interp(x_val, xg, wv_g))
        kap = k_mpc / calH
        kap2 = kap * kap
        active_vac = evolve_vac_perts and (cs_sqrt * kap <= 35.0)
        if not active_vac:
            dv, uv = 0.0, 0.0
        rhs_p = 1.5 * (Omm * (dm - 3.0 * um / kap2) + Omv * (dv - 3.0 * (1.0 + wv) * uv / kap2))
        Phi = -rhs_p / kap2
        dPhi = -Phi + 1.5 * (Omm * um + Omv * (1.0 + wv) * uv) / kap2
        return Phi, dPhi, kap, kap2, Omm, Omv, wv, active_vac

    def rhs(x_val, y):
        dm, um, dv, uv = y
        Phi, dPhi, kap, kap2, Omm, Omv, wv, active_vac = potential_and_deriv(x_val, dm, um, dv, uv)
        Psi = Phi
        dlnE = float(np.interp(x_val, xg, dlnE_g))
        gQ = float(np.interp(x_val, xg, gQ_g))
        b_f = float(np.interp(x_val, xg, bmw_g)) if bias_mode == "halo_biased" else 1.0

        ddm = -um + 3.0 * dPhi - gQ * ((b_f - 1.0) * dm + Psi)
        dum = -(2.0 + dlnE) * um + kap2 * Psi

        if not active_vac or Omv < 1e-7:
            return [ddm, dum, -2.0 * dv, -2.0 * uv]

        dwv = float(np.interp(x_val, xg, dwv_g))
        one_p_w = max(1.0 + wv, 5e-4)
        gV = min(gQ * (Omm / max(Omv, 1e-10)), 40.0)
        Pi_v = cs2_vac * dv + ((cs2_vac - wv) * (3.0 * one_p_w - gV) + dwv) * (uv / kap2)

        ddv = -one_p_w * (uv - 3.0 * dPhi) - 3.0 * (Pi_v - wv * dv) + gV * (b_f * dm - dv + Psi)
        duv = -(2.0 - 3.0 * wv + dlnE) * uv - (dwv / one_p_w) * uv \
              + (kap2 / one_p_w) * Pi_v + kap2 * Psi + (gV / one_p_w) * (um - one_p_w * uv)
        return [ddm, dum, ddv, duv]

    # Exact growing-mode initial velocity at z=49: f_i ~ Om_m(z=49)^0.55
    f_init = float(Omm_g[0] ** 0.55)
    y0 = [1.0, -f_init, 0.0, 0.0]
    sol = integrate.solve_ivp(rhs, (xg[0], xg[-1]), y0, t_eval=xg, method="RK45", rtol=1e-7, atol=1e-9)

    dm_arr, um_arr, dv_arr, uv_arr = sol.y
    Phi_arr = np.empty_like(xg)
    dPhi_ein = np.empty_like(xg)
    for i, xv in enumerate(xg):
        Phi_i, dPhi_i, *_ = potential_and_deriv(xv, dm_arr[i], um_arr[i], dv_arr[i], uv_arr[i])
        Phi_arr[i] = Phi_i
        dPhi_ein[i] = dPhi_i

    dPhi_num = np.gradient(Phi_arr, xg)
    mid = slice(20, -20)
    bianchi_rel_err = float(np.max(np.abs(dPhi_num[mid] - dPhi_ein[mid])) / np.max(np.abs(Phi_arr[mid])))
    f_vel = -um_arr / dm_arr
    return {
        "dm": dm_arr, "um": um_arr, "dv": dv_arr, "uv": uv_arr,
        "Phi": Phi_arr, "dPhi": dPhi_ein, "f_vel": f_vel,
        "bianchi_rel_err": bianchi_rel_err,
    }


def evaluate_full_perturbation_model(label, model_type, params, z_peak=1.86, bias_mode="unbiased",
                                     cs2_vac=1.0, evolve_vac_perts=True, isw_norm_ref=None):
    spl = build_background_splines(model_type, params, z_peak=z_peak)
    # Also build uncoupled Flat_LCDM baseline with the EXACT same early-universe parameters
    # to anchor P(k, z=0) including exact CAMB 0.06 eV neutrino free-streaming:
    spl_base = build_background_splines("Flat_LCDM", params)
    kh, pk0_camb_base, sig8_0_camb_base = camb_base_lcdm_pk(
        params["H0"], params["ombh2"], params["om_m"], params["ln10As"], params["ns"], params["tau"]
    )
    h = params["H0"] / 100.0

    kh_sample = np.geomspace(1e-3, 1.0, 16)
    ratio_z0 = np.empty_like(kh_sample)
    idx_piv = int(np.argmin(np.abs(kh_sample - 0.15)))
    idx_isw = int(np.argmin(np.abs(kh_sample - 0.015)))
    sol_piv = None
    sol_isw = None
    max_bianchi = 0.0

    for ik, kh_v in enumerate(kh_sample):
        k_mpc = kh_v * h
        s_mod = solve_coupled_mode(spl, k_mpc, bias_mode=bias_mode, cs2_vac=cs2_vac, evolve_vac_perts=evolve_vac_perts)
        s_bas = solve_coupled_mode(spl_base, k_mpc, bias_mode="unbiased", cs2_vac=1.0, evolve_vac_perts=False)
        ratio_z0[ik] = s_mod["dm"][-1] / s_bas["dm"][-1]
        # Check Bianchi on smooth/super-Jeans modes (no piecewise cutoff jump)
        if not evolve_vac_perts or (np.sqrt(cs2_vac) * (k_mpc / spl["calH"][-1]) <= 30.0):
            max_bianchi = max(max_bianchi, s_mod["bianchi_rel_err"])
        if ik == idx_piv:
            sol_piv = s_mod
        if ik == idx_isw:
            sol_isw = s_mod

    ratio_interp = np.interp(np.log(kh), np.log(kh_sample), ratio_z0)
    pk_0_coupled = pk0_camb_base * (ratio_interp ** 2)
    sig8_0 = sigma8_from_pk_kh(kh, pk_0_coupled)

    S8_phys = sig8_0 * np.sqrt(spl["Om_m0_today"] / 0.3)
    S8_early_def = sig8_0 * np.sqrt(params["om_m"] / 0.3)

    z_asc = spl["z"][::-1]
    dm_asc = sol_piv["dm"][::-1]
    fvel_asc = sol_piv["f_vel"][::-1]
    fs8_curve = fvel_asc * sig8_0 * (dm_asc / dm_asc[0])

    fs8_sdss = np.interp(RSD_Z, z_asc, fs8_curve)
    chi2_rsd_sdss = float(np.sum(((RSD_FS8 - fs8_sdss) / RSD_ERR) ** 2))

    fs8_desi = np.interp(DESI_FS_Z, z_asc, fs8_curve)
    chi2_rsd_desi = float(np.sum(((DESI_FS_OBS - fs8_desi) / DESI_FS_ERR) ** 2))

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

    tot_growth_chi2 = chi2_rsd_sdss + chi2_rsd_desi + chi2_des + chi2_kids + chi2_hsc + chi2_isw

    return {
        "label": label,
        "sigma8_0": round(sig8_0, 5),
        "sigma8_0_uncoupled_camb_check": round(sig8_0_camb_base, 5),
        "Om_m0_today": round(spl["Om_m0_today"], 5),
        "S8_phys": round(S8_phys, 5),
        "S8_early_def": round(S8_early_def, 5),
        "chi2_SDSS_RSD_8pt": round(chi2_rsd_sdss, 3),
        "chi2_DESI_FS_RSD_6pt": round(chi2_rsd_desi, 3),
        "chi2_DES_Y3": round(chi2_des, 3),
        "chi2_KiDS_1000": round(chi2_kids, 3),
        "chi2_HSC_Y3": round(chi2_hsc, 3),
        "A_ISW_rel_LCDM": round(A_isw, 4),
        "chi2_ISW": round(chi2_isw, 3),
        "tot_structure_chi2_18pt": round(tot_growth_chi2, 3),
        "bianchi_max_rel_err": max_bianchi,
        "I_isw_raw": I_isw,
        "z_curve": [round(float(z), 4) for z in z_asc[::20]],
        "fs8_curve": [round(float(v), 5) for v in fs8_curve[::20]],
        "b_mw_z0_z2": [round(float(spl["b_mw"][-1]), 3), round(float(np.interp(2.0, z_asc, spl["b_mw"][::-1])), 3)],
    }


def main():
    t0 = time.time()
    with open("results/task16_union3_and_full_camb_joint.json") as f:
        t16 = json.load(f)["full_camb_joint_6probe"]

    p_lcdm = t16["Flat_LCDM"]["params"]
    par_lcdm = {"om_m": p_lcdm[0], "H0": p_lcdm[1], "ombh2": p_lcdm[2], "ln10As": p_lcdm[3], "ns": p_lcdm[4], "tau": p_lcdm[5]}

    p_cpl = t16["w0waCDM"]["params"]
    par_cpl = {"om_m": p_cpl[0], "w0": p_cpl[1], "wa": p_cpl[2], "H0": p_cpl[3], "ombh2": p_cpl[4], "ln10As": p_cpl[5], "ns": p_cpl[6], "tau": p_cpl[7]}

    p_md = t16["PS_VD_CCBH_MD14"]["params"]
    par_md = {"om_m": p_md[0], "s0": p_md[1], "H0": p_md[2], "ombh2": p_md[3], "ln10As": p_md[4], "ns": p_md[5], "tau": p_md[6]}

    p_hi = t16["PS_VD_CCBH_hiZ"]["params"]
    par_hi = {"om_m": p_hi[0], "s0": p_hi[1], "H0": p_hi[2], "ombh2": p_hi[3], "ln10As": p_hi[4], "ns": p_hi[5], "tau": p_hi[6]}

    print("=== Task 22: Exact Relativistic Covariant Interacting Perturbations (Q^mu = Q u^mu_{(m)}) ===")
    res_lcdm = evaluate_full_perturbation_model("Flat_LCDM", "Flat_LCDM", par_lcdm, evolve_vac_perts=False)
    isw_ref = res_lcdm["I_isw_raw"]
    res_lcdm["A_ISW_rel_LCDM"] = 1.0

    cal_err = abs(res_lcdm["sigma8_0"] - res_lcdm["sigma8_0_uncoupled_camb_check"]) / res_lcdm["sigma8_0_uncoupled_camb_check"]
    print(f"  [Calibration] Flat_LCDM ODE sigma8_0 = {res_lcdm['sigma8_0']:.5f} vs CAMB = {res_lcdm['sigma8_0_uncoupled_camb_check']:.5f} (rel err = {cal_err:.2e}, Bianchi err = {res_lcdm['bianchi_max_rel_err']:.2e})")

    configs = [
        ("w0waCDM_PPF", "w0waCDM", par_cpl, 1.86, "unbiased", 1.0, False),
        ("MD14_covariant_unbiased_cs1", "PS", par_md, 1.86, "unbiased", 1.0, True),
        ("MD14_covariant_halobiased_cs1", "PS", par_md, 1.86, "halo_biased", 1.0, True),
        ("MD14_covariant_halobiased_cs0p01", "PS", par_md, 1.86, "halo_biased", 0.01, True),
        ("hiZ_covariant_unbiased_cs1", "PS", par_hi, 3.50, "unbiased", 1.0, True),
        ("hiZ_covariant_halobiased_cs1", "PS", par_hi, 3.50, "halo_biased", 1.0, True),
        ("hiZ_covariant_halobiased_cs0p01", "PS", par_hi, 3.50, "halo_biased", 0.01, True),
    ]

    models_out = {"Flat_LCDM": res_lcdm}
    chi2_base = res_lcdm["tot_structure_chi2_18pt"]
    print(f"  [{'Flat_LCDM':32s}] sig8={res_lcdm['sigma8_0']:.4f} | S8={res_lcdm['S8_phys']:.4f} | SDSS={res_lcdm['chi2_SDSS_RSD_8pt']:5.2f} | DESI_FS={res_lcdm['chi2_DESI_FS_RSD_6pt']:5.2f} | WL(DES/KiDS/HSC)={res_lcdm['chi2_DES_Y3']:.2f}/{res_lcdm['chi2_KiDS_1000']:.2f}/{res_lcdm['chi2_HSC_Y3']:.2f} | A_ISW={res_lcdm['A_ISW_rel_LCDM']:.3f} | tot_18pt={chi2_base:5.2f}")

    for lbl, mtype, par, zp, bmode, cs2, ev_vac in configs:
        r = evaluate_full_perturbation_model(lbl, mtype, par, z_peak=zp, bias_mode=bmode,
                                             cs2_vac=cs2, evolve_vac_perts=ev_vac, isw_norm_ref=isw_ref)
        r["delta_structure_chi2_vs_LCDM"] = round(r["tot_structure_chi2_18pt"] - chi2_base, 3)
        base_t16_key = "w0waCDM" if mtype == "w0waCDM" else ("PS_VD_CCBH_hiZ" if zp > 2.5 else "PS_VD_CCBH_MD14")
        grand_2099 = t16[base_t16_key]["tot_chi2"] + r["tot_structure_chi2_18pt"]
        lcdm_2099 = t16["Flat_LCDM"]["tot_chi2"] + chi2_base
        r["grand_2099pt_chi2"] = round(float(grand_2099), 2)
        r["delta_grand_2099pt_chi2_vs_LCDM"] = round(float(grand_2099 - lcdm_2099), 2)
        models_out[lbl] = r
        print(f"  [{lbl:32s}] sig8={r['sigma8_0']:.4f} | S8={r['S8_phys']:.4f} | SDSS={r['chi2_SDSS_RSD_8pt']:5.2f} | DESI_FS={r['chi2_DESI_FS_RSD_6pt']:5.2f} | WL={r['chi2_DES_Y3']:.2f}/{r['chi2_KiDS_1000']:.2f}/{r['chi2_HSC_Y3']:.2f} | A_ISW={r['A_ISW_rel_LCDM']:.3f} | tot_18pt={r['tot_structure_chi2_18pt']:5.2f} (d2099={r['delta_grand_2099pt_chi2_vs_LCDM']:+6.2f})")

    out = {
        "calibration_rel_err_vs_camb_sigma8": cal_err,
        "lcdm_grand_2099pt_chi2": round(float(t16["Flat_LCDM"]["tot_chi2"] + chi2_base), 2),
        "models": models_out,
        "elapsed_s": round(time.time() - t0, 2),
    }
    with open("results/task22_covariant_interacting_perturbations.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved results/task22_covariant_interacting_perturbations.json in {out['elapsed_s']:.1f}s.")


if __name__ == "__main__":
    main()
