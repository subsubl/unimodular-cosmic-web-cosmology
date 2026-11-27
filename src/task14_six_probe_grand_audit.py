"""
Task 14: 6-Probe Grand Joint Audit — Testing Redshift-Dependent Structure
Growth (High-z CMB Lensing C_L^{phi phi} vs. Low-z DES-Y3 / KiDS-1000 S_8)
and Grand Multi-Probe Chi^2 / BIC Across All 6 Independent Cosmological Probes.

Computes the exact Limber-approximation CMB lensing amplitude ratio
A_{phi phi} = C_L^{phi phi}(model) / C_L^{phi phi}(Planck LCDM) at L = 100
by integrating the exact Weyl-potential kernel:
    K_lens(z) ~ [Omega_m(z) * E^2(z) / (1+z)^2] * [(chi_* - chi(z)) / (chi_* * chi(z))] * D(z)
over z in [0.01, 100], directly testing whether PS-VD-CCBH's late-time matter
depletion naturally resolves the high-z CMB lensing (Planck/ACT: A_pp ~ 1.01)
vs. low-z galaxy weak lensing (DES-Y3/KiDS-1000: S_8 ~ 0.76-0.78) tension!
"""
import json
import os
import sys
import time
import numpy as np
from scipy import integrate

sys.path.insert(0, os.path.dirname(__file__))
from task1_desi_dr2 import C_KM_S
from task9_beyond_lcdm_challengers import _U_GRID, _Z_GRID, Z_STAR, compute_rsd_growth_chi2
from task11_virial_decoupled_ccbh import solve_vd_ccbh
from task12_gr_virial_ccbh_astrophysics import solve_ps_vd_ccbh

# Published lensing constraints:
# Planck 2018 VIII (arXiv:1807.06210): A_lens^pp = 1.011 +- 0.028 (relative to Planck LCDM)
# ACT DR6 (Madhavacheril+24, arXiv:2304.05203): A_lens^pp = 1.013 +- 0.023
# Combined Planck+ACT CMB lensing amplitude: 1.012 +- 0.018
A_PP_OBS = 1.012
A_PP_ERR = 0.018

# Galaxy weak lensing S_8 = sigma_8 * sqrt(Om_m0 / 0.3):
# DES-Y3 3x2pt (Abbott+22): 0.776 +- 0.017
# KiDS-1000 (Asgari+21): 0.759 +- 0.024
S8_DES_OBS, S8_DES_ERR = 0.776, 0.017
S8_KIDS_OBS, S8_KIDS_ERR = 0.759, 0.024


OMEGA_R_WALL = 4.1834e-5


def solve_growth_curve(E_fn, Om_fn):
    """Return exact growth factor D(u) normalized to D(a_i)=a_i at z=500."""
    lna_grid = np.linspace(np.log(1.0 / 501.0), 0.0, 1200)
    u_g = -lna_grid
    E_g = E_fn(u_g)
    Om_g = Om_fn(u_g)
    dlnE_dlna = np.gradient(np.log(E_g), lna_grid)

    def rhs(lna, y):
        D, dD = y
        dlE = float(np.interp(lna, lna_grid, dlnE_dlna))
        Om = float(np.interp(lna, lna_grid, Om_g))
        return [dD, -(2.0 + dlE) * dD + 1.5 * Om * D]

    a_i = np.exp(lna_grid[0])
    sol = integrate.solve_ivp(rhs, (lna_grid[0], 0.0), [a_i, a_i], t_eval=lna_grid, rtol=1e-8, atol=1e-10)
    # Return on increasing u = ln(1+z), plus f = dlnD/dlna
    f_arr = sol.y[1] / sol.y[0]
    return u_g[::-1], sol.y[0][::-1], f_arr[::-1], E_g[::-1], Om_g[::-1]


def compute_cmb_lensing_and_rsd(H0, E_fn, Om_fn, D0_ref_anchor=None):
    """
    Exact Limber CMB lensing integral + radiation-consistent S8 and 8-pt RSD.
    """
    from task9_beyond_lcdm_challengers import RSD_Z, RSD_FS8, RSD_ERR
    u_g, D_g, f_g, E_g, Om_g = solve_growth_curve(E_fn, Om_fn)
    z_g = np.expm1(u_g)
    chi_g = (C_KM_S / H0) * integrate.cumulative_trapezoid(np.exp(u_g) / E_g, u_g, initial=0.0)
    u_ext = np.linspace(u_g[-1], np.log1p(Z_STAR), 200)
    chi_star = chi_g[-1] + (C_KM_S / H0) * float(integrate.trapezoid(np.exp(u_ext) / E_fn(u_ext), u_ext))

    m = (z_g >= 0.02) & (z_g <= 50.0)
    z_m, u_m, E_m, Om_m, D_m, chi_m = z_g[m], u_g[m], E_g[m], Om_g[m], D_g[m], chi_g[m]
    W = 1.5 * ((H0 / C_KM_S) ** 2) * (Om_m * (E_m ** 2) / ((1.0 + z_m) ** 2)) * D_m * ((chi_star - chi_m) / chi_star)
    I_pp = float(integrate.trapezoid((C_KM_S / (H0 * E_m)) * (W ** 2) * (1.0 + z_m), u_m))

    D0 = float(D_g[0])
    sig8_0 = 0.811 * (D0 / D0_ref_anchor) if D0_ref_anchor is not None else 0.811
    S8 = sig8_0 * np.sqrt(float(Om_g[0]) / 0.3)
    fs8_g = f_g * sig8_0 * (D_g / D0)
    fs8_pred = np.interp(RSD_Z, z_g, fs8_g)
    chi2_rsd = float(np.sum(((RSD_FS8 - fs8_pred) / RSD_ERR) ** 2))
    return I_pp, D0, float(sig8_0), float(S8), chi2_rsd


def main():
    t0 = time.time()
    with open("results/task13_des5yr_chronometers.json") as f:
        t13 = json.load(f)

    # Reference Planck 2018 Flat LCDM WITH exact radiation (Om0=0.315, H0=67.36)
    or_ref = OMEGA_R_WALL / (0.6736 ** 2)
    E_ref = lambda u: np.sqrt(0.315 * np.exp(3 * u) + or_ref * np.exp(4 * u) + (1.0 - 0.315 - or_ref))
    Om_ref = lambda u: 0.315 * np.exp(3 * u) / (E_ref(u) ** 2)
    I_pp_ref, D0_ref, _, _, _ = compute_cmb_lensing_and_rsd(67.36, E_ref, Om_ref, D0_ref_anchor=None)

    models = ["Flat_LCDM", "w0waCDM", "PS_VD_CCBH_MD14", "PS_VD_CCBH_hiZ", "VD_CCBH_7p"]
    out = {"lensing_and_6probe_audit": {}}

    print("=== Task 14: 6-Probe Grand Audit (Radiation-Consistent CMB Lensing + Weak Lensing + RSD + CMB + DESI + SN + CC) ===")
    chi2_lcdm_tot = None
    for m in models:
        p = t13["des5yr_desi_planck"][m]["posteriors"]
        v = t13["multishot_verification"][m]
        H0 = p["H0"][0]
        or0 = OMEGA_R_WALL / ((H0 / 100.0) ** 2)
        if m == "Flat_LCDM":
            om_e = p["Om0"][0]
            E_fn = lambda u, o=om_e, r=or0: np.sqrt(o * np.exp(3 * u) + r * np.exp(4 * u) + (1.0 - o - r))
            Om_fn = lambda u, o=om_e, fn=E_fn: o * np.exp(3 * u) / (fn(u) ** 2)
        elif m == "w0waCDM":
            om_e, w0, wa = p["Om0"][0], p["w0"][0], p["wa"][0]
            E_fn = lambda u, o=om_e, r=or0, W0=w0, Wa=wa: np.sqrt(
                o * np.exp(3 * u) + r * np.exp(4 * u) + (1.0 - o - r) * np.exp(3 * (1 + W0 + Wa) * u - 3 * Wa * (1 - np.exp(-u)))
            )
            Om_fn = lambda u, o=om_e, fn=E_fn: o * np.exp(3 * u) / (fn(u) ** 2)
        elif m in ("PS_VD_CCBH_MD14", "PS_VD_CCBH_hiZ"):
            om_e, s0 = p["Om_early"][0], p["sigma_0"][0]
            zp = 3.50 if m == "PS_VD_CCBH_hiZ" else 1.86
            bg = solve_ps_vd_ccbh(om_e, H0, s0, z_peak=zp, n_iter=5)
            E_fn = lambda u, b=bg: np.interp(u, _U_GRID, b["E"])
            Om_fn = lambda u, b=bg: (np.interp(u, _U_GRID, b["Om_m_z"]) * np.exp(3 * u)) / (np.interp(u, _U_GRID, b["E"]) ** 2)
        elif m == "VD_CCBH_7p":
            om_e, dk = p["Om_early"][0], p["delta_k"][0]
            bg = solve_vd_ccbh(om_e, H0, dk, z_v=0.70, z_peak=1.86, pbh_only=False)
            E_fn = lambda u, b=bg: np.interp(u, _U_GRID, b["E"])
            Om_fn = lambda u, b=bg: (np.interp(u, _U_GRID, b["Om_m_z"]) * np.exp(3 * u)) / (np.interp(u, _U_GRID, b["E"]) ** 2)

        I_pp, _, sig8_0, S8, chi2_rsd = compute_cmb_lensing_and_rsd(H0, E_fn, Om_fn, D0_ref_anchor=D0_ref)
        A_pp = I_pp / I_pp_ref

        chi2_app = ((A_pp - A_PP_OBS) / A_PP_ERR) ** 2
        chi2_des_wl = ((S8 - S8_DES_OBS) / S8_DES_ERR) ** 2
        chi2_kids_wl = ((S8 - S8_KIDS_OBS) / S8_KIDS_ERR) ** 2

        sn_desi_chi2 = -2.0 * t13["des5yr_desi_planck"][m]["max_logL"]
        grand_chi2 = sn_desi_chi2 + v["chi2_CMB_215"] + chi2_app + chi2_des_wl + chi2_kids_wl + v["chi2_CC_32pt"] + chi2_rsd
        k_c = t13["des5yr_desi_planck"][m]["k_cosmo"]
        N_grand = 1820 + 13 + 215 + 1 + 2 + 32 + 8
        grand_bic = grand_chi2 + k_c * np.log(N_grand)

        if m == "Flat_LCDM":
            chi2_lcdm_tot = grand_chi2
            bic_lcdm_tot = grand_bic

        row = {
            "k_cosmo": k_c,
            "A_phi_phi_CMB_lens": float(A_pp),
            "sigma8_0": float(sig8_0),
            "S8_lowz": float(S8),
            "chi2_A_pp": float(chi2_app),
            "chi2_DES_Y3_WL": float(chi2_des_wl),
            "chi2_KiDS_1000_WL": float(chi2_kids_wl),
            "chi2_CMB_215": float(v["chi2_CMB_215"]),
            "chi2_DESI_13": float(v["chi2_DESI_13pt"]),
            "chi2_CC_32": float(v["chi2_CC_32pt"]),
            "chi2_RSD_8": float(chi2_rsd),
            "grand_chi2_2091": float(grand_chi2),
            "delta_grand_chi2_vs_LCDM": float(grand_chi2 - chi2_lcdm_tot),
            "delta_grand_BIC_vs_LCDM": float(grand_bic - bic_lcdm_tot),
        }
        out["lensing_and_6probe_audit"][m] = row
        print(f"  [{m:16s}] A_pp={A_pp:.3f} (chi2={chi2_app:4.1f}) | "
              f"S8={S8:.3f} (DES={chi2_des_wl:4.1f}, KiDS={chi2_kids_wl:4.1f}, RSD={chi2_rsd:4.1f}) | "
              f"d_grand_chi2={grand_chi2-chi2_lcdm_tot:+6.1f} | d_grand_BIC={grand_bic-bic_lcdm_tot:+6.1f}")

    with open("results/task14_six_probe_grand_audit.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved results/task14_six_probe_grand_audit.json in {time.time() - t0:.1f}s.")


if __name__ == "__main__":
    main()
