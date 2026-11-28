"""
Generate Figure 11: Task 20 Point-Mass Lensing Exclusion & Task 21 Rival-Model Graveyard —
  Panel A: Combined DES-SN5YR + Pantheon+ (2,651 SNe) Delta chi^2(alpha_compact) exclusion
  Panel B: Einstein radius R_E(M) vs. SN Ia photosphere R_SN = 10^15 cm (viable vs. excluded mass regimes)
  Panel C: Task 21 Rival-Model Graveyard (symlog Delta BIC across DES-SN5YR & Pantheon+ joint fits)
  Panel D: Why virialization-thawing w_eff(z) beats freezing/constant-w/DGP rivals
"""
import json
import os
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, "src")
from task9_beyond_lcdm_challengers import _U_GRID, _Z_GRID
from task12_gr_virial_ccbh_astrophysics import solve_ps_vd_ccbh
from task21_rival_models_shootout import solve_dgp_background, solve_gcg_unified_background


def main():
    with open("results/task20_compact_object_lensing_audit.json") as f:
        t20 = json.load(f)
    with open("results/task21_rival_models_shootout.json") as f:
        t21 = json.load(f)

    plt.rcParams.update({
        "font.size": 9.4,
        "axes.labelsize": 10.4,
        "axes.titlesize": 10.9,
        "legend.fontsize": 7.9,
        "figure.dpi": 200,
    })

    fig, axes = plt.subplots(2, 2, figsize=(13.4, 9.5), gridspec_kw={"hspace": 0.31, "wspace": 0.25})
    axA, axB = axes[0, 0], axes[0, 1]
    axC, axD = axes[1, 0], axes[1, 1]

    # ------------------------------------------------------------------
    # Panel A: SN Ia Point-Mass Lensing Exclusion Curve (Task 20)
    # ------------------------------------------------------------------
    l_specs = [
        ("PS_VD_CCBH_MD14", r"PS-VD-CCBH MD14 ($95\% < 0.13,\ 12.1\sigma$)", "#d62728", "-", "o"),
        ("PS_VD_CCBH_hiZ", r"PS-VD-CCBH high-$z$ ($95\% < 0.14,\ 11.9\sigma$)", "#9467bd", "-", "s"),
        ("PBH_DM_f1", r"PBH Dark Matter ($f_{\rm PBH}<0.13,\ 12.0\sigma$)", "#1f77b4", "--", "^"),
    ]
    for key, lbl, col, ls, mk in l_specs:
        sc = t20["part20c_sn_lensing_audit"][key]["trimmed_0p8mag"]["Combined"]["scan"]
        a_v = [s["alpha"] for s in sc]
        dc_v = [s["delta_chi2"] for s in sc]
        axA.plot(a_v, dc_v, color=col, ls=ls, marker=mk, ms=4.8, lw=2.1, label=lbl)

    axA.axhline(3.84, color="#2ca02c", ls=":", lw=1.2, label=r"$95\%$ CL ($\Delta\chi^2 = 3.84$)")
    axA.axhline(25.0, color="#555555", ls="--", lw=1.1, label=r"$5\sigma$ exclusion ($\Delta\chi^2 = 25$)")
    axA.axvspan(0.14, 1.0, color="#fee2e2", alpha=0.45)
    axA.text(0.75, 38.0, "Discrete Point-Lens Carrier\nExcluded at $12\\sigma$ ($M \\geq 10^{-3} M_\\odot$)",
             ha="center", va="center", fontsize=8.3, fontweight="bold", color="#991b1b",
             bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#dc2626", alpha=0.95))
    axA.set_xlim(0.0, 1.02)
    axA.set_ylim(-4.0, 158.0)
    axA.set_xlabel(r"Point-Lens Compact Fraction $\alpha_{\rm compact}$ (or $f_{\rm PBH}$)")
    axA.set_ylabel(r"$\Delta\chi^2$ vs. Smooth Field (DES-SN5YR + Pantheon+)")
    axA.set_title("A. Real SN Ia Lensing Skewness Exclusion (2,651 SNe)")
    axA.grid(True, alpha=0.25, ls=":")
    axA.legend(loc="upper left", frameon=True, framealpha=0.95)

    # ------------------------------------------------------------------
    # Panel B: Carrier Mass-Scale Regime Map (R_E vs R_SN)
    # ------------------------------------------------------------------
    M_arr = np.geomspace(1e-7, 1e5, 300)
    RE_1 = t20["part20d_census_and_xray"]["R_E_1Msun_zl0p5_zs1p0_cm"]
    R_SN = t20["part20d_census_and_xray"]["R_SN_Ia_photosphere_cm"]
    M_crit = t20["part20d_census_and_xray"]["M_crit_finite_source_Msun"]
    RE_arr = RE_1 * np.sqrt(M_arr)

    axB.axvspan(1e-7, M_crit, color="#dcfce7", alpha=0.65, label=r"Viable Microscopic / Smooth ($R_E < R_{\rm SN}$)")
    axB.axvspan(M_crit, 1e5, color="#fee2e2", alpha=0.55, label=r"Point-Lens Excluded ($R_E > R_{\rm SN},\ 12\sigma$)")
    axB.loglog(M_arr, RE_arr, color="#1e3a8a", lw=2.3, label=r"Einstein Radius $R_E(M)$ ($z_l=0.5, z_s=1$)")
    axB.axhline(R_SN, color="#222222", ls="--", lw=1.3, label=r"SN Ia Photosphere $R_{\rm SN} = 10^{15}\ {\rm cm}$")
    axB.axvline(M_crit, color="#dc2626", ls=":", lw=1.4)

    # Mark astrophysicalstellar/IMBH seeds
    m_md = t20["part20d_census_and_xray"]["PS_VD_CCBH_MD14"]["M_z0_from_20Msun_field_seed_Msun"]
    m_hi = t20["part20d_census_and_xray"]["PS_VD_CCBH_hiZ"]["M_z0_from_20Msun_field_seed_Msun"]
    axB.scatter([m_md, m_hi], [RE_1 * np.sqrt(m_md), RE_1 * np.sqrt(m_hi)],
                color=["#d62728", "#9467bd"], s=52, zorder=6)
    axB.annotate(f"Amplified $20 M_\\odot$ seeds\n({m_md:.0f}–{m_hi:.0f} $M_\\odot$)",
                 xy=(m_md, RE_1 * np.sqrt(m_md)), xytext=(0.08, 3e18),
                 arrowprops=dict(arrowstyle="->", color="#444444", lw=1.0),
                 fontsize=8.0, bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#991b1b", alpha=0.92))
    axB.text(2e-6, 4e16, f"$M_{{\\rm crit}} \\approx 10^{{-3}} M_\\odot$\nSub-planetary PBHs\nor Smooth Condensate",
             fontsize=8.0, color="#14532d", fontweight="bold",
             bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#16a34a", alpha=0.92))

    axB.set_xlim(1e-7, 1e5)
    axB.set_ylim(3e12, 2e19)
    axB.set_xlabel(r"Individual Carrier Mass $M$ [$M_\odot$]")
    axB.set_ylabel(r"Einstein Radius $R_E$ [cm]")
    axB.set_title("B. Finite-Source Threshold & Surviving Carrier Regimes")
    axB.grid(True, which="major", alpha=0.25, ls=":")
    axB.legend(loc="lower right", frameon=True, framealpha=0.95, fontsize=7.6)

    # ------------------------------------------------------------------
    # Panel C: Task 21 Rival-Model Graveyard (symlog Delta BIC)
    # ------------------------------------------------------------------
    order_m = [
        ("PS_VD_CCBH_MD14", "PS-VD-CCBH MD14 ($\\Lambda=0, k=3$)"),
        ("PS_VD_CCBH_hiZ", "PS-VD-CCBH high-$z$ ($\\Lambda=0, k=3$)"),
        ("w0waCDM_CPL", "$w_0 w_a$CDM ($k=4$, phantom)"),
        ("oLCDM_curved", "Curved $o\\Lambda$CDM ($k=3$)"),
        ("wCDM_const_w", "Constant-$w$ $w$CDM ($k=3$)"),
        ("GCG_unified", "Unified Chaplygin Gas ($\\Lambda=0, k=3$)"),
        ("CCBH_univ_k3", "Unvirialized $k=3$ CCBH ($\\Lambda=0, k=2$)"),
        ("Rh_ct_late_only", "$R_h = ct$ Coasting ($\\Lambda=0$, late-only)"),
        ("DGP_self_accel", "Self-Accelerating DGP ($\\Lambda=0, k=2$)"),
        ("oCDM_no_Lambda", "Open $o$CDM ($\\Lambda=0, k=2$)"),
    ]
    y = np.arange(len(order_m))
    h = 0.36
    dbic_des = [t21["DES5YR_joint"][k]["delta_BIC_vs_LCDM"] for k, _ in order_m]
    dbic_pp = [t21["PantheonPlus_joint"][k]["delta_BIC_vs_LCDM"] for k, _ in order_m]

    axC.barh(y - h / 2, dbic_des, height=h, color="#d62728", alpha=0.90, label="DES-SN5YR + DESI + Planck + CC")
    axC.barh(y + h / 2, dbic_pp, height=h, color="#1f77b4", alpha=0.88, label="Pantheon+ + DESI + Planck + CC")
    axC.axvline(0.0, color="#222222", lw=1.2)
    axC.axvspan(-30.0, 0.0, color="#dcfce7", alpha=0.40)
    axC.set_xscale("symlog", linthresh=10.0)
    axC.set_yticks(y)
    axC.set_yticklabels([lbl for _, lbl in order_m], fontsize=8.0)
    axC.invert_yaxis()
    axC.set_xlim(-30.0, 1.2e5)
    axC.set_xlabel(r"$\Delta{\rm BIC}$ vs. Flat $\Lambda$CDM (symlog scale; $<0$ beats $\Lambda$CDM)")
    axC.set_title("C. Rival-Model Shootout Across Both Supernova Surveys")
    axC.grid(True, axis="x", alpha=0.25, ls=":")
    axC.legend(loc="lower right", frameon=True, framealpha=0.95, fontsize=7.6)

    # ------------------------------------------------------------------
    # Panel D: Exact Analytic Dark-Sector w_eff(z) — Thawing vs. Freezing
    # ------------------------------------------------------------------
    z_pl = np.linspace(0.0, 2.8, 300)
    u_pl = np.log1p(z_pl)

    def calc_ps_weff(bg, om_m_early):
        # Exact analytic continuity identity:
        # d(Om_DE_eff)/du = (3 - k_eff)*Om_BH - 3*(om_m_early - Om_m)*(1+z)^3
        delta_om = om_m_early - bg["Om_m_z"]
        z1_3 = (1.0 + _Z_GRID) ** 3
        om_de = bg["Om_bh_z"] - delta_om * z1_3
        dom_du = (3.0 - bg["k_eff"]) * bg["Om_bh_z"] - 3.0 * delta_om * z1_3
        w_grid = -1.0 + dom_du / (3.0 * np.maximum(om_de, 1e-8))
        return np.interp(u_pl, _U_GRID, w_grid)

    # PS-VD-CCBH MD14 & hiZ from Task 21 DES5YR best fits
    p_md = t21["DES5YR_joint"]["PS_VD_CCBH_MD14"]["cosmo_params"]
    bg_md = solve_ps_vd_ccbh(p_md[0], p_md[2], p_md[1], z_peak=1.86, n_iter=6)
    w_md = calc_ps_weff(bg_md, p_md[0])

    p_hi = t21["DES5YR_joint"]["PS_VD_CCBH_hiZ"]["cosmo_params"]
    bg_hi = solve_ps_vd_ccbh(p_hi[0], p_hi[2], p_hi[1], z_peak=3.50, n_iter=6)
    w_hi = calc_ps_weff(bg_hi, p_hi[0])

    # Exact analytic DGP self-accelerating w_eff(z) = -1 + Om_m0*(1+z)^3 / [2 E (E - sqrt(Om_rc))]
    p_dgp = t21["DES5YR_joint"]["DGP_self_accel"]["cosmo_params"]
    om_dgp = p_dgp[0]
    sq_rc = 0.5 * (1.0 - om_dgp)
    E_dgp = np.sqrt(om_dgp * ((1.0 + z_pl) ** 3) + sq_rc ** 2) + sq_rc
    w_dgp = -1.0 + (om_dgp * ((1.0 + z_pl) ** 3)) / (2.0 * E_dgp * (E_dgp - sq_rc))

    # Exact analytic Unified Chaplygin Gas w_UDM(z) = -As / [As + (1 - As)*(1+z)^(3*(1+alpha))]
    # (effective dark-energy component relative to high-z dust limit):
    p_gcg = t21["DES5YR_joint"]["GCG_unified"]["cosmo_params"]
    As_g, al_g, H0_g = p_gcg[0], p_gcg[1], p_gcg[2]
    ob_g = 0.02237 / ((H0_g / 100.0) ** 2)
    om_udm0 = 1.0 - ob_g
    op_a = 1.0 + al_g
    term_g = As_g + (1.0 - As_g) * ((1.0 + z_pl) ** (3.0 * op_a))
    udm_z = om_udm0 * (term_g ** (1.0 / op_a))
    cdm_inf = om_udm0 * ((1.0 - As_g) ** (1.0 / op_a)) * ((1.0 + z_pl) ** 3)
    om_de_gcg = np.maximum(udm_z - cdm_inf, 1e-8)
    dudm_du = 3.0 * om_udm0 * (1.0 - As_g) * ((1.0 + z_pl) ** (3.0 * op_a)) * (term_g ** (1.0 / op_a - 1.0))
    dom_gcg_du = dudm_du - 3.0 * cdm_inf
    w_gcg = -1.0 + dom_gcg_du / (3.0 * om_de_gcg)

    # w0waCDM CPL
    p_cpl = t21["DES5YR_joint"]["w0waCDM_CPL"]["cosmo_params"]
    w_cpl = p_cpl[1] + p_cpl[2] * (z_pl / (1.0 + z_pl))

    axD.axhline(-1.0, color="#555555", ls=":", lw=1.4, label=r"Flat $\Lambda$CDM ($w = -1$)")
    axD.plot(z_pl, w_md, color="#d62728", lw=2.3, label="PS-VD-CCBH MD14 (thawing)")
    axD.plot(z_pl, w_hi, color="#9467bd", lw=2.2, label="PS-VD-CCBH high-$z$ (thawing)")
    axD.plot(z_pl, w_cpl, color="#1f77b4", ls="--", lw=1.9, label="$w_0 w_a$CDM (phantom)")
    axD.plot(z_pl, w_gcg, color="#ff7f0e", ls="-.", lw=1.9, label="Chaplygin Gas (freezing)")
    axD.plot(z_pl, w_dgp, color="#2ca02c", ls=":", lw=2.0, label="Self-Accel. DGP ($w > -0.8$)")

    axD.set_xlim(0.0, 2.8)
    axD.set_ylim(-1.46, -0.46)
    axD.set_xlabel("Redshift $z$")
    axD.set_ylabel(r"Effective Dark-Sector $w_{\rm eff}(z)$")
    axD.set_title("D. Why Virialization Thawing Succeeds Where Rivals Fail")
    axD.grid(True, alpha=0.25, ls=":")
    axD.legend(loc="center right", bbox_to_anchor=(0.985, 0.67), frameon=True, framealpha=0.96, fontsize=7.4)

    fig.suptitle("Tasks 20–21: $12\\sigma$ Point-Lens Exclusion, Surviving Carrier Regimes, and Rival-Model Shootout",
                 fontsize=12.4, fontweight="bold", y=0.97)
    os.makedirs("results/figures", exist_ok=True)
    out_path = "results/figures/fig11_lensing_and_graveyard.png"
    fig.savefig(out_path, dpi=220, bbox_inches="tight")
    print(f"Saved {out_path}")


if __name__ == "__main__":
    main()
