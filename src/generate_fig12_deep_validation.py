"""
Generate Figure 12: Deep First-Principles Validation Suite (Tasks 22-25) —
  Panel A (Task 22): Exact Covariant Interacting Perturbations f*sigma_8(z) & S_8
                     vs. SDSS/eBOSS RSD, DESI DR1 Full-Shape, and DES/KiDS/HSC WL
  Panel B (Task 23): 3D 128^3 2LPT Tidal-Tensor Cosmic Web & Sheth-Tormen Ellipsoidal Collapse
  Panel C (Task 24): 5-Split Blind Out-of-Sample Zero-Shot Cross-Validation Scorecard
  Panel D (Task 25): 24-Walker Uncompressed Full-Boltzmann CAMB MCMC vs. Fisher Posteriors
"""
import json
import os
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, "src")
from task9_beyond_lcdm_challengers import RSD_Z, RSD_FS8, RSD_ERR, _Z_GRID
from task12_gr_virial_ccbh_astrophysics import solve_ps_vd_ccbh
from task22_covariant_interacting_perturbations import DESI_FS_Z, DESI_FS_OBS, DESI_FS_ERR
from task23_3d_2lpt_tidal_cosmic_web import solve_st_vd_ccbh


def main():
    with open("results/task22_covariant_interacting_perturbations.json") as f:
        t22 = json.load(f)
    with open("results/task23_3d_2lpt_tidal_cosmic_web.json") as f:
        t23 = json.load(f)
    with open("results/task24_blind_cross_validation.json") as f:
        t24 = json.load(f)
    with open("results/task25_full_camb_mcmc.json") as f:
        t25 = json.load(f)

    plt.rcParams.update({
        "font.size": 9.3,
        "axes.labelsize": 10.3,
        "axes.titlesize": 10.7,
        "legend.fontsize": 7.5,
        "figure.dpi": 200,
    })

    fig, axes = plt.subplots(2, 2, figsize=(13.6, 9.7), gridspec_kw={"hspace": 0.32, "wspace": 0.25})
    axA, axB = axes[0, 0], axes[0, 1]
    axC, axD = axes[1, 0], axes[1, 1]

    # ------------------------------------------------------------------
    # Panel A: Task 22 Covariant Perturbations f*sigma_8(z) & S_8
    # ------------------------------------------------------------------
    m22 = t22["models"]
    axA.errorbar(RSD_Z, RSD_FS8, yerr=RSD_ERR, fmt="o", color="#222222", ms=5.0, lw=1.2, capsize=2.5,
                 label="SDSS/BOSS/eBOSS RSD (8 pts)", zorder=5)
    axA.errorbar(DESI_FS_Z, DESI_FS_OBS, yerr=DESI_FS_ERR, fmt="D", color="#d97706", ms=5.0, lw=1.2, capsize=2.5,
                 label="DESI DR1 Full-Shape (6 pts)", zorder=6)

    curves_A = [
        ("MD14_covariant_unbiased_cs1",
         f"PS-VD-CCBH MD14 ($b=1,\\ S_8={m22['MD14_covariant_unbiased_cs1']['S8_phys']:.3f},\\ \\chi^2_{{18}}={m22['MD14_covariant_unbiased_cs1']['tot_structure_chi2_18pt']:.1f}$)",
         "#d62728", "-", 2.3),
        ("hiZ_covariant_unbiased_cs1",
         f"PS-VD-CCBH high-$z$ ($b=1,\\ S_8={m22['hiZ_covariant_unbiased_cs1']['S8_phys']:.3f},\\ \\chi^2_{{18}}={m22['hiZ_covariant_unbiased_cs1']['tot_structure_chi2_18pt']:.1f}$)",
         "#9467bd", "-", 2.1),
        ("Flat_LCDM",
         f"Flat $\\Lambda$CDM ($S_8={m22['Flat_LCDM']['S8_phys']:.3f},\\ \\chi^2_{{18}}={m22['Flat_LCDM']['tot_structure_chi2_18pt']:.1f}$)",
         "#555555", ":", 1.8),
        ("w0waCDM_PPF",
         f"$w_0 w_a$CDM ($S_8={m22['w0waCDM_PPF']['S8_phys']:.3f},\\ \\chi^2_{{18}}={m22['w0waCDM_PPF']['tot_structure_chi2_18pt']:.1f}$)",
         "#1f77b4", "--", 1.8),
        ("MD14_covariant_halobiased_cs1",
         f"MD14 Halo-Biased ($b=b_{{\\rm MW}},\\ S_8={m22['MD14_covariant_halobiased_cs1']['S8_phys']:.3f}$, $12.8\\sigma$ excl.)",
         "#8c564b", "-.", 1.9),
    ]
    for key, lbl, col, ls, lw in curves_A:
        zc = np.array(m22[key]["z_curve"])
        fs = np.array(m22[key]["fs8_curve"])
        mask = zc <= 1.75
        axA.plot(zc[mask], fs[mask], color=col, ls=ls, lw=lw, label=lbl)

    axA.set_xlim(0.0, 1.65)
    axA.set_ylim(0.03, 0.56)
    axA.set_xlabel("Redshift $z$")
    axA.set_ylabel(r"Growth Rate $f_{\rm vel}(z)\,\sigma_8(z)$")
    axA.set_title(r"A. Covariant Coupled Perturbations ($\nabla_\nu T^{\mu\nu}_{(m)} = -Q u^\mu_{(m)}$)")
    axA.grid(True, alpha=0.25, ls=":")
    axA.legend(loc="lower left", frameon=True, framealpha=0.95, fontsize=6.8)

    # ------------------------------------------------------------------
    # Panel B: Task 23 3D 128^3 2LPT Cosmic Web & Sheth-Tormen Collapse
    # ------------------------------------------------------------------
    sim = t23["partB_3d_128cubed_2lpt_simulation"]
    z_s = np.array(sim["z_snapshots"])
    keff_3d = np.array(sim["k_eff_3D_2LPT_mean"])
    keff_std = 3.0 * np.array(sim["f_vir_3D_2LPT_std"])

    st_md = t23["partA_sheth_tormen_and_3d_cosmology_fits"]["DES5YR_joint"]["ST_VD_CCBH_MD14"]
    st_hi = t23["partA_sheth_tormen_and_3d_cosmology_fits"]["DES5YR_joint"]["ST_VD_CCBH_hiZ"]
    bg_st_md = solve_st_vd_ccbh(st_md["Om_m_early"], st_md["H0"], st_md["sigma_0_ST"], z_peak=1.86)
    bg_st_hi = solve_st_vd_ccbh(st_hi["Om_m_early"], st_hi["H0"], st_hi["sigma_0_ST"], z_peak=3.50)
    bg_ps_md = solve_ps_vd_ccbh(0.3118, 67.49, 1.239, z_peak=1.86)

    m_z = _Z_GRID <= 3.6
    axB.fill_between(z_s, keff_3d - 3.0 * keff_std, keff_3d + 3.0 * keff_std, color="#16a34a", alpha=0.22)
    axB.plot(z_s, keff_3d, "o-", color="#16a34a", ms=4.2, lw=2.1,
             label=r"$128^3$ 3D 2LPT Cosmic Web ($R_s=3.6\,{\rm Mpc}/h$, 0 shape params)")
    axB.plot(_Z_GRID[m_z], bg_st_md["k_eff"][m_z], color="#d62728", lw=2.3,
             label=f"Sheth–Tormen Ellipsoidal MD14 ($\\Delta{{\\rm BIC}}={st_md['delta_BIC_vs_LCDM']:+.2f}$)")
    axB.plot(_Z_GRID[m_z], bg_st_hi["k_eff"][m_z], color="#9467bd", lw=2.1,
             label=f"Sheth–Tormen Ellipsoidal high-$z$ ($\\Delta{{\\rm BIC}}={st_hi['delta_BIC_vs_LCDM']:+.2f}$)")
    axB.plot(_Z_GRID[m_z], bg_ps_md["k_eff"][m_z], color="#ff7f0e", ls="--", lw=1.8,
             label="Spherical Press–Schechter MD14 ($\\Delta{\\rm BIC}=-3.58$)")

    tw = sim["tweb_z0_mass_fractions"]
    axB.text(2.42, 2.49,
             f"$128^3$ T-Web Mass Census ($z=0$):\n"
             f"• Sheets/Walls: {100*tw['sheet_wall_frac']:.1f}%\n"
             f"• Filaments: {100*tw['filament_frac']:.1f}%\n"
             f"• Voids: {100*tw['void_frac']:.1f}% | Knots: {100*tw['knot_group_frac']:.1f}%\n"
             f"• $M_{{\\rm vir}}^{{\\rm ST}} = {st_md['M_vir_ST_Msun']/1e13:.2f}\\times 10^{{13}}\\,M_\\odot$",
             ha="center", va="center", fontsize=7.6,
             bbox=dict(boxstyle="round,pad=0.28", fc="#f8fafc", ec="#64748b", alpha=0.95))

    axB.set_xlim(0.0, 3.5)
    axB.set_ylim(1.86, 3.09)
    axB.set_xlabel("Redshift $z$")
    axB.set_ylabel(r"Effective Coupling $k_{\rm eff}(z) = 3\langle H_{\rm loc}/\bar{H}\rangle$")
    axB.set_title(r"B. $128^3$ 3D 2LPT Tidal Web & Sheth–Tormen Collapse")
    axB.grid(True, alpha=0.25, ls=":")
    axB.legend(loc="lower right", frameon=True, framealpha=0.95, fontsize=6.8)

    # ------------------------------------------------------------------
    # Panel C: Task 24 Blind Out-of-Sample Zero-Shot Cross-Validation
    # ------------------------------------------------------------------
    splits = [
        ("No-SN $\\to$ All 3 SN Surveys",
         t24["split1_no_SN_to_all_3_SN"]["PS_VD_CCBH_MD14"]["delta_test_chi2_vs_LCDM"],
         t24["split1_no_SN_to_all_3_SN"]["PS_VD_CCBH_hiZ"]["delta_test_chi2_vs_LCDM"],
         t24["split1_no_SN_to_all_3_SN"]["w0waCDM"]["delta_test_chi2_vs_LCDM"]),
        ("Low-$z$ $\\to$ High-$z$ + CMB $\\theta_*$",
         t24["split2_lowz_to_highz_and_CMB"]["PS_VD_CCBH_MD14"]["delta_test_chi2_vs_LCDM"],
         t24["split2_lowz_to_highz_and_CMB"]["PS_VD_CCBH_hiZ"]["delta_test_chi2_vs_LCDM"],
         t24["split2_lowz_to_highz_and_CMB"]["w0waCDM"]["delta_test_chi2_vs_LCDM"]),
        ("High-$z$ $\\to$ Low-$z$ Thawing",
         t24["split3_highz_to_lowz_thawing"]["PS_VD_CCBH_MD14"]["delta_test_chi2_vs_LCDM"],
         t24["split3_highz_to_lowz_thawing"]["PS_VD_CCBH_hiZ"]["delta_test_chi2_vs_LCDM"],
         t24["split3_highz_to_lowz_thawing"]["w0waCDM"]["delta_test_chi2_vs_LCDM"]),
        ("Pantheon+ $\\to$ DES5YR + U3",
         t24["split4_cross_survey_SN_transfer"]["PS_VD_CCBH_MD14"]["delta_4A_vs_LCDM"],
         t24["split4_cross_survey_SN_transfer"]["PS_VD_CCBH_hiZ"]["delta_4A_vs_LCDM"],
         t24["split4_cross_survey_SN_transfer"]["w0waCDM"]["delta_4A_vs_LCDM"]),
        ("DES5YR $\\to$ Pantheon+ + U3",
         t24["split4_cross_survey_SN_transfer"]["PS_VD_CCBH_MD14"]["delta_4B_vs_LCDM"],
         t24["split4_cross_survey_SN_transfer"]["PS_VD_CCBH_hiZ"]["delta_4B_vs_LCDM"],
         t24["split4_cross_survey_SN_transfer"]["w0waCDM"]["delta_4B_vs_LCDM"]),
        ("5-Split Cumulative Total",
         t24["split4_cross_survey_SN_transfer"]["PS_VD_CCBH_MD14"]["sum_out_of_sample_delta_chi2_all_splits"],
         t24["split4_cross_survey_SN_transfer"]["PS_VD_CCBH_hiZ"]["sum_out_of_sample_delta_chi2_all_splits"],
         t24["split4_cross_survey_SN_transfer"]["w0waCDM"]["sum_out_of_sample_delta_chi2_all_splits"]),
    ]

    yc = np.arange(len(splits))
    hc = 0.25
    v_md = [s[1] for s in splits]
    v_hi = [s[2] for s in splits]
    v_cp = [s[3] for s in splits]

    axC.axvspan(-105.0, 0.0, color="#dcfce7", alpha=0.45)
    axC.axvspan(0.0, 50.0, color="#fee2e2", alpha=0.40)
    axC.barh(yc - hc, v_md, height=hc, color="#d62728", alpha=0.92, label="PS-VD-CCBH MD14 (wins 5/5)")
    axC.barh(yc, v_hi, height=hc, color="#9467bd", alpha=0.90, label="PS-VD-CCBH high-$z$ (wins 5/5)")
    axC.barh(yc + hc, v_cp, height=hc, color="#1f77b4", alpha=0.88, label="$w_0 w_a$CDM (fails 4/5)")
    axC.axvline(0.0, color="#222222", lw=1.2)
    axC.axhline(4.5, color="#666666", ls="--", lw=0.9)
    axC.set_yticks(yc)
    axC.set_yticklabels([s[0] for s in splits], fontsize=8.1)
    axC.invert_yaxis()
    axC.set_xlim(-102.0, 48.0)
    axC.set_xlabel(r"Blind Zero-Shot Out-of-Sample $\Delta\chi^2_{\rm test}$ vs. Flat $\Lambda$CDM ($<0$ wins)")
    axC.set_title("C. Zero-Shot Predictive Cross-Validation (No Refitting)")
    axC.grid(True, axis="x", alpha=0.25, ls=":")
    axC.legend(loc="upper left", frameon=True, framealpha=0.95, fontsize=7.3)

    # ------------------------------------------------------------------
    # Panel D: Task 25 24-Walker Full-Boltzmann CAMB MCMC vs. Fisher
    # ------------------------------------------------------------------
    mc_md = t25["mcmc_models"]["PS_VD_CCBH_MD14"]
    mc_hi = t25["mcmc_models"]["PS_VD_CCBH_hiZ"]
    mc_lc = t25["mcmc_models"]["Flat_LCDM"]

    # Plot marginalized sigma_0 posterior vs unvirialized k=3 boundary AND MCMC vs Fisher uncertainties!
    # Show normalized z-pull / 1sigma & 95% CI comparison for key physical quantities:
    items_D = [
        (r"$\Omega_{m,\rm early}$ (MD14)", mc_md["parameters"]["Om_m_early"], 0.30, 0.01, "0.310"),
        (r"$\sigma_0$ (MD14, $>0.25$)", mc_md["parameters"]["sigma_0"], 1.0, 0.2, "1.22"),
        (r"$H_0$ [km/s/Mpc] (MD14)", mc_md["parameters"]["H0"], 67.5, 1.0, "67.5"),
        (r"$\Omega_{m,\rm early}$ (high-$z$)", mc_hi["parameters"]["Om_m_early"], 0.30, 0.01, "0.310"),
        (r"$\sigma_0$ (high-$z$, $>0.25$)", mc_hi["parameters"]["sigma_0"], 1.0, 0.2, "1.03"),
        (r"$H_0$ [km/s/Mpc] (high-$z$)", mc_hi["parameters"]["H0"], 67.5, 1.0, "67.5"),
    ]
    # Plot exact ratio (MCMC 1sigma & 95% CI centered on MCMC median - Fisher mean, in units of Fisher sigma):
    yd = np.arange(len(items_D))
    for i, (lbl, pdic, _, _, _) in enumerate(items_D):
        f_sig = pdic["std_fisher_task19"]
        med = pdic["median"]
        lo95 = (pdic["ci95_low"] - med) / f_sig
        hi95 = (pdic["ci95_high"] - med) / f_sig
        lo68 = -pdic["minus_1sigma"] / f_sig
        hi68 = pdic["plus_1sigma"] / f_sig
        col = "#d62728" if i < 3 else "#9467bd"
        axD.plot([lo95, hi95], [i, i], color=col, lw=2.0, alpha=0.55)
        axD.plot([lo68, hi68], [i, i], color=col, lw=4.5, alpha=0.95)
        axD.scatter([0.0], [i], color="white", edgecolor=col, s=36, zorder=5, lw=1.5)
        axD.text(3.15, i, f"${med:.4g}^{{+{pdic['plus_1sigma']:.2g}}}_{{-{pdic['minus_1sigma']:.2g}}}$ (95%: $[{pdic['ci95_low']:.3g}, {pdic['ci95_high']:.3g}]$)",
                 va="center", ha="left", fontsize=7.3, color="#1e293b")

    axD.axvspan(-1.0, 1.0, color="#e2e8f0", alpha=0.55, label=r"Task 19 Fisher $\pm 1\sigma$ Gaussian band")
    axD.axvline(-1.96, color="#94a3b8", ls=":", lw=1.1, label=r"Task 19 Fisher $95\%$ Gaussian limits")
    axD.axvline(1.96, color="#94a3b8", ls=":", lw=1.1)
    axD.plot([], [], color="#d62728", lw=4.0, label=f"MD14 CAMB MCMC ($\\Delta{{\\rm DIC}}={mc_md['delta_DIC_vs_LCDM']:+.1f},\\ p_D={mc_md['effective_params_pD']:.1f}$)")
    axD.plot([], [], color="#9467bd", lw=4.0, label=f"high-$z$ CAMB MCMC ($\\Delta{{\\rm DIC}}={mc_hi['delta_DIC_vs_LCDM']:+.1f},\\ p_D={mc_hi['effective_params_pD']:.1f}$)")

    axD.set_yticks(yd)
    axD.set_yticklabels([it[0] for it in items_D], fontsize=8.2)
    axD.invert_yaxis()
    axD.set_xlim(-3.0, 7.25)
    axD.set_ylim(5.8, -1.15)
    axD.set_xlabel(r"Normalized Posterior Width $(\theta - \theta_{\rm med}) / \sigma_{\rm Fisher}$ (68% & 95% MCMC CI)")
    axD.set_title("D. 24-Walker Full-Boltzmann CAMB MCMC (2,081 Data Points)")
    axD.grid(True, axis="x", alpha=0.25, ls=":")
    axD.legend(loc="upper left", ncol=2, frameon=True, framealpha=0.95, fontsize=6.9)

    fig.suptitle("Tasks 22–25: Covariant Perturbations, $128^3$ 2LPT Web, Blind Zero-Shot Predictions & Full CAMB MCMC",
                 fontsize=12.1, fontweight="bold", y=0.97)
    os.makedirs("results/figures", exist_ok=True)
    out_path = "results/figures/fig12_deep_validation.png"
    fig.savefig(out_path, dpi=220, bbox_inches="tight")
    print(f"Saved {out_path}")


if __name__ == "__main__":
    main()
