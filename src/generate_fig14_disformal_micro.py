#!/usr/bin/env python3
"""
Generate Figure 14: Task 27 — Unimodular Disformally-Screened Microscopic Action
& the Canonical Kinetic-Energy No-Go Theorem.

4-panel publication-grade figure:
  (A) 128^3 3D 2LPT cosmic-web disformal screening S_web(z) vs. S_hom(z)
      showing automatic 22.6% late-time halo quenching (no Press-Schechter input).
  (B) 3-survey Bayesian Penalty Test (Delta ln Z vs. Flat_LCDM) across
      DES-SN5YR, Pantheon+, and Union3 comparing canonical disformal branches
      against Task 26 USDSG_Screened_DM2Phi.
  (C) Planck 2018 CMB (chi^2_215) vs. weak-lensing S_8 plane showing why
      canonical scalar kinetic energy drags CMB lensing (A_pp ~ 0.966) and S_8.
  (D) The Kinetic-Energy Obstruction: w_eff(z) of Disformal_Web_1p (stuck > -1)
      vs. USDSG_Screened_DM2Phi (ghost-free phantom crossing + late thawing).
"""

import json
import os
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from task27_disformal_microscopic_action import solve_usdsg_disformal, _Z1_GRID
from task26_unimodular_screened_gravity import solve_usdsg_screened_dm2phi

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT_PATH = os.path.join(ROOT, "results", "figures", "fig14_disformal_micro.png")


def main():
    with open(os.path.join(ROOT, "results", "task27_disformal_microscopic_action.json")) as f:
        t27 = json.load(f)
    with open(os.path.join(ROOT, "results", "task26_unimodular_screened_gravity.json")) as f:
        t26 = json.load(f)

    plt.rcParams.update({
        "font.size": 9.5,
        "axes.titlesize": 10.5,
        "axes.labelsize": 9.5,
        "legend.fontsize": 8.2,
        "xtick.labelsize": 8.5,
        "ytick.labelsize": 8.5,
        "figure.dpi": 200,
    })

    fig, axes = plt.subplots(2, 2, figsize=(12.2, 8.8))
    plt.subplots_adjust(left=0.07, right=0.96, top=0.91, bottom=0.08, wspace=0.27, hspace=0.32)

    fig.suptitle(
        "Task 27: Unimodular Disformal Microscopic Action — 3D Halo Quenching & Canonical Kinetic No-Go",
        fontsize=12.5, fontweight="bold", y=0.965,
    )

    # ------------------------------------------------------------------
    # PANEL A: 128^3 3D 2LPT Cosmic-Web Disformal Screening
    # ------------------------------------------------------------------
    ax = axes[0, 0]
    p27a = t27["part27a_3d_web_disformal_screening"]
    z_s = np.array(p27a["z_snaps"])
    s_hom = np.array(p27a["S_hom_zdis_3p2"])
    s_web = np.array(p27a["S_web_zdis_3p2"])
    f_vir = np.array(p27a["f_vir_web"])

    mask = z_s <= 6.0
    ax.plot(z_s[mask], s_hom[mask], "--", color="#64748b", lw=2.0,
            label=r"Homogeneous $S_{\mathrm{hom}}(z)$")
    ax.plot(z_s[mask], s_web[mask], "-", color="#0f766e", lw=2.4, marker="o", ms=4.2,
            label=r"3D $128^3$ Web $\langle S_{\mathrm{dis}}(\rho_{\mathrm{DM}})\rangle_{\mathrm{mass}}$")
    ax.fill_between(z_s[mask], s_web[mask], s_hom[mask], color="#14b8a6", alpha=0.18,
                    label="Automatic halo quenching (22.6% at $z=0$)")

    ax2 = ax.twinx()
    ax2.plot(z_s[mask], 100.0 * f_vir[mask], ":", color="#b45309", lw=1.8,
             label=r"$f_{\mathrm{vir,3D}}(z)$ (%)")
    ax2.set_ylabel(r"3D Web Halo Fraction $f_{\mathrm{vir,3D}}$ (%)", color="#b45309", fontsize=8.8)
    ax2.tick_params(axis="y", labelcolor="#b45309")
    ax2.set_ylim(0, 42)

    ax.set_xlabel("Redshift $z$")
    ax.set_ylabel(r"Disformal Screening Factor $S_{\mathrm{dis}}(z)$")
    ax.set_title(r"(A) Automatic 3D Cosmic-Web Quenching ($M_{\mathrm{dis}} \approx 2.9\,\mathrm{meV}$)",
                 fontweight="bold", pad=8)
    ax.set_xlim(0.0, 5.2)
    ax.set_ylim(0.15, 1.08)
    ax.grid(alpha=0.25)

    lines1, labels1 = ax.get_legend_handles_labels()
    lines2, labels2 = ax2.get_legend_handles_labels()
    ax.legend(lines1 + lines2, labels1 + labels2, loc="upper right", frameon=True,
              facecolor="white", framealpha=0.94, fontsize=7.6)

    # ------------------------------------------------------------------
    # PANEL B: 3-Survey Bayesian Penalty Test (Delta ln Z vs Flat_LCDM)
    # ------------------------------------------------------------------
    ax = axes[0, 1]
    surveys = ["DES5YR_joint", "PantheonPlus_joint", "Union3_joint"]
    s_labels = ["DES-SN5YR\n+BAO+CMB", "Pantheon+\n+BAO+CMB", "Union3\n+BAO+CMB"]
    models = [
        ("Disformal_Homog_2p", "Disformal Homog (2p)", "#94a3b8", t27["part27b_bayesian_penalty"]),
        ("Disformal_Web_2p", "Disformal 3D Web (2p)", "#3b82f6", t27["part27b_bayesian_penalty"]),
        ("Disformal_Web_1p", "Disformal 3D Web (1p)", "#0f766e", t27["part27b_bayesian_penalty"]),
        ("USDSG_Screened_DM2Phi", "Task 26 Screened DM→φ", "#dc2626", t26["part26a_bayesian_penalty_test"]),
    ]

    x = np.arange(len(surveys))
    width = 0.19
    for idx, (mkey, mlabel, col, src) in enumerate(models):
        vals = [src[sv][mkey]["delta_logZ_vs_LCDM"] for sv in surveys]
        errs = [src[sv][mkey]["logZ_err"] for sv in surveys]
        offset = (idx - 1.5) * width
        bars = ax.bar(x + offset, vals, width, yerr=errs, color=col, alpha=0.88,
                      capsize=2.5, edgecolor="#1e293b", linewidth=0.6, label=mlabel)
        for b, v, e in zip(bars, vals, errs):
            va = "bottom" if v >= 0 else "top"
            dy = (e + 0.18) if v >= 0 else -(e + 0.22)
            ax.text(b.get_x() + b.get_width() / 2.0, v + dy, f"{v:+.1f}",
                    ha="center", va=va, fontsize=7.0, fontweight="bold", color="#0f172a")

    ax.axhline(0.0, color="#0f172a", lw=1.2)
    ax.axhline(2.5, color="#16a34a", lw=0.9, ls="--", alpha=0.65)
    ax.text(-0.44, 2.7, "Strong evidence", fontsize=7.2, color="#15803d", ha="left")
    ax.set_xticks(x)
    ax.set_xticklabels(s_labels)
    ax.set_ylabel(r"Bayesian Evidence $\Delta \ln Z$ vs. Flat $\Lambda$CDM")
    ax.set_title("(B) 3-Survey Bayesian Penalty Test (dynesty)", fontweight="bold", pad=8)
    ax.set_ylim(-3.6, 9.5)
    ax.grid(axis="y", alpha=0.25)
    ax.legend(loc="upper left", frameon=True, facecolor="white", framealpha=0.92, fontsize=7.8)

    # ------------------------------------------------------------------
    # PANEL C: Planck 2018 CMB (chi^2_215) vs. S_8 Plane
    # ------------------------------------------------------------------
    ax = axes[1, 0]
    p26c = t26["part26b_c_camb_structure_euclid_slip"]
    p27c = t27["part27c_camb_structure_zeroshot"]

    # Weak lensing 1-sigma combined band (DES Y3 + KiDS-1000 + HSC Y3 ~ 0.771 +/- 0.011)
    ax.axvspan(0.760, 0.782, color="#16a34a", alpha=0.14, label=r"DES+KiDS+HSC WL $1\sigma$ band")
    ax.axvline(0.771, color="#15803d", ls="--", lw=1.1, alpha=0.7)

    pts = [
        ("Flat $\\Lambda$CDM", p26c["Flat_LCDM"]["S8_wl"], p26c["Flat_LCDM"]["chi2_CMB_215"],
         "#334155", "s", (-102, -24)),
        ("Task 26 Screened DM$\\to\\phi$", p26c["USDSG_Screened_DM2Phi"]["S8_wl"],
         p26c["USDSG_Screened_DM2Phi"]["chi2_CMB_215"], "#dc2626", "*", (8, -4)),
        ("Disformal Homog (2p)", p27c["Disformal_Homog_2p"]["S8_wl"],
         p27c["Disformal_Homog_2p"]["chi2_CMB_215"], "#64748b", "o", (-112, -3)),
        ("Disformal 3D Web (1p)", p27c["Disformal_Web_1p"]["S8_wl"],
         p27c["Disformal_Web_1p"]["chi2_CMB_215"], "#0f766e", "D", (-118, 2)),
        ("Disformal 3D Web (2p)", p27c["Disformal_Web_2p"]["S8_wl"],
         p27c["Disformal_Web_2p"]["chi2_CMB_215"], "#2563eb", "^", (-114, 3)),
    ]
    for name, s8, cmb, col, mk, dxy in pts:
        ms = 13 if mk == "*" else 8
        ax.plot(s8, cmb, marker=mk, ms=ms, color=col, markeredgecolor="black",
                markeredgewidth=0.7, linestyle="None", zorder=5)
        ax.annotate(f"{name}\n($S_8={s8:.3f}$, $\\chi^2={cmb:.1f}$)",
                    xy=(s8, cmb), xytext=dxy, textcoords="offset points",
                    fontsize=7.4, fontweight="bold", color=col,
                    arrowprops=dict(arrowstyle="-", color=col, lw=0.7, alpha=0.7))

    ax.set_xlabel(r"Structure Growth Amplitude $S_8 = \sigma_8 \sqrt{\Omega_m / 0.3}$")
    ax.set_ylabel(r"Planck 2018 Full-Boltzmann CMB $\chi^2_{215}$")
    ax.set_title(r"(C) Full-Boltzmann CMB vs. $S_8$ (Kinetic Drag on $A_{\phi\phi}$)",
                 fontweight="bold", pad=8)
    ax.set_xlim(0.755, 0.822)
    ax.set_ylim(234, 271)
    ax.grid(alpha=0.25)
    ax.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.92, fontsize=8.0)

    # ------------------------------------------------------------------
    # PANEL D: The Canonical Kinetic-Energy Obstruction in w_eff(z)
    # ------------------------------------------------------------------
    ax = axes[1, 1]
    z_grid = _Z1_GRID - 1.0
    m_z = z_grid <= 2.5

    # Reconstruct best-fit Disformal_Web_1p (params: [Om_early, beta0, H0])
    bp_d = t27["part27b_bayesian_penalty"]["DES5YR_joint"]["Disformal_Web_1p"]["best_params"]
    s_web_z = np.array(p27a["S_web_zdis_3p2"])
    z_s_arr = np.array(p27a["z_snaps"])
    web_mock = {"z_snaps": z_s_arr, "z_dis_grid": np.array([3.2]), "S_web_table": [s_web_z]}
    bg_disf = solve_usdsg_disformal(bp_d[0], bp_d[2], bp_d[1], 3.2, 0.55, web_data=web_mock)

    # Reconstruct Task 26 USDSG_Screened_DM2Phi (params: [Om_early, sigma_0, H0])
    bp_u = t26["part26a_bayesian_penalty_test"]["DES5YR_joint"]["USDSG_Screened_DM2Phi"]["best_params"]
    bg_usdsg = solve_usdsg_screened_dm2phi(bp_u[0], bp_u[2], bp_u[1], z_peak=1.86)

    ax.axhline(-1.0, color="#0f172a", ls="--", lw=1.3, label=r"Phantom divide $w = -1$ ($\Lambda$CDM)")
    ax.axhspan(-1.25, -1.0, color="#fef2f2", alpha=0.65)
    ax.text(2.42, -1.14, "Apparent phantom regime ($w_{\\mathrm{eff}} < -1$)\nGhost-free via DM$\\to\\phi$ transfer",
            ha="right", va="center", fontsize=7.6, color="#991b1b", style="italic")

    ax.plot(z_grid[m_z], bg_disf["w_eff"][m_z], "-", color="#0f766e", lw=2.3,
            label=r"Disformal 3D Web (1p): $w_{\mathrm{eff}}(z)$ (stuck $> -1$, 0.3% DM)")
    ax.plot(z_grid[m_z], bg_usdsg["w_eff"][m_z], "-", color="#dc2626", lw=2.4,
            label=r"Task 26 Screened DM$\to\phi$: $w_{\mathrm{eff}}(z)$ (~5% DM)")

    ax.annotate(r"Canonical kinetic $-E^2\varphi'^2$" + "\nblocks phantom crossing",
                xy=(0.25, float(np.interp(0.25, z_grid, bg_disf["w_eff"]))),
                xytext=(0.72, -0.945), fontsize=7.8, fontweight="bold", color="#0f766e",
                arrowprops=dict(arrowstyle="->", color="#0f766e", lw=1.1))

    ax.set_xlabel("Redshift $z$")
    ax.set_ylabel(r"Effective Dark-Energy Equation of State $w_{\mathrm{eff}}(z)$")
    ax.set_title("(D) Canonical Kinetic-Energy No-Go in $w_{\\mathrm{eff}}(z)$",
                 fontweight="bold", pad=8)
    ax.set_xlim(0.0, 2.5)
    ax.set_ylim(-1.22, -0.78)
    ax.grid(alpha=0.25)
    ax.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.94, fontsize=7.6)

    fig.savefig(OUT_PATH, dpi=200)
    plt.close(fig)
    print(f"Saved {OUT_PATH}")


if __name__ == "__main__":
    main()
