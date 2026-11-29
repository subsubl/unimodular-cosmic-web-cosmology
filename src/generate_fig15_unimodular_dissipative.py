#!/usr/bin/env python3
"""
Generate Figure 15: Task 28 — Zero-Kinetic Unimodular 3D-Web Dissipative Condensate
(Lambda_bare = 0, Zero Press-Schechter, Zero Madau-Dickinson, 100% 3D 2LPT Web).

4-panel publication-grade figure:
  (A) 3-Survey Bayesian Evidence Delta ln Z vs. Flat LCDM across DES-SN5YR,
      Pantheon+, and Union3: PureLambda (no thawing) vs. fixed R=3.6 (over-thawed)
      vs. Unimod_ZeroLambda_Web_Rvir (+3.90 / +6.58 / +3.90 3-for-3 sweep!).
  (B) Simultaneous Planck 2018 CMB (chi^2_215) vs. 17-pt Structure Growth (chi^2_17)
      showing Unimod_ZeroLambda_Web_Rvir beating Flat LCDM on both axes.
  (C) Zero-Kinetic Master Equation in w_eff(z): PureLambda (stuck < -1, never thaws),
      R=3.6 Mpc/h (over-thaws to -0.71), vs. Unimod_ZeroLambda_Web_Rvir (-1.13 -> -0.91).
  (D) Independent 3-survey posteriors on the 3D 2LPT virialization scale R_vir (Mpc/h)
      and corresponding f_vir_3D(z=0), converging on the galaxy-cluster/supergroup scale.
"""

import json
import os
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from task27_disformal_microscopic_action import compute_3d_web_disformal_screening, _U_GRID, _Z1_GRID
from task28_unimodular_dissipative_action import solve_unimodular_dissipative, solve_unimodular_zero_lambda
from task28b_add_web_rvir import compute_multi_R_2lpt_web, solve_unimod_zerolambda_rvir

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT_PATH = os.path.join(ROOT, "results", "figures", "fig15_unimodular_dissipative.png")


def main():
    with open(os.path.join(ROOT, "results", "task28_unimodular_dissipative_action.json")) as f:
        t28 = json.load(f)
    with open(os.path.join(ROOT, "results", "task26_unimodular_screened_gravity.json")) as f:
        t26 = json.load(f)

    plt.rcParams.update({
        "font.size": 9.5,
        "axes.titlesize": 10.5,
        "axes.labelsize": 9.5,
        "legend.fontsize": 8.0,
        "xtick.labelsize": 8.5,
        "ytick.labelsize": 8.5,
        "figure.dpi": 200,
    })

    fig, axes = plt.subplots(2, 2, figsize=(12.4, 8.9))
    plt.subplots_adjust(left=0.07, right=0.96, top=0.91, bottom=0.08, wspace=0.27, hspace=0.33)

    fig.suptitle(
        r"Task 28: Zero-Kinetic Unimodular 3D-Web Dissipative Condensate ($\Lambda_{\mathrm{bare}}=0$, 100% 2LPT Web)",
        fontsize=12.4, fontweight="bold", y=0.965,
    )

    # ------------------------------------------------------------------
    # PANEL A: 3-Survey Bayesian Evidence Delta ln Z vs Flat_LCDM
    # ------------------------------------------------------------------
    ax = axes[0, 0]
    surveys = ["DES5YR_joint", "PantheonPlus_joint", "Union3_joint"]
    s_labels = ["DES-SN5YR\n+BAO+CMB", "Pantheon+\n+BAO+CMB", "Union3\n+BAO+CMB"]
    p28a = t28["part28a_bayesian_penalty"]

    m_specs = [
        ("Unimod_PureLambda_Web", r"Pure $\tilde{\Lambda}$ ($w=-1$, no thaw)", "#64748b"),
        ("Unimod_ZeroLambda_Web_1p", r"$\Lambda=0$ Web ($R=3.6$, over-thaw)", "#f59e0b"),
        ("Unimod_ZeroLambda_Web_Rvir", r"$\Lambda=0$ 3D Web ($R_{\mathrm{vir}}$ free)", "#dc2626"),
    ]

    x = np.arange(len(surveys))
    width = 0.25
    for idx, (mkey, mlabel, col) in enumerate(m_specs):
        vals = [p28a[sv][mkey]["delta_logZ_vs_LCDM"] for sv in surveys]
        errs = [p28a[sv][mkey]["logZ_err"] for sv in surveys]
        offset = (idx - 1.0) * width
        bars = ax.bar(x + offset, vals, width, yerr=errs, color=col, alpha=0.88,
                      capsize=2.5, edgecolor="#1e293b", linewidth=0.6, label=mlabel)
        for b, v, e in zip(bars, vals, errs):
            va = "bottom" if v >= 0 else "top"
            dy = (e + 0.35) if v >= 0 else -(e + 0.45)
            ax.text(b.get_x() + b.get_width() / 2.0, v + dy, f"{v:+.1f}",
                    ha="center", va=va, fontsize=7.3, fontweight="bold", color="#0f172a")

    ax.axhline(0.0, color="#0f172a", lw=1.2)
    ax.axhline(2.5, color="#16a34a", lw=0.9, ls="--", alpha=0.7)
    ax.text(-0.44, 2.9, "Strong evidence", fontsize=7.3, color="#15803d", ha="left")
    ax.set_xticks(x)
    ax.set_xticklabels(s_labels)
    ax.set_ylabel(r"Bayesian Evidence $\Delta \ln Z$ vs. Flat $\Lambda$CDM")
    ax.set_title("(A) 3-Survey Bayesian Penalty Test (12 dynesty runs)", fontweight="bold", pad=8)
    ax.set_ylim(-20.5, 9.2)
    ax.grid(axis="y", alpha=0.25)
    ax.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.94, fontsize=7.6)

    # ------------------------------------------------------------------
    # PANEL B: Full-Boltzmann CMB (chi^2_215) vs 17-pt Structure (chi^2_17)
    # ------------------------------------------------------------------
    ax = axes[0, 1]
    p26c = t26["part26b_c_camb_structure_euclid_slip"]
    p28c = t28["part28b_camb_structure_zeroshot"]

    # Highlight win-zone (better than Flat LCDM on both CMB and 17-pt Structure)
    lcdm_cmb = p26c["Flat_LCDM"]["chi2_CMB_215"]
    lcdm_st = p26c["Flat_LCDM"]["tot_structure_17pt"]
    ax.axvspan(6.0, lcdm_st, ymin=0, ymax=(lcdm_cmb - 234) / (288 - 234),
               color="#dcfce7", alpha=0.55, zorder=0)
    ax.axvline(lcdm_st, color="#334155", ls=":", lw=1.0, alpha=0.7)
    ax.axhline(lcdm_cmb, color="#334155", ls=":", lw=1.0, alpha=0.7)
    ax.text(7.0, 235.4, "Win zone: beats Flat $\\Lambda$CDM on BOTH CMB & Structure",
            fontsize=7.3, color="#166534", fontweight="bold")

    pts = [
        ("Flat $\\Lambda$CDM", lcdm_st, lcdm_cmb, "#334155", "s", (10, 8)),
        ("Task 26 Screened DM$\\to\\phi$", p26c["USDSG_Screened_DM2Phi"]["tot_structure_17pt"],
         p26c["USDSG_Screened_DM2Phi"]["chi2_CMB_215"], "#2563eb", "o", (10, -3)),
        ("Pure $\\tilde{\\Lambda}$ Web", p28c["Unimod_PureLambda_Web"]["tot_structure_17pt"],
         p28c["Unimod_PureLambda_Web"]["chi2_CMB_215"], "#64748b", "^", (12, -16)),
        ("$\\Lambda=0$ 3D Web ($R_{\\mathrm{vir}}$)", p28c["Unimod_ZeroLambda_Web_Rvir"]["tot_structure_17pt"],
         p28c["Unimod_ZeroLambda_Web_Rvir"]["chi2_CMB_215"], "#dc2626", "*", (-55, 28)),
        ("$\\Lambda=0$ Web ($R=3.6$, 1p)", p28c["Unimod_ZeroLambda_Web_1p"]["tot_structure_17pt"],
         p28c["Unimod_ZeroLambda_Web_1p"]["chi2_CMB_215"], "#d97706", "D", (-128, -5)),
    ]
    for name, st_c2, cmb_c2, col, mk, dxy in pts:
        ms = 13 if mk == "*" else 8
        ax.plot(st_c2, cmb_c2, marker=mk, ms=ms, color=col, markeredgecolor="black",
                markeredgewidth=0.7, linestyle="None", zorder=5)
        ax.annotate(f"{name}\n($\\chi^2_{{17}}={st_c2:.1f}$, CMB={cmb_c2:.1f})",
                    xy=(st_c2, cmb_c2), xytext=dxy, textcoords="offset points",
                    fontsize=7.3, fontweight="bold", color=col,
                    arrowprops=dict(arrowstyle="->", color=col, lw=0.8, alpha=0.8))

    ax.set_xlabel(r"17-Point Linear Structure Growth $\chi^2_{17}$ (RSD + DESI FS + WL)")
    ax.set_ylabel(r"Planck 2018 Full-Boltzmann CMB $\chi^2_{215}$")
    ax.set_title("(B) Simultaneous Planck CMB vs. 17-pt Structure Growth", fontweight="bold", pad=8)
    ax.set_xlim(6.5, 27.5)
    ax.set_ylim(234, 288)
    ax.grid(alpha=0.25)

    # ------------------------------------------------------------------
    # PANEL C: Zero-Kinetic Master Equation in w_eff(z)
    # ------------------------------------------------------------------
    ax = axes[1, 0]
    web_std = compute_3d_web_disformal_screening()
    web_R = compute_multi_R_2lpt_web()
    z_grid = _Z1_GRID - 1.0
    m_z = z_grid <= 2.5

    bp_pl = p28a["DES5YR_joint"]["Unimod_PureLambda_Web"]["best_params"]
    bg_pl = solve_unimodular_dissipative(bp_pl[0], bp_pl[2], bp_pl[1], 3.2, web_std, pure_lambda=True)

    bp_0p = p28a["DES5YR_joint"]["Unimod_ZeroLambda_Web_0p"]["best_params"]
    bg_0p = solve_unimodular_zero_lambda(bp_0p[0], bp_0p[1], 3.2, web_std)

    bp_rv = p28a["DES5YR_joint"]["Unimod_ZeroLambda_Web_Rvir"]["best_params"]
    bg_rv = solve_unimod_zerolambda_rvir(bp_rv[0], bp_rv[2], bp_rv[1], web_R)

    ax.axhline(-1.0, color="#0f172a", ls="--", lw=1.3, label=r"Phantom divide $w=-1$ ($\Lambda$CDM)")
    ax.axhspan(-1.24, -1.0, color="#fef2f2", alpha=0.6)
    ax.plot(z_grid[m_z], bg_pl["w_eff"][m_z], "-", color="#64748b", lw=2.1,
            label=r"Pure $\tilde{\Lambda}$ Web: $w_{\mathrm{eff}}< -1$ everywhere (no thaw)")
    ax.plot(z_grid[m_z], bg_0p["w_eff"][m_z], "--", color="#d97706", lw=2.0,
            label=r"$\Lambda=0$ Web ($R=3.6$): over-thaws to $-0.71$")
    ax.plot(z_grid[m_z], bg_rv["w_eff"][m_z], "-", color="#dc2626", lw=2.5,
            label=r"$\Lambda=0$ 3D Web ($R_{\mathrm{vir}}=9.7$): $-1.13 \to -0.91$")

    ax.annotate("Ghost-free phantom crossing\n(3.8% DM, 100% baryons)",
                xy=(1.5, float(np.interp(1.5, z_grid, bg_rv["w_eff"]))),
                xytext=(1.15, -1.19), fontsize=7.5, fontweight="bold", color="#991b1b",
                arrowprops=dict(arrowstyle="->", color="#991b1b", lw=1.0))

    ax.set_xlabel("Redshift $z$")
    ax.set_ylabel(r"Effective Dark-Energy EoS $w_{\mathrm{eff}}(z)$")
    ax.set_title(r"(C) Zero-Kinetic Master Equation in $w_{\mathrm{eff}}(z)$", fontweight="bold", pad=8)
    ax.set_xlim(0.0, 2.5)
    ax.set_ylim(-1.24, -0.66)
    ax.grid(alpha=0.25)
    ax.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.94, fontsize=7.5)

    # ------------------------------------------------------------------
    # PANEL D: 3-Survey Convergence on 3D 2LPT Scale R_vir & f_vir(0)
    # ------------------------------------------------------------------
    ax = axes[1, 1]
    R_tab = np.array(t28["part28c_multi_R_web_table"]["R_grid_mpch"])
    fv_tab = 100.0 * np.array(t28["part28c_multi_R_web_table"]["f_vir_z0"])

    ax.plot(R_tab, fv_tab, "-o", color="#0f766e", lw=2.2, ms=5.5,
            label=r"3D $128^3$ 2LPT Web $f_{\mathrm{vir,3D}}(z=0; R_{\mathrm{vir}})$")

    surv_cols = [
        ("DES5YR_joint", "DES-SN5YR", "#dc2626", 25.0),
        ("Union3_joint", "Union3", "#2563eb", 21.0),
        ("PantheonPlus_joint", "Pantheon+", "#7c3aed", 17.0),
    ]
    for skey, slbl, col, y_pos in surv_cols:
        q50, ep, em = p28a[skey]["Unimod_ZeroLambda_Web_Rvir"]["posteriors"]["R_vir"]
        ax.errorbar(q50, y_pos, xerr=[[em], [ep]], fmt="s", color=col, ms=6.5,
                    capsize=4, elinewidth=2.0, label=f"{slbl}: $R_{{\\mathrm{{vir}}}} = {q50:.2f}^{{+{ep:.2f}}}_{{-{em:.2f}}}\\,\\mathrm{{Mpc}}/h$")

    ax.axvspan(6.5, 10.8, color="#fef3c7", alpha=0.45, zorder=0)
    ax.text(8.65, 30.0, "Cluster / Supergroup\nVirialization Scale", ha="center",
            fontsize=7.6, fontweight="bold", color="#92400e")

    ax.set_xlabel(r"3D 2LPT Cosmic-Web Smoothing Scale $R_{\mathrm{vir}}$ ($\mathrm{Mpc}/h$)")
    ax.set_ylabel(r"3D Cosmic-Web Virialized Fraction $f_{\mathrm{vir,3D}}(z=0)$ (%)")
    ax.set_title(r"(D) Independent 3-Survey Measurement of $R_{\mathrm{vir}}$", fontweight="bold", pad=8)
    ax.set_xlim(3.2, 11.8)
    ax.set_ylim(5.0, 34.0)
    ax.grid(alpha=0.25)
    ax.legend(loc="lower left", frameon=True, facecolor="white", framealpha=0.94, fontsize=7.5)

    fig.savefig(OUT_PATH, dpi=200)
    plt.close(fig)
    print(f"Saved {OUT_PATH}")


if __name__ == "__main__":
    main()
