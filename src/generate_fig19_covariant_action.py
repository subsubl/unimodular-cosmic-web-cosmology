#!/usr/bin/env python3
"""
Generate Figure 19: Task 32 — The Complete Covariant Action Landscape
(All Scalar & Modified-Gravity Lagrangians Eliminated vs. Henneaux-Teitelboim
 theta-Screened Two-Phase Unimodular Action).
"""
import json
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "results", "figures", "fig19_covariant_action.png")


def main():
    t30 = json.load(open(os.path.join(ROOT, "results", "task30_covariant_perturbations_and_predictions.json")))["part30a_pxphi_nogo"]
    t32 = json.load(open(os.path.join(ROOT, "results", "task32_covariant_unimodular_action.json")))
    g3 = t32["horndeski_g3_audit"]
    ht = t32["ht_covariant_action"]

    plt.rcParams.update({"font.size": 9.3, "axes.titlesize": 10.3, "legend.fontsize": 7.8, "figure.dpi": 200})
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 5.0))
    plt.subplots_adjust(left=0.07, right=0.97, top=0.86, bottom=0.13, wspace=0.26)
    fig.suptitle(
        "Task 32: Covariant Action Landscape — Scalar/Horndeski No-Go vs. Henneaux–Teitelboim $\\theta_+$-Screened Action",
        fontsize=11.6, fontweight="bold", y=0.96,
    )

    # (A) Unified (w_eff(1.5), w_eff(0)) plane including Horndeski G3
    ax = axes[0]
    rect = Rectangle((-1.20, -0.94), 0.17, 0.16, facecolor="#dcfce7", edgecolor="#16a34a", ls="--", lw=1.2, alpha=0.75)
    ax.add_patch(rect)
    ax.text(-1.115, -0.81, "DESI DR2 Target\n($w_{1.5}<-1.03, w_0>-0.94$)", ha="center", va="center",
            fontsize=7.5, color="#166534", fontweight="bold")
    ax.axvline(-1.0, color="#334155", ls=":", lw=1.0)
    ax.axhline(-1.0, color="#334155", ls=":", lw=1.0)

    pts = [
        ("Canonical Runaway", t30["Canonical_Runaway_lam0p55"], "#64748b", "o", (-45, 12)),
        ("Canonical Flat", t30["Canonical_Flat_lam0"], "#0284c7", "s", (-80, -14)),
        ("Canonical Hilltop", t30["Canonical_Hilltop_c2p5"], "#7c3aed", "^", (-88, -10)),
        ("$k$-Essence $X^2$", t30["Kessence_X2_alpha100"], "#ea580c", "v", (8, -6)),
        ("Horndeski $G_3$ ($g_3=1$)", g3["G3_plusX_g1p0"], "#0f766e", "D", (-112, -16)),
        ("Horndeski $G_3$ ($g_3=5$)", g3["G3_plusX_g5p0"], "#14b8a6", "P", (-102, 10)),
    ]
    for nm, r, col, mk, dxy in pts:
        ax.plot(r["w_eff_z15"], r["w_eff_z0"], marker=mk, ms=8, color=col, markeredgecolor="black", markeredgewidth=0.7, ls="None", zorder=5)
        ax.annotate(nm, xy=(r["w_eff_z15"], r["w_eff_z0"]), xytext=dxy, textcoords="offset points",
                    fontsize=7.3, fontweight="bold", color=col, arrowprops=dict(arrowstyle="-", color=col, lw=0.7))

    w15_ht = float(np.interp(1.5, ht["z_grid"], ht["w_eff_z"]))
    w0_ht = ht["w_eff_z"][0]
    ax.plot(w15_ht, w0_ht, marker="*", ms=14, color="#dc2626", markeredgecolor="black", zorder=6)
    ax.annotate("HT Unimodular $\\theta_+$-Screened\n($\\Lambda_{\\mathrm{bare}}=0$, 3.8% DM)",
                xy=(w15_ht, w0_ht), xytext=(-40, -34), textcoords="offset points",
                fontsize=7.4, fontweight="bold", color="#dc2626", arrowprops=dict(arrowstyle="->", color="#dc2626", lw=0.9))

    ax.set_xlim(-1.20, -0.90)
    ax.set_ylim(-1.05, -0.77)
    ax.set_xlabel(r"High-$z$ Effective EoS $w_{\mathrm{eff}}(z=1.5)$")
    ax.set_ylabel(r"Present-Day Effective EoS $w_{\mathrm{eff}}(z=0)$")
    ax.set_title("(A) All Tested Scalar / $G_3$ Lagrangians vs. HT Action", fontweight="bold", pad=8)
    ax.grid(alpha=0.25)

    # (B) HT Two-Phase w_cond(z) and emergent w_eff(z)
    ax = axes[1]
    z = np.array(ht["z_grid"])
    ax.axhline(-1.0, color="#0f172a", ls="--", lw=1.2, label=r"Phantom divide $w = -1$ ($\Lambda$CDM)")
    ax.axhspan(-1.20, -1.0, color="#fef2f2", alpha=0.55)
    ax.plot(z, ht["w_cond_two_phase"], "-s", color="#2563eb", lw=2.1, ms=5,
            label=r"Brown–Kuchař Two-Phase $w_{\mathrm{cond}} = -(1 - f_{\mathrm{vir,NB}})$ ($\geq -1$)")
    ax.plot(z, ht["w_eff_z"], "-o", color="#dc2626", lw=2.4, ms=5.5,
            label=r"Emergent $w_{\mathrm{eff}}(z)$ ($\Lambda_{\mathrm{bare}}=0$, ghost-free)")
    ax.set_xlabel("Redshift $z$")
    ax.set_ylabel("Equation of State $w(z)$")
    ax.set_title("(B) Covariant Two-Phase Condensate & Ghost-Free Crossing", fontweight="bold", pad=8)
    ax.set_xlim(-0.05, 3.05)
    ax.set_ylim(-1.18, -0.78)
    ax.grid(alpha=0.25)
    ax.legend(loc="upper right", frameon=True, framealpha=0.94)

    fig.savefig(OUT, dpi=200)
    print(f"Saved {OUT}")


if __name__ == "__main__":
    main()
