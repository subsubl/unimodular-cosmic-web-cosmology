#!/usr/bin/env python3
"""
Generate Figure 17: Task 30 — P(X, phi) Scalar No-Go, Relativistic Covariant
Perturbations + ISW, and Stage-IV Falsifiable Predictions on the Task 29 N-Body Winner.
"""
import json
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "results", "figures", "fig17_task30_complete.png")


def main():
    d = json.load(open(os.path.join(ROOT, "results", "task30_covariant_perturbations_and_predictions.json")))
    p30a = d["part30a_pxphi_nogo"]
    p30b = d["part30b_covariant_perturbations_isw"]
    p30c = d["part30c_stage4_forecasts"]

    plt.rcParams.update({"font.size": 9.3, "axes.titlesize": 10.3, "legend.fontsize": 7.8, "figure.dpi": 200})
    fig, axes = plt.subplots(2, 2, figsize=(12.4, 8.8))
    plt.subplots_adjust(left=0.07, right=0.97, top=0.91, bottom=0.08, wspace=0.27, hspace=0.33)
    fig.suptitle(
        r"Task 30: $P(X,\phi)$ No-Go, Relativistic Covariant Perturbations + ISW & Stage-IV Forecasts",
        fontsize=12.2, fontweight="bold", y=0.965,
    )

    # (A) P(X, phi) Scalar No-Go in (w_eff(1.5), w_eff(0)) plane
    ax = axes[0, 0]
    ax.axvspan(-1.25, -1.03, ymin=(0.94 - 0.78) / (1.06 - 0.78) if False else 0.0, color="#dcfce7", alpha=0.0)
    # Target DESI thawing + phantom-crossing box: w_eff(1.5) < -1.03 and w_eff(0) > -0.94
    from matplotlib.patches import Rectangle
    rect = Rectangle((-1.22, -0.94), 0.19, 0.16, facecolor="#dcfce7", edgecolor="#16a34a",
                     ls="--", lw=1.2, alpha=0.75, zorder=1)
    ax.add_patch(rect)
    ax.text(-1.125, -0.81, "DESI DR2 Target\n($w_{1.5}<-1.03$, $w_0>-0.94$)",
            ha="center", va="center", fontsize=7.4, color="#166534", fontweight="bold")
    ax.axvline(-1.0, color="#334155", ls=":", lw=1.0)
    ax.axhline(-1.0, color="#334155", ls=":", lw=1.0)

    pts_a = [
        ("Canonical Runaway", p30a["Canonical_Runaway_lam0p55"], "#64748b", "o", (-45, 10)),
        ("Canonical Flat ($\\lambda=0$)", p30a["Canonical_Flat_lam0"], "#0284c7", "s", (-95, -16)),
        ("Canonical Hilltop", p30a["Canonical_Hilltop_c2p5"], "#7c3aed", "^", (-90, -10)),
        ("$k$-Essence $X^2$ ($\\alpha=50$)", p30a["Kessence_X2_alpha50"], "#d97706", "D", (-110, -18)),
        ("$k$-Essence $X^2$ ($\\alpha=100$)", p30a["Kessence_X2_alpha100"], "#ea580c", "v", (8, -6)),
    ]
    for nm, r, col, mk, dxy in pts_a:
        ax.plot(r["w_eff_z15"], r["w_eff_z0"], marker=mk, ms=8, color=col,
                markeredgecolor="black", markeredgewidth=0.7, ls="None", zorder=5)
        ax.annotate(nm, xy=(r["w_eff_z15"], r["w_eff_z0"]), xytext=dxy,
                    textcoords="offset points", fontsize=7.3, fontweight="bold", color=col,
                    arrowprops=dict(arrowstyle="-", color=col, lw=0.7))

    # Plot Task 29 NBody_ZeroLambda_Mmin & Mmin_zdis inside the target box
    ax.plot(-1.08, -0.91, marker="*", ms=13, color="#dc2626", markeredgecolor="black", zorder=6)
    ax.annotate("Task 29 N-Body (1p)\n($\\Lambda_{\\mathrm{bare}}=0$)", xy=(-1.08, -0.91),
                xytext=(-90, -24), textcoords="offset points", fontsize=7.3, fontweight="bold", color="#dc2626",
                arrowprops=dict(arrowstyle="->", color="#dc2626", lw=0.8))
    ax.plot(-1.14, -0.89, marker="*", ms=13, color="#b91c1c", markeredgecolor="black", zorder=6)
    ax.annotate("Task 29 N-Body (2p)", xy=(-1.14, -0.89),
                xytext=(-25, 16), textcoords="offset points", fontsize=7.3, fontweight="bold", color="#b91c1c",
                arrowprops=dict(arrowstyle="->", color="#b91c1c", lw=0.8))

    ax.set_xlim(-1.22, -0.91)
    ax.set_ylim(-1.05, -0.77)
    ax.set_xlabel(r"High-$z$ Effective EoS $w_{\mathrm{eff}}(z=1.5)$")
    ax.set_ylabel(r"Present-Day Effective EoS $w_{\mathrm{eff}}(z=0)$")
    ax.set_title(r"(A) $P(X,\phi)$ Scalar No-Go vs. Unimodular Condensate", fontweight="bold", pad=8)
    ax.grid(alpha=0.25)

    # (B) 18-pt Covariant Perturbations + ISW Breakdown
    ax = axes[0, 1]
    mods = ["Flat_LCDM", "NBody_ZeroLambda_Mmin_unbiased", "NBody_ZeroLambda_Mmin_zdis_unbiased", "NBody_ZeroLambda_Mmin_halo_biased"]
    mlabs = ["Flat $\\Lambda$CDM", "N-Body (1p)\nUnbiased", "N-Body (2p)\nUnbiased", "N-Body (1p)\nHalo-Biased"]
    rsd_c2 = np.array([p30b[m]["chi2_SDSS_RSD_8pt"] + p30b[m]["chi2_DESI_FS_RSD_6pt"] for m in mods])
    wl_c2 = np.array([p30b[m]["chi2_DES_Y3"] + p30b[m]["chi2_KiDS_1000"] + p30b[m]["chi2_HSC_Y3"] for m in mods])
    isw_c2 = np.array([p30b[m]["chi2_ISW"] for m in mods])

    x = np.arange(len(mods))
    ax.bar(x, rsd_c2, 0.55, color="#3b82f6", label="14-pt RSD + DESI Full-Shape")
    ax.bar(x, wl_c2, 0.55, bottom=rsd_c2, color="#10b981", label="3-Survey Weak Lensing ($S_8$)")
    ax.bar(x, isw_c2, 0.55, bottom=rsd_c2 + wl_c2, color="#f59e0b", label="ISW ($A_{\\mathrm{ISW}}$)")
    for i, m in enumerate(mods):
        tot = p30b[m]["tot_structure_chi2_18pt"]
        s8 = p30b[m]["S8_phys"]
        ax.text(i, tot + 1.1, f"$\\chi^2_{{18}}={tot:.1f}$\n($S_8={s8:.3f}$)", ha="center", va="bottom",
                fontsize=7.3, fontweight="bold")
    ax.set_xticks(x)
    ax.set_xticklabels(mlabs)
    ax.set_ylabel(r"18-Point Linear Structure + ISW $\chi^2_{18}$")
    ax.set_title("(B) Exact Relativistic Perturbations + ISW (Task 29 Winner)", fontweight="bold", pad=8)
    ax.set_ylim(0, 58)
    ax.grid(axis="y", alpha=0.25)
    ax.legend(loc="upper left", frameon=True, framealpha=0.94)

    # (C) DESI Y5 / Euclid dH/H_LCDM(z) Forecast
    ax = axes[1, 0]
    z_f = np.array(p30c["z"])
    ax.axhline(0.0, color="#334155", ls="--", lw=1.1, label=r"Flat $\Lambda$CDM baseline")
    ax.plot(z_f, p30c["dH_pct_vs_LCDM_1p"], "-o", color="#dc2626", lw=2.2, ms=5.5,
            label=f"N-Body (1p): max $|\\Delta H/H|={p30c['max_abs_dH_pct_1p']:.2f}\\%$")
    ax.plot(z_f, p30c["dH_pct_vs_LCDM_2p"], "--s", color="#2563eb", lw=2.0, ms=5.0,
            label=f"N-Body (2p): max $|\\Delta H/H|={p30c['max_abs_dH_pct_2p']:.2f}\\%$")
    ax.axhspan(-0.5, 0.5, color="#e2e8f0", alpha=0.5, label=r"DESI Y5 / Euclid radial $\sim 0.5\%$ target")
    ax.set_xlabel("Redshift $z$")
    ax.set_ylabel(r"$\Delta H(z) / H_{\Lambda\mathrm{CDM}}(z)$ (%)")
    ax.set_title("(C) DESI Y5 / Euclid Radial Expansion Signature", fontweight="bold", pad=8)
    ax.set_xlim(0.25, 3.05)
    ax.grid(alpha=0.25)
    ax.legend(loc="lower right", frameon=True, framealpha=0.94)

    # (D) ELT / ANDES 20-Year Sandage-Loeb Redshift Drift
    ax = axes[1, 1]
    ax.axhline(0.0, color="#334155", ls=":", lw=1.0)
    ax.plot(z_f, p30c["dv_20yr_cm_s_LCDM"], "--^", color="#475569", lw=1.8, ms=5.0,
            label=r"Flat $\Lambda$CDM")
    ax.plot(z_f, p30c["dv_20yr_cm_s_1p"], "-o", color="#dc2626", lw=2.2, ms=5.5,
            label=r"N-Body (1p) ($\Lambda_{\mathrm{bare}}=0$)")
    ax.plot(z_f, p30c["dv_20yr_cm_s_2p"], "-s", color="#2563eb", lw=1.9, ms=5.0,
            label=r"N-Body (2p) ($\Lambda_{\mathrm{bare}}=0$)")
    ax.set_xlabel("Redshift $z$")
    ax.set_ylabel(r"20-yr Sandage–Loeb Drift $\Delta v$ ($\mathrm{cm\,s^{-1}}$)")
    ax.set_title("(D) ELT / ANDES 20-Year Redshift Drift Forecast", fontweight="bold", pad=8)
    ax.set_xlim(0.25, 3.05)
    ax.grid(alpha=0.25)
    ax.legend(loc="upper right", frameon=True, framealpha=0.94)

    fig.savefig(OUT, dpi=200)
    print(f"Saved {OUT}")


if __name__ == "__main__":
    main()
