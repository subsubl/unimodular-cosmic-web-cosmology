#!/usr/bin/env python3
"""
Generate Figure 18: Task 31 — Official Cobaya Planck 2018 (Commander lowT + SimAll lowE
+ Plik-lite TTTEEE + Lensing) + DESI DR2 + DES-SN5YR + CC Joint Confrontation.
"""
import json
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "results", "figures", "fig18_cobaya_planck.png")


def main():
    d = json.load(open(os.path.join(ROOT, "results", "task31_cobaya_planck_plik.json")))
    mods = d["models"]
    order = ["Flat_LCDM", "w0waCDM", "PS_VD_CCBH_MD14", "NBody_ZeroLambda_Mmin", "NBody_ZeroLambda_Mmin_zdis"]
    labels = ["Flat $\\Lambda$CDM\n($k=7$)", "$w_0 w_a$CDM\n($k=9$)", "PS-VD-CCBH\nMD14 ($k=8$)",
              "N-Body (1p)\n($k=8, \\Lambda=0$)", "N-Body (2p)\n($k=9, \\Lambda=0$)"]

    plt.rcParams.update({"font.size": 9.3, "axes.titlesize": 10.3, "legend.fontsize": 7.8, "figure.dpi": 200})
    fig, axes = plt.subplots(2, 2, figsize=(12.4, 8.8))
    plt.subplots_adjust(left=0.07, right=0.97, top=0.91, bottom=0.08, wspace=0.27, hspace=0.33)
    fig.suptitle(
        "Task 31: Official Cobaya Planck 2018 (lowT + SimAll lowE + Plik-lite + Lensing) + DESI DR2 + DES-SN5YR",
        fontsize=12.0, fontweight="bold", y=0.965,
    )

    # (A) Delta chi^2 and Delta BIC vs Flat_LCDM
    ax = axes[0, 0]
    x = np.arange(len(order))
    dc2 = [mods[m]["delta_chi2_vs_LCDM"] for m in order]
    dbic = [mods[m]["delta_BIC_vs_LCDM"] for m in order]
    w = 0.34
    b1 = ax.bar(x - w / 2, dc2, w, color="#2563eb", alpha=0.88, edgecolor="#1e293b", label=r"$\Delta\chi^2_{\mathrm{tot}}$ vs. $\Lambda$CDM")
    b2 = ax.bar(x + w / 2, dbic, w, color="#dc2626", alpha=0.88, edgecolor="#1e293b", label=r"$\Delta\mathrm{BIC}$ ($N_{\mathrm{eff}}=2547$)")
    ax.axhline(0.0, color="#0f172a", lw=1.2)
    for bars in (b1, b2):
        for b in bars:
            v = b.get_height()
            if abs(v) < 0.01:
                continue
            va = "bottom" if v >= 0 else "top"
            dy = 0.35 if v >= 0 else -0.45
            ax.text(b.get_x() + b.get_width() / 2, v + dy, f"{v:+.1f}", ha="center", va=va, fontsize=7.2, fontweight="bold")
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=8.0)
    ax.set_ylabel(r"Score Relative to Flat $\Lambda$CDM")
    ax.set_title(r"(A) Joint $\Delta\chi^2$ and $\Delta\mathrm{BIC}$ Scorecard", fontweight="bold", pad=8)
    ax.set_ylim(-18.2, 7.2)
    ax.grid(axis="y", alpha=0.25)
    ax.legend(loc="lower right", frameon=True, framealpha=0.94)

    # (B) Per-probe Delta chi^2 breakdown vs Flat_LCDM
    ax = axes[0, 1]
    ref = mods["Flat_LCDM"]
    probes = [
        ("chi2_plik_TTTEEE", "Plik TTTEEE", "#3b82f6"),
        ("chi2_lowT", "Commander lowT", "#8b5cf6"),
        ("chi2_lensing", "Planck Lensing", "#06b6d4"),
        ("chi2_DESI_13", "DESI DR2 BAO", "#10b981"),
        ("chi2_DES5YR_1820", "DES-SN5YR", "#f59e0b"),
    ]
    x4 = np.arange(len(order) - 1)
    m4 = order[1:]
    l4 = labels[1:]
    w_p = 0.15
    for ip, (pk, plab, pcol) in enumerate(probes):
        vals = [mods[m][pk] - ref[pk] for m in m4]
        ax.bar(x4 + (ip - 2.0) * w_p, vals, w_p, color=pcol, alpha=0.9, edgecolor="#1e293b", lw=0.5, label=plab)
    ax.axhline(0.0, color="#0f172a", lw=1.1)
    ax.set_xticks(x4)
    ax.set_xticklabels(l4, fontsize=8.0)
    ax.set_ylabel(r"$\Delta\chi^2_{\mathrm{probe}}$ vs. Flat $\Lambda$CDM")
    ax.set_title("(B) Probe-by-Probe Improvement Breakdown", fontweight="bold", pad=8)
    ax.set_ylim(-9.8, 1.5)
    ax.grid(axis="y", alpha=0.25)
    ax.legend(loc="lower right", frameon=True, framealpha=0.94, ncol=2, fontsize=7.2)

    # (C) SimAll tau vs S_8 (showing tau stays locked at ~0.0544)
    ax = axes[1, 0]
    ax.axvspan(0.760, 0.782, color="#dcfce7", alpha=0.65, label=r"DES+KiDS+HSC WL $S_8$ $1\sigma$ band")
    ax.axhspan(0.0544 - 0.0073, 0.0544 + 0.0073, color="#dbeafe", alpha=0.45, label=r"Planck SimAll $\tau = 0.0544 \pm 0.0073$")
    cols = ["#334155", "#64748b", "#dc2626", "#0f766e", "#2563eb"]
    mks = ["s", "^", "*", "D", "o"]
    offs = [(-32, 10), (10, -10), (-62, -26), (12, 16), (10, -24)]
    for m, lab, col, mk, dxy in zip(order, ["Flat LCDM", "w0waCDM", "PS_VD_CCBH_MD14", "NBody (1p)", "NBody (2p)"], cols, mks, offs):
        s8 = mods[m]["S8"]
        tau = mods[m]["params"]["tau"]
        ms = 13 if mk == "*" else 8
        ax.plot(s8, tau, marker=mk, ms=ms, color=col, markeredgecolor="black", markeredgewidth=0.7, ls="None", zorder=5)
        ax.annotate(f"{lab}\n($S_8={s8:.3f}$)", xy=(s8, tau), xytext=dxy, textcoords="offset points",
                    fontsize=7.3, fontweight="bold", color=col, arrowprops=dict(arrowstyle="-", color=col, lw=0.7))
    ax.set_xlabel(r"$S_8 = \sigma_8 \sqrt{\Omega_{m0}/0.3}$")
    ax.set_ylabel(r"Optical Depth $\tau$ (SimAll low-$E$)")
    ax.set_title(r"(C) Real SimAll $\tau$ Anchor vs. $S_8$", fontweight="bold", pad=8)
    ax.set_xlim(0.755, 0.855)
    ax.set_ylim(0.048, 0.060)
    ax.grid(alpha=0.25)
    ax.legend(loc="upper left", frameon=True, framealpha=0.94, fontsize=7.4)

    # (D) H0 vs ombh2 consistency
    ax = axes[1, 1]
    for m, lab, col, mk, dxy in zip(order, ["Flat LCDM", "w0waCDM", "PS-VD-CCBH MD14", "NBody (1p)", "NBody (2p)"], cols, mks,
                                    [(-62, -16), (10, 8), (12, 6), (10, 8), (10, -14)]):
        h0 = mods[m]["params"]["H0"]
        ob = mods[m]["params"]["ombh2"]
        ms = 13 if mk == "*" else 8
        ax.plot(h0, ob, marker=mk, ms=ms, color=col, markeredgecolor="black", markeredgewidth=0.7, ls="None", zorder=5)
        ax.annotate(f"{lab}", xy=(h0, ob), xytext=dxy, textcoords="offset points",
                    fontsize=7.4, fontweight="bold", color=col, arrowprops=dict(arrowstyle="-", color=col, lw=0.7))
    ax.set_xlim(67.25, 68.35)
    ax.set_ylim(0.02242, 0.022565)
    ax.set_xlabel(r"$H_0$ ($\mathrm{km\,s^{-1}\,Mpc^{-1}}$)")
    ax.set_ylabel(r"Physical Baryon Density $\Omega_b h^2$")
    ax.set_title(r"(D) Post-Optimization $(H_0, \Omega_b h^2)$ Plane", fontweight="bold", pad=8)
    ax.grid(alpha=0.25)

    fig.savefig(OUT, dpi=200)
    print(f"Saved {OUT}")


if __name__ == "__main__":
    main()
