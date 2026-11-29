#!/usr/bin/env python3
"""Figure 16: Task 29 -- PM N-body validation of the cosmic-web inputs to the zero-Lambda condensate."""
import json
import os
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from task28b_add_web_rvir import compute_multi_R_2lpt_web

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "results", "figures", "fig16_nbody_validation.png")


def main():
    nb = json.load(open(os.path.join(ROOT, "results", "task29_nbody_web.json")))
    fit = json.load(open(os.path.join(ROOT, "results", "task29_nbody_zero_lambda_fit.json")))
    t28 = json.load(open(os.path.join(ROOT, "results", "task28_unimodular_dissipative_action.json")))
    plt.rcParams.update({"font.size": 9.5, "axes.titlesize": 10.5, "legend.fontsize": 8.0, "figure.dpi": 200})
    fig, axes = plt.subplots(2, 2, figsize=(12.2, 8.8))
    plt.subplots_adjust(left=0.07, right=0.97, top=0.91, bottom=0.08, wspace=0.27, hspace=0.33)
    fig.suptitle("Task 29: Real PM N-body Validation of the Cosmic-Web Inputs ($128^3$ particles, $L=256\\,\\mathrm{Mpc}/h$)",
                 fontsize=12.2, fontweight="bold", y=0.965)

    # (A) screening S(z): N-body vs homogeneous vs 2LPT toy
    ax = axes[0, 0]
    snaps = sorted(nb["snapshots"], key=lambda s: s["z"])
    z = np.array([s["z"] for s in snaps])
    i32 = nb["z_dis_grid"].index(3.2)
    ax.plot(z, [s["S_hom"][i32] for s in snaps], "--", color="#64748b", lw=2, label="Homogeneous $S_{\\mathrm{hom}}$")
    ax.plot(z, [s["S_m64"][i32] for s in snaps], "-s", color="#2563eb", ms=3.5, lw=1.6, label="N-body, 4 Mpc/$h$ density mesh")
    ax.plot(z, [s["S_m128"][i32] for s in snaps], "-o", color="#0f766e", ms=3.8, lw=2.2, label="N-body, 2 Mpc/$h$ density mesh")
    web = compute_multi_R_2lpt_web()
    zs = np.array(web["z_snaps"])
    o = np.argsort(zs)
    ax.plot(zs[o], web["S_table"][0][o], ":", color="#dc2626", lw=2.2, label="Task 28 2LPT toy ($R=3.6$, $200\\bar\\rho$ rule)")
    ax.set_xlim(0, 5)
    ax.set_xlabel("Redshift $z$")
    ax.set_ylabel(r"Mass-averaged screening $\langle S\rangle$ ($z_{\mathrm{dis}}=3.2$)")
    ax.set_title("(A) Late-time quenching is ~10%, not the toy's 22.6%", fontweight="bold", pad=8)
    ax.grid(alpha=0.25)
    ax.legend(loc="lower left", frameon=True, framealpha=0.94)

    # (B) halo mass fraction FoF vs ST at z=0
    ax = axes[0, 1]
    lm = np.array(nb["logM_grid"])
    fo = np.array([nb["fvir_nbody_FoF"][f"{m:g}"][-1] for m in lm])
    st = np.array([nb["fvir_sheth_tormen"][f"{m:g}"][-1] for m in lm])
    ax.plot(lm, fo, "-o", color="#0f766e", lw=2.2, label="N-body FoF ($b=0.2$)")
    ax.plot(lm, st, "--s", color="#7c3aed", lw=2.0, label="Sheth-Tormen (CAMB $\\sigma(M)$)")
    for m, a, b in zip(lm, fo, st):
        ax.text(m, a + 0.012, f"+{100*(a/b-1):.0f}%", ha="center", fontsize=7.5, color="#0f766e", fontweight="bold")
    ax.set_xlabel(r"$\log_{10}\,M_{\min}\,[M_\odot/h]$")
    ax.set_ylabel(r"Mass fraction in halos $>M_{\min}$ at $z=0$")
    ax.set_title("(B) FoF halos vs. Sheth-Tormen (FoF excess +14% to +79%)", fontweight="bold", pad=8)
    ax.set_ylim(0, 0.27)
    ax.grid(alpha=0.25)
    ax.legend(loc="upper right", frameon=True, framealpha=0.94)

    # (C) evidence comparison
    ax = axes[1, 0]
    sv = ["DES5YR_joint", "PantheonPlus_joint", "Union3_joint"]
    lab = ["DES-SN5YR", "Pantheon+", "Union3"]
    specs = [("2LPT toy (free $R_{\\mathrm{vir}}$)", "#dc2626",
              [t28["part28a_bayesian_penalty"][s]["Unimod_ZeroLambda_Web_Rvir"]["delta_logZ_vs_LCDM"] for s in sv]),
             ("N-body, free $M_{\\min}$ (3 params)", "#0f766e",
              [fit["part29b_bayesian_penalty"][s]["NBody_ZeroLambda_Mmin"]["delta_logZ_vs_LCDM"] for s in sv]),
             ("N-body, coarse mesh (3 params)", "#2563eb",
              [fit["part29b_bayesian_penalty"][s]["NBody_ZeroLambda_Mmin_m64"]["delta_logZ_vs_LCDM"] for s in sv]),
             ("N-body, free $M_{\\min}, z_{\\mathrm{dis}}$ (4 params)", "#d97706",
              [fit["part29b_bayesian_penalty"][s]["NBody_ZeroLambda_Mmin_zdis"]["delta_logZ_vs_LCDM"] for s in sv])]
    x = np.arange(3)
    w = 0.2
    for i, (nm, col, v) in enumerate(specs):
        bars = ax.bar(x + (i - 1.5) * w, v, w, color=col, alpha=0.88, edgecolor="#1e293b", lw=0.6, label=nm)
        for b, val in zip(bars, v):
            ax.text(b.get_x() + b.get_width() / 2, val + 0.15, f"{val:+.1f}", ha="center", fontsize=7, fontweight="bold")
    ax.axhline(0, color="k", lw=1.1)
    ax.axhline(2.5, color="#16a34a", ls="--", lw=0.9, alpha=0.7)
    ax.set_xticks(x)
    ax.set_xticklabels(lab)
    ax.set_ylabel(r"$\Delta \ln Z$ vs. Flat $\Lambda$CDM")
    ax.set_title("(C) The 3-for-3 sweep survives real N-body inputs", fontweight="bold", pad=8)
    ax.set_ylim(0, 9.2)
    ax.grid(axis="y", alpha=0.25)
    ax.legend(loc="upper left", frameon=True, framealpha=0.94, fontsize=7.4)

    # (D) M_min posteriors vs Task 19/25 PS mass scale
    ax = axes[1, 1]
    ax.axvspan(13.2, 14.0, color="#fef3c7", alpha=0.6, label="Task 12/19 PS halo scale")
    for xv, nm in ((np.log10(3.96e13), "Task 19 MD14"), (np.log10(5.35e13), "Task 25 MCMC MD14"), (np.log10(9.31e13), "Task 19 hiZ")):
        ax.axvline(xv, color="#92400e", ls=":", lw=1.3)
        ax.text(xv, 0.05, nm, rotation=90, va="bottom", ha="right", fontsize=7, color="#92400e")
    for k, (s, l, c) in enumerate(zip(sv, lab, ["#dc2626", "#7c3aed", "#2563eb"])):
        q = fit["part29b_bayesian_penalty"][s]["NBody_ZeroLambda_Mmin"]["posteriors"]["log10_Mmin"]
        ax.errorbar(q[0], 3.0 - k, xerr=[[q[2]], [q[1]]], fmt="s", color=c, ms=7, capsize=4, lw=2,
                    label=f"{l}: $\\log M_{{\\min}}={q[0]:.2f}^{{+{q[1]:.2f}}}_{{-{q[2]:.2f}}}$")
    m50 = np.log10(50 * nb["setup"]["m_part_msun_h"])
    ax.axvline(m50, color="#dc2626", lw=1.4, ls="-.")
    ax.text(m50 + 0.015, 3.62, "50-particle FoF floor", fontsize=7, color="#dc2626", ha="left", va="top")
    ax.set_xlim(13.4, 14.8)
    ax.set_ylim(-0.1, 3.7)
    ax.set_yticks([])
    ax.set_xlabel(r"$\log_{10}\,M_{\min}\,[M_\odot/h]$")
    ax.set_title("(D) Fitted halo threshold matches the independent PS scale", fontweight="bold", pad=8)
    ax.grid(alpha=0.25, axis="x")
    ax.legend(loc="lower right", frameon=True, framealpha=0.94, fontsize=7.4)

    fig.savefig(OUT, dpi=200)
    print("Saved", OUT)


if __name__ == "__main__":
    main()
