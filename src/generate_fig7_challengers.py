"""
Generate Figure 7: Beyond-LCDM Model Leaderboard (Delta ln Z & Delta BIC vs Flat LCDM)
and Effective Equation-of-State w_eff(z) Trajectory for CCBH_general_k (Lambda=0, NEC)
vs. w0waCDM and Flat LCDM.
"""
import json
import os
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, "src")
from task9_beyond_lcdm_challengers import solve_ccbh_background, _U_GRID, _Z_GRID


def main():
    with open("results/task9_beyond_lcdm_challengers.json") as f:
        t9 = json.load(f)

    plt.rcParams.update({
        "font.size": 10,
        "axes.labelsize": 11,
        "axes.titlesize": 11.5,
        "legend.fontsize": 9,
        "figure.dpi": 180,
    })

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 5.0), gridspec_kw={"wspace": 0.28})

    # ------------------------------------------------------------------
    # Panel A: Joint Bayesian Evidence Delta ln Z vs Flat LCDM
    # ------------------------------------------------------------------
    labels = [
        "CCBH ($k=2.27$, MD14, $\\Lambda=0$)\n[7 params, NEC]",
        "$w_0 w_a$CDM\n[8 params, phantom]",
        "CCBH baryon-only ($k=2.47, z_p=2.4$)\n[8 params, $f_{\\rm dep}=11\\%$, $\\Lambda=0$]",
        "Flat $\\Lambda$CDM\n[6 params]",
        "CCBH ($k=3$, free $z_p$)\n[7 params, $\\Lambda=0$]",
        "CCBH ($k=3$, MD14)\n[6 params, $\\Lambda=0$]",
        "Collapse Morphon\n[7 params, $\\Lambda=0$]",
    ]
    keys = ["CCBH_general_k", "w0waCDM", "CCBH_kz_baryon", "Flat_LCDM", "CCBH_free_zpeak", "CCBH_MD14", "Collapse_Morphon"]
    z0_55 = t9["zmin_0.055"]["Flat_LCDM"]["logZ"]
    z0_75 = t9["zmin_0.075"]["Flat_LCDM"]["logZ"]
    dlnZ_55 = [t9["zmin_0.055"][k]["logZ"] - z0_55 for k in keys]
    dlnZ_75 = [t9["zmin_0.075"][k]["logZ"] - z0_75 for k in keys]

    y = np.arange(len(labels))
    h = 0.36
    ax1.barh(y - h / 2, dlnZ_55, height=h, color="#1f77b4", alpha=0.9, label=r"$z_{\min}=0.055$ ($N_{\rm SN}=1032$)")
    ax1.barh(y + h / 2, dlnZ_75, height=h, color="#ff7f0e", alpha=0.9, label=r"$z_{\min}=0.075$ ($N_{\rm SN}=982$)")
    ax1.axvline(0, color="#222222", lw=1.0)
    ax1.axvline(5.0, color="#2ca02c", lw=1.0, ls="--", alpha=0.7, label=r"Decisive ($\Delta\ln Z=+5$)")
    ax1.set_yticks(y)
    ax1.set_yticklabels(labels, fontsize=9)
    ax1.invert_yaxis()
    ax1.set_xlabel(r"$\Delta \ln Z$ vs. Flat $\Lambda$CDM (P+1690 + DESI DR2 + Planck)")
    ax1.set_title("A. Bayesian Evidence Leaderboard")
    ax1.set_xlim(-11.5, 13.8)
    ax1.grid(True, axis="x", alpha=0.25, ls=":")
    ax1.legend(loc="lower right", frameon=True, framealpha=0.94, fontsize=8.3)

    for i, (v55, v75) in enumerate(zip(dlnZ_55, dlnZ_75)):
        if keys[i] != "Flat_LCDM":
            ax1.text(v55 + (0.3 if v55 >= 0 else -0.3), i - h / 2, f"{v55:+.1f}",
                     va="center", ha="left" if v55 >= 0 else "right", fontsize=8, color="#1f77b4", fontweight="bold")
            ax1.text(v75 + (0.3 if v75 >= 0 else -0.3), i + h / 2, f"{v75:+.1f}",
                     va="center", ha="left" if v75 >= 0 else "right", fontsize=8, color="#d65f00", fontweight="bold")

    # ------------------------------------------------------------------
    # Panel B: Effective Equation of State w_eff(z)
    # ------------------------------------------------------------------
    z_plot = np.linspace(0.0, 2.5, 250)
    p_w0wa = t9["zmin_0.055"]["w0waCDM"]["posteriors"]
    w0, wa = p_w0wa["w0"][0], p_w0wa["wa"][0]
    w_cpl = w0 + wa * (z_plot / (1.0 + z_plot))

    p_gk = t9["zmin_0.055"]["CCBH_general_k"]["posteriors"]
    bg_gk = solve_ccbh_background(p_gk["Om_early"][0], p_gk["H0"][0], z_peak=1.86, k_coup=p_gk["k_coup"][0])
    w_gk_grid = -1.0 + (1.0 / 3.0) * np.gradient(np.log(np.maximum(bg_gk["Om_bh_z"], 1e-30)), _U_GRID)
    w_gk = np.interp(z_plot, _Z_GRID, w_gk_grid)

    p_md = t9["zmin_0.055"]["CCBH_MD14"]["posteriors"]
    bg_md = solve_ccbh_background(p_md["Om_early"][0], p_md["H0"][0], z_peak=1.86, k_coup=3.0)
    w_md_grid = -1.0 + (1.0 / 3.0) * np.gradient(np.log(np.maximum(bg_md["Om_bh_z"], 1e-30)), _U_GRID)
    w_md = np.interp(z_plot, _Z_GRID, w_md_grid)

    p_kb = t9["zmin_0.055"]["CCBH_kz_baryon"]["posteriors"]
    bg_kb = solve_ccbh_background(p_kb["Om_early"][0], p_kb["H0"][0], z_peak=p_kb["z_peak"][0], k_coup=p_kb["k_coup"][0])
    w_kb_grid = -1.0 + (1.0 / 3.0) * np.gradient(np.log(np.maximum(bg_kb["Om_bh_z"], 1e-30)), _U_GRID)
    w_kb = np.interp(z_plot, _Z_GRID, w_kb_grid)

    ax2.axhline(-1.0, color="#222222", lw=1.4, ls=":", label=r"Flat $\Lambda$CDM ($w \equiv -1$)")
    ax2.plot(z_plot, w_cpl, color="#1f77b4", lw=2.0, ls="--",
             label=f"$w_0 w_a$CDM ($w_0={w0:.2f}, w_a={wa:.2f}$)")
    ax2.plot(z_plot, w_gk, color="#d62728", lw=2.3,
             label=f"CCBH ($k={p_gk['k_coup'][0]:.2f}$, MD14, $\\Lambda=0$)")
    ax2.plot(z_plot, w_kb, color="#9467bd", lw=2.0,
             label=f"CCBH baryon-only ($k={p_kb['k_coup'][0]:.2f}, z_p={p_kb['z_peak'][0]:.1f}$)")
    ax2.plot(z_plot, w_md, color="#2ca02c", lw=1.6, ls="-.",
             label=r"CCBH ($k=3.00$, MD14, $\Lambda=0$)")

    ax2.fill_between(z_plot, -1.8, -1.0, color="#eeeeee", alpha=0.55)
    ax2.text(2.42, -1.52, "Apparent phantom region ($w_{\\rm eff} < -1$)\n"
             "(no ghost in CCBH: matter $\\to$ BH conversion)",
             ha="right", va="bottom", fontsize=8.0, color="#555555")
    ax2.set_xlabel(r"Redshift $z$")
    ax2.set_ylabel(r"Effective Equation of State $w_{\rm eff}(z)$")
    ax2.set_title(r"B. Emergent $w_{\rm eff}(z)$ Without Primordial $\Lambda$")
    ax2.set_xlim(0.0, 2.5)
    ax2.set_ylim(-1.60, -0.55)
    ax2.grid(True, alpha=0.25, ls=":")
    ax2.legend(loc="upper right", frameon=True, framealpha=0.94, fontsize=8.3)

    fig.suptitle(
        r"Confronting $\Lambda=0$ Challengers Against Flat $\Lambda$CDM (Pantheon+ + DESI DR2 + Planck 2018)",
        fontsize=12.3, fontweight="bold", y=0.99
    )
    os.makedirs("results/figures", exist_ok=True)
    out_path = "results/figures/fig7_beyond_lcdm_challengers.png"
    fig.savefig(out_path, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {out_path}")


if __name__ == "__main__":
    main()
