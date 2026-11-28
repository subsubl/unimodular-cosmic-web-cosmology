"""
Generate Figure 10: Kill-Switch Resolution & Next-Generation Forecasts —
  Panel A: Pantheon+ P+1690 z_min & PV=250 km/s Delta BIC stability (Task 18)
  Panel B: Exact GR LTB 2e13 M_sun Turnaround Virialization k_loc(t) -> 0
           and S8 clustering bracket vs. DES-Y3 / KiDS-1000 (Task 18)
  Panel C: DESI Y5 / Euclid Expansion Residuals Delta H / H_LCDM (Task 19B)
  Panel D: ELT/ANDES 20-year Sandage-Loeb Redshift Drift Delta v(z) (Task 19B)
"""
import json
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def main():
    with open("results/task18_killswitch_audit.json") as f:
        t18 = json.load(f)
    with open("results/task19_uncertainties_and_forecasts.json") as f:
        t19 = json.load(f)

    plt.rcParams.update({
        "font.size": 9.5,
        "axes.labelsize": 10.5,
        "axes.titlesize": 11.0,
        "legend.fontsize": 8.0,
        "figure.dpi": 200,
    })

    fig, axes = plt.subplots(2, 2, figsize=(13.0, 9.2), gridspec_kw={"hspace": 0.30, "wspace": 0.24})
    axA, axB = axes[0, 0], axes[0, 1]
    axC, axD = axes[1, 0], axes[1, 1]

    # ------------------------------------------------------------------
    # Panel A: Pantheon+ z_min & PV Delta BIC stability (KS-2 & KS-4A)
    # ------------------------------------------------------------------
    cuts = [
        ("z0.000_pv0", "$z_{\\min}=0$\n(all 1690)"),
        ("z0.000_pv250", "$z_{\\min}=0$\n(PV 250)"),
        ("z0.023_pv0", "$z_{\\min}=0.023$\n(1358)"),
        ("z0.055_pv0", "$z_{\\min}=0.055$\n(1032)"),
        ("z0.075_pv0", "$z_{\\min}=0.075$\n(982)"),
        ("z0.100_pv0", "$z_{\\min}=0.100$\n(955)"),
    ]
    x = np.arange(len(cuts))
    w = 0.26
    dbic_md = [t18["ks2_ks4a_pantheon_zmin_pv"][k]["models"]["PS_VD_CCBH_MD14"]["delta_BIC_vs_LCDM"] for k, _ in cuts]
    dbic_hi = [t18["ks2_ks4a_pantheon_zmin_pv"][k]["models"]["PS_VD_CCBH_hiZ"]["delta_BIC_vs_LCDM"] for k, _ in cuts]
    dbic_w0 = [t18["ks2_ks4a_pantheon_zmin_pv"][k]["models"]["w0waCDM"]["delta_BIC_vs_LCDM"] for k, _ in cuts]

    axA.bar(x - w, dbic_md, width=w, color="#d62728", alpha=0.92, label="PS-VD-CCBH MD14 ($k=7$)")
    axA.bar(x, dbic_hi, width=w, color="#9467bd", alpha=0.92, label="PS-VD-CCBH high-$z$ ($k=7$)")
    axA.bar(x + w, dbic_w0, width=w, color="#1f77b4", alpha=0.88, label="$w_0 w_a$CDM ($k=8$)")
    axA.axhline(0.0, color="#222222", lw=1.0)
    axA.axhline(-6.0, color="#2ca02c", lw=1.0, ls="--", alpha=0.8, label=r"Strong threshold ($\Delta{\rm BIC}=-6$)")
    axA.set_xticks(x)
    axA.set_xticklabels([lbl for _, lbl in cuts], fontsize=8.0)
    axA.set_ylabel(r"$\Delta{\rm BIC}$ vs. Flat $\Lambda$CDM")
    axA.set_title("A. Pantheon+ $z_{\\min}$ & PV Kill-Switch Stress Test")
    axA.set_ylim(-60.0, 5.0)
    axA.grid(True, axis="y", alpha=0.25, ls=":")
    axA.legend(loc="lower right", frameon=True, framealpha=0.95)

    # ------------------------------------------------------------------
    # Panel B: Exact GR LTB Turnaround k_loc(t) + S8 Clustering Bracket
    # ------------------------------------------------------------------
    th = np.linspace(0.08, np.pi, 400)
    t_over_tta = (th - np.sin(th)) / np.pi
    k_loc_ltb = 3.0 * (1.5 * th - 1.5 * np.sin(th)) * np.sin(th) / ((1.0 - np.cos(th)) ** 2)
    # Use exact LTB derivative formula: k_loc = 3*(dotR/R)/(2/(3t)) = (9/2)*(t*dotR/R)
    # where t*dotR/R = (th - sin(th)) * sin(th) / (1 - cos(th))^2
    k_loc_ltb = 4.5 * (th - np.sin(th)) * np.sin(th) / ((1.0 - np.cos(th)) ** 2)

    axB.plot(t_over_tta, k_loc_ltb, color="#d62728", lw=2.3, label=r"Exact GR LTB shell ($M=2\times 10^{13} M_\odot$)")
    axB.axhline(0.0, color="#222222", lw=1.0, ls="--")
    axB.scatter([1.0], [0.0], color="#d62728", s=45, zorder=5)
    axB.annotate("Turnaround $H_{\\rm loc}=0$\n$\\delta_{\\rm ta}=4.56,\\ k_{\\rm loc}=0$",
                 xy=(1.0, 0.0), xytext=(0.62, 1.62),
                 arrowprops=dict(arrowstyle="->", color="#444444", lw=1.0),
                 fontsize=8.2, bbox=dict(boxstyle="round,pad=0.3", fc="#fff8f8", ec="#d62728", alpha=0.95))

    # Inset showing S8 clustering bracket vs DES-Y3 / KiDS-1000 cleanly in lower-left space
    inset = axB.inset_axes([0.11, 0.13, 0.45, 0.34])
    s8_d = t18["ks4b_s8_clustering_bracket"]
    inset.axvspan(0.776 - 0.017, 0.776 + 0.017, color="#2ca02c", alpha=0.18, label="DES-Y3")
    inset.axvspan(0.759 - 0.024, 0.759 + 0.024, color="#1f77b4", alpha=0.14, label="KiDS-1000")
    models_s8 = [("PS_VD_CCBH_hiZ", "hiZ", "#9467bd", 0), ("PS_VD_CCBH_MD14", "MD14", "#d62728", 1), ("Flat_LCDM", r"$\Lambda$CDM", "#444444", 2)]
    for mk, mlbl, mc, yy in models_s8:
        lo_s, hi_s = s8_d[mk]["S8_undepl_ODE"], s8_d[mk]["S8_tot_CAMB"]
        if abs(hi_s - lo_s) < 1e-4:
            inset.plot([lo_s], [yy], "o", color=mc, ms=5)
        else:
            inset.plot([lo_s, hi_s], [yy, yy], "o-", color=mc, lw=2.2, ms=4.5)
    inset.set_yticks([0, 1, 2])
    inset.set_yticklabels(["hiZ", "MD14", r"$\Lambda$CDM"], fontsize=7.5)
    inset.set_xlim(0.73, 0.84)
    inset.set_ylim(-0.6, 2.6)
    inset.set_xlabel("$S_8$ bracket", fontsize=7.6)
    inset.set_title("Task 18 $S_8$ vs. DES/KiDS", fontsize=7.8)
    inset.tick_params(axis="x", labelsize=6.8)

    axB.set_xlim(0.0, 1.05)
    axB.set_ylim(-0.25, 3.25)
    axB.set_xlabel(r"Scaled Cosmic Time $t / t_{\rm ta}$ (since $z=1000$)")
    axB.set_ylabel(r"Local Coupling $k_{\rm loc}(t) = 3 H_{\rm loc}/\bar{H}$")
    axB.set_title("B. Exact GR LTB Virial Turnaround & $S_8$ Bracket")
    axB.grid(True, alpha=0.25, ls=":")
    axB.legend(loc="upper right", frameon=True, framealpha=0.95)

    # ------------------------------------------------------------------
    # Panel C: DESI Y5 / Euclid Delta H(z)/H_LCDM
    # ------------------------------------------------------------------
    fc = t19["part19b_nextgen_forecasts"]
    z_g = np.array(fc["z_grid"])
    axC.axhspan(-0.5, 0.5, color="#e2e8f0", alpha=0.7, label=r"$\pm 0.5\%$ DESI Y5 / Euclid target band")
    axC.axhline(0.0, color="#222222", lw=1.0, ls=":")
    styles = [
        ("PS_VD_CCBH_MD14", "PS-VD-CCBH MD14", "#d62728", "-", 2.3),
        ("PS_VD_CCBH_hiZ", "PS-VD-CCBH high-$z$", "#9467bd", "-", 2.2),
        ("w0waCDM", "$w_0 w_a$CDM (phantom)", "#1f77b4", "--", 1.9),
    ]
    for mk, lbl, col, ls, lw in styles:
        axC.plot(z_g, fc["models"][mk]["dH_pct_curve"], color=col, ls=ls, lw=lw, label=lbl)

    axC.set_xlim(0.0, 3.0)
    axC.set_xlabel("Redshift $z$")
    axC.set_ylabel(r"$\Delta H(z) / H_{\Lambda{\rm CDM}}(z)$ [%]")
    axC.set_title("C. DESI Y5 & Euclid Expansion-Rate Discriminant")
    axC.grid(True, alpha=0.25, ls=":")
    axC.legend(loc="lower right", frameon=True, framealpha=0.95)

    # ------------------------------------------------------------------
    # Panel D: ELT/ANDES 20-year Redshift Drift Delta v(z)
    # ------------------------------------------------------------------
    axD.axvspan(2.0, 4.0, color="#fef3c7", alpha=0.65, label=r"ELT/ANDES Ly-$\alpha$ window ($2 \leq z \leq 4$)")
    axD.axhline(0.0, color="#222222", lw=1.0, ls=":")
    axD.plot(z_g, fc["models"]["Flat_LCDM"]["dv_20yr_cm_s_curve"], color="#555555", ls=":", lw=1.7, label=r"Flat $\Lambda$CDM")
    for mk, lbl, col, ls, lw in styles:
        axD.plot(z_g, fc["models"][mk]["dv_20yr_cm_s_curve"], color=col, ls=ls, lw=lw, label=lbl)

    axD.set_xlim(0.0, 4.5)
    axD.set_xlabel("Redshift $z$")
    axD.set_ylabel(r"20-yr Redshift Drift $\Delta v(z)$ [cm s$^{-1}$]")
    axD.set_title("D. ELT/ANDES Sandage–Loeb Redshift Drift Forecast")
    axD.grid(True, alpha=0.25, ls=":")
    axD.legend(loc="upper right", frameon=True, framealpha=0.95)

    fig.suptitle("Tasks 18–19: Kill-Switch Stress Tests, Exact GR Turnaround, and Next-Generation Forecasts",
                 fontsize=12.5, fontweight="bold", y=0.97)
    os.makedirs("results/figures", exist_ok=True)
    out_path = "results/figures/fig10_killswitches_and_forecasts.png"
    fig.savefig(out_path, dpi=220, bbox_inches="tight")
    print(f"Saved {out_path}")


if __name__ == "__main__":
    main()
