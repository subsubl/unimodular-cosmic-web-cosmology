"""
Generate Figure 9: Multi-Survey Consistency Against Lambda —
Panel A: Delta BIC vs. Flat LCDM across Pantheon+ (z_min=0.055, 0.075) and
         DES-SN5YR Dovekie (2025, 1820 SNe Ia) + DESI DR2 + Planck 2018.
Panel B: 32 Model-Independent Cosmic Chronometers H(z) vs. PS-VD-CCBH,
         w0waCDM, and Flat LCDM.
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
from task13_des5yr_chronometers_lensing import CC_Z, CC_HZ, CC_ERR


def main():
    with open("results/task9_beyond_lcdm_challengers.json") as f:
        t9 = json.load(f)
    with open("results/task12_gr_virial_ccbh_astrophysics.json") as f:
        t12 = json.load(f)
    with open("results/task13_des5yr_chronometers.json") as f:
        t13 = json.load(f)

    plt.rcParams.update({
        "font.size": 9.8,
        "axes.labelsize": 11,
        "axes.titlesize": 11.5,
        "legend.fontsize": 8.4,
        "figure.dpi": 180,
    })

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.8, 5.0), gridspec_kw={"wspace": 0.27})

    # ------------------------------------------------------------------
    # Panel A: Multi-Survey Delta BIC vs Flat LCDM (negative = beats LCDM)
    # ------------------------------------------------------------------
    surveys = [
        "Pantheon+\n($z_{\\min}=0.055$)",
        "Pantheon+\n($z_{\\min}=0.075$)",
        "DES-SN5YR\n(Dovekie 2025)",
    ]
    b0_p55 = t9["zmin_0.055"]["Flat_LCDM"]["BIC"]
    b0_p75 = t9["zmin_0.075"]["Flat_LCDM"]["BIC"]
    b0_des = t13["des5yr_desi_planck"]["Flat_LCDM"]["BIC"]

    dbic_ps_md = [
        t12["zmin_0.055"]["PS_VD_CCBH_MD14"]["BIC"] - b0_p55,
        t12["zmin_0.075"]["PS_VD_CCBH_MD14"]["BIC"] - b0_p75,
        t13["des5yr_desi_planck"]["PS_VD_CCBH_MD14"]["BIC"] - b0_des,
    ]
    dbic_ps_hi = [
        t12["zmin_0.055"]["PS_VD_CCBH_hiZ"]["BIC"] - b0_p55,
        t12["zmin_0.075"]["PS_VD_CCBH_hiZ"]["BIC"] - b0_p75,
        t13["des5yr_desi_planck"]["PS_VD_CCBH_hiZ"]["BIC"] - b0_des,
    ]
    dbic_w0wa = [
        t9["zmin_0.055"]["w0waCDM"]["BIC"] - b0_p55,
        t9["zmin_0.075"]["w0waCDM"]["BIC"] - b0_p75,
        t13["des5yr_desi_planck"]["w0waCDM"]["BIC"] - b0_des,
    ]

    x = np.arange(len(surveys))
    w = 0.25
    ax1.bar(x - w, dbic_ps_md, width=w, color="#d62728", alpha=0.92, label=r"PS-VD-CCBH MD14 ($k=3$, $\Lambda=0$)")
    ax1.bar(x, dbic_ps_hi, width=w, color="#9467bd", alpha=0.92, label=r"PS-VD-CCBH high-$z$ ($k=3$, $f_{\rm dep}\approx 2.5\%$)")
    ax1.bar(x + w, dbic_w0wa, width=w, color="#1f77b4", alpha=0.88, label=r"$w_0 w_a$CDM ($k=4$, phantom)")
    ax1.axhline(0, color="#222222", lw=1.1)
    ax1.axhline(-6.0, color="#2ca02c", lw=1.0, ls="--", alpha=0.75, label=r"Strong preference ($\Delta{\rm BIC} \leq -6$)")

    for xi, vals, col, off in [
        (x - w, dbic_ps_md, "#b01515", -w),
        (x, dbic_ps_hi, "#6e3f9e", 0.0),
        (x + w, dbic_w0wa, "#14578a", +w),
    ]:
        for j, v in enumerate(vals):
            ax1.text(j + off, v + (-0.6 if v < 0 else 0.5), f"{v:+.1f}",
                     ha="center", va="top" if v < 0 else "bottom", fontsize=7.8, color=col, fontweight="bold")

    ax1.set_xticks(x)
    ax1.set_xticklabels(surveys, fontsize=9.2)
    ax1.set_ylabel(r"$\Delta{\rm BIC}$ vs. Flat $\Lambda$CDM (more negative = better)")
    ax1.set_title("A. Multi-Survey BIC Scorecard (SN + DESI DR2 + Planck)")
    ax1.set_ylim(-23.0, 8.0)
    ax1.grid(True, axis="y", alpha=0.25, ls=":")
    ax1.legend(loc="lower right", frameon=True, framealpha=0.94, fontsize=7.9)

    # ------------------------------------------------------------------
    # Panel B: 32 Cosmic Chronometers H(z)
    # ------------------------------------------------------------------
    z_pl = np.linspace(0.0, 2.1, 250)
    u_pl = np.log1p(z_pl)

    p_l = t13["des5yr_desi_planck"]["Flat_LCDM"]["posteriors"]
    H0_l, om_l = p_l["H0"][0], p_l["Om0"][0]
    Hz_l = H0_l * np.sqrt(om_l * ((1.0 + z_pl) ** 3) + (1.0 - om_l))

    p_w = t13["des5yr_desi_planck"]["w0waCDM"]["posteriors"]
    H0_w, om_w, w0_w, wa_w = p_w["H0"][0], p_w["Om0"][0], p_w["w0"][0], p_w["wa"][0]
    a_pl = 1.0 / (1.0 + z_pl)
    Hz_w = H0_w * np.sqrt(om_w * ((1.0 + z_pl) ** 3) + (1.0 - om_w) * (a_pl ** (-3*(1+w0_w+wa_w))) * np.exp(-3*wa_w*(1-a_pl)))

    p_ps = t13["des5yr_desi_planck"]["PS_VD_CCBH_MD14"]["posteriors"]
    bg_ps = solve_ps_vd_ccbh(p_ps["Om_early"][0], p_ps["H0"][0], p_ps["sigma_0"][0], z_peak=1.86)
    Hz_ps = p_ps["H0"][0] * np.interp(u_pl, _U_GRID, bg_ps["E"])

    ax2.errorbar(CC_Z, CC_HZ, yerr=CC_ERR, fmt="o", ms=4.0, color="#222222", ecolor="#666666",
                 elinewidth=0.9, capsize=2, label="32 Cosmic Chronometers $H(z)$", zorder=5)
    ax2.plot(z_pl, Hz_l, color="#555555", lw=1.6, ls=":",
             label=f"Flat $\\Lambda$CDM ($\\chi^2_{{32}}={t13['multishot_verification']['Flat_LCDM']['chi2_CC_32pt']:.1f}$)")
    ax2.plot(z_pl, Hz_w, color="#1f77b4", lw=1.8, ls="--",
             label=f"$w_0 w_a$CDM ($\\chi^2_{{32}}={t13['multishot_verification']['w0waCDM']['chi2_CC_32pt']:.1f}$)")
    ax2.plot(z_pl, Hz_ps, color="#d62728", lw=2.2,
             label=f"PS-VD-CCBH MD14 ($\\chi^2_{{32}}={t13['multishot_verification']['PS_VD_CCBH_MD14']['chi2_CC_32pt']:.1f}$)")

    ax2.set_xlabel(r"Redshift $z$")
    ax2.set_ylabel(r"$H(z)\;[\mathrm{km\;s^{-1}\;Mpc^{-1}}]$")
    ax2.set_title(r"B. Model-Independent Cosmic Chronometers $H(z)$")
    ax2.set_xlim(0.0, 2.08)
    ax2.set_ylim(50, 260)
    ax2.grid(True, alpha=0.25, ls=":")
    ax2.legend(loc="upper left", frameon=True, framealpha=0.94, fontsize=8.1)

    fig.suptitle(
        r"Independent Multi-Survey Stress Test: PS-VD-CCBH ($\Lambda=0$) Beats $\Lambda$CDM Across Pantheon+, DES-SN5YR & Chronometers",
        fontsize=11.6, fontweight="bold", y=0.99
    )
    os.makedirs("results/figures", exist_ok=True)
    out_path = "results/figures/fig9_multisurvey_challenger_consistency.png"
    fig.savefig(out_path, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {out_path}")


if __name__ == "__main__":
    main()
