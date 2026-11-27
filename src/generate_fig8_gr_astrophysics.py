"""
Generate Figure 8: First-Principles GR Press-Schechter Virialization-Decoupled
CCBH (PS-VD-CCBH) — Astrophysical k(z) Confrontation and Inferred Halo
Virialization Mass Scale M_vir via CAMB P(k).
"""
import json
import os
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, "src")
from task9_beyond_lcdm_challengers import _Z_GRID
from task12_gr_virial_ccbh_astrophysics import solve_ps_vd_ccbh


def main():
    with open("results/task12_gr_virial_ccbh_astrophysics.json") as f:
        t12 = json.load(f)

    plt.rcParams.update({
        "font.size": 9.8,
        "axes.labelsize": 11,
        "axes.titlesize": 11.5,
        "legend.fontsize": 8.4,
        "figure.dpi": 180,
    })

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.6, 5.1), gridspec_kw={"wspace": 0.27})

    # ------------------------------------------------------------------
    # Panel A: k_eff(z) = 3 * [1 - f_vir^PS(z)] vs Astrophysical Bounds
    # ------------------------------------------------------------------
    z_plot = np.linspace(0.0, 3.0, 300)
    p_md = t12["zmin_0.055"]["PS_VD_CCBH_MD14"]["posteriors"]
    p_hi = t12["zmin_0.055"]["PS_VD_CCBH_hiZ"]["posteriors"]

    bg_md = solve_ps_vd_ccbh(p_md["Om_early"][0], p_md["H0"][0], p_md["sigma_0"][0], z_peak=1.86)
    bg_hi = solve_ps_vd_ccbh(p_hi["Om_early"][0], p_hi["H0"][0], p_hi["sigma_0"][0], z_peak=3.50)

    k_md = np.interp(z_plot, _Z_GRID, bg_md["k_eff"])
    k_hi = np.interp(z_plot, _Z_GRID, bg_hi["k_eff"])

    # Farrah et al. (2023) 90% CL band across z in [0, 2.5]: 3.11 +1.19/-1.33 -> [1.78, 4.30]
    ax1.axhspan(1.78, 3.6, xmin=0.0, xmax=2.5 / 3.0, color="#1f77b4", alpha=0.10)
    ax1.errorbar([1.25], [3.11], xerr=[[1.25], [1.25]], yerr=[[1.33], [0.49]],
                 fmt="s", ms=5.5, color="#1f77b4", capsize=3, lw=1.4,
                 label=r"Farrah et al. (2023) Ellipticals ($k=3.11^{+1.19}_{-1.33}$, 90% CL)")

    # GWTC-3 universal-k upper bound at low z (k < 2.1, 2 sigma)
    ax1.plot([0.0, 0.7], [2.1, 2.1], color="#ff7f0e", lw=1.8, ls="--")
    ax1.annotate("", xy=(0.35, 1.72), xytext=(0.35, 2.1),
                 arrowprops=dict(arrowstyle="->", color="#ff7f0e", lw=1.6))
    ax1.text(0.38, 1.84, "GWTC-3 universal-$k$\nbound ($k<2.1$, $2\\sigma$)",
             color="#cc5500", fontsize=7.8, va="center")

    # Virialized local hosts (Gaia BH1/BH2, NGC 3201): H_loc = 0 => k_loc = 0
    ax1.scatter([0.03], [0.0], marker="*", s=130, color="#2ca02c", zorder=6,
                label=r"Virialized hosts ($H_{\rm loc}=0 \Rightarrow k_{\rm loc}=0$: Gaia, NGC 3201)")

    ax1.axhline(3.0, color="#555555", lw=1.0, ls=":", label=r"Unvirialized expanding limit ($k=3$)")
    ax1.plot(z_plot, k_md, color="#d62728", lw=2.3,
             label=f"PS-VD-CCBH MD14 ($\\Delta\\ln Z=+8.8/+11.1$, $\\bar k_{{0\\to 2.5}}={t12['verification_and_astrophysics']['PS_VD_CCBH_MD14']['k_bar_0_to_2p5']:.2f}$)")
    ax1.plot(z_plot, k_hi, color="#9467bd", lw=2.0, ls="-.",
             label=f"PS-VD-CCBH high-$z$ ($f_{{\\rm dep}}=2.5\\%, \\bar k_{{0\\to 2.5}}={t12['verification_and_astrophysics']['PS_VD_CCBH_hiZ']['k_bar_0_to_2p5']:.2f}$)")

    ax1.set_xlabel(r"Redshift $z$")
    ax1.set_ylabel(r"Effective Coupling Exponent $k_{\rm eff}(z) = 3[1 - f_{\rm vir}^{\rm PS}(z)]$")
    ax1.set_title(r"A. First-Principles GR $k_{\rm eff}(z)$ vs. Astrophysical Bounds")
    ax1.set_xlim(0.0, 3.0)
    ax1.set_ylim(-0.22, 3.65)
    ax1.grid(True, alpha=0.25, ls=":")
    ax1.legend(loc="lower right", frameon=True, framealpha=0.94, fontsize=7.6)

    # ------------------------------------------------------------------
    # Panel B: CAMB sigma(M) Mapping Cosmological sigma_0 -> M_vir
    # ------------------------------------------------------------------
    M_arr = np.array(t12["camb_sigma_M_curve"]["M_Msun"])
    sig_arr = np.array(t12["camb_sigma_M_curve"]["sigma_0"])

    ax2.semilogx(M_arr, sig_arr, color="#222222", lw=2.2, label=r"Exact `CAMB` linear variance $\sigma(M, z=0)$")
    ax2.axvspan(1e13, 1e14, color="#2ca02c", alpha=0.14, label=r"Galaxy groups & rich walls ($10^{13}$–$10^{14}\,M_\odot$)")
    ax2.axvspan(1e14, 1e15, color="#1f77b4", alpha=0.09, label=r"Massive galaxy clusters ($10^{14}$–$10^{15}\,M_\odot$)")

    v_md = t12["verification_and_astrophysics"]["PS_VD_CCBH_MD14"]
    v_hi = t12["verification_and_astrophysics"]["PS_VD_CCBH_hiZ"]
    s_md = p_md["sigma_0"][0]
    s_hi = p_hi["sigma_0"][0]

    ax2.scatter([v_md["M_vir_Msun"]], [s_md], color="#d62728", s=75, zorder=6,
                label=f"MD14 fit: $\\sigma_0={s_md:.2f} \\Rightarrow M_{{\\rm vir}}=1.5\\times 10^{{13}}\\,M_\\odot$")
    ax2.scatter([v_hi["M_vir_Msun"]], [s_hi], color="#9467bd", marker="D", s=65, zorder=6,
                label=f"High-$z$ fit: $\\sigma_0={s_hi:.2f} \\Rightarrow M_{{\\rm vir}}=3.3\\times 10^{{13}}\\,M_\\odot$")

    ax2.axhline(s_md, color="#d62728", lw=0.9, ls=":", alpha=0.7)
    ax2.axvline(v_md["M_vir_Msun"], color="#d62728", lw=0.9, ls=":", alpha=0.7)
    ax2.axhline(s_hi, color="#9467bd", lw=0.9, ls=":", alpha=0.7)
    ax2.axvline(v_hi["M_vir_Msun"], color="#9467bd", lw=0.9, ls=":", alpha=0.7)

    ax2.set_xlabel(r"Halo Virialization Mass Scale $M_{\rm vir}\;[M_\odot]$")
    ax2.set_ylabel(r"Linear Matter Variance $\sigma(M_{\rm vir}, z=0)$")
    ax2.set_title(r"B. Cosmologically Inferred $M_{\rm vir}$ Matches Galaxy Groups")
    ax2.set_xlim(1e11, 2e15)
    ax2.set_ylim(0.3, 3.0)
    ax2.grid(True, alpha=0.25, ls=":")
    ax2.legend(loc="upper right", frameon=True, framealpha=0.94, fontsize=7.8)

    fig.suptitle(
        r"First-Principles Press–Schechter GR Virialization Decoupling ($k_{\rm eff} = 3\langle H_{\rm loc}/\bar H\rangle$, 7 Params, $\Lambda=0$)",
        fontsize=11.9, fontweight="bold", y=0.99
    )
    os.makedirs("results/figures", exist_ok=True)
    out_path = "results/figures/fig8_gr_virial_ccbh_astrophysics.png"
    fig.savefig(out_path, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {out_path}")


if __name__ == "__main__":
    main()
