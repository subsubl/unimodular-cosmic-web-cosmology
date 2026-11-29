"""
Generate Figure 13: Unimodular Screened Dark-Sector Gravity (USDSG, Task 26) —
  Panel A: Bayesian Penalty Test (Delta ln Z across DES-SN5YR, Pantheon+, Union3)
  Panel B: Full-Boltzmann Planck CMB vs. 17-Point Structure Growth (S_8, RSD, WL)
  Panel C: Effective Dark-Sector w_eff(z) for all 3 USDSG Lagrangian Branches
  Panel D: Euclid DR1 Falsifiable Gravitational Slip (mu, Sigma, eta_slip) in
           Unscreened Filaments vs. Screened Cluster Cores (GR = 1)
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
from task26_unimodular_screened_gravity import (
    solve_usdsg_symmetron,
    solve_usdsg_nonminimal,
    solve_usdsg_screened_dm2phi,
)


def main():
    with open("results/task26_unimodular_screened_gravity.json") as f:
        t26 = json.load(f)

    bay = t26["part26a_bayesian_penalty_test"]
    aud = t26["part26b_c_camb_structure_euclid_slip"]
    oos = t26["part26d_blind_no_sn_zero_shot"]

    plt.rcParams.update({
        "font.size": 9.3,
        "axes.labelsize": 10.2,
        "axes.titlesize": 10.6,
        "legend.fontsize": 7.3,
        "figure.dpi": 200,
    })

    fig, axes = plt.subplots(2, 2, figsize=(13.6, 9.6), gridspec_kw={"hspace": 0.32, "wspace": 0.25})
    axA, axB = axes[0, 0], axes[0, 1]
    axC, axD = axes[1, 0], axes[1, 1]

    # ------------------------------------------------------------------
    # Panel A: Bayesian Penalty Test across all 3 SN Surveys (Delta ln Z)
    # ------------------------------------------------------------------
    m_list = [
        ("USDSG_Screened_DM2Phi", "USDSG Screened DM$\\to\\phi$\n($k=3$, 100% baryons, $\\alpha_c=0$)"),
        ("USDSG_NonMinimal_R_1p", "USDSG Non-Minimal $F(\\phi)R$\n($k=3$, 1 extra param)"),
        ("USDSG_NonMinimal_R_2p", "USDSG Non-Minimal $F(\\phi)R$\n($k=4$, 2 extra params)"),
        ("USDSG_Symmetron_CDM", "USDSG Symmetron CDM\n($k=4$, pure thawing)"),
        ("w0waCDM", "$w_0 w_a$CDM (CPL)\n($k=4$, phantom)"),
    ]
    y = np.arange(len(m_list))
    h = 0.25
    v_des = [bay["DES5YR_joint"][k]["delta_logZ_vs_LCDM"] for k, _ in m_list]
    v_pp = [bay["PantheonPlus_joint"][k]["delta_logZ_vs_LCDM"] for k, _ in m_list]
    v_u3 = [bay["Union3_joint"][k]["delta_logZ_vs_LCDM"] for k, _ in m_list]

    axA.axvspan(0.0, 10.0, color="#dcfce7", alpha=0.42)
    axA.axvspan(-2.5, 0.0, color="#fee2e2", alpha=0.40)
    axA.barh(y - h, v_des, height=h, color="#d62728", alpha=0.92, label="DES-SN5YR Dovekie + DESI + Planck + CC")
    axA.barh(y, v_u3, height=h, color="#ff7f0e", alpha=0.90, label="Union3 (22 bins) + DESI + Planck")
    axA.barh(y + h, v_pp, height=h, color="#1f77b4", alpha=0.88, label="Pantheon+ ($z\\geq 0.055$) + DESI + Planck + CC")
    axA.axvline(0.0, color="#222222", lw=1.2)
    axA.set_yticks(y)
    axA.set_yticklabels([lbl for _, lbl in m_list], fontsize=7.9)
    axA.invert_yaxis()
    axA.set_xlim(-2.4, 9.6)
    axA.set_xlabel(r"Bayesian Evidence $\Delta\ln Z$ vs. Flat $\Lambda$CDM ($>0$ beats $\Lambda$CDM)")
    axA.set_title("A. Bayesian Penalty Test Across All Three SN Surveys")
    axA.grid(True, axis="x", alpha=0.25, ls=":")
    axA.legend(loc="center right", bbox_to_anchor=(0.99, 0.56), frameon=True, framealpha=0.95, fontsize=6.9)

    # ------------------------------------------------------------------
    # Panel B: Planck 215-bin CMB vs. 17-Point Structure Growth (S_8, RSD, WL)
    # ------------------------------------------------------------------
    pts = [
        ("Flat_LCDM", "Flat $\\Lambda$CDM", "#555555", "s", (-48, 12)),
        ("USDSG_Symmetron_CDM", "Symmetron CDM\n(fails CMB/BIC)", "#ff7f0e", "^", (8, -22)),
        ("USDSG_NonMinimal_R_1p", "Non-Minimal $F(\\phi)R$ (1p)\n($S_8=0.811$, stronger $G_{\\rm eff}$)", "#1f77b4", "D", (-112, 12)),
        ("USDSG_Screened_DM2Phi", "Screened DM$\\to\\phi$\n($S_8=0.775, A_{\\phi\\phi}=1.005$)", "#16a34a", "*", (10, 6)),
    ]
    for key, lbl, col, mk, offs in pts:
        d = aud[key]
        ms = 140 if mk == "*" else 68
        axB.scatter([d["chi2_CMB_215"]], [d["tot_structure_17pt"]], color=col, marker=mk, s=ms, zorder=6, edgecolor="#111111", lw=0.7)
        axB.annotate(lbl, xy=(d["chi2_CMB_215"], d["tot_structure_17pt"]), xytext=offs,
                     textcoords="offset points", fontsize=7.6, fontweight="bold" if key == "USDSG_Screened_DM2Phi" else "normal",
                     color=col if key != "Flat_LCDM" else "#222222",
                     bbox=dict(boxstyle="round,pad=0.22", fc="white", ec=col, alpha=0.92))

    axB.axhspan(4.0, 12.0, color="#dcfce7", alpha=0.28)
    axB.axvspan(236.0, 246.0, color="#dcfce7", alpha=0.28)
    axB.set_xlim(236.0, 286.0)
    axB.set_ylim(4.0, 26.5)
    axB.set_xlabel(r"Full-Boltzmann CAMB Planck 2018 $TT+TE+EE$ $\chi^2$ (215 bins)")
    axB.set_ylabel(r"17-Point Linear Structure $\chi^2$ (SDSS + DESI FS + DES/KiDS/HSC)")
    axB.set_title("B. Simultaneous CMB & Structure-Growth Verdict (Lower-Left Wins)")
    axB.grid(True, alpha=0.25, ls=":")

    # ------------------------------------------------------------------
    # Panel C: Effective Dark-Sector w_eff(z) of the 3 Lagrangian Branches
    # ------------------------------------------------------------------
    des_fits = bay["DES5YR_joint"]
    om_s, zs_s, ep_s, H0_s = des_fits["USDSG_Symmetron_CDM"]["best_params"]
    bg_sym = solve_usdsg_symmetron(om_s, H0_s, zs_s, ep_s)
    om_n1, xi_n1, H0_n1 = des_fits["USDSG_NonMinimal_R_1p"]["best_params"]
    bg_nm1 = solve_usdsg_nonminimal(om_n1, H0_n1, xi_n1, alpha_slope=0.85)
    om_d, s0_d, H0_d = des_fits["USDSG_Screened_DM2Phi"]["best_params"]
    bg_dm = solve_usdsg_screened_dm2phi(om_d, H0_d, s0_d, z_peak=1.86)

    mz = _Z_GRID <= 2.6
    # Smooth degree-3 polynomial derivative on log(om_de(u)) to remove 28-step linear-interp kinks
    u_sub = np.log1p(_Z_GRID[mz])
    p_nm = np.poly1d(np.polyfit(u_sub, np.log(np.maximum(bg_nm1["om_de"][mz], 1e-8)), 3))
    w_nm_smooth = -1.0 + (1.0 / 3.0) * p_nm.deriv()(u_sub)

    axC.axhline(-1.0, color="#555555", ls=":", lw=1.4, label=r"Flat $\Lambda$CDM ($w = -1$, phantom divide)")
    axC.plot(_Z_GRID[mz], bg_dm["w_eff"][mz], color="#16a34a", lw=2.4,
             label=f"USDSG Screened DM$\\to\\phi$ (0-shot 3-SN $\\Delta\\chi^2={oos['USDSG_Screened_DM2Phi']['delta_3SN_vs_LCDM']:+.1f}$)")
    axC.plot(_Z_GRID[mz], w_nm_smooth, color="#1f77b4", ls="--", lw=2.1,
             label=f"USDSG Non-Minimal $F(\\phi)R$ (0-shot $\\Delta\\chi^2={oos['USDSG_NonMinimal_R_1p']['delta_3SN_vs_LCDM']:+.1f}$)")
    axC.plot(_Z_GRID[mz], bg_sym["w_eff"][mz], color="#ff7f0e", ls="-.", lw=2.0,
             label=f"USDSG Symmetron CDM (pure thawing, $\\Delta\\chi^2={oos['USDSG_Symmetron_CDM']['delta_3SN_vs_LCDM']:+.1f}$)")

    axC.set_xlim(0.0, 2.5)
    axC.set_ylim(-1.46, -0.76)
    axC.set_xlabel("Redshift $z$")
    axC.set_ylabel(r"Effective Dark-Sector $w_{\rm eff}(z)$")
    axC.set_title("C. Ghost-Free Effective $w_{\\rm eff}(z)$ Across USDSG Branches")
    axC.grid(True, alpha=0.25, ls=":")
    axC.legend(loc="lower left", frameon=True, framealpha=0.95, fontsize=7.2)

    # ------------------------------------------------------------------
    # Panel D: Euclid DR1 Gravitational Slip Forecast (Non-Minimal Branch)
    # ------------------------------------------------------------------
    sl = aud["USDSG_NonMinimal_R_1p"]["euclid_dr1_slip_unscreened"]
    zf = np.array(sl["z"])
    axD.axhline(1.0, color="#222222", ls=":", lw=1.4, label=r"General Relativity & Screened Cluster Cores ($\mu=\Sigma=\eta=1$)")
    axD.plot(zf, sl["mu"], "o-", color="#d62728", lw=2.2, ms=5.0, label=r"Clustering Gravity $\mu(z) = G_{\rm matter}/G_N$ (unscreened filaments)")
    axD.plot(zf, sl["Sigma"], "s--", color="#1f77b4", lw=2.0, ms=4.8, label=r"Lensing Gravity $\Sigma(z) = G_{\rm light}/G_N = 1/F(\phi)$")
    axD.plot(zf, sl["eta_slip"], "^-.", color="#9467bd", lw=2.1, ms=5.0, label=r"Gravitational Slip $\eta_{\rm slip}(z) = \Phi/\Psi$ (Euclid DR1 test)")
    axD.axhspan(0.97, 1.03, color="#e2e8f0", alpha=0.55, label=r"Euclid DR1 + DESI $\sim 3\%$ sensitivity band")

    axD.set_xlim(0.0, 2.0)
    axD.set_ylim(0.84, 1.12)
    axD.set_xlabel("Redshift $z$")
    axD.set_ylabel(r"Modified-Gravity Function ($\mu, \Sigma, \eta_{\rm slip}$)")
    axD.set_title("D. Falsifiable Euclid DR1 Gravitational Slip (Non-Minimal Branch)")
    axD.grid(True, alpha=0.25, ls=":")
    axD.legend(loc="lower right", frameon=True, framealpha=0.95, fontsize=6.9)

    fig.suptitle("Task 26: Unimodular Screened Dark-Sector Gravity — Lagrangian Confrontation & Euclid Slip",
                 fontsize=12.1, fontweight="bold", y=0.97)
    os.makedirs("results/figures", exist_ok=True)
    out_path = "results/figures/fig13_usdsg_confrontation.png"
    fig.savefig(out_path, dpi=220, bbox_inches="tight")
    print(f"Saved {out_path}")


if __name__ == "__main__":
    main()
