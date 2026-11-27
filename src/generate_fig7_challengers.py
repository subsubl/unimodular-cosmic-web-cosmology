"""
Generate Figure 7: Unified Beyond-LCDM Leaderboard (Tasks 9-11)
Delta ln Z vs. Flat LCDM and Emergent w_eff(z) for Virialization-Decoupled
Cosmologically Coupled Black Holes (VD-CCBH, Lambda=0, NEC-satisfying).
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
from task11_virial_decoupled_ccbh import solve_vd_ccbh


def main():
    with open("results/task9_beyond_lcdm_challengers.json") as f:
        t9 = json.load(f)
    with open("results/task11_virial_decoupled_ccbh.json") as f:
        t11 = json.load(f)

    plt.rcParams.update({
        "font.size": 9.8,
        "axes.labelsize": 11,
        "axes.titlesize": 11.5,
        "legend.fontsize": 8.6,
        "figure.dpi": 180,
    })

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.8, 5.4), gridspec_kw={"wspace": 0.28})

    # ------------------------------------------------------------------
    # Panel A: Joint Bayesian Evidence Delta ln Z vs Flat LCDM
    # ------------------------------------------------------------------
    entries = [
        ("VD-CCBH 7p (MD14, $z_v=0.7$, $\\Lambda=0$)\n[7 params, $f_{\\rm dep}=10\\%$, NEC]", t11, "VD_CCBH_7p"),
        ("VD-CCBH 8p (MD14, free $z_v$, $\\Lambda=0$)\n[8 params, DESI $\\chi^2=8.3$, CMB 234]", t11, "VD_CCBH_8p"),
        ("VD-CCBH high-$z$ ($z_p=3.5$, $\\Lambda=0$)\n[8 params, $f_{\\rm dep}=2.5\\%$, $S_8=0.79$]", t11, "VD_CCBH_hiZ"),
        ("$w_0 w_a$CDM (CPL)\n[8 params, phantom]", t9, "w0waCDM"),
        ("VD-PBH (Primordial BHs, $\\Lambda=0$)\n[8 params, $f_{\\rm dep}=0\\%$, $S_8=0.79$]", t11, "VD_PBH_8p"),
        ("Flat $\\Lambda$CDM\n[6 params]", t9, "Flat_LCDM"),
        ("CCBH ($k=3$, MD14, no decoupling)\n[6 params, $\\Lambda=0$]", t9, "CCBH_MD14"),
        ("Collapse Morphon\n[7 params, $\\Lambda=0$]", t9, "Collapse_Morphon"),
    ]
    z0_55 = t9["zmin_0.055"]["Flat_LCDM"]["logZ"]
    z0_75 = t9["zmin_0.075"]["Flat_LCDM"]["logZ"]

    labels = [e[0] for e in entries]
    dlnZ_55 = [e[1]["zmin_0.055"][e[2]]["logZ"] - z0_55 for e in entries]
    dlnZ_75 = [e[1]["zmin_0.075"][e[2]]["logZ"] - z0_75 for e in entries]

    y = np.arange(len(labels))
    h = 0.36
    ax1.barh(y - h / 2, dlnZ_55, height=h, color="#1f77b4", alpha=0.92, label=r"$z_{\min}=0.055$ ($N_{\rm SN}=1032$)")
    ax1.barh(y + h / 2, dlnZ_75, height=h, color="#ff7f0e", alpha=0.92, label=r"$z_{\min}=0.075$ ($N_{\rm SN}=982$)")
    ax1.axvline(0, color="#222222", lw=1.0)
    ax1.axvline(5.0, color="#2ca02c", lw=1.0, ls="--", alpha=0.75, label=r"Decisive ($\Delta\ln Z=+5$)")
    ax1.set_yticks(y)
    ax1.set_yticklabels(labels, fontsize=8.4)
    ax1.invert_yaxis()
    ax1.set_xlabel(r"$\Delta \ln Z$ vs. Flat $\Lambda$CDM (P+1690 + DESI DR2 + Planck)")
    ax1.set_title("A. Bayesian Evidence Leaderboard")
    ax1.set_xlim(-11.8, 15.2)
    ax1.grid(True, axis="x", alpha=0.25, ls=":")
    ax1.legend(loc="lower right", frameon=True, framealpha=0.94, fontsize=8.0)

    for i, (v55, v75) in enumerate(zip(dlnZ_55, dlnZ_75)):
        if entries[i][2] != "Flat_LCDM":
            ax1.text(v55 + (0.3 if v55 >= 0 else -0.3), i - h / 2, f"{v55:+.1f}",
                     va="center", ha="left" if v55 >= 0 else "right", fontsize=7.8, color="#1f77b4", fontweight="bold")
            ax1.text(v75 + (0.3 if v75 >= 0 else -0.3), i + h / 2, f"{v75:+.1f}",
                     va="center", ha="left" if v75 >= 0 else "right", fontsize=7.8, color="#d65f00", fontweight="bold")

    # ------------------------------------------------------------------
    # Panel B: Effective Equation of State w_eff(z)
    # ------------------------------------------------------------------
    z_plot = np.linspace(0.0, 2.5, 250)
    p_w0wa = t9["zmin_0.055"]["w0waCDM"]["posteriors"]
    w0, wa = p_w0wa["w0"][0], p_w0wa["wa"][0]
    w_cpl = w0 + wa * (z_plot / (1.0 + z_plot))

    def get_w(mname, zv_fix=None, zp_fix=1.86, pbh=False):
        p = t11["zmin_0.055"][mname]["posteriors"]
        zv = zv_fix if zv_fix is not None else p["z_v"][0]
        bg = solve_vd_ccbh(p["Om_early"][0], p["H0"][0], p["delta_k"][0], z_v=zv, z_peak=zp_fix, pbh_only=pbh)
        wg = -1.0 + (1.0 / 3.0) * np.gradient(np.log(np.maximum(bg["Om_bh_z"], 1e-30)), _U_GRID)
        return np.interp(z_plot, _Z_GRID, wg)

    w_7p = get_w("VD_CCBH_7p", zv_fix=0.70, zp_fix=1.86)
    w_hi = get_w("VD_CCBH_hiZ", zp_fix=3.50)
    w_pbh = get_w("VD_PBH_8p", pbh=True)

    ax2.axhline(-1.0, color="#222222", lw=1.4, ls=":", label=r"Flat $\Lambda$CDM ($w \equiv -1$)")
    ax2.plot(z_plot, w_cpl, color="#1f77b4", lw=1.9, ls="--",
             label=f"$w_0 w_a$CDM ($w_0={w0:.2f}, w_a={wa:.2f}$)")
    ax2.plot(z_plot, w_7p, color="#d62728", lw=2.3,
             label=r"VD-CCBH 7p (MD14, $z_v=0.7$, $\Lambda=0$)")
    ax2.plot(z_plot, w_hi, color="#9467bd", lw=2.1,
             label=r"VD-CCBH high-$z$ ($z_p=3.5, f_{\rm dep}=2.5\%$)")
    ax2.plot(z_plot, w_pbh, color="#2ca02c", lw=1.8, ls="-.",
             label=r"VD-PBH ($f_{\rm dep}=0\%$, pure thawing)")

    ax2.fill_between(z_plot, -1.8, -1.0, color="#eeeeee", alpha=0.55)
    ax2.text(2.43, -1.55, "Apparent phantom region ($w_{\\rm eff} < -1$)\n"
             "(no ghost: $k=3$ BH formation; wall virialization\n"
             "decouples $k(z)<3$ at $z<1$, driving $w_{\\rm eff}>-1$)",
             ha="right", va="bottom", fontsize=7.9, color="#444444")
    ax2.set_xlabel(r"Redshift $z$")
    ax2.set_ylabel(r"Effective Equation of State $w_{\rm eff}(z)$")
    ax2.set_title(r"B. Emergent $w_{\rm eff}(z)$ from Tidal-Torque Wall Decoupling")
    ax2.set_xlim(0.0, 2.5)
    ax2.set_ylim(-1.60, -0.58)
    ax2.grid(True, alpha=0.25, ls=":")
    ax2.legend(loc="upper right", frameon=True, framealpha=0.94, fontsize=8.0)

    fig.suptitle(
        r"Virialization-Decoupled Cosmologically Coupled Black Holes ($\Lambda=0$, NEC) vs. Flat $\Lambda$CDM",
        fontsize=12.2, fontweight="bold", y=0.99
    )
    os.makedirs("results/figures", exist_ok=True)
    out_path = "results/figures/fig7_beyond_lcdm_challengers.png"
    fig.savefig(out_path, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {out_path}")


if __name__ == "__main__":
    main()
