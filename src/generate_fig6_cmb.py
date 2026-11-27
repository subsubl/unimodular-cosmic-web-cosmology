"""
Generate Figure 6: Full Planck 2018 Binned CMB Power Spectra (TT, TE, EE)
vs. First-Principles CAMB Timescape Boltzmann Solutions.
"""
import json
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def load_planck(key):
    files = {
        "TT": "data/planck2018/COM_PowerSpect_CMB-TT-binned_R3.01.txt",
        "TE": "data/planck2018/COM_PowerSpect_CMB-TE-binned_R3.02.txt",
        "EE": "data/planck2018/COM_PowerSpect_CMB-EE-binned_R3.02.txt",
    }
    arr = np.loadtxt(files[key])
    return arr[:, 0], arr[:, 1], 0.5 * (arr[:, 2] + arr[:, 3])


def main():
    with open("results/task7_cmb_boltzmann.json") as f:
        res = json.load(f)
    sp = np.load("results/task7_cmb_spectra.npz")
    ell = sp["ell"]

    plt.rcParams.update({
        "font.size": 10,
        "axes.labelsize": 11,
        "axes.titlesize": 11.5,
        "legend.fontsize": 8.8,
        "figure.dpi": 180,
    })

    fig, axes = plt.subplots(3, 1, figsize=(10.5, 10.2), sharex=True,
                             gridspec_kw={"height_ratios": [1.35, 1.0, 1.0], "hspace": 0.08})

    panels = [
        ("TT", r"$\mathcal{D}_\ell^{TT}\;[\mu\mathrm{K}^2]$", (30, 2500)),
        ("TE", r"$\mathcal{D}_\ell^{TE}\;[\mu\mathrm{K}^2]$", (30, 2000)),
        ("EE", r"$\mathcal{D}_\ell^{EE}\;[\mu\mathrm{K}^2]$", (30, 2000)),
    ]

    c_lcdm = "#1f77b4"
    c_fid = "#d62728"
    c_best = "#2ca02c"

    lbl_lcdm = (
        f"Planck 2018 Flat $\\Lambda$CDM ($\\omega_m=0.1424$): "
        f"$\\chi^2={res['Planck_LCDM']['chi2']['chi2_total']:.1f}/215$"
    )
    lbl_fid = (
        f"Timescape Fiducial ($f_{{v0}}=0.737, H_0=65.3$, $\\omega_m^{{\\mathrm{{eff}}}}=0.0963$, "
        f"$100\\theta_*=1.040$): $\\chi^2={res['TS_fiducial_BBN']['chi2']['chi2_total']:.1f}/215$"
    )
    lbl_best = (
        f"Timescape CMB Best-Fit ($f_{{v0}}=0.549, H_0=56.5$, $\\omega_m^{{\\mathrm{{eff}}}}=0.1439$): "
        f"$\\chi^2={res['TS_CMB_bestfit_BBN']['chi2']['chi2_total']:.1f}/215$"
    )

    for ax, (key, ylabel, (lmin, lmax)) in zip(axes, panels):
        pl_l, pl_dl, pl_sig = load_planck(key)
        m_pl = (pl_l >= lmin) & (pl_l <= lmax)
        m_el = (ell >= lmin) & (ell <= lmax)

        ax.errorbar(
            pl_l[m_pl], pl_dl[m_pl], yerr=pl_sig[m_pl],
            fmt="o", ms=2.8, color="#222222", ecolor="#555555", elinewidth=0.9, capsize=1.5,
            label="Planck 2018 Binned Data" if key == "TT" else None, zorder=5
        )
        ax.plot(ell[m_el], sp[f"{key}_lcdm"][m_el], color=c_lcdm, lw=1.8, alpha=0.95,
                label=lbl_lcdm if key == "TT" else None, zorder=3)
        ax.plot(ell[m_el], sp[f"{key}_best_bbn"][m_el], color=c_best, lw=1.5, ls="--", alpha=0.95,
                label=lbl_best if key == "TT" else None, zorder=4)
        ax.plot(ell[m_el], sp[f"{key}_fid_bbn"][m_el], color=c_fid, lw=1.6, alpha=0.90,
                label=lbl_fid if key == "TT" else None, zorder=2)

        ax.set_ylabel(ylabel)
        ax.grid(True, alpha=0.25, ls=":")
        if key == "TT":
            ax.set_ylim(-150, 6400)
            ax.legend(loc="upper right", frameon=True, framealpha=0.95)
            ax.text(
                0.985, 0.52,
                "Fiducial TS ($f_{v0}=0.737$): peak locations match\n"
                "($\\ell_1=222$ vs $220$, $100\\theta_*=1.0399$ vs $1.0411$),\n"
                "but $\\omega_m^{\\mathrm{eff}}=0.0963$ distorts $R_{21}=0.502$ (vs $0.452$)\n"
                "and forces blue tilt $n_s=1.103$ ($\\Delta\\chi^2=+2384$).",
                transform=ax.transAxes, fontsize=8.4, va="top", ha="right",
                bbox=dict(boxstyle="round,pad=0.35", fc="#fff8f8", ec="#d62728", alpha=0.94),
            )
        elif key == "TE":
            ax.axhline(0, color="#888888", lw=0.7, ls="-")
            ax.set_ylim(-165, 165)
            ax.text(0.985, 0.88,
                    f"TE $\\chi^2/66$: $\\Lambda$CDM {res['Planck_LCDM']['chi2']['chi2_TE']:.1f} | "
                    f"TS Best {res['TS_CMB_bestfit_BBN']['chi2']['chi2_TE']:.1f} | "
                    f"TS Fid {res['TS_fiducial_BBN']['chi2']['chi2_TE']:.1f}",
                    transform=ax.transAxes, ha="right", fontsize=8.5,
                    bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#cccccc", alpha=0.9))
        elif key == "EE":
            ax.set_ylim(-2, 48)
            ax.text(0.985, 0.88,
                    f"EE $\\chi^2/66$: $\\Lambda$CDM {res['Planck_LCDM']['chi2']['chi2_EE']:.1f} | "
                    f"TS Best {res['TS_CMB_bestfit_BBN']['chi2']['chi2_EE']:.1f} | "
                    f"TS Fid {res['TS_fiducial_BBN']['chi2']['chi2_EE']:.1f}",
                    transform=ax.transAxes, ha="right", fontsize=8.5,
                    bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#cccccc", alpha=0.9))

    axes[-1].set_xlabel(r"Multipole $\ell$")
    axes[-1].set_xlim(30, 2500)
    fig.suptitle(
        "First-Principles Timescape CAMB Boltzmann Spectra vs. Planck 2018 Binned TT, TE, EE",
        fontsize=12.5, fontweight="bold", y=0.935
    )
    os.makedirs("results/figures", exist_ok=True)
    out_path = "results/figures/fig6_cmb_power_spectrum.png"
    fig.savefig(out_path, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {out_path}")


if __name__ == "__main__":
    main()
