#!/usr/bin/env python3
"""
Generate two data-driven MP4 animations from the verified Task 29-32 results:
  1. results/figures/anim1_cosmic_web_and_weff.mp4
     Synchronized 256 Mpc/h 128^3 CAMB-initialized 2LPT cosmic-web density slice
     (z=5 -> 0) alongside the Task 29/32 N-body f_vir(z), S_web(z), and w_eff(z).
  2. results/figures/anim2_32task_probe_gauntlet.mp4
     Animated multi-probe confrontation showing how rival frameworks fail specific
     observational gates while NBody_ZeroLambda_Mmin (Lambda_bare=0) clears all 6.
"""
import json
import os
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import animation
from scipy.ndimage import gaussian_filter

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from task7_cmb_boltzmann import T_CMB_WALL
from task9_beyond_lcdm_challengers import _U_GRID
from task12_gr_virial_ccbh_astrophysics import linear_growth_ratio_approx
from task29b_fit_nbody_web import build_nbody_tables, solve_zero_lambda_nbody
import camb

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT1 = os.path.join(ROOT, "results", "figures", "anim1_cosmic_web_and_weff.mp4")
OUT2 = os.path.join(ROOT, "results", "figures", "anim2_32task_probe_gauntlet.mp4")


def build_2lpt_slab_tensors(N_grid=128, L_box=256.0, R_smooth=3.6):
    p = camb.CAMBparams()
    p.set_cosmology(H0=67.53, ombh2=0.02240, omch2=0.3102 * (0.6753 ** 2) - 0.02240, tau=0.0547, TCMB=T_CMB_WALL)
    p.InitPower.set_params(As=np.exp(3.0438) * 1e-10, ns=0.9657)
    p.set_matter_power(redshifts=[0.0], kmax=5.0)
    r = camb.get_results(p)
    kh, _, pk = r.get_matter_power_spectrum(minkh=1e-4, maxkh=5.0, npoints=400)
    pk0 = pk[0]

    R_g = R_smooth / np.sqrt(5.0)
    k1 = np.fft.fftfreq(N_grid, d=L_box / N_grid) * 2.0 * np.pi
    kr = np.fft.rfftfreq(N_grid, d=L_box / N_grid) * 2.0 * np.pi
    kx, ky, kz = np.meshgrid(k1, k1, kr, indexing="ij")
    k2 = kx ** 2 + ky ** 2 + kz ** 2
    kmag = np.sqrt(k2)
    k2s = np.where(k2 == 0.0, 1.0, k2)
    Pk_3d = np.interp(kmag, kh, pk0, left=0.0, right=0.0) * np.exp(-k2 * (R_g ** 2))
    Pk_3d[0, 0, 0] = 0.0
    amp = np.sqrt(Pk_3d * (N_grid ** 6) / (L_box ** 3) / 2.0)

    rng = np.random.default_rng(2027)
    dk = amp * (rng.standard_normal(kmag.shape) + 1j * rng.standard_normal(kmag.shape))
    dk[0, 0, 0] = 0.0

    def irfft_c(ki, kj):
        return np.fft.irfftn((ki * kj / k2s) * dk, s=(N_grid, N_grid, N_grid), axes=(0, 1, 2))

    txx, tyy, tzz = irfft_c(kx, kx), irfft_c(ky, ky), irfft_c(kz, kz)
    txy, txz, tyz = irfft_c(kx, ky), irfft_c(kx, kz), irfft_c(ky, kz)
    I1 = txx + tyy + tzz
    I2 = (txx * tyy - txy ** 2) + (txx * tzz - txz ** 2) + (tyy * tzz - tyz ** 2)
    I3 = txx * (tyy * tzz - tyz ** 2) - txy * (txy * tzz - tyz * txz) + txz * (txy * tyz - tyy * txz)
    # Take a thin 8-cell slab (16 Mpc/h) for fast per-frame rendering
    s = slice(56, 64)
    return I1[:, :, s], I2[:, :, s], I3[:, :, s]


def make_anim1():
    print("Rendering Animation 1: Cosmic Web + w_eff(z) + Screening...")
    I1, I2, I3 = build_2lpt_slab_tensors()
    J_ta = 16.0 / (9.0 * np.pi ** 2)

    tb = build_nbody_tables()
    nb = json.load(open(os.path.join(ROOT, "results", "task29_nbody_web.json")))
    t31 = json.load(open(os.path.join(ROOT, "results", "task31_cobaya_planck_plik.json")))
    p1 = t31["models"]["NBody_ZeroLambda_Mmin"]["params"]
    bg = solve_zero_lambda_nbody(p1["om_m"], p1["H0"], p1["log10_Mmin"], 3.2, tb)

    # Redshift frames z=4.5 -> 0.0 (75 frames) + 15 hold frames at z=0
    z_frames = np.concatenate([np.linspace(4.5, 0.0, 75), np.zeros(15)])
    D_frames = linear_growth_ratio_approx(z_frames, 0.3102)

    z_curve = np.linspace(0.0, 4.5, 200)
    u_curve = np.log1p(z_curve)
    we_curve = np.interp(u_curve, _U_GRID, bg["w_eff"])
    snaps = sorted(nb["snapshots"], key=lambda s: s["z"])
    z_sn = np.array([s["z"] for s in snaps])
    i32 = nb["z_dis_grid"].index(3.2)
    S_nb = np.interp(z_curve, z_sn, [s["S_m128"][i32] for s in snaps])
    S_hom = np.interp(z_curve, z_sn, [s["S_hom"][i32] for s in snaps])
    fv_nb = 100.0 * np.interp(z_curve, z_sn, nb["fvir_nbody_FoF"]["14"][::-1])

    plt.rcParams.update({"font.size": 9.2, "axes.titlesize": 10.2, "figure.dpi": 140})
    fig = plt.figure(figsize=(12.0, 6.4))
    gs = fig.add_gridspec(2, 2, width_ratios=[1.12, 1.0], wspace=0.34, hspace=0.36,
                          left=0.06, right=0.92, top=0.88, bottom=0.10)
    ax_web = fig.add_subplot(gs[:, 0])
    ax_we = fig.add_subplot(gs[0, 1])
    ax_sc = fig.add_subplot(gs[1, 1])

    title_txt = fig.suptitle("", fontsize=12.2, fontweight="bold", y=0.955)

    # Initial frame
    D0 = D_frames[0]
    J0 = 1.0 - D0 * I1 + (4.0 / 7.0) * (D0 ** 2) * I2 - (D0 ** 3) * I3
    opd0 = np.where(J0 <= J_ta, 200.0, np.clip(1.0 / np.maximum(J0, J_ta), 0.1, 200.0))
    slab0 = gaussian_filter(np.log10(np.mean(opd0, axis=2)), sigma=0.7)
    im = ax_web.imshow(slab0, origin="lower", extent=[0, 256, 0, 256], cmap="inferno", vmin=-0.60, vmax=2.25)
    ax_web.set_xlabel(r"$x$ ($\mathrm{Mpc}/h$)")
    ax_web.set_ylabel(r"$y$ ($\mathrm{Mpc}/h$)")
    ax_web.set_title(r"$128^3$ CAMB Cosmic Web ($\log_{10}(1+\delta)$; bright = $\theta_+\leq 0$ halos)", fontweight="bold")
    cbar = fig.colorbar(im, ax=ax_web, fraction=0.044, pad=0.03)
    cbar.set_label(r"$\log_{10}(1 + \delta_{\mathrm{DM}})$")

    # Right top: w_eff(z)
    ax_we.axhline(-1.0, color="#0f172a", ls="--", lw=1.1, label=r"Flat $\Lambda$CDM ($w=-1$)")
    ax_we.axhspan(-1.22, -1.0, color="#fef2f2", alpha=0.55)
    ax_we.plot(z_curve, we_curve, color="#dc2626", lw=1.2, alpha=0.25)
    line_we, = ax_we.plot([], [], color="#dc2626", lw=2.5, label=r"N-Body HT Unimodular ($\Lambda_{\mathrm{bare}}=0$)")
    pt_we, = ax_we.plot([], [], "o", color="#dc2626", ms=7.5, markeredgecolor="black")
    ax_we.set_xlim(4.5, 0.0)
    ax_we.set_ylim(-1.20, -0.84)
    ax_we.set_ylabel(r"$w_{\mathrm{eff}}(z)$")
    ax_we.set_title("Ghost-Free Phantom Crossing + Halo Thawing", fontweight="bold")
    ax_we.grid(alpha=0.25)
    ax_we.legend(loc="lower left", fontsize=7.6, frameon=True, framealpha=0.94)

    # Right bottom: S_web & f_vir
    ax_sc.plot(z_curve, S_hom, "--", color="#64748b", lw=1.5, alpha=0.55, label=r"$S_{\mathrm{hom}}(z)$")
    ax_sc.plot(z_curve, S_nb, "-", color="#0f766e", lw=1.2, alpha=0.25)
    line_S, = ax_sc.plot([], [], "-", color="#0f766e", lw=2.3, label=r"N-Body $\langle S_{\mathrm{web}}\rangle$")
    pt_S, = ax_sc.plot([], [], "o", color="#0f766e", ms=6.5, markeredgecolor="black")
    ax_sc2 = ax_sc.twinx()
    ax_sc2.plot(z_curve, fv_nb, ":", color="#b45309", lw=1.2, alpha=0.25)
    line_fv, = ax_sc2.plot([], [], "-", color="#b45309", lw=2.0, label=r"$f_{\mathrm{vir,NB}}(M>10^{14})$ (%)")
    pt_fv, = ax_sc2.plot([], [], "s", color="#b45309", ms=5.5, markeredgecolor="black")
    ax_sc.set_xlim(4.5, 0.0)
    ax_sc.set_ylim(0.15, 1.05)
    ax_sc2.set_ylim(0.0, 14.0)
    ax_sc.set_xlabel("Redshift $z$ (Time flows left $\\rightarrow$ right)")
    ax_sc.set_ylabel(r"Screening $S(z)$", color="#0f766e")
    ax_sc2.set_ylabel(r"Halo Mass Frac (%)", color="#b45309")
    ax_sc.set_title("N-Body Disformal Screening & Halo Collapse", fontweight="bold")
    ax_sc.grid(alpha=0.25)
    l1, lb1 = ax_sc.get_legend_handles_labels()
    l2, lb2 = ax_sc2.get_legend_handles_labels()
    ax_sc.legend(l1 + l2, lb1 + lb2, loc="upper left", fontsize=7.2, frameon=True, framealpha=0.94)

    def update(frame):
        z = z_frames[frame]
        D = D_frames[frame]
        J = 1.0 - D * I1 + (4.0 / 7.0) * (D ** 2) * I2 - (D ** 3) * I3
        opd = np.where(J <= J_ta, 200.0, np.clip(1.0 / np.maximum(J, J_ta), 0.1, 200.0))
        slab = gaussian_filter(np.log10(np.mean(opd, axis=2)), sigma=0.7)
        im.set_data(slab)

        m = z_curve >= z
        line_we.set_data(z_curve[m], we_curve[m])
        we_now = float(np.interp(np.log1p(z), _U_GRID, bg["w_eff"]))
        pt_we.set_data([z], [we_now])

        line_S.set_data(z_curve[m], S_nb[m])
        s_now = float(np.interp(z, z_curve, S_nb))
        pt_S.set_data([z], [s_now])

        line_fv.set_data(z_curve[m], fv_nb[m])
        fv_now = float(np.interp(z, z_curve, fv_nb))
        pt_fv.set_data([z], [fv_now])

        title_txt.set_text(
            f"Cosmic-Web Evolution ($z = {z:4.2f}$):  $w_{{\\mathrm{{eff}}}} = {we_now:+.3f}$  |  "
            f"$\\langle S_{{\\mathrm{{web}}}}\\rangle = {s_now:.3f}$  |  $f_{{\\mathrm{{vir}}}} = {fv_now:.1f}\\%$"
        )
        return im, line_we, pt_we, line_S, pt_S, line_fv, pt_fv, title_txt

    anim = animation.FuncAnimation(fig, update, frames=len(z_frames), interval=55, blit=False)
    writer = animation.FFMpegWriter(fps=18, bitrate=2200)
    anim.save(OUT1, writer=writer)
    plt.close(fig)
    print(f"Saved {OUT1} ({os.path.getsize(OUT1)/1024/1024:.2f} MB)")


def make_anim2():
    print("Rendering Animation 2: 32-Task Multi-Probe Gauntlet...")
    probes = [
        "1. Planck 2018\nCMB (Cobaya)",
        "2. DESI DR2\n13-pt BAO",
        "3. Triple SN\n(DES+P+U3)",
        "4. SN Ia Lensing\n(2,651 SNe)",
        "5. 18-pt RSD/WL\n+ ISW",
        "6. Covariant\nAction (G3/HT)",
    ]
    models = [
        "Two-Domain\nTimescape",
        "Point-Lens\nCCBH",
        "Scalar P(X,φ)\n& Horndeski G3",
        "w0waCDM\n(CPL, Λ≠0)",
        "N-Body HT\nCondensate (Λ=0)",
    ]
    # Exact status matrix (1 = PASS, 0 = MARGINAL/PENALTY, -1 = FALSIFIED)
    # Rows = models, Cols = probes
    status = np.array([
        [-1, -1,  1,  1,  0,  0],  # Timescape: fails Planck CMB (2616/215) & non-tracker DESI
        [ 1,  1,  1, -1, -1,  0],  # Point-lens CCBH: fails 12.1s SN lensing & 12.8s halo-biased S8
        [ 0,  0, -1,  1,  0, -1],  # Scalar P(X,phi) & G3: fails DES5YR/U3 & kinetic/ghost no-go
        [ 1,  1,  0,  1, -1,  0],  # w0waCDM: BIC penalty (+4.86 on Cobaya), worse 18-pt struct (25.0)
        [ 1,  1,  1,  1,  1,  1],  # NBody_ZeroLambda_Mmin: clears ALL 6!
    ])
    notes = [
        ["χ²=2616\n(FAIL)", "χ²≥132\n(FAIL)", "P+ +5.2", "No compact\nlenses", "Late-time\nonly", "LTB 9813×\nshortfall"],
        ["Passed", "Passed", "3/3 sweep", "12.1σ\nEXCLUDED", "12.8σ\nS8=0.61", "No micro\ncarrier"],
        ["CMB drag\n259–278", "OK", "DES5YR\ndBIC +5.9", "Smooth\n(α=0)", "Struct\n14–19", "No-Go\n(no cross)"],
        ["Plik 583", "χ²=9.6", "dBIC +4.9\n(Cobaya)", "Smooth", "χ²_18=25.0\n(worse)", "Ghost\nw<-1"],
        ["dBIC -0.9\n(τ=0.055)", "χ²=9.6", "3/3 dlnZ\n+3.9/+6.5", "Smooth\n(α=0)", "χ²_18=10.8\nAISW=1.02", "HT θ+\nAction"],
    ]

    # Animate revealing 1 probe column every 18 frames (+ 24 hold frames at end)
    frames_per_col = 18
    total_frames = len(probes) * frames_per_col + 30

    plt.rcParams.update({"font.size": 9.3, "figure.dpi": 140})
    fig, ax = plt.subplots(figsize=(11.6, 5.8))
    plt.subplots_adjust(left=0.16, right=0.97, top=0.83, bottom=0.14)
    title = fig.suptitle("", fontsize=12.4, fontweight="bold", y=0.94)

    cmap_colors = {-1: "#fecaca", 0: "#fef3c7", 1: "#bbf7d0"}
    text_colors = {-1: "#991b1b", 0: "#92400e", 1: "#166534"}

    def draw_frame(f):
        ax.clear()
        col_lim = min(len(probes), f // frames_per_col + 1)
        sub_frac = min(1.0, (f % frames_per_col) / 8.0) if f < len(probes) * frames_per_col else 1.0

        ax.set_xlim(-0.5, len(probes) - 0.5)
        ax.set_ylim(-0.5, len(models) - 0.5)
        ax.set_xticks(range(len(probes)))
        ax.set_xticklabels(probes, fontsize=8.8, fontweight="bold")
        ax.xaxis.tick_top()
        ax.set_yticks(range(len(models)))
        ax.set_yticklabels(models[::-1], fontsize=9.2, fontweight="bold")

        for r in range(len(models)):
            y = len(models) - 1 - r
            for c in range(col_lim):
                alpha = sub_frac if (c == col_lim - 1 and f < len(probes) * frames_per_col) else 1.0
                st = status[r, c]
                rect = plt.Rectangle((c - 0.46, y - 0.42), 0.92, 0.84,
                                     facecolor=cmap_colors[st], edgecolor="#334155", lw=1.1, alpha=alpha)
                ax.add_patch(rect)
                if alpha > 0.4:
                    ax.text(c, y, notes[r][c], ha="center", va="center",
                            fontsize=8.1, fontweight="bold", color=text_colors[st], alpha=alpha)

        for sp in ax.spines.values():
            sp.set_visible(False)
        ax.tick_params(length=0)
        p_label = probes[min(col_lim - 1, len(probes) - 1)].replace("\n", " ")
        if f >= len(probes) * frames_per_col:
            title.set_text("32-Task Cosmological Gauntlet: Unique Survivor = N-Body HT Unimodular Condensate (Λ_bare = 0)")
        else:
            title.set_text(f"32-Task Cosmological Gauntlet — Testing Gate {p_label}")

    anim = animation.FuncAnimation(fig, draw_frame, frames=total_frames, interval=55, blit=False)
    writer = animation.FFMpegWriter(fps=18, bitrate=1800)
    anim.save(OUT2, writer=writer)
    plt.close(fig)
    print(f"Saved {OUT2} ({os.path.getsize(OUT2)/1024/1024:.2f} MB)")


if __name__ == "__main__":
    make_anim1()
    make_anim2()
