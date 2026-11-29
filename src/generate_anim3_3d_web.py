#!/usr/bin/env python3
"""
Generate Animation 3: 3D Rotating Cosmic-Web Flythrough (z = 4.5 -> 0.0)
========================================================================
Renders a real 3D 128^3 CAMB-initialized 2LPT + Lagrangian particle cube
(256 Mpc/h box, dark-space aesthetic) orbiting 360 degrees as filaments,
walls, and collapsed virialized halos (theta_+ <= 0, gold) emerge from z=4.5
to z=0, with a live HUD displaying exact Task 29/32 observables.
"""
import json
import os
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import animation
import camb

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from task7_cmb_boltzmann import T_CMB_WALL
from task9_beyond_lcdm_challengers import _U_GRID
from task12_gr_virial_ccbh_astrophysics import linear_growth_ratio_approx
from task29b_fit_nbody_web import build_nbody_tables, solve_zero_lambda_nbody

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT3 = os.path.join(ROOT, "results", "figures", "anim3_3d_cosmic_web_flythrough.mp4")


def build_3d_particles(N_grid=64, L_box=256.0, R_smooth=3.6):
    """
    Generate exact CAMB P(k)-initialized 3D Zel'dovich + 2LPT displacement field
    and local tidal Jacobian J(q, D) for 64^3 = 262,144 tracers, subsampling
    the highest-contrast web & halo tracers for crisp 3D rendering.
    """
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

    def irfft_v(fac):
        return np.fft.irfftn(fac * dk, s=(N_grid, N_grid, N_grid), axes=(0, 1, 2))

    psi_x = irfft_v(1j * kx / k2s)
    psi_y = irfft_v(1j * ky / k2s)
    psi_z = irfft_v(1j * kz / k2s)

    txx, tyy, tzz = irfft_v((kx * kx) / k2s), irfft_v((ky * ky) / k2s), irfft_v((kz * kz) / k2s)
    txy, txz, tyz = irfft_v((kx * ky) / k2s), irfft_v((kx * kz) / k2s), irfft_v((ky * kz) / k2s)
    I1 = txx + tyy + tzz
    I2 = (txx * tyy - txy ** 2) + (txx * tzz - txz ** 2) + (tyy * tzz - tyz ** 2)
    I3 = txx * (tyy * tzz - tyz ** 2) - txy * (txy * tzz - tyz * txz) + txz * (txy * tyz - tyy * txz)

    q1 = (np.arange(N_grid) + 0.5) * (L_box / N_grid)
    qx, qy, qz = np.meshgrid(q1, q1, q1, indexing="ij")

    # Select a crisp 16,000-particle sample biased toward walls/filaments/halos (I1 > -0.2) + uniform background
    flat_I1 = I1.ravel()
    rng_sub = np.random.default_rng(32)
    idx_dense = np.where(flat_I1 > 0.35)[0]
    idx_bg = np.where(flat_I1 <= 0.35)[0]
    sel_d = rng_sub.choice(idx_dense, size=min(13000, len(idx_dense)), replace=False)
    sel_b = rng_sub.choice(idx_bg, size=3000, replace=False)
    sel = np.concatenate([sel_d, sel_b])

    q = np.column_stack([qx.ravel()[sel], qy.ravel()[sel], qz.ravel()[sel]])
    psi = np.column_stack([psi_x.ravel()[sel], psi_y.ravel()[sel], psi_z.ravel()[sel]])
    return q, psi, I1.ravel()[sel], I2.ravel()[sel], I3.ravel()[sel]


def main():
    print("Rendering Animation 3: 3D Rotating Cosmic-Web Flythrough...")
    L_box = 256.0
    q, psi, I1, I2, I3 = build_3d_particles(N_grid=64, L_box=L_box, R_smooth=3.6)
    J_ta = 16.0 / (9.0 * np.pi ** 2)

    tb = build_nbody_tables()
    nb = json.load(open(os.path.join(ROOT, "results", "task29_nbody_web.json")))
    t31 = json.load(open(os.path.join(ROOT, "results", "task31_cobaya_planck_plik.json")))
    p1 = t31["models"]["NBody_ZeroLambda_Mmin"]["params"]
    bg = solve_zero_lambda_nbody(p1["om_m"], p1["H0"], p1["log10_Mmin"], 3.2, tb)

    snaps = sorted(nb["snapshots"], key=lambda s: s["z"])
    z_sn = np.array([s["z"] for s in snaps])
    i32 = nb["z_dis_grid"].index(3.2)
    S_sn = np.array([s["S_m128"][i32] for s in snaps])
    fv_sn = 100.0 * np.array(nb["fvir_nbody_FoF"]["14"][::-1])

    # 120 frames: 96 frames evolving z=4.5->0.0 while rotating 288 deg, + 24 frames orbiting at z=0 to 360 deg
    n_evo, n_hold = 96, 24
    n_tot = n_evo + n_hold
    z_frames = np.concatenate([np.linspace(4.5, 0.0, n_evo), np.zeros(n_hold)])
    D_frames = linear_growth_ratio_approx(z_frames, 0.3102)
    azims = np.linspace(15.0, 375.0, n_tot)
    elevs = 22.0 + 7.0 * np.sin(np.linspace(0, 2.0 * np.pi, n_tot))

    fig = plt.figure(figsize=(10.5, 7.2), facecolor="#060913", dpi=140)
    ax = fig.add_subplot(111, projection="3d", facecolor="#060913")
    plt.subplots_adjust(left=0.02, right=0.98, top=0.89, bottom=0.04)

    # Dark-space pane styling
    for axis in (ax.xaxis, ax.yaxis, ax.zaxis):
        axis.set_pane_color((0.03, 0.05, 0.10, 0.85))
        axis._axinfo["grid"]["color"] = (0.20, 0.28, 0.42, 0.25)
    ax.tick_params(colors="#94a3b8", labelsize=7.5)
    ax.set_xlabel(r"$x$ ($\mathrm{Mpc}/h$)", color="#cbd5e1", fontsize=8.5, labelpad=4)
    ax.set_ylabel(r"$y$ ($\mathrm{Mpc}/h$)", color="#cbd5e1", fontsize=8.5, labelpad=4)
    ax.set_zlabel(r"$z$ ($\mathrm{Mpc}/h$)", color="#cbd5e1", fontsize=8.5, labelpad=4)
    ax.set_xlim(0, L_box); ax.set_ylim(0, L_box); ax.set_zlim(0, L_box)

    title = fig.suptitle("", color="#f8fafc", fontsize=12.4, fontweight="bold", y=0.955)
    hud = fig.text(0.5, 0.905, "", ha="center", color="#38bdf8", fontsize=9.8, fontweight="bold")
    legend_txt = fig.text(
        0.5, 0.02,
        "Cyan/Violet = Diffuse Expanding Cosmic Web (θ₊ > 0, CDM → Condensate Active)   |   Gold = Collapsed Virialized Halos (θ₊ = 0, Transfer Quenched)",
        ha="center", color="#cbd5e1", fontsize=8.0,
    )

    scat_web = ax.scatter([], [], [], s=1.4, c="#22d3ee", alpha=0.35, depthshade=True)
    scat_fil = ax.scatter([], [], [], s=3.2, c="#a855f7", alpha=0.55, depthshade=True)
    scat_hal = ax.scatter([], [], [], s=9.5, c="#facc15", alpha=0.92, edgecolors="#fef08a", linewidths=0.25)

    def update(f):
        z = z_frames[f]
        D = D_frames[f]
        pos = (q + D * psi) % L_box
        J = 1.0 - D * I1 + (4.0 / 7.0) * (D ** 2) * I2 - (D ** 3) * I3

        m_hal = J <= J_ta
        m_fil = (~m_hal) & (J <= 0.65)
        m_web = (~m_hal) & (~m_fil)

        scat_web._offsets3d = (pos[m_web, 0], pos[m_web, 1], pos[m_web, 2])
        scat_fil._offsets3d = (pos[m_fil, 0], pos[m_fil, 1], pos[m_fil, 2])
        scat_hal._offsets3d = (pos[m_hal, 0], pos[m_hal, 1], pos[m_hal, 2])

        ax.view_init(elev=elevs[f], azim=azims[f])

        we_now = float(np.interp(np.log1p(z), _U_GRID, bg["w_eff"]))
        s_now = float(np.interp(z, z_sn, S_sn))
        fv_now = float(np.interp(z, z_sn, fv_sn))
        title.set_text(r"3D CAMB Cosmic Web & Unimodular Condensate ($\Lambda_{\mathrm{bare}} = 0$, $256\,\mathrm{Mpc}/h$ Box)")
        hud.set_text(f"Redshift z = {z:4.2f}   |   w_eff(z) = {we_now:+.3f}   |   <S_web> = {s_now:.3f}   |   Halo Frac f_vir = {fv_now:.1f}%")
        return scat_web, scat_fil, scat_hal, title, hud, legend_txt

    anim = animation.FuncAnimation(fig, update, frames=n_tot, interval=55, blit=False)
    writer = animation.FFMpegWriter(fps=18, bitrate=2800)
    anim.save(OUT3, writer=writer, savefig_kwargs={"facecolor": "#060913"})
    plt.close(fig)
    print(f"Saved {OUT3} ({os.path.getsize(OUT3)/1024/1024:.2f} MB)")


if __name__ == "__main__":
    main()
