#!/usr/bin/env python3
"""
Interactive 3D PyVista viewer & VTK (.vti) exporter for:
  1. Task 29 CAMB-initialized 128^3 PM N-body cosmic-web fields (L = 256 Mpc/h, z = 0)
  2. Task 4 2MRS 40,609-galaxy 3D distribution & Timescape vs. LCDM displacement field

Usage:
  .venv/bin/python src/pyvista_3d_viewer.py                  # interactive 2-panel 3D viewer
  .venv/bin/python src/pyvista_3d_viewer.py --mode nbody     # Task 29 128^3 cosmic web only
  .venv/bin/python src/pyvista_3d_viewer.py --mode 2mrs      # Task 4 2MRS 40,609 galaxies only
  .venv/bin/python src/pyvista_3d_viewer.py --export-only    # export results/task29_nbody_128.vti
  .venv/bin/python src/pyvista_3d_viewer.py --screenshot out.png  # offscreen render
"""
import argparse
import os
import sys
import time

import numpy as np
import pyvista as pv
import scipy.fft as sfft
from scipy import integrate

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from task29_pm_nbody_web import (
    A_INIT,
    L_BOX,
    OM,
    E_of_a,
    camb_pk,
    cic_deposit,
    cic_gather,
    drift_factor,
    f_growth,
    growth_D,
    kick_factor,
)

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DEFAULT_VTI = os.path.join(ROOT, "results", "task29_nbody_128.vti")
DEFAULT_2MRS = os.path.join(ROOT, "results", "task4_2mrs_3d_diff_map.npz")

N_GRID = 128
N_STEPS = 25
Z_DIS_REF = 3.2


def _pm_accel_128(pos, a, kx, ky, kz, k2):
    rho = cic_deposit(pos, N_GRID, L_BOX)
    delta = rho / rho.mean() - 1.0
    dk = sfft.rfftn(delta, workers=8)
    phik = -1.5 * OM / a * dk / k2
    phik[0, 0, 0] = 0.0
    acc = np.empty_like(pos)
    for ax, kk in enumerate((kx, ky, kz)):
        fld = sfft.irfftn(-1j * kk * phik, s=(N_GRID, N_GRID, N_GRID), workers=8)
        acc[:, ax] = cic_gather(fld, pos, N_GRID, L_BOX)
    return acc, phik


def export_task29_128_vti(out_path=DEFAULT_VTI, force=False):
    """Run a 128^3 CAMB PM N-body realization (z=39 -> 0) and save VTK ImageData (.vti)."""
    if os.path.exists(out_path) and not force:
        return out_path

    t0 = time.time()
    print(f"Exporting Task 29 128^3 cosmic-web fields to {out_path} ...")
    kh, pk0 = camb_pk()
    rng = np.random.default_rng(29)

    k1 = np.fft.fftfreq(N_GRID, d=L_BOX / N_GRID) * 2 * np.pi
    kr = np.fft.rfftfreq(N_GRID, d=L_BOX / N_GRID) * 2 * np.pi
    kx, ky, kz = np.meshgrid(k1, k1, kr, indexing="ij")
    k2 = (kx ** 2 + ky ** 2 + kz ** 2).astype(np.float32)
    k2[0, 0, 0] = 1.0
    kx, ky, kz = kx.astype(np.float32), ky.astype(np.float32), kz.astype(np.float32)

    kmag = np.sqrt(k2)
    Pk = np.interp(kmag, kh, pk0, left=0.0, right=0.0)
    Pk[0, 0, 0] = 0.0
    wn = rng.standard_normal((N_GRID, N_GRID, N_GRID))
    wk = np.fft.rfftn(wn) / np.sqrt(N_GRID ** 3)
    dk = wk * np.sqrt(Pk / L_BOX ** 3) * (N_GRID ** 3)
    Di = float(growth_D(A_INIT)[0] / growth_D(1.0)[0])

    psi = [
        np.fft.irfftn(1j * kk / k2 * dk, s=(N_GRID, N_GRID, N_GRID), axes=(0, 1, 2))
        for kk in (kx, ky, kz)
    ]
    q1 = (np.arange(N_GRID) + 0.5) * (L_BOX / N_GRID)
    qx, qy, qz = np.meshgrid(q1, q1, q1, indexing="ij")
    q = np.column_stack([qx.ravel(), qy.ravel(), qz.ravel()])
    disp = np.column_stack([p.ravel() for p in psi]) * Di
    pos = (q + disp) % L_BOX
    mom = (A_INIT ** 2) * E_of_a(A_INIT) * f_growth(A_INIT) * disp

    nodes = np.exp(np.linspace(np.log(A_INIT), 0.0, N_STEPS + 1))
    acc, _ = _pm_accel_128(pos, nodes[0], kx, ky, kz, k2)
    for i in range(N_STEPS):
        a0, a1 = nodes[i], nodes[i + 1]
        am = np.sqrt(a0 * a1)
        mom += acc * kick_factor(a0, am)
        pos = (pos + mom * drift_factor(a0, a1)) % L_BOX
        acc, phik = _pm_accel_128(pos, a1, kx, ky, kz, k2)
        mom += acc * kick_factor(am, a1)

    rho = cic_deposit(pos, N_GRID, L_BOX)
    opd = rho / rho.mean()
    log1p_delta = np.log10(np.clip(opd, 1e-2, None)).astype(np.float32)
    s_web = (1.0 / (1.0 + ((1.0 + Z_DIS_REF) ** 3) * opd)).astype(np.float32)

    dx = L_BOX / N_GRID
    grid = pv.ImageData(dimensions=(N_GRID, N_GRID, N_GRID), spacing=(dx, dx, dx), origin=(0.0, 0.0, 0.0))
    grid.point_data["log10_1p_delta"] = log1p_delta.ravel(order="F")
    grid.point_data["S_web"] = s_web.ravel(order="F")

    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    grid.save(out_path, binary=True)
    sz_mb = os.path.getsize(out_path) / (1024.0 * 1024.0)
    print(f"Saved {out_path} ({sz_mb:.2f} MB) in {time.time() - t0:.1f}s")
    return out_path


def add_nbody_scene(plotter, vti_path):
    grid = pv.read(vti_path)
    vals = grid.point_data["log10_1p_delta"]

    # Translucent multi-level cosmic-web filament isosurfaces
    contours = grid.contour(isosurfaces=[0.50, 0.95, 1.35], scalars="log10_1p_delta")
    plotter.add_mesh(
        contours,
        scalars="log10_1p_delta",
        cmap="cool",
        clim=[0.40, 1.55],
        opacity=0.28,
        smooth_shading=True,
        scalar_bar_args={
            "title": "log10(1 + delta)",
            "color": "#e5e7eb",
            "title_font_size": 11,
            "label_font_size": 10,
            "n_labels": 4,
            "fmt": "%.1f",
            "position_x": 0.06,
            "position_y": 0.02,
            "width": 0.34,
            "height": 0.07,
        },
    )

    # Collapsed virialized halo cores (highest density nodes)
    halo_mask = vals >= 1.45
    pts = grid.points[halo_mask]
    if len(pts) > 12000:
        idx = np.linspace(0, len(pts) - 1, 12000, dtype=int)
        pts = pts[idx]
    halo_cloud = pv.PolyData(pts)
    plotter.add_mesh(
        halo_cloud,
        color="#fbbf24",
        point_size=5.5,
        render_points_as_spheres=True,
        opacity=0.95,
    )

    plotter.add_mesh(grid.outline(), color="#475569", line_width=1.2)
    plotter.add_text(
        "Task 29: 128^3 CAMB Cosmic Web (256 Mpc/h, z = 0)\nCyan/Violet Filaments + Gold Virialized Nodes",
        position="upper_left",
        font_size=10,
        color="#f8fafc",
    )
    plotter.camera_position = "iso"
    plotter.camera.zoom(1.12)


def add_2mrs_scene(plotter, npz_path):
    data = np.load(npz_path)
    xyz = data["xyz_ts"]
    disp = data["disp_vec"]
    dmag = np.linalg.norm(disp, axis=1)

    cloud = pv.PolyData(xyz)
    cloud["disp_mag_mpch"] = dmag
    cloud["z_cmb"] = data["z_cmb"]

    plotter.add_mesh(
        cloud,
        scalars="disp_mag_mpch",
        cmap="plasma",
        clim=[0.0, float(np.percentile(dmag, 98))],
        point_size=3.4,
        render_points_as_spheres=True,
        opacity=0.72,
        scalar_bar_args={
            "title": "Displacement |Delta x| (TS - LCDM) [Mpc/h]",
            "color": "#e5e7eb",
            "title_font_size": 11,
            "label_font_size": 10,
            "n_labels": 4,
            "fmt": "%.1f",
            "position_x": 0.56,
            "position_y": 0.02,
            "width": 0.34,
            "height": 0.07,
        },
    )

    # Stratified sample of galaxies with visible displacement arrows
    outer = np.where(dmag > 1.5)[0]
    step = max(1, len(outer) // 450)
    idx = outer[::step]
    sub = pv.PolyData(xyz[idx])
    sub["vec"] = disp[idx]
    arrows = sub.glyph(orient="vec", scale=False, factor=12.0)
    plotter.add_mesh(arrows, color="#38bdf8", opacity=0.75)

    plotter.add_mesh(cloud.outline(), color="#475569", line_width=1.0)
    plotter.add_text(
        f"Task 4: 2MRS {len(xyz):,} Galaxies (z_CMB <= 0.065)\nColor: Delta x [Mpc/h], Cyan Arrows: TS Flow",
        position="upper_left",
        font_size=10,
        color="#f8fafc",
    )
    plotter.camera_position = "iso"
    plotter.camera.zoom(1.18)


def main():
    parser = argparse.ArgumentParser(description="Interactive 3D PyVista viewer for Task 29 & Task 4")
    parser.add_argument("--mode", choices=["both", "nbody", "2mrs"], default="both")
    parser.add_argument("--vti", default=DEFAULT_VTI)
    parser.add_argument("--mrs", default=DEFAULT_2MRS)
    parser.add_argument("--export-only", action="store_true")
    parser.add_argument("--force-export", action="store_true")
    parser.add_argument("--screenshot", default=None, help="Render offscreen screenshot to PNG and exit")
    args = parser.parse_args()

    if args.mode in ("both", "nbody") or args.export_only:
        export_task29_128_vti(args.vti, force=args.force_export)
    if args.export_only:
        return

    off_screen = args.screenshot is not None
    if args.mode == "both":
        pl = pv.Plotter(shape=(1, 2), off_screen=off_screen, window_size=(1680, 860), title="HT Cosmic Web & 2MRS 3D Viewer")
        pl.set_background("#060913", all_renderers=True)
        pl.subplot(0, 0)
        add_nbody_scene(pl, args.vti)
        pl.subplot(0, 1)
        add_2mrs_scene(pl, args.mrs)
    elif args.mode == "nbody":
        pl = pv.Plotter(off_screen=off_screen, window_size=(1200, 900), title="Task 29 128^3 Cosmic Web")
        pl.set_background("#060913")
        add_nbody_scene(pl, args.vti)
    else:
        pl = pv.Plotter(off_screen=off_screen, window_size=(1200, 900), title="Task 4 2MRS 40,609 Galaxies")
        pl.set_background("#060913")
        add_2mrs_scene(pl, args.mrs)

    if args.screenshot:
        pl.show(screenshot=args.screenshot)
        print(f"Saved screenshot to {args.screenshot}")
    else:
        pl.show()


if __name__ == "__main__":
    main()
