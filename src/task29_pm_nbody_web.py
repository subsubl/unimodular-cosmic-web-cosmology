#!/usr/bin/env python3
"""
Task 29A: Real Particle-Mesh N-body validation of the cosmic-web inputs to Task 28
=================================================================================
Task 28 drew its screening S_web(z) and virialized fraction f_vir(z) from a SINGLE 2LPT
realization with a free smoothing scale R_vir and a hand-set 200*rho_bar collapse rule.
Here we replace that toy by a genuine nonlinear PM N-body simulation:

  * 128^3 particles, 256^3 force mesh, L = 256 Mpc/h (particle mass ~ 6.9e11 Msun/h)
  * CAMB linear P(k), Zel'dovich ICs at z_i = 39, KDK leapfrog in ln a (exact drift/kick factors)
  * background: flat LCDM (Om = 0.3102) -- the model's late-time background differs at the
    percent level, which is negligible for the *structure* measurement (stated limitation)
  * measured directly (no 200*rho_bar rule, no smoothing parameter):
      - S_web(z; z_dis) = <1/(1 + rho_loc/rho_dis)>_mass with rho_loc from CIC at 2 and 4 Mpc/h
      - friends-of-friends (b = 0.2) halo catalogue -> mass fraction in halos above M_min
  * Sheth-Tormen analytic collapsed fraction from CAMB sigma(M) as an independent cross-check

Outputs: results/task29_nbody_web.json (+ compact npz of FoF group sizes).
Caveat (honest): PM force resolution ~1 Mpc/h and 2 Mpc/h particle spacing -> halos below
~10^13 Msun/h are unresolved; only cluster-scale M_min >~ 10^13.8 Msun/h is trustworthy.
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "4")

import json
import sys
import time
import numpy as np
import scipy.fft as sfft
from scipy import integrate, sparse
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree
from scipy.special import erfc
import camb

sys.path.insert(0, os.path.dirname(__file__))
from task7_cmb_boltzmann import T_CMB_WALL

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT_JSON = os.path.join(ROOT, "results", "task29_nbody_web.json")
OUT_NPZ = os.path.join(ROOT, "results", "task29_fof_group_sizes.npz")

OM, H = 0.3102, 0.6753
OL = 1.0 - OM
L_BOX = 256.0
NP = 128
NG = 256
Z_SNAPS = [15.0, 8.0, 5.0, 3.5, 2.5, 1.9, 1.4, 1.0, 0.7, 0.45, 0.25, 0.1, 0.0]
Z_DIS_GRID = [0.8, 1.4, 2.2, 3.2, 4.5]
A_INIT = 1.0 / 40.0
RHO_CRIT_H2 = 2.775e11  # Msun/h per (Mpc/h)^3 / h^2 -> rho_crit = 2.775e11 (h^2 Msun / Mpc^3) in h-units
M_PART = RHO_CRIT_H2 * OM * (L_BOX / NP) ** 3  # Msun/h


def E_of_a(a):
    return np.sqrt(OM * a ** -3 + OL)


def growth_D(a):
    a = np.atleast_1d(a)
    out = np.empty_like(a)
    for i, ai in enumerate(a):
        integ, _ = integrate.quad(lambda x: 1.0 / (x * E_of_a(x)) ** 3, 1e-8, ai, limit=200)
        out[i] = 2.5 * OM * E_of_a(ai) * integ
    return out


def f_growth(a):
    return (OM * a ** -3 / E_of_a(a) ** 2) ** 0.55


def camb_pk():
    p = camb.CAMBparams()
    p.set_cosmology(H0=100 * H, ombh2=0.02240, omch2=OM * H * H - 0.02240, tau=0.0547, TCMB=T_CMB_WALL)
    p.InitPower.set_params(As=np.exp(3.0438) * 1e-10, ns=0.9657)
    p.set_matter_power(redshifts=[0.0], kmax=20.0)
    r = camb.get_results(p)
    kh, _, pk = r.get_matter_power_spectrum(minkh=1e-4, maxkh=20.0, npoints=600)
    return kh, pk[0]


# ------------------------------------------------------------------ CIC utilities
def cic_weights(pos, n, L):
    g = pos * (n / L)
    i0 = np.floor(g).astype(np.int64)
    d = g - i0
    return i0 % n, d


def cic_deposit(pos, n, L, mass=1.0):
    i0, d = cic_weights(pos, n, L)
    rho = np.zeros(n ** 3)
    for dx in (0, 1):
        wx = d[:, 0] if dx else 1.0 - d[:, 0]
        ix = (i0[:, 0] + dx) % n
        for dy in (0, 1):
            wy = d[:, 1] if dy else 1.0 - d[:, 1]
            iy = (i0[:, 1] + dy) % n
            for dz in (0, 1):
                wz = d[:, 2] if dz else 1.0 - d[:, 2]
                iz = (i0[:, 2] + dz) % n
                idx = (ix * n + iy) * n + iz
                rho += np.bincount(idx, weights=wx * wy * wz * mass, minlength=n ** 3)
    return rho.reshape(n, n, n)


def cic_gather(field, pos, n, L):
    i0, d = cic_weights(pos, n, L)
    out = np.zeros(len(pos))
    flat = field.reshape(-1)
    for dx in (0, 1):
        wx = d[:, 0] if dx else 1.0 - d[:, 0]
        ix = (i0[:, 0] + dx) % n
        for dy in (0, 1):
            wy = d[:, 1] if dy else 1.0 - d[:, 1]
            iy = (i0[:, 1] + dy) % n
            for dz in (0, 1):
                wz = d[:, 2] if dz else 1.0 - d[:, 2]
                iz = (i0[:, 2] + dz) % n
                out += wx * wy * wz * flat[(ix * n + iy) * n + iz]
    return out


# ------------------------------------------------------------------ PM force
_K = {}


def _kgrid():
    if "k" not in _K:
        k1 = np.fft.fftfreq(NG, d=L_BOX / NG) * 2 * np.pi
        kr = np.fft.rfftfreq(NG, d=L_BOX / NG) * 2 * np.pi
        kx, ky, kz = np.meshgrid(k1, k1, kr, indexing="ij")
        k2 = kx ** 2 + ky ** 2 + kz ** 2
        k2[0, 0, 0] = 1.0
        _K["k"] = (kx.astype(np.float32), ky.astype(np.float32), kz.astype(np.float32), k2.astype(np.float32))
    return _K["k"]


def accel(pos, a):
    """-grad(phi) with  lap(phi) = 1.5 * Om * delta / a  (H0 = 1 units)."""
    kx, ky, kz, k2 = _kgrid()
    rho = cic_deposit(pos, NG, L_BOX)
    delta = rho / rho.mean() - 1.0
    dk = sfft.rfftn(delta, workers=8)
    phik = -1.5 * OM / a * dk / k2
    phik[0, 0, 0] = 0.0
    acc = np.empty_like(pos)
    for ax, kk in enumerate((kx, ky, kz)):
        fld = sfft.irfftn(-1j * kk * phik, s=(NG, NG, NG), workers=8)
        acc[:, ax] = cic_gather(fld, pos, NG, L_BOX)
    return acc


def kick_factor(a0, a1):
    return integrate.quad(lambda x: 1.0 / (x * E_of_a(x)), a0, a1)[0]


def drift_factor(a0, a1):
    return integrate.quad(lambda x: 1.0 / (x ** 3 * E_of_a(x)), a0, a1)[0]


# ------------------------------------------------------------------ ICs
def make_ics(kh, pk0, rng):
    k1 = np.fft.fftfreq(NP, d=L_BOX / NP) * 2 * np.pi
    kr = np.fft.rfftfreq(NP, d=L_BOX / NP) * 2 * np.pi
    kx, ky, kz = np.meshgrid(k1, k1, kr, indexing="ij")
    k2 = kx ** 2 + ky ** 2 + kz ** 2
    k2s = np.where(k2 == 0, 1.0, k2)
    kmag = np.sqrt(k2)
    Pk = np.interp(kmag, kh, pk0, left=0.0, right=0.0)
    Pk[0, 0, 0] = 0.0
    # white noise in real space -> unit-variance modes (guarantees Hermitian symmetry)
    wn = rng.standard_normal((NP, NP, NP))
    wk = np.fft.rfftn(wn) / np.sqrt(NP ** 3)
    dk = wk * np.sqrt(Pk / L_BOX ** 3) * NP ** 3   # <|d_k|^2> = N^6 P / V  (irfftn carries 1/N^3)
    Di = float(growth_D(A_INIT)[0] / growth_D(1.0)[0])
    ax3 = (0, 1, 2)
    psi = []
    for kk in (kx, ky, kz):
        psi.append(np.fft.irfftn(1j * kk / k2s * dk, s=(NP, NP, NP), axes=ax3))
    q1 = (np.arange(NP) + 0.5) * (L_BOX / NP)
    qx, qy, qz = np.meshgrid(q1, q1, q1, indexing="ij")
    q = np.column_stack([qx.ravel(), qy.ravel(), qz.ravel()])
    disp = np.column_stack([p.ravel() for p in psi]) * Di
    pos = (q + disp) % L_BOX
    mom = (A_INIT ** 2) * E_of_a(A_INIT) * f_growth(A_INIT) * disp
    return pos, mom, float(np.std(np.fft.irfftn(dk, s=(NP, NP, NP), axes=ax3)))


# ------------------------------------------------------------------ measurements
def sigma_M_table(kh, pk0, masses):
    rho_m = RHO_CRIT_H2 * OM
    out = []
    for M in masses:
        R = (3.0 * M / (4.0 * np.pi * rho_m)) ** (1.0 / 3.0)
        x = kh * R
        W = 3.0 * (np.sin(x) - x * np.cos(x)) / x ** 3
        out.append(np.sqrt(np.trapezoid(kh ** 3 * pk0 * W ** 2 / (2 * np.pi ** 2), np.log(kh))))
    return np.array(out)


def st_mass_fraction_above(M_min, z, kh, pk0, D_ratio):
    """Sheth-Tormen collapsed MASS fraction in halos > M_min (integrated over lnM)."""
    Ms = np.logspace(np.log10(M_min), 16.5, 160)
    sig = sigma_M_table(kh, pk0, Ms) * D_ratio
    nu = 1.686 / sig
    a_st, p_st = 0.707, 0.3
    A = 0.3222
    f_nu = A * np.sqrt(2 * a_st * nu ** 2 / np.pi) * (1 + (a_st * nu ** 2) ** -p_st) * np.exp(-a_st * nu ** 2 / 2)
    dln_nu = np.gradient(np.log(nu))
    return float(abs(np.sum(f_nu * dln_nu)))


def fof_groups(pos, b=0.2):
    link = b * (L_BOX / NP)
    tree = cKDTree(pos, boxsize=L_BOX)
    pairs = tree.query_pairs(link, output_type="ndarray")
    n = len(pos)
    if len(pairs) == 0:
        return np.array([], dtype=np.int64)
    g = sparse.coo_matrix((np.ones(len(pairs), dtype=np.int8), (pairs[:, 0], pairs[:, 1])), shape=(n, n))
    _, lab = connected_components(g, directed=False)
    sizes = np.bincount(lab)
    return np.sort(sizes[sizes >= 2])[::-1]


def measure_snapshot(pos, z):
    out = {"z": z}
    z1_3 = (1.0 + z) ** 3
    for nmesh, tag in ((128, "m128"), (64, "m64")):
        rho = cic_deposit(pos, nmesh, L_BOX)
        ratio = cic_gather(rho / rho.mean(), pos, nmesh, L_BOX)  # 1+delta at each particle
        out[f"opd_mean_{tag}"] = float(np.mean(ratio))
        out[f"opd_p99_{tag}"] = float(np.percentile(ratio, 99))
        out[f"S_{tag}"] = [float(np.mean(1.0 / (1.0 + (z1_3 / (1.0 + zd) ** 3) * ratio))) for zd in Z_DIS_GRID]
        out[f"S_hom"] = [float(1.0 / (1.0 + z1_3 / (1.0 + zd) ** 3)) for zd in Z_DIS_GRID]
    sizes = fof_groups(pos)
    out["n_groups_ge2"] = int(len(sizes))
    return out, sizes


def main():
    t0 = time.time()
    print("=== Task 29A: PM N-body validation of the 3D cosmic-web inputs ===")
    print(f"    N_p={NP}^3, mesh={NG}^3, L={L_BOX} Mpc/h, m_p={M_PART:.2e} Msun/h")
    kh, pk0 = camb_pk()
    rng = np.random.default_rng(29)
    pos, mom, sig_ic = make_ics(kh, pk0, rng)
    print(f"    ICs ready at z_i={1/A_INIT-1:.0f} (sigma_delta(128^3 grid, z=0 lin)={sig_ic:.2f}) [{time.time()-t0:.0f}s]")

    a_snaps = np.array([1.0 / (1.0 + z) for z in Z_SNAPS])
    a_grid = np.unique(np.concatenate([a_snaps, np.exp(np.linspace(np.log(A_INIT), 0.0, 60))]))
    a_grid = a_grid[a_grid >= A_INIT]
    # enforce max d ln a = 0.06 between consecutive nodes
    nodes = [a_grid[0]]
    for a in a_grid[1:]:
        while np.log(a / nodes[-1]) > 0.06:
            nodes.append(nodes[-1] * np.exp(0.06))
        nodes.append(a)
    nodes = np.array(nodes)
    snap_at = {int(np.argmin(np.abs(nodes - a))): z for a, z in zip(a_snaps, Z_SNAPS)}

    acc = accel(pos, nodes[0])
    snaps, size_store = [], {}
    for i in range(len(nodes) - 1):
        a0, a1 = nodes[i], nodes[i + 1]
        am = np.sqrt(a0 * a1)
        mom += acc * kick_factor(a0, am)
        pos = (pos + mom * drift_factor(a0, a1)) % L_BOX
        acc = accel(pos, a1)
        mom += acc * kick_factor(am, a1)
        if (i + 1) in snap_at:
            z = snap_at[i + 1]
            ts = time.time()
            m, sizes = measure_snapshot(pos, z)
            snaps.append(m)
            size_store[f"z{z:g}"] = sizes.astype(np.int32)
            fm = 100 * sizes[sizes >= 365].sum() / NP ** 3 if len(sizes) else 0.0
            print(f"    z={z:5.2f}: S128(zdis=3.2)={m['S_m128'][3]:.3f} S64={m['S_m64'][3]:.3f} "
                  f"hom={m['S_hom'][3]:.3f} | FoF groups>=2: {m['n_groups_ge2']}, "
                  f"mass frac in N>=365 (M>~1e14.4): {fm:.1f}% [{time.time()-t0:.0f}s, meas {time.time()-ts:.0f}s]", flush=True)

    # --- Sheth-Tormen cross-check at the same snapshots
    Dz = growth_D(1.0 / (1.0 + np.array(Z_SNAPS))) / growth_D(1.0)[0]
    logM_grid = [13.0, 13.5, 14.0, 14.4, 14.8]
    st_tab = {f"{lm:g}": [st_mass_fraction_above(10 ** lm, z, kh, pk0, d) for z, d in zip(Z_SNAPS, Dz)]
              for lm in logM_grid}
    nb_tab = {}
    for lm in logM_grid:
        nmin = 10 ** lm / M_PART
        nb_tab[f"{lm:g}"] = [float(size_store[f"z{z:g}"][size_store[f"z{z:g}"] >= nmin].sum() / NP ** 3) for z in Z_SNAPS]

    print("\n    Mass fraction in halos > M_min at z=0: N-body FoF vs Sheth-Tormen")
    for lm in logM_grid:
        print(f"      logM>{lm:4.1f}: FoF={nb_tab[f'{lm:g}'][-1]:.3f}  ST={st_tab[f'{lm:g}'][-1]:.3f}")

    out = {
        "setup": {"N_part": NP, "N_mesh": NG, "L_box_mpch": L_BOX, "m_part_msun_h": M_PART,
                  "z_init": 1.0 / A_INIT - 1.0, "n_steps": int(len(nodes) - 1),
                  "background": "flat LCDM Om=0.3102 (structure measurement only)"},
        "z_snaps": Z_SNAPS, "z_dis_grid": Z_DIS_GRID, "snapshots": snaps,
        "logM_grid": logM_grid, "fvir_nbody_FoF": nb_tab, "fvir_sheth_tormen": st_tab,
        "elapsed_s": round(time.time() - t0, 1),
    }
    with open(OUT_JSON, "w") as f:
        json.dump(out, f, indent=2)
    np.savez_compressed(OUT_NPZ, **{k: v for k, v in size_store.items()})
    print(f"\nSaved {OUT_JSON} in {out['elapsed_s']}s")


if __name__ == "__main__":
    main()
