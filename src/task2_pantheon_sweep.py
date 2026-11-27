"""
Task 2: Pantheon+ P+1690 z_min Sweep & Peculiar Velocity (PV) Sensitivity Check.
Implements the exact 5-parameter Dirac-delta SALT2 likelihood of Seifert et al. (2025)
using exact Schur-complement + eigendecomposition + fast precomputed mu(Q) interpolation,
parallelized across CPU cores with dynesty.
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import sys
import json
import time
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import pandas as pd
from scipy import linalg
import dynesty

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'data', 'SNe-PantheonPlus-Analysis'))
from distmod import timescape as TS_distmod, flrw as FLRW_distmod

C_KM_S = 299792.458


def build_mu_grids(zcmb, zhel):
    """
    Precompute mu(Q) grids for fast pure-NumPy linear interpolation.
    """
    N = len(zcmb)
    hel_factor = (1.0 + zhel) / (1.0 + zcmb)
    fv_grid = np.linspace(0.45, 0.85, 201)
    om_grid = np.linspace(0.10, 0.60, 201)

    mu_ts_grid = np.empty((len(fv_grid), N))
    for j, fv in enumerate(fv_grid):
        ts = TS_distmod(om0=None, fv0=fv, H0=61.7)
        dL = np.array([ts.dL(z) for z in zcmb])
        mu_ts_grid[j] = 5.0 * np.log10(dL * hel_factor) + 25.0

    mu_lcdm_grid = np.empty((len(om_grid), N))
    for j, om in enumerate(om_grid):
        fl = FLRW_distmod(om, 1.0 - om, H0=66.7)
        dL = np.array([fl.dH * fl.dL(z) for z in zcmb])
        mu_lcdm_grid[j] = 5.0 * np.log10(dL * hel_factor) + 25.0

    return fv_grid, mu_ts_grid, om_grid, mu_lcdm_grid


class FastMuInterp:
    def __init__(self, q_grid, mu_grid):
        self.q0 = float(q_grid[0])
        self.dq = float(q_grid[1] - q_grid[0])
        self.nmax = len(q_grid) - 2
        self.mu_grid = mu_grid

    def __call__(self, q):
        t = (q - self.q0) / self.dq
        idx = int(t)
        if idx < 0:
            idx = 0
        elif idx > self.nmax:
            idx = self.nmax
        frac = t - idx
        return self.mu_grid[idx] + frac * (self.mu_grid[idx + 1] - self.mu_grid[idx])


class FastDiracLikelihood:
    """
    Exact 5-parameter Dirac-delta SALT2 likelihood using Schur complement + eigendecomposition.
    """
    def __init__(self, mB, x1, c, COVd, mu_interp):
        self.mB = mB
        self.x1 = x1
        self.c = c
        self.N = len(mB)
        self.mu_interp = mu_interp

        idx_A = np.arange(0, 3 * self.N, 3)
        idx_B = np.sort(np.concatenate([np.arange(1, 3 * self.N, 3), np.arange(2, 3 * self.N, 3)]))

        C_AA = COVd[np.ix_(idx_A, idx_A)]
        C_AB = COVd[np.ix_(idx_A, idx_B)]
        C_BB = COVd[np.ix_(idx_B, idx_B)]

        chol_BB = linalg.cho_factor(C_BB, lower=True)
        self.logdet_BB = 2.0 * np.sum(np.log(np.diag(chol_BB[0])))

        C_BB_inv_C_BA = linalg.cho_solve(chol_BB, C_AB.T)
        S = C_AA - C_AB @ C_BB_inv_C_BA
        S = 0.5 * (S + S.T)

        lam, Q = linalg.eigh(S)
        self.lam = np.maximum(lam, 1e-15)
        self.QT = np.ascontiguousarray(Q.T)
        self.const_log = 3 * self.N * np.log(2.0 * np.pi) + self.logdet_BB

    def __call__(self, theta):
        Q_param, alpha, beta, M, log10_VM = theta
        VM = 10.0**log10_VM
        mu = self.mu_interp(Q_param)
        r_A = self.mB - mu - M + alpha * self.x1 - beta * self.c
        proj = self.QT @ r_A
        denom = self.lam + VM
        return -0.5 * (self.const_log + np.sum(np.log(denom)) + np.sum((proj**2) / denom))


def run_nested(loglike_fn, q_bounds, nlive=250, dlogz=0.1, seed=42):
    bounds = [q_bounds, (0.0, 1.0), (0.0, 7.0), (-20.3, -18.3), (-10.0, 4.0)]
    lo = np.array([b[0] for b in bounds])
    span = np.array([b[1] - b[0] for b in bounds])

    def ptform(u):
        return lo + span * u

    rstate = np.random.default_rng(seed)
    sampler = dynesty.NestedSampler(loglike_fn, ptform, ndim=5, nlive=nlive, rstate=rstate)
    sampler.run_nested(dlogz=dlogz, print_progress=False)
    res = sampler.results

    logz = float(res.logz[-1])
    logz_err = float(res.logzerr[-1])
    weights = np.exp(res.logwt - res.logz[-1])
    samples = res.samples

    def q_stats(col):
        qs = dynesty.utils.quantile(samples[:, col], [0.16, 0.50, 0.84], weights=weights)
        return float(qs[1]), float(qs[2] - qs[1]), float(qs[1] - qs[0])

    return {
        'logZ': logz,
        'logZ_err': logz_err,
        'Q': q_stats(0),
        'alpha': q_stats(1),
        'beta': q_stats(2),
        'M': q_stats(3),
        'log10_VM': q_stats(4),
    }


# Global shared data for worker processes
_G = {}


def _init_worker(zcmb, mB, x1, c, COVd, fv_grid, mu_ts_grid, om_grid, mu_lcdm_grid):
    _G['zcmb'] = zcmb
    _G['mB'] = mB
    _G['x1'] = x1
    _G['c'] = c
    _G['COVd'] = COVd
    _G['fv_grid'] = fv_grid
    _G['mu_ts_grid'] = mu_ts_grid
    _G['om_grid'] = om_grid
    _G['mu_lcdm_grid'] = mu_lcdm_grid


def _eval_zcut(args):
    zc, pv_kms = args
    zcmb = _G['zcmb']
    imin = int(np.argmax(zcmb >= zc))
    N_sub = len(zcmb) - imin
    sub_cov = _G['COVd'][3 * imin:, 3 * imin:]
    if pv_kms > 0:
        sub_cov = sub_cov.copy()
        z_sub = np.maximum(zcmb[imin:], 1e-4)
        sigma_mu_pv = (5.0 / np.log(10.0)) * (pv_kms / (C_KM_S * z_sub))
        idx_diag = np.arange(0, 3 * N_sub, 3)
        sub_cov[idx_diag, idx_diag] += sigma_mu_pv**2

    interp_ts = FastMuInterp(_G['fv_grid'], _G['mu_ts_grid'][:, imin:])
    interp_lcdm = FastMuInterp(_G['om_grid'], _G['mu_lcdm_grid'][:, imin:])

    ll_ts = FastDiracLikelihood(_G['mB'][imin:], _G['x1'][imin:], _G['c'][imin:], sub_cov, interp_ts)
    ll_lcdm = FastDiracLikelihood(_G['mB'][imin:], _G['x1'][imin:], _G['c'][imin:], sub_cov, interp_lcdm)

    res_ts = run_nested(ll_ts, (0.500, 0.799), nlive=250, dlogz=0.1, seed=42)
    res_lcdm = run_nested(ll_lcdm, (0.143, 0.487), nlive=250, dlogz=0.1, seed=42)
    lnB = res_ts['logZ'] - res_lcdm['logZ']
    return {
        'z_min': float(zc),
        'pv_kms': float(pv_kms),
        'N': N_sub,
        'lnB': float(lnB),
        'TS': res_ts,
        'LCDM': res_lcdm,
    }


def main():
    t_start = time.time()
    df = pd.read_csv('data/zenodo_12729746/full_input.csv')
    if 'Unnamed: 0' in df.columns:
        df = df.drop(columns=['Unnamed: 0'])
    order = np.argsort(df['zCMB'].to_numpy())
    df = df.iloc[order].reset_index(drop=True)

    npy_path = 'data/zenodo_12729746/PP_1690_COVd.npy'
    if os.path.exists(npy_path):
        COVd = np.load(npy_path)
    else:
        COVd = np.loadtxt('data/zenodo_12729746/PP_1690_COVd.txt')
        np.save(npy_path, COVd)
    ind3 = np.column_stack([3 * order, 3 * order + 1, 3 * order + 2]).ravel()
    COVd = COVd[np.ix_(ind3, ind3)]

    zcmb = df['zCMB'].to_numpy()
    zhel = df['zHEL'].to_numpy()
    mB = df['mB'].to_numpy()
    x1 = df['x1'].to_numpy()
    c = df['c'].to_numpy()

    print(f"Loaded N={len(df)} SNe in {time.time()-t_start:.1f}s. Building mu grids...")
    fv_grid, mu_ts_grid, om_grid, mu_lcdm_grid = build_mu_grids(zcmb, zhel)

    z_cuts = np.round(np.arange(0.00, 0.105, 0.005), 3)
    tasks = [(float(zc), 0.0) for zc in z_cuts] + [(float(zc), 250.0) for zc in [0.000, 0.010, 0.023, 0.055]]

    print(f"Running {len(tasks)} nested-sampling tasks across 8 workers...")
    with ProcessPoolExecutor(
        max_workers=8,
        initializer=_init_worker,
        initargs=(zcmb, mB, x1, c, COVd, fv_grid, mu_ts_grid, om_grid, mu_lcdm_grid),
    ) as ex:
        all_res = list(ex.map(_eval_zcut, tasks))

    sweep_results = [r for r in all_res if r['pv_kms'] == 0.0]
    pv_results = [r for r in all_res if r['pv_kms'] > 0.0]

    print("\n=== Task 2a: z_min Sweep [0.00, 0.10] (step 0.005) ===")
    for r in sweep_results:
        fv_m, fv_p, fv_n = r['TS']['Q']
        om_m, om_p, om_n = r['LCDM']['Q']
        print(f"z_min={r['z_min']:.3f} (N={r['N']:4d}): lnB = {r['lnB']:+6.2f} | fv0 = {fv_m:.4f} (+{fv_p:.4f}/-{fv_n:.4f}) | Om0 = {om_m:.4f} (+{om_p:.4f}/-{om_n:.4f})")

    print("\n=== Task 2b: PV Sensitivity Check (sigma_v = 250 km/s) ===")
    for r in pv_results:
        print(f"PV (250 km/s) z_min={r['z_min']:.3f} (N={r['N']:4d}): lnB = {r['lnB']:+6.2f} | fv0 = {r['TS']['Q'][0]:.4f} | Om0 = {r['LCDM']['Q'][0]:.4f}")

    os.makedirs('results', exist_ok=True)
    with open('results/task2_pantheon_sweep.json', 'w') as f:
        json.dump({'sweep': sweep_results, 'pv_check': pv_results}, f, indent=2)
    print(f"\nSaved results/task2_pantheon_sweep.json in {time.time()-t_start:.1f}s.")


if __name__ == '__main__':
    main()
