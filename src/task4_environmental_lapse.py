"""
Task 4: Environmental Regional-Lapse Mass-Step & 3D Displacement Field.
Cross-matches raw Pantheon+ FITRES coordinates (full_input.csv) against the 2MRS v2.4.0
galaxy catalog to compute delta_10Mpc around each SN host, tests continuous regional
lapse vs binary 10^10 M_sun mass step, and exports 3D LCDM-vs-Timescape displacement field.
"""
import os
import sys
import json
import numpy as np
import pandas as pd
from scipy import spatial, optimize, linalg

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'data', 'SNe-PantheonPlus-Analysis'))
from distmod import timescape as TS_distmod, flrw as FLRW_distmod

C_KM_S = 299792.458


def radec_to_galactic(ra_deg, dec_deg):
    """Convert ICRS (RA, Dec) in degrees to Galactic (l, b) in degrees (J2000)."""
    ra = np.radians(ra_deg)
    dec = np.radians(dec_deg)
    # J2000 Galactic north pole & ascending node
    ra_gp = np.radians(192.85948)
    dec_gp = np.radians(27.12825)
    l_ncp = np.radians(122.93192)

    sin_b = np.sin(dec) * np.sin(dec_gp) + np.cos(dec) * np.cos(dec_gp) * np.cos(ra - ra_gp)
    b = np.arcsin(np.clip(sin_b, -1.0, 1.0))
    y = np.cos(dec) * np.sin(ra - ra_gp)
    x = np.sin(dec) * np.cos(dec_gp) - np.cos(dec) * np.sin(dec_gp) * np.cos(ra - ra_gp)
    l = l_ncp - np.arctan2(y, x)
    l_deg = np.degrees(l) % 360.0
    b_deg = np.degrees(b)
    return l_deg, b_deg


def vhel_to_vcmb(vhel, l_deg, b_deg):
    """Convert heliocentric velocity to CMB frame using Planck dipole."""
    # Planck 2018 dipole: v = 369.82 km/s towards (l=264.021, b=48.253)
    l0, b0 = np.radians(264.021), np.radians(48.253)
    l, b = np.radians(l_deg), np.radians(b_deg)
    cos_theta = np.sin(b) * np.sin(b0) + np.cos(b) * np.cos(b0) * np.cos(l - l0)
    return vhel + 369.82 * cos_theta


def radec_dist_to_xyz(ra_deg, dec_deg, dist_mpc):
    ra = np.radians(ra_deg)
    dec = np.radians(dec_deg)
    x = dist_mpc * np.cos(dec) * np.cos(ra)
    y = dist_mpc * np.cos(dec) * np.sin(ra)
    z = dist_mpc * np.sin(dec)
    return np.column_stack([x, y, z])


def load_2mrs(path='data/2mrs/catalog/2mrs_1175_done.dat'):
    ras, decs, ls, bs, kcs, vs = [], [], [], [], [], []
    with open(path, 'r') as f:
        for line in f:
            if line.startswith('#') or not line.strip():
                continue
            parts = line.split()
            try:
                ra = float(parts[1])
                dec = float(parts[2])
                l = float(parts[3])
                b = float(parts[4])
                kc = float(parts[5])
                v = float(parts[24])
            except (IndexError, ValueError):
                continue
            ras.append(ra)
            decs.append(dec)
            ls.append(l)
            bs.append(b)
            kcs.append(kc)
            vs.append(v)
    df = pd.DataFrame({
        'RA': ras, 'DEC': decs, 'l': ls, 'b': bs, 'k_c': kcs, 'v_hel': vs
    })
    df['v_cmb'] = vhel_to_vcmb(df['v_hel'].to_numpy(), df['l'].to_numpy(), df['b'].to_numpy())
    df['z_cmb'] = df['v_cmb'] / C_KM_S
    return df


def main():
    print("Loading 2MRS v2.4.0 catalog...")
    gals = load_2mrs()
    # Select 2MRS galaxies in 0.002 < z_cmb < 0.065 and |b| > 8 deg
    gals = gals[(gals['z_cmb'] > 0.002) & (gals['z_cmb'] < 0.065) & (np.abs(gals['b']) > 8.0)].copy()
    H0_ref = 65.3
    d_gal = (C_KM_S / H0_ref) * gals['z_cmb'].to_numpy()
    xyz_gal = radec_dist_to_xyz(gals['RA'].to_numpy(), gals['DEC'].to_numpy(), d_gal)

    # Empirical radial selection function phi(d) from K_s <= 11.75 galaxy counts
    # Bin d in 10 Mpc shells, fit smooth polynomial to log(N / V_shell)
    bins = np.linspace(10.0, 260.0, 26)
    counts, _ = np.histogram(d_gal, bins=bins)
    r_mid = 0.5 * (bins[:-1] + bins[1:])
    shell_vol = (4.0 / 3.0) * np.pi * (bins[1:]**3 - bins[:-1]**3) * 0.86  # ~86% sky (|b|>8)
    n_obs = np.maximum(counts / shell_vol, 1e-8)
    # Smooth selection weight w(d) = n_ref / n_obs(d) normalized at d=30 Mpc
    poly = np.polyfit(r_mid, np.log(n_obs), deg=3)
    log_n_fit = np.polyval(poly, np.clip(d_gal, 15.0, 250.0))
    n_fit_ref = np.exp(np.polyval(poly, 30.0))
    weights_gal = np.clip(n_fit_ref / np.exp(log_n_fit), 1.0, 50.0)
    mean_rho = np.sum(weights_gal) / ((4.0 / 3.0) * np.pi * (250.0**3) * 0.86)

    print(f"2MRS galaxies in volume: {len(gals)}, mean weighted density = {mean_rho:.4e} Mpc^-3")

    # Build KDTree for fast 10 Mpc sphere queries
    tree = spatial.cKDTree(xyz_gal)
    vol_10 = (4.0 / 3.0) * np.pi * (10.0**3)

    # Load Pantheon+ raw FITRES (full_input.csv)
    sne = pd.read_csv('data/zenodo_12729746/full_input.csv')
    if 'Unnamed: 0' in sne.columns:
        sne = sne.drop(columns=['Unnamed: 0'])
    l_sn, b_sn = radec_to_galactic(sne['RA'].to_numpy(), sne['DEC'].to_numpy())
    sne['l'] = l_sn
    sne['b'] = b_sn

    # Select SNe within 2MRS volume: 0.005 <= zCMB <= 0.050 and |b| > 8 deg and valid HOST_LOGMASS
    mask_sn = (
        (sne['zCMB'] >= 0.005) & (sne['zCMB'] <= 0.050) &
        (np.abs(sne['b']) > 8.0) & (sne['HOST_LOGMASS'] > 0)
    )
    sub = sne[mask_sn].copy().reset_index(drop=True)
    d_sn = (C_KM_S / H0_ref) * sub['zCMB'].to_numpy()
    xyz_sn = radec_dist_to_xyz(sub['RA'].to_numpy(), sub['DEC'].to_numpy(), d_sn)

    # Compute delta_10Mpc around each SN host
    neighbors = tree.query_ball_point(xyz_sn, r=10.0)
    delta_10 = np.empty(len(sub))
    for i, nbr in enumerate(neighbors):
        rho_local = np.sum(weights_gal[nbr]) / vol_10 if len(nbr) > 0 else 0.0
        delta_10[i] = (rho_local - mean_rho) / mean_rho
    sub['delta_10'] = delta_10

    # Compute Timescape (fv0=0.737, H0=65.3) and Flat LCDM (Om0=0.30, H0=67.4) Hubble residuals
    ts = TS_distmod(om0=None, fv0=0.737, H0=65.3)
    fl = FLRW_distmod(0.30, 0.70, H0=67.4)
    zcmb = sub['zCMB'].to_numpy()
    zhel = sub['zHEL'].to_numpy()
    mu_ts = np.array([5.0 * np.log10(ts.dL(zc) * (1 + zh) / (1 + zc)) + 25.0 for zc, zh in zip(zcmb, zhel)])
    mu_lcdm = np.array([5.0 * np.log10(fl.dH * fl.dL(zc) * (1 + zh) / (1 + zc)) + 25.0 for zc, zh in zip(zcmb, zhel)])

    # Fit Tripp parameters (alpha, beta, M) on this sample (baseline, no step)
    mB = sub['mB'].to_numpy()
    x1 = sub['x1'].to_numpy()
    c = sub['c'].to_numpy()
    mass = sub['HOST_LOGMASS'].to_numpy()
    step_mask = (mass >= 10.0).astype(float) - 0.5

    def fit_tripp_model(mu_model, extra_reg=None):
        # Minimize sum((mB - mu - M + alpha*x1 - beta*c - gamma*extra_reg)^2) / sigma^2
        # Estimate sigma from MAD/std
        X = [np.ones(len(sub)), -x1, c]
        if extra_reg is not None:
            X.append(extra_reg)
        X = np.column_stack(X)
        y = mB - mu_model
        coef, _, _, _ = np.linalg.lstsq(X, y, rcond=None)
        res = y - X @ coef
        sigma = np.std(res, ddof=X.shape[1])
        chi2 = np.sum((res / 0.15)**2)  # fixed 0.15 mag intrinsic+meas scale for BIC comparison
        # Profile likelihood BIC with free sigma^2: N * ln(RSS/N) + k * ln(N)
        N = len(sub)
        k = X.shape[1] + 1
        bic_profile = N * np.log(np.sum(res**2) / N) + k * np.log(N)
        return coef, res, sigma, bic_profile

    N_sub = len(sub)
    print(f"\n=== Task 4: Environmental Regional-Lapse vs Binary Mass Step (N={N_sub} SNe, 0.005<=z<=0.050) ===")
    c_base, r_base, s_base, bic_base = fit_tripp_model(mu_ts, None)
    c_mass, r_mass, s_mass, bic_mass = fit_tripp_model(mu_ts, step_mask)
    c_d10, r_d10, s_d10, bic_d10 = fit_tripp_model(mu_ts, delta_10)
    log_1p_d10 = np.log1p(np.maximum(delta_10, -0.95))
    c_logd, r_logd, s_logd, bic_logd = fit_tripp_model(mu_ts, log_1p_d10)

    print(f"Baseline (no step)      : RMS={s_base:.4f} mag | BIC={bic_base:.2f}")
    print(f"Binary 10^10 Msun step  : step={c_mass[3]:+.4f} mag | RMS={s_mass:.4f} | dBIC={bic_mass - bic_base:+.2f}")
    print(f"Linear delta_10Mpc      : slope={c_d10[3]:+.5f} mag | RMS={s_d10:.4f} | dBIC={bic_d10 - bic_base:+.2f}")
    print(f"Log(1+delta_10Mpc) lapse: slope={c_logd[3]:+.5f} mag | RMS={s_logd:.4f} | dBIC={bic_logd - bic_base:+.2f}")

    # Bin residuals by delta_10 quartiles and check against sigma_int = 0.199 sibling floor
    qs = np.quantile(delta_10, [0.0, 0.25, 0.50, 0.75, 1.0])
    print("\n--- Hubble Residuals Binned by delta_10Mpc Quartiles (sigma_int=0.199 floor) ---")
    bins_summary = []
    for i in range(4):
        if i < 3:
            m = (delta_10 >= qs[i]) & (delta_10 < qs[i + 1])
        else:
            m = (delta_10 >= qs[i]) & (delta_10 <= qs[i + 1])
        mean_r = float(np.mean(r_base[m]))
        err_r = float(0.199 / np.sqrt(np.sum(m)))
        mean_d = float(np.mean(delta_10[m]))
        print(f"  Q{i+1} (delta_10 in [{qs[i]:+6.2f}, {qs[i+1]:+6.2f}], N={np.sum(m):3d}): <delta>={mean_d:+6.2f} | <dmu>={mean_r:+.4f} +- {err_r:.4f} mag ({mean_r/err_r:+.2f} sigma)")
        bins_summary.append({'quartile': i + 1, 'N': int(np.sum(m)), 'mean_delta': mean_d, 'mean_dmu': mean_r, 'err_floor': err_r})

    # Full-Covariance Schur-Complement GLS + Joint Host-Mass Marginalization (0.005 <= zCMB <= 0.055)
    COVd = np.load('data/zenodo_12729746/PP_1690_COVd.npy')
    mask_gls = (
        (sne['zCMB'] >= 0.005) & (sne['zCMB'] <= 0.055) &
        (np.abs(sne['b']) > 8.0) & (sne['HOST_LOGMASS'] > 0)
    )
    idx_gls = np.where(mask_gls)[0]
    sub_g = sne.iloc[idx_gls].copy().reset_index(drop=True)
    N_g = len(sub_g)
    idx3_g = np.column_stack([3 * idx_gls, 3 * idx_gls + 1, 3 * idx_gls + 2]).ravel()
    sub_cov_g = COVd[np.ix_(idx3_g, idx3_g)]
    idx_A = np.arange(0, 3 * N_g, 3)
    idx_B = np.sort(np.concatenate([np.arange(1, 3 * N_g, 3), np.arange(2, 3 * N_g, 3)]))
    C_AA = sub_cov_g[np.ix_(idx_A, idx_A)]
    C_AB = sub_cov_g[np.ix_(idx_A, idx_B)]
    C_BB = sub_cov_g[np.ix_(idx_B, idx_B)]
    chol_BB = linalg.cho_factor(C_BB, lower=True)
    S_g = C_AA - C_AB @ linalg.cho_solve(chol_BB, C_AB.T)
    S_tot_g = 0.5 * (S_g + S_g.T) + (10.0**(-1.665)) * np.eye(N_g)
    inv_S_g = linalg.inv(S_tot_g)

    d_sn_g = (C_KM_S / H0_ref) * sub_g['zCMB'].to_numpy()
    xyz_sn_g = radec_dist_to_xyz(sub_g['RA'].to_numpy(), sub_g['DEC'].to_numpy(), d_sn_g)
    nbrs_g = tree.query_ball_point(xyz_sn_g, r=10.0)
    delta_10_g = np.array([
        ((np.sum(weights_gal[n]) / vol_10) - mean_rho) / mean_rho if len(n) > 0 else -1.0
        for n in nbrs_g
    ])
    zc_g = sub_g['zCMB'].to_numpy()
    zh_g = sub_g['zHEL'].to_numpy()
    mu_ts_g = np.array([5.0 * np.log10(ts.dL(zc) * (1 + zh) / (1 + zc)) + 25.0 for zc, zh in zip(zc_g, zh_g)])
    y_g = sub_g['mB'].to_numpy() - mu_ts_g
    x1_g = sub_g['x1'].to_numpy()
    c_g = sub_g['c'].to_numpy()
    mstep_g = (sub_g['HOST_LOGMASS'].to_numpy() >= 10.0).astype(float) - 0.5

    # Baseline GLS with mass step only
    X_base_g = np.column_stack([np.ones(N_g), -x1_g, c_g, mstep_g])
    beta_base_g = linalg.inv(X_base_g.T @ inv_S_g @ X_base_g) @ (X_base_g.T @ inv_S_g @ y_g)
    r_base_g = y_g - X_base_g @ beta_base_g
    chi2_base_g = float(r_base_g @ inv_S_g @ r_base_g)

    gls_results = {'N_gls': int(N_g), 'chi2_mass_baseline': chi2_base_g}
    print(f"\n=== Task 4b: Full-Covariance Schur-GLS + Host-Mass Marginalized Regional Lapse (N={N_g}, 0.005<=z<=0.055) ===")
    for reg_name, reg_vec in [
        ('void_vs_wall_split', (delta_10_g < 0.5).astype(float) - 0.5),
        ('regional_outflow_lapse', np.log1p(np.maximum(delta_10_g, -0.95)) / (zc_g / 0.02)),
        ('log_1p_delta10', np.log1p(np.maximum(delta_10_g, -0.95))),
    ]:
        X_g = np.column_stack([np.ones(N_g), -x1_g, c_g, mstep_g, reg_vec])
        cov_b = linalg.inv(X_g.T @ inv_S_g @ X_g)
        b_g = cov_b @ (X_g.T @ inv_S_g @ y_g)
        se_g = np.sqrt(np.diag(cov_b))
        r_g = y_g - X_g @ b_g
        chi2_g = float(r_g @ inv_S_g @ r_g)
        dchi2_g = chi2_g - chi2_base_g
        dbic_g = dchi2_g + np.log(N_g)
        snr_g = float(b_g[4] / se_g[4])
        print(f"  [{reg_name:24s}]: coef={b_g[4]:+.4f} +- {se_g[4]:.4f} ({snr_g:+.2f} sigma) | mass_step={b_g[3]:+.4f} | dchi2={dchi2_g:+.2f}, dBIC={dbic_g:+.2f}")
        gls_results[reg_name] = {
            'coef': float(b_g[4]), 'err': float(se_g[4]), 'snr': snr_g,
            'mass_step': float(b_g[3]), 'dchi2_gls': float(dchi2_g), 'dBIC_gls': float(dbic_g),
        }

    # Export 3D LCDM-vs-Timescape displacement vector field for 2MRS galaxies
    z_g = gals['z_cmb'].to_numpy()
    # Compute comoving distance D_M(z) in LCDM (H0=67.4, Om0=0.30) vs Timescape (H0=65.3, fv0=0.737)
    # Use fast grid interpolation
    z_grid = np.linspace(0.0, 0.07, 100)
    dm_ts_grid = np.array([0.0 if zi == 0 else ts.dL(zi) / (1.0 + zi) for zi in z_grid])
    dm_lcdm_grid = np.array([0.0 if zi == 0 else fl.dH * fl.dL(zi) / (1.0 + zi) for zi in z_grid])
    dm_ts_gal = np.interp(z_g, z_grid, dm_ts_grid)
    dm_lcdm_gal = np.interp(z_g, z_grid, dm_lcdm_grid)

    xyz_ts = radec_dist_to_xyz(gals['RA'].to_numpy(), gals['DEC'].to_numpy(), dm_ts_gal)
    xyz_lcdm = radec_dist_to_xyz(gals['RA'].to_numpy(), gals['DEC'].to_numpy(), dm_lcdm_gal)
    disp_vec = xyz_ts - xyz_lcdm  # Mpc

    os.makedirs('results', exist_ok=True)
    np.savez_compressed(
        'results/task4_2mrs_3d_diff_map.npz',
        xyz_lcdm=xyz_lcdm.astype(np.float32),
        xyz_ts=xyz_ts.astype(np.float32),
        disp_vec=disp_vec.astype(np.float32),
        z_cmb=z_g.astype(np.float32),
    )
    out = {
        'N_2mrs': int(len(gals)),
        'N_sn_matched': int(N_sub),
        'rms_baseline': float(s_base),
        'binary_mass_step': {'step_mag': float(c_mass[3]), 'dBIC': float(bic_mass - bic_base)},
        'linear_delta10': {'slope_mag': float(c_d10[3]), 'dBIC': float(bic_d10 - bic_base)},
        'log_1p_delta10': {'slope_mag': float(c_logd[3]), 'dBIC': float(bic_logd - bic_base)},
        'quartiles': bins_summary,
        'gls_full_covariance': gls_results,
        'max_disp_Mpc': float(np.max(np.linalg.norm(disp_vec, axis=1))),
        'rms_disp_Mpc': float(np.sqrt(np.mean(np.sum(disp_vec**2, axis=1)))),
    }
    with open('results/task4_environmental_lapse.json', 'w') as f:
        json.dump(out, f, indent=2)
    print(f"\nExported 3D diff map (N={len(gals)} galaxies, max disp={out['max_disp_Mpc']:.2f} Mpc) to results/task4_2mrs_3d_diff_map.npz")


if __name__ == '__main__':
    main()
