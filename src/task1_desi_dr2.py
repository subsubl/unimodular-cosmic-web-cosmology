"""
Task 1: DESI DR2 Radial & Anisotropic BAO Projection Audit.
Part A: Full 13-point DESI DR2 BAO data vector with full off-diagonal covariance.
Part B: 6-bin radial-only (DH/rs) follow-up (Buchert arXiv:2611.31041v1 methodology),
evaluated with both full 6x6 covariance and diagonal errors.
"""
import sys
import os
import json
import numpy as np
from scipy import integrate, optimize

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'data', 'SNe-PantheonPlus-Analysis'))
from distmod import timescape as TS_distmod

C_KM_S = 299792.458


def load_desi_dr2(data_dir='data/bao_data/desi_bao_dr2'):
    mean_file = os.path.join(data_dir, 'desi_gaussian_bao_ALL_GCcomb_mean.txt')
    cov_file = os.path.join(data_dir, 'desi_gaussian_bao_ALL_GCcomb_cov.txt')
    z_list, val_list, qty_list = [], [], []
    with open(mean_file, 'r') as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith('#'):
                continue
            parts = line.split()
            z_list.append(float(parts[0]))
            val_list.append(float(parts[1]))
            qty_list.append(parts[2])
    cov = np.loadtxt(cov_file)
    return np.array(z_list), np.array(val_list), qty_list, cov


def flrw_predictions(z_arr, qty_list, om0, w0, wa, hrd):
    """
    Compute FLRW predictions for DM/rs, DH/rs, DV/rs.
    hrd = (H0 / 100) * rs_Mpc  ->  c / (H0 * rs) = C_KM_S / (100 * hrd)
    """
    c_over_H0rs = C_KM_S / (100.0 * hrd)

    def E_z(z):
        a = 1.0 / (1.0 + z)
        de = a**(-3.0 * (1.0 + w0 + wa)) * np.exp(-3.0 * wa * (1.0 - a))
        val = om0 * (1.0 + z)**3 + (1.0 - om0) * de
        return np.sqrt(np.maximum(val, 1e-12))

    unique_z = np.unique(z_arr)
    dm_map, dh_map = {}, {}
    for z in unique_z:
        I, _ = integrate.quad(lambda zp: 1.0 / E_z(zp), 0.0, z)
        dm_map[z] = c_over_H0rs * I
        dh_map[z] = c_over_H0rs / E_z(z)

    preds = np.empty(len(z_arr))
    for i, (z, q) in enumerate(zip(z_arr, qty_list)):
        dm = dm_map[z]
        dh = dh_map[z]
        if q == 'DM_over_rs':
            preds[i] = dm
        elif q == 'DH_over_rs':
            preds[i] = dh
        elif q == 'DV_over_rs':
            preds[i] = (z * dm**2 * dh)**(1.0 / 3.0)
        else:
            raise ValueError(f"Unknown quantity: {q}")
    return preds


def timescape_predictions(z_arr, qty_list, fv0, H0, rs_eff, dh_mode='H_dressed', eta_Q=0.0):
    """
    Compute Timescape predictions for DM/rs, DH/rs, DV/rs.
    Supported dh_mode values:
      - 'H_dressed': c / H_dressed(z_wall)
      - 'H_bare': c / H_bar(z_wall)
      - 'H_bare_lapse_13': c / (gamma(z)^(1/3) * H_bar(z_wall))
      - 'H_bare_morphon_perc': H_bare_lapse_13 with percolation pulse eta_Q at f_v=0.53
      - 'H_bare_pure_buchert': c / H_bar(z_bar=z) using 1+z_bar = a_bar0/a_bar
      - 'dDM_dz': flat-FLRW derivative trap dD_M/dz
      - 'null_cone_gamma_z_over_0': (c / H_dressed) * (gamma_z / gamma_0)
      - 'null_cone_gamma_0_over_z': (c / H_dressed) * (gamma_0 / gamma_z)
    """
    ts = TS_distmod(om0=None, fv0=fv0, H0=H0)
    ts.c = C_KM_S
    ts.dH = C_KM_S / H0
    Hbar0 = H0 / ts._hf
    gamma0 = 1.0 + 0.5 * fv0
    A0 = (fv0**(2.0 / 3.0)) / (1.0 - fv0)
    t0_phys = (4.0 * fv0**2 + fv0 + 4.0) / (6.0 * H0)

    unique_z = np.unique(z_arr)
    dm_map, dh_map = {}, {}
    for z in unique_z:
        dm = ts.dL(z) / (1.0 + z)
        dm_map[z] = dm

        t_bar = ts.tex(z)  # in units of 1/Hbar0
        fv_z = ts.fv_t(t_bar)
        gamma_z = 1.0 + 0.5 * fv_z
        t_phys = t_bar / Hbar0
        H_dressed_z = (4.0 * fv_z**2 + fv_z + 4.0) / (6.0 * t_phys)
        H_bare_z = (2.0 + fv_z) / (3.0 * t_phys)

        if dh_mode == 'H_dressed':
            dh = C_KM_S / H_dressed_z
        elif dh_mode == 'H_bare':
            dh = C_KM_S / H_bare_z
        elif dh_mode == 'H_bare_lapse_13':
            dh = C_KM_S / (H_bare_z * (gamma_z**(1.0 / 3.0)))
        elif dh_mode == 'H_bare_morphon_perc':
            pulse = np.exp(-0.5 * ((fv_z - 0.53) / 0.065)**2)
            H_morph = H_bare_z * (1.0 - eta_Q * pulse)
            dh = C_KM_S / (H_morph * (gamma_z**(1.0 / 3.0)))
        elif dh_mode == 'H_bare_pure_buchert':
            # Solve f_v^(2/3) / (1 - f_v) = A0 / (1 + z) directly in bare redshift
            rhs = A0 / (1.0 + z)
            fv_b = optimize.brentq(lambda fv: (fv**(2.0 / 3.0)) / (1.0 - fv) - rhs, 1e-8, 0.9999)
            t_b_phys = t0_phys * fv_b * (1.0 - fv0) / (fv0 * (1.0 - fv_b))
            H_b = (2.0 + fv_b) / (3.0 * t_b_phys)
            dh = C_KM_S / H_b
        elif dh_mode == 'dDM_dz':
            eps = 1e-4
            dm_p = ts.dL(z + eps) / (1.0 + z + eps)
            dm_m = ts.dL(z - eps) / (1.0 + z - eps)
            dh = (dm_p - dm_m) / (2.0 * eps)
        elif dh_mode == 'null_cone_gamma_z_over_0':
            dh = (C_KM_S / H_dressed_z) * (gamma_z / gamma0)
        elif dh_mode == 'null_cone_gamma_0_over_z':
            dh = (C_KM_S / H_dressed_z) * (gamma0 / gamma_z)
        else:
            raise ValueError(f"Unknown dh_mode: {dh_mode}")

        dh_map[z] = dh

    preds = np.empty(len(z_arr))
    for i, (z, q) in enumerate(zip(z_arr, qty_list)):
        dm = dm_map[z] / rs_eff
        dh = dh_map[z] / rs_eff
        if q == 'DM_over_rs':
            preds[i] = dm
        elif q == 'DH_over_rs':
            preds[i] = dh
        elif q == 'DV_over_rs':
            preds[i] = (z * dm**2 * dh)**(1.0 / 3.0)
        else:
            raise ValueError(f"Unknown quantity: {q}")
    return preds


def run_suite(z_arr, obs, qty_list, cov, label):
    inv_cov = np.linalg.inv(cov)
    err_diag = np.sqrt(np.diag(cov))

    def chi2_from_pred(pred):
        diff = obs - pred
        return float(diff @ inv_cov @ diff)

    out = {'N_data': int(len(obs)), 'label': label}
    print(f"\n=== {label} (N={len(obs)}) ===")

    res_lcdm = optimize.minimize(
        lambda p: chi2_from_pred(flrw_predictions(z_arr, qty_list, p[0], -1.0, 0.0, p[1])),
        x0=[0.30, 101.0],
        bounds=[(0.05, 0.95), (50.0, 150.0)],
        method='L-BFGS-B'
    )
    chi2_lcdm = float(res_lcdm.fun)
    out['Flat_LCDM'] = {'chi2': chi2_lcdm, 'dof': len(obs) - 2, 'om0': float(res_lcdm.x[0]), 'hrd': float(res_lcdm.x[1])}
    print(f"Flat LCDM (k=2): chi2 = {chi2_lcdm:7.3f} (dof={len(obs)-2:2d}) | Om0={res_lcdm.x[0]:.4f}, h*rd={res_lcdm.x[1]:.3f}")

    res_w0wa = optimize.minimize(
        lambda p: chi2_from_pred(flrw_predictions(z_arr, qty_list, p[0], p[1], p[2], p[3])),
        x0=[0.32, -0.7, -1.0, 100.0],
        bounds=[(0.05, 0.95), (-2.5, 0.8), (-5.0, 2.0), (50.0, 150.0)],
        method='L-BFGS-B'
    )
    chi2_w0wa = float(res_w0wa.fun)
    out['w0waCDM'] = {
        'chi2': chi2_w0wa, 'dof': len(obs) - 4, 'om0': float(res_w0wa.x[0]),
        'w0': float(res_w0wa.x[1]), 'wa': float(res_w0wa.x[2]), 'hrd': float(res_w0wa.x[3]),
        'dchi2_lcdm': chi2_w0wa - chi2_lcdm
    }
    print(f"w0waCDM   (k=4): chi2 = {chi2_w0wa:7.3f} (dof={len(obs)-4:2d}) | Om0={res_w0wa.x[0]:.4f}, w0={res_w0wa.x[1]:.3f}, wa={res_w0wa.x[2]:.3f}, h*rd={res_w0wa.x[3]:.3f} | dchi2_LCDM={chi2_w0wa-chi2_lcdm:+.3f}")

    modes = ['H_dressed', 'H_bare', 'H_bare_lapse_13', 'H_bare_pure_buchert', 'null_cone_gamma_z_over_0', 'null_cone_gamma_0_over_z']
    if len(obs) == 13:
        modes.append('dDM_dz')

    out['TS_free'] = {}
    out['TS_fixed_0737'] = {}

    for mode in modes:
        res_ts = optimize.minimize(
            lambda p: chi2_from_pred(timescape_predictions(z_arr, qty_list, p[0], 65.3, p[1], dh_mode=mode)),
            x0=[0.737, 140.0],
            bounds=[(0.05, 0.98), (50.0, 300.0)],
            method='L-BFGS-B'
        )
        hrd_eff = (65.3 / 100.0) * float(res_ts.x[1])
        out['TS_free'][mode] = {
            'chi2': float(res_ts.fun), 'dof': len(obs) - 2,
            'fv0': float(res_ts.x[0]), 'hrs': hrd_eff,
            'dchi2_lcdm': float(res_ts.fun - chi2_lcdm),
            'dchi2_w0wa': float(res_ts.fun - chi2_w0wa),
        }
        print(f"TS free  [{mode:24s}]: chi2={res_ts.fun:7.3f} | fv0={res_ts.x[0]:.4f}, h*rs={hrd_eff:6.2f} | dchi2_LCDM={res_ts.fun-chi2_lcdm:+7.2f}, dchi2_w0wa={res_ts.fun-chi2_w0wa:+7.2f}")

        res_fix = optimize.minimize(
            lambda p: chi2_from_pred(timescape_predictions(z_arr, qty_list, 0.737, 65.3, p[0], dh_mode=mode)),
            x0=[140.0],
            bounds=[(50.0, 300.0)],
            method='L-BFGS-B'
        )
        hrd_fix = (65.3 / 100.0) * float(res_fix.x[0])
        pred_fix = timescape_predictions(z_arr, qty_list, 0.737, 65.3, res_fix.x[0], dh_mode=mode)
        pulls = [
            {'z': float(z), 'qty': q, 'obs': float(o), 'err': float(e), 'pred': float(p), 'pull_sigma': float((p - o) / e)}
            for z, q, o, p, e in zip(z_arr, qty_list, obs, pred_fix, err_diag)
        ]
        out['TS_fixed_0737'][mode] = {
            'chi2': float(res_fix.fun), 'dof': len(obs) - 1,
            'fv0': 0.737, 'hrs': hrd_fix,
            'dchi2_lcdm': float(res_fix.fun - chi2_lcdm),
            'dchi2_w0wa': float(res_fix.fun - chi2_w0wa),
            'pulls': pulls,
        }
        print(f"TS 0.737 [{mode:24s}]: chi2={res_fix.fun:7.3f} | fv0=0.7370, h*rs={hrd_fix:6.2f} | dchi2_LCDM={res_fix.fun-chi2_lcdm:+7.2f}, dchi2_w0wa={res_fix.fun-chi2_w0wa:+7.2f}")

    # 1-parameter Percolation-Morphon extension (eta_Q at f_v=0.53, sigma=0.065)
    res_m_free = optimize.minimize(
        lambda p: chi2_from_pred(timescape_predictions(z_arr, qty_list, p[0], 65.3, p[1], dh_mode='H_bare_morphon_perc', eta_Q=p[2])),
        x0=[0.737, 147.09, 0.05],
        bounds=[(0.50, 0.85), (100.0, 200.0), (-0.4, 0.4)],
        method='L-BFGS-B'
    )
    hrd_mf = (65.3 / 100.0) * float(res_m_free.x[1])
    pred_mf = timescape_predictions(z_arr, qty_list, res_m_free.x[0], 65.3, res_m_free.x[1], dh_mode='H_bare_morphon_perc', eta_Q=res_m_free.x[2])
    out['TS_free']['H_bare_morphon_perc'] = {
        'chi2': float(res_m_free.fun), 'dof': len(obs) - 3,
        'fv0': float(res_m_free.x[0]), 'hrs': hrd_mf, 'eta_Q': float(res_m_free.x[2]),
        'dchi2_lcdm': float(res_m_free.fun - chi2_lcdm), 'dchi2_w0wa': float(res_m_free.fun - chi2_w0wa),
        'pulls': [{'z': float(z), 'qty': q, 'obs': float(o), 'err': float(e), 'pred': float(p), 'pull_sigma': float((p - o) / e)} for z, q, o, p, e in zip(z_arr, qty_list, obs, pred_mf, err_diag)]
    }
    print(f"TS free  [H_bare_morphon_perc     ]: chi2={res_m_free.fun:7.3f} | fv0={res_m_free.x[0]:.4f}, h*rd={hrd_mf:6.2f}, eta_Q={res_m_free.x[2]:+.4f} | dchi2_LCDM={res_m_free.fun-chi2_lcdm:+7.2f}, dchi2_w0wa={res_m_free.fun-chi2_w0wa:+7.2f}")

    res_m_fix = optimize.minimize(
        lambda p: chi2_from_pred(timescape_predictions(z_arr, qty_list, 0.737, 65.3, p[0], dh_mode='H_bare_morphon_perc', eta_Q=p[1])),
        x0=[147.09, 0.05],
        bounds=[(100.0, 200.0), (-0.4, 0.4)],
        method='L-BFGS-B'
    )
    hrd_mfix = (65.3 / 100.0) * float(res_m_fix.x[0])
    pred_mfix = timescape_predictions(z_arr, qty_list, 0.737, 65.3, res_m_fix.x[0], dh_mode='H_bare_morphon_perc', eta_Q=res_m_fix.x[1])
    out['TS_fixed_0737']['H_bare_morphon_perc'] = {
        'chi2': float(res_m_fix.fun), 'dof': len(obs) - 2,
        'fv0': 0.737, 'hrs': hrd_mfix, 'eta_Q': float(res_m_fix.x[1]),
        'dchi2_lcdm': float(res_m_fix.fun - chi2_lcdm), 'dchi2_w0wa': float(res_m_fix.fun - chi2_w0wa),
        'pulls': [{'z': float(z), 'qty': q, 'obs': float(o), 'err': float(e), 'pred': float(p), 'pull_sigma': float((p - o) / e)} for z, q, o, p, e in zip(z_arr, qty_list, obs, pred_mfix, err_diag)]
    }
    print(f"TS 0.737 [H_bare_morphon_perc     ]: chi2={res_m_fix.fun:7.3f} | fv0=0.7370, h*rd={hrd_mfix:6.2f}, eta_Q={res_m_fix.x[1]:+.4f} | dchi2_LCDM={res_m_fix.fun-chi2_lcdm:+7.2f}, dchi2_w0wa={res_m_fix.fun-chi2_w0wa:+7.2f}")

    return out


def main():
    z_arr, obs, qty_list, cov = load_desi_dr2()
    results = {}
    results['part_a_anisotropic_13pt_fullcov'] = run_suite(z_arr, obs, qty_list, cov, "Part A: DESI DR2 13-Point Anisotropic BAO (Full Covariance)")

    # Part B: 6-bin radial-only (DH_over_rs)
    idx_rad = [i for i, q in enumerate(qty_list) if q == 'DH_over_rs']
    z_rad = z_arr[idx_rad]
    obs_rad = obs[idx_rad]
    qty_rad = [qty_list[i] for i in idx_rad]
    cov_rad = cov[np.ix_(idx_rad, idx_rad)]
    results['part_b_radial_6pt_fullcov'] = run_suite(z_rad, obs_rad, qty_rad, cov_rad, "Part B: DESI DR2 6-Bin Radial-Only BAO (6x6 Cov)")

    # Check Ly-alpha F_AP(2.33) for dDM_dz trap vs H_dressed vs H_bare_lapse_13 at fv0=0.737
    pred_hd = timescape_predictions(z_arr, qty_list, 0.737, 65.3, 132.49, dh_mode='H_dressed')
    pred_hb_lapse = timescape_predictions(z_arr, qty_list, 0.737, 65.3, 147.09, dh_mode='H_bare_lapse_13')
    pred_dmdz = timescape_predictions(z_arr, qty_list, 0.737, 65.3, 132.49, dh_mode='dDM_dz')
    fap_hd = float(pred_hd[-1] / pred_hd[-2])
    fap_hb_lapse = float(pred_hb_lapse[-1] / pred_hb_lapse[-2])
    fap_dmdz = float(pred_dmdz[-1] / pred_dmdz[-2])
    fap_obs = float(obs[-1] / obs[-2])
    results['lya_fap_check'] = {
        'obs': fap_obs,
        'TS_H_dressed': fap_hd,
        'TS_H_bare_lapse_13': fap_hb_lapse,
        'TS_dDM_dz_trap': fap_dmdz,
    }
    print(f"\nLy-alpha F_AP(2.33): obs={fap_obs:.3f} | TS(H_dressed)={fap_hd:.3f} | TS(H_bare_lapse_13)={fap_hb_lapse:.3f} | TS(dDM_dz trap)={fap_dmdz:.3f}")

    os.makedirs('results', exist_ok=True)
    with open('results/task1_desi_dr2.json', 'w') as f:
        json.dump(results, f, indent=2)
    print("\nSaved results/task1_desi_dr2.json.")


if __name__ == '__main__':
    main()
