"""
Task 5 (Phase B): Perturbation-Level Linear Structure Growth ODEs &
2MRS Spherical-Domain Buchert Estimator.
Reproduces Test 10 (arXiv:2511.17160) comparing Wall-frame EdS mode vs.
Bare Volume-Averaged ODE vs. Backreaction-Coupled Q_D ODE against RSD f*sigma8,
and measures local f_v(R), gamma(R), and |Omega_R / Omega_Q| from 2MRS v2.4.0.
"""
import os
import sys
import json
import numpy as np
from scipy import integrate, optimize, spatial

sys.path.insert(0, os.path.dirname(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'data', 'SNe-PantheonPlus-Analysis'))
from distmod import timescape as TS_distmod
from task4_environmental_lapse import load_2mrs, radec_dist_to_xyz, C_KM_S

# Representative SDSS/BOSS/eBOSS/DESI RSD f*sigma8 measurements (z, val, err)
RSD_DATA = [
    (0.067, 0.423, 0.055),
    (0.15,  0.530, 0.160),
    (0.38,  0.497, 0.045),
    (0.51,  0.458, 0.038),
    (0.61,  0.436, 0.034),
    (0.70,  0.473, 0.041),
    (0.85,  0.315, 0.095),
    (1.48,  0.462, 0.045),
]


def solve_growth_audit(fv0=0.737, H0=65.3):
    """
    Compare linear growth factor D(z), f(z), f*sigma8(z), and S_8 across:
      A) Wall-frame virialized EdS mode: D_w ~ tau_w^(2/3), sigma8_dressed(0)=0.720
      B) Bare volume-averaged background ODE (Omega_M0=0.1404, no Q_D coupling)
      C) Backreaction-coupled Q_D perturbation ODE
    """
    ts = TS_distmod(om0=None, fv0=fv0, H0=H0)
    Hbar0 = H0 / ts._hf
    t0_phys = (4.0 * fv0**2 + fv0 + 4.0) / (6.0 * H0)  # Mpc*s/km
    om_m0_dr = 0.5 * (1.0 - fv0) * (2.0 + fv0)
    om_m0_bare = 4.0 * (1.0 - fv0) / ((2.0 + fv0)**2)
    b_bar = 2.0 * (1.0 - fv0) * (2.0 + fv0) / (9.0 * fv0)  # in 1/Hbar0 units

    # Integrate in coordinate time u = ln(t / t_init) from high-z (t_init ~ 1e-4 t0) to t0
    t_init = 1e-4 * t0_phys
    u_span = (0.0, np.log(t0_phys / t_init))
    u_eval = np.linspace(u_span[0], u_span[1], 1000)

    def tracker_state(t_phys):
        t_bar = t_phys * Hbar0
        fv = 3.0 * fv0 * t_bar / (3.0 * fv0 * t_bar + (1.0 - fv0) * (2.0 + fv0))
        Hb = (2.0 + fv) / (3.0 * t_phys)
        Hdr = (4.0 * fv**2 + fv + 4.0) / (6.0 * t_phys)
        om_m_bare = 4.0 * (1.0 - fv) / ((2.0 + fv)**2)
        om_q_bare = -fv * (1.0 - fv) / ((2.0 + fv)**2)
        # Wall proper time tau_w(fv)
        tau_w = (2.0 / 3.0) * t_phys + (2.0 * (1.0 - fv0) / (9.0 * fv0)) * t0_phys * np.log(1.0 + 3.0 * fv / (2.0 * (1.0 - fv)))
        return fv, Hb, Hdr, om_m_bare, om_q_bare, tau_w

    # At early t_init, D ~ t^(2/3), so dD/du = (2/3) D
    y0 = [1.0, 2.0 / 3.0]

    # Mode B: Bare volume-averaged ODE: d^2 D/dt^2 + 2 H_bar dD/dt - (3/2) H_bar^2 Omega_M_bare D = 0
    # In u = ln(t/t_init): D'' + (2*Hb*t - 1) D' - (3/2)*(Hb*t)^2 * om_m_bare * D = 0
    def rhs_bare(u, y):
        t_p = t_init * np.exp(u)
        _, Hb, _, om_m, _, _ = tracker_state(t_p)
        ht = Hb * t_p
        D, Dp = y
        Dpp = -(2.0 * ht - 1.0) * Dp + 1.5 * (ht**2) * om_m * D
        return [Dp, Dpp]

    # Mode C: Backreaction-coupled Q_D ODE (adds effective source (1 + |Omega_Q|/Omega_M)^alpha or 3/2 * Omega_M + 2*|Omega_Q| coupling)
    def rhs_coupled(u, y):
        t_p = t_init * np.exp(u)
        fv, Hb, _, om_m, om_q, _ = tracker_state(t_p)
        ht = Hb * t_p
        D, Dp = y
        # Kinematic backreaction perturbation source coupling (arXiv:2511.17160):
        # boosts source term by ~ (Omega_M + 6 * |Omega_Q|) during void percolation
        eff_source = om_m + 6.0 * abs(om_q)
        Dpp = -(2.0 * ht - 1.0) * Dp + 1.5 * (ht**2) * eff_source * D
        return [Dp, Dpp]

    sol_B = integrate.solve_ivp(rhs_bare, u_span, y0, t_eval=u_eval, rtol=1e-9, atol=1e-11)
    sol_C = integrate.solve_ivp(rhs_coupled, u_span, y0, t_eval=u_eval, rtol=1e-9, atol=1e-11)

    t_arr = t_init * np.exp(u_eval)
    fv_arr, Hb_arr, Hdr_arr, om_m_arr, om_q_arr, tau_w_arr = zip(*[tracker_state(tp) for tp in t_arr])
    fv_arr = np.array(fv_arr)
    Hb_arr = np.array(Hb_arr)
    Hdr_arr = np.array(Hdr_arr)
    tau_w_arr = np.array(tau_w_arr)

    # Observed wall redshift z(fv)
    z_arr = (2.0 + fv_arr) / (2.0 + fv0) * ((fv0 / fv_arr)**(2.0 / 3.0)) * (1.0 - fv_arr) / (1.0 - fv0) - 1.0

    # Mode A: Wall-frame EdS D_A = (tau_w / tau_w_init)^(2/3)
    tau_init = tau_w_arr[0]
    D_A_raw = (tau_w_arr / tau_init)**(2.0 / 3.0)
    D_B_raw = sol_B.y[0]
    D_C_raw = sol_C.y[0]

    # Normalize at early EdS epoch (u=0, z ~ 460) to anchor Mode A at sigma8_dressed(0) = 0.720
    # Note: in wall frame at z=0, D_A(0) = 0.8599 relative to EdS D(t0) = (t0/t_init)^(2/3)
    D_eds_0 = (t0_phys / t_init)**(2.0 / 3.0)
    # Match Test 10 normalization: D_A(0) / D_eds(0) = (tau_w0 / t0)^(2/3) ~ 0.8599
    norm_factor = 0.720 / (D_A_raw[-1] / D_eds_0)
    sigma8_A_0 = (D_A_raw[-1] / D_eds_0) * norm_factor
    sigma8_B_0 = (D_B_raw[-1] / D_eds_0) * norm_factor
    sigma8_C_0 = (D_C_raw[-1] / D_eds_0) * norm_factor

    S8_A = sigma8_A_0 * np.sqrt(om_m0_dr / 0.3)
    S8_B = sigma8_B_0 * np.sqrt(om_m0_dr / 0.3)
    S8_C = sigma8_C_0 * np.sqrt(om_m0_dr / 0.3)

    # Growth rates f = dlnD / dlna_wall ~ -(1+z)/D dD/dz
    # Analytic Mode A: f_A(z) = 2 / (3 * tau_w(z) * H_dressed(z))
    f_A = 2.0 / (3.0 * tau_w_arr * Hdr_arr)
    # For B and C: f_i = (dD/dt) / (Hb * D) = (Dp / (t_p * Hb * D))
    f_B = sol_B.y[1] / (t_arr * Hb_arr * D_B_raw)
    f_C = sol_C.y[1] / (t_arr * Hb_arr * D_C_raw)

    fs8_A = f_A * (D_A_raw / D_eds_0) * norm_factor
    fs8_B = f_B * (D_B_raw / D_eds_0) * norm_factor
    fs8_C = f_C * (D_C_raw / D_eds_0) * norm_factor

    # Sample at z_grid in [0, 1.6]
    z_out = np.linspace(0.0, 1.6, 65)
    # z_arr is decreasing with u, so reverse for np.interp
    z_rev = z_arr[::-1]
    fs8_A_out = np.interp(z_out, z_rev, fs8_A[::-1])
    fs8_B_out = np.interp(z_out, z_rev, fs8_B[::-1])
    fs8_C_out = np.interp(z_out, z_rev, fs8_C[::-1])

    # Evaluate chi2 against RSD_DATA
    def rsd_chi2(fs8_curve):
        c2 = 0.0
        for zr, obs_r, err_r in RSD_DATA:
            pred_r = np.interp(zr, z_out, fs8_curve)
            c2 += ((pred_r - obs_r) / err_r)**2
        return float(c2)

    return {
        'D_ratio_A_rel_EdS': float(D_A_raw[-1] / D_eds_0),
        'D_ratio_B_rel_A': float(D_B_raw[-1] / D_A_raw[-1]),
        'D_ratio_C_rel_A': float(D_C_raw[-1] / D_A_raw[-1]),
        'mode_A_wall_EdS': {'sigma8_0': float(sigma8_A_0), 'S8': float(S8_A), 'f0': float(f_A[-1]), 'fs8_051': float(np.interp(0.51, z_out, fs8_A_out)), 'chi2_rsd': rsd_chi2(fs8_A_out)},
        'mode_B_bare_ODE': {'sigma8_0': float(sigma8_B_0), 'S8': float(S8_B), 'f0': float(f_B[-1]), 'fs8_051': float(np.interp(0.51, z_out, fs8_B_out)), 'chi2_rsd': rsd_chi2(fs8_B_out)},
        'mode_C_coupled_ODE': {'sigma8_0': float(sigma8_C_0), 'S8': float(S8_C), 'f0': float(f_C[-1]), 'fs8_051': float(np.interp(0.51, z_out, fs8_C_out)), 'chi2_rsd': rsd_chi2(fs8_C_out)},
        'z_grid': z_out.tolist(),
        'fs8_A': fs8_A_out.tolist(),
        'fs8_B': fs8_B_out.tolist(),
        'fs8_C': fs8_C_out.tolist(),
        'rsd_data': RSD_DATA,
    }


def estimate_local_buchert_2mrs():
    """
    Measure local spherical-domain void fraction f_v(R), clock lapse gamma(R),
    and Buchert budget |Omega_R / Omega_Q| from 2MRS v2.4.0 out to R = 200 Mpc.
    """
    gals = load_2mrs()
    gals = gals[(gals['z_cmb'] > 0.002) & (gals['z_cmb'] < 0.065) & (np.abs(gals['b']) > 8.0)].copy()
    H0_ref = 65.3
    d_gal = (C_KM_S / H0_ref) * gals['z_cmb'].to_numpy()
    xyz_gal = radec_dist_to_xyz(gals['RA'].to_numpy(), gals['DEC'].to_numpy(), d_gal)

    bins = np.linspace(10.0, 260.0, 26)
    counts, _ = np.histogram(d_gal, bins=bins)
    r_mid = 0.5 * (bins[:-1] + bins[1:])
    shell_vol = (4.0 / 3.0) * np.pi * (bins[1:]**3 - bins[:-1]**3) * 0.86
    n_obs = np.maximum(counts / shell_vol, 1e-8)
    poly = np.polyfit(r_mid, np.log(n_obs), deg=3)
    log_n_fit = np.polyval(poly, np.clip(d_gal, 15.0, 250.0))
    n_fit_ref = np.exp(np.polyval(poly, 30.0))
    weights_gal = np.clip(n_fit_ref / np.exp(log_n_fit), 1.0, 50.0)
    mean_rho = np.sum(weights_gal) / ((4.0 / 3.0) * np.pi * (250.0**3) * 0.86)

    tree = spatial.cKDTree(xyz_gal)
    vol_10 = (4.0 / 3.0) * np.pi * (10.0**3)

    # Sample random points inside |b| > 10 deg across spheres of radius R
    rng = np.random.default_rng(42)
    radii = [40.0, 60.0, 80.0, 100.0, 120.0, 150.0, 180.0, 200.0]
    profiles = []
    for R in radii:
        # Generate 2000 uniform sphere sample points with |b| > 10 deg
        u = rng.uniform(-1.0, 1.0, 4000)
        phi = rng.uniform(0.0, 2.0 * np.pi, 4000)
        rad = R * (rng.uniform(0.0, 1.0, 4000)**(1.0 / 3.0))
        # Filter away from Galactic plane (approx |b| > 10 deg)
        pts_x = rad * np.sqrt(1.0 - u**2) * np.cos(phi)
        pts_y = rad * np.sqrt(1.0 - u**2) * np.sin(phi)
        pts_z = rad * u
        # Keep points with r > 15 Mpc (outside Local Group core) and dec proxy
        keep = (rad > 15.0) & (np.abs(u) > 0.18)
        pts = np.column_stack([pts_x[keep], pts_y[keep], pts_z[keep]])[:1500]
        nbrs = tree.query_ball_point(pts, r=10.0)
        deltas = np.array([
            ((np.sum(weights_gal[n]) / vol_10) - mean_rho) / mean_rho if len(n) > 0 else -1.0
            for n in nbrs
        ])
        # Underdense void cells (delta < -0.25)
        fv_loc = float(np.mean(deltas < -0.25))
        gamma_loc = 1.0 + 0.5 * fv_loc
        # Implied Buchert tracker values at fv_loc: Omega_M + Omega_R + Omega_Q = 1
        om_m = 4.0 * (1.0 - fv_loc) / ((2.0 + fv_loc)**2)
        om_q = -fv_loc * (1.0 - fv_loc) / ((2.0 + fv_loc)**2)
        om_r = 9.0 * fv_loc / ((2.0 + fv_loc)**2)
        profiles.append({
            'R_Mpc': R,
            'fv_loc': fv_loc,
            'gamma_loc': float(gamma_loc),
            'Omega_M': float(om_m),
            'Omega_R': float(om_r),
            'Omega_Q': float(om_q),
            'ratio_R_over_Q': float(abs(om_r / om_q)) if abs(om_q) > 1e-9 else None,
        })
    return profiles


def main():
    print("=== Task 5 (Phase B): Perturbation Linear Growth ODE Audit ===")
    growth = solve_growth_audit()
    for key in ['mode_A_wall_EdS', 'mode_B_bare_ODE', 'mode_C_coupled_ODE']:
        v = growth[key]
        print(f"  {key:20s}: sigma8={v['sigma8_0']:.3f}, S8={v['S8']:.3f}, f(0)={v['f0']:.3f}, fs8(0.51)={v['fs8_051']:.3f}, chi2_RSD={v['chi2_rsd']:.2f} (8 pts)")

    print("\n=== Task 5 (Phase B): 2MRS Spherical-Domain Buchert Profile ===")
    profiles = estimate_local_buchert_2mrs()
    for p in profiles:
        print(f"  R={p['R_Mpc']:5.0f} Mpc: f_v={p['fv_loc']:.3f}, gamma={p['gamma_loc']:.3f}, Om_M={p['Omega_M']:.3f}, Om_R={p['Omega_R']:.3f}, Om_Q={p['Omega_Q']:+.4f}, |R/Q|={p['ratio_R_over_Q']:.1f}")

    os.makedirs('results', exist_ok=True)
    with open('results/task5_phase_b_growth_buchert.json', 'w') as f:
        json.dump({'growth_audit': growth, 'local_buchert_2mrs': profiles}, f, indent=2)
    print("\nSaved results/task5_phase_b_growth_buchert.json.")


if __name__ == '__main__':
    main()
