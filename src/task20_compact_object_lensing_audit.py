"""
Task 20: Kill-Switch #2 Quantitative Audit — SN Ia Compact-Object Lensing
Skewness (DES-SN5YR Dovekie & Pantheon+ P+1690), Remnant Mass-Density Census,
Finite-Source Threshold, and Unvirialized IGM X-Ray Accretion Bounds.

Tests whether locking Omega_BH0 ~ 0.69 in discrete cosmologically coupled
compact objects (PS-VD-CCBH) produces observable gravitational-lensing
magnification skewness across high-z Type Ia supernovae, calibrated directly
against PBH dark matter (f_PBH in [0, 1]; cf. Zumalacarregui & Seljak 2018).
"""
import json
import os
import sys
import time
import numpy as np
import pandas as pd
from scipy import integrate, optimize, stats

sys.path.insert(0, os.path.dirname(__file__))
from task1_desi_dr2 import C_KM_S
from task9_beyond_lcdm_challengers import _U_GRID, _Z_GRID
from task12_gr_virial_ccbh_astrophysics import solve_ps_vd_ccbh

# Physical constants (CGS)
G_CGS = 6.67430e-8
C_CGS = 2.99792458e10
M_SUN_G = 1.98847e33
MPC_CM = 3.085677581491367e24
M_PROTON_G = 1.67262192e-24
SEC_PER_YR = 365.25 * 86400.0


# ==============================================================================
# PART 20A: Exact Compact-Object Lensing Optical Depth tau_Ein(z_s)
# ==============================================================================
def compute_optical_depth_curve(z_eval, E_fn, Om_co_phys_fn):
    """
    Exact flat-universe Einstein-ring point-mass optical depth:
      tau_Ein(z_s) = (3/2) * int_0^{z_s} [Om_co_phys(z) / ((1+z)^2 E(z))]
                                           * [chi(z)*(chi(z_s)-chi(z))/chi(z_s)] dz
    with chi(z) dimensionless in units of c/H0.
    """
    z_dense = np.linspace(0.0, max(2.5, float(np.max(z_eval)) + 0.05), 800)
    E_d = E_fn(z_dense)
    chi_d = integrate.cumulative_trapezoid(1.0 / E_d, z_dense, initial=0.0)
    Om_d = Om_co_phys_fn(z_dense)
    kernel_pref = 1.5 * Om_d / (((1.0 + z_dense) ** 2) * E_d)

    tau_out = np.zeros_like(z_eval, dtype=float)
    for i, zs in enumerate(z_eval):
        if zs <= 0.0:
            continue
        m = z_dense <= zs
        zp = z_dense[m]
        cp = chi_d[m]
        kp = kernel_pref[m]
        chi_s = float(np.interp(zs, z_dense, chi_d))
        if chi_s <= 0.0:
            continue
        integrand = kp * cp * (chi_s - cp) / chi_s
        tau_out[i] = float(integrate.trapezoid(integrand, zp))
    return tau_out


# ==============================================================================
# PART 20B: Flux-Conserving Multi-Lens Magnification PDF P(Delta m; tau)
# ==============================================================================
def build_lensing_pdf_table(tau_grid, u_max=20.0, n_rays=250_000, seed=42):
    """
    Generate exact photon-flux-conserving magnification PDFs P(Delta m; tau)
    for discrete point-mass lenses via Poisson Monte Carlo.
      - Mean lens count inside u < u_max: <N> = tau * u_max^2.
      - Point-mass excess magnification: dmu(u) = (u^2+2)/(u*sqrt(u^2+4)) - 1.
      - Exact analytic empty-beam deficit:
          int_0^{u_max} 2u (mu(u)-1) du = u_max*sqrt(u_max^2+4) - u_max^2.
        Setting mu_empty = 1 - tau * (u_max*sqrt(u_max^2+4) - u_max^2) guarantees
        <mu_tot> = 1.0000 identically without arbitrary tail truncation.
    """
    rng = np.random.default_rng(seed)
    mean_dmu_per_tau = u_max * np.sqrt(u_max ** 2 + 4.0) - u_max ** 2

    # Fine non-uniform Delta m bin edges: dense near [-0.15, +0.40] empty-beam spike,
    # logarithmic/wide tail for strong magnification events down to -3.6 mag.
    edges = np.concatenate([
        np.linspace(-3.60, -0.50, 32)[:-1],
        np.linspace(-0.50, -0.10, 33)[:-1],
        np.linspace(-0.10, +0.42, 105),
    ])
    centers = 0.5 * (edges[:-1] + edges[1:])

    probs = np.zeros((len(tau_grid), len(centers)), dtype=float)
    stats_list = []

    for idx, tau in enumerate(tau_grid):
        if tau <= 0.0:
            # Delta function at center nearest 0
            k0 = int(np.argmin(np.abs(centers)))
            probs[idx, k0] = 1.0
            stats_list.append({
                "tau": 0.0, "mean_mu": 1.0, "median_dm": 0.0, "skew_dm": 0.0,
                "p_bright_gt_0p3mag": 0.0, "clipped_frac": 0.0,
            })
            continue

        mu_empty = 1.0 - tau * mean_dmu_per_tau
        lam = tau * (u_max ** 2)
        N_lenses = rng.poisson(lam, size=n_rays)
        mu_tot = np.full(n_rays, mu_empty, dtype=float)

        # Sample total lens draws across rays in vectorized form
        total_N = int(np.sum(N_lenses))
        if total_N > 0:
            r_unif = rng.random(total_N)
            u_vals = u_max * np.sqrt(r_unif)
            dmu_vals = (u_vals ** 2 + 2.0) / (u_vals * np.sqrt(u_vals ** 2 + 4.0)) - 1.0
            ray_ids = np.repeat(np.arange(n_rays), N_lenses)
            np.add.at(mu_tot, ray_ids, dmu_vals)

        clipped = int(np.sum(mu_tot <= 0.05))
        mu_safe = np.maximum(mu_tot, 0.05)
        dm = -2.5 * np.log10(mu_safe)
        dm_clipped = np.clip(dm, edges[0] + 1e-6, edges[-1] - 1e-6)
        hist, _ = np.histogram(dm_clipped, bins=edges)
        probs[idx] = hist / float(n_rays)

        stats_list.append({
            "tau": float(tau),
            "mean_mu": float(np.mean(mu_tot)),
            "mean_dm": float(np.mean(dm)),
            "median_dm": float(np.median(dm)),
            "std_dm": float(np.std(dm)),
            "skew_dm": float(stats.skew(dm)),
            "p_bright_gt_0p3mag": float(np.mean(dm < -0.3)),
            "clipped_frac": float(clipped / n_rays),
        })

    return centers, probs, stats_list


# ==============================================================================
# PART 20C: Direct Non-Gaussian Lensing Likelihood on DES-SN5YR & Pantheon+
# ==============================================================================
def load_des_dovekie_for_lensing(z_min=0.025, probia_min=0.99):
    path = "data/des_sn5yr/repo/4_DISTANCES_COVMAT/DES-Dovekie_HD.csv"
    zhd, zhel, mu, muerr = [], [], [], []
    with open(path) as f:
        for line in f:
            if line.startswith("SN:"):
                p = line.split()
                zh = float(p[3])
                prob = float(p[9])
                if zh >= z_min and prob >= probia_min:
                    zhd.append(zh)
                    zhel.append(float(p[4]))
                    mu.append(float(p[5]))
                    muerr.append(float(p[6]))
    return np.array(zhd), np.array(zhel), np.array(mu), np.array(muerr)


def load_pantheon_for_lensing(z_min=0.055, alpha=0.1187, beta=2.441, MB=-19.386):
    df = pd.read_csv("data/zenodo_12729746/full_input.csv")
    if "Unnamed: 0" in df.columns:
        df = df.drop(columns=["Unnamed: 0"])
    zcmb = df["zCMB"].to_numpy()
    zhel = df["zHEL"].to_numpy()
    mB = df["mB"].to_numpy()
    x1 = df["x1"].to_numpy()
    c = df["c"].to_numpy()

    COVd = np.load("data/zenodo_12729746/PP_1690_COVd.npy")
    # Per-SN variance along SALT2 standardization vector v = [1, alpha, -beta]
    v = np.array([1.0, alpha, -beta])
    idx_base = 3 * np.arange(len(df))
    sig2 = np.empty(len(df))
    for i in range(len(df)):
        b = idx_base[i]
        C_sub = COVd[b:b + 3, b:b + 3]
        sig2[i] = float(v @ C_sub @ v)

    mask = zcmb >= z_min
    mu_obs = mB[mask] + alpha * x1[mask] - beta * c[mask] - MB
    return zcmb[mask], zhel[mask], mu_obs, np.sqrt(np.maximum(sig2[mask], 1e-6))


def fit_lensing_fraction(res, sig_stat, tau_base, tau_grid, dm_centers, pdf_probs, alphas):
    """
    At each compact-object fraction alpha in `alphas`, linearly blend the precomputed
    lensing PDF to tau_i = alpha * tau_base_i, then profile jointly over free
    zero-point shift Delta M and Gaussian intrinsic scatter sigma_int.
    Returns exact min (-2 ln L) and delta_chi2 vs alpha=0.
    """
    dm_row = dm_centers[None, :]  # (1, M)
    r_col = res[:, None]          # (N, 1)
    s2_stat_col = (sig_stat ** 2)[:, None]

    def eval_alpha(alpha):
        tau_i = np.clip(alpha * tau_base, 0.0, tau_grid[-1] - 1e-9)
        if alpha <= 0.0:
            def nll0(p):
                dM, lsig = p
                if not (-0.5 < dM < 0.5 and -4.0 < lsig < -0.3):
                    return 1e12
                s2 = s2_stat_col + np.exp(2.0 * lsig)
                ll = -0.5 * (np.log(2.0 * np.pi * s2) + ((r_col - dM) ** 2) / s2)
                return -float(np.sum(ll))
            opt = optimize.minimize(nll0, [0.0, np.log(0.11)], method="Nelder-Mead",
                                    options={"xatol": 1e-5, "fatol": 1e-5})
            return 2.0 * float(opt.fun), float(opt.x[0]), float(np.exp(opt.x[1]))

        idx = np.searchsorted(tau_grid, tau_i, side="right") - 1
        idx = np.clip(idx, 0, len(tau_grid) - 2)
        w = (tau_i - tau_grid[idx]) / (tau_grid[idx + 1] - tau_grid[idx])
        W_mat = ((1.0 - w)[:, None]) * pdf_probs[idx] + (w[:, None]) * pdf_probs[idx + 1]  # (N, M)

        def nll(p):
            dM, lsig = p
            if not (-0.5 < dM < 0.5 and -4.0 < lsig < -0.3):
                return 1e12
            s2 = s2_stat_col + np.exp(2.0 * lsig)
            diff = r_col - dM - dm_row
            # Log-sum-exp over Delta m grid weighted by W_mat
            log_g = -0.5 * np.log(2.0 * np.pi * s2) - 0.5 * (diff ** 2) / s2
            # Safe where W_mat > 0
            m_pos = W_mat > 0
            log_w = np.where(m_pos, np.log(np.maximum(W_mat, 1e-300)), -1e9)
            tot = log_g + log_w
            mx = np.max(tot, axis=1, keepdims=True)
            ll_i = mx[:, 0] + np.log(np.sum(np.exp(tot - mx), axis=1))
            return -float(np.sum(ll_i))

        opt = optimize.minimize(nll, [0.0, np.log(0.11)], method="Nelder-Mead",
                                options={"xatol": 1e-5, "fatol": 1e-5})
        return 2.0 * float(opt.fun), float(opt.x[0]), float(np.exp(opt.x[1]))

    scan = []
    chi2_0 = None
    for a in alphas:
        c2, dM_bf, sint_bf = eval_alpha(float(a))
        if chi2_0 is None:
            chi2_0 = c2
        scan.append({
            "alpha": float(a),
            "chi2": float(c2),
            "delta_chi2": float(c2 - chi2_0),
            "delta_M": dM_bf,
            "sigma_int": sint_bf,
        })

    # Convert exp(-0.5 * delta_chi2) profile on [0, 1] into Bayesian/profile 95% upper bound
    a_arr = np.array([s["alpha"] for s in scan])
    dc_arr = np.array([s["delta_chi2"] for s in scan])
    dc_min = float(np.min(dc_arr))
    like = np.exp(-0.5 * (dc_arr - dc_min))
    a_fine = np.linspace(0.0, 1.0, 501)
    l_fine = np.interp(a_fine, a_arr, like)
    cdf = integrate.cumulative_trapezoid(l_fine, a_fine, initial=0.0)
    cdf /= cdf[-1]
    ul95 = float(np.interp(0.95, cdf, a_fine))
    return {"scan": scan, "delta_chi2_at_1": float(dc_arr[-1]), "ul95_profile": ul95}


def main():
    t0 = time.time()
    with open("results/task16_union3_and_full_camb_joint.json") as f:
        t16 = json.load(f)["full_camb_joint_6probe"]

    # 1. Build background models & exact optical depths (Part 20A)
    print("=== [Part 20A] Compact-Object Lensing Optical Depth tau_Ein(z_s) ===")
    z_check = np.array([0.3, 0.5, 0.7, 1.0, 1.5, 2.0])

    # Flat LCDM (PBH reference)
    om_l, H0_l = t16["Flat_LCDM"]["params"][0], t16["Flat_LCDM"]["params"][1]
    or_l = 4.1834e-5 / ((H0_l / 100.0) ** 2)
    E_lcdm = lambda z: np.sqrt(om_l * (1.0 + z) ** 3 + or_l * (1.0 + z) ** 4 + (1.0 - om_l - or_l))
    tau_pbh100_fn_z = compute_optical_depth_curve

    tau_pbh_chk = compute_optical_depth_curve(z_check, E_lcdm, lambda z: om_l * (1.0 + z) ** 3)

    models_bg = {}
    for mname, zp in [("PS_VD_CCBH_MD14", 1.86), ("PS_VD_CCBH_hiZ", 3.50)]:
        om_m, s0, H0, *_ = t16[mname]["params"]
        bg = solve_ps_vd_ccbh(om_m, H0, s0, z_peak=zp, n_iter=5)
        E_fn = lambda z, b=bg: np.interp(np.log1p(z), _U_GRID, b["E"])
        Om_bh_fn = lambda z, b=bg: np.interp(np.log1p(z), _U_GRID, b["Om_bh_z"])
        tau_chk = compute_optical_depth_curve(z_check, E_fn, Om_bh_fn)
        models_bg[mname] = {
            "om_m_early": float(om_m), "sigma_0": float(s0), "H0": float(H0),
            "bg": bg, "E_fn": E_fn, "Om_bh_fn": Om_bh_fn, "tau_check": tau_chk,
        }
        eq_z1 = float(tau_chk[3] / tau_pbh_chk[3])
        print(f"  [{mname:16s}] tau_Ein(z=0.5, 1.0, 1.5, 2.0) = "
              f"{tau_chk[1]:.4f}, {tau_chk[3]:.4f}, {tau_chk[4]:.4f}, {tau_chk[5]:.4f} "
              f"(f_PBH_eq at z=1 = {eq_z1:.2f})")
    print(f"  [PBH_DM f_PBH=1.0 ] tau_Ein(z=0.5, 1.0, 1.5, 2.0) = "
          f"{tau_pbh_chk[1]:.4f}, {tau_pbh_chk[3]:.4f}, {tau_pbh_chk[4]:.4f}, {tau_pbh_chk[5]:.4f}")

    # 2. Monte-Carlo Flux-Conserving Lensing PDF Table (Part 20B)
    print("\n=== [Part 20B] Monte-Carlo Multi-Lens Magnification PDFs (250k rays / tau) ===")
    tau_grid = np.array([0.0, 0.0005, 0.001, 0.002, 0.004, 0.008, 0.014, 0.024, 0.040, 0.065, 0.100, 0.145])
    dm_centers, pdf_probs, pdf_stats = build_lensing_pdf_table(tau_grid, u_max=20.0, n_rays=250_000)
    for st in pdf_stats[::2]:
        print(f"  tau={st['tau']:6.4f} | <mu>={st['mean_mu']:.4f} | med_dm={st['median_dm']:+.4f} mag | "
              f"skew={st['skew_dm']:6.2f} | P(<-0.3mag)={st['p_bright_gt_0p3mag']*100:5.2f}% | clipped={st['clipped_frac']:.1e}")

    # 3. Direct Supernova Skewness Likelihood (Part 20C)
    print("\n=== [Part 20C] Real SN Ia Compact-Object Skewness Audit (DES-SN5YR Dovekie & Pantheon+ P+1690) ===")
    zhd_des, zhel_des, mu_des, err_des = load_des_dovekie_for_lensing()
    zcmb_pp, zhel_pp, mu_pp, err_pp = load_pantheon_for_lensing()

    def get_mu_pred(z_obs, z_hel, H0, E_fn):
        z_g = np.linspace(0.0, float(np.max(z_obs)) + 0.02, 1000)
        chi_g = integrate.cumulative_trapezoid(1.0 / E_fn(z_g), z_g, initial=0.0)
        chi = np.interp(z_obs, z_g, chi_g)
        dL = (1.0 + z_hel) * (C_KM_S / H0) * chi
        return 5.0 * np.log10(dL) + 25.0

    alphas = [0.0, 0.1, 0.2, 0.35, 0.5, 0.7, 0.85, 1.0]
    part20c = {}

    # Helper to evaluate PBH_DM, PS_VD_CCBH_MD14, PS_VD_CCBH_hiZ across trimmed & untrimmed cuts
    eval_specs = [
        ("PBH_DM_f1", H0_l, E_lcdm, lambda z: om_l * (1.0 + z) ** 3),
        ("PS_VD_CCBH_MD14", models_bg["PS_VD_CCBH_MD14"]["H0"],
         models_bg["PS_VD_CCBH_MD14"]["E_fn"], models_bg["PS_VD_CCBH_MD14"]["Om_bh_fn"]),
        ("PS_VD_CCBH_hiZ", models_bg["PS_VD_CCBH_hiZ"]["H0"],
         models_bg["PS_VD_CCBH_hiZ"]["E_fn"], models_bg["PS_VD_CCBH_hiZ"]["Om_bh_fn"]),
    ]

    for label, H0_m, E_m, Om_co_m in eval_specs:
        r_des_raw = mu_des - get_mu_pred(zhd_des, zhel_des, H0_m, E_m)
        r_des_raw -= np.median(r_des_raw)
        tau_des_raw = compute_optical_depth_curve(zhd_des, E_m, Om_co_m)

        r_pp_raw = mu_pp - get_mu_pred(zcmb_pp, zhel_pp, H0_m, E_m)
        r_pp_raw -= np.median(r_pp_raw)
        tau_pp_raw = compute_optical_depth_curve(zcmb_pp, E_m, Om_co_m)

        res_dict = {}
        for trim_name, max_r in [("trimmed_0p8mag", 0.8), ("untrimmed", 99.0)]:
            m_des = np.abs(r_des_raw) < max_r
            m_pp = np.abs(r_pp_raw) < max_r
            # Also test adding standard LSS weak-lensing Gaussian dispersion sigma_LSS = 0.055*z in quadrature
            sig_des = np.sqrt(err_des[m_des] ** 2 + (0.055 * zhd_des[m_des]) ** 2)
            sig_pp = np.sqrt(err_pp[m_pp] ** 2 + (0.055 * zcmb_pp[m_pp]) ** 2)

            fit_des = fit_lensing_fraction(r_des_raw[m_des], sig_des, tau_des_raw[m_des], tau_grid, dm_centers, pdf_probs, alphas)
            fit_pp = fit_lensing_fraction(r_pp_raw[m_pp], sig_pp, tau_pp_raw[m_pp], tau_grid, dm_centers, pdf_probs, alphas)

            r_comb = np.concatenate([r_des_raw[m_des], r_pp_raw[m_pp]])
            s_comb = np.concatenate([sig_des, sig_pp])
            t_comb = np.concatenate([tau_des_raw[m_des], tau_pp_raw[m_pp]])
            fit_comb = fit_lensing_fraction(r_comb, s_comb, t_comb, tau_grid, dm_centers, pdf_probs, alphas)

            # High-z vs low-z empirical residual skewness check
            z_comb = np.concatenate([zhd_des[m_des], zcmb_pp[m_pp]])
            skew_lo = float(stats.skew(r_comb[z_comb < 0.25]))
            skew_hi = float(stats.skew(r_comb[z_comb > 0.50]))
            n_lo, n_hi = int(np.sum(z_comb < 0.25)), int(np.sum(z_comb > 0.50))

            res_dict[trim_name] = {
                "N_des": int(np.sum(m_des)), "N_pp": int(np.sum(m_pp)),
                "DES5YR": fit_des, "PantheonPlus": fit_pp, "Combined": fit_comb,
                "empirical_skew_z_lt_0p25": skew_lo, "N_z_lt_0p25": n_lo,
                "empirical_skew_z_gt_0p50": skew_hi, "N_z_gt_0p50": n_hi,
            }
            print(f"  [{label:16s} | {trim_name:14s}] "
                  f"DES dchi2(1)={fit_des['delta_chi2_at_1']:+6.2f} (95%<{fit_des['ul95_profile']:.2f}) | "
                  f"PP dchi2(1)={fit_pp['delta_chi2_at_1']:+6.2f} (95%<{fit_pp['ul95_profile']:.2f}) | "
                  f"COMB dchi2(1)={fit_comb['delta_chi2_at_1']:+6.2f} (95%<{fit_comb['ul95_profile']:.2f}) | "
                  f"skew(z>0.5)={skew_hi:+.3f}")
        part20c[label] = res_dict

    # 4. Part 20D: Mass-Density Census, Finite-Source Critical Mass, and IGM X-Ray Accretion
    print("\n=== [Part 20D] Mass-Density Census, Finite-Source Limit & IGM X-Ray Check ===")
    H0_md = models_bg["PS_VD_CCBH_MD14"]["H0"]
    H0_cgs = H0_md * 1e5 / MPC_CM
    rho_c0_cgs = 3.0 * (H0_cgs ** 2) / (8.0 * np.pi * G_CGS)
    rho_c0_msun_mpc3 = rho_c0_cgs * (MPC_CM ** 3) / M_SUN_G

    # Einstein radius R_E(z_l=0.5, z_s=1.0) in cm for M = 1 M_sun -> M_crit where R_E = R_SN (1e15 cm)
    z_l, z_s = 0.5, 1.0
    z_g_e = np.linspace(0.0, z_s, 400)
    chi_e = integrate.cumulative_trapezoid(1.0 / models_bg["PS_VD_CCBH_MD14"]["E_fn"](z_g_e), z_g_e, initial=0.0)
    chi_l = float(np.interp(z_l, z_g_e, chi_e))
    chi_s = float(chi_e[-1])
    D_l = (C_CGS / H0_cgs) * chi_l / (1.0 + z_l)
    D_s = (C_CGS / H0_cgs) * chi_s / (1.0 + z_s)
    D_ls = (C_CGS / H0_cgs) * (chi_s - chi_l) / (1.0 + z_s)
    RE_1msun_cm = float(np.sqrt((4.0 * G_CGS * M_SUN_G / (C_CGS ** 2)) * (D_l * D_ls / D_s)))
    R_SN_cm = 1.0e15
    M_crit_Msun = float((R_SN_cm / RE_1msun_cm) ** 2)

    # Field mass amplification from z_p to z=0 & BHL X-ray check
    census = {
        "rho_c0_Msun_Mpc3": float(rho_c0_msun_mpc3),
        "rho_stars_obs_Msun_Mpc3": 3.0e8,
        "rho_SMBH_obs_Msun_Mpc3": 5.0e5,
        "R_E_1Msun_zl0p5_zs1p0_cm": RE_1msun_cm,
        "R_SN_Ia_photosphere_cm": R_SN_cm,
        "M_crit_finite_source_Msun": M_crit_Msun,
    }

    # Unvirialized cosmic filament gas: n_H = 1e-6 cm^-3, v_eff = 60 km/s, eps_X = 1e-3 (conservative ADAF) to 1e-2
    n_H_fil = 1.0e-6
    rho_gas_fil = 1.3 * M_PROTON_G * n_H_fil
    v_eff_cgs = 60.0e5  # 60 km/s
    cxb_obs_2_10keV = 2.0e-11 / ((np.pi / 180.0) ** 2)  # erg s^-1 cm^-2 sr^-1 (~6.6e-8)

    for mname, z_f in [("PS_VD_CCBH_MD14", 1.86), ("PS_VD_CCBH_hiZ", 3.50)]:
        d = models_bg[mname]
        bg = d["bg"]
        rho_bh0 = float(bg["Om_bh0"]) * rho_c0_msun_mpc3
        u_seg = np.linspace(0.0, np.log1p(z_f), 200)
        k_seg = np.interp(u_seg, _U_GRID, bg["k_eff"])
        gain_field = float(np.exp(integrate.trapezoid(k_seg, u_seg)))
        # Mass at z=0 for a 20 M_sun stellar/Pop-III seed formed in a filament
        M_seed = 20.0
        M_z0_field = M_seed * gain_field

        # BHL luminosity per g of BH at v_eff=60 km/s, n_H=1e-6 cm^-3, eps_X=1e-3:
        # L_X / M_BH = eps_X * c^2 * (4 pi G^2 M_BH rho_gas / v_eff^3)
        M_bh_g = M_z0_field * M_SUN_G
        Lx_per_bh_eps1e3 = 1e-3 * (C_CGS ** 2) * (4.0 * np.pi * (G_CGS ** 2) * (M_bh_g ** 2) * rho_gas_fil / (v_eff_cgs ** 3))
        rho_bh0_cgs = float(bg["Om_bh0"]) * (3.0 * ((d["H0"] * 1e5 / MPC_CM) ** 2) / (8.0 * np.pi * G_CGS))
        n_bh0_cgs = rho_bh0_cgs / M_bh_g
        j_X0 = n_bh0_cgs * Lx_per_bh_eps1e3  # erg s^-1 cm^-3
        # Approximate redshift-integrated CXB flux factor ~ (c / 4 pi H0) * 0.5
        J_X_pred = (C_CGS / (4.0 * np.pi * (d["H0"] * 1e5 / MPC_CM))) * j_X0 * 0.5

        census[mname] = {
            "Om_bh0": float(bg["Om_bh0"]),
            "rho_BH0_Msun_Mpc3": rho_bh0,
            "ratio_to_stars": float(rho_bh0 / 3.0e8),
            "ratio_to_SMBH": float(rho_bh0 / 5.0e5),
            "field_mass_gain_from_zpeak": gain_field,
            "M_z0_from_20Msun_field_seed_Msun": M_z0_field,
            "J_X_filament_eps1e3_erg_s_cm2_sr": float(J_X_pred),
            "CXB_2_10keV_obs_erg_s_cm2_sr": float(cxb_obs_2_10keV),
            "ratio_J_X_to_CXB_at_eps1e3": float(J_X_pred / cxb_obs_2_10keV),
        }
        print(f"  [{mname:16s}] rho_BH0={rho_bh0:.2e} Msun/Mpc^3 ({rho_bh0/5e5:.1e}x SMBH) | "
              f"20 Msun field seed -> {M_z0_field:.0f} Msun | "
              f"CXB(eps=1e-3, v=60km/s)={J_X_pred/cxb_obs_2_10keV:.2%} of 2-10 keV CXB")
    print(f"  Finite-source cutoff R_E(1 Msun)={RE_1msun_cm:.2e} cm vs R_SN={R_SN_cm:.1e} cm => M_crit={M_crit_Msun:.2e} Msun")

    out = {
        "part20a_optical_depth_check": {
            "z_grid": z_check.tolist(),
            "PBH_f1": tau_pbh_chk.tolist(),
            "PS_VD_CCBH_MD14": models_bg["PS_VD_CCBH_MD14"]["tau_check"].tolist(),
            "PS_VD_CCBH_hiZ": models_bg["PS_VD_CCBH_hiZ"]["tau_check"].tolist(),
        },
        "part20b_pdf_summary": pdf_stats,
        "part20c_sn_lensing_audit": part20c,
        "part20d_census_and_xray": census,
        "elapsed_s": round(time.time() - t0, 1),
    }
    os.makedirs("results", exist_ok=True)
    with open("results/task20_compact_object_lensing_audit.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved results/task20_compact_object_lensing_audit.json in {out['elapsed_s']:.1f}s.")


if __name__ == "__main__":
    main()
