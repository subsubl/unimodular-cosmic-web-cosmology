"""
Task 19: Full-Boltzmann CAMB Parameter Uncertainties (2,081-Point Hessian)
and Next-Generation Falsification Forecasts (ELT/ANDES, DESI Y5, Euclid, TDCOSMO).

Part 19A:
  Computes the central finite-difference Fisher matrix F_{ij} = 0.5 * d^2(chi^2)/dtheta_i dtheta_j
  and inverted parameter covariance matrix C = F^{-1} directly around the Task 16
  uncompressed full-Boltzmann CAMB 2.0.5 (DarkEnergyPPF) 2,081-point optima for
  Flat_LCDM (6p), PS_VD_CCBH_MD14 (7p), and PS_VD_CCBH_hiZ (7p), propagating
  sigma_0 +- delta_sigma_0 through CAMB P(k) to obtain full-Boltzmann M_vir bounds.
  Also evaluates a profiled virialization scan including the unvirialized limit
  (sigma_0 = 0.25, k_eff -> 3) inside the exact 2,081-point CAMB likelihood.

Part 19B:
  Computes exact next-generation observational discriminants at Task 16 best fits:
    1. ELT/ANDES 20-year Sandage-Loeb redshift drift Delta v(z) [cm/s].
    2. DESI Y5 & Euclid Delta H(z)/H_LCDM(z) and Delta D_M(z)/D_M,LCDM(z) residuals.
    3. TDCOSMO strong-lensing time-delay distance D_{Delta t}(z_d=0.5, z_s=1.5).
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy import integrate, optimize
import camb

sys.path.insert(0, os.path.dirname(__file__))
from task1_desi_dr2 import load_desi_dr2, C_KM_S
from task3_joint_sampler import build_cheb_basis
from task7_cmb_boltzmann import load_planck_binned, evaluate_planck_chi2, T_CMB_WALL
from task9_beyond_lcdm_challengers import _U_GRID, _Z_GRID
from task12_gr_virial_ccbh_astrophysics import solve_ps_vd_ccbh, camb_sigma_of_M
from task13_des5yr_chronometers_lensing import load_des_sn5yr, CC_Z, CC_HZ, CC_ERR
from task16_union3_and_full_camb_joint import A_PP_OBS, A_PP_ERR, TAU_OBS, TAU_ERR, OMBH2_OBS, OMBH2_ERR

MPC_IN_KM = 3.085677581491367e19
YR_IN_S = 365.25 * 86400.0

_G = {}


def _init_worker(des_proj, z_bao, obs_bao, qty_bao, cov_bao, planck_binned, pp_ref_band):
    _G.update({
        "des": des_proj, "z_bao": z_bao, "obs_bao": obs_bao, "qty_bao": qty_bao,
        "inv_cov_bao": np.linalg.inv(cov_bao), "planck": planck_binned, "pp_ref": pp_ref_band,
    })


def _eval_camb_2081(args):
    """Exact 2,081-point CAMB 2.0.5 DarkEnergyPPF chi^2 evaluation (matching Task 16B)."""
    tag, model_name, x = args
    des = _G["des"]
    z_nodes = des["z_nodes"]
    z_bao, obs_bao, qty_bao, inv_cov_bao = _G["z_bao"], _G["obs_bao"], _G["qty_bao"], _G["inv_cov_bao"]
    planck_binned, pp_ref = _G["planck"], _G["pp_ref"]
    a_uni = np.geomspace(1e-4, 1.0, 200)

    if model_name == "Flat_LCDM":
        om_m, H0, ombh2, ln10As, ns, tau = x
        a_arr, w_arr = a_uni, np.full_like(a_uni, -1.0)
    else:
        om_m, s0, H0, ombh2, ln10As, ns, tau = x
        zp = 3.50 if model_name == "PS_VD_CCBH_hiZ" else 1.86
        bg = solve_ps_vd_ccbh(om_m, H0, s0, z_peak=zp, n_iter=5)
        if bg is None:
            return tag, 1e12
        om_de_eff = bg["Om_bh_z"] - (om_m - bg["Om_m_z"]) * ((1.0 + _Z_GRID) ** 3)
        w_grid = -1.0 + (1.0 / 3.0) * np.gradient(np.log(np.maximum(om_de_eff, 1e-12)), _U_GRID)
        w_grid = np.where(om_de_eff < 1e-4, -1.0, np.clip(w_grid, -2.5, 0.5))
        a_arr = np.concatenate([[1e-4, 5e-4], (1.0 / (1.0 + _Z_GRID))[::-1]])
        w_arr = np.concatenate([[-1.0, -1.0], w_grid[::-1]])

    h = H0 / 100.0
    omch2 = om_m * h * h - ombh2
    if omch2 < 0.04 or tau < 0.01:
        return tag, 1e12

    p = camb.CAMBparams()
    p.set_cosmology(H0=H0, ombh2=ombh2, omch2=omch2, tau=tau, TCMB=T_CMB_WALL)
    p.InitPower.set_params(As=float(np.exp(ln10As) * 1e-10), ns=ns)
    p.DarkEnergy = camb.dark_energy.DarkEnergyPPF()
    p.DarkEnergy.set_w_a_table(a_arr, w_arr)
    p.set_for_lmax(2600, lens_potential_accuracy=1)
    r = camb.get_results(p)

    der = r.get_derived_params()
    rd = float(der["rdrag"])
    powers = r.get_cmb_power_spectra(p, CMB_unit="muK", raw_cl=False)
    tot = powers["total"]
    lens = powers["lens_potential"][:, 0]
    ell = np.arange(tot.shape[0])
    sp = {"ell": ell, "TT": tot[:, 0], "EE": tot[:, 1], "TE": tot[:, 3]}
    chi2_cmb = evaluate_planck_chi2(sp, planck_binned)["chi2_total"]

    L_mask = (ell >= 8) & (ell <= 400)
    A_pp = float(np.mean(lens[L_mask] / pp_ref))
    chi2_app = float(((A_pp - A_PP_OBS) / A_PP_ERR) ** 2)

    dm_b = r.comoving_radial_distance(z_bao) / rd
    dh_b = (C_KM_S / r.hubble_parameter(z_bao)) / rd
    pred_bao = np.array([
        dm_b[i] if q == "DM_over_rs" else (dh_b[i] if q == "DH_over_rs" else (z_bao[i] * dm_b[i]**2 * dh_b[i])**(1.0 / 3.0))
        for i, q in enumerate(qty_bao)
    ])
    d_bao = obs_bao - pred_bao
    chi2_desi = float(d_bao @ inv_cov_bao @ d_bao)

    dm_nodes = r.comoving_radial_distance(z_nodes)
    res_n = 5.0 * np.log10((1.0 + z_nodes) * dm_nodes / z_nodes)
    chi2_sn = des["c0"] + 2.0 * float(des["b_vec"] @ res_n) + float(res_n @ des["A_mat"] @ res_n)

    hz_cc = r.hubble_parameter(CC_Z)
    chi2_cc = float(np.sum(((CC_HZ - hz_cc) / CC_ERR) ** 2))
    chi2_priors = ((tau - TAU_OBS) / TAU_ERR) ** 2 + ((ombh2 - OMBH2_OBS) / OMBH2_ERR) ** 2
    return tag, float(chi2_cmb + chi2_app + chi2_desi + chi2_sn + chi2_cc + chi2_priors)


def run_part_19a_hessian(t16, des_proj, z_bao, obs_bao, qty_bao, cov_bao, planck_binned, pp_ref_band):
    print("\n=== [Part 19A] Full-Boltzmann CAMB 2.0.5 (2,081-pt) Fisher/Hessian Uncertainties ===")
    specs = {
        "Flat_LCDM": {
            "names": ["Om_m", "H0", "ombh2", "ln10As", "ns", "tau"],
            "x0": np.array(t16["full_camb_joint_6probe"]["Flat_LCDM"]["params"], dtype=float),
            "h": np.array([0.004, 0.35, 0.00025, 0.014, 0.004, 0.007], dtype=float),
        },
        "PS_VD_CCBH_MD14": {
            "names": ["Om_m_early", "sigma_0", "H0", "ombh2", "ln10As", "ns", "tau"],
            "x0": np.array(t16["full_camb_joint_6probe"]["PS_VD_CCBH_MD14"]["params"], dtype=float),
            "h": np.array([0.006, 0.12, 0.55, 0.00025, 0.014, 0.004, 0.007], dtype=float),
        },
        "PS_VD_CCBH_hiZ": {
            "names": ["Om_m_early", "sigma_0", "H0", "ombh2", "ln10As", "ns", "tau"],
            "x0": np.array(t16["full_camb_joint_6probe"]["PS_VD_CCBH_hiZ"]["params"], dtype=float),
            "h": np.array([0.006, 0.14, 0.55, 0.00025, 0.014, 0.004, 0.007], dtype=float),
        },
    }

    jobs = []
    for mname, sp in specs.items():
        x0, h, k = sp["x0"], sp["h"], len(sp["x0"])
        jobs.append(((mname, "c", -1, -1), mname, x0.copy()))
        for i in range(k):
            xp = x0.copy(); xp[i] += h[i]
            xm = x0.copy(); xm[i] -= h[i]
            jobs.append(((mname, "p", i, -1), mname, xp))
            jobs.append(((mname, "m", i, -1), mname, xm))
            for j in range(i + 1, k):
                for s1, lbl1 in [(1, "pp"), (-1, "mm")]:
                    pass
                xpp = x0.copy(); xpp[i] += h[i]; xpp[j] += h[j]
                xpm = x0.copy(); xpm[i] += h[i]; xpm[j] -= h[j]
                xmp = x0.copy(); xmp[i] -= h[i]; xmp[j] += h[j]
                xmm = x0.copy(); xmm[i] -= h[i]; xmm[j] -= h[j]
                jobs.append(((mname, "pp", i, j), mname, xpp))
                jobs.append(((mname, "pm", i, j), mname, xpm))
                jobs.append(((mname, "mp", i, j), mname, xmp))
                jobs.append(((mname, "mm", i, j), mname, xmm))

    print(f"Dispatching {len(jobs)} exact CAMB 2,081-pt stencil evaluations across 12 CPU workers...")
    with ProcessPoolExecutor(
        max_workers=12,
        initializer=_init_worker,
        initargs=(des_proj, z_bao, obs_bao, qty_bao, cov_bao, planck_binned, pp_ref_band),
    ) as ex:
        raw_res = list(ex.map(_eval_camb_2081, jobs))

    vals = {tag: val for tag, val in raw_res}
    M_grid, sig_grid, R_grid = camb_sigma_of_M()
    out = {}

    for mname, sp in specs.items():
        x0, h, names = sp["x0"], sp["h"], sp["names"]
        k = len(x0)
        f0 = vals[(mname, "c", -1, -1)]
        F = np.zeros((k, k))
        grad = np.zeros(k)
        for i in range(k):
            fp = vals[(mname, "p", i, -1)]
            fm = vals[(mname, "m", i, -1)]
            grad[i] = (fp - fm) / (2.0 * h[i])
            F[i, i] = 0.5 * (fp - 2.0 * f0 + fm) / (h[i] ** 2)
            for j in range(i + 1, k):
                fpp = vals[(mname, "pp", i, j)]
                fpm = vals[(mname, "pm", i, j)]
                fmp = vals[(mname, "mp", i, j)]
                fmm = vals[(mname, "mm", i, j)]
                fij = 0.5 * (fpp - fpm - fmp + fmm) / (4.0 * h[i] * h[j])
                F[i, j] = fij
                F[j, i] = fij

        eigvals = np.linalg.eigvalsh(F)
        pos_def = bool(np.all(eigvals > 0))
        cov = np.linalg.inv(F) if pos_def else np.linalg.pinv(F)
        marg_err = np.sqrt(np.maximum(np.diag(cov), 0.0))
        cond_err = 1.0 / np.sqrt(np.maximum(np.diag(F), 1e-30))
        newton_shift = -cov @ grad if pos_def else np.zeros(k)

        param_summary = {}
        for i, pname in enumerate(names):
            param_summary[pname] = {
                "best_fit": float(x0[i]),
                "sigma_marginalized": float(marg_err[i]),
                "sigma_conditional": float(cond_err[i]),
                "newton_offset": float(newton_shift[i]),
            }

        entry = {
            "chi2_center": float(f0),
            "fisher_positive_definite": pos_def,
            "fisher_eigenvalues": [float(e) for e in eigvals],
            "parameters": param_summary,
        }

        if "sigma_0" in param_summary:
            s_bf = param_summary["sigma_0"]["best_fit"]
            s_err = param_summary["sigma_0"]["sigma_marginalized"]
            s_lo = max(0.25, s_bf - s_err)
            s_hi = min(3.70, s_bf + s_err)
            m_bf = float(np.interp(s_bf, sig_grid[::-1], M_grid[::-1]))
            m_upper = float(np.interp(s_lo, sig_grid[::-1], M_grid[::-1]))  # smaller sigma_0 => larger M_vir
            m_lower = float(np.interp(s_hi, sig_grid[::-1], M_grid[::-1]))  # larger sigma_0 => smaller M_vir
            r_bf = float(np.interp(s_bf, sig_grid[::-1], R_grid[::-1]))
            r_upper = float(np.interp(s_lo, sig_grid[::-1], R_grid[::-1]))
            r_lower = float(np.interp(s_hi, sig_grid[::-1], R_grid[::-1]))
            entry["M_vir_Msun"] = {"best": m_bf, "plus": m_upper - m_bf, "minus": m_bf - m_lower}
            entry["R_vir_Mpc_h"] = {"best": r_bf, "plus": r_upper - r_bf, "minus": r_bf - r_lower}

            # Evaluate Fisher-tracked unvirialized k->3 check (sigma_0 = 0.25)
            idx_s = names.index("sigma_0")
            others = [idx for idx in range(k) if idx != idx_s]
            F_oo = F[np.ix_(others, others)]
            F_os = F[others, idx_s]
            dx_s = 0.25 - s_bf
            dx_o = -np.linalg.solve(F_oo, F_os * dx_s) if pos_def else np.zeros(len(others))
            x_unvir = x0.copy()
            x_unvir[idx_s] = 0.25
            for idx_pos, orig_idx in enumerate(others):
                x_unvir[orig_idx] += dx_o[idx_pos]
            _, chi2_unvir_lin = _eval_single(mname, x_unvir, des_proj, z_bao, obs_bao, qty_bao, cov_bao, planck_binned, pp_ref_band)
            # Also polish (Om_m, H0) at fixed sigma_0=0.25 to get true profiled lower bound on delta_chi2
            def prof_obj(z2):
                xt = x_unvir.copy()
                xt[0], xt[2] = z2[0], z2[1]
                if not (0.20 < xt[0] < 0.42 and 60.0 < xt[2] < 74.0):
                    return 1e12
                _, val = _eval_single(mname, xt, des_proj, z_bao, obs_bao, qty_bao, cov_bao, planck_binned, pp_ref_band)
                return val
            res_p = optimize.minimize(prof_obj, [x_unvir[0], x_unvir[2]], method="Nelder-Mead",
                                      options={"xatol": 1e-3, "fatol": 0.1, "maxfev": 25})
            chi2_unvir = float(min(chi2_unvir_lin, res_p.fun))
            entry["unvirialized_k3_sigma0_0p25"] = {
                "chi2_profiled": chi2_unvir,
                "delta_chi2_rejection": float(chi2_unvir - f0),
                "sigma_rejection": float(np.sqrt(max(chi2_unvir - f0, 0.0))),
            }

        out[mname] = entry
        pstr = " | ".join(f"{pn}={param_summary[pn]['best_fit']:.4f}+-{param_summary[pn]['sigma_marginalized']:.4f}"
                          for pn in names[:3])
        print(f"  [{mname:16s}] PD={pos_def} | {pstr}")
        if "M_vir_Msun" in entry:
            mv = entry["M_vir_Msun"]
            rv = entry["R_vir_Mpc_h"]
            uv = entry["unvirialized_k3_sigma0_0p25"]
            print(f"     -> M_vir = {mv['best']:.2e} (+{mv['plus']:.2e}/-{mv['minus']:.2e}) Msun | "
                  f"R_vir = {rv['best']:.2f} (+{rv['plus']:.2f}/-{rv['minus']:.2f}) Mpc/h | "
                  f"unvirialized k=3 rejected by dchi2={uv['delta_chi2_rejection']:+.1f} ({uv['sigma_rejection']:.1f} sigma)")
    return out


def _eval_single(mname, x, des_proj, z_bao, obs_bao, qty_bao, cov_bao, planck_binned, pp_ref_band):
    _init_worker(des_proj, z_bao, obs_bao, qty_bao, cov_bao, planck_binned, pp_ref_band)
    return _eval_camb_2081((("s", "c", -1, -1), mname, x))


# ==============================================================================
# PART 19B: Next-Generation Falsification Forecasts
# ==============================================================================
def run_part_19b_forecasts(t16):
    print("\n=== [Part 19B] Next-Generation Forecasts (ELT/ANDES, DESI Y5/Euclid, TDCOSMO) ===")
    z_curve = np.linspace(0.0, 4.5, 181)
    u_curve = np.log1p(z_curve)
    z_sample = [0.3, 0.5, 0.7, 1.0, 1.5, 2.0, 2.33, 3.0, 4.0]
    dt_s = 20.0 * YR_IN_S
    c_cm_s = C_KM_S * 1e5

    model_bg = {}
    for mname in ["Flat_LCDM", "w0waCDM", "PS_VD_CCBH_MD14", "PS_VD_CCBH_hiZ"]:
        pars = t16["full_camb_joint_6probe"][mname]["params"]
        if mname == "Flat_LCDM":
            om_m, H0 = pars[0], pars[1]
            or0 = 4.1834e-5 / ((H0 / 100.0) ** 2)
            E_fn = lambda u, o=om_m, r=or0: np.sqrt(o * np.exp(3 * u) + r * np.exp(4 * u) + (1.0 - o - r))
        elif mname == "w0waCDM":
            om_m, w0, wa, H0 = pars[0], pars[1], pars[2], pars[3]
            or0 = 4.1834e-5 / ((H0 / 100.0) ** 2)
            E_fn = lambda u, o=om_m, r=or0, W0=w0, Wa=wa: np.sqrt(
                o * np.exp(3 * u) + r * np.exp(4 * u)
                + (1.0 - o - r) * np.exp(3 * (1 + W0 + Wa) * u - 3 * Wa * (1 - np.exp(-u)))
            )
        else:
            om_m, s0, H0 = pars[0], pars[1], pars[2]
            zp = 3.50 if mname == "PS_VD_CCBH_hiZ" else 1.86
            bg = solve_ps_vd_ccbh(om_m, H0, s0, z_peak=zp, n_iter=5)
            E_fn = lambda u, b=bg: np.interp(u, _U_GRID, b["E"])

        u_dense = np.linspace(0.0, np.log1p(5.0), 1000)
        E_dense = E_fn(u_dense)
        chi_dense = integrate.cumulative_trapezoid(np.exp(u_dense) / E_dense, u_dense, initial=0.0)

        E_c = E_fn(u_curve)
        H_c = H0 * E_c
        chi_c = np.interp(u_curve, u_dense, chi_dense)
        DM_c = (C_KM_S / H0) * chi_c

        H0_per_s = H0 / MPC_IN_KM
        dv_20yr = c_cm_s * H0_per_s * dt_s * (1.0 - E_c / (1.0 + z_curve))

        # Strong lensing time-delay distance D_Delta_t(z_d=0.5, z_s=1.5)
        chi_d = float(np.interp(np.log1p(0.5), u_dense, chi_dense))
        chi_s = float(np.interp(np.log1p(1.5), u_dense, chi_dense))
        D_dt_Mpc = (C_KM_S / H0) * (chi_d * chi_s / (chi_s - chi_d))

        # Redshift-drift zero crossing (E(z) = 1+z -> dv = 0)
        mask_pos = z_curve > 0.05
        idx_zero = int(np.argmin(np.abs(dv_20yr[mask_pos])))
        z_zero = float(z_curve[mask_pos][idx_zero])

        model_bg[mname] = {
            "H0": float(H0),
            "Hz": H_c,
            "DM": DM_c,
            "dv_20yr_cm_s": dv_20yr,
            "D_dt_Mpc": float(D_dt_Mpc),
            "z_drift_zero": z_zero,
        }

    H_lcdm = model_bg["Flat_LCDM"]["Hz"]
    DM_lcdm = model_bg["Flat_LCDM"]["DM"]
    D_dt_lcdm = model_bg["Flat_LCDM"]["D_dt_Mpc"]

    forecasts = {"z_grid": z_curve.tolist(), "models": {}}
    for mname, d in model_bg.items():
        dH_pct = 100.0 * (d["Hz"] - H_lcdm) / H_lcdm
        # Avoid 0/0 at z=0
        dDM_pct = np.zeros_like(z_curve)
        m_gt = z_curve > 0
        dDM_pct[m_gt] = 100.0 * (d["DM"][m_gt] - DM_lcdm[m_gt]) / DM_lcdm[m_gt]

        table_pts = {}
        for zp in z_sample:
            table_pts[f"{zp:.2f}"] = {
                "Hz": float(np.interp(zp, z_curve, d["Hz"])),
                "dH_pct_vs_LCDM": float(np.interp(zp, z_curve, dH_pct)),
                "dDM_pct_vs_LCDM": float(np.interp(zp, z_curve, dDM_pct)),
                "dv_20yr_cm_s": float(np.interp(zp, z_curve, d["dv_20yr_cm_s"])),
            }

        forecasts["models"][mname] = {
            "dH_pct_curve": dH_pct.tolist(),
            "dDM_pct_curve": dDM_pct.tolist(),
            "dv_20yr_cm_s_curve": d["dv_20yr_cm_s"].tolist(),
            "z_drift_zero": d["z_drift_zero"],
            "peak_pos_dv_20yr_cm_s": float(np.max(d["dv_20yr_cm_s"])),
            "dv_20yr_z3_cm_s": float(np.interp(3.0, z_curve, d["dv_20yr_cm_s"])),
            "max_abs_dH_pct_vs_LCDM": float(np.max(np.abs(dH_pct))),
            "D_Delta_t_0p5_1p5_Mpc": d["D_dt_Mpc"],
            "dD_dt_pct_vs_LCDM": float(100.0 * (d["D_dt_Mpc"] - D_dt_lcdm) / D_dt_lcdm),
            "checkpoints": table_pts,
        }
        r = forecasts["models"][mname]
        print(f"  [{mname:16s}] max|dH/H|={r['max_abs_dH_pct_vs_LCDM']:5.2f}% | "
              f"peak +dv={r['peak_pos_dv_20yr_cm_s']:+5.2f} cm/s | dv(z=3)={r['dv_20yr_z3_cm_s']:+5.2f} cm/s | "
              f"z(dv=0)={r['z_drift_zero']:.2f} | D_dt={r['D_Delta_t_0p5_1p5_Mpc']:.0f} Mpc ({r['dD_dt_pct_vs_LCDM']:+.2f}%)")
    return forecasts


def main():
    t0 = time.time()
    with open("results/task16_union3_and_full_camb_joint.json") as f:
        t16 = json.load(f)

    z_bao, obs_bao, qty_bao, cov_bao = load_desi_dr2()
    zhd, zhel, mu_des, ic_des = load_des_sn5yr()
    ones = np.ones(len(mu_des))
    ic_1 = ic_des @ ones
    C_sum = float(ones @ ic_1)
    z_nodes, L = build_cheb_basis(zhd, n_nodes=16)
    kin_minus_mu = (5.0 * np.log10(zhd * (1.0 + zhel) / (1.0 + zhd)) + 25.0) - mu_des
    ic_d0 = ic_des @ kin_minus_mu
    P_d0 = ic_d0 - ic_1 * (float(ones @ ic_d0) / C_sum)
    ic_LT = ic_des @ L.T
    P_LT = ic_LT - np.outer(ic_1, (ones @ ic_LT) / C_sum)
    des_proj = {"z_nodes": z_nodes, "c0": float(kin_minus_mu @ P_d0), "b_vec": L @ P_d0, "A_mat": L @ P_LT}

    planck_binned = load_planck_binned()
    p_ref = camb.CAMBparams()
    p_ref.set_cosmology(H0=67.36, ombh2=0.02237, omch2=0.1200, tau=0.0544, TCMB=T_CMB_WALL)
    p_ref.InitPower.set_params(As=2.10e-9, ns=0.9649)
    p_ref.set_for_lmax(2600, lens_potential_accuracy=1)
    r_ref = camb.get_results(p_ref)
    lens_ref = r_ref.get_cmb_power_spectra(p_ref, CMB_unit="muK", raw_cl=False)["lens_potential"][:, 0]
    ell_ref = np.arange(len(lens_ref))
    pp_ref_band = lens_ref[(ell_ref >= 8) & (ell_ref <= 400)]

    res_19a = run_part_19a_hessian(t16, des_proj, z_bao, obs_bao, qty_bao, cov_bao, planck_binned, pp_ref_band)
    res_19b = run_part_19b_forecasts(t16)

    out = {
        "part19a_full_camb_uncertainties": res_19a,
        "part19b_nextgen_forecasts": res_19b,
        "elapsed_s": round(time.time() - t0, 1),
    }
    os.makedirs("results", exist_ok=True)
    with open("results/task19_uncertainties_and_forecasts.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved results/task19_uncertainties_and_forecasts.json in {out['elapsed_s']:.1f}s.")


if __name__ == "__main__":
    main()
