"""
Task 17: Historic Cosmological & Astrophysical Consistency Checks Missed So Far:
  1. Cosmic Age t_0 & High-z JWST Age t(z=10) vs. Globular Clusters
     (Valcin et al. 2020: t_GC = 13.50 +- 0.27 Gyr, lower bound > 13.0 Gyr).
  2. Pre-DESI Historic BAO Ladder (6dFGS z=0.106, SDSS MGS z=0.15, BOSS DR12
     z=0.38/0.51, eBOSS DR16 LRG z=0.698, QSO z=1.48, Ly-a z=2.334; 12 pts).
  3. Deceleration Parameter q_0 and Transition Redshift z_tr (q(z_tr) = 0)
     vs. model-independent cosmography (z_tr ~ 0.65 +- 0.10).
  4. Macquart et al. (2020, Nature 581, 391) FRB Low-z Ionized Baryon Census
     (Omega_b^FRB = 0.051 +0.021/-0.025 vs. BBN 0.049) — testing surviving
     baryon fraction (1 - f_dep / f_b) for PS_VD_CCBH_MD14 vs. PS_VD_CCBH_hiZ.
"""
import json
import os
import sys
import time
import numpy as np
from scipy import integrate

sys.path.insert(0, os.path.dirname(__file__))
from task1_desi_dr2 import C_KM_S
from task9_beyond_lcdm_challengers import _U_GRID, OMEGA_R_WALL
from task12_gr_virial_ccbh_astrophysics import solve_ps_vd_ccbh

HISTORIC_BAO = [
    (0.106, "DV_over_rs", 2.976, 0.133),   # 6dFGS (Beutler+11)
    (0.150, "DV_over_rs", 4.466, 0.168),   # SDSS MGS (Ross+15)
    (0.380, "DM_over_rs", 10.234, 0.169),  # BOSS DR12 (Alam+17)
    (0.380, "DH_over_rs", 24.980, 0.729),  # BOSS DR12
    (0.510, "DM_over_rs", 13.366, 0.204),  # BOSS DR12
    (0.510, "DH_over_rs", 22.317, 0.572),  # BOSS DR12
    (0.698, "DM_over_rs", 17.858, 0.328),  # eBOSS DR16 LRG (Alam+21)
    (0.698, "DH_over_rs", 19.326, 0.533),  # eBOSS DR16 LRG
    (1.480, "DM_over_rs", 30.688, 0.798),  # eBOSS DR16 QSO
    (1.480, "DH_over_rs", 13.261, 0.552),  # eBOSS DR16 QSO
    (2.334, "DM_over_rs", 37.500, 1.150),  # eBOSS DR16 Ly-a combined
    (2.334, "DH_over_rs", 8.990, 0.195),   # eBOSS DR16 Ly-a combined
]

MPC_TO_KM = 3.085677581491367e19
SEC_PER_GYR = 3.15576e16
H0_TO_INV_GYR = (1.0 / MPC_TO_KM) * SEC_PER_GYR
F_B_COSMIC = 0.02237 / 0.1424


def cosmic_age_gyr(H0, E_fn, z_eval=0.0):
    """Exact cosmic age t(z_eval) in Gyr: t(z) = (1/H0) * int_{ln(1+z)}^{inf} du / E(u)."""
    u0 = np.log1p(z_eval)
    u_grid = np.linspace(u0, np.log(1e6), 4000)
    val = float(integrate.trapezoid(1.0 / E_fn(u_grid), u_grid))
    return val / (H0 * H0_TO_INV_GYR)


def deceleration_diagnostics(E_fn):
    """Compute q(z) = -1 + d(ln E)/d(ln(1+z)), q_0, and transition redshift z_tr (q=0)."""
    u = np.linspace(0.0, np.log(4.0), 1000)
    lnE = np.log(E_fn(u))
    q = -1.0 + np.gradient(lnE, u)
    q0 = float(q[0])
    idx = np.where(q >= 0)[0]
    if len(idx) > 0 and idx[0] > 0:
        i = idx[0]
        u_tr = np.interp(0.0, [q[i - 1], q[i]], [u[i - 1], u[i]])
        z_tr = float(np.expm1(u_tr))
    else:
        z_tr = float("nan")
    return q0, z_tr


def eval_historic_bao(H0, rd, E_fn, chi_fn):
    """Evaluate diagonal chi^2 on 12-point pre-DESI SDSS/BOSS/eBOSS DR16 BAO compilation."""
    chi2 = 0.0
    details = []
    for z, qty, obs, err in HISTORIC_BAO:
        u = np.log1p(z)
        dm = (C_KM_S / (H0 * rd)) * float(chi_fn(u))
        dh = (C_KM_S / (H0 * rd)) / float(E_fn(u))
        pred = dm if qty == "DM_over_rs" else (dh if qty == "DH_over_rs" else (z * dm * dm * dh) ** (1.0 / 3.0))
        pull = (pred - obs) / err
        chi2 += pull * pull
        details.append({"z": z, "qty": qty, "obs": obs, "pred": round(pred, 3), "pull": round(pull, 2)})
    return float(chi2), details


def main():
    t0 = time.time()
    with open("results/task16_union3_and_full_camb_joint.json") as f:
        t16 = json.load(f)

    out = {"historic_checks": {}}
    print("=== Task 17: Historic Data Consistency Checks (Using Task 16 Full-CAMB Joint Best Fits) ===")

    for m in ["Flat_LCDM", "w0waCDM", "PS_VD_CCBH_MD14", "PS_VD_CCBH_hiZ"]:
        v = t16["full_camb_joint_6probe"][m]
        pars = v["params"]
        rd = v["rdrag_Mpc"]
        if m == "Flat_LCDM":
            om_m, H0 = pars[0], pars[1]
            or0 = OMEGA_R_WALL / ((H0 / 100.0) ** 2)
            E_fn = lambda u, o=om_m, r=or0: np.sqrt(o * np.exp(3 * u) + r * np.exp(4 * u) + (1.0 - o - r))
            chi_fn = lambda u, fn=E_fn: float(integrate.quad(lambda s: np.exp(s) / fn(s), 0.0, u)[0])
            f_dep = 0.0
        elif m == "w0waCDM":
            om_m, w0, wa, H0 = pars[0], pars[1], pars[2], pars[3]
            or0 = OMEGA_R_WALL / ((H0 / 100.0) ** 2)
            E_fn = lambda u, o=om_m, r=or0, W0=w0, Wa=wa: np.sqrt(
                o * np.exp(3 * u) + r * np.exp(4 * u) + (1.0 - o - r) * np.exp(3 * (1 + W0 + Wa) * u - 3 * Wa * (1 - np.exp(-u)))
            )
            chi_fn = lambda u, fn=E_fn: float(integrate.quad(lambda s: np.exp(s) / fn(s), 0.0, u)[0])
            f_dep = 0.0
        else:
            om_m, s0, H0 = pars[0], pars[1], pars[2]
            zp = 3.50 if m == "PS_VD_CCBH_hiZ" else 1.86
            bg = solve_ps_vd_ccbh(om_m, H0, s0, z_peak=zp, n_iter=5)
            or0 = OMEGA_R_WALL / ((H0 / 100.0) ** 2)

            def E_fn(u, b=bg, o=om_m, r=or0):
                u_arr = np.atleast_1d(u)
                out_e = np.empty_like(u_arr, dtype=float)
                in_m = u_arr <= _U_GRID[-1]
                out_e[in_m] = np.interp(u_arr[in_m], _U_GRID, b["E"])
                out_e[~in_m] = np.sqrt(o * np.exp(3 * u_arr[~in_m]) + r * np.exp(4 * u_arr[~in_m]))
                return out_e if np.ndim(u) > 0 else float(out_e[0])

            chi_fn = lambda u, b=bg: float(np.interp(u, _U_GRID, b["chi"]))
            f_dep = bg["f_dep_tot"]

        age0 = cosmic_age_gyr(H0, E_fn, 0.0)
        age_z10 = cosmic_age_gyr(H0, E_fn, 10.0)
        q0, z_tr = deceleration_diagnostics(E_fn)
        chi2_hbao, details = eval_historic_bao(H0, rd, E_fn, chi_fn)

        baryon_conv_frac = f_dep / F_B_COSMIC
        baryon_surv_frac = max(0.0, 1.0 - baryon_conv_frac)
        row = {
            "H0": float(H0),
            "rdrag_Mpc": float(rd),
            "age_z0_Gyr": round(age0, 3),
            "age_z10_Myr": round(age_z10 * 1000.0, 1),
            "q0": round(q0, 3),
            "z_transition": round(z_tr, 3),
            "chi2_historic_SDSS_BOSS_eBOSS_12pt": round(chi2_hbao, 2),
            "f_dep_total_matter_pct": round(f_dep * 100.0, 2),
            "baryon_converted_if_baryon_only_pct": round(baryon_conv_frac * 100.0, 1),
            "baryon_surviving_if_baryon_only_pct": round(baryon_surv_frac * 100.0, 1),
            "historic_bao_details": details,
        }
        out["historic_checks"][m] = row
        print(f"  [{m:16s}] t0={age0:.3f} Gyr (t_z10={age_z10*1000:.1f} Myr) | q0={q0:+.3f}, z_tr={z_tr:.3f} | "
              f"Historic BAO(12)={chi2_hbao:5.2f} | f_dep={f_dep*100:4.2f}% (baryon-only surv={baryon_surv_frac*100:5.1f}%)")

    os.makedirs("results", exist_ok=True)
    with open("results/task17_historic_consistency_checks.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved results/task17_historic_consistency_checks.json in {time.time() - t0:.2f}s.")


if __name__ == "__main__":
    main()
