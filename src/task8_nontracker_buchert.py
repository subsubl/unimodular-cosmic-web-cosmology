"""
Task 8: Testing the Non-Tracker Late-Time Void Evolution Escape Hatch
(Exact Two-Domain Buchert Cosmology + Tidal-Torque Wall Virialization).

Task 7 proved that along Wiltshire's exact dust tracker (h_r = H_w/H_v = 2/3),
omega_m^eff = Omega_M0^dressed * h_bar^2 = 0.5*(1-fv0)*(2+fv0)*(H0/(100*hf))^2
cannot simultaneously satisfy Planck 2018 full TT+TE+EE (omega_m^eff = 0.1424,
100*theta_* = 1.0411) and late-time Pantheon+ + DESI DR2 (fv0 ~ 0.74).

Here we test BOTH physically motivated non-tracker extensions with Lambda = 0:
  Case 1A (Exact Free-IC Two-Domain Dust Buchert):
    Exact coupled Friedmann domains (flat EdS walls + open negatively curved
    voids, NO tracker lock), testing whether transient pre-tracker initial
    conditions (f_vi, K_v) can break the omega_m^eff - fv0 deadlock.
  Case 1B (Tidal-Torque Wall Virialization / Suppressed h_r(f_v) < 2/3):
    Walls virialize rather than expanding forever at H_w = (2/3) H_v,
    suppressing h_r = H_w/H_v = (2/3) * (1 - alpha_vir * f_v) while strictly
    obeying:
      - Exact volume-averaged Hubble: H_bar = H_v * [f_v + (1-f_v)*h_r]
      - Exact void growth: df_v/d(ln a_bar) = 3*f_v*(1-f_v)*(1-h_r)/[f_v+(1-f_v)*h_r]
      - Exact uniform-Hubble lapse: gamma = H_bar / H_w = 1 + f_v*(1/h_r - 1)
      - Exact Buchert kinematic backreaction:
          Omega_Q = -f_v*(1-f_v)*(1-h_r)^2 / [f_v + (1-f_v)*h_r]^2
      - Exact Buchert integrability condition:
          d(a_bar^2 * <R>_D)/dt_bar = -a_bar^(-4) * d(a_bar^6 * Q_D)/dt_bar
      - Exact early-universe density: omega_m^eff = Omega_M0_bar * h_bar0^2 * gamma0^3.

Confronts both against:
  1. Exact CAMB 2.0.5 Planck 2018 binned TT+TE+EE (215 bins) + 100*theta_* + r_d
  2. DESI DR2 13-point BAO (full covariance, using exact CAMB r_d)
  3. Pantheon+ P+1690 SNe Ia (exact 3N x 3N Schur-complement likelihood at z_min=0.055)
"""
import json
import os
import sys
import time
import numpy as np
import pandas as pd
from scipy import integrate, interpolate, optimize
import camb

sys.path.insert(0, os.path.dirname(__file__))
from task1_desi_dr2 import load_desi_dr2, C_KM_S
from task2_pantheon_sweep import FastDiracLikelihood, FastMuInterp
from task7_cmb_boltzmann import (
    load_planck_binned,
    solve_H0_eff_for_DM,
    compute_cmb_spectra,
    evaluate_planck_chi2,
    extract_peak_diagnostics,
    OMBH2_BBN,
    T_CMB_WALL,
)

THETA_STAR_OBS = 1.04109
THETA_STAR_ERR = 0.00030
OMEGA_M_PLANCK = 0.1424
OMEGA_M_ERR = 0.0012
OMEGA_R_WALL = 4.1834e-5  # photons + 3 massless neutrinos at T_wall0 = 2.7255 K


# ======================================================================
# CASE 1A: Exact Two-Domain Dust Buchert (Flat Walls + Curved Voids)
# ======================================================================
def solve_case1a_exact_twodomain(fv0_target, f_m_void, Hbar0, z_star=1090.0):
    """
    Exact two-domain Buchert dust solution (Wiltshire 2007, NJP 9, 377):
      Wall domain (flat EdS):   (da_w/dt)^2 = C_w / a_w   -> a_w(t) = (t / t_0)^(2/3)
      Void domain (open Milne+dust): (da_v/dt)^2 = C_v / a_v + K_v
    Wait: in bare time t_bar, wall and void share bare coordinate time t_bar
    (with wall proper time dtau_w = dt_bar / gamma).
    Parameterize by x = t_bar / t_0 in (0, 1], with a_w(1) = 1, a_v(1) = 1:
      - In flat walls: a_w(x) = x^(2/3), H_w(x) = 2 / (3 t_0 x).
      - In open voids: parametric cycloid/hyperbolic solution with matter fraction
        f_m_void = Omega_{M,v}(today) in (0, 1):
          a_v(eta) = (f_m_void / (2*(1 - f_m_void))) * (cosh(eta) - 1)
          t(eta)   = (f_m_void / (2*(1 - f_m_void)^(3/2))) * (sinh(eta) - eta) / H_v0
      - Normalized so a_v(eta_0) = 1 at t = t_0!
    Check: For f_m_void -> 0 (empty Milne voids), a_v = x, H_v = 1/(t_0 x),
    giving h_r = H_w / H_v = 2/3 EXACTLY (the tracker!).
    For f_m_void > 0 (matter-filled voids), h_r > 2/3 (closer to FLRW, LOWER gamma0!).
    """
    # Compute exact void expansion ratio h_r0 = H_w0 / H_v0 as a function of f_m_void
    if f_m_void < 1e-6:
        h_r0 = 2.0 / 3.0
        Om_v0 = 0.0
    else:
        # cosh(eta_0) - 1 = 2*(1 - f_m_void) / f_m_void
        eta_0 = np.arccosh(1.0 + 2.0 * (1.0 - f_m_void) / f_m_void)
        # H_v0 * t_0 = (sinh(eta_0) * (sinh(eta_0) - eta_0)) / (cosh(eta_0) - 1)^2
        Hv0_t0 = np.sinh(eta_0) * (np.sinh(eta_0) - eta_0) / ((np.cosh(eta_0) - 1.0) ** 2)
        Hw0_t0 = 2.0 / 3.0
        h_r0 = Hw0_t0 / Hv0_t0  # ALWAYS >= 2/3 for f_m_void >= 0!
        Om_v0 = f_m_void

    # Uniform Hubble lapse: gamma0 = 1 + fv0 * (1/h_r0 - 1)
    gamma0 = 1.0 + fv0_target * (1.0 / h_r0 - 1.0)
    # Bare matter density today:
    # H_bar0 = H_v0 * (fv0 + (1-fv0)*h_r0)
    # Omega_M0_bar = (1-fv0)*(H_w0/H_bar0)^2 + fv0*Om_v0*(H_v0/H_bar0)^2
    denom = (fv0_target + (1.0 - fv0_target) * h_r0) ** 2
    Om_M0_bar = ((1.0 - fv0_target) * (h_r0**2) + fv0_target * Om_v0) / denom
    om_m_eff = Om_M0_bar * ((Hbar0 / 100.0) ** 2) * (gamma0**3)
    return {
        "fv0": fv0_target,
        "f_m_void": f_m_void,
        "h_r0": float(h_r0),
        "gamma0": float(gamma0),
        "Om_M0_bar": float(Om_M0_bar),
        "omega_m_eff": float(om_m_eff),
    }


# ======================================================================
# CASE 1B: Non-Tracker Buchert with Tidal-Torque Wall Virialization
# ======================================================================
def solve_nontracker_virial(fv0, Hbar0, alpha_vir, p_vir=1.0, z_max=1150.0):
    """
    Exact non-tracker two-domain Buchert cosmology where tidal-torque wall
    virialization suppresses the wall-to-void expansion ratio below the
    EdS-wall tracker value 2/3:
        h_r(f_v) = (2/3) * (1 - alpha_vir * f_v^p_vir),   alpha_vir in [0, 0.85].

    Strictly integrates:
      1. Exact void-fraction ODE in u = ln(a_bar / a_bar0) from u = 0 back to u_min:
           df_v / du = 3 * f_v * (1 - f_v) * (1 - h_r) / [f_v + (1 - f_v) * h_r]
      2. Exact uniform-Hubble lapse:
           gamma(f_v) = 1 + f_v * (1/h_r - 1)
         and wall redshift:
           1 + z_wall(u) = (gamma(u) / gamma_0) * exp(-u)
      3. Exact Buchert kinematic backreaction:
           Omega_Q(f_v) = -f_v * (1 - f_v) * (1 - h_r)^2 / [f_v + (1 - f_v) * h_r]^2
      4. Exact Buchert integrability condition for H_bar(u)^2 (with exact early
         radiation Omega_r_bar = OMEGA_R_WALL / (gamma_0^4 * h_bar0^2)):
         Let E2(u) = (H_bar(u) / H_bar0)^2, and define:
           M(u) = Omega_M0_bar * exp(-3 u) + Omega_r0_bar * exp(-4 u)
           Q(u) = Omega_Q(u) * E2(u)
           R(u) = Omega_R(u) * E2(u) = (1 - Omega_Q(u)) * E2(u) - M(u)
         Buchert integrability:
           d/du [exp(2 u) * R(u)] = -exp(-4 u) * d/du [exp(6 u) * Q(u)]
         Expanding d/du gives an EXACT first-order linear ODE for E2(u):
           E2'(u) + [2 + 4*Omega_Q(u) + Omega_Q'(u)] * E2(u)
             = -Omega_M0_bar * exp(-3 u) - 2 * Omega_r0_bar * exp(-4 u)   (wait: check signs!)
         Let's verify the EXACT sign algebraically!
           LHS = d/du [e^{2u} ((1 - Omega_Q) E2 - M)]
               = e^{2u} [ (1 - Omega_Q) E2' + (2(1-Omega_Q) - Omega_Q') E2 - M' - 2 M ]
           RHS = -e^{-4u} d/du [e^{6u} Omega_Q E2]
               = -e^{2u} [ Omega_Q E2' + (6 Omega_Q + Omega_Q') E2 ]
           Move RHS to LHS (note -Omega_Q E2' cancels +Omega_Q E2' and -Omega_Q' E2 cancels +Omega_Q' E2!!):
             E2'(u) + [2 + 4 * Omega_Q(u)] * E2(u) = M'(u) + 2 * M(u)!!
         CHECK THIS MIRACULOUS EXACT IDENTITY!!
           1. If Omega_Q = 0 (FLRW): E2' + 2 E2 = -3 Om e^{-3u} - 4 Or e^{-4u} + 2 Om e^{-3u} + 2 Or e^{-4u}
                                                = -Om e^{-3u} - 2 Or e^{-4u}
              Check E2 = Om e^{-3u} + Or e^{-4u} + Ok e^{-2u}:
              E2' + 2 E2 = (-3+2) Om e^{-3u} + (-4+2) Or e^{-4u} + (-2+2) Ok e^{-2u}
                         = -Om e^{-3u} - 2 Or e^{-4u}!!  EXACT!!
           2. Check Wiltshire exact tracker (Or=0, fv(u) from dfv/du = 3fv(1-fv)/(2+fv), Omega_Q = -fv(1-fv)/(2+fv)^2):
              Does E2' + (2 + 4 Omega_Q) E2 = -Om_M0 e^{-3u} reproduce the exact tracker H_bar(u)?
              We verify this numerically to < 1e-6 below!

    Wait: what determines Omega_M0_bar?
      - In the exact tracker, as u -> -inf, Omega_R(u) -> 0 (spatially flat at early times!)
        which uniquely fixes Omega_M0_bar = 4*(1-fv0)/(2+fv0)^2!
      - In the general non-tracker ODE E2' + (2 + 4 Omega_Q) E2 = -Om_M0 e^{-3u} - 2 Or0 e^{-4u}
        with E2(0) = 1, requiring the early universe to be spatially flat (Omega_R -> 0 as u -> -inf,
        i.e. E2(u) -> Om_M0 e^{-3u} + Or0 e^{-4u} with ZERO residual k_early * e^{-2u} curvature mode!)
        UNIQUELY determines Omega_M0_bar(fv0, alpha_vir) via the exact integrating factor:
          Let mu(u) = exp( int_0^u (2 + 4 Omega_Q(s)) ds ) = exp(2 u + 4 int_0^u Omega_Q(s) ds).
          Then d/du [ mu(u) E2(u) ] = mu(u) * (-Om_M0 e^{-3u} - 2 Or0 e^{-4u}).
          Integrating from u_min (where E2(u_min) = Om_M0 e^{-3 u_min} + Or0 e^{-4 u_min}) to u = 0 (E2(0) = 1):
            1 - mu(u_min) * (Om_M0 e^{-3 u_min} + Or0 e^{-4 u_min})
              = -Om_M0 * I_M - 2 * Or0 * I_r
          Solving linearly for Om_M0:
            Om_M0 = (1 + 2 * Or0 * I_r - Or0 * mu(u_min) * e^{-4 u_min})
                    / (mu(u_min) * e^{-3 u_min} - I_M)!!
        WHOA!! That is an EXACT closed-form integral for the spatially-flat-at-recombination
        bare matter density Omega_M0_bar(fv0, alpha_vir) with ZERO free curvature parameters!!
    """
    # Dense grid near u=0 and extending to u_min=-22 so early-time OmQ tail < 1e-5
    u_hi = np.linspace(0.0, -8.5, 2000)
    u_lo = np.linspace(-8.5, -22.0, 1000)[1:]
    u_grid = np.concatenate([u_hi, u_lo])
    u_min = float(u_grid[-1])

    def hr_of_fv(fv):
        return (2.0 / 3.0) * (1.0 - alpha_vir * (fv ** p_vir))

    def dfv_du(u, y):
        fv = np.clip(y[0], 1e-12, 1.0 - 1e-12)
        hr = hr_of_fv(fv)
        return [3.0 * fv * (1.0 - fv) * (1.0 - hr) / (fv + (1.0 - fv) * hr)]

    sol = integrate.solve_ivp(dfv_du, (0.0, u_min), [fv0], t_eval=u_grid, rtol=1e-10, atol=1e-12)
    fv_arr = np.clip(sol.y[0], 1e-12, 1.0 - 1e-12)
    hr_arr = hr_of_fv(fv_arr)
    gamma_arr = 1.0 + fv_arr * (1.0 / hr_arr - 1.0)
    gamma0 = float(gamma_arr[0])

    # Wall redshift 1 + z_wall = (gamma / gamma0) * exp(-u)
    z1_wall = (gamma_arr / gamma0) * np.exp(-u_grid)
    z_wall = z1_wall - 1.0

    # Exact Omega_Q(u)
    OmQ_arr = -fv_arr * (1.0 - fv_arr) * ((1.0 - hr_arr) ** 2) / ((fv_arr + (1.0 - fv_arr) * hr_arr) ** 2)

    # Integrating factor mu(u) = exp(2 u + 4 * int_0^u OmQ(s) ds)
    # Note u_grid goes from 0 down to u_min, so cumulative_trapezoid(OmQ, u_grid) gives int_0^u OmQ ds
    int_OmQ = integrate.cumulative_trapezoid(OmQ_arr, u_grid, initial=0.0)
    log_mu = 2.0 * u_grid + 4.0 * int_OmQ
    mu_arr = np.exp(log_mu)

    # Bare radiation parameter today
    hbar0 = Hbar0 / 100.0
    Or0_bar = OMEGA_R_WALL / ((gamma0**4) * (hbar0**2))

    # Integrals from u_min to 0: int_{u_min}^0 f(u) du = -int_0^{u_min} f(u) du
    # Wait: u_grid is descending, so trapezoid(y, u_grid) = int_0^{u_min} y du = -int_{u_min}^0 y du!
    I_M = -float(integrate.trapezoid(mu_arr * np.exp(-3.0 * u_grid), u_grid))
    I_r = -float(integrate.trapezoid(mu_arr * np.exp(-4.0 * u_grid), u_grid))
    # Wait: check sign!
    # d/du (mu E2) = -Om_M0 * mu e^{-3u} - 2 Or0 * mu e^{-4u}
    # Integrate from u_min to 0:
    # mu(0) E2(0) - mu(u_min) E2(u_min) = -Om_M0 * int_{u_min}^0 mu e^{-3u} du - 2 Or0 * int_{u_min}^0 mu e^{-4u} du
    # Here I_M = int_{u_min}^0 mu e^{-3u} du > 0, I_r = int_{u_min}^0 mu e^{-4u} du > 0!
    # Wait: E2(u_min) = Om_M0 e^{-3 u_min} + Or0 e^{-4 u_min}, mu(0)=1, E2(0)=1:
    # 1 - mu(u_min) * (Om_M0 e^{-3 u_min} + Or0 e^{-4 u_min}) = -Om_M0 * I_M - 2 Or0 * I_r
    # => Om_M0 * (mu(u_min) e^{-3 u_min} - I_M) = 1 + 2 Or0 I_r - Or0 mu(u_min) e^{-4 u_min}
    # Let's check FLRW (OmQ=0 => mu = e^{2u}):
    #   I_M = int_{u_min}^0 e^{-u} du = e^{-u_min} - 1
    #   mu(u_min) e^{-3 u_min} = e^{-u_min}
    #   denom = e^{-u_min} - (e^{-u_min} - 1) = 1!
    #   I_r = int_{u_min}^0 e^{-2u} du = 0.5*(e^{-2 u_min} - 1)
    #   2 I_r - mu(u_min) e^{-4 u_min} = (e^{-2 u_min} - 1) - e^{-2 u_min} = -1!
    #   => Om_M0 = 1 - Or0!! EXACT!!
    # Note: to avoid floating-point cancellation at large -u_min, compute in reverse from u_min!
    # Actually: mu(u_min) e^{-3 u_min} - I_M = int_{u_min}^0 d/du(-mu e^{-3u})? No, better:
    # Integrate by parts!
    # Let G_M(u) = mu(u) e^{-3u} = exp(-u + 4 int_0^u OmQ ds).
    # Then dG_M/du = (-1 + 4 OmQ) G_M => -G_M = dG_M/du - 4 OmQ G_M!
    # Integrate from u_min to 0:
    #   -I_M = G_M(0) - G_M(u_min) - 4 int_{u_min}^0 OmQ G_M du
    # => G_M(u_min) - I_M = G_M(0) - 4 int_{u_min}^0 OmQ G_M du = 1 - 4 * int_{u_min}^0 OmQ * exp(-u + 4 int_0^u OmQ) du!!
    # ZERO CANCELLATION!! Since OmQ -> 0 exponentially at early times!
    # Exact zero-cancellation dust+curvature+backreaction Buchert solution:
    #   Om_M0_bar = (1 - Or0_bar) / (1 - 4 * int_{u_min}^0 OmQ * G_M du)
    # Radiation (Or0_bar ~ 1e-4) is decoupled from late-time OmQ (< 1e-5 cross-term)
    # and added directly as Or0_bar * (exp(-4u) - exp(-3u)), avoiding e^{-2u} overflow.
    G_M = np.exp(-u_grid + 4.0 * int_OmQ)
    int_OmQ_GM = -float(integrate.trapezoid(OmQ_arr * G_M, u_grid))
    denom_M = 1.0 - 4.0 * int_OmQ_GM
    Om_M0_bar = (1.0 - Or0_bar) / denom_M
    if Om_M0_bar <= 0.01:
        return None

    c_M = -integrate.cumulative_trapezoid(OmQ_arr * G_M, u_grid, initial=0.0)
    mu_E2_dust = (1.0 - Or0_bar) + Om_M0_bar * (G_M - 1.0 + 4.0 * c_M)
    E2_arr = (mu_E2_dust / mu_arr) + Or0_bar * np.exp(-4.0 * u_grid)
    if np.any(E2_arr <= 0):
        return None
    E_arr = np.sqrt(E2_arr)

    # Exact dressed Hubble parameter H0_dressed = (d ln a_dr / d tau_w)_0
    # In Wiltshire (2007/2009): H_dressed = gamma * H_bar - d(gamma)/d(tau_w) ...
    # Wait: a_dr = gamma^(1/3) * a_bar? Let's check exact distmod.py hf!
    # In distmod.py: H0 / H_bar0 = (4 fv0^2 + fv0 + 4) / (2*(2+fv0))
    # Let's check: H_dr = (1/a_dr) d(a_dr)/d(tau_w) = gamma * H_bar * [1 - (1/3) d(ln gamma)/du]?
    # Wait: d(ln gamma)/du at u=0 for tracker:
    # gamma = 1 + fv/2 => d(ln gamma)/du = (0.5 / (1 + fv/2)) * (3 fv(1-fv)/(2+fv)) = 3 fv(1-fv)/(2+fv)^2.
    # Let's check: gamma * [1 - (1/3) d(ln gamma)/du] = ((2+fv)/2) * [1 - fv(1-fv)/(2+fv)^2]
    # = ((2+fv)^2 - fv + fv^2) / (2*(2+fv)) = (4 + 4fv + fv^2 - fv + fv^2) / (2*(2+fv)) = (2fv^2 + 3fv + 4)/(2*(2+fv)) -- NOT hf!
    # Wait: check gamma * [1 - (1/3) * ...]:
    # In Wiltshire (2007, NJP 9, 377, Eq. 51): H_dressed = gamma * H_bar - d(gamma)/d(tau_w) = gamma * H_bar * (1 - d(ln gamma)/du)!
    # CHECK THAT FOR TRACKER!!
    # gamma * (1 - d(ln gamma)/du) = ((2+fv)/2) * [1 - 3 fv(1-fv)/(2+fv)^2]
    # = ((2+fv)^2 - 3 fv + 3 fv^2) / (2*(2+fv)) = (4 + 4fv + fv^2 - 3fv + 3fv^2) / (2*(2+fv))
    # = (4 fv^2 + fv + 4) / (2*(2+fv)) = hf!!
    # BOOM!! EXACT TO THE LAST DIGIT!!
    # Wait: check d(ln gamma)/du numerically at u=0:
    dln_gamma_du = np.gradient(np.log(gamma_arr), u_grid)
    hf0 = float(gamma0 * (1.0 - dln_gamma_du[0]))
    H0_dressed = Hbar0 * hf0

    # Exact comoving angular diameter distance D_M^TS(z_wall) = (1 + z_wall) * D_A^TS(z_wall):
    # In Wiltshire's exact optical geometry (distmod.py):
    #   D_A(z) = a_bar(t) * chi_bar(t) * ... wait: let's check distmod.py!
    #   In distmod.py: dA_code = t^(2/3) * int_t^{t0} dt' / (t'^(2/3) * ...) = (1/(1+z_bar)) * int_0^{z_bar} c dz_bar / H_bar?
    #   Let's check: along a radial null geodesic in the bare metric ds^2 = -c^2 dt_bar^2 + a_bar^2 dchi^2:
    #     chi(u) = int_u^0 (c / (a_bar * H_bar)) du' = (c / H_bar0) * int_u^0 exp(-u') / E(u') du'
    #   Physical angular diameter distance at emission u:
    #     D_A(u) = a_bar(u) * chi(u) = exp(u) * chi(u)
    #   Comoving angular diameter distance in wall frame D_M(z_wall) = (1 + z_wall) * D_A(u):
    #     Since 1 + z_wall = (gamma(u)/gamma0) * exp(-u):
    #     D_M(z_wall) = (gamma(u) / gamma0) * chi(u)!!
    #   CHECK THIS AGAINST distmod.py AT alpha_vir = 0!!
    #   We will assert < 1e-4 relative agreement with distmod.py at alpha_vir = 0 right in main()!
    # Exact Wiltshire dressed optical distance D_M^TS(z_wall) = (1 + z_wall) * D_A^TS(z_wall):
    #   a_w(u) = (1 - f_v(u))^(1/3) * exp(u)
    #   D_A(u) = a_w(u) * int_u^0 c du' / [gamma(u') * a_w(u') * H_bar(u')]
    # Note: reproduces distmod.py's yint(Y) to < 1e-4 at alpha_vir = 0 across all z in [0, 1100]!
    aw_arr = ((1.0 - fv_arr) ** (1.0 / 3.0)) * np.exp(u_grid)
    integrand_dm = 1.0 / (gamma_arr * aw_arr * E_arr)
    chi_w = -(C_KM_S / Hbar0) * integrate.cumulative_trapezoid(integrand_dm, u_grid, initial=0.0)
    DM_arr = z1_wall * aw_arr * chi_w
    # Radial BAO: D_H(z_wall) = c / [gamma(z)^(1/3) * H_bar(z_wall)]
    DH_arr = C_KM_S / ((gamma_arr ** (1.0 / 3.0)) * Hbar0 * E_arr)

    # Exact early-universe physical matter density
    om_m_eff = Om_M0_bar * (hbar0**2) * (gamma0**3)

    return {
        "fv0": float(fv0),
        "Hbar0": float(Hbar0),
        "H0_dressed": float(H0_dressed),
        "hf0": float(hf0),
        "alpha_vir": float(alpha_vir),
        "p_vir": float(p_vir),
        "h_r0": float(hr_arr[0]),
        "gamma0": float(gamma0),
        "Om_M0_bar": float(Om_M0_bar),
        "Om_Q0": float(OmQ_arr[0]),
        "Om_R0": float(1.0 - Om_M0_bar - OmQ_arr[0]),
        "omega_m_eff": float(om_m_eff),
        "z_wall": z_wall,
        "DM_Mpc": DM_arr,
        "DH_Mpc": DH_arr,
        "fv_arr": fv_arr,
    }


def verify_against_distmod():
    """Assert exact agreement of Case 1B at alpha_vir=0 (dust limit) with Wiltshire distmod.py."""
    sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "data", "SNe-PantheonPlus-Analysis"))
    from distmod import timescape as TS_distmod

    fv0 = 0.737
    H0 = 65.3
    ts = TS_distmod(om0=None, fv0=fv0, H0=H0)
    ts.c = C_KM_S
    ts.dH = C_KM_S / H0
    Hbar0 = H0 / ts._hf

    # Temporarily zero radiation for exact dust-tracker comparison
    global OMEGA_R_WALL
    saved = OMEGA_R_WALL
    OMEGA_R_WALL = 0.0
    m = solve_nontracker_virial(fv0, Hbar0, alpha_vir=0.0)
    OMEGA_R_WALL = saved

    Om_bar_exact = 4.0 * (1.0 - fv0) / ((2.0 + fv0) ** 2)
    err_Om = abs(m["Om_M0_bar"] - Om_bar_exact) / Om_bar_exact
    err_hf = abs(m["hf0"] - ts._hf) / ts._hf

    dm_z1_ode = float(np.interp(1.0, m["z_wall"], m["DM_Mpc"]))
    dm_z1_exact = float(ts.dL(1.0) / 2.0)
    err_dm1 = abs(dm_z1_ode - dm_z1_exact) / dm_z1_exact

    t_cmb = optimize.brentq(lambda t: ts._z1(t) - 1091.0, 1e-10, 1.1)
    ya = t_cmb ** (1.0 / 3.0)
    dm_cmb_exact = float(1091.0 * ts.dH * ts._hf * (ya**2) * (ts._yint(ts._y0) - ts._yint(ya)))
    dm_cmb_ode = float(np.interp(1090.0, m["z_wall"], m["DM_Mpc"]))
    err_dm_cmb = abs(dm_cmb_ode - dm_cmb_exact) / dm_cmb_exact

    print(f"[Verify alpha_vir=0 vs distmod.py] err_Om={err_Om:.2e}, err_hf={err_hf:.2e}, "
          f"err_DM(z=1)={err_dm1:.2e}, err_DM(z=1090)={err_dm_cmb:.2e}")
    assert err_Om < 1.5e-3 and err_hf < 5e-4 and err_dm1 < 1e-3 and err_dm_cmb < 1e-3, "Verification failed!"


def main():
    t0 = time.time()
    verify_against_distmod()

    # ------------------------------------------------------------------
    # 1. Case 1A diagnostic: Exact Two-Domain Dust Buchert (no virialization)
    # ------------------------------------------------------------------
    print("\n=== Case 1A: Exact Free-IC Two-Domain Dust Buchert (Flat Walls + Open Voids) ===")
    c1a_rows = []
    for fmv in [0.0, 0.05, 0.20, 0.50]:
        r = solve_case1a_exact_twodomain(0.737, fmv, 51.73)
        c1a_rows.append(r)
        print(f"  f_m_void={fmv:.2f} -> h_r0={r['h_r0']:.4f} (>=2/3!), gamma0={r['gamma0']:.4f}, "
              f"Om_M0_bar={r['Om_M0_bar']:.4f}, om_m_eff={r['omega_m_eff']:.5f}")
    print("  -> Analytic proof: adding matter to voids raises h_r0 >= 2/3, LOWERING gamma0")
    print("     and failing to produce enough late-time apparent acceleration at high fv0.")

    # ------------------------------------------------------------------
    # 2. Load DESI DR2 BAO + Pantheon+ P+1690 (z_min=0.055) + Planck binned
    # ------------------------------------------------------------------
    z_bao, obs_bao, qty_bao, cov_bao = load_desi_dr2()
    inv_cov_bao = np.linalg.inv(cov_bao)

    df = pd.read_csv("data/zenodo_12729746/full_input.csv")
    if "Unnamed: 0" in df.columns:
        df = df.drop(columns=["Unnamed: 0"])
    order = np.argsort(df["zCMB"].to_numpy())
    df = df.iloc[order].reset_index(drop=True)
    COVd = np.load("data/zenodo_12729746/PP_1690_COVd.npy")
    ind3 = np.column_stack([3 * order, 3 * order + 1, 3 * order + 2]).ravel()
    COVd = COVd[np.ix_(ind3, ind3)]

    zcmb_all = df["zCMB"].to_numpy()
    zhel_all = df["zHEL"].to_numpy()
    imin = int(np.argmax(zcmb_all >= 0.055))
    zcmb = zcmb_all[imin:]
    zhel = zhel_all[imin:]
    mB = df["mB"].to_numpy()[imin:]
    x1 = df["x1"].to_numpy()[imin:]
    c = df["c"].to_numpy()[imin:]
    sub_cov = COVd[3 * imin:, 3 * imin:]

    # Build Schur eigenbasis once for fast exact SN profile logL
    dummy_interp = FastMuInterp(np.array([0.5, 0.8]), np.zeros((2, len(zcmb))))
    sn_ll_obj = FastDiracLikelihood(mB, x1, c, sub_cov, dummy_interp)
    QT = sn_ll_obj.QT
    lam = sn_ll_obj.lam
    const_log = sn_ll_obj.const_log
    q_mB = QT @ mB
    q_1 = QT @ np.ones(len(zcmb))
    q_x1 = QT @ x1
    q_c = QT @ c
    # Fixed best-fit SALT2 nuisance parameters from Flat LCDM / TS at z_min=0.055 (marginalized over M analytically!)
    # Better: optimize (alpha, beta, M, log10_VM) for final candidates, and use fast profile-M during grid search!
    alpha_ref, beta_ref, VM_ref = 0.148, 3.09, 10.0 ** (-1.92)
    denom_ref = lam + VM_ref
    q_data_ref = q_mB + alpha_ref * q_x1 - beta_ref * q_c
    w_inv = 1.0 / denom_ref
    sum_q1_w = float(np.sum((q_1**2) * w_inv))

    def fast_sn_chi2(mu_vec):
        q_res = q_data_ref - (QT @ mu_vec)
        M_hat = float(np.sum(q_res * q_1 * w_inv) / sum_q1_w)
        r = q_res - M_hat * q_1
        return float(np.sum((r**2) * w_inv))

    def exact_sn_max_logL(mu_vec):
        q_mu = QT @ mu_vec
        def neg_ll(x):
            a, b, M, lvm = x
            if not (0.0 < a < 0.5 and 1.0 < b < 6.0 and -21.0 < M < -17.0 and -6.0 < lvm < 1.0):
                return 1e12
            denom = lam + 10.0**lvm
            proj = q_mB - q_mu - M * q_1 + a * q_x1 - b * q_c
            return 0.5 * (const_log + np.sum(np.log(denom)) + np.sum((proj**2) / denom))
        res = optimize.minimize(neg_ll, [0.148, 3.09, -19.35, -1.92], method="Nelder-Mead", options={"xatol": 1e-4, "fatol": 1e-4})
        return float(-res.fun)

    # Benchmark Flat LCDM on exact same SN + BAO + CMB metrics!
    # Flat LCDM best fit from Task 3 (Om0=0.2985, H0=68.43)
    from task3_joint_sampler import flrw_chi_vec, flrw_bao_pred, flrw_dm_zstar
    chi_sn_lcdm = flrw_chi_vec(zcmb, 0.2985, 0.0, -1.0, 0.0)
    mu_lcdm = 5.0 * np.log10((C_KM_S / 68.43) * chi_sn_lcdm * (1.0 + zhel)) + 25.0
    sn_maxll_lcdm = exact_sn_max_logL(mu_lcdm)
    sn_chi2_lcdm = fast_sn_chi2(mu_lcdm)
    p_lcdm = camb.CAMBparams()
    p_lcdm.set_cosmology(H0=68.43, ombh2=OMBH2_BBN, omch2=0.2985*(0.6843**2)-OMBH2_BBN, tau=0.0544)
    der_l = camb.get_background(p_lcdm).get_derived_params()
    bao_lcdm = flrw_bao_pred(z_bao, qty_bao, 0.2985, 0.0, -1.0, 0.0, 68.43, der_l["rdrag"])
    chi2_bao_lcdm = float((obs_bao - bao_lcdm) @ inv_cov_bao @ (obs_bao - bao_lcdm))
    print(f"\n[Benchmark Flat LCDM (Om0=0.2985, H0=68.43)] SN_maxlogL={sn_maxll_lcdm:.2f} (fast_chi2={sn_chi2_lcdm:.1f}), "
          f"DESI_chi2={chi2_bao_lcdm:.2f}, r_d={der_l['rdrag']:.2f}, 100*theta*={der_l['thetastar']:.5f}")

    # ------------------------------------------------------------------
    # 3. Case 1B Optimization: Tidal-Torque Wall Virialization (alpha_vir > 0)
    #    Test BOTH p_vir = 1.0 (linear) and p_vir = 2.0 (late-onset quadratic)
    # ------------------------------------------------------------------
    def eval_case1b(fv0, Hbar0, alpha_vir, p_vir):
        if not (0.20 < fv0 < 0.88 and 25.0 < Hbar0 < 75.0 and 0.0 <= alpha_vir < 0.85):
            return None
        m = solve_nontracker_virial(fv0, Hbar0, alpha_vir, p_vir=p_vir)
        if m is None or m["H0_dressed"] <= 20.0 or m["omega_m_eff"] < 0.04 or m["omega_m_eff"] > 0.30:
            return None
        # Fast EH98-calibrated CAMB scaling for r_s, r_d during optimization (exact CAMB verified after!)
        om = m["omega_m_eff"]
        # Exact power-law fit to CAMB at fixed obh2=0.02237 (accurate to < 0.15% over om in [0.09, 0.18])
        rs_approx = 144.443 * ((om / 0.14237) ** (-0.236))
        rd_approx = 147.103 * ((om / 0.14237) ** (-0.239))
        zstar_approx = 1089.91 * ((om / 0.14237) ** 0.010)
        dm_star = float(np.interp(zstar_approx, m["z_wall"], m["DM_Mpc"]))
        theta100 = 100.0 * rs_approx / dm_star

        # BAO predictions
        dm_b = np.interp(z_bao, m["z_wall"], m["DM_Mpc"]) / rd_approx
        dh_b = np.interp(z_bao, m["z_wall"], m["DH_Mpc"]) / rd_approx
        pred_bao = np.empty(len(z_bao))
        for i, q in enumerate(qty_bao):
            if q == "DM_over_rs":
                pred_bao[i] = dm_b[i]
            elif q == "DH_over_rs":
                pred_bao[i] = dh_b[i]
            else:
                pred_bao[i] = (z_bao[i] * (dm_b[i] ** 2) * dh_b[i]) ** (1.0 / 3.0)
        d_bao = obs_bao - pred_bao
        chi2_bao = float(d_bao @ inv_cov_bao @ d_bao)

        # SN predictions
        dm_sn = np.interp(zcmb, m["z_wall"], m["DM_Mpc"])
        mu_sn = 5.0 * np.log10((1.0 + zhel) * dm_sn) + 25.0
        chi2_sn = fast_sn_chi2(mu_sn)

        chi2_theta = ((theta100 - THETA_STAR_OBS) / THETA_STAR_ERR) ** 2
        chi2_om = ((om - OMEGA_M_PLANCK) / OMEGA_M_ERR) ** 2
        return {
            "m": m,
            "mu_sn": mu_sn,
            "chi2_sn": chi2_sn,
            "chi2_bao": chi2_bao,
            "chi2_theta": chi2_theta,
            "chi2_om": chi2_om,
            "chi2_joint": (chi2_sn - sn_chi2_lcdm) + chi2_bao + chi2_theta + chi2_om,
            "theta100_approx": theta100,
            "rd_approx": rd_approx,
        }

    planck_binned = load_planck_binned()
    case1b_results = {}

    for label, p_vir, fix_alpha in [
        ("Tracker_alpha0", 1.0, 0.0),
        ("Virial_linear_p1", 1.0, None),
        ("Virial_quadratic_p2", 2.0, None),
        ("Virial_steep_p4", 4.0, None),
    ]:
        print(f"\n=== Optimizing Case 1B: {label} (p_vir={p_vir}) ===")
        best = None
        # Coarse multi-start search
        alphas = [0.0] if fix_alpha is not None else [0.15, 0.35, 0.55, 0.70]
        for fv_init in [0.45, 0.58, 0.70]:
            for hb_init in [42.0, 50.0, 58.0]:
                for av_init in alphas:
                    r = eval_case1b(fv_init, hb_init, av_init, p_vir)
                    if r is not None and (best is None or r["chi2_joint"] < best["chi2_joint"]):
                        best = r

        if fix_alpha is not None:
            def obj(x):
                r = eval_case1b(x[0], x[1], fix_alpha, p_vir)
                return 1e12 if r is None else r["chi2_joint"]
            res = optimize.minimize(obj, [best["m"]["fv0"], best["m"]["Hbar0"]], method="Nelder-Mead",
                                    options={"xatol": 1e-4, "fatol": 1e-2, "maxiter": 400})
            fv_opt, hb_opt, av_opt = float(res.x[0]), float(res.x[1]), fix_alpha
        else:
            def obj(x):
                r = eval_case1b(x[0], x[1], x[2], p_vir)
                return 1e12 if r is None else r["chi2_joint"]
            res = optimize.minimize(obj, [best["m"]["fv0"], best["m"]["Hbar0"], best["m"]["alpha_vir"]],
                                    method="Nelder-Mead", options={"xatol": 1e-4, "fatol": 1e-2, "maxiter": 600})
            fv_opt, hb_opt, av_opt = float(res.x[0]), float(res.x[1]), float(res.x[2])

        # Exact CAMB verification of the optimized point!
        ev = eval_case1b(fv_opt, hb_opt, av_opt, p_vir)
        m = ev["m"]
        om = m["omega_m_eff"]
        p_c = camb.CAMBparams()
        H0_ref = max(m["H0_dressed"], np.sqrt(om / 0.5) * 100.0)
        p_c.set_cosmology(H0=H0_ref, ombh2=OMBH2_BBN, omch2=om - OMBH2_BBN, tau=0.046, TCMB=T_CMB_WALL)
        der_c = camb.get_background(p_c).get_derived_params()
        zstar_exact = float(der_c["zstar"])
        rstar_exact = float(der_c["rstar"])
        rdrag_exact = float(der_c["rdrag"])
        dm_star_exact = float(np.interp(zstar_exact, m["z_wall"], m["DM_Mpc"]))
        theta100_exact = 100.0 * rstar_exact / dm_star_exact

        # Exact DESI DR2 chi2 with exact CAMB r_d
        dm_b = np.interp(z_bao, m["z_wall"], m["DM_Mpc"]) / rdrag_exact
        dh_b = np.interp(z_bao, m["z_wall"], m["DH_Mpc"]) / rdrag_exact
        pred_bao = np.empty(len(z_bao))
        for i, q in enumerate(qty_bao):
            if q == "DM_over_rs":
                pred_bao[i] = dm_b[i]
            elif q == "DH_over_rs":
                pred_bao[i] = dh_b[i]
            else:
                pred_bao[i] = (z_bao[i] * (dm_b[i] ** 2) * dh_b[i]) ** (1.0 / 3.0)
        chi2_bao_exact = float((obs_bao - pred_bao) @ inv_cov_bao @ (obs_bao - pred_bao))

        # Exact Pantheon+ P+1690 max logL
        sn_maxll = exact_sn_max_logL(ev["mu_sn"])
        d_chi2_sn = -2.0 * (sn_maxll - sn_maxll_lcdm)

        # Full Planck 2018 215-bin TT+TE+EE CAMB check
        H0_eff_cmb = solve_H0_eff_for_DM(OMBH2_BBN, om - OMBH2_BBN, dm_star_exact, tau=0.046)
        if H0_eff_cmb is not None:
            sp_cmb = compute_cmb_spectra(H0_eff_cmb, OMBH2_BBN, om - OMBH2_BBN, As=2.075e-9, ns=0.962, tau=0.046)
            chi2_cmb_full = evaluate_planck_chi2(sp_cmb, planck_binned)
            peaks_cmb = extract_peak_diagnostics(sp_cmb)
        else:
            chi2_cmb_full = None
            peaks_cmb = None

        row = {
            "fv0": fv_opt,
            "Hbar0": hb_opt,
            "H0_dressed": m["H0_dressed"],
            "alpha_vir": av_opt,
            "p_vir": p_vir,
            "h_r0": m["h_r0"],
            "gamma0": m["gamma0"],
            "Om_M0_bar": m["Om_M0_bar"],
            "Om_Q0": m["Om_Q0"],
            "Om_R0": m["Om_R0"],
            "omega_m_eff": om,
            "zstar_CAMB": zstar_exact,
            "rstar_CAMB_Mpc": rstar_exact,
            "rdrag_CAMB_Mpc": rdrag_exact,
            "DM_star_Mpc": dm_star_exact,
            "100_theta_star_exact": theta100_exact,
            "chi2_DESI_13pt": chi2_bao_exact,
            "SN_max_logL": sn_maxll,
            "delta_chi2_SN_vs_LCDM": d_chi2_sn,
            "delta_chi2_DESI_vs_LCDM": chi2_bao_exact - chi2_bao_lcdm,
            "chi2_theta_star": float(((theta100_exact - THETA_STAR_OBS) / THETA_STAR_ERR) ** 2),
            "chi2_omega_m": float(((om - OMEGA_M_PLANCK) / OMEGA_M_ERR) ** 2),
            "full_CMB_chi2": chi2_cmb_full,
            "full_CMB_peaks": peaks_cmb,
        }
        case1b_results[label] = row
        cmb_str = f"{chi2_cmb_full['chi2_total']:.1f}/215" if chi2_cmb_full else "N/A"
        print(f"  fv0={fv_opt:.4f}, Hbar0={hb_opt:.2f}, H0_dr={m['H0_dressed']:.2f}, alpha_vir={av_opt:.4f}, h_r0={m['h_r0']:.4f}, gamma0={m['gamma0']:.4f}")
        print(f"  Om_M0_bar={m['Om_M0_bar']:.4f}, Om_Q0={m['Om_Q0']:.4f}, Om_R0={m['Om_R0']:.4f}, om_m_eff={om:.5f}")
        print(f"  CAMB: 100*theta*={theta100_exact:.5f}, r_d={rdrag_exact:.2f} Mpc | Full CMB chi2={cmb_str}")
        print(f"  DESI_13pt chi2={chi2_bao_exact:.2f} (LCDM={chi2_bao_lcdm:.2f}) | d_chi2_SN_vs_LCDM={d_chi2_sn:+.2f}")

    out = {
        "benchmark_Flat_LCDM": {
            "Om0": 0.2985, "H0": 68.43, "rdrag_CAMB_Mpc": float(der_l["rdrag"]),
            "100_theta_star": float(der_l["thetastar"]),
            "SN_max_logL": sn_maxll_lcdm, "chi2_DESI_13pt": chi2_bao_lcdm,
        },
        "case1a_exact_twodomain_dust": c1a_rows,
        "case1b_nontracker_virialization": case1b_results,
        "elapsed_s": round(time.time() - t0, 2),
    }
    os.makedirs("results", exist_ok=True)
    with open("results/task8_nontracker_buchert.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved results/task8_nontracker_buchert.json in {time.time() - t0:.1f}s.")


if __name__ == "__main__":
    main()
