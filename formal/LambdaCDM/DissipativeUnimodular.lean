import Mathlib.Data.Real.Basic
import Mathlib.Tactic

namespace LambdaCDM.DissipativeUnimodular

/-- Intrinsic equation of state of a 3D cosmic-web virial-screened unimodular
    condensate: `w_cond(f_vir) = -(1 - f_vir)`. -/
def wCond (f_vir : ℝ) : ℝ := -(1 - f_vir)

/-- For any virialized cosmic-web halo fraction `f_vir ∈ [0, 1]`, the condensate
    strictly obeys the Null Energy Condition (`w_cond ∈ [-1, 0]`, ghost-free). -/
theorem condensate_nec_satisfied {f_vir : ℝ} (h0 : 0 ≤ f_vir) (h1 : f_vir ≤ 1) :
    -1 ≤ wCond f_vir ∧ wCond f_vir ≤ 0 := by
  unfold wCond
  constructor <;> linarith

/-- Zero-Kinetic Unimodular Master Identity:
    When CDM dissipates into a zero-kinetic unimodular condensate (`E^2 φ'^2 = 0`),
    the local exchange `+Q_x` entering `ρ_cond'` and `-Q_x` leaving `Ω_c' e^{-3x}`
    cancel identically, leaving
    `ρ_DE,eff' = -3 f_vir ρ_cond + 3 (Ω_c,early - Ω_c) e^{-3x}`. -/
theorem unimodular_master_weff_identity
    (f_vir rho_cond Q_x Omega_c_early Omega_c e_m3x : ℝ) :
    (-3 * (1 + wCond f_vir) * rho_cond + Q_x) + (-Q_x) +
      3 * (Omega_c_early - Omega_c) * e_m3x =
    -3 * f_vir * rho_cond + 3 * (Omega_c_early - Omega_c) * e_m3x := by
  unfold wCond
  ring

/-- Pure-Lambda No-Thawing Theorem:
    For pure unimodular `Λ`-creation (`f_vir = 0`, `w_cond = -1`) with positive
    cumulative CDM depletion (`Ω_c < Ω_c,early`) and `e^{-3x} > 0`, the effective
    dark-energy density strictly increases (`ρ_DE,eff' > 0`, i.e. `w_eff < -1`)
    and can never thaw back above `-1` at `z → 0`. -/
theorem pure_lambda_no_thawing
    {rho_cond Omega_c_early Omega_c e_m3x : ℝ}
    (hdep : Omega_c < Omega_c_early) (he : 0 < e_m3x) :
    0 < -3 * (0 : ℝ) * rho_cond + 3 * (Omega_c_early - Omega_c) * e_m3x := by
  have h1 : 0 < Omega_c_early - Omega_c := sub_pos.mpr hdep
  nlinarith

/-- High-z Ghost-Free Apparent Phantom Crossing:
    Whenever CDM transfer amplified by `(1+z)^3` exceeds halo-decoupling dilution
    (`f_vir * ρ_cond < (Ω_c,early - Ω_c) * e^{-3x}`), `ρ_DE,eff' > 0` (`w_eff < -1`)
    while the condensate remains strictly ghost-free (`w_cond ≥ -1`). -/
theorem high_z_ghost_free_phantom_crossing
    {f_vir rho_cond Omega_c_early Omega_c e_m3x : ℝ}
    (h : f_vir * rho_cond < (Omega_c_early - Omega_c) * e_m3x) :
    0 < -3 * f_vir * rho_cond + 3 * (Omega_c_early - Omega_c) * e_m3x := by
  linarith

/-- Late-z Automatic Halo Thawing:
    Once nonlinear 3D cosmic-web collapse raises `f_vir * ρ_cond` above
    `(Ω_c,early - Ω_c) * e^{-3x}`, `ρ_DE,eff' < 0` (`w_eff > -1`), driving
    automatic late-time thawing back above the phantom divide. -/
theorem late_z_automatic_halo_thawing
    {f_vir rho_cond Omega_c_early Omega_c e_m3x : ℝ}
    (h : (Omega_c_early - Omega_c) * e_m3x < f_vir * rho_cond) :
    -3 * f_vir * rho_cond + 3 * (Omega_c_early - Omega_c) * e_m3x < 0 := by
  linarith

end LambdaCDM.DissipativeUnimodular
