import Mathlib.Data.Real.Basic
import Mathlib.Tactic

namespace LambdaCDM.KessenceNoGo

/-- Sound speed squared `c_s^2 = L_X / (L_X + 2 X L_XX)` for `P(X, φ) = X + α X^2 - V(φ)`,
    where `L_X = 1 + 2 α X` and `L_XX = 2 α`. -/
noncomputable def kessenceCs2 (alpha X : ℝ) : ℝ :=
  (1 + 2 * alpha * X) / (1 + 6 * alpha * X)

/-- For any `α ≥ 0` and `X ≥ 0`, `P(X, φ) = X + α X^2 - V(φ)` is strictly causal
    and gradient-stable (`1/3 ≤ c_s^2 ≤ 1`). -/
theorem kessence_causal_and_stable {alpha X : ℝ} (ha : 0 ≤ alpha) (hX : 0 ≤ X) :
    (1 / 3 : ℝ) ≤ kessenceCs2 alpha X ∧ kessenceCs2 alpha X ≤ 1 := by
  unfold kessenceCs2
  have haX : 0 ≤ alpha * X := mul_nonneg ha hX
  have hden : 0 < 1 + 6 * alpha * X := by linarith
  constructor
  · rw [div_le_div_iff₀ (by norm_num) hden]
    linarith
  · rw [div_le_one hden]
    linarith

/-- Ghost-free Null Energy Condition for general `P(X, φ)`:
    `ρ + p = 2 X L_X = 2 X (1 + 2 α X) ≥ 0` whenever `α ≥ 0, X ≥ 0`. -/
theorem kessence_nec {alpha X : ℝ} (ha : 0 ≤ alpha) (hX : 0 ≤ X) :
    0 ≤ 2 * X * (1 + 2 * alpha * X) := by
  have h1 : 0 ≤ 1 + 2 * alpha * X := by nlinarith
  positivity

/-- Generalized `P(X, φ)` Phantom-Crossing Identity:
    In the effective dark-energy density `ρ_DE,eff`, the CDM exchange `+Q_x` and `-Q_x`
    cancel identically, leaving `ρ_DE,eff' = -6 X L_X + 3 (Ω_c,early - Ω_c) e^{-3x}`. -/
theorem pxphi_effective_phantom_identity
    (X L_X Q_x Omega_c_early Omega_c e_m3x : ℝ) :
    (-6 * X * L_X + Q_x) + (-Q_x) + 3 * (Omega_c_early - Omega_c) * e_m3x =
      -6 * X * L_X + 3 * (Omega_c_early - Omega_c) * e_m3x := by
  ring

/-- `P(X, φ)` Kinetic Obstruction: whenever the scalar kinetic flux `2 X L_X`
    exceeds the redshift-amplified CDM depletion `(Ω_c,early - Ω_c) e^{-3x}`,
    the effective dark energy cannot cross the phantom divide (`ρ_DE,eff' ≤ 0`, `w_eff ≥ -1`). -/
theorem pxphi_kinetic_obstruction
    {X L_X Omega_c_early Omega_c e_m3x : ℝ}
    (h : (Omega_c_early - Omega_c) * e_m3x ≤ 2 * X * L_X) :
    -6 * X * L_X + 3 * (Omega_c_early - Omega_c) * e_m3x ≤ 0 := by
  linarith

end LambdaCDM.KessenceNoGo
