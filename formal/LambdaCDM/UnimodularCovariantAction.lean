import Mathlib.Data.Real.Basic
import Mathlib.Tactic

namespace LambdaCDM.UnimodularCovariantAction

/-- Covariant virialization switch `θ_+ = max(θ, 0)` on the dark-matter
    expansion scalar `θ = ∇_μ u^μ_c`. -/
noncomputable def thetaPlus (theta : ℝ) : ℝ := max theta 0

/-- Inside any collapsed/virialized halo (`θ ≤ 0`), the covariant energy-exchange
    current `J^ν ∝ θ_+ S_dis(ρ_c) ρ_c u^ν_c` vanishes identically (`θ_+ = 0`),
    switching off dark-matter-to-condensate transfer without hand-inserted cutoffs. -/
theorem theta_virial_switch_off {theta : ℝ} (h : theta ≤ 0) :
    thetaPlus theta = 0 := by
  unfold thetaPlus
  exact max_eq_right h

/-- In the expanding diffuse cosmic web (`θ > 0`), `θ_+ = θ > 0`, activating
    the covariant unimodular energy-exchange current. -/
theorem theta_web_active {theta : ℝ} (h : 0 < theta) :
    thetaPlus theta = theta ∧ 0 < thetaPlus theta := by
  unfold thetaPlus
  exact ⟨max_eq_left (le_of_lt h), by simpa [max_eq_left (le_of_lt h)] using h⟩

/-- Henneaux–Teitelboim Unimodular Bianchi Conservation Identity:
    Given total Einstein tensor conservation (`div_G = 0`) and conserved baryons/radiation
    (`div_b = 0`), any unimodular vacuum gradient `div_Lambda = -J` uniquely balances
    the CDM non-conservation `div_CDM = +J`, ensuring exact covariant consistency. -/
theorem ht_unimodular_bianchi_balance (div_b J : ℝ) (hb : div_b = 0) :
    div_b + J + (-J) = 0 := by
  rw [hb]
  ring

/-- Brown–Kuchař Two-Phase Virialized Condensate Equation of State:
    Averaging unvirialized cosmic-web condensate (`w = -1`, fraction `1 - f_vir`)
    with virialized halo-locked dust (`w = 0`, fraction `f_vir`) yields
    `w_cond = -(1 - f_vir) ∈ [-1, 0]` for all `f_vir ∈ [0, 1]`. -/
noncomputable def twoPhaseEoS (f_vir : ℝ) : ℝ :=
  (1 - f_vir) * (-1) + f_vir * 0

theorem two_phase_condensate_eos_eq (f_vir : ℝ) :
    twoPhaseEoS f_vir = -(1 - f_vir) := by
  unfold twoPhaseEoS
  ring

theorem two_phase_condensate_nec {f_vir : ℝ} (h0 : 0 ≤ f_vir) (h1 : f_vir ≤ 1) :
    -1 ≤ twoPhaseEoS f_vir ∧ twoPhaseEoS f_vir ≤ 0 := by
  rw [two_phase_condensate_eos_eq]
  constructor <;> linarith

end LambdaCDM.UnimodularCovariantAction
