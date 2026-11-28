import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv
import Mathlib.Analysis.Real.Pi.Bounds
import Mathlib.Tactic

/-!
# Exact GR Lemaître–Tolman–Bondi (LTB) Spherical Collapse & Turnaround (Task 18)

Formalizes the parametric GR LTB closed-shell cycloid solution `(R(θ), t(θ))`:
* Exact real-calculus derivatives `dR/dθ` and `dt/dθ`
* Exact Einstein Hamiltonian constraint `Rdot^2 = 2GM/R - 2GM/R_ta`
* Exact turnaround decoupling `Rdot = 0 => k_loc = 3 (H_loc / H_bar) = 0` at `θ = π`
* Exact turnaround overdensity `1 + δ_ta = 9 π^2 / 16` with `4.55 < δ_ta < 4.56`
-/

namespace LambdaCDM.GRTurnaroundLTB

noncomputable def R_ltb (R_ta θ : ℝ) : ℝ := (R_ta / 2) * (1 - Real.cos θ)

noncomputable def t_ltb (t_ta θ : ℝ) : ℝ := (t_ta / Real.pi) * (θ - Real.sin θ)

noncomputable def Rdot_ltb (R_ta t_ta θ : ℝ) : ℝ :=
  (Real.pi * R_ta / (2 * t_ta)) * Real.sin θ / (1 - Real.cos θ)

theorem hasDerivAt_R_ltb (R_ta θ : ℝ) :
    HasDerivAt (R_ltb R_ta) ((R_ta / 2) * Real.sin θ) θ := by
  unfold R_ltb
  have h1 : HasDerivAt (fun x : ℝ => (1 : ℝ) - Real.cos x) (0 - (-Real.sin θ)) θ :=
    (hasDerivAt_const θ (1 : ℝ)).sub (Real.hasDerivAt_cos θ)
  have h2 := h1.const_mul (R_ta / 2)
  convert h2 using 1
  ring

theorem hasDerivAt_t_ltb (t_ta θ : ℝ) :
    HasDerivAt (t_ltb t_ta) ((t_ta / Real.pi) * (1 - Real.cos θ)) θ := by
  unfold t_ltb
  have h1 : HasDerivAt (fun x : ℝ => x - Real.sin x) (1 - Real.cos θ) θ :=
    (hasDerivAt_id θ).sub (Real.hasDerivAt_sin θ)
  exact h1.const_mul (t_ta / Real.pi)

theorem Rdot_eq_ratio_derivs {R_ta t_ta θ : ℝ}
    (ht : t_ta ≠ 0) (hc : 1 - Real.cos θ ≠ 0) :
    Rdot_ltb R_ta t_ta θ = ((R_ta / 2) * Real.sin θ) / ((t_ta / Real.pi) * (1 - Real.cos θ)) := by
  unfold Rdot_ltb
  have hpi : Real.pi ≠ 0 := Real.pi_ne_zero
  field_simp [ht, hc, hpi]

/-- Exact GR Hamiltonian constraint `Rdot^2 = 2GM/R - 2GM/R_ta` along the closed LTB cycloid. -/
theorem ltb_hamiltonian_constraint {R_ta t_ta G M θ : ℝ}
    (hR : R_ta ≠ 0) (ht : t_ta ≠ 0) (hc : 1 - Real.cos θ ≠ 0)
    (hkepler : R_ta ^ 3 = 8 * G * M * t_ta ^ 2 / Real.pi ^ 2) :
    (Rdot_ltb R_ta t_ta θ) ^ 2 = 2 * G * M / R_ltb R_ta θ - 2 * G * M / R_ta := by
  unfold Rdot_ltb R_ltb
  have hpi : Real.pi ≠ 0 := Real.pi_ne_zero
  have hGM : 2 * G * M = Real.pi ^ 2 * R_ta ^ 3 / (4 * t_ta ^ 2) := by
    field_simp [hpi] at hkepler ⊢
    linarith
  rw [hGM]
  have hsin : Real.sin θ ^ 2 = 1 - Real.cos θ ^ 2 := Real.sin_sq θ
  field_simp [hR, ht, hc, hpi]
  nlinarith [hsin]

/-- At turnaround `θ = π`, `R = R_ta`, `t = t_ta`, `Rdot = 0`, and local coupling `k_loc = 0`. -/
theorem ltb_turnaround_decoupling (R_ta t_ta H_bar : ℝ) :
    R_ltb R_ta Real.pi = R_ta ∧
    t_ltb t_ta Real.pi = t_ta ∧
    Rdot_ltb R_ta t_ta Real.pi = 0 ∧
    3 * (Rdot_ltb R_ta t_ta Real.pi / R_ltb R_ta Real.pi) / H_bar = 0 := by
  unfold R_ltb t_ltb Rdot_ltb
  have hpi : Real.pi ≠ 0 := Real.pi_ne_zero
  simp only [Real.cos_pi, Real.sin_pi]
  refine ⟨?_, ?_, ?_, ?_⟩
  · ring
  · field_simp [hpi]
    ring
  · ring
  · ring

/-- Exact GR turnaround density contrast ratio `(R_bg / R_ta)^3 = 9 π^2 / 16`. -/
theorem ltb_turnaround_overdensity {R_ta R_bg G M t_ta : ℝ}
    (hGMt : G * M * t_ta ^ 2 ≠ 0)
    (h_ta : R_ta ^ 3 = 8 * G * M * t_ta ^ 2 / Real.pi ^ 2)
    (h_bg : R_bg ^ 3 = 9 * G * M * t_ta ^ 2 / 2) :
    (R_bg / R_ta) ^ 3 = 9 * Real.pi ^ 2 / 16 := by
  have hpi : Real.pi ≠ 0 := Real.pi_ne_zero
  have hG : G ≠ 0 := fun h => hGMt (by simp [h])
  have hM : M ≠ 0 := fun h => hGMt (by simp [h])
  have ht : t_ta ≠ 0 := fun h => hGMt (by simp [h])
  rw [div_pow, h_bg, h_ta]
  field_simp [hpi, hG, hM, ht]
  ring

/-- Rigorous analytical bracket `4.55 < 9 π^2 / 16 - 1 < 4.56` matching LTB Task 18 (`4.558`). -/
theorem ltb_delta_ta_bounds :
    (455 : ℝ) / 100 < 9 * Real.pi ^ 2 / 16 - 1 ∧
    9 * Real.pi ^ 2 / 16 - 1 < (456 : ℝ) / 100 := by
  have hlo : (31415 : ℝ) / 10000 < Real.pi := by
    have := Real.pi_gt_d4
    norm_num at this ⊢
    exact this
  have hhi : Real.pi < (31416 : ℝ) / 10000 := by
    have := Real.pi_lt_d4
    norm_num at this ⊢
    exact this
  have hsq_lo : ((31415 : ℝ) / 10000) ^ 2 < Real.pi ^ 2 := by nlinarith
  have hsq_hi : Real.pi ^ 2 < ((31416 : ℝ) / 10000) ^ 2 := by nlinarith
  constructor <;> linarith

end LambdaCDM.GRTurnaroundLTB
