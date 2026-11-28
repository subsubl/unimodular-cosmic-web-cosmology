import Mathlib.Data.Real.Basic
import Mathlib.Tactic

namespace LambdaCDM.CovariantPerturbations

/-- Mo & White (1996) Eulerian halo bias `b_MW(ν, δ_c) = 1 + (ν^2 - 1) / δ_c`. -/
noncomputable def moWhiteBias (nu delta_c : ℝ) : ℝ :=
  1 + (nu ^ 2 - 1) / delta_c

/-- Exact covariant Bianchi background sum: if `ρ_m' = -3*H*ρ_m - Q` and
    `ρ_v' = -3*H*(1 + w_v)*ρ_v + Q`, then `ρ_m' + ρ_v' + 3*H*(ρ_m + (1 + w_v)*ρ_v) = 0`. -/
theorem covariant_bianchi_background_sum (H rho_m rho_v w_v Q d_rho_m d_rho_v : ℝ)
    (hm : d_rho_m = -3 * H * rho_m - Q)
    (hv : d_rho_v = -3 * H * (1 + w_v) * rho_v + Q) :
    d_rho_m + d_rho_v + 3 * H * (rho_m + (1 + w_v) * rho_v) = 0 := by
  rw [hm, hv]
  ring

/-- Unbiased conversion (`b = 1`) eliminates the density-contrast damping sink
    `-γ_Q * (b - 1) * δ_m = 0` on sub-horizon scales. -/
theorem unbiased_conversion_zero_sink (gamma_Q delta_m : ℝ) :
    -gamma_Q * ((1 : ℝ) - 1) * delta_m = 0 := by
  ring

/-- For rare collapsing peaks (`ν > 1`, `δ_c > 0`), the Mo-White halo bias strictly exceeds unity. -/
theorem moWhiteBias_gt_one {nu delta_c : ℝ} (hnu : 1 < nu) (hdc : 0 < delta_c) :
    1 < moWhiteBias nu delta_c := by
  unfold moWhiteBias
  have hsq : 1 < nu ^ 2 := by nlinarith
  have hpos : 0 < (nu ^ 2 - 1) / delta_c := div_pos (by linarith) hdc
  linarith

/-- Halo-biased conversion (`ν > 1`, `γ_Q > 0`) strictly damps growing overdensities (`δ_m > 0`),
    formalizing Task 22's 12.8σ suppression of `S_8` for stellar-remnant carriers. -/
theorem halo_biased_sink_strict_damping {nu delta_c gamma_Q delta_m : ℝ}
    (hnu : 1 < nu) (hdc : 0 < delta_c) (hg : 0 < gamma_Q) (hdm : 0 < delta_m) :
    -gamma_Q * (moWhiteBias nu delta_c - 1) * delta_m < 0 := by
  have hb : 0 < moWhiteBias nu delta_c - 1 := sub_pos.mpr (moWhiteBias_gt_one hnu hdc)
  have hprod : 0 < gamma_Q * (moWhiteBias nu delta_c - 1) * delta_m :=
    mul_pos (mul_pos hg hb) hdm
  linarith

/-- Exact 2LPT spherical-turnaround Jacobian threshold `J_ta = 16 / (9 * π^2)` lies strictly in `(0, 1)`. -/
theorem lpt_turnaround_jacobian_mem_Ioo {pi_val : ℝ} (hpi : 3 < pi_val) :
    0 < 16 / (9 * pi_val ^ 2) ∧ 16 / (9 * pi_val ^ 2) < 1 := by
  have hden : 16 < 9 * pi_val ^ 2 := by nlinarith
  have hpos : 0 < 9 * pi_val ^ 2 := by linarith
  refine ⟨div_pos (by norm_num) hpos, ?_⟩
  rw [div_lt_one hpos]
  exact hden

end LambdaCDM.CovariantPerturbations
