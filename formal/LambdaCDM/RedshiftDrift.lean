import Mathlib.Tactic

/-!
# Sandage–Loeb Redshift Drift Kinematics (Task 19B Forecasts)

Formalizes the exact FLRW redshift-drift relations used in the ELT/ANDES
20-year velocity shift forecast (`src/task19_uncertainties_and_forecasts.py`).
-/

namespace LambdaCDM.RedshiftDrift

noncomputable def zDot (H0 z E : ℝ) : ℝ := H0 * ((1 + z) - E)

noncomputable def deltaV (c dt H0 z E : ℝ) : ℝ := c * dt * H0 * (1 - E / (1 + z))

theorem deltaV_eq_c_dt_zDot_div {c dt H0 z E : ℝ} (hz : 1 + z ≠ 0) :
    deltaV c dt H0 z E = c * dt * zDot H0 z E / (1 + z) := by
  unfold deltaV zDot
  field_simp [hz]

theorem deltaV_pos_iff {c dt H0 z E : ℝ}
    (hc : 0 < c) (hdt : 0 < dt) (hH0 : 0 < H0) (hz : 0 < 1 + z) :
    0 < deltaV c dt H0 z E ↔ E < 1 + z := by
  unfold deltaV
  have hpref : 0 < c * dt * H0 := mul_pos (mul_pos hc hdt) hH0
  constructor
  · intro hpos
    have hfac : 0 < 1 - E / (1 + z) := by
      nlinarith
    have hlt : E / (1 + z) < 1 := by linarith
    exact (div_lt_one hz).mp hlt
  · intro hlt
    have hdiv : E / (1 + z) < 1 := (div_lt_one hz).mpr hlt
    have hfac : 0 < 1 - E / (1 + z) := by linarith
    exact mul_pos hpref hfac

theorem deltaV_eq_zero_iff {c dt H0 z E : ℝ}
    (hc : 0 < c) (hdt : 0 < dt) (hH0 : 0 < H0) (hz : 0 < 1 + z) :
    deltaV c dt H0 z E = 0 ↔ E = 1 + z := by
  unfold deltaV
  have hpref : c * dt * H0 ≠ 0 := mul_ne_zero (mul_ne_zero hc.ne' hdt.ne') hH0.ne'
  constructor
  · intro hzero
    rcases mul_eq_zero.mp hzero with hp | hf
    · exact False.elim (hpref hp)
    · have hdiv : E / (1 + z) = 1 := by linarith
      exact (div_eq_one_iff_eq hz.ne').mp hdiv
  · intro heq
    rw [heq, div_self hz.ne', sub_self, mul_zero]

end LambdaCDM.RedshiftDrift
