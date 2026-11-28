import Mathlib.Tactic

/-!
# Virialization-Decoupled Cosmologically Coupled Black Holes (PS-VD-CCBH)

Formalizes core physical invariants proved in Tasks 11–18:
* Null Energy Condition (`k_eff in [0, 3]` and `w_BH in [-1, 0]`, zero phantom ghosts)
* Exact decoupling inside virialized hosts (`H_loc = 0 => k_loc = 0, dlnM/dt = 0, dPb/dt = 0`)
* Exact spatial flatness closure from `C_xi` normalization
* High-z Pop III/JWST baryon survival (`> 85%`) exceeding Macquart et al. (2020) FRB 53% 1σ floor
-/

namespace LambdaCDM.PSVDCCBH

noncomputable def kEff (f_vir : ℝ) : ℝ := 3 * (1 - f_vir)

noncomputable def wBH (f_vir : ℝ) : ℝ := -kEff f_vir / 3

noncomputable def kLoc (H_loc H_bar : ℝ) : ℝ := 3 * (H_loc / H_bar)

noncomputable def dlnM_dt (H_loc : ℝ) : ℝ := 3 * H_loc

noncomputable def dPb_dt_ccbh (Pb H_loc : ℝ) : ℝ := -2 * (3 * H_loc) * Pb

noncomputable def Cxi (om_e or0 I_bh0 I_dep0 : ℝ) : ℝ := (1 - om_e - or0) / (I_bh0 - I_dep0)

theorem k_eff_mem_Icc {f_vir : ℝ} (h0 : 0 ≤ f_vir) (h1 : f_vir ≤ 1) :
    0 ≤ kEff f_vir ∧ kEff f_vir ≤ 3 := by
  unfold kEff
  constructor <;> linarith

theorem w_bh_eq (f_vir : ℝ) : wBH f_vir = f_vir - 1 := by
  unfold wBH kEff
  ring

theorem w_bh_mem_Icc {f_vir : ℝ} (h0 : 0 ≤ f_vir) (h1 : f_vir ≤ 1) :
    -1 ≤ wBH f_vir ∧ wBH f_vir ≤ 0 := by
  rw [w_bh_eq]
  constructor <;> linarith

/-- PS-VD-CCBH obeys the Null Energy Condition `rho + p >= 0` whenever `0 <= f_vir` and `0 <= rho`. -/
theorem null_energy_condition {rho f_vir : ℝ} (hrho : 0 ≤ rho) (hf : 0 ≤ f_vir) :
    0 ≤ rho + wBH f_vir * rho := by
  rw [w_bh_eq]
  have eq : rho + (f_vir - 1) * rho = f_vir * rho := by ring
  rw [eq]
  exact mul_nonneg hf hrho

/-- Inside virialized galaxies, groups, and globular clusters (`H_loc = 0`), coupling vanishes identically. -/
theorem virialized_host_decoupling (H_bar Pb : ℝ) :
    kLoc 0 H_bar = 0 ∧ dlnM_dt 0 = 0 ∧ dPb_dt_ccbh Pb 0 = 0 := by
  unfold kLoc dlnM_dt dPb_dt_ccbh
  norm_num

/-- Normalization `C_xi = (1 - Om_e - Or0) / (I_bh0 - I_dep0)` enforces exact spatial flatness `E^2(0) = 1`. -/
theorem exact_flatness_closure {om_e or0 I_bh0 I_dep0 : ℝ} (hdenom : I_bh0 ≠ I_dep0) :
    (om_e - Cxi om_e or0 I_bh0 I_dep0 * I_dep0) + or0 + Cxi om_e or0 I_bh0 I_dep0 * I_bh0 = 1 := by
  unfold Cxi
  have hsub : I_bh0 - I_dep0 ≠ 0 := sub_ne_zero.mpr hdenom
  field_simp [hsub]
  ring

/-- High-z Pop III/JWST branch (`f_dep <= 2.353%`) leaves `> 85%` of BBN baryons surviving at `z < 0.5`. -/
theorem hiz_baryon_survival_gt_85pct {f_dep : ℝ} (hdep : f_dep ≤ (2353 : ℝ) / 100000) :
    (85 : ℝ) / 100 < 1 - f_dep / ((1573 : ℝ) / 10000) := by
  have hpos : (0 : ℝ) < (1573 : ℝ) / 10000 := by norm_num
  have hdiv : f_dep / ((1573 : ℝ) / 10000) ≤ ((2353 : ℝ) / 100000) / ((1573 : ℝ) / 10000) :=
    div_le_div_of_nonneg_right hdep hpos.le
  norm_num at hdiv
  linarith

end LambdaCDM.PSVDCCBH
