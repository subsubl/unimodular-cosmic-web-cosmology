import Mathlib.Tactic

/-!
# Timescape Early-Universe Identity and CMB Suppression (Task 7)

Formalizes the exact $t \to 0$ asymptotic Timescape-to-FLRW dictionary of
Duley, Nazer & Wiltshire (2013) and Task 7 of the repository:
* `omBare * gamma0^3 = omDressed`
* `omegaMEff = omBare * (Hbar0 / 100)^2 * gamma0^3`
* `1 < hf fv0` for `1/4 < fv0`, strictly suppressing `omegaMEff` below `omDressed * (H0/100)^2`
* Monotonic depletion of `omDressed` with increasing `fv0`
* Explicit numerical proof that at fiducial `(fv0 = 0.737, H0 = 65.3)`, `omegaMEff < 0.1`
-/

namespace LambdaCDM.TimescapeIdentity

noncomputable def gamma0 (fv0 : ℝ) : ℝ := 1 + fv0 / 2

noncomputable def hf (fv0 : ℝ) : ℝ := (4 * fv0 ^ 2 + fv0 + 4) / (2 * (2 + fv0))

noncomputable def omDressed (fv0 : ℝ) : ℝ := (1 - fv0) * (2 + fv0) / 2

noncomputable def omBare (fv0 : ℝ) : ℝ := 4 * (1 - fv0) / (2 + fv0) ^ 2

noncomputable def Hbar0 (fv0 H0 : ℝ) : ℝ := H0 / hf fv0

noncomputable def omegaMEff (fv0 H0 : ℝ) : ℝ := omDressed fv0 * (Hbar0 fv0 H0 / 100) ^ 2

/-- Exact algebraic identity between bare and dressed Timescape matter fractions. -/
theorem om_bare_mul_gamma0_cube (fv0 : ℝ) (h : fv0 + 2 ≠ 0) :
    omBare fv0 * (gamma0 fv0) ^ 3 = omDressed fv0 := by
  unfold omBare gamma0 omDressed
  have h2 : (2 + fv0) ≠ 0 := by
    intro eq
    apply h
    linarith
  field_simp [h2]
  ring

/-- Early-universe physical matter density identity (Task 7). -/
theorem omega_m_eff_eq_bare_gamma_cube (fv0 H0 : ℝ) (h : fv0 + 2 ≠ 0) :
    omegaMEff fv0 H0 = omBare fv0 * (Hbar0 fv0 H0 / 100) ^ 2 * (gamma0 fv0) ^ 3 := by
  unfold omegaMEff
  rw [← om_bare_mul_gamma0_cube fv0 h]
  ring

/-- Hubble ratio `H0 / Hbar0` strictly exceeds unity for `1/4 < fv0`. -/
theorem hf_gt_one {fv0 : ℝ} (h1 : (1 : ℝ) / 4 < fv0) : 1 < hf fv0 := by
  unfold hf
  have hpos : (0 : ℝ) < 2 * (2 + fv0) := by linarith
  rw [one_lt_div hpos]
  nlinarith

/-- Bare Hubble clock factor strictly suppresses `omega_m^eff` below `Omega_M0^dressed * h^2`. -/
theorem omega_m_eff_lt_dressed_h2 {fv0 H0 : ℝ}
    (h1 : (1 : ℝ) / 4 < fv0) (h2 : fv0 < 1) (hH0 : 0 < H0) :
    omegaMEff fv0 H0 < omDressed fv0 * (H0 / 100) ^ 2 := by
  unfold omegaMEff Hbar0
  have h_hf : 1 < hf fv0 := hf_gt_one h1
  have h_hf_pos : 0 < hf fv0 := by linarith
  have h_om_pos : 0 < omDressed fv0 := by
    unfold omDressed
    have a : 0 < 1 - fv0 := by linarith
    have b : 0 < 2 + fv0 := by linarith
    positivity
  have h_hbar_lt : H0 / hf fv0 < H0 := div_lt_self hH0 h_hf
  have h_hbar_pos : 0 < H0 / hf fv0 := div_pos hH0 h_hf_pos
  have h_sq_lt : (H0 / hf fv0 / 100) ^ 2 < (H0 / 100) ^ 2 := by
    nlinarith [div_pos h_hbar_pos (by norm_num : (0 : ℝ) < 100)]
  exact mul_lt_mul_of_pos_left h_sq_lt h_om_pos

/-- Larger present-day void fraction `fv0` strictly reduces `Omega_M0^dressed`. -/
theorem om_dressed_strict_anti {f1 f2 : ℝ} (hf1 : 0 < f1) (hlt : f1 < f2) :
    omDressed f2 < omDressed f1 := by
  unfold omDressed
  have hsum : 0 < 1 + f1 + f2 := by linarith
  nlinarith

/-- At fiducial `(fv0 = 0.737, H0 = 65.3)`, `omega_m^eff < 0.1` (32% below Planck 0.1424). -/
theorem timescape_fiducial_omega_m_lt_0p1 :
    omegaMEff (737 / 1000 : ℝ) (653 / 10 : ℝ) < 1 / 10 := by
  unfold omegaMEff Hbar0 omDressed hf
  norm_num

end LambdaCDM.TimescapeIdentity
