import Mathlib.Data.Real.Basic
import Mathlib.Tactic

namespace LambdaCDM.UnimodularScreenedGravity

/-- Pillar 1 (Unimodular Trace-Free Gravity): In 4D spacetime (`trace(g) = 4`),
    any pure quantum vacuum stress-energy `T_vac = -ρ_vac * g` has trace
    `T_tr = -4 * ρ_vac`, so its trace-free projection `T_vac - (1/4) * T_tr * g`
    vanishes identically—decoupling `Λ_QFT` from Einstein's field equations. -/
theorem unimodular_vacuum_trace_free_decoupling (rho_vac g_comp : ℝ) :
    (-rho_vac * g_comp) - (1 / 4 : ℝ) * (-4 * rho_vac) * g_comp = 0 := by
  ring

/-- Horndeski G4 non-minimal coupling no-ghost kinetic coefficient
    `Q_s = F + (3/2) * F_phi^2 / F` is strictly positive whenever `F > 0`. -/
noncomputable def horndeskiQs (F F_phi : ℝ) : ℝ :=
  F + (3 / 2 : ℝ) * (F_phi ^ 2) / F

theorem horndeski_no_ghost_pos {F : ℝ} (hF : 0 < F) (F_phi : ℝ) :
    0 < horndeskiQs F F_phi := by
  unfold horndeskiQs
  have hsq : 0 ≤ (3 / 2 : ℝ) * (F_phi ^ 2) / F := by positivity
  linarith

/-- Non-minimal dimensionless coupling `β_nm^2 = F_phi^2 / (2 F)` and
    gravitational slip `η_slip = (1 + 2 β^2) / (1 + 4 β^2)`. -/
noncomputable def betaNmSq (F F_phi : ℝ) : ℝ :=
  (F_phi ^ 2) / (2 * F)

noncomputable def etaSlip (F F_phi : ℝ) : ℝ :=
  (1 + 2 * betaNmSq F F_phi) / (1 + 4 * betaNmSq F F_phi)

/-- In unscreened filaments (`F > 0`, `F_phi ≠ 0`), non-minimal curvature coupling
    strictly drives gravitational slip below unity (`η_slip < 1`), providing a
    falsifiable Euclid DR1 signature. -/
theorem nonminimal_gravitational_slip_lt_one {F F_phi : ℝ} (hF : 0 < F) (hFp : F_phi ≠ 0) :
    etaSlip F F_phi < 1 := by
  unfold etaSlip betaNmSq
  have hb : 0 < (F_phi ^ 2) / (2 * F) := div_pos (sq_pos_of_ne_zero hFp) (by linarith)
  have hden : 0 < 1 + 4 * ((F_phi ^ 2) / (2 * F)) := by linarith
  rw [div_lt_one hden]
  linarith

/-- Inside screened cluster cores (`F = 1`, `F_phi = 0`), exact GR is restored (`η_slip = 1`). -/
theorem screened_core_exact_gr : etaSlip 1 0 = 1 := by
  unfold etaSlip betaNmSq
  norm_num

end LambdaCDM.UnimodularScreenedGravity
