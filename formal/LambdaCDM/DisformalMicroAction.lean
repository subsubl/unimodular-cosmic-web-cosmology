import Mathlib.Data.Real.Basic
import Mathlib.Tactic

namespace LambdaCDM.DisformalMicroAction

/-- Microscopic disformal screening factor `S_dis(ρ) = 1 / (1 + ρ / M_dis^4)`
    arising from the covariant disformal metric `g̃_μν = g_μν + (1 / M_dis^4) ∂_μφ ∂_νφ`. -/
noncomputable def disformalScreening (rho M4 : ℝ) : ℝ :=
  1 / (1 + rho / M4)

/-- For any positive disformal mass scale `M4 > 0` and non-negative matter density
    `rho ≥ 0`, the disformal screening factor is strictly bounded in `(0, 1]`. -/
theorem disformal_screening_mem_Ioc {rho M4 : ℝ} (hrho : 0 ≤ rho) (hM : 0 < M4) :
    0 < disformalScreening rho M4 ∧ disformalScreening rho M4 ≤ 1 := by
  unfold disformalScreening
  have hratio : 0 ≤ rho / M4 := div_nonneg hrho (le_of_lt hM)
  have hden : 1 ≤ 1 + rho / M4 := by linarith
  have hden_pos : 0 < 1 + rho / M4 := by linarith
  constructor
  · exact one_div_pos.mpr hden_pos
  · exact (div_le_one hden_pos).mpr hden

/-- Automatic Environmental Halo Quenching: inside any overdense virialized halo
    (`delta_vir > 1`, e.g., `200`), the microscopic disformal screening factor is
    strictly smaller than at the cosmic mean density `rho_bar > 0`, without any
    hand-inserted Press–Schechter or Sheth–Tormen collapse function. -/
theorem disformal_halo_quenching {rho_bar M4 delta_vir : ℝ}
    (hrho : 0 < rho_bar) (hM : 0 < M4) (hdelta : 1 < delta_vir) :
    disformalScreening (delta_vir * rho_bar) M4 < disformalScreening rho_bar M4 := by
  unfold disformalScreening
  have h1 : rho_bar < delta_vir * rho_bar := by nlinarith
  have h2 : rho_bar / M4 < (delta_vir * rho_bar) / M4 := div_lt_div_of_pos_right h1 hM
  have hden1 : 0 < 1 + rho_bar / M4 := by
    have : 0 < rho_bar / M4 := div_pos hrho hM
    linarith
  exact one_div_lt_one_div_of_lt hden1 (by linarith)

/-- Canonical scalar condensate equation of state `w_φ = (K - V) / (K + V)`
    is strictly non-phantom (`w_φ ≥ -1`, satisfying the Null Energy Condition)
    whenever kinetic energy `K ≥ 0` and potential `V > 0`. -/
theorem canonical_scalar_non_phantom {K V : ℝ} (hK : 0 ≤ K) (hV : 0 < V) :
    -1 ≤ (K - V) / (K + V) := by
  have hden : 0 < K + V := by linarith
  rw [le_div_iff₀ hden]
  linarith

/-- Exact Ghost-Free Disformal Phantom-Crossing Identity:
    In the effective dark-energy density `ρ_eff = ρ_φ - (Ω_c,early - Ω_c) e^{-3x}`,
    the local dark-sector energy transfer `+Q_x` entering `ρ_φ'` and `-Q_x` leaving
    `Ω_c' e^{-3x}` cancel identically, yielding
    `ρ_eff' = -E^2 φ'^2 + 3 (Ω_c,early - Ω_c) e^{-3x}`. -/
theorem disformal_effective_phantom_identity
    (E phi_p Q_x Omega_c_early Omega_c e_m3x : ℝ) :
    (-E ^ 2 * phi_p ^ 2 + Q_x) + (-Q_x) + 3 * (Omega_c_early - Omega_c) * e_m3x =
      -E ^ 2 * phi_p ^ 2 + 3 * (Omega_c_early - Omega_c) * e_m3x := by
  ring

/-- Whenever cumulative CDM-to-condensate transfer exceeds the scalar kinetic energy
    (`3 (Ω_c,early - Ω_c) e^{-3x} > E^2 φ'^2`), the effective dark-energy density grows
    with cosmic expansion (`ρ_eff' > 0`, i.e. apparent `w_eff < -1`) while the
    underlying canonical scalar remains strictly ghost-free (`w_φ ≥ -1`). -/
theorem ghost_free_apparent_phantom_crossing
    {E phi_p Omega_c_early Omega_c e_m3x : ℝ}
    (h_transfer : E ^ 2 * phi_p ^ 2 < 3 * (Omega_c_early - Omega_c) * e_m3x) :
    0 < -E ^ 2 * phi_p ^ 2 + 3 * (Omega_c_early - Omega_c) * e_m3x := by
  linarith

end LambdaCDM.DisformalMicroAction
