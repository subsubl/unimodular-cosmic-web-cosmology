# LambdaCDM — Lean 4 + Mathlib Formalization

Self-contained Lean 4 (`v4.36.0`) + `Mathlib` formalization of the exact analytical theorems and physical invariants underlying *From Two-Domain Timescape to Virialization-Decoupled Cosmologically Coupled Black Holes* (`PBH_adiabatic_tidal_torque`).

All toolchains, caches, and build artifacts live strictly inside this directory (`.elan/`, `.cache/`, `.lake/`).

## Proved Modules (Zero `sorry`s, Standard Axioms Only)

| Module | Theorems Proved | Paper / Task Link |
|---|---|---|
| `LambdaCDM/TimescapeIdentity.lean` | `om_bare_mul_gamma0_cube`, `omega_m_eff_eq_bare_gamma_cube`, `hf_gt_one`, `omega_m_eff_lt_dressed_h2`, `om_dressed_strict_anti`, `timescape_fiducial_omega_m_lt_0p1` | Task 7 (CMB early-universe suppression & falsification of Timescape) |
| `LambdaCDM/PSVDCCBH.lean` | `k_eff_mem_Icc`, `w_bh_eq`, `w_bh_mem_Icc`, `null_energy_condition`, `virialized_host_decoupling`, `exact_flatness_closure`, `hiz_baryon_survival_gt_85pct` | Tasks 11–18 (`PS-VD-CCBH` NEC, virial decoupling, flatness & FRB baryon survival) |
| `LambdaCDM/GRTurnaroundLTB.lean` | `hasDerivAt_R_ltb`, `hasDerivAt_t_ltb`, `Rdot_eq_ratio_derivs`, `ltb_hamiltonian_constraint`, `ltb_turnaround_decoupling`, `ltb_turnaround_overdensity`, `ltb_delta_ta_bounds` | Task 18 (Exact GR LTB spherical collapse Hamiltonian constraint & turnaround) |
| `LambdaCDM/RedshiftDrift.lean` | `deltaV_eq_c_dt_zDot_div`, `deltaV_pos_iff`, `deltaV_eq_zero_iff` | Task 19B (ELT/ANDES Sandage–Loeb redshift-drift kinematics) |
| `LambdaCDM/CovariantPerturbations.lean` | `covariant_bianchi_background_sum`, `unbiased_conversion_zero_sink`, `moWhiteBias_gt_one`, `halo_biased_sink_strict_damping`, `lpt_turnaround_jacobian_mem_Ioo` | Tasks 22–23 (Covariant interacting perturbation damping & 2LPT turnaround) |
| `LambdaCDM/UnimodularScreenedGravity.lean` | `unimodular_vacuum_trace_free_decoupling`, `horndeski_no_ghost_pos`, `nonminimal_gravitational_slip_lt_one`, `screened_core_exact_gr` | Task 26 (Unimodular $\Lambda_{\mathrm{QFT}}$ decoupling, Horndeski no-ghost & Euclid slip) |
| `LambdaCDM/DisformalMicroAction.lean` | `disformal_screening_mem_Ioc`, `disformal_halo_quenching`, `canonical_scalar_non_phantom`, `disformal_effective_phantom_identity`, `ghost_free_apparent_phantom_crossing` | Task 27 (Microscopic disformal screening, automatic halo quenching & exact ghost-free phantom crossing) |
| `LambdaCDM/DissipativeUnimodular.lean` | `condensate_nec_satisfied`, `unimodular_master_weff_identity`, `pure_lambda_no_thawing`, `high_z_ghost_free_phantom_crossing`, `late_z_automatic_halo_thawing` | Task 28 (Zero-kinetic unimodular master identity, pure-$\Lambda$ no-thawing & automatic halo thawing) |
| `LambdaCDM/KessenceNoGo.lean` | `kessence_causal_and_stable`, `kessence_nec`, `pxphi_effective_phantom_identity`, `pxphi_kinetic_obstruction` | Task 30 (General $P(X,\phi)$ causal/NEC bounds & kinetic phantom-crossing obstruction) |
| `LambdaCDM/UnimodularCovariantAction.lean` | `theta_virial_switch_off`, `theta_web_active`, `ht_unimodular_bianchi_balance`, `two_phase_condensate_eos_eq`, `two_phase_condensate_nec` | Task 32 (Henneaux–Teitelboim $\theta$-screened covariant current & Brown–Kuchař two-phase EoS) |

## Verification

```bash
chmod +x check_proofs.sh
./check_proofs.sh
```
