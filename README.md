# Adiabatic Tidal-Torque Timescape Cosmology (Route B)

Numerical verification suite for **Adiabatic Tidal-Torque Timescape Cosmology (Route B)** ($\Lambda = 0$, fiducial tracker anchor $f_{v0} = 0.737 \pm 0.029$, $\bar{\gamma}_0 = 1.3685 \pm 0.0145$, $H_0 = 65.3\text{ km s}^{-1}\text{ Mpc}^{-1}$), refined with the Phase A local-lapse-dressed bare radial BAO projection $D_H^{\mathrm{TS}}(z) = c / [\bar{\gamma}(z)^{1/3} \bar{H}(z_{\mathrm{wall}})]$, frame-consistent $r_d^{\mathrm{phys}} = 147.09\text{ Mpc}$ calibration, and a 1-parameter percolation-threshold morphon extension ($\eta_{\mathcal{Q}}$ at $f_v = 0.53$).

Full theoretical derivations, literature audit, and Phase A/B numerical verification results are documented in [docs/adiabatic_timescape_master_compendium.md](docs/adiabatic_timescape_master_compendium.md).

## Current Verification Status (Phase A & Phase B Workstation Audit)

| Task / Probe | Key Result | Status |
| :--- | :--- | :--- |
| **Task 1a: DESI DR2 13-pt (`H_bare_lapse_13`)** | $\chi^2 = 34.01$ ($\Delta\chi^2 = +23.74 < 25$ vs. Flat $\Lambda\mathrm{CDM}$ $\chi^2 = 10.27$); free $f_{v0} = 0.7367$; Ly-$\alpha$ $F_{\mathrm{AP}}(2.33) = 4.507$ | **PASS** (Gate cleared; 4-way $f_{v0}$ convergence) |
| **Task 1b: DESI DR2 Morphon Percolation (`H_bare_morphon_perc`)** | 13-pt $\chi^2 = 13.22$ ($\Delta\chi^2 = +2.95$ vs $\Lambda\mathrm{CDM}$, $f_{v0}=0.7347, \eta_{\mathcal{Q}}=+0.0502$); 6-bin radial $\chi^2 = 1.23$ ($\Delta\chi^2 = -2.58$) | **PASS** (Closes mid-$z$ BAO residual) |
| **Task 2: Pantheon+ `P+1690` $z_{\min}$ Sweep & PV Check** | $\ln B = +5.19$ ($z_{\min}=0$); $f_{v0} = 0.7372^{+0.0297}_{-0.0324}$ ($z_{\min}=0.055$); $\ln B = +2.46$ ($z_{\min}=0.075$); $\sigma_v = 250\text{ km s}^{-1}$ PV gives $\ln B = +4.85$ | **PASS** (Matches Seifert et al. 2025) |
| **Task 3a: Joint `P+1690` + DESI DR2 + $\theta_*$ (`TS_H_bare_lapse_13`)** | $f_{v0} = 0.7486^{+0.0027}_{-0.0028}$, $H_0 = 66.14^{+0.27}_{-0.28}$ ($\Delta\ln Z = -5.21$ at $z_{\min}=0.055$; $-3.76$ at $z_{\min}=0.075$) | **CONVERGED** (Interior posterior) |
| **Task 3b: Joint `P+1690` + DESI DR2 + $\theta_*$ (`TS_morphon_perc`)** | $f_{v0} = 0.7534^{+0.0029}_{-0.0028}$, $\eta_{\mathcal{Q}} = +0.0347 \pm 0.0104$, $H_0 = 66.63 \pm 0.29$ ($\Delta\ln Z = -0.36$, $\Delta\mathrm{BIC} = -0.53$ vs Flat $\Lambda\mathrm{CDM}$ at $z_{\min}=0.075$) | **TIES FLAT $\Lambda\mathrm{CDM}$** |
| **Task 3c: Joint + DNW Radiation Cal (`TS_morphon_dnw`)** | $f_{v0} = 0.7368^{+0.0034}_{-0.0033}$, $\eta_{\mathcal{Q}} = +0.0491 \pm 0.010$, $H_0 = 66.43 \pm 0.34$ ($\Delta\ln Z = +3.96$ to $+5.59$, $\Delta\mathrm{BIC} = -5.59$ to $-11.77$ vs $\Lambda\mathrm{CDM}$) | **BEATS $\Lambda\mathrm{CDM}$** |
| **Task 4: 2MRS $\delta_{10\text{ Mpc}}$ Full-Cov GLS vs Mass Step** | $40\,609$ 2MRS galaxies, $626$ SNe; Schur-GLS void-vs-wall split $= +0.0491 \pm 0.0129\text{ mag}$ ($+3.80\sigma$, $\Delta\mathrm{BIC}_{\mathrm{GLS}} = -8.02$) after host-mass marg. | **DETECTED ($+3.80\sigma$)** |
| **Task 5 (Phase B): Growth ODEs & 2MRS Buchert Profile** | Lapse-Wall ODE + Kaiser $\bar{\gamma}^{2/3}$ derives $S_8 = 0.792$, $\chi^2_{\mathrm{RSD}} = 11.17$ (vs Bare ODE $330.57$); 2MRS $|\Omega_{\mathcal{R}}/\Omega_{\mathcal{Q}}| \approx 25\text{--}31$ | **VERIFIED** |
| **Task 6 (Phase C Toy-Box): $32^3$ Periodic Box** | Lichnerowicz–York $\|\mathcal{H}\|_\infty = 3.63 \times 10^{-12}$; Watershed $N_{\mathrm{basins}}=8$, $R_v = 3.31\text{ Mpc}$, $\lambda_{\mathrm{spin}}^{\mathrm{wall}} = 0.0396$, $f_{v0} = 0.7389$ | **VERIFIED** |

## Repository Structure

* `docs/adiabatic_timescape_compendium.pdf` — Compiled PDF of the Master Compendium (with embedded KaTeX equations and figures).
* `docs/adiabatic_timescape_master_compendium.md` — Complete Master Compendium & Phase A/B/C audit (Section 12).
* `docs/phase_a_b_c_verification_report.md` — Standalone empirical assessment, task-by-task summary, and referee audit.
* `src/task1_desi_dr2.py` — DESI DR2 13-point anisotropic and 6-bin radial-only BAO likelihood audit.
* `src/task2_pantheon_sweep.py` — Exact Schur-eigenbasis 5-parameter Dirac-delta SALT2 `P+1690` $z_{\min}$ sweep + PV check.
* `src/task3_joint_sampler.py` — Joint `P+1690` + DESI DR2 + Planck $\theta_*$ slice nested sampler (`dynesty` `rslice`, `bootstrap=0`).
* `src/task4_environmental_lapse.py` — 2MRS v2.4.0 environmental overdensity ($\delta_{10\text{ Mpc}}$) cross-match and 3D displacement vector export.
* `src/task5_phase_b_growth_buchert.py` — Phase B linear structure growth ODE audit and 2MRS spherical-domain Buchert profile estimator.
* `src/task6_phase_c_toybox.py` — Phase C $32^3$ periodic Lichnerowicz–York Newton–Krylov solver & Williams et al. (2024) watershed void-finder.
* `src/generate_figures.py` — Generates publication figures in `results/figures/`.
* `scripts/fetch_data.py` — Automated dataset downloader & SHA-256 verifier.
* `scripts/build_compendium_pdf.py` — Compiles HTML/PDF from Markdown via KaTeX + headless Chrome.
* `configs/phase_a_default.json` — Fiducial Route B and Phase A sampler configuration manifest.
* `configs/phase_c_etk_phantom_32cubed.par` — Einstein Toolkit + `Phantom` GR-SPH $32^3$ verification parameter file.
* `results/` — JSON numerical outputs, compressed 3D displacement map (`task4_2mrs_3d_diff_map.npz`), and `figures/`.

## Reproduction

```bash
python3 -m venv .venv
.venv/bin/pip install -r requirements.txt
.venv/bin/python scripts/fetch_data.py

.venv/bin/python -u src/task1_desi_dr2.py
.venv/bin/python -u src/task2_pantheon_sweep.py
.venv/bin/python -u src/task3_joint_sampler.py
.venv/bin/python -u src/task4_environmental_lapse.py
.venv/bin/python -u src/task5_phase_b_growth_buchert.py
.venv/bin/python -u src/task6_phase_c_toybox.py
.venv/bin/python -u src/generate_figures.py
.venv/bin/python -u scripts/build_compendium_pdf.py
```
