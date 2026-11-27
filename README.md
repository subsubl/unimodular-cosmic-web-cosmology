# Adiabatic Tidal-Torque Timescape Cosmology (Route B)

Numerical verification suite for **Adiabatic Tidal-Torque Timescape Cosmology (Route B)** ($\Lambda = 0$, fiducial tracker anchor $f_{v0} = 0.737 \pm 0.029$, $\bar{\gamma}_0 = 1.3685 \pm 0.0145$, $H_0 = 65.3\text{ km s}^{-1}\text{ Mpc}^{-1}$), refined with the Phase A local-lapse-dressed bare radial BAO projection $D_H^{\mathrm{TS}}(z) = c / [\bar{\gamma}(z)^{1/3} \bar{H}(z_{\mathrm{wall}})]$ and frame-consistent $r_d^{\mathrm{phys}} = 147.09\text{ Mpc}$ calibration.

Full theoretical derivations, literature audit, and Phase A numerical verification results are documented in [docs/adiabatic_timescape_master_compendium.md](docs/adiabatic_timescape_master_compendium.md).

## Current Verification Status (Phase A Workstation Audit)

| Task / Probe | Key Result | Status |
| :--- | :--- | :--- |
| **Task 1a: DESI DR2 13-pt Anisotropic BAO (`H_bare_lapse_13`)** | $\chi^2 = 34.01$ ($\Delta\chi^2 = +23.74 < 25$ vs. Flat $\Lambda\mathrm{CDM}$ $\chi^2 = 10.27$); free $f_{v0} = 0.7367$; Ly-$\alpha$ $F_{\mathrm{AP}}(2.33) = 4.507$ vs. $4.517$ | **PASS** (Gate cleared; four-way $f_{v0}$ convergence) |
| **Task 1b: DESI DR2 13-pt Naive Projections (`H_dressed` / `H_bare`)** | TS `H_dressed` $\chi^2 = 59.52$ ($\Delta\chi^2 = +49.24$); TS `H_bare` $\chi^2 = 52.29$ ($\Delta\chi^2 = +42.02$); radial-only `H_bare` $\chi^2 = 18.27$ | **RETIRED / TENSION** |
| **Task 2: Pantheon+ `P+1690` $z_{\min}$ Sweep & PV Check** | $\ln B = +5.19$ ($z_{\min}=0$); $f_{v0} = 0.7372^{+0.0297}_{-0.0324}$ ($z_{\min}=0.055$); $\ln B = +2.46$ ($z_{\min}=0.075$); $\sigma_v = 250\text{ km s}^{-1}$ PV gives $\ln B = +4.85$ | **PASS** (Matches Seifert et al. 2025) |
| **Task 3: Joint `P+1690` + DESI DR2 + Planck $\theta_*$ (`TS_H_bare_lapse_13`)** | Interior convergence: $f_{v0} = 0.7486^{+0.0027}_{-0.0028}$, $H_0 = 66.14^{+0.27}_{-0.28}$ ($\Delta\ln Z = -5.21$ at $z_{\min}=0.055$; $\Delta\ln Z = -3.76$, $\Delta\mathrm{BIC} = +4.13$ at $z_{\min}=0.075$ vs. Flat $\Lambda\mathrm{CDM}$) | **CONVERGED / RESIDUAL TENSION** (Signals non-scaling morphon branch) |
| **Task 4: 2MRS $\delta_{10\text{ Mpc}}$ vs Binary Mass Step** | $40\,609$ 2MRS galaxies, $610$ SNe; binary $10^{10}\,M_\odot$ step $\Delta\mathrm{BIC} = -15.45$; $\delta_{10\text{ Mpc}}$ shows $\sim 0.04\text{ mag}$ void-to-filament sign flip ($<1.6\sigma$/quartile vs $0.199\text{ mag}$ floor) | **TWO-SCALE SPLIT** |

## Repository Structure

* `docs/adiabatic_timescape_master_compendium.md` — Complete Master Compendium & Phase A audit (Section 12).
* `src/task1_desi_dr2.py` — DESI DR2 13-point anisotropic and 6-bin radial-only BAO likelihood audit.
* `src/task2_pantheon_sweep.py` — Exact Schur-eigenbasis 5-parameter Dirac-delta SALT2 `P+1690` $z_{\min}$ sweep + PV check.
* `src/task3_joint_sampler.py` — Joint `P+1690` + DESI DR2 + Planck $\theta_*$ slice nested sampler (`dynesty` `rslice`, `bootstrap=0`).
* `src/task4_environmental_lapse.py` — 2MRS v2.4.0 environmental overdensity ($\delta_{10\text{ Mpc}}$) cross-match and 3D displacement vector export.
* `scripts/fetch_data.py` — Automated dataset downloader & SHA-256 verifier (Zenodo `12729746`, `CobayaSampler/bao_data`, `antosft/SNe-PantheonPlus-Analysis`, 2MRS v2.4.0).
* `configs/phase_a_default.json` — Fiducial Route B and Phase A sampler configuration manifest.
* `results/` — JSON numerical outputs and compressed 3D displacement map (`task4_2mrs_3d_diff_map.npz`).

## Reproduction

```bash
python3 -m venv .venv
.venv/bin/pip install -r requirements.txt
.venv/bin/python scripts/fetch_data.py

.venv/bin/python -u src/task1_desi_dr2.py
.venv/bin/python -u src/task2_pantheon_sweep.py
.venv/bin/python -u src/task3_joint_sampler.py
.venv/bin/python -u src/task4_environmental_lapse.py
```
