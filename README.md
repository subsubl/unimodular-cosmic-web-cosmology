# From Inhomogeneous Timescape to Virialization-Decoupled Cosmologically Coupled Black Holes

### A 20-Task Multi-Probe Confrontation of $\Lambda = 0$ Cosmologies Against Planck 2018, DESI DR2, Pantheon+, Union3, DES-SN5YR, and Historic Data

*Author: **Matic Šubelj** · Paper: [`paper/main.tex`](paper/main.tex) · Compendium: [`docs/adiabatic_timescape_compendium.pdf`](docs/adiabatic_timescape_compendium.pdf) · Reproducible from `src/` & `scripts/fetch_data.py`*

---

## The Short Version (TL;DR)

This repository tests whether cosmic acceleration can arise **without a cosmological constant ($\Lambda = 0$)** from structure formation:

1. **Act I — Two-Domain Timescape Is Falsified by the CMB (Tasks 1–8):** Buchert–Timescape works remarkably well on late-time data alone (Pantheon+ $\ln B = +5.19$, free-$r_d$ DESI BAO, RSD $S_8 = 0.79$, and $f_{v0} \approx 0.74$), *but* a first-principles `CAMB 2.0.5` Boltzmann calculation reveals that its early-universe matter density drops $32\%$ too low ($\omega_m^{\rm eff} = 0.0963$), breaking Planck 2018 $TT+TE+EE$ ($\chi^2 = 2616.5/215$) and joint BAO ($\Delta\ln Z = -55$ to $-134$). Exact non-tracker virializing-wall Buchert ODEs fail to rescue it.
2. **Act II — Virialization-Decoupled CCBHs Beat Flat $\Lambda$CDM Across Every Survey (Tasks 9–16):** Unifying adiabatic tidal-torque wall virialization with cosmologically coupled black holes gives a zero-free-shape local-expansion GR law, $k_{\rm eff}(z) = 3[1 - f_{\rm vir}^{\rm PS}(z;\sigma_0)]$ (only 7 parameters, zero phantom ghosts). It beats **both** Flat $\Lambda$CDM and $w_0 w_a$CDM across **all three** world supernova surveys (Pantheon+, Union3, DES-SN5YR Dovekie), reaches **$\Delta\chi^2 = -23.75$ ($4.87\sigma$, $\Delta{\rm BIC} = -16.11$)** in an uncompressed 2,081-point full-Boltzmann `CAMB` fit, and independently recovers the galaxy-group virialization mass scale **$M_{\rm vir} = 1.5\text{–}3.8 \times 10^{13}\,M_\odot$**.
3. **Act III — Historic & Baryon Reality Checks Favour High-$z$ Formation (Task 17):** Both branches pass 12-point pre-DESI SDSS/BOSS/eBOSS BAO ($\chi^2 = 13.20\text{–}13.63$) and globular-cluster ages ($t_0 = 13.76\text{--}13.78\text{ Gyr}$), while the Macquart et al. (2020) FRB baryon census favours the **high-$z$ Pop~III/JWST branch** (`PS_VD_CCBH_hiZ`, **$85.0\%$ surviving baryons**, $\Delta\chi^2_{\rm full} = -16.76$) unless dark matter also participates in BH growth.

### Headline Scorecard (Full-Boltzmann `CAMB` 2,081-Point Joint Fit & Triple-SN Sweep)

| Model | Params ($k_{\rm tot}$) | $\Delta\chi^2_{\rm full}$ (2,081 pts) | $\Delta{\rm BIC}_{\rm full}$ | Planck CMB ($215$ bins) | CMB Lensing $A_{\phi\phi}$ | DESI DR2 ($13$ pts) | Pre-DESI BAO ($12$ pts) | Pantheon+ / Union3 / DES5YR ($\Delta\ln Z$) | Surviving Baryons |
|---|---|---|---|---|---|---|---|---|---|
| **Flat $\Lambda$CDM** ($\Lambda\neq 0$) | 6 | $0.00$ | $0.00$ | $237.8$ | $0.9682$ | $13.8$ | $13.80$ | $0.00 / 0.00 / 0.00$ | $100\%$ |
| **$w_0 w_a$CDM** (phantom) | 8 | $-21.92$ | $-6.63$ | $229.9$ | $0.9953$ | $9.8$ | $14.09$ | $+7.28 / +2.45 / +0.16$ | $100\%$ |
| **`PS_VD_CCBH_MD14`** ($\Lambda=0$) | **7** | **$-23.75$ ($4.87\sigma$)** | **$-16.11$** | **$228.6$** | **$1.0010$** | **$9.4$** | $13.63$ | **$+8.79 / +4.33 / +2.98$** | $44.8\%$ |
| **`PS_VD_CCBH_hiZ`** ($\Lambda=0$) | **7** | **$-16.76$ ($4.10\sigma$)** | **$-9.12$** | $232.7$ | $0.9844$ | $10.3$ | **$13.20$** | **$+7.10 / +2.72 / +2.11$** | **$85.0\%$** |

*Observed benchmarks: Planck+ACT $A_{\phi\phi} = 1.012 \pm 0.018$; Macquart et al. (2020) FRB surviving IGM baryons $>53\%$ ($1\sigma$); Valcin et al. (2020) globular-cluster age $t_0 = 13.50 \pm 0.27\text{ Gyr}$.*

---

## Visual Highlights

![First-Principles CAMB CMB Confrontation of Two-Domain Timescape](results/figures/fig6_cmb_power_spectrum.png)
*Figure 6 — First-principles `CAMB 2.0.5` spectra vs. Planck 2018 binned $TT, TE, EE$: why two-domain Timescape matches $\ell_1$ at $f_{v0}=0.737$ yet fails peak-height ratios ($\chi^2 = 2616.5/215$), forcing $f_{v0}=0.549$ ($6.3\sigma$ tension with Pantheon+).*

![Press-Schechter GR Virialization Decoupling and Inferred Halo Mass Scale](results/figures/fig8_gr_virial_ccbh_astrophysics.png)
*Figure 8 — First-principles GR coupling $k_{\rm eff}(z) = 3[1 - f_{\rm vir}^{\rm PS}(z)]$ vs. Farrah et al. (2023), GWTC-3, and virialized hosts ($k_{\rm loc}=0$: Gaia BH1/BH2, NGC 3201). Right: cosmology independently maps $\sigma_0$ straight onto the galaxy-group mass scale ($M_{\rm vir} = 1.5\text{–}3.8 \times 10^{13}\,M_\odot$).*

![Multi-Survey BIC Scorecard Across Pantheon+, DES-SN5YR Dovekie, and Cosmic Chronometers](results/figures/fig9_multisurvey_challenger_consistency.png)
*Figure 9 — Multi-survey $\Delta{\rm BIC}$ scorecard and 32 Cosmic Chronometers $H(z)$: `PS-VD-CCBH` ($\Lambda = 0$) is the only model beating Flat $\Lambda$CDM across every survey.*

![Kill-Switch Stress Tests and Next-Generation Forecasts](results/figures/fig10_killswitches_and_forecasts.png)
*Figure 10 — Kill-switch stress tests and next-generation forecasts (Tasks 18–19): Pantheon+ $z_{\min}$ & PV stability, exact GR LTB turnaround virialization ($k_{\rm loc} \to 0$) with $S_8$ bracket, DESI Y5/Euclid $\Delta H/H$, and ELT/ANDES redshift drift.*

---

## Act I — Testing Two-Domain Timescape (Tasks 1–8)

In the proposed tidal-torque Timescape picture, adiabatic $2\text{–}3\sigma$ ridges experience quadrupolar tidal shear ($j \propto \varepsilon_{\rm quad} t_{\rm ta} r^2$, $\varepsilon_{\rm quad} \approx 0.35$), circularizing into zero-curvature walls ($\lambda_{\rm spin}^{\rm wall} \approx 0.04$ at $z_{\rm vir} \approx 10$) while voids expand to fill $f_{v0} \approx 0.74$ with clock lapse $\bar\gamma_0 = 1 + \tfrac12 f_{v0} \approx 1.37$.

### What Works at Late Times (Tasks 1–6)
- **Pantheon+ `P+1690` (`task2_pantheon_sweep.py`):** Exact Schur-complement eigenbasis SALT2 likelihood (verified against $3N\times 3N$ Cholesky to $3\times 10^{-12}$) gives **$\ln B = +5.19$** ($z_{\min}=0$, $+4.85$ with $250\text{ km s}^{-1}$ PV variance) and $+0.98$ to $+2.46$ above the homogeneity scale ($f_{v0} = 0.737^{+0.030}_{-0.032}$ at $z_{\min}=0.055$).
- **DESI DR2 BAO (`task1_desi_dr2.py`):** Lapse-dressed radial distance $D_H^{\rm TS} = c/[\bar\gamma(z)^{1/3}\bar H(z_{\rm wall})]$ with free $H_0 r_d$ converges on **$f_{v0} = 0.737$** ($\chi^2 = 34.0$, falling to $13.2$ with a 1-parameter percolation pulse $\eta_{\mathcal Q}$) and matches the $r_d$-independent Ly-$\alpha$ ratio ($F_{\rm AP}(2.33) = 4.507$ vs. $4.517 \pm 0.052$).
- **Growth, 2MRS & NR Pilot (`task4`–`task6`):** Wall-frame Poisson ODE + Kaiser $\bar\gamma^{2/3}$ anchored to Planck $A_s$ (zero free parameters) yields **$S_8 = 0.792$** ($\chi^2_{\rm RSD} = 11.17$); 2MRS ($40\,609$ galaxies) shows $|\Omega_{\mathcal R}/\Omega_{\mathcal Q}| \approx 25\text{–}31$ to $200\text{ Mpc}$ and a $+3.8\sigma$ ($+0.049 \pm 0.013\text{ mag}$) void-vs-wall SN split (uncorrected for look-elsewhere); and a $32^3$ periodic Lichnerowicz–York pilot converges to $\|\mathcal H\|_\infty = 3.6\times 10^{-12}$.

### Why Early-Universe Physics Falsifies It (Tasks 7–8)
- **Full Planck 2018 $TT+TE+EE$ (`task7_cmb_boltzmann.py`):** Taking the $t \to 0$ tracker limit fixes $\omega_m^{\rm eff} = \Omega_{M0}^{\rm dressed}(H_0/[100\,\mathrm{hf}(f_{v0})])^2$. At $(f_{v0}=0.737, H_0=65.3)$, exact radiation splicing hits $100\theta_* = 1.03994$ ($0.11\%$ from Planck, zero fudge factors), **but** $\omega_m^{\rm eff} = 0.0963$ yields $\chi^2 = 2616.5/215$ (forcing $n_s = 1.103$) and $r_d = 161.4\text{ Mpc}$, dropping the exact `CAMB` joint sampler (`task3_joint_sampler.py`) to $\Delta\ln Z = -55.3$ to $-134.1$. Fitting Planck $TT+TE+EE$ ($\chi^2 = 228.9/215$) forces $(f_{v0}=0.549, H_0=56.5)$, $6.3\sigma$ below Pantheon+.
- **Non-Tracker No-Go (`task8_nontracker_buchert.py`):** Integrating the exact Buchert integrability ODE $E_2'(u) + [2 + 4\Omega_{\mathcal Q}(u)]E_2(u) = -\bar\Omega_{M0}e^{-3u}$ (verified to $2.9\times 10^{-5}$ against `distmod.py`) proves neither matter-filled voids nor tidal-torque wall virialization ($h_r < 2/3$) rescues the joint fit ($\chi^2_{\rm DESI} \ge 132.2$, $\chi^2_{\rm CMB} \ge 1131.7/215$, $\Delta\chi^2_{\rm SN} = +14.5$).

---

## Act II — Virialization-Decoupled CCBHs (`PS-VD-CCBH`, Tasks 9–16)

In GR, vacuum-interior compact objects embedded in a local metric with expansion rate $H_{\rm loc}(t)$ grow as $\mathrm{d}\ln M_{\rm BH}/\mathrm{d}t = 3 H_{\rm loc}(t)$ (Croker & Weiner 2019; Cadoni et al. 2023). Splitting black holes between unvirialized expanding filaments ($H_{\rm loc} = \bar H \implies k_{\rm loc} = 3$) and virialized tidal-torque walls/groups/clusters ($H_{\rm loc} = 0 \implies k_{\rm loc} = 0$) gives a zero-free-shape coupling law governed by the Press–Schechter halo fraction:
$$k_{\mathrm{eff}}(z) = 3\left[1 - f_{\mathrm{vir}}^{\mathrm{PS}}(z; \sigma_0)\right], \qquad f_{\mathrm{vir}}^{\mathrm{PS}}(z; \sigma_0) = \mathrm{erfc}\!\left(\frac{1.686}{\sqrt{2}\,\sigma_0\,D(z)/D(0)}\right).$$

- **Zero early-universe distortion & zero phantom ghosts:** At $z \gg 1$, $\Lambda_{\rm bare} = 0$ and $\omega_m = 0.1424, r_d = 147.1\text{ Mpc}$ exactly; at all redshifts $k_{\rm eff}(z) \le 3$ obeys the Null Energy Condition while emergent $w_{\rm eff}(z)$ transitions smoothly from $\lesssim -1$ at $z \sim 2$ to $\approx -0.78$ today.
- **3-for-3 Supernova Sweep (`tasks 12, 13, 16A`):** On Pantheon+, `PS_VD_CCBH_MD14` achieves $\Delta\ln Z = +8.79 / +11.06$ ($\Delta{\rm BIC} = -14.53 / -19.89$); on Union3, $+4.33$ ($\Delta{\rm BIC} = -10.06$); and on 2025 DES-SN5YR Dovekie (where $w_0 w_a$CDM loses its BIC edge at $+0.16 / +4.17$), it still beats both Flat $\Lambda$CDM and $w_0 w_a$CDM ($\Delta\ln Z = +2.98$, $\Delta{\rm BIC} = -3.83$).
- **Full-Boltzmann `CAMB` (`tasks 14–16B`):** Varying all 7 parameters $(\Omega_m, \sigma_0, H_0, \omega_b, A_s, n_s, \tau)$ directly inside `CAMB 2.0.5` (`DarkEnergyPPF`) across $2\,081$ points yields $\Delta\chi^2 = -23.75$ ($4.87\sigma$, $\Delta{\rm BIC} = -16.11$), beating both Flat $\Lambda$CDM and $w_0 w_a$CDM on lensed $TT+TE+EE$ ($228.6$), exact CMB lensing ($A_{\phi\phi} = 1.0010$), and DESI DR2 ($9.4$). Tracking undepleted matter at $z < 0.5$ also matches 8-pt RSD ($\chi^2 = 7.1$) and DES-Y3 weak lensing ($S_8 = 0.776$).
- **Independent halo-scale cross-check:** Mapping cosmologically inferred $\sigma_0 = 1.22\text{--}1.46$ through `CAMB` $P(k)$ recovers **$M_{\rm vir} = 1.5\text{–}3.8 \times 10^{13}\,M_\odot$ ($R_{\rm vir} = 3\text{--}4\text{ Mpc}/h$)**—matching virialized galaxy groups without any halo priors.

---

## Act III — Historic & Astrophysical Reality Checks (Tasks 12 & 17)

1. **Cosmic Age & Deceleration Transition (`task17_historic_consistency_checks.py`):** $t_0 = 13.764\text{ Gyr}$ (`MD14`) and $13.784\text{ Gyr}$ (`hiZ`), matching old globular clusters ($13.50 \pm 0.27\text{ Gyr}$, Valcin et al. 2020) and $t(z=10) = 473\text{--}474\text{ Myr}$, with deceleration transition at $z_{\rm tr} = 0.670\text{--}0.743$.
2. **Pre-DESI 12-Point Historic BAO Ladder (6dFGS, SDSS MGS, BOSS DR12, eBOSS DR16):** `PS_VD_CCBH_hiZ` gives the lowest $\chi^2 = 13.20$ (`MD14`: $13.63$) vs. Flat $\Lambda$CDM ($13.80$) and $w_0 w_a$CDM ($14.09$).
3. **Macquart et al. (2020) FRB Baryon Census (`Omega_b^FRB = 0.051 +0.021/-0.025`):** Requiring $>53\%$ of BBN baryons to survive at $z < 0.5$ ($1\sigma$) disfavours pure-baryon late star formation in `MD14` ($f_{\rm dep} = 8.67\% \implies 44.8\%$ surviving baryons, unless dark matter participates in BH growth) and directly selects the **high-$z$ Pop~III/JWST branch** (`PS_VD_CCBH_hiZ`, $f_{\rm dep} = 2.35\% \implies \mathbf{85.0\%}$ **surviving baryons**, $\Delta\chi^2_{\rm full} = -16.76, 4.10\sigma$).
4. **Local & Elliptical BH Bounds:** Inside virialized hosts ($H_{\rm loc} = 0$), $k_{\rm loc} = 0$ identically (consistent with Gaia BH1/BH2 & NGC 3201); integrated $\bar k_{0\to 2.5} = 2.72\text{--}2.82$ matches Farrah et al. (2023) ellipticals ($3.11^{+1.19}_{-1.33}$) within $0.4\sigma$.

---

## Kill-Switch Resolution Summary (Task 18)

| Historical Kill-Switch | Two-Domain Timescape | `PS-VD-CCBH` (`MD14` & `hiZ`) |
|---|---|---|
| **1. Planck CMB & Sound Speed** | **Falsified (Task 7):** $\chi^2 = 2616.5/215$ at $f_{v0}=0.737$ ($6.3\sigma$ CMB/SN split). | **Resolved:** $\chi^2 = 228.6/215$, $A_{\phi\phi} = 1.0010$; `DarkEnergyFluid` $c_s^2 \in [10^{-4}, 1]$ shifts $\Delta\chi^2 < 10^{-4}$, $\Delta\sigma_8 = 0$. |
| **2. Joint BAO+SN+CMB & Non-Tracker ODE** | **Falsified (Tasks 7–8):** $\Delta\ln Z = -55$ to $-134$; non-tracker $\chi^2_{\rm DESI} \ge 132.2$. | **Resolved:** Beats $\Lambda$CDM & $w_0 w_a$CDM 3-for-3 (Pantheon+, Union3, DES5YR) and across all 6 $z_{\min}$ cuts ($\Delta{\rm BIC} = -54.1$ to $-13.7$). |
| **3. Exact GR Lapse & Local Hosts** | **Falsified (Task 18):** Exact $30\,{\rm Mpc}/h$ LTB void yields $|\Delta\Phi|/c^2 = 3.76\times 10^{-5}$ ($9\,813\times$ below $0.3685$). | **Resolved:** Exact GR $2\times 10^{13}\,M_\odot$ collapse drives $k_{\rm loc}: 3 \to 0$ at turnaround ($\delta_{\rm ta}=4.56$); $\dot{P}_b = 0$ for PSR J0514–4002E. |
| **4. Low-$z$ PV & $S_8$ Perturbation Bracket** | **Partial (Tasks 2, 5):** PV check passes late-time only ($\ln B: +5.19 \to +4.85$). | **Resolved:** Beats $\Lambda$CDM & $w_0 w_a$CDM with $\sigma_v = 250\,{\rm km\,s^{-1}}$ ($\Delta{\rm BIC} = -47.1$); `hiZ` $S_8 \in [0.803, 0.816]$, RSD $\chi^2 = 7.0$. |

## Honest Caveats & Falsifiable Predictions

- **Caveats (Crucial Scientific Constraints):**
  1. **Point-Mass SN Ia Lensing Exclusion (`task20_compact_object_lensing_audit.py`, $12\sigma$):** Locking $\Omega_{\rm BH,0} \approx 0.70$ into discrete point-mass compact objects above the SN Ia finite-source cutoff ($M_{\rm crit} = 9.99\times 10^{-4}\,M_\odot$) produces an optical depth $\tau_{\rm Ein}(z=1) = 0.055\text{--}0.059$ ($86\text{--}91\%$ of full PBH dark matter). Against DES-SN5YR Dovekie ($1\,619$ SNe) + Pantheon+ ($1\,032$ SNe), point-mass CCBHs are excluded at **$\Delta\chi^2 = +147.38$ ($12.1\sigma$, $\alpha_{\rm compact} < 0.13$)** for `MD14` and **$\Delta\chi^2 = +141.37$ ($11.9\sigma$, $\alpha_{\rm compact} < 0.14$)** for `hiZ` (matching the PBH calibration bound $f_{\rm PBH} < 0.13$). While filament X-ray accretion stays $< 0.01\%$ of the CXB, stellar-mass/IMBH astrophysical black holes cannot supply cosmic acceleration as point lenses—restricting physical carriers to $M \ll 10^{-3}\,M_\odot$ or a smooth/extended vacuum-condensate medium.
  2. The underlying Croker–Weiner $k_{\rm loc} = 3$ vacuum-interior BH coupling postulate remains an active theoretical debate in GR.
  3. Full unbinned `Cobaya + Plik` foreground-marginalized MCMC chains are left for future work.
- **Sharpest Falsifiable Predictions:** (1) **Environmental BH coupling split** between virialized galaxy groups ($k_{\rm loc} = 0$) and unvirialized field galaxies ($k_{\rm loc} \approx 3$) in SMBH mass–redshift and LVK O5 GW samples; (2) **Euclid / DESI full-shape RSD & expansion** ($\max|\Delta H/H_{\Lambda\rm CDM}| \approx 1.0\text{--}1.4\%$ at $z\approx 0.4$, $S_8 \approx 0.77\text{--}0.82$); (3) **High-$z$ Pop~III/JWST BH formation** ($\gtrsim 85\%$ surviving low-$z$ IGM baryons).

---

## Reproducibility & Repository Map

```bash
python3 -m venv .venv && .venv/bin/pip install -r requirements.txt
.venv/bin/python scripts/fetch_data.py              # downloads & SHA-256 verifies all public datasets
.venv/bin/python src/task7_cmb_boltzmann.py         # CAMB Timescape Planck TT/TE/EE test
.venv/bin/python src/task12_gr_virial_ccbh_astrophysics.py
.venv/bin/python src/task16_union3_and_full_camb_joint.py
.venv/bin/python src/task17_historic_consistency_checks.py
.venv/bin/python src/task18_killswitch_audit.py     # Four kill-switch stress tests
.venv/bin/python src/task19_uncertainties_and_forecasts.py
.venv/bin/python src/task20_compact_object_lensing_audit.py  # SN lensing skewness & CXB test
.venv/bin/python scripts/verify_all.py              # Fast physics, JSON & LaTeX self-test
.venv/bin/python src/generate_figures.py && .venv/bin/python src/generate_fig6_cmb.py \
  && .venv/bin/python src/generate_fig8_gr_astrophysics.py && .venv/bin/python src/generate_fig9_multisurvey.py \
  && .venv/bin/python src/generate_fig10_killswitches_forecasts.py
# Formal Lean 4 proofs (requires elan / Lean v4.36.0 + Mathlib cache; see formal/README.md)
(cd formal && ./check_proofs.sh)
```

| Path | Content |
|---|---|
| [`paper/main.tex`](paper/main.tex) & [`paper/references.bib`](paper/references.bib) | Submission-ready arXiv / JCAP LaTeX manuscript (Matic Šubelj) |
| [`docs/adiabatic_timescape_compendium.pdf`](docs/adiabatic_timescape_compendium.pdf) | Full derivations, tables, and Figures 1–10 |
| [`docs/phase_a_b_c_verification_report.md`](docs/phase_a_b_c_verification_report.md) | Task-by-task empirical scorecard (Tasks 1–20) |
| [`scripts/verify_all.py`](scripts/verify_all.py) | Automated physics, numerical consistency & hygiene suite |
| [`formal/`](formal/README.md) | Machine-checked Lean 4 `v4.36.0` + Mathlib proofs (0 `sorry`s, standard axioms only) |
| `src/` | Analysis scripts (`task1`–`task20`, `generate_fig*`) |
| `results/` | JSON outputs, CAMB spectra cache, and Figures 1–10 |
| `configs/` | Parameter manifests and Einstein-Toolkit template |

## Citation and License

See [`CITATION.cff`](CITATION.cff). Code: MIT (`LICENSE`). Text, tables, and results: CC-BY-4.0.
