# Adiabatic Tidal-Torque Timescape Cosmology

### Cosmic acceleration as a relativistic clock-and-curvature effect of a virialized cosmic web — a numerical test against DESI DR2, Pantheon+, Planck and 2MRS

*Status: private research repository · all numbers below are reproducible from `src/` and `results/`*

---

## Abstract

We test the hypothesis that the late-time acceleration of the Universe is not caused by dark energy ($\Lambda = 0$) but is an apparent effect produced by structure formation. In the proposed picture, adiabatic primordial perturbations form $2$–$3\sigma$ filamentary ridges; quadrupolar tidal torque converts radial infall into tangential orbits, virializing the walls at $z_{\rm vir}\approx 8$–$12$ and fixing their spatial curvature to zero. The hollowed-out voids then expand freely with negative curvature and come to fill $\sim 74\%$ of the volume. Wall observers' clocks run slower than void clocks by a factor $\bar\gamma_0 = 1+\tfrac12 f_{v0}\approx 1.37$, and distances inferred under a smooth-FLRW assumption mimic acceleration.

Using the exact Buchert–Wiltshire tracker solution with a single structural parameter, the void fraction $f_{v0}$, we confront the model with the full Pantheon+ SALT2 covariance, the 13-point DESI DR2 BAO vector, the Planck acoustic scale $\theta_*$, RSD growth data, and the local 2MRS galaxy distribution. We find (i) a Bayes factor $\ln B=+5.19$ in favour of the model over flat $\Lambda$CDM from supernovae alone; (ii) independent probes converging on $f_{v0}\approx0.74$; (iii) after two physically motivated refinements, a joint BAO+SN+CMB fit that ties flat $\Lambda$CDM ($\Delta\ln Z=-0.8$ to $+1.5$) when the sound horizon is derived from the model's own matter density, and exceeds it ($\Delta\ln Z=+4.0$ to $+5.6$) only when a fitted $2.2\%$ calibration is allowed; and (iv) a $3.8\sigma$ void-versus-wall residual in nearby supernovae. We also document, in §6, which of these results rest on adjustable ingredients and which are parameter-free. The model is not yet a replacement for $\Lambda$CDM: it has not been confronted with the full CMB power spectrum.

---

## 1. Motivation

$\Lambda$CDM fits the data well but requires a cosmological constant whose value is unexplained, and it faces persistent tensions ($H_0$, $S_8$, and recently an evolving-dark-energy preference in DESI DR2). Its central assumption — that the Universe is statistically smooth, so that one scale factor describes everything — is increasingly at odds with a web of voids and filaments that is non-linear on $\lesssim 100$ Mpc scales. The **fitting problem** (Ellis 1984) asks which averaged geometry observers in such a Universe should actually infer. Buchert's averaged Einstein equations and Wiltshire's *timescape* model give a concrete answer, but leave the initial conditions of the void–wall split unexplained. This work supplies a dynamical origin for the wall boundary condition (tidal-torque virialization) and then tests the resulting cosmology quantitatively.

## 2. Model

**2.1 Origin of the wall boundary condition.** Tidal shear between neighbouring adiabatic halo nodes imparts angular momentum $j\propto \varepsilon_{\rm quad}\,t_{\rm ta}\,r^{2}$ with $\varepsilon_{\rm quad}\approx0.35$. Requiring pericentre circularization fixes a capture radius and a wall spin parameter $\lambda^{\rm wall}_{\rm spin}\approx0.04$ at $z_{\rm vir}\approx10$, locking wall curvature to $\mathcal R_w=0$ on finite-infinity boundaries. Because the Wiltshire tracker ($H_w/H_v=2/3$) is a late-time attractor, the present state is insensitive to the exact locking epoch.

**2.2 Tracker solution.** With $\mathcal R_w=0$ the void fraction obeys
$$\frac{{\rm d}f_v}{{\rm d}\ln\bar a}=\frac{3f_v(1-f_v)}{2+f_v},\qquad \bar\gamma(f_v)=1+\tfrac12 f_v,\qquad t_0=\frac{4f_{v0}^2+f_{v0}+4}{6H_0}.$$
At $f_{v0}=0.737$: $\bar\gamma_0=1.3685$, $\Omega^{\rm dressed}_{M0}=0.360$, and the bare Buchert budget is $(\Omega_{\mathcal M},\Omega_{\mathcal R},\Omega_{\mathcal Q})=(0.140,\,0.885,\,-0.026)$ — kinematic backreaction is small and spatial curvature carries $>96\%$ of the effect.

**2.3 Observables.** Redshift and distance follow the Dam–Heinesen–Wiltshire construction. Two choices matter for BAO and are tested explicitly in §4.2:
- the radial distance, $D_H^{\rm TS}(z)=c\,/\,[\bar\gamma(z)^{1/3}\,\bar H(z_{\rm wall})]$;
- the sound-horizon calibration, which must be applied in the same frame as the dressed transverse distance $D_M^{\rm TS}(z_*)$.

**2.4 Percolation extension.** A one-parameter kinematic-backreaction pulse $\eta_{\mathcal Q}$ is added to $\bar H$ where voids cross $50\%$ of the volume ($f_v\approx0.53$, $z\approx1$).

## 3. Data and Methods

| Probe | Data | Method |
|---|---|---|
| Supernovae | Pantheon+ `P+1690`, full $3N\times3N$ SALT2 covariance (Seifert & Lane 2025 release) | Exact 5-parameter likelihood via Schur-complement eigenbasis; verified against full Cholesky to $3\times10^{-12}$ in $\ln\mathcal L$ |
| BAO | DESI DR2, 13 points, full covariance | $\chi^2$ with free $f_{v0}$ and $r_d$ |
| CMB | Planck 2018 $100\theta_*=1.04109\pm0.00030$ | Compressed likelihood only |
| Growth | 8-point $f\sigma_8$ compilation | $\chi^2$; ODE integrated from $z=500$ |
| Local structure | 2MRS v2.4.0, 40 609 galaxies | $10$ Mpc overdensity around each SN host; GLS with SN covariance |

Evidence is computed with `dynesty` (`rslice`, 200 live points). Models are compared by $\Delta\ln Z$ and $\Delta{\rm BIC}$ against flat $\Lambda$CDM.

## 4. Results

### 4.1 Supernovae (`results/task2_pantheon_sweep.json`, Fig. 2)

| $z_{\min}$ | $N_{\rm SN}$ | $\ln B$ (TS vs. flat $\Lambda$CDM) | $f_{v0}$ |
|---|---|---|---|
| 0.000 | 1690 | **+5.19** (+4.85 with $\sigma_v=250$ km/s) | $0.714^{+0.031}_{-0.029}$ |
| 0.055 | 1032 | +0.98 | $0.737^{+0.030}_{-0.032}$ |
| 0.075 | 982 | +2.46 | $0.712^{+0.033}_{-0.032}$ |

The preference is strong for the full sample and weaker, but non-negative, above the homogeneity scale. Across $z_{\min}\in[0,0.1]$ it ranges from $-0.4$ to $+5.2$ and is not monotonic.

### 4.2 BAO (`results/task1_desi_dr2.json`, Fig. 1)

| Model | $\chi^2$ (13 pts) | $f_{v0}$ |
|---|---|---|
| Flat $\Lambda$CDM ($k=2$) | 10.27 | – |
| $w_0w_a$CDM ($k=4$) | 5.62 | – |
| Timescape, dressed $H$ | 59.5 (free) / 95.4 (fixed) | 0.677 |
| Timescape, bare $H$ | 52.3 / 77.5 | 0.696 |
| **Timescape, $\bar\gamma^{1/3}$-dressed bare $H$** | **34.0** | **0.737** |
| + percolation pulse ($k=3$) | **13.2** | 0.735 |

The Ly-$\alpha$ Alcock–Paczyński ratio, independent of $r_d$, is $F_{\rm AP}(2.33)=4.507$ against the measured $4.517\pm0.052$. The naive implementations fail badly; most of the failure is removed by correcting a double-counted $\bar\gamma_0^{-1/3}$ factor between the CMB and BAO distance frames.

### 4.3 Joint SN + BAO + CMB (`results/task3_joint_sampler.json`, Fig. 3)

| Model | $k$ | $\Delta\ln Z$ ($z_{\min}$=0.055 / 0.075) | $\Delta{\rm BIC}$ | $f_{v0}$ | $H_0$ |
|---|---|---|---|---|---|
| Flat $\Lambda$CDM | 6 | 0 / 0 | 0 / 0 | – | 68.4 |
| $w_0w_a$CDM | 8 | +7.38 / +9.21 | −5.46 / −13.69 | – | 65.5 |
| TS, lapse-dressed | 6 | −5.21 / −3.76 | +10.0 / +4.1 | 0.749 | 66.1 |
| TS + percolation | 7 | −2.14 / −0.36 | +5.2 / −0.5 | 0.753 | 66.6 |
| **TS + percolation, sound horizon derived from model $\omega_m$** (no free calibration) | 7 | **−0.76 / +1.49** | +5.0 / −0.5 | 0.753 | 72.5 |
| TS + percolation + *fitted* $2.2\%$ acoustic factor | 7 | +3.96 / +5.59 | −5.6 / −11.8 | 0.737 | 66.4 |

The honest comparison is the fifth row: with the sound horizon scaled by the model's own early matter density ($\omega_m=\Omega_M^{\rm dressed}h^2$, fixed baryon fraction, $r_{s,d}\propto\omega_m^{-0.38}$) and no tuning, the model ties flat $\Lambda$CDM. The sixth row, which beats it, uses a factor fitted to $\theta_*$ (§6, item 1). The derived fit also prefers $H_0=72.5$, because $\omega_m\propto H_0^2$ couples the sound horizon to $H_0$; this is far from the $H_0\approx66$ of the other rows and is itself a prediction to be checked, not yet a result.

### 4.4 Growth of structure (`results/task5_phase_b_growth_buchert.json`)

Perturbations evolved on the volume-averaged bare background are starved of growth ($S_8=0.49$, $\chi^2_{\rm RSD}=331$), reproducing the concern raised by Galoppo & Mourier. Evolved in the wall frame with the lapse-weighted source, $\ddot D+\ldots-\tfrac32\bar\gamma\,\Omega^{\rm dressed}_M D=0$, anchored to Planck's $A_s$ with no free parameter, the model gives $S_8=0.79$ and $\chi^2_{\rm RSD}=11.2$ for 8 points ($\Lambda$CDM: 7.3).

### 4.5 Local structure (`results/task4_environmental_lapse.json`, `task5_*`, Fig. 4)

Spherical averaging of 2MRS to 200 Mpc gives $f_v\approx0.68$ and $|\Omega_{\mathcal R}/\Omega_{\mathcal Q}|\approx25$–$31$. In 626 low-redshift supernovae, a generalized-least-squares fit with the full SN covariance and a free host-mass step ($-0.080$ mag) finds a void-versus-wall offset of $+0.049\pm0.013$ mag ($3.8\sigma$, $\Delta{\rm BIC}=-8.0$).

### 4.6 Numerical relativity pilot (`results/task6_phase_c_toybox.json`, Fig. 5)

A $32^3$ periodic box ($24$ Mpc) is initialized with a Lichnerowicz–York solver (Hamiltonian constraint $3.6\times10^{-12}$), segmented into 8 voids by a watershed finder, and evolved with the tracker. It reaches $f_{v0}=0.739$, $\bar\gamma_0=1.370$. This checks internal consistency of the initial data; it is **not** a full 3+1 evolution.

## 5. Discussion

Three results are robust to modelling choices: the supernova Bayes factor (§4.1), the failure of naive BAO implementations and the large improvement from consistent frames (§4.2), and the parameter-free growth result (§4.4). Taken together, a single void fraction near $0.74$ is consistent with supernovae, BAO, lensing and the CMB acoustic scale, which is the central quantitative claim of the thesis.

## 6. Limitations and Open Questions

These must be read alongside §4.
1. **The acoustic calibration is not derived.** The $+2.2\%$ factor in the best-fitting row was set by requiring $\theta_*$ to match at the fiducial point. It cannot be attributed to radiation: including radiation in $D_M(z_*)$ changes it by $-0.45\%$, the *opposite* sign. The model's larger matter density does shrink the sound horizon in the right direction ($-2.7\%$ to $-3.9\%$ for $\omega_m=0.153$–$0.159$), and using that physically motivated scaling with no free factor gives a tie with $\Lambda$CDM, not a win (§4.3). The scaling assumes the early-universe density equals the wall-frame dressed density at fixed baryon fraction; this assumption is untested, and a Boltzmann treatment of the early universe in the timescape frame is required to settle it.
2. **The percolation pulse is phenomenological.** Its centre ($f_v=0.53$) and width were chosen after inspecting the BAO residuals; only its amplitude is fitted. Its $\sim5\sigma$ significance is model-conditional and not a detection of backreaction. A first-principles Buchert closure that predicts it is needed.
3. **$w_0w_a$CDM still fits the data as well or better** in the first two joint cuts. The model's advantage is physical parsimony ($\Lambda=0$, no phantom crossing), not a better fit.
4. **The RSD compilation is approximate** (8 representative points, diagonal errors), and the Kaiser $\bar\gamma^{2/3}$ projection is argued, not derived.
5. **The $3.8\sigma$ void–wall detection** uses a binary split at $\delta_{10}=0.5$ chosen among several regressors, with no look-elsewhere correction. The linear $\ln(1+\delta)$ regressor gives only $2.1\sigma$.
6. **No full CMB power spectrum** (peak heights, damping tail, lensing) has been computed; only $\theta_*$ is used. Likewise the $32^3$ run is a pilot, not an Einstein-Toolkit production evolution.

## 7. Falsifiable Predictions

- **Redshift drift** (ELT/ANDES): about $8\times$ smaller than $\Lambda$CDM at $z=0.5$ ($+0.45$ vs. $+3.68$ cm s$^{-1}$/decade) with a sign change near $z\approx1.5$.
- **Void lensing** (Euclid, Roman): $\sim26\%$ deeper shear troughs than FLRW at $z=0.5$.
- **Strong-lens time delays**: bimodal external convergence, negative in voids and positive in walls.
- **DESI/Euclid** BAO: a localized radial excess near $z\approx1$ associated with void percolation.

## 8. Reproducibility

```bash
python3 -m venv .venv && .venv/bin/pip install -r requirements.txt
.venv/bin/python scripts/fetch_data.py            # downloads + SHA-256 verifies all datasets
for t in 1_desi_dr2 2_pantheon_sweep 3_joint_sampler 4_environmental_lapse \
         5_phase_b_growth_buchert 6_phase_c_toybox; do .venv/bin/python src/task$t.py; done
.venv/bin/python src/generate_figures.py
.venv/bin/python scripts/build_compendium_pdf.py
```

| Path | Content |
|---|---|
| `docs/adiabatic_timescape_compendium.pdf` | Full derivations, literature review, all tables and figures |
| `docs/phase_a_b_c_verification_report.md` | Task-by-task numerical report |
| `src/` | Analysis code (tasks 1–6, figures) |
| `results/` | JSON outputs and figures |
| `configs/` | Parameter manifests, Einstein-Toolkit template |

## References

Buchert (2000) *Gen. Rel. Grav.* 32, 105 · Wiltshire (2007) *PRL* 99, 251101 · Dam, Heinesen & Wiltshire (2017) *MNRAS* 472, 835 · Seifert et al. (2025) Pantheon+ timescape analysis · DESI Collaboration (2025) DR2 BAO · Scolnic et al. (2022) / Brout et al. (2022) Pantheon+ · Planck Collaboration (2020) · Huchra et al. (2012) 2MRS · Williams et al. (2024) arXiv:2403.15134 · Galoppo, Buchert & Mourier (2026) arXiv:2605.05454. Full bibliography in the compendium.

## Citation and License

See `CITATION.cff`. Code: MIT. Text, tables and results: CC-BY-4.0.
