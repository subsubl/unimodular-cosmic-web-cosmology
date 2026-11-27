# Adiabatic Tidal-Torque Timescape Cosmology

### Cosmic acceleration as a relativistic clock-and-curvature effect of a virialized cosmic web — a numerical test against DESI DR2, Pantheon+, Planck 2018 (full TT/TE/EE) and 2MRS

*Status: private research repository · all numbers below are reproducible from `src/` and `results/`*

---

## Abstract

We test the hypothesis that the late-time acceleration of the Universe is not caused by dark energy ($\Lambda = 0$) but is an apparent effect produced by structure formation. In the proposed picture, adiabatic primordial perturbations form $2$–$3\sigma$ filamentary ridges; quadrupolar tidal torque converts radial infall into tangential orbits, virializing the walls at $z_{\rm vir}\approx 8$–$12$ and fixing their spatial curvature to zero. The hollowed-out voids then expand freely with negative curvature and come to fill $\sim 74\%$ of the volume. Wall observers' clocks run slower than void clocks by a factor $\bar\gamma_0 = 1+\tfrac12 f_{v0}\approx 1.37$, and distances inferred under a smooth-FLRW assumption mimic acceleration.

Using the exact Buchert–Wiltshire tracker solution with a single structural parameter, the void fraction $f_{v0}$, we confront the model with the full Pantheon+ SALT2 covariance, the 13-point DESI DR2 BAO vector, the **full Planck 2018 binned CMB power spectra ($TT, TE, EE$, 215 multipole bins) via a first-principles `CAMB` Boltzmann calculation**, RSD growth data, and the local 2MRS galaxy distribution. We find:

1. **Late-universe successes:** a Bayes factor $\ln B=+5.19$ over flat $\Lambda$CDM from supernovae alone; independent late-time probes converging on $f_{v0}\approx0.74$; a parameter-free wall-frame growth prediction ($S_8=0.79$, $\chi^2_{\rm RSD}=11.2$); and a $3.8\sigma$ void-versus-wall residual in nearby supernovae.
2. **A decisive early-versus-late-universe falsification of both the dust tracker and non-tracker wall virialization:** while the exact `CAMB` radiation-included acoustic scale matches Planck at our fiducial point ($100\theta_*=1.0399$ vs. $1.0411$, $\ell_1=222$ vs. $220$, with **zero fudge factors**), the exact early-universe physical matter density of the dust tracker is $\omega_m^{\rm eff}=\Omega_{M0}^{\rm dressed}\bar h^2=0.0963$ ($32\%$ below Planck's $0.1424$). This distorts the CMB peak-height ratios ($\chi^2=2616.5/215$, forcing a blue primordial tilt $n_s=1.103$) and expands the drag sound horizon to $r_d=161.4$ Mpc ($+9.7\%$), creating a $\Delta\ln Z=-55.3$ joint tension with DESI DR2 BAO ($\Delta\ln Z=-134.1$ with CMB $\omega_m^{\rm eff}$). Conversely, `CAMB` fits the full Planck 2018 $TT+TE+EE$ spectrum just as well as $\Lambda$CDM ($\chi^2=228.9/215$ vs. $232.9/215$, $n_s=0.961$) **only at $(f_{v0}=0.549, H_0=56.5)$**, $6.3\sigma$ below Pantheon+. Testing the **non-tracker escape hatch** (exact two-domain Buchert integrability ODEs with matter-filled voids or tidal-torque wall virialization $H_w/H_v < 2/3$, §4.5) fails to rescue the joint fit ($\chi^2_{\rm DESI}\ge 132.2$ vs. $11.6$, $\chi^2_{\rm CMB}\ge 1131.7/215$, $\Delta\chi^2_{\rm SN}=+14.5$).

Two-domain Buchert–Timescape cosmology (both tracker and virializing-wall non-tracker) is therefore **ruled out as a joint early+late replacement for $\Lambda$CDM** by Planck 2018 + DESI DR2 + Pantheon+.

---

## 1. Motivation

$\Lambda$CDM fits the data well but requires a cosmological constant whose value is unexplained, and it faces persistent tensions ($H_0$, $S_8$, and recently an evolving-dark-energy preference in DESI DR2). Its central assumption — that the Universe is statistically smooth, so that one scale factor describes everything — is increasingly at odds with a web of voids and filaments that is non-linear on $\lesssim 100$ Mpc scales. The **fitting problem** (Ellis 1984) asks which averaged geometry observers in such a Universe should actually infer. Buchert's averaged Einstein equations and Wiltshire's *timescape* model give a concrete answer, but leave the initial conditions of the void–wall split unexplained. This work supplies a dynamical origin for the wall boundary condition (tidal-torque virialization) and then tests the resulting cosmology end-to-end — including a first-principles early-universe Boltzmann confrontation.

## 2. Model

**2.1 Origin of the wall boundary condition.** Tidal shear between neighbouring adiabatic halo nodes imparts angular momentum $j\propto \varepsilon_{\rm quad}\,t_{\rm ta}\,r^{2}$ with $\varepsilon_{\rm quad}\approx0.35$. Requiring pericentre circularization fixes a capture radius and a wall spin parameter $\lambda^{\rm wall}_{\rm spin}\approx0.04$ at $z_{\rm vir}\approx10$, locking wall curvature to $\mathcal R_w=0$ on finite-infinity boundaries. Because the Wiltshire tracker ($H_w/H_v=2/3$) is a late-time attractor, the present state is insensitive to the exact locking epoch.

**2.2 Tracker solution.** With $\mathcal R_w=0$ the void fraction obeys
$$\frac{{\rm d}f_v}{{\rm d}\ln\bar a}=\frac{3f_v(1-f_v)}{2+f_v},\qquad \bar\gamma(f_v)=1+\tfrac12 f_v,\qquad \frac{H_0}{\bar H_0}=\mathrm{hf}(f_{v0})=\frac{4f_{v0}^2+f_{v0}+4}{2(2+f_{v0})}.$$
At $f_{v0}=0.737$, $H_0=65.3\text{ km s}^{-1}\text{ Mpc}^{-1}$: $\bar\gamma_0=1.3685$, $\bar H_0=51.73\text{ km s}^{-1}\text{ Mpc}^{-1}$, $\Omega^{\rm dressed}_{M0}=\tfrac12(1-f_{v0})(2+f_{v0})=0.360$, and the bare Buchert budget is $(\Omega_{\mathcal M},\Omega_{\mathcal R},\Omega_{\mathcal Q})=(0.140,\,0.885,\,-0.026)$ — kinematic backreaction is small and spatial curvature carries $>96\%$ of the effect.

**2.3 Exact early-universe mapping.** As $t\to 0$ ($f_v\to 0$, $\bar\gamma\to 1$), the bare volume-averaged metric is an exact spatially flat FLRW plasma. Taking the exact asymptotic limit of Wiltshire's redshift–time relation $(1+z_{\rm wall})^3 \to (\bar H/\bar H_0)^2 / \Omega_{M0}^{\rm dressed}$ shows that the physical early-universe matter density at $T_{\rm CMB}=2.7255$ K is governed by the **bare** Hubble parameter $\bar H_0$, not the dressed $H_0$:
$$\omega_m^{\rm eff} = \bar\Omega_{M0}\,\bar h^2\,\bar\gamma_0^3 = \Omega_{M0}^{\rm dressed}\,\bar h^2 = \frac{1}{2}(1-f_{v0})(2+f_{v0})\left(\frac{H_0/100}{\mathrm{hf}(f_{v0})}\right)^2.$$
At $f_{v0}=0.737, H_0=65.3$, this gives $\omega_m^{\rm eff}=0.09632$ (vs. Planck's $0.1424$).

**2.4 Observables & percolation extension.** Redshift and distance follow the Dam–Heinesen–Wiltshire construction, with radial BAO $D_H^{\rm TS}(z)=c\,/\,[\bar\gamma(z)^{1/3}\,\bar H(z_{\rm wall})]$. To test whether late-time kinematic backreaction can absorb residual BAO tension, we also evaluate a one-parameter percolation pulse $\eta_{\mathcal Q}$ added to $\bar H$ where voids cross $50\%$ of the volume ($f_v\approx0.53$, $z\approx1$).

## 3. Data and Methods

| Probe | Data | Method |
|---|---|---|
| Supernovae | Pantheon+ `P+1690`, full $3N\times3N$ SALT2 covariance (Seifert & Lane 2025 release) | Exact 5-parameter likelihood via Schur-complement eigenbasis; verified against full Cholesky to $3\times10^{-12}$ in $\ln\mathcal L$ |
| BAO | DESI DR2, 13 points, full covariance | $\chi^2$ and joint nested sampling with full covariance |
| CMB (Full) | Planck 2018 binned $TT$ (83 bins), $TE$ (66 bins), $EE$ (66 bins); 215 bins in $\ell\in[47,2500]$ | First-principles `CAMB 2.0.5` Boltzmann solver with radiation-spliced $D_M^{\rm TS,rad}(z_*)$ and exact effective-$H_0$ projection |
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
| **Timescape, $\bar\gamma^{1/3}$-dressed bare $H$** (free $H_0 r_d$) | **34.0** | **0.737** |
| + percolation pulse ($k=3$, free $H_0 r_d$) | **13.2** | 0.735 |

The Ly-$\alpha$ Alcock–Paczyński ratio, independent of $r_d$, is $F_{\rm AP}(2.33)=4.507$ against the measured $4.517\pm0.052$. These fits treat $H_0 r_d$ as free; when $r_d$ is derived from `CAMB` (§4.4), a $+9.7\%$ sound-horizon mismatch appears at $f_{v0}=0.737$.

### 4.3 Full Planck 2018 CMB Power Spectrum (`results/task7_cmb_boltzmann.json`, Fig. 6)

Using `CAMB 2.0.5` with exact radiation-spliced $D_M^{\rm TS,rad}(z_*)$ (no $\bar\gamma_0^{-1/3}$ hack, no fitted acoustic factor) confronted against all 215 Planck 2018 binned $TT+TE+EE$ multipoles ($\tau_{\rm reio}=0.046$ for Timescape):

| Model | $f_{v0}$ | $H_0$ | $\omega_b$ | $\omega_m^{\rm eff}$ | $100\theta_*$ | $r_d$ (Mpc) | $\chi^2_{\rm tot}/215$ ($TT/TE/EE$) | $n_s$ | $R_{21}$ |
|---|---|---|---|---|---|---|---|---|---|
| **Planck 2018 Flat $\Lambda$CDM** | – | 67.36 | 0.02237 | 0.1424 | 1.04120 | 147.10 | **232.9** (81.4 / 77.8 / 73.7) | 0.9649 | 0.4523 |
| **TS Fiducial (BBN $\omega_b$)** | 0.737 | 65.30 | 0.02237 | **0.0963** | **1.03994** | 161.37 | **2616.5** (1104.8 / 960.8 / 550.9) | 1.1029 | 0.5015 |
| TS Fiducial (free $\omega_b$) | 0.737 | 65.30 | 0.02201 | 0.0963 | 1.04130 | 161.62 | 2577.2 (1070.5 / 934.5 / 572.3) | 1.1064 | 0.5074 |
| TS $f_{v0}=0.737$ (free $H_0$, BBN) | 0.737 | 65.89 | 0.02237 | 0.0981 | 1.04512 | 160.73 | 2261.9 (925.8 / 803.0 / 533.2) | 1.1071 | 0.5041 |
| **TS CMB Best-Fit (BBN $\omega_b$)** | **0.549** | **56.45** | 0.02237 | **0.1439** | **1.04061** | **146.69** | **229.8** (78.2 / 79.3 / 72.4) | **0.9607** | **0.4508** |
| TS CMB Best-Fit (free $\omega_b$) | 0.544 | 56.23 | 0.02224 | 0.1445 | 1.04050 | 146.64 | **228.9** (76.3 / 80.5 / 72.1) | 0.9594 | 0.4521 |

Two sharp conclusions emerge:
- **Zero-fudge-factor acoustic scale:** At $f_{v0}=0.737, H_0=65.3$, radiation shifts $D_M^{\rm TS}(z_*)$ by $-0.69\%$, bringing $100\theta_*$ to **$1.03994$** (within $0.11\%$ of Planck's $1.04109$; $\ell_1=222$ vs. $220$) because $+9.6\%$ larger $r_s$ cancels $+9.8\%$ larger $D_M^{\rm TS,rad}(z_*)$.
- **Peak-height / early-matter-density falsification:** Because $\omega_m^{\rm eff}=0.0963$ is $32\%$ below Planck's $0.1424$ ($z_{\rm eq}=2302$ vs. $3403$; $f_b=0.232$ vs. $0.157$), the peak heights and polarization amplitudes fail catastrophically ($\Delta\chi^2=+2384$, forcing $n_s=1.103$). Matching the full Planck $TT+TE+EE$ spectrum requires $\omega_m^{\rm eff}\simeq 0.144$, which uniquely pins the dust tracker to **$(f_{v0}=0.549, H_0=56.45)$** — a $6.3\sigma$ discrepancy with Pantheon+ ($f_{v0}=0.737\pm0.030$).

### 4.4 Joint SN + BAO + CMB (`results/task3_joint_sampler.json`, Fig. 3)

| Model | $k$ | $\Delta\ln Z$ ($z_{\min}$=0.055 / 0.075) | $\Delta{\rm BIC}$ | $f_{v0}$ | $H_0$ |
|---|---|---|---|---|---|
| Flat $\Lambda$CDM | 6 | 0 / 0 | 0 / 0 | – | 68.4 |
| $w_0w_a$CDM | 8 | +7.38 / +9.21 | −5.46 / −13.69 | – | 65.5 |
| *Heuristic frame ($\bar\gamma_0^{-1/3}$ on $D_M^*$):* TS + perc, $r_{s,d}(\Omega_M^{\rm dr}h^2)$ | 7 | −0.76 / +1.49 | +5.0 / −0.5 | 0.753 | 72.5 |
| *Heuristic frame + fitted $2.2\%$ factor:* `TS_morphon_dnw` | 7 | +3.96 / +5.59 | −5.6 / −11.8 | 0.737 | 66.4 |
| **Exact `CAMB` Boltzmann (pure tracker, $\theta_*$ only)** | 6 | **−55.63 / −50.75** | +111.7 / +100.5 | 0.648 | 60.6 |
| **Exact `CAMB` Boltzmann (+ percolation, $\theta_*$ only)** | 7 | **−55.32 / −50.57** | +113.8 / +103.4 | 0.659 | 61.2 |
| **Exact `CAMB` Boltzmann (+ percolation + CMB $\omega_m^{\rm eff}$)** | 7 | **−134.11 / −127.15** | +268.5 / +253.1 | 0.602 | 58.7 |

Replacing the earlier heuristic sound-horizon scalings with the exact `CAMB` 2D $(r_s, r_d, D_M^{\rm TS,rad})$ grids settles the calibration question conclusively: the $+9.7\%$ expansion of $r_d^{\rm CAMB}=161.4$ Mpc at $f_{v0}=0.737$ does not cancel in low-$z$ DESI DR2 BAO, pulling the joint fit down to $f_{v0}\approx0.65, H_0\approx61$ at a cost of $\Delta\ln Z=-55.3$ (and $\Delta\ln Z=-134.1$ once the full CMB $\omega_m^{\rm eff}$ constraint is included).

### 4.5 Non-Tracker Two-Domain Buchert & Wall Virialization Test (`results/task8_nontracker_buchert.json`)

To test whether breaking the rigid $H_w/H_v=2/3$ dust-tracker attractor can decouple $f_{v0}$ from $\omega_m^{\rm eff}$, we integrate the exact Buchert integrability ODE $E_2'(u) + [2 + 4\Omega_{\mathcal Q}(u)]E_2(u) = -\bar\Omega_{M0}e^{-3u}$ (verified to $2.9\times 10^{-5}$ on $D_M(z=1)$ against `distmod.py` at $\alpha_{\rm vir}=0$) for both matter-filled open voids and tidal-torque wall virialization $h_r(f_v) = \tfrac{2}{3}(1 - \alpha_{\rm vir} f_v^p)$:

| Model | $f_{v0}$ | $H_0^{\rm dr}$ | $\alpha_{\rm vir}$ | $\bar\gamma_0$ | $\omega_m^{\rm eff}$ | $r_d^{\rm CAMB}$ (Mpc) | $\chi^2_{\rm CMB}/215$ | $\chi^2_{\rm DESI}$ (13 pt) | $\Delta\chi^2_{\rm SN}$ vs. $\Lambda$CDM |
|---|---|---|---|---|---|---|---|---|---|
| **Flat $\Lambda$CDM** | – | 68.43 | – | 1.000 | 0.1398 | 147.79 | **232.9** | **11.62** | 0.00 |
| Tracker ($\alpha_{\rm vir}=0$) | 0.616 | 59.37 | 0.000 | 1.308 | 0.1286 | 150.90 | 1379.4 | 186.94 | +1.02 |
| **Virialized walls ($p=1$)** | 0.832 | 65.89 | 0.231 | 1.712 | 0.1303 | 150.43 | **1131.7** | **132.16** | **+14.52** |
| Virialized walls ($p=2, 4$) | 0.616 | 59.39 | 0.000 | 1.308 | 0.1285 | 150.92 | 1394.0 | 185.51 | +0.90 |

Adding matter to voids analytically forces $h_{r0}\ge 2/3$ (lowering $\bar\gamma_0$). Suppressing $h_r < 2/3$ via linear wall virialization ($p=1$) boosts $\bar\gamma_0\to 1.71$ and lifts $H_0^{\rm dr}\to 65.9$, but Buchert integrability simultaneously lowers $\bar\Omega_{M0}$ ($0.224\to 0.124$) and $\bar H_0$ ($50.6\to 45.8$), nearly cancelling the $\bar\gamma_0^3$ gain while over-bending the SN Hubble diagram ($\Delta\chi^2_{\rm SN}=+14.5$, $\chi^2_{\rm DESI}=132.2$, $\chi^2_{\rm CMB}=1131.7/215$). Late-onset virialization ($p=2,4$) collapses back to $\alpha_{\rm vir}=0$.

### 4.6 Growth of structure (`results/task5_phase_b_growth_buchert.json`)

Perturbations evolved on the volume-averaged bare background are starved of growth ($S_8=0.49$, $\chi^2_{\rm RSD}=331$), reproducing the concern raised by Galoppo & Mourier. Evolved in the wall frame with the lapse-weighted source, $\ddot D+\ldots-\tfrac32\bar\gamma\,\Omega^{\rm dressed}_M D=0$, anchored to Planck's $A_s$ with no free parameter, the model gives $S_8=0.79$ and $\chi^2_{\rm RSD}=11.2$ for 8 points ($\Lambda$CDM: 7.3).

### 4.7 Local structure (`results/task4_environmental_lapse.json`, `task5_*`, Fig. 4)

Spherical averaging of 2MRS to 200 Mpc gives $f_v\approx0.68$ and $|\Omega_{\mathcal R}/\Omega_{\mathcal Q}|\approx25$–$31$. In 626 low-redshift supernovae, a generalized-least-squares fit with the full SN covariance and a free host-mass step ($-0.080$ mag) finds a void-versus-wall offset of $+0.049\pm0.013$ mag ($3.8\sigma$, $\Delta{\rm BIC}=-8.0$).

### 4.8 Numerical relativity pilot (`results/task6_phase_c_toybox.json`, Fig. 5)

A $32^3$ periodic box ($24$ Mpc) is initialized with a Lichnerowicz–York solver (Hamiltonian constraint $3.6\times10^{-12}$), segmented into 8 voids by a watershed finder, and evolved with the tracker. It reaches $f_{v0}=0.739$, $\bar\gamma_0=1.370$. This checks internal consistency of the initial data; it is **not** a full 3+1 evolution.

### 4.9 Beyond Two-Domain Timescape: $\Lambda=0$ Challengers vs. Flat $\Lambda$CDM (`results/task9_beyond_lcdm_challengers.json`, Fig. 7)

Because Planck 2018 + DESI DR2 + Pantheon+ simultaneously demand an exact flat early universe ($\omega_m=0.1424, r_d=147.1$ Mpc) **and** a late-time dark-energy density that rises toward $z\approx 0.5$ and then decays toward $z=0$ ($w_0>-1, w_a<0$), we tested three $\Lambda_{\rm bare}=0$ physical models that preserve the exact Planck early universe against Flat $\Lambda$CDM and $w_0w_a$CDM using full `dynesty` nested sampling (`P+1690` + DESI DR2 13-pt + Planck $\theta_*$ & $\omega_m$) plus exact `CAMB 2.0.5` 215-bin $TT+TE+EE$ and 8-pt RSD verification:

| Model ($\Lambda_{\rm bare}=0$ unless noted) | $k$ | $\Delta\ln Z$ ($z_{\min}=0.055 / 0.075$) | $\Delta{\rm BIC}$ | $\chi^2_{\rm CMB}/215$ | $\chi^2_{\rm DESI}$ (13 pt) | $S_8$ ($\chi^2_{\rm RSD}$) | Key Parameters |
|---|---|---|---|---|---|---|---|
| Flat $\Lambda$CDM ($\Lambda\neq 0$) | 6 | $0 / 0$ | $0 / 0$ | 250.1 | 14.84 | 0.817 (7.0) | $\Omega_m=0.303, H_0=68.1$ |
| $w_0w_a$CDM (phantom) | 8 | **+7.28 / +10.66** | −8.34 / −15.96 | **237.2** | **8.46** | 0.860 (6.8) | $w_0=-0.66, w_a=-1.02$ |
| **CCBH ($k=2.27$, MD14 SFRD, $\Lambda=0$)** | **7** | **+7.73 / +10.00** | **−12.96 / −17.15** | **243.0** | **9.57** | 0.680 (18.4) | $k=2.27, H_0=66.2, f_{\rm dep}=20.9\%$ |
| **CCBH baryon-only ($k=2.47, z_p=2.37, \Lambda=0$)** | **8** | **+4.84 / +4.99** | **−4.90 / −7.64** | **239.4** | **10.24** | 0.728 (14.5) | $f_{\rm dep}=11.0\% \le 15.7\%, H_0=66.4$ |
| CCBH ($k=3$, free $z_{\rm peak}$, $\Lambda=0$) | 7 | −0.45 / −0.66 | +5.93 / +6.04 | 236.3 | 12.97 | 0.765 (9.2) | $z_p=4.85, H_0=68.6, f_{\rm dep}=1.1\%$ |
| CCBH ($k=3$, MD14 SFRD, $\Lambda=0$) | 6 | −7.53 / −7.35 | +15.47 / +15.98 | 238.5 | 18.22 | 0.732 (8.9) | $\Omega_{m,{\rm e}}=0.294, f_{\rm dep}=7.7\%$ |
| Collapse Morphon ($\Lambda=0$) | 7 | −8.25 / −8.19 | +13.55 / +13.71 | 233.3 | 15.31 | 0.770 (8.2) | $\nu_0=0.111, H_0=69.2$ |

- **Flat $\Lambda$CDM is strongly disfavoured** by both $w_0w_a$CDM ($\Delta\ln Z=+7.28 / +10.66$, Bayes factor up to $42\,600:1$) and **Cosmologically Coupled Black Holes with general coupling $k=2.27$** ($\Delta\ln Z=+7.73 / +10.00$, $\Delta{\rm BIC}=-12.96 / -17.15$, beating even $w_0w_a$CDM on BIC with 1 fewer parameter and $\Lambda_{\rm bare}=0$).
- **Physical mechanism:** With fixed Madau–Dickinson (2014) star formation and $k=2.27 < 3$ (NEC-satisfying, no phantom ghost), rapid BH formation at $z\sim 2$ drives an apparent phantom rise ($w_{\rm eff}(2)=-1.21$), while SFRD shutoff at $z<1$ lets $(1+z)^{3-k}$ dilution produce thawing ($w_{\rm eff}(0)=-0.77$).
- **Honest caveats for general-$k$ CCBH:** Unconstrained `CCBH_general_k` ($k=2.27$) converts $f_{\rm dep}=20.9\%$ of total matter (above the $15.7\%$ baryon fraction) and lowers $S_8=0.680$ ($\chi^2_{\rm RSD}=18.4$). Enforcing the baryon-only cap ($f_{\rm dep}\le 15.7\%$, `task10_ccbh_kz_joint.py`) yields `CCBH_kz_baryon` ($k=2.47, z_p=2.37, f_{\rm dep}=11.0\%$), which still decisively beats Flat $\Lambda$CDM ($\Delta\ln Z=+4.84 / +4.99$, $\Delta{\rm BIC}=-4.90 / -7.64$, $\chi^2_{\rm CMB}=239.4/215$, $\chi^2_{\rm DESI}=10.24$, $S_8=0.728$, $\chi^2_{\rm RSD}=14.5$), though converting $\sim 70\%$ of cosmic baryons into BHs remains a strong astrophysical constraint to test against the low-$z$ baryon census.

## 5. Discussion

Separating late-time from early-time observables yields a clean verdict:
- **Late-time probes alone** (Pantheon+ SNe Ia, free-$H_0 r_d$ DESI BAO, 2MRS regional lapse, and wall-frame RSD growth) are mutually consistent around $f_{v0}\approx 0.74$.
- **Early-universe CMB physics (`CAMB`) + Buchert integrability** break this concordance decisively. Along the dust tracker, $\omega_m^{\rm eff}=\tfrac12(1-f_{v0})(2+f_{v0})(H_0/[100\,\mathrm{hf}(f_{v0})])^2$ crashes from $0.144\to 0.096$ as $f_{v0}$ rises from $0.55\to 0.74$. Relaxing the tracker via exact two-domain Buchert integrability with tidal-torque wall virialization ($h_r<2/3$, §4.5) still fails by $>10\sigma$ across CMB, DESI DR2, and Pantheon+ because the integrability condition lowers $\bar\Omega_{M0}$ whenever $|\Omega_{\mathcal Q}|$ and $\bar\gamma_0$ increase. Any dark-energy-free backreaction cosmology that survives Planck 2018 + DESI DR2 must therefore go beyond the two-domain Buchert uniform-Hubble ansatz altogether.

## 6. Limitations and Open Questions

1. **The dust-tracker early–late tension is fatal to the current tracker parameterization (§4.3–§4.4).** The earlier tie (`TS_morphon_rs`) and win (`TS_morphon_dnw`) in §4.4 relied on heuristic sound-horizon scalings and a fitted $+2.2\%$ factor; the exact `CAMB` Boltzmann calculation eliminates both and exposes a $\Delta\ln Z=-55$ to $-134$ failure.
2. **The percolation pulse is phenomenological.** Its centre ($f_v=0.53$) and width were chosen after inspecting the BAO residuals; only its amplitude is fitted, and it does not rescue the exact `CAMB` joint fit.
3. **The Planck CMB $\chi^2$ uses diagonal binned errors** (215 bins, $\Delta\ell\approx 30$) rather than the full `Plik` unbinned covariance + foreground nuisance marginalization; however, $\Delta\chi^2=+2384$ at $f_{v0}=0.737$ and $\chi^2=228.9$ vs. $232.9$ at $f_{v0}=0.549$ are far too large to be altered by off-diagonal bin correlations.
4. **The RSD compilation is approximate** (8 representative points, diagonal errors), and the Kaiser $\bar\gamma^{2/3}$ projection is argued, not derived.
5. **The $3.8\sigma$ void–wall detection** uses a binary split at $\delta_{10}=0.5$ chosen among several regressors, with no look-elsewhere correction. The linear $\ln(1+\delta)$ regressor gives only $2.1\sigma$.
6. **The $32^3$ numerical relativity run is a pilot** of initial data + tracker evolution, not a full 3+1 Einstein-Toolkit production evolution.

## 7. Falsifiable Predictions

- **Redshift drift** (ELT/ANDES): about $8\times$ smaller than $\Lambda$CDM at $z=0.5$ ($+0.45$ vs. $+3.68$ cm s$^{-1}$/decade) with a sign change near $z\approx1.5$.
- **Void lensing** (Euclid, Roman): $\sim26\%$ deeper shear troughs than FLRW at $z=0.5$.
- **Strong-lens time delays**: bimodal external convergence, negative in voids and positive in walls.
- **DESI/Euclid** BAO: a localized radial excess near $z\approx1$ associated with void percolation.

## 8. Reproducibility

```bash
python3 -m venv .venv && .venv/bin/pip install -r requirements.txt
.venv/bin/python scripts/fetch_data.py            # downloads + SHA-256 verifies all datasets (incl. Planck 2018 binned spectra)
.venv/bin/python src/task7_cmb_boltzmann.py       # builds exact CAMB 2D sound-horizon grid & Planck TT/TE/EE fits
for t in 1_desi_dr2 2_pantheon_sweep 3_joint_sampler 4_environmental_lapse \
         5_phase_b_growth_buchert 6_phase_c_toybox 8_nontracker_buchert \
         9_beyond_lcdm_challengers; do .venv/bin/python src/task$t.py; done
.venv/bin/python src/generate_figures.py && .venv/bin/python src/generate_fig6_cmb.py && .venv/bin/python src/generate_fig7_challengers.py
.venv/bin/python scripts/build_compendium_pdf.py
```

| Path | Content |
|---|---|
| `docs/adiabatic_timescape_compendium.pdf` | Full derivations, literature review, all tables and figures |
| `docs/phase_a_b_c_verification_report.md` | Task-by-task numerical report |
| `src/` | Analysis code (tasks 1–7, figures) |
| `results/` | JSON outputs, CAMB spectra cache, and figures |
| `configs/` | Parameter manifests, Einstein-Toolkit template |

## References

Buchert (2000) *Gen. Rel. Grav.* 32, 105 · Wiltshire (2007) *PRL* 99, 251101 · Duley, Nazer & Wiltshire (2013) *CQG* 30, 175006 · Nazer & Wiltshire (2015) *PRD* 91, 063519 · Dam, Heinesen & Wiltshire (2017) *MNRAS* 472, 835 · Seifert et al. (2025) Pantheon+ timescape analysis · DESI Collaboration (2025) DR2 BAO · Scolnic et al. (2022) / Brout et al. (2022) Pantheon+ · Planck Collaboration (2020) · Lewis, Challinor & Lasenby (2000) `CAMB` · Huchra et al. (2012) 2MRS · Williams et al. (2024) arXiv:2403.15134 · Galoppo, Buchert & Mourier (2026) arXiv:2605.05454. Full bibliography in the compendium.

## Citation and License

See `CITATION.cff`. Code: MIT. Text, tables and results: CC-BY-4.0.
