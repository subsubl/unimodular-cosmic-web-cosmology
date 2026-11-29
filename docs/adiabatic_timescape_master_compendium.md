# Unimodular Cosmic-Web Cosmology — Complete Master Compendium (Tasks 1–32)

**Author:** Matic Šubelj  
**Status:** Complete 32-Task Scientific Record — Updated November 2026  
**Scope:** Full theoretical derivations, executed numerical audits across Planck 2018 (`Cobaya` & `CAMB`), DESI DR2, Pantheon+, Union3, DES-SN5YR, 2MRS, $128^3$ PM N-body cosmic-web simulations, 12 machine-checked Lean 4 + `Mathlib` proofs (`0 sorry`s), and Stage-IV falsifiable predictions.

---

## Executive Summary: What Was Disproved and What Survives

This compendium consolidates a 32-task investigation of whether late-time cosmic acceleration can emerge **without a bare cosmological constant ($\Lambda_{\mathrm{bare}} = 0$)** from nonlinear cosmic structure formation:

1. **Disproved — Two-Domain Buchert–Timescape (Tasks 1–8 & 18):**  
   While Wiltshire's tracker fits late-time supernovae (Pantheon+ $\ln B = +5.19$), free-$r_d$ DESI BAO ($f_{v0} \approx 0.737$, $\bar{\gamma}_0 = 1 + \tfrac{1}{2}f_{v0} = 1.3685$), and wall-frame growth ($S_8 = 0.792$), a first-principles `CAMB 2.0.5` Boltzmann confrontation proves its early-universe physical matter density drops $32\%$ below Planck ($\omega_m^{\mathrm{eff}} = 0.0963$), failing the 215-bin Planck 2018 $TT + TE + EE$ spectra ($\chi^2 = 2616.5 / 215$, joint $\Delta\ln Z = -55$ to $-134$). Exact non-tracker virializing-wall Buchert ODEs fail to rescue it ($\chi^2_{\mathrm{DESI}} \ge 132.2$), and an exact GR Lemaître–Tolman–Bondi (LTB) $30\,\mathrm{Mpc}/h$ void yields a gravitational lapse $9{,}813\times$ smaller than Timescape requires.
2. **Survived Macro-Law — Virialization-Decoupled Coupled Dark Energy (`PS-VD-CCBH`, Tasks 9–25):**  
   Coupling vacuum-interior energy growth to the local expansion rate $H_{\mathrm{loc}}(t)$ yields a zero-free-shape Press–Schechter decoupling law, $k_{\mathrm{eff}}(z) = 3[1 - f_{\mathrm{vir}}^{\mathrm{PS}}(z; \sigma_0)]$, adding only **one parameter ($\sigma_0$)** beyond Flat $\Lambda$CDM ($k_{\mathrm{tot}} = 7$, $\Lambda_{\mathrm{bare}} = 0$, NEC-satisfying $0 \le k_{\mathrm{eff}} \le 3$). It beats **both** Flat $\Lambda$CDM and 8-parameter $w_0 w_a$CDM across **all three** supernova compilations (Pantheon+, Union3, DES-SN5YR), reaches **$\Delta\chi^2 = -23.75$ ($4.87\sigma$, $\Delta\mathrm{BIC} = -16.11$, $A_{\phi\phi} = 1.0010$)** in an uncompressed 2,081-point full-Boltzmann `CAMB` fit, wins **5 out of 5** blind zero-shot out-of-sample splits ($\Sigma\Delta\chi^2_{\mathrm{test}} = -89.87$), and holds $\Delta\mathrm{DIC} = -14.55$ in 24-walker `CAMB` MCMC.
3. **Disproved — Eight Rival Cosmologies, $>10^{-3}\,M_\odot$ Point Lenses & Halo-Biased Conversion (Tasks 17, 20–22):**  
   In a head-to-head 11-model shootout across DES-SN5YR ($N = 1{,}867$) and Pantheon+ ($N = 1{,}079$), $R_h = ct$, open $o$CDM, self-accelerating DGP, unvirialized $k = 3$ CCBH, Generalized Chaplygin Gas, $o\Lambda$CDM, and $w$CDM all fail on $\Delta\mathrm{BIC}$. Convolving $250{,}000$-ray Poisson lensing PDFs against $2{,}651$ real SNe Ia excludes discrete point-mass carriers with $M \ge 9.99 \times 10^{-4}\,M_\odot$ at **$12.1\sigma$ ($\Delta\chi^2 = +147.38$, $\alpha_{\mathrm{compact}} < 0.13$)**, and covariant perturbation equations exclude halo-biased stellar conversion ($b_{\mathrm{MW}} > 1$) at **$12.8\sigma$** while unbiased conversion ($\delta Q / Q = \delta_m$) matches all 18 linear-structure points ($\chi^2 = 7.91$, $S_8 = 0.774$).
4. **Survived Microscopic Theory — Henneaux–Teitelboim $\theta_+$-Screened Unimodular Cosmic-Web Condensate (`NBody_ZeroLambda_Mmin`, Tasks 26–32):**  
   Testing scalar $P(X,\phi)$ Lagrangians and Horndeski $G_3$ Kinetic Gravity Braiding on a genuine $128^3$ `CAMB`-initialized PM N-body simulation ($256^3$ force mesh, $L = 256\,\mathrm{Mpc}/h$, FoF halos) proves that canonical and braided scalar fields cannot simultaneously cross $w_{\mathrm{eff}}(1.5) < -1.03$ and thaw to $w_{\mathrm{eff}}(0) > -0.94$ without ghosts. By contrast, **Henneaux–Teitelboim Unimodular Gravity** ($S_{\mathrm{HT}}$) coupled to a **Brown–Kuchař two-phase CDM congruence** via the covariant expansion switch $\theta_+ = \max(\nabla_\mu u^\mu_c, 0)$ with exact $\Lambda_{\mathrm{bare}} = 0$ sweeps all 3 SN surveys ($\Delta\ln Z = +3.93 / +6.52 / +4.15$), recovers $\log_{10} M_{\min} \approx 13.7$–$14.0\,M_\odot/h$, cuts 18-pt structure + ISW $\chi^2_{18}$ from $22.12$ ($\Lambda$CDM) to $10.78$ / $8.38$, and beats both `Flat_LCDM` and `w0waCDM` in the official `Cobaya 3.6.2` Planck 2018 (`Commander lowT` + `SimAll lowE` + `Plik-lite TTTEEE` + `Lensing`) + DESI DR2 + DES-SN5YR + 32 CC joint audit ($\Delta\mathrm{BIC} = -0.91$ for `NBody_ZeroLambda_Mmin`, $-3.39$ for `PS_VD_CCBH_MD14`, vs. $+4.86$ for `w0waCDM`).

---

## 1. Phase I — Two-Domain Buchert–Timescape & Its Falsification (Tasks 1–8 & 18)

### 1.1 Exact Buchert–Timescape Tracker Equations
In Wiltshire's two-domain Buchert framework ($\Lambda = 0$), cosmic volume is partitioned between negatively curved voids ($\mathcal{R}_v < 0$, volume fraction $f_v$) and flat virialized walls ($\mathcal{R}_w = 0$, $1 - f_v$) with tracker expansion ratio $h_r = H_w / H_v = 2/3$ and wall-to-void clock lapse $\bar{\gamma}(z) = 1 + \tfrac{1}{2}f_v(z)$. At fiducial late-time fit $f_{v0} = 0.737$, this yields $\bar{\gamma}_0 = 1.3685$, $\Omega_{M0}^{\mathrm{dressed}} = 0.35992$, and bare Buchert fractions $(\Omega_{\mathcal{M}0}, \Omega_{\mathcal{R}0}, \Omega_{\mathcal{Q}0}) = (0.14043, 0.88544, -0.02588)$ satisfying $\Omega_{\mathcal{M}} + \Omega_{\mathcal{R}} + \Omega_{\mathcal{Q}} = 1$.

### 1.2 Why Two-Domain Timescape Fails Early-Universe & Exact-GR Tests
1. **CMB Physical Matter Density Collapse (Task 7):** Tracing the tracker back to recombination ($z_* \approx 1090$, where $\bar{\gamma} \to 1$) proves the exact algebraic identity:
   $$\omega_m^{\mathrm{eff}} = \bar{\Omega}_{M0}\,\bar{h}^2\,\bar{\gamma}_0^3 = 0.0963 \quad (\text{vs. Planck } 0.1424, \text{ a } 32\% \text{ deficit}).$$
   In `CAMB 2.0.5` against the 215-bin Planck 2018 $TT + TE + EE$ spectra, acoustic peak locations match ($\ell_1 = 222$ vs. $220$) at $f_{v0} = 0.737$, but the peak-height ratios collapse catastrophically ($\chi^2 = 2616.5 / 215$). Fitting Planck pulls $f_{v0} \to 0.549$, inducing a $6.3\sigma$ tension with Pantheon+ supernovae (joint $\Delta\ln Z = -55$ to $-134$).
2. **Non-Tracker Buchert ODEs & Exact GR LTB Void Lapse (Tasks 8 & 18):** Integrating the exact non-tracker Buchert integrability ODEs yields $\chi^2_{\mathrm{DESI}} \ge 132.16$ and $\chi^2_{\mathrm{CMB}} \ge 1131.7$. Furthermore, an exact spherically symmetric GR Lemaître–Tolman–Bondi (LTB) integration of a compensated $R_0 = 30\,\mathrm{Mpc}/h$ void ($\delta_v = -0.75$, Hamiltonian constraint residual $3.34 \times 10^{-14}$) yields $|\Delta\Phi|/c^2 = 3.76 \times 10^{-5}$ — **$9{,}813\times$ smaller** than Timescape's postulated $36.9\%$ lapse offset ($\bar{\gamma}_0 - 1 = 0.3685$).

---

## 2. Phase II — Virialization-Decoupled Macro-Law (`PS-VD-CCBH`, Tasks 9–25)

### 2.1 Theoretical Law & Exact GR Turnaround
Vacuum-interior energy coupled to the local metric expansion rate $H_{\mathrm{loc}}(t)$ evolves as $\mathrm{d}\ln M / \mathrm{d}t = k_{\mathrm{loc}} H_{\mathrm{loc}}(t)$ with $k_{\mathrm{loc}} = 3$ in unvirialized expanding filaments ($H_{\mathrm{loc}} = \bar{H}$) and $k_{\mathrm{loc}} = 0$ inside virialized galaxy groups and clusters ($H_{\mathrm{loc}} = 0$). Exact GR LTB spherical collapse of a $M_{\mathrm{vir}} = 2.0 \times 10^{13}\,M_\odot$ group shell ($\mathrm{HamRes} = 1.72 \times 10^{-14}$, $1 + \delta_{\mathrm{ta}} = 9\pi^2 / 16 \approx 5.55$) drives $k_{\mathrm{loc}}: 2.999 \to 0$ at turnaround, guaranteeing $\dot{P}_b = 0$ in local binary pulsars (PSR J0514–4002E, Gaia BH1/BH2). Averaging over cosmic structure yields a zero-free-shape decoupling law:
$$k_{\mathrm{eff}}(z) = 3\left[1 - f_{\mathrm{vir}}^{\mathrm{PS}}(z; \sigma_0)\right], \qquad f_{\mathrm{vir}}^{\mathrm{PS}}(z; \sigma_0) = \mathrm{erfc}\!\left(\frac{1.686}{\sqrt{2}\,\sigma_0\,D(z)/D(0)}\right).$$

### 2.2 Full-Boltzmann `CAMB`, Triple-SN Evidence, 11-Model Shootout & Blind Cross-Validation

| Model | $k_{\mathrm{tot}}$ | $\Delta\chi^2_{\mathrm{full}}$ (2,081 pts) | $\Delta\mathrm{BIC}_{\mathrm{full}}$ | Planck CMB ($215$ bins) | Lensing $A_{\phi\phi}$ | Pantheon+ / Union3 / DES5YR ($\Delta\ln Z$) | 5-Split Zero-Shot $\Sigma\Delta\chi^2$ | `CAMB` MCMC $\Delta\mathrm{DIC}$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Flat $\Lambda$CDM** ($\Lambda \neq 0$) | 6 | $0.00$ | $0.00$ | $237.8$ | $0.9682$ | $0.00$ / $0.00$ / $0.00$ | $0.00$ | $0.00$ ($p_D = 6.30$) |
| **$w_0 w_a$CDM** (CPL) | 8 | $-21.92$ | $-6.63$ | $229.9$ | $0.9953$ | $+7.28$ / $+2.45$ / $+0.16$ | $+36.77$ (fails 4/5) | — |
| **`PS_VD_CCBH_MD14`** ($\Lambda = 0$) | **7** | **$-23.75$ ($4.87\sigma$)** | **$-16.11$** | **$228.6$** | **$1.0010$** | **$+8.79$ / $+4.33$ / $+2.98$** | **$-89.87$ (wins 5/5)** | **$-14.55$ ($p_D = 7.07$)** |
| **`PS_VD_CCBH_hiZ`** ($\Lambda = 0$) | **7** | **$-16.76$ ($4.10\sigma$)** | **$-9.12$** | $232.7$ | $0.9844$ | $+7.10$ / $+2.72$ / $+2.11$ | $-65.19$ (wins 5/5) | $-8.34$ ($p_D = 7.50$) |

* **11-Model Rival Graveyard (Task 21):** Across both DES-SN5YR ($N = 1{,}867$) and Pantheon+ ($N = 1{,}079$), $R_h = ct$ ($\Delta\mathrm{BIC} = +298.4 / +193.1$), self-accelerating DGP ($+331.0 / +257.5$), open $o$CDM ($+46{,}800$), unvirialized $k = 3$ CCBH ($+13.1 / +15.8$), Generalized Chaplygin Gas ($+6.3 / +4.3$), $o\Lambda$CDM ($+2.2 / +1.5$), and $w$CDM ($+6.2 / +2.8$) all fail; only `PS_VD_CCBH_MD14` and `hiZ` win $\Delta\mathrm{BIC} < 0$ on both surveys.
* **12$\sigma$ Point-Lens Exclusion & Covariant Perturbations (Tasks 20 & 22):** $250{,}000$-ray Poisson lensing magnification against $2{,}651$ real SNe Ia excludes compact point lenses with $M \ge 9.99 \times 10^{-4}\,M_\odot$ at $12.1\sigma$ ($\Delta\chi^2 = +147.38$, $\alpha_{\mathrm{compact}} < 0.13$). Solving $\nabla_\nu T^{\mu\nu}_{(m)} = -Q u^\mu_{(m)}$ excludes halo-biased conversion ($b_{\mathrm{MW}} > 1$) at $12.8\sigma$ while unbiased conversion ($\delta Q / Q = \delta_m$) fits all 18 linear-structure points ($\chi^2_{18} = 7.91$, $S_8 = 0.774$, $A_{\mathrm{ISW}} = 1.015$).

---

## 3. Phase III — $128^3$ PM N-Body, Official `Cobaya` Planck 2018 & Covariant HT Action (Tasks 26–32)

### 3.1 Scalar & Horndeski No-Go Theorems vs. Unimodular Cosmic-Web Condensate
Confronting concrete ghost-free Lagrangians directly on 3D cosmic-web simulations isolates a sharp theoretical boundary:
* **Canonical Kinetic No-Go (Task 27) & $P(X,\phi)$ / Horndeski $G_3$ No-Go (Tasks 30 & 32):** Although disformal 3D halo screening automatically quenches late-time coupling, canonical scalar kinetic energy ($-E^2\varphi'^2$), general $P(X,\phi) = X + \alpha X^2 - V(\phi)$, and ghost-free Horndeski $G_3$ braiding ($+X + g_3 X\Box\phi$) are pinned at $w_{\mathrm{eff}}(z) > -0.964$ and cannot cross $w_{\mathrm{eff}}(1.5) < -1.03$ while thawing to $w_{\mathrm{eff}}(0) > -0.94$ (while $-X$ braiding hits early-universe $Q_s \le 0$ ghost boundaries).
* **Real $128^3$ PM N-Body Validation (Task 29):** Replacing the 2LPT toy with a $128^3$-particle, $256^3$-force-mesh PM N-body run ($L = 256\,\mathrm{Mpc}/h$, FoF $b = 0.2$ halos) shows real late-time quenching is $\sim 10\%$ ($S_{\mathrm{web}}(0) = 0.887$ at $2\,\mathrm{Mpc}/h$ vs. $S_{\mathrm{hom}} = 0.987$). Refitting the $\Lambda_{\mathrm{bare}} = 0$ unimodular condensate with the measured $S_{\mathrm{web}}(z)$ and FoF halo fraction (`NBody_ZeroLambda_Mmin`) sweeps all 3 SN surveys ($\Delta\ln Z = +3.93 / +6.52 / +4.15$, $\Delta\mathrm{BIC} = -1.57 / -8.89 / -5.70$) and recovers $\log_{10} M_{\min} = 13.67\text{--}13.98\,M_\odot/h$.
* **Covariant Henneaux–Teitelboim $\theta_+$-Screened Action (Task 32):** Coupling Henneaux–Teitelboim unimodular gravity ($S_{\mathrm{HT}}$) to a Brown–Kuchař two-phase CDM congruence via the covariant expansion switch $\theta_+ = \max(\nabla_\mu u^\mu_c, 0)$ and disformal density screening $S_{\mathrm{dis}}(\rho_c)$ reproduces `NBody_ZeroLambda_Mmin` from a covariant action with $\Lambda_{\mathrm{bare}} = 0$, $w_{\mathrm{cond}}(z) = -(1 - f_{\mathrm{vir,NB}}) \in [-1, 0]$, and emergent $w_{\mathrm{eff}}(2 \to 0) = -1.123 \to -0.909$ ($3.6\%$ CDM depletion, $100\%$ conserved baryons).

### 3.2 Official `Cobaya 3.6.2` Planck 2018 Joint Audit & Stage-IV Forecasts (Tasks 30–31)

| Model (Task 31, $N_{\mathrm{eff}} = 2{,}547$) | $\Lambda_{\mathrm{bare}}$ | $\Delta\chi^2$ vs. $\Lambda$CDM | $\Delta\mathrm{BIC}$ vs. $\Lambda$CDM | $S_8$ | $\tau_{\mathrm{reio}}$ |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **`PS_VD_CCBH_MD14`** | $0$ | **$-11.23$** | **$-3.39$** | $0.7904$ | $0.0547$ |
| **`NBody_ZeroLambda_Mmin`** | $0$ | **$-8.75$** | **$-0.91$** | $0.8028$ | $0.0552$ |
| **Flat $\Lambda$CDM** | $\neq 0$ | $0.00$ | $0.00$ | $0.8109$ | $0.0585$ |
| **$w_0 w_a$CDM (CPL)** | $\neq 0$ | $-10.83$ | $+4.86$ | $0.8265$ | $0.0547$ |

Integrating exact relativistic Newtonian-gauge perturbations ($\nabla_\nu T^{\mu\nu}_{(c)} = -Q u^\mu_{(c)}$) through 18 structure + ISW points cuts `Flat_LCDM`'s $\chi^2_{18} = 22.12$ to $10.78$ ($S_8 = 0.790$, $A_{\mathrm{ISW}} = 1.018$) for 1p and $8.38$ ($S_8 = 0.769$, $A_{\mathrm{ISW}} = 1.003$) for 2p. Stage-IV forecasts predict $\max|\Delta H / H_{\Lambda\mathrm{CDM}}| = 1.41\%$–$1.68\%$ at $z \approx 0.3$–$0.5$ (DESI Y5 / Euclid), exact GR gravitational slip ($\eta_{\mathrm{slip}} = 1.000$), and 20-yr ELT/ANDES redshift drift $\Delta v(0.7) = +4.75\,\mathrm{cm\,s^{-1}}$ (vs. $+5.15$ in $\Lambda$CDM).

---

## 4. Machine-Checked Lean 4 Formalization (`formal/`, 12 Modules, 0 `sorry`s)

Verified in **Lean 4 (`v4.36.0`) + `Mathlib`** with standard axioms only (`[propext, Classical.choice, Quot.sound]`):

| Module | Verified Theorems | Task |
| :--- | :--- | :---: |
| `formal/LambdaCDM/TimescapeIdentity.lean` | Exact $\omega_m^{\mathrm{eff}} = \bar{\Omega}_{M0}\bar{h}^2\bar{\gamma}_0^3 < 0.10$ bound | Task 7 |
| `formal/LambdaCDM/PSVDCCBH.lean` | $k_{\mathrm{eff}} \in [0, 3]$, NEC $\rho + p \ge 0$, virial decoupling, baryon survival | Tasks 11–18 |
| `formal/LambdaCDM/GRTurnaroundLTB.lean` | Exact LTB Hamiltonian constraint & turnaround $k_{\mathrm{loc}} = 0$ | Task 18 |
| `formal/LambdaCDM/RedshiftDrift.lean` | Sandage–Loeb drift sign & zero-crossing | Task 19 |
| `formal/LambdaCDM/CovariantPerturbations.lean` | Covariant Bianchi sum, Mo–White bias damping, 2LPT turnaround | Tasks 22–23 |
| `formal/LambdaCDM/UnimodularScreenedGravity.lean` | Trace-free $\Lambda_{\mathrm{QFT}}$ decoupling & screened GR restoration | Task 26 |
| `formal/LambdaCDM/DisformalMicroAction.lean` | Disformal screening bounds & canonical non-phantom bound | Task 27 |
| `formal/LambdaCDM/DissipativeUnimodular.lean` | Zero-kinetic master identity & Pure-$\Lambda$ No-Thawing | Task 28 |
| `formal/LambdaCDM/KessenceNoGo.lean` | Causal $c_s^2 \in [1/3, 1]$ & $P(X,\phi)$ kinetic obstruction | Task 30 |
| `formal/LambdaCDM/UnimodularCovariantAction.lean` | Covariant $\theta_+ = \max(\theta, 0)$ switch & HT Bianchi balance | Task 32 |

---

## 5. Interactive Explorer, Animations & Reproducibility

* **Interactive GitHub Pages Dashboard (Plotly + MP4s):** `https://subsubl.github.io/unimodular-cosmic-web-cosmology/`
* **Animations (`results/figures/`):** `anim1_cosmic_web_and_weff.mp4`, `anim2_32task_probe_gauntlet.mp4`, `anim3_3d_cosmic_web_flythrough.mp4`
* **3D PyVista Explorer & Exported $128^3$ VTK Grid:** `.venv/bin/python src/pyvista_3d_viewer.py` (`results/task29_nbody_128.vti` + 40,609 2MRS galaxies)
* **Automated Verification Suite (< 5s):** `.venv/bin/python scripts/verify_all.py` (checks physics invariants, 32 JSONs, 19 PNGs, 12 Lean files, LaTeX/BibTeX, and file limits).
