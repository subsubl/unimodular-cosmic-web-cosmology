# From Two-Domain Timescape to Virialization-Decoupled Cosmologically Coupled Black Holes

**A 32-Task Multi-Probe Confrontation of $\Lambda = 0$ & Unimodular Screened Dark-Sector Cosmologies Against Planck 2018, DESI DR2, Pantheon+, Union3, DES-SN5YR, and Astrophysical Bounds**

**Author:** Matic Šubelj  
**Manuscript:** [`paper/main.tex`](paper/main.tex) · **Master Compendium:** [`docs/adiabatic_timescape_compendium.pdf`](docs/adiabatic_timescape_compendium.pdf) · **Audit Log:** [`docs/phase_a_b_c_verification_report.md`](docs/phase_a_b_c_verification_report.md) · **Lean 4 Proofs:** [`formal/`](formal/README.md) · **Self-Test:** [`scripts/verify_all.py`](scripts/verify_all.py)

---

## Executive Summary: What Is Disproved and What Survives

This repository performs a self-contained, reproducible 32-task investigation of whether late-time cosmic acceleration can emerge **without a bare cosmological constant ($\Lambda_{\mathrm{bare}} = 0$)** from nonlinear cosmic structure formation:

1. **Disproved — Two-Domain Buchert–Timescape (Tasks 1–8 & 18):** Although Wiltshire's dust tracker fits late-time supernovae (Pantheon+ $\ln B = +5.19$), free-$r_d$ DESI BAO ($f_{v0} \approx 0.737$), and wall-frame growth ($S_8 = 0.792$), a first-principles `CAMB 2.0.5` Boltzmann confrontation proves its early-universe physical matter density drops $32\%$ below Planck ($\omega_m^{\mathrm{eff}} = 0.0963$), failing the 215-bin Planck 2018 $TT + TE + EE$ spectra ($\chi^2 = 2616.5 / 215$, joint $\Delta\ln Z = -55$ to $-134$). Exact non-tracker virializing-wall Buchert ODEs fail to rescue it ($\chi^2_{\mathrm{DESI}} \ge 132.2$), and an exact GR Lemaître–Tolman–Bondi (LTB) $30\,\mathrm{Mpc}/h$ void yields a gravitational lapse $9{,}813\times$ smaller than Timescape requires.
2. **Survived Macro-Law — Virialization-Decoupled Coupled Dark Energy (`PS-VD-CCBH`, Tasks 9–19):** Coupling vacuum-interior energy growth to the local expansion rate $H_{\mathrm{loc}}(t)$ yields a zero-free-shape Press–Schechter decoupling law, $k_{\mathrm{eff}}(z) = 3[1 - f_{\mathrm{vir}}^{\mathrm{PS}}(z; \sigma_0)]$, adding only **one parameter ($\sigma_0$)** beyond Flat $\Lambda$CDM ($k_{\mathrm{tot}} = 7$, $\Lambda_{\mathrm{bare}} = 0$, NEC-satisfying $0 \le k_{\mathrm{eff}} \le 3$). It beats **both** Flat $\Lambda$CDM and 8-parameter $w_0 w_a$CDM across **all three** supernova compilations (Pantheon+, Union3, DES-SN5YR Dovekie), reaches **$\Delta\chi^2 = -23.75$ ($4.87\sigma$, $\Delta\mathrm{BIC} = -16.11$)** in an uncompressed 2,081-point full-Boltzmann `CAMB` fit, and independently recovers the galaxy-group virialization mass scale ($M_{\mathrm{vir}} \sim 10^{13.2}$–$10^{14.0}\,M_\odot$).
3. **Disproved — Eight Rival $\Lambda = 0$ and Beyond-$\Lambda$CDM Alternatives (Task 21):** In a head-to-head 11-model shootout across both DES-SN5YR ($N = 1{,}867$) and Pantheon+ ($N = 1{,}079$) joint pipelines, every rival $\Lambda = 0$ cosmology ($R_h = ct$ coasting, open $o$CDM, self-accelerating DGP, unvirialized $k = 3$ CCBH, and Unified Generalized Chaplygin Gas) as well as curved $o\Lambda$CDM and constant-$w$ $w$CDM fails on $\Delta\mathrm{BIC}$. `PS_VD_CCBH_MD14` and `PS_VD_CCBH_hiZ` are the **only** models with $\Delta\mathrm{BIC} < 0$ across both surveys.
4. **Disproved Micro-Carrier — Discrete Stellar/IMBH Point Lenses Above $10^{-3}\,M_\odot$ & Halo-Biased Conversion (Tasks 17, 20, 22):** Convolving $250{,}000$-ray Poisson lensing magnification PDFs against $2{,}651$ real DES-SN5YR and Pantheon+ Type Ia supernovae excludes discrete point-mass dark-energy carriers with $M \ge 9.99 \times 10^{-4}\,M_\odot$ at **$12.1\sigma$ ($\Delta\chi^2 = +147.38$, $\alpha_{\mathrm{compact}} < 0.13$)** for `MD14` and **$11.9\sigma$ ($\Delta\chi^2 = +141.37$, $\alpha_{\mathrm{compact}} < 0.14$)** for `hiZ`. Independently, solving exact relativistic covariant perturbation equations ($\nabla_\nu T^{\mu\nu}_{(m)} = -Q u^\mu_{(m)}$; Task 22) excludes halo-biased stellar conversion ($b_{\mathrm{MW}} > 1$) at **$12.8\sigma$ ($S_8 = 0.607$)** while showing that **unbiased conversion ($\delta Q / Q = \delta_m$)** matches all 18 linear-structure points simultaneously ($\chi^2 = 7.91$ across SDSS RSD, DESI DR1 Full-Shape $f\sigma_8$, DES-Y3/KiDS-1000/HSC-Y3 $S_8 = 0.774$, and ISW $A_{\mathrm{ISW}} = 1.015$; 2,099-pt grand $\Delta\chi^2 = -31.46, 5.6\sigma$). Viable physical realizations are thus restricted to **high-$z$ sub-planetary carriers ($M \ll 10^{-3}\,M_\odot$)** or a **smooth/unbiased vacuum condensate**.
5. **First-Principles 3D Cosmic Web, Blind Zero-Shot Predictions & 24-Walker Full-Boltzmann `CAMB` MCMC (Tasks 23–25):** Replacing spherical Press–Schechter with exact Sheth–Tormen ellipsoidal tidal collapse (`ST-VD-CCBH`) improves the DES-SN5YR fit ($\Delta\chi^2 = -11.26, \Delta\mathrm{BIC} = -3.73$, $M_{\mathrm{vir}}^{\mathrm{ST}} = 2.83 \times 10^{13}\,M_\odot$) alongside a $128^3$ `CAMB`-initialized 2LPT web simulation; `PS-VD-CCBH` wins **5 out of 5** blind zero-shot out-of-sample splits ($\Sigma\Delta\chi^2_{\mathrm{test}} = -89.87$ for `MD14` and $-65.19$ for `hiZ`, whereas $w_0 w_a$CDM fails 4/5 with $+36.77$); and 24-walker uncompressed 2,081-pt `CAMB` MCMC confirms $\Delta\mathrm{DIC} = -14.55$ ($\Delta\mathrm{BIC} = -9.57$, $p_D = 7.07$) for `MD14` and $\Delta\mathrm{DIC} = -8.34$ ($\Delta\mathrm{BIC} = -4.07$, $p_D = 7.50$) for `hiZ`.
6. **Surviving Unified Theory — Unimodular Screened Dark-Sector Gravity (`USDSG`, Task 26):** Confronting three concrete, ghost-free, baryon-uncoupled Lagrangian realizations through 18 `dynesty` nested-sampling runs, full `CAMB`, 17-pt structure growth, Euclid DR1 slip forecasts, and blind zero-shot cross-validation eliminates pure Symmetron thawing ($\Delta\mathrm{BIC} = +8.85$ on DES5YR) and penalizes Non-Minimal $F(\phi)R$ on CMB + $S_8$ ($\mu(0.5) = 1.045$, $\eta_{\mathrm{slip}} = 0.938$, $\chi^2_{\mathrm{Struct17}} = 19.2$), isolating **Unimodular Virial-Screened Cold Dark Matter $\to$ Smooth Condensate (`USDSG_Screened_DM2Phi`)** as the unique survivor clearing *every* gate: $\Lambda_{\mathrm{QFT}}$ decoupled via trace-free gravity, $100\%$ FRB baryons intact, $\alpha_{\mathrm{compact}} = 0$, $\Delta\ln Z = +2.82 / +7.95 / +4.12$ ($\Delta\mathrm{BIC} = -3.69 / -13.51 / -9.62$) across DES5YR / Pantheon+ / Union3, Planck CMB $240.2$ ($A_{\phi\phi} = 1.0046$), $S_8 = 0.775$ ($\chi^2_{17} = 8.0$), and zero-shot 3-SN $\Delta\chi^2 = -22.18$.
7. **Microscopic Action Audit — Automatic 3D Disformal Quenching & Canonical Kinetic No-Go (Task 27):** Testing a closed-form covariant disformal scalar action ($\tilde{g}_{\mu\nu} = e^{-2\beta_0\phi/M_{\mathrm{Pl}}}g_{\mu\nu} + M_{\mathrm{dis}}^{-4}\partial_\mu\phi\partial_\nu\phi$) directly on the $128^3$ 2LPT cosmic web proves that nonlinear halo collapse **automatically quenches** late-time coupling by **$22.6\%$** ($S_{\mathrm{hom}}(0) = 0.987 \to S_{\mathrm{web,3D}}(0) = 0.764$, zero Press–Schechter input), letting `Disformal_Web_1p` beat `Disformal_Homog_2p` across all 3 SN surveys ($\Delta\ln Z = -0.24 / +1.52 / -0.95$ vs. $-1.82 / -0.22 / -2.37$; zero-shot $-13.90$ vs. $-1.46$). **However**, canonical runaway kinetic energy ($-E^2\varphi'^2$ in our Lean-proved identity $\tilde{\rho}_{\mathrm{DE,eff}}' = -E^2\varphi'^2 + 3\Delta\Omega_c e^{-3x}$) overwhelms the $0.3\%$ CDM depletion, keeping $w_{\mathrm{eff}}(z) > -1$ everywhere and degrading Planck CMB ($259.0$, $A_{\phi\phi} = 0.966$) and $S_8 = 0.800$. This establishes a clean **Canonical Kinetic No-Go**: realizing `USDSG_Screened_DM2Phi` from a microscopic action requires suppressing late-time scalar kinetic energy (e.g., via non-canonical/cuscuton dynamics or dissipative Unimodular CDM$\to\tilde{\Lambda}$ transfer).
8. **Zero-Kinetic Unimodular 3D-Web Dissipative Condensate (`Unimod_ZeroLambda_Web_Rvir`, Task 28):** Removing scalar kinetic energy via trace-free unimodular energy exchange ($\nabla_\nu\tilde{\Lambda} = -8\pi G J_\nu$) with **exact $\Lambda_{\mathrm{bare}} = 0$ ($\Lambda_{\mathrm{inf}} \equiv 0$)**, **zero Press–Schechter / Sheth–Tormen formulas**, **zero Madau–Dickinson SFR**, **zero ghosts** ($w_{\mathrm{cond}}(z) = -[1 - f_{\mathrm{vir,3D}}(z)] \in [-1, 0]$), **zero compact objects** ($\alpha_{\mathrm{compact}} = 0$), and **$100\%$ conserved FRB baryons** confirms our Lean-proved Pure-$\Lambda$ No-Thawing theorem (`Unimod_PureLambda_Web` fails all 3 SN surveys) while **`Unimod_ZeroLambda_Web_Rvir`** ($k_{\mathrm{cosmo}} = 3$, freeing only the 3D $128^3$ 2LPT cosmic-web smoothing scale $R_{\mathrm{vir}}$) **sweeps all three supernova surveys** ($\Delta\ln Z = +3.90 / +6.58 / +3.90$, $\Delta\mathrm{BIC} = -1.60 / -8.84 / -5.69$ across DES5YR / Pantheon+ / Union3, converging on $R_{\mathrm{vir}} = 7.5\text{--}9.7\,\mathrm{Mpc}/h$), **beats Flat $\Lambda$CDM on both full-Boltzmann Planck CMB ($246.1$ vs. $251.9$, $A_{\phi\phi} = 0.9853$) and 17-pt structure ($12.1$ vs. $16.8$, $S_8 = 0.796$)**, achieves ghost-free phantom crossing + automatic halo thawing ($w_{\mathrm{eff}}(2 \to 0) = -1.13 \to -0.91$, $3.8\%$ CDM depletion), and wins blind zero-shot 3-SN transfer by **$\Delta\chi^2 = -16.84$**.
9. **Real N-body Validation of the Cosmic-Web Inputs (Task 29):** Task 28 drew its screening and virialized fraction from one 2LPT realization with a free smoothing scale and a hand-set $200\bar\rho$ rule. Task 29 replaces that with a genuine particle-mesh N-body run ($128^3$ particles, $256^3$ force mesh, $L = 256\,\mathrm{Mpc}/h$, FoF $b = 0.2$ halos). **Two corrections to the toy:** (i) the real late-time quenching is only **$\sim 10\%$** ($S_{\mathrm{web}}(0) = 0.887$ at 2 Mpc/$h$, $0.947$ at 4 Mpc/$h$, vs. $S_{\mathrm{hom}} = 0.987$), not the toy's $22.6\%$; (ii) FoF halo mass fractions exceed Sheth–Tormen by $+14\%$ to $+79\%$ (resolution-limited PM, one realization). **The model nevertheless survives:** refitting with the measured $S_{\mathrm{web}}(z)$ and the FoF mass fraction above a threshold $M_{\min}$ ($k_{\mathrm{cosmo}} = 3$, $\Lambda_{\mathrm{bare}} = 0$, no $R_{\mathrm{vir}}$, no Press–Schechter) still sweeps all three SN surveys ($\Delta\ln Z = +3.93 / +6.52 / +4.15$, $\Delta\mathrm{BIC} = -1.57 / -8.89 / -5.70$), is insensitive to mesh resolution ($\Delta\ln Z$ shifts by $\le 0.3$), and gives **$\log_{10}M_{\min} = 13.98^{+0.26}_{-0.20} / 13.67^{+0.18}_{-0.12} / 13.81^{+0.29}_{-0.21}\ M_\odot/h$**, matching the independent PS halo scale of Tasks 12/19/25. This supersedes Task 28's large-$R_{\mathrm{vir}}$ reading as an artifact of the toy. Full-Boltzmann: Planck CMB $247.6$, 17-pt structure $12.3$, zero-shot $-17.31$. A 4-parameter variant freeing $z_{\mathrm{dis}}$ gives the best structure fit (CMB $244.5$, $S_8 = 0.775$, $\chi^2_{17} = 8.0$, zero-shot $-21.64$) but a worse DES-SN5YR BIC ($+4.75$). **Caveats:** one realization in a 256 Mpc/$h$ box; the fitted $M_{\min}$ corresponds to only $\sim 50\text{--}150$ particles; the simulation uses a flat-$\Lambda$CDM background; the dissipative coupling form itself is still phenomenological.
10. **$P(X,\phi)$ Scalar No-Go, Relativistic Perturbations + ISW & Stage-IV Forecasts (Task 30):** Confronting general ghost-free scalar Lagrangians $P(X,\phi) = X + \alpha X^2 - V(\phi)$ (canonical runaway, flat $\lambda = 0$, hilltop $V_0 e^{-c\phi^2/2}$, and causal $k$-essence with $c_s^2 \in [1/3, 1]$) on the Task 29 N-body web proves none can simultaneously cross $w_{\mathrm{eff}}(1.5) < -1.03$ and thaw to $w_{\mathrm{eff}}(0) > -0.94$, isolating Henneaux–Teitelboim unimodular exchange ($\nabla_\nu\tilde{\Lambda} = -8\pi G J_\nu$) as the minimal ghost-free realization (`KessenceNoGo.lean`). Integrating exact relativistic Newtonian-gauge coupled perturbations ($\nabla_\nu T^{\mu\nu}_{(c)} = -Q u^\mu_{(c)}$) through 18 structure + ISW points cuts `Flat_LCDM`'s $\chi^2_{18} = 22.12$ ($S_8 = 0.818$) down to **$10.78$ ($S_8 = 0.790$, $A_{\mathrm{ISW}} = 1.018$)** for 1p and **$8.38$ ($S_8 = 0.769$, $A_{\mathrm{ISW}} = 1.003$)** for 2p, while halo-biased conversion fails at $\chi^2_{18} = 48.41$ ($\Delta\chi^2 = +37.6$, $6.1\sigma$). Stage-IV forecasts predict $\max|\Delta H / H_{\Lambda\mathrm{CDM}}| = 1.41\%$–$1.68\%$ at $z \approx 0.3$–$0.5$ (DESI Y5/Euclid), 20-yr Sandage–Loeb drift $\Delta v(0.7) = +4.75\,\mathrm{cm\,s^{-1}}$ (vs. $+5.15$ in $\Lambda$CDM, ELT/ANDES), and exact GR gravitational slip ($\eta_{\mathrm{slip}} = 1.000$, Euclid DR1).
11. **Official `Cobaya` Planck 2018 (`Commander lowT` + `SimAll lowE` + `Plik-lite TTTEEE` + `Planck Lensing`) Joint Audit (Task 31):** Replacing our earlier 215-bin compressed CMB proxy and Gaussian $\tau$ prior with the official `Cobaya 3.6.2` Planck 2018 likelihood suite ($N_{\mathrm{eff}} = 2{,}547$) + DESI DR2 + DES-SN5YR + 32 Cosmic Chronometers locks $\tau$ via real `SimAll` low-$\ell$ $EE$ (`0.0547`–`0.0552`, forcing `Flat_LCDM` up to `0.0585`). Both **`PS_VD_CCBH_MD14`** ($\Delta\chi^2 = -11.23, \Delta\mathrm{BIC} = -3.39$, $S_8 = 0.790$) and **`NBody_ZeroLambda_Mmin`** ($\Lambda_{\mathrm{bare}} = 0$, $\Delta\chi^2 = -8.75, \Delta\mathrm{BIC} = -0.91$, $S_8 = 0.803$) beat **both** `Flat_LCDM` ($\Delta\mathrm{BIC} = 0$) and `w0waCDM` ($\Delta\chi^2 = -10.83, \Delta\mathrm{BIC} = +4.86$), improving every single probe (`lowE`, `Plik`, `DESI`, `DES5YR`).
12. **Covariant Henneaux–Teitelboim $\theta_+$-Screened Action & Horndeski $G_3$ Audit (Task 32):** Closing the remaining theoretical gap, testing Horndeski $G_3$ Kinetic Gravity Braiding ($\mathcal{L}_\phi = \pm X + g_3 X \Box\phi - V$) on the Task 29 N-body web shows $+X$ stays ghost-free ($Q_s = 1.000$) yet pinned at $w_{\mathrm{eff}} > -0.964$ (never crossing $-1$), while braided $-X$ hits $Q_s \le 0$ early-universe ghost boundaries. By contrast, **Henneaux–Teitelboim Unimodular Gravity** ($S_{\mathrm{HT}}$) coupled to a **Brown–Kuchař two-phase CDM congruence** via the covariant expansion switch $\theta_+ = \max(\nabla_\mu u^\mu_c, 0)$ and disformal density screening $S_{\mathrm{dis}}(\rho_c)$ uniquely reproduces `NBody_ZeroLambda_Mmin` ($w_{\mathrm{eff}}(2 \to 0) = -1.123 \to -0.909$, $3.6\%$ CDM depletion, $\Lambda_{\mathrm{bare}} = 0$, machine-checked in `UnimodularCovariantAction.lean`).

---

## Table 1 — Headline Full-Boltzmann (`CAMB` 2,081-Point) & Triple-SN Scorecard

Uncompressed joint optimization varying all $6$–$8$ cosmological and primordial parameters $(\Omega_m, \sigma_0, H_0, \omega_b, A_s, n_s, \tau)$ directly inside `CAMB 2.0.5` (`DarkEnergyPPF`) across DES-SN5YR Dovekie + DESI DR2 (13 pts) + Planck 2018 binned $TT + TE + EE$ (215 bins) + exact CMB lensing $C_L^{\phi\phi}$ + 32 Cosmic Chronometers (Tasks 16, 17, 19), alongside nested-sampling $\Delta\ln Z$ across all three SN compilations (Tasks 12, 13, 16):

| Model | $k_{\mathrm{tot}}$ | $\Delta\chi^2_{\mathrm{full}}$ (2,081 pts) | $\Delta\mathrm{BIC}_{\mathrm{full}}$ | Planck CMB ($215$ bins) | Lensing $A_{\phi\phi}$ | DESI DR2 ($13$ pts) | Historic BAO ($12$ pts) | Pantheon+ / Union3 / DES5YR ($\Delta\ln Z$) | $M_{\mathrm{vir}}$ [$10^{13}\,M_\odot$] (Task 19 $1\sigma$) | Surviving Baryons |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Flat $\Lambda$CDM** ($\Lambda \neq 0$) | 6 | $0.00$ | $0.00$ | $237.8$ | $0.9682$ | $13.8$ | $13.80$ | $0.00$ / $0.00$ / $0.00$ | — | $100\%$ |
| **$w_0 w_a$CDM** (phantom CPL) | 8 | $-21.92$ | $-6.63$ | $229.9$ | $0.9953$ | $9.8$ | $14.09$ | $+7.28$ / $+2.45$ / $+0.16$ | — | $100\%$ |
| **`PS_VD_CCBH_MD14`** ($\Lambda = 0$) | **7** | **$-23.75$ ($4.87\sigma$)** | **$-16.11$** | **$228.6$** | **$1.0010$** | **$9.4$** | $13.63$ | **$+8.79$ / $+4.33$ / $+2.98$** | **$3.96^{+1.57}_{-1.09}$** | $44.8\%$ |
| **`PS_VD_CCBH_hiZ`** ($\Lambda = 0$) | **7** | **$-16.76$ ($4.10\sigma$)** | **$-9.12$** | $232.7$ | $0.9844$ | $10.3$ | **$13.20$** | **$+7.10$ / $+2.72$ / $+2.11$** | **$9.31^{+3.93}_{-2.67}$** | **$85.0\%$** |

*External observational benchmarks: Planck+ACT lensing $A_{\phi\phi} = 1.012 \pm 0.018$; Macquart et al. (2020) FRB surviving low-$z$ IGM baryons $> 53\%$ ($1\sigma$); Valcin et al. (2020) globular-cluster cosmic age $t_0 = 13.50 \pm 0.27\,\mathrm{Gyr}$ (`MD14`: $13.76\,\mathrm{Gyr}$; `hiZ`: $13.78\,\mathrm{Gyr}$).*

---

## Table 2 — Rival-Model Graveyard: 11-Model Head-to-Head Shootout (Task 21)

Identical-pipeline comparison (`src/task21_rival_models_shootout.py`) across **DES-SN5YR Joint** ($N = 1{,}867$: DES-SN5YR Dovekie + DESI DR2 + Planck + 32 CC) and **Pantheon+ Joint** ($N = 1{,}079$: Pantheon+ $z \ge 0.055$ + DESI DR2 + Planck + 32 CC):

| Model | $\Lambda_{\mathrm{bare}}$ | $k_{\mathrm{cosmo}}$ | DES5YR $\Delta\chi^2$ | DES5YR $\Delta\mathrm{BIC}$ | Pantheon+ $\Delta\chi^2$ | Pantheon+ $\Delta\mathrm{BIC}$ | Verdict & Physical Mechanism |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **`PS_VD_CCBH_MD14`** | $0$ | $3$ | **$-11.11$** | **$-3.58$** | $-21.71$ | **$-14.73$** | **Wins both surveys** (virialization thawing, NEC-obeying) |
| **`PS_VD_CCBH_hiZ`** | $0$ | $3$ | **$-9.96$** | **$-2.42$** | $-18.14$ | **$-11.15$** | **Wins both surveys** + passes FRB baryon census ($85\%$) |
| **$w_0 w_a$CDM (CPL)** | $\neq 0$ | $4$ | $-10.74$ | $+4.32$ | **$-21.97$** | $-8.00$ | Loses BIC on DES-SN5YR; crosses phantom divide ($w < -1$) |
| **Flat $\Lambda$CDM** | $\neq 0$ | $2$ | $0.00$ | $0.00$ | $0.00$ | $0.00$ | Baseline reference ($w = -1$ everywhere) |
| **Curved $o\Lambda$CDM** | $\neq 0$ | $3$ | $-5.34$ | $+2.19$ | $-5.49$ | $+1.49$ | Disfavoured on BIC ($\Omega_k \approx +0.0025$ insufficient) |
| **Constant-$w$ $w$CDM** | $\neq 0$ | $3$ | $-1.36$ | $+6.17$ | $-4.15$ | $+2.84$ | Disfavoured on BIC (cannot thaw at $z < 0.5$ without breaking CMB) |
| **Unified Chaplygin Gas** | $0$ | $3$ | $-1.27$ | $+6.26$ | $-2.68$ | $+4.30$ | **Disproved:** freezes toward $w = -1$ at $z \to 0$ (opposite to DESI) |
| **Unvirialized $k = 3$ CCBH** | $0$ | $2$ | $+13.12$ | $+13.12$ | $+15.82$ | $+15.82$ | **Disproved** ($3.7\sigma$–$5.9\sigma$ in full `CAMB`): lacks halo decoupling |
| **$R_h = ct$ Coasting** | $0$ | $2$ | $+298.37$ | $+298.37$ | $+193.06$ | $+193.06$ | **Disproved** even with free $r_d$ and zero CMB penalty ($\chi^2_{\mathrm{DESI}} = 187.1$) |
| **Self-Accelerating DGP** | $0$ | $2$ | $+330.96$ | $+330.96$ | $+257.46$ | $+257.46$ | **Disproved:** stuck at $w_{\mathrm{eff}} > -0.8$, breaking CMB + BAO + SNe |
| **Open $o$CDM (no $\Lambda$)** | $0$ | $2$ | $+46{,}800.7$ | $+46{,}800.7$ | $+46{,}447.8$ | $+46{,}447.8$ | **Disproved:** catastrophic acoustic & late-time deceleration failure |

*(Two-Domain Buchert–Timescape is separately falsified by Planck 2018 215-bin $TT + TE + EE$ at $\Delta\chi^2 \approx +2{,}384$ in Task 7.)*

---

## Table 3 — Kill-Switch & Astrophysical Audit Matrix (Tasks 7, 8, 17, 18, 20)

| Physical / Observational Test | Two-Domain Timescape | `PS-VD-CCBH` (`MD14` & `hiZ`) |
| :--- | :--- | :--- |
| **1. Planck 2018 CMB & Fluid Sound Speed** | **Falsified (Task 7):** $\omega_m^{\mathrm{eff}} = 0.0963 \implies \chi^2 = 2616.5 / 215$; CMB fit ($f_{v0} = 0.549$) is $6.3\sigma$ below Pantheon+. | **Passed (Tasks 16, 18):** $\chi^2_{\mathrm{CMB}} = 228.6 / 215$, $A_{\phi\phi} = 1.0010$; `DarkEnergyFluid` $c_s^2 \in [10^{-4}, 1]$ shifts $\Delta\chi^2 < 10^{-4}$, $\Delta\sigma_8 = 0$. |
| **2. Non-Tracker ODE & Multi-Cut Low-$z$ PV** | **Falsified (Tasks 7–8):** Joint $\Delta\ln Z = -55$ to $-134$; exact non-tracker Buchert ODE gives $\chi^2_{\mathrm{DESI}} \ge 132.2$. | **Passed (Task 18):** Wins all 6 Pantheon+ $z_{\min} \in [0, 0.10]$ cuts ($\Delta\mathrm{BIC} = -54.1$ to $-13.8$) and $\sigma_v = 250\,\mathrm{km\,s^{-1}}$ PV ($\Delta\mathrm{BIC} = -47.1$). |
| **3. Exact GR LTB Lapse & Binary Pulsars** | **Falsified (Task 18):** Exact GR LTB $30\,\mathrm{Mpc}/h$ void ($\mathrm{HamRes} = 3.3 \times 10^{-14}$) yields $|\Delta\Phi|/c^2 = 3.76 \times 10^{-5}$ ($9{,}813\times$ too small). | **Passed (Task 18):** Exact GR $2 \times 10^{13}\,M_\odot$ group collapse drives $k_{\mathrm{loc}}: 2.999 \to 0$ at turnaround ($\delta_{\mathrm{ta}} = 4.56$); $\dot{P}_b = 0$ for PSR J0514–4002E, Gaia BH1/BH2, NGC 3201. |
| **4. Structure Growth ($S_8$ & 8-Point RSD)** | **Late-Time Only (Task 5):** Wall-frame ODE gives $S_8 = 0.792$ ($\chi^2_{\mathrm{RSD}} = 11.2$), but early $A_s / \omega_m$ fails CMB. | **Passed (Task 18):** Smooth-to-clustered bracket gives $S_8 \in [0.775, 0.825]$ (`MD14`) and $[0.803, 0.816]$ (`hiZ`), 8-pt RSD $\chi^2 = 7.0$–$7.1$. |
| **5. Macquart FRB Baryon Census & CXB X-Rays** | **N/A** ($100\%$ baryons conserved, $\Lambda = 0$ dust). | **Selects `hiZ` (Tasks 17, 20):** Filament Bondi–Hoyle X-rays $< 0.01\%$ CXB; FRB census ($> 53\%$ surviving IGM baryons) favours `hiZ` ($85.0\%$) over baryon-only `MD14` ($44.8\%$). |
| **6. SN Ia Point-Mass Lensing Skewness ($2{,}651$ SNe)** | **N/A** (no compact-object dark sector). | **$12\sigma$ Carrier Exclusion (Task 20):** Point lenses with $M \ge 10^{-3}\,M_\odot$ excluded at $\Delta\chi^2 = +147.4$ ($12.1\sigma$, $\alpha_{\mathrm{compact}} < 0.13$); carrier must have $M \ll 10^{-3}\,M_\odot$ or be smooth. |
| **7. Covariant Perturbations ($\nabla_\nu T^{\mu\nu}_{(m)} = -Q u^\mu_{(m)}$)** | **N/A** | **Unbiased Wins / Halo-Biased Excluded (Task 22):** Unbiased ($b = 1$) hits $S_8 = 0.774$, 18-pt structure $\chi^2 = 7.91$ (vs. $\Lambda$CDM $15.62$, $w_0 w_a$CDM $24.96$); halo-biased ($b = b_{\mathrm{MW}}$) excluded at $12.8\sigma$. |

---

## Table 4 — Blind Zero-Shot Cross-Validation & Full-Boltzmann `CAMB` MCMC (Tasks 24–25)

Out-of-sample predictive $\Delta\chi^2_{\mathrm{test}}$ vs. Flat $\Lambda$CDM with **cosmological parameters locked on $D_{\mathrm{train}}$ and zero refitting on $D_{\mathrm{test}}$** (Task 24), plus 24-walker uncompressed 2,081-point `CAMB` MCMC Deviance Information Criterion $\Delta\mathrm{DIC}$ (Task 25):

| Model | No-SN $\to$ All 3 SN Surveys | Low-$z$ $\to$ High-$z$ + CMB $\theta_*$ | High-$z$ $\to$ Low-$z$ Thawing | Pantheon+ $\to$ DES5YR + U3 | DES5YR $\to$ Pantheon+ + U3 | **5-Split Zero-Shot $\Sigma\Delta\chi^2$** | **24-Walker `CAMB` MCMC $\Delta\mathrm{DIC}$** |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Flat $\Lambda$CDM** ($k_{\mathrm{tot}} = 6$) | $0.00$ | $0.00$ | $0.00$ | $0.00$ | $0.00$ | $0.00$ | $0.00$ ($p_D = 6.30$) |
| **Constant-$w$ $w$CDM** | $+15.26$ | $+565.56$ | $+17.47$ | $-7.63$ | $-6.60$ | $+584.05$ | — |
| **$w_0 w_a$CDM (CPL)** ($k_{\mathrm{tot}} = 8$) | $+19.83$ | $+17.07$ | $+12.29$ | $+3.27$ | $-15.70$ | **$+36.77$ (fails 4/5)** | — |
| **`PS_VD_CCBH_MD14`** ($k_{\mathrm{tot}} = 7$) | **$-22.32$** | **$-42.83$** | **$-6.70$** | $-2.18$ | **$-15.85$** | **$-89.87$ (wins 5/5)** | **$-14.55$ ($p_D = 7.07$)** |
| **`PS_VD_CCBH_hiZ`** ($k_{\mathrm{tot}} = 7$) | **$-21.63$** | **$-19.55$** | **$-4.15$** | **$-5.85$** | $-14.02$ | **$-65.19$ (wins 5/5)** | **$-8.34$ ($p_D = 7.50$)** |

---

## Visual Gallery

### 1. Why Two-Domain Timescape Fails the Planck 2018 CMB (Task 7)
![First-Principles CAMB CMB Confrontation of Two-Domain Timescape](results/figures/fig6_cmb_power_spectrum.png)
*Figure 6 — First-principles `CAMB 2.0.5` spectra vs. Planck 2018 binned $TT, TE, EE$ (215 multipole bins). At the late-time Pantheon+/DESI best fit ($f_{v0} = 0.737$), acoustic peak locations match ($\ell_1 = 222$ vs. $220$) but $\omega_m^{\mathrm{eff}} = 0.0963$ catastrophically distorts peak-height ratios ($\chi^2 = 2616.5 / 215$), while fitting Planck ($f_{v0} = 0.549$) induces a $6.3\sigma$ split with supernovae.*

### 2. Local-Expansion GR Decoupling & Galaxy-Group Halo Scale (Task 12)
![Press-Schechter GR Virialization Decoupling and Inferred Halo Mass Scale](results/figures/fig8_gr_virial_ccbh_astrophysics.png)
*Figure 8 — Left: Parameter-free shape $k_{\mathrm{eff}}(z) = 3[1 - f_{\mathrm{vir}}^{\mathrm{PS}}(z; \sigma_0)]$ vs. Farrah et al. (2023) ellipticals, GWTC-3 bounds, and virialized local hosts ($k_{\mathrm{loc}} = 0$). Right: Mapping cosmologically inferred $\sigma_0$ through exact `CAMB` $\sigma(M, z = 0)$ independently lands on galaxy groups and filament walls ($10^{13}$–$10^{14}\,M_\odot$).*

### 3. Cross-Survey Consistency Across Pantheon+, DES-SN5YR & Chronometers (Task 13)
![Multi-Survey BIC Scorecard Across Pantheon+, DES-SN5YR Dovekie, and Cosmic Chronometers](results/figures/fig9_multisurvey_challenger_consistency.png)
*Figure 9 — Left: $\Delta\mathrm{BIC}$ vs. Flat $\Lambda$CDM across Pantheon+ and 2025 DES-SN5YR Dovekie. Right: 32 Cosmic Chronometers $H(z)$ ($\chi^2_{\mathrm{CC}} = 14.9$–$15.1$).*

### 4. Kill-Switch Stress Tests & Stage-IV Forecasts (Tasks 18–19)
![Kill-Switch Stress Tests and Next-Generation Forecasts](results/figures/fig10_killswitches_and_forecasts.png)
*Figure 10 — (A) Pantheon+ $z_{\min}$ and peculiar-velocity $\Delta\mathrm{BIC}$ stability; (B) exact GR LTB turnaround decoupling ($2 \times 10^{13}\,M_\odot$, $k_{\mathrm{loc}} \to 0$) and $S_8$ clustering bracket; (C) DESI Y5 / Euclid $\Delta H / H_{\Lambda\mathrm{CDM}}$ expansion signature; (D) ELT/ANDES 20-year Sandage–Loeb redshift drift.*

### 5. $12\sigma$ Point-Lens Carrier Exclusion & 11-Model Shootout (Tasks 20–21)
![Tasks 20-21 Point-Lens Exclusion, Carrier Regimes, and Rival-Model Shootout](results/figures/fig11_lensing_and_graveyard.png)
*Figure 11 — (A) Real SN Ia lensing skewness exclusion ($\Delta\chi^2$ vs. $\alpha_{\mathrm{compact}}$ across $2{,}651$ DES-SN5YR + Pantheon+ SNe); (B) Einstein radius $R_E(M)$ vs. SN Ia photosphere $R_{\mathrm{SN}} = 10^{15}\,\mathrm{cm}$, separating excluded stellar/IMBH point lenses ($M \ge 10^{-3}\,M_\odot$) from viable sub-planetary or smooth carriers; (C) Task 21 symlog $\Delta\mathrm{BIC}$ graveyard across 10 challengers; (D) exact analytic $w_{\mathrm{eff}}(z)$ explaining why virialization thawing succeeds while Chaplygin freezing and DGP fail.*

### 6. Covariant Perturbations, $128^3$ 2LPT Web, Zero-Shot Predictions & `CAMB` MCMC (Tasks 22–25)
![Tasks 22-25 Covariant Perturbations, 3D 2LPT Web, Zero-Shot Cross-Validation, and Full CAMB MCMC](results/figures/fig12_deep_validation.png)
*Figure 12 — (A) Exact relativistic covariant perturbation growth $f_{\mathrm{vel}}(z)\sigma_8(z)$ vs. SDSS/eBOSS RSD and DESI DR1 Full-Shape ($b = 1$ unbiased carrier matches DES/KiDS/HSC $S_8 = 0.774$ with $\chi^2_{18} = 7.9$, while halo-biased stellar conversion $b = b_{\mathrm{MW}}$ is excluded at $12.8\sigma$); (B) $128^3$ 3D 2LPT cosmic-web coupling and Sheth–Tormen ellipsoidal tidal collapse ($\Delta\mathrm{BIC} = -3.73$, $M_{\mathrm{vir}}^{\mathrm{ST}} = 2.83 \times 10^{13}\,M_\odot$); (C) 5-split blind zero-shot cross-validation (`PS-VD-CCBH` wins 5/5 vs. $w_0 w_a$CDM failing 4/5); (D) 24-walker uncompressed 2,081-point `CAMB` MCMC posteriors vs. Fisher Gaussian limits.*

### 7. Unimodular Screened Dark-Sector Gravity: Lagrangian Shootout & Euclid Slip (Task 26)
![Task 26 Unimodular Screened Dark-Sector Gravity Confrontation and Euclid DR1 Slip](results/figures/fig13_usdsg_confrontation.png)
*Figure 13 — (A) 18-run `dynesty` Bayesian Penalty Test ($\Delta\ln Z$) across DES-SN5YR, Union3, and Pantheon+; (B) simultaneous full-Boltzmann Planck 215-bin CMB vs. 17-point linear structure growth (isolating `USDSG_Screened_DM2Phi` in the lower-left win zone: $S_8 = 0.775, A_{\phi\phi} = 1.0046$, $100\%$ surviving baryons, $\alpha_{\mathrm{compact}} = 0$); (C) ghost-free effective $w_{\mathrm{eff}}(z)$ across all three USDSG branches; (D) falsifiable Euclid DR1 gravitational slip ($\mu, \Sigma, \eta_{\mathrm{slip}}$) for the non-minimal $F(\phi)R$ branch vs. exact GR in screened cluster cores.*

### 8. Microscopic Disformal Action: 3D Halo Quenching & Canonical Kinetic No-Go (Task 27)
![Task 27 Unimodular Disformal Microscopic Action — 3D Halo Quenching and Canonical Kinetic No-Go](results/figures/fig14_disformal_micro.png)
*Figure 14 — (A) Direct $128^3$ 2LPT cosmic-web disformal screening $\langle S_{\mathrm{dis}}(\rho_{\mathrm{DM}})\rangle_{\mathrm{mass}}$ vs. homogeneous $S_{\mathrm{hom}}(z)$ at $M_{\mathrm{dis}} \approx 2.9\,\mathrm{meV}$ ($22.6\%$ automatic late-time halo quenching without Press–Schechter input); (B) 9-run `dynesty` Bayesian Penalty Test showing 3D web quenching beats homogeneous disformal on all 3 SN surveys yet falls short of `USDSG_Screened_DM2Phi`; (C) Planck 2018 CMB vs. $S_8$ kinetic drag; (D) exact $w_{\mathrm{eff}}(z)$ illustrating the Canonical Kinetic-Energy No-Go.*

### 9. Zero-Kinetic Unimodular 3D-Web Dissipative Condensate ($\Lambda_{\mathrm{bare}} = 0$, Task 28)
![Task 28 Zero-Kinetic Unimodular 3D-Web Dissipative Condensate](results/figures/fig15_unimodular_dissipative.png)
*Figure 15 — (A) 12-run `dynesty` Bayesian Penalty Test: Pure $\tilde{\Lambda}$ fails to thaw, fixed $R=3.6\,\mathrm{Mpc}/h$ over-thaws, while `Unimod_ZeroLambda_Web_Rvir` ($\Lambda_{\mathrm{inf}} \equiv 0$, $100\%$ 3D 2LPT web) sweeps all three SN surveys ($\Delta\ln Z = +3.90 / +6.58 / +3.90$); (B) simultaneous Planck CMB ($246.1$) vs. 17-pt structure ($12.1$) win zone beating Flat $\Lambda$CDM on both axes; (C) Zero-Kinetic Master Equation in $w_{\mathrm{eff}}(z)$ ($-1.13 \to -0.91$, $3.8\%$ DM depletion, $100\%$ baryons); (D) independent 3-survey convergence on the cluster/supergroup virialization scale $R_{\mathrm{vir}} = 7.5\text{--}9.7\,\mathrm{Mpc}/h$.*

### 10. Real N-body Validation of the Cosmic-Web Inputs (Task 29)
![Task 29 PM N-body validation of the cosmic-web inputs](results/figures/fig16_nbody_validation.png)
*Figure 16 — (A) mass-averaged screening from a real PM N-body run vs. the homogeneous value and the Task 28 2LPT toy (real late-time quenching $\sim 10\%$, not $22.6\%$); (B) FoF halo mass fraction vs. Sheth–Tormen at $z = 0$ (FoF excess $+14\%$ to $+79\%$); (C) the 3-for-3 SN sweep survives with N-body inputs, at both mesh resolutions; (D) fitted halo threshold $M_{\min}$ per survey against the independent Task 12/19/25 PS scale.*

### 11. $P(X,\phi)$ Scalar No-Go, Relativistic Perturbations + ISW & Stage-IV Forecasts (Task 30)
![Task 30 P(X,phi) No-Go, Relativistic Perturbations + ISW and Stage-IV Forecasts](results/figures/fig17_task30_complete.png)
*Figure 17 — (A) General $P(X,\phi)$ scalar Lagrangians vs. the DESI DR2 phantom-crossing + thawing target ($w_{1.5} < -1.03, w_0 > -0.94$); (B) exact relativistic Newtonian-gauge 18-pt structure + ISW breakdown (`NBody_ZeroLambda_Mmin` cuts $\chi^2_{18}$ from $22.1$ to $10.8$ / $8.4$, while halo-biased conversion fails at $48.4$); (C) DESI Y5 / Euclid $\Delta H/H_{\Lambda\mathrm{CDM}}$ expansion signature; (D) ELT/ANDES 20-year Sandage–Loeb redshift drift.*

### 12. Official `Cobaya` Planck 2018 (`lowT + SimAll lowE + Plik-lite + Lensing`) Audit (Task 31)
![Task 31 Official Cobaya Planck 2018 Audit](results/figures/fig18_cobaya_planck.png)
*Figure 18 — (A) Joint $\Delta\chi^2$ and $\Delta\mathrm{BIC}$ ($N_{\mathrm{eff}} = 2{,}547$) across official `Cobaya 3.6.2` Planck 2018 + DESI DR2 + DES-SN5YR + CC (`PS_VD_CCBH_MD14` $\Delta\mathrm{BIC} = -3.39$, `NBody_ZeroLambda_Mmin` $\Delta\mathrm{BIC} = -0.91$, vs. `w0waCDM` $+4.86$); (B) probe-by-probe $\Delta\chi^2$ breakdown; (C) real `SimAll` $\tau$ anchor vs. $S_8$; (D) $(H_0, \Omega_b h^2)$ consistency.*

### 13. Covariant Action Landscape: Horndeski $G_3$ No-Go vs. Henneaux–Teitelboim $\theta_+$-Screened Action (Task 32)
![Task 32 Covariant Action Landscape](results/figures/fig19_covariant_action.png)
*Figure 19 — (A) Unified $(w_{\mathrm{eff}}(1.5), w_{\mathrm{eff}}(0))$ plane showing all tested scalar and Horndeski $G_3$ Lagrangians miss the DESI DR2 phantom-crossing + thawing target, while the Henneaux–Teitelboim $\theta_+$-screened action lands squarely inside; (B) Brown–Kuchař two-phase $w_{\mathrm{cond}}(z) = -(1 - f_{\mathrm{vir,NB}}) \ge -1$ vs. emergent ghost-free $w_{\mathrm{eff}}(z)$.*

### Animations (`results/figures/`)
* [`results/figures/anim1_cosmic_web_and_weff.mp4`](results/figures/anim1_cosmic_web_and_weff.mp4) (`1.39 MB`) — Synchronized $z = 4.5 \to 0$ evolution of the $128^3$ `CAMB`-initialized cosmic-web slab alongside $w_{\mathrm{eff}}(z)$, $\langle S_{\mathrm{web}}\rangle(z)$, and $f_{\mathrm{vir}}(z)$ (`src/generate_animations.py`).
* [`results/figures/anim2_32task_probe_gauntlet.mp4`](results/figures/anim2_32task_probe_gauntlet.mp4) (`0.39 MB`) — Animated 6-probe gauntlet comparing Two-Domain Timescape, Point-Lens CCBH, Scalar $P(X,\phi)$/Horndeski $G_3$, $w_0 w_a$CDM, and the surviving N-Body HT Unimodular Condensate ($\Lambda_{\mathrm{bare}} = 0$).
* [`results/figures/anim3_3d_cosmic_web_flythrough.mp4`](results/figures/anim3_3d_cosmic_web_flythrough.mp4) (`2.79 MB`) — 3D rotating `CAMB`-initialized cosmic-web flythrough ($256\,\mathrm{Mpc}/h$ box, $z = 4.5 \to 0$) showing diffuse $\theta_+ > 0$ filaments vs. gold $\theta_+ \le 0$ virialized halos (`src/generate_anim3_3d_web.py`).

---

## Core Theoretical Law & Falsifiable Predictions

In general relativity, vacuum-interior energy coupled to the local metric expansion rate $H_{\mathrm{loc}}(t)$ evolves as $\mathrm{d}\ln M / \mathrm{d}t = 3 H_{\mathrm{loc}}(t)$ (Croker & Weiner 2019; Cadoni et al. 2023). Partitioning cosmic matter between unvirialized expanding filaments ($H_{\mathrm{loc}} = \bar{H} \implies k_{\mathrm{loc}} = 3$) and virialized walls/groups/clusters ($H_{\mathrm{loc}} = 0 \implies k_{\mathrm{loc}} = 0$) yields a population-averaged coupling law with zero free shape parameters:

$$k_{\mathrm{eff}}(z) = 3\left[1 - f_{\mathrm{vir}}^{\mathrm{PS}}(z; \sigma_0)\right], \qquad f_{\mathrm{vir}}^{\mathrm{PS}}(z; \sigma_0) = \mathrm{erfc}\!\left(\frac{1.686}{\sqrt{2}\,\sigma_0\,D(z)/D(0)}\right).$$

**Sharpest Upcoming Observational Tests:**
1. **DESI Y5 & Euclid Radial BAO + Full-Shape RSD:** $\max|\Delta H(z)/H_{\Lambda\mathrm{CDM}}(z)| = 1.02\%$ (`hiZ`) to $1.39\%$ (`MD14`) peaking at $z \approx 0.4$, with tight clustering $S_8 \in [0.803, 0.816]$ (`hiZ`) and zero sound-speed imprint ($c_s^2$ shift $< 10^{-4}$).
2. **ELT / ANDES 20-Year Sandage–Loeb Redshift Drift:** $\Delta v(z = 0.7) \approx +4.84\,\mathrm{cm\,s^{-1}}$ (vs. $+5.48\,\mathrm{cm\,s^{-1}}$ in Flat $\Lambda$CDM) and $\Delta v(z = 3.0) = -5.15$ to $-5.28\,\mathrm{cm\,s^{-1}}$.
3. **Sub-Planetary Microlensing vs. Smooth Vacuum Condensate:** Because Task 20 rules out $M \ge 10^{-3}\,M_\odot$ point lenses at $12\sigma$, Roman Space Telescope / Subaru HSC finite-source microlensing below $10^{-4}\,M_\odot$ and LVK O5 environmental merger tests ($k_{\mathrm{loc}} = 0$ in virialized groups vs. $k_{\mathrm{loc}} \approx 3$ in unvirialized field filaments for the sub-dominant $\alpha_{\mathrm{compact}} < 0.13$ stellar BH population) directly test whether any compact fraction participates.

---

## Machine-Checked Lean 4 Formalization (`formal/`)

All core algebraic identities, Null Energy Condition bounds, exact LTB turnaround conditions, and redshift-drift kinematics are formally proved in **Lean 4 (`v4.36.0`) + `Mathlib`** with **zero `sorry`s** and standard axioms only (`[propext, Classical.choice, Quot.sound]`):

| Lean 4 Module | Verified Theorems | Corresponding Physics Task |
| :--- | :--- | :--- |
| [`formal/LambdaCDM/TimescapeIdentity.lean`](formal/LambdaCDM/TimescapeIdentity.lean) | Exact early-universe identity $\omega_m^{\mathrm{eff}} = \bar{\Omega}_{M0}\bar{h}^2\bar{\gamma}_0^3 < \Omega_{M0}^{\mathrm{dressed}} h^2$ and fiducial bound $\omega_m^{\mathrm{eff}}(0.737, 65.3) < 0.10$ | Task 7 (CMB falsification of Timescape) |
| [`formal/LambdaCDM/PSVDCCBH.lean`](formal/LambdaCDM/PSVDCCBH.lean) | $k_{\mathrm{eff}}(z) \in [0, 3]$, $w_{\mathrm{BH}}(z) \in [-1, 0]$, Null Energy Condition $\rho + p \ge 0$, virial decoupling $k_{\mathrm{loc}} = 0$, exact flatness, and $> 85\%$ `hiZ` baryon survival | Tasks 11–18 (`PS-VD-CCBH` foundations) |
| [`formal/LambdaCDM/GRTurnaroundLTB.lean`](formal/LambdaCDM/GRTurnaroundLTB.lean) | Exact parametric cycloid LTB derivatives, Hamiltonian constraint $(\dot{R}/R)^2 + k/R^2 = 2GM/R^3$, turnaround $H_{\mathrm{loc}}(\pi) = 0 \implies k_{\mathrm{loc}} = 0$, and $1 + \delta_{\mathrm{ta}} = 9\pi^2/16 \in (5.55, 5.56)$ | Task 18 (Exact GR LTB collapse) |
| [`formal/LambdaCDM/RedshiftDrift.lean`](formal/LambdaCDM/RedshiftDrift.lean) | Exact Sandage–Loeb velocity drift $\Delta v(z)$ sign criteria and $H(z) = H_0(1 + z)$ zero-drift crossing | Task 19 (ELT/ANDES forecasts) |
| [`formal/LambdaCDM/CovariantPerturbations.lean`](formal/LambdaCDM/CovariantPerturbations.lean) | Exact covariant Bianchi continuity sum, unbiased sink vanishing, Mo–White bias $b_{\mathrm{MW}} > 1$ strict overdensity damping, and 2LPT turnaround Jacobian $16/(9\pi^2) \in (0, 1)$ | Tasks 22–23 (Covariant perturbations & 2LPT web) |
| [`formal/LambdaCDM/UnimodularScreenedGravity.lean`](formal/LambdaCDM/UnimodularScreenedGravity.lean) | Exact trace-free unimodular $\Lambda_{\mathrm{QFT}}$ decoupling, Horndeski no-ghost positivity $Q_s > 0$, unscreened slip $\eta_{\mathrm{slip}} < 1$, and screened-core GR restoration | Task 26 (Unimodular Screened Gravity) |
| [`formal/LambdaCDM/DisformalMicroAction.lean`](formal/LambdaCDM/DisformalMicroAction.lean) | Disformal screening bounds $S_{\mathrm{dis}} \in (0, 1]$, automatic overdense halo quenching, canonical non-phantom bound $w_\phi \ge -1$, and exact ghost-free phantom-crossing identity | Task 27 (Disformal Microscopic Action) |
| [`formal/LambdaCDM/DissipativeUnimodular.lean`](formal/LambdaCDM/DissipativeUnimodular.lean) | Condensate NEC $w_{\mathrm{cond}} \in [-1, 0]$, Zero-Kinetic Unimodular Master Identity, Pure-$\Lambda$ No-Thawing Theorem, high-$z$ phantom crossing, and late-$z$ automatic halo thawing | Task 28 (Zero-Kinetic Dissipative Action) |
| [`formal/LambdaCDM/KessenceNoGo.lean`](formal/LambdaCDM/KessenceNoGo.lean) | Causal/stable $k$-essence sound speed $c_s^2 \in [1/3, 1]$, NEC $\rho + p \ge 0$, generalized $P(X,\phi)$ phantom identity, and kinetic obstruction theorem | Task 30 ($P(X,\phi)$ Scalar No-Go) |
| [`formal/LambdaCDM/UnimodularCovariantAction.lean`](formal/LambdaCDM/UnimodularCovariantAction.lean) | Covariant virialization switch $\theta_+ = \max(\theta, 0) = 0$ inside halos, Henneaux–Teitelboim Bianchi balance, and Brown–Kuchař two-phase NEC | Task 32 (Covariant HT $\theta_+$-Screened Action) |

---

## Reproducibility & Repository Structure

```bash
# 1. Create environment and fetch SHA-256 verified public datasets
python3 -m venv .venv && .venv/bin/pip install -r requirements.txt
.venv/bin/python scripts/fetch_data.py

# 2. Reproduce headline analyses, kill-switches, lensing audit & deep validation
.venv/bin/python src/task7_cmb_boltzmann.py                        # Planck 2018 CAMB Timescape falsification
.venv/bin/python src/task12_gr_virial_ccbh_astrophysics.py         # First-principles PS-VD-CCBH + Pantheon+
.venv/bin/python src/task13_des5yr_chronometers_lensing.py         # DES-SN5YR Dovekie + 32 Chronometers
.venv/bin/python src/task16_union3_and_full_camb_joint.py          # Union3 + 2,081-pt Full-Boltzmann CAMB fit
.venv/bin/python src/task17_historic_consistency_checks.py         # Historic BAO, cosmic ages & FRB baryons
.venv/bin/python src/task18_killswitch_audit.py                    # Sound speed, PV cuts, exact LTB & S8
.venv/bin/python src/task19_uncertainties_and_forecasts.py         # CAMB Fisher errors & Stage-IV forecasts
.venv/bin/python src/task20_compact_object_lensing_audit.py        # 12-sigma SN Ia point-lens skewness audit
.venv/bin/python src/task21_rival_models_shootout.py               # 11-model rival cosmology shootout
.venv/bin/python src/task22_covariant_interacting_perturbations.py # Exact covariant perturbations (RSD/WL/ISW)
.venv/bin/python src/task23_3d_2lpt_tidal_cosmic_web.py            # 128^3 2LPT tidal web & Sheth-Tormen test
.venv/bin/python src/task24_blind_cross_validation.py              # 5-split blind zero-shot cross-validation
.venv/bin/python src/task25_full_camb_mcmc.py                      # 24-walker 7-param full-Boltzmann CAMB MCMC
.venv/bin/python src/task26_unimodular_screened_gravity.py         # 18-run Unimodular Screened Dark-Sector Gravity
.venv/bin/python src/task27_disformal_microscopic_action.py        # 3D cosmic-web disformal action & kinetic no-go
.venv/bin/python src/task28_unimodular_dissipative_action.py       # Zero-kinetic unimodular 3D-web dissipative action
.venv/bin/python src/task28b_add_web_rvir.py                       # Zero-Lambda 3D 2LPT web R_vir 3-survey sweep
.venv/bin/python src/task29_pm_nbody_web.py                        # PM N-body run (~10 min): S_web(z), FoF halos
.venv/bin/python src/task29b_fit_nbody_web.py                      # refit zero-Lambda condensate with N-body inputs
.venv/bin/python src/task30_covariant_perturbations_and_predictions.py # P(X,phi) no-go, 18-pt perturbations + ISW, forecasts
.venv/bin/python src/task31_cobaya_planck_plik.py                 # Official Cobaya Planck 2018 (lowT+lowE+Plik+Lens) audit
.venv/bin/python src/task32_covariant_unimodular_action.py         # Covariant HT theta_+-screened action & Horndeski G3 audit

# 3. Regenerate all figures (Figures 1–19) and run the < 5s automated verification suite
.venv/bin/python src/generate_figures.py && .venv/bin/python src/generate_fig6_cmb.py \
  && .venv/bin/python src/generate_fig8_gr_astrophysics.py && .venv/bin/python src/generate_fig9_multisurvey.py \
  && .venv/bin/python src/generate_fig10_killswitches_forecasts.py && .venv/bin/python src/generate_fig11_lensing_and_graveyard.py \
  && .venv/bin/python src/generate_fig12_deep_validation.py && .venv/bin/python src/generate_fig13_usdsg.py \
  && .venv/bin/python src/generate_fig14_disformal_micro.py && .venv/bin/python src/generate_fig15_unimodular_dissipative.py && .venv/bin/python src/generate_fig16_nbody_validation.py && .venv/bin/python src/generate_fig17_task30_complete.py && .venv/bin/python src/generate_fig18_cobaya_planck.py && .venv/bin/python src/generate_fig19_covariant_action.py
.venv/bin/python scripts/verify_all.py

# 4. Verify machine-checked Lean 4 + Mathlib proofs (see formal/README.md)
(cd formal && ./check_proofs.sh)
```

| Directory / File | Description |
| :--- | :--- |
| [`paper/main.tex`](paper/main.tex), [`paper/references.bib`](paper/references.bib) | Submission-ready arXiv / JCAP LaTeX manuscript (Matic Šubelj) |
| [`docs/adiabatic_timescape_compendium.pdf`](docs/adiabatic_timescape_compendium.pdf) | Complete theoretical derivations, tables, and Figures 1–12 |
| [`docs/phase_a_b_c_verification_report.md`](docs/phase_a_b_c_verification_report.md) | Task-by-task quantitative audit report (Tasks 1–25) |
| [`formal/`](formal/README.md) | Lean 4 `v4.36.0` + `Mathlib` formal proofs (5 modules, 0 `sorry`s) |
| [`scripts/verify_all.py`](scripts/verify_all.py), [`scripts/fetch_data.py`](scripts/fetch_data.py) | Fast physics/JSON/LaTeX verification suite and SHA-256 data downloader |
| `src/` | Self-contained analysis (`task1`–`task25`) and plotting (`generate_fig*`) scripts |
| `results/` | Executed JSON outputs (`task1`–`task25`), `CAMB` spectra cache, and `figures/` (`fig1`–`fig12`) |
| `configs/` | Parameter manifests and Einstein-Toolkit `32^3` verification template |

## Citation & License

Please cite using [`CITATION.cff`](CITATION.cff). Source code is licensed under MIT ([`LICENSE`](LICENSE)); manuscript text, figures, and numerical tables are licensed under CC-BY-4.0.
