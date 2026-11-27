# Adiabatic Tidal-Torque Timescape Cosmology (Route B) — Phase A–C Empirical Assessment & Verification Report

**Repository:** `subsubl/adiabatic-tidal-torque-timescape`  
**Scope:** Synthesis of executed numerical runs (Tasks 1–6) across DESI DR2 BAO, Pantheon+ `P+1690` SNe Ia, Planck 2018 compressed $\theta_*$, 2MRS v2.4.0 ($40\,609$ galaxies), Phase B perturbation growth ODEs, and the Phase C $32^3$ periodic Lichnerowicz–York verification box.

---

## 1. Executive Bottom Line

Across **late-time observables alone** (Pantheon+ SNe Ia, free-$H_0 r_d$ DESI DR2 BAO, SDSS/BOSS/eBOSS RSD via lapse-dressed wall growth, and 2MRS regional clock-lapse), Adiabatic Tidal-Torque Timescape ($\Lambda = 0$) converges consistently on $f_{v0} \approx 0.737$. However, **Task 7's first-principles `CAMB` Boltzmann confrontation against the full Planck 2018 binned $TT+TE+EE$ power spectra (215 bins) decisively falsifies the dust-tracker parameterization as a joint early+late replacement for $\Lambda\mathrm{CDM}$**: the exact early-universe matter density $\omega_m^{\mathrm{eff}} = \Omega_{M0}^{\mathrm{dressed}}\bar{h}^2$ drops to $0.0963$ at $f_{v0}=0.737$ ($\chi^2 = 2616.5/215$, $r_d = 161.4\text{ Mpc}$, joint $\Delta\ln Z = -55.3$ with $\theta_*$ only and $-134.1$ with $\omega_m^{\mathrm{eff}}$), whereas matching Planck $TT+TE+EE$ ($\chi^2 = 228.9/215$ vs. $\Lambda\mathrm{CDM}$ $232.9/215$) forces $(f_{v0}=0.549, H_0=56.45)$, $6.3\sigma$ below Pantheon+.

---

## 2. Empirical Scorecard Across All Probes

1. **Pantheon+ `P+1690` Raw SALT2 Bayes Factor (`results/task2_pantheon_sweep.json`):**
   * Full sample ($N = 1690$, $z_{\min} = 0$): **$\ln B = +5.19$** over flat $\Lambda\mathrm{CDM}$ ($\ln B = +4.85$ with $\sigma_v = 250\text{ km s}^{-1}$ PV variance).
   * Above the homogeneity scale ($\mathrm{SHS}_\alpha = 0.054$): **$\ln B = +0.98$** at $z_{\min} = 0.055$ ($f_{v0} = 0.7372^{+0.0297}_{-0.0324}$) and **$\ln B = +2.46$** at $z_{\min} = 0.075$.
2. **DESI DR2 Anisotropic BAO & Four-Way $f_{v0}$ Convergence (`results/task1_desi_dr2.json`):**
   * Frame-consistent local-lapse-dressed bare radial BAO ($D_H^{\mathrm{TS}} = c / [\bar{\gamma}(z)^{1/3} \bar{H}(z_{\mathrm{wall}})]$, $r_d^{\mathrm{phys}} = 147.09\text{ Mpc}$) yields $\chi^2 = 34.01$ ($\Delta\chi^2 = +23.74 < 25$), $F_{\mathrm{AP}}(2.33) = 4.507$ vs. $4.517 \pm 0.052$ ($-0.19\sigma$), and independent **$f_{v0} = 0.7367$** (matching Pantheon+ $0.7372$, lensing $0.736$, and Planck $0.695$).
   * Adding the 1-parameter percolation morphon pulse ($\eta_{\mathcal{Q}} = +0.0502$ at $f_v = 0.53$) drops 13-pt DESI DR2 $\chi^2$ to **$13.22$** ($\Delta\chi^2 = +2.95$) and 6-bin radial $\chi^2$ to **$1.23$** ($\Delta\chi^2 = -2.58$ vs. flat $\Lambda\mathrm{CDM}$).
3. **Challenge 1 — Joint `P+1690` + DESI DR2 + Planck $\theta_*$ (`results/task3_joint_sampler.json`):**
   * A fitted $+2.20\%$ acoustic calibration factor ($\alpha = 1.02203$, set by matching $\theta_*$ at the fiducial point; not derived from a Boltzmann calculation) in `TS_morphon_dnw` aligns CMB $\theta_*$ with the SN and BAO global maxima at $f_{v0} = 0.7368^{+0.0034}_{-0.0033}$, $\eta_{\mathcal{Q}} = +0.0491^{+0.0094}_{-0.0105}$ ($4.9\sigma$), and $H_0 = 66.43^{+0.35}_{-0.32}\text{ km s}^{-1}\text{ Mpc}^{-1}$ ($\Delta\ln Z = +3.96 / +5.59$).
   * **Superseded by Task 7 Exact `CAMB` Boltzmann Integration:** Replacing the heuristic sound-horizon scalings with the exact 2D `CAMB` $(r_s, r_d, D_M^{\mathrm{TS,rad}})$ grids yields $\Delta\ln Z = -55.63 / -50.75$ (`TS_camb_exact`, $f_{v0}=0.648, H_0=60.6$), $\Delta\ln Z = -55.32 / -50.57$ (`TS_camb_morphon`, $f_{v0}=0.659, H_0=61.2$), and $\Delta\ln Z = -134.11 / -127.15$ (`TS_camb_morphon_wm`, adding Planck's $\omega_m^{\mathrm{eff}} = 0.1424 \pm 0.0012$ constraint).
4. **Challenge 2 Resolved — Lapse-Dressed Wall Growth ODE + Kaiser $\bar{\gamma}^{2/3}$ (`results/task5_phase_b_growth_buchert.json`):**
   * Solving $D_w'' + (2 + \mathrm{d}\ln H_{\mathrm{dr}}/\mathrm{d}\ln a_{\mathrm{dr}})D_w' - \tfrac{3}{2}\bar{\gamma}(z)\Omega_M^{\mathrm{dressed}}(z)D_w = 0$ from $z=500 \to 0$ anchored to Planck $A_s$ ($\sigma_{8,0}^{\Lambda\mathrm{CDM}} = 0.811$) derives $\sigma_{8,0}^{\mathrm{dressed}} = 0.723$, **$S_8^{\mathrm{dressed}} = 0.792$**, $f\sigma_8(0.51) = 0.468$ (obs. $0.458 \pm 0.038$), and **$\chi^2_{\mathrm{RSD}} = 11.17$** across 8 SDSS/BOSS/eBOSS bins (down from $330.57$ for the bare volume ODE).
   * Spherical-domain 2MRS averaging ($R = 40\text{--}200\text{ Mpc}$) yields $f_v(200\text{ Mpc}) = 0.677$ and $|\Omega_{\mathcal{R}}/\Omega_{\mathcal{Q}}| \approx 25.1\text{--}30.6$.
5. **Challenge 3 Resolved — $+3.80\sigma$ Full-Covariance Regional Clock-Lapse Detection (`results/task4_environmental_lapse.json`):**
   * Using the exact Schur-complement Pantheon+ covariance ($N = 626$ SNe, $0.005 \le z_{\mathrm{CMB}} \le 0.055$) while jointly marginalizing over the $-0.0795\text{ mag}$ binary $10^{10}\,M_\odot$ host-mass step isolates a **$+3.80\sigma$ void-vs-wall regional clock-lapse split** ($\delta_{10} < 0.5$: $+0.0491 \pm 0.0129\text{ mag}$, $\Delta\chi^2_{\mathrm{GLS}} = -14.46$, $\Delta\mathrm{BIC}_{\mathrm{GLS}} = -8.02$) and a **$-3.80\sigma$ regional outflow-lapse gradient** ($-0.0207 \pm 0.0054\text{ mag}$, $\Delta\mathrm{BIC}_{\mathrm{GLS}} = -8.01$).
6. **Phase C Toy-Box Readiness (`results/task6_phase_c_toybox.json`):**
   * $32^3$ periodic Lichnerowicz–York Newton–Krylov solver converges to $\|\mathcal{H}\|_\infty = 3.633 \times 10^{-12}$; Williams et al. (2024) watershed identifies $N_{\mathrm{basins}} = 8$ ($f_{vi} = 0.0880, R_v = 3.31\text{ Mpc}$); box evolution ($z=10 \to 0$) yields $\lambda_{\mathrm{spin}}^{\mathrm{wall}} = 0.0396$, $f_{v0} = 0.7389$, $\bar{\gamma}_0 = 1.3695$.

---

### Update: Task 7 First-Principles `CAMB` Boltzmann Confrontation (`results/task7_cmb_boltzmann.json`, Fig. 6)
Running `CAMB 2.0.5` with the exact early-universe Timescape density $\omega_m^{\mathrm{eff}} = \Omega_{M0}^{\mathrm{dressed}}\bar{h}^2$ and radiation-spliced $D_M^{\mathrm{TS,rad}}(z_*)$ against the 215 Planck 2018 binned $TT+TE+EE$ multipoles settles the calibration question conclusively:
* **At fiducial $(f_{v0}=0.737, H_0=65.3)$, BBN $\omega_b=0.02237$:** $100\theta_* = 1.03994$ (within $0.11\%$ of Planck $1.04109$, zero fudge factors; radiation shift $-0.69\%$), **but** $\omega_m^{\mathrm{eff}} = 0.09632$ yields $\chi^2 = 2616.5/215$ ($TT=1104.8, TE=960.8, EE=550.9$, $R_{21}=0.5015$ vs. $0.4523$, $n_s=1.1029$) and $r_d = 161.37\text{ Mpc}$ ($+9.7\%$).
* **Full-CMB best fit (`TS_CMB_bestfit_BBN` / `free_ob`):** Matches Planck 2018 $TT+TE+EE$ at $\chi^2 = 229.8/215$ ($228.9/215$ free $\omega_b$, vs. $\Lambda\mathrm{CDM}$ $232.9/215$, $n_s=0.9607$, $r_d=146.69\text{ Mpc}$) **at $(f_{v0}=0.5485, H_0=56.45)$**, where $\omega_m^{\mathrm{eff}}=0.1439$ — a $6.3\sigma$ tension with Pantheon+ ($f_{v0}=0.737\pm 0.030$).

## 3. Task 8 — Non-Tracker Two-Domain Buchert & Wall Virialization No-Go (`results/task8_nontracker_buchert.json`)
Integrating the exact Buchert integrability ODE $E_2'(u) + [2 + 4\Omega_{\mathcal{Q}}(u)]E_2(u) = -\bar{\Omega}_{M0}e^{-3u}$ (verified against `distmod.py` to $2.9\times 10^{-5}$ on $D_M(z=1)$ at $\alpha_{\mathrm{vir}}=0$) closes the non-tracker escape hatch:
* **Matter-filled open voids (Case 1A):** Analytically forces $h_{r0} = H_{w0}/H_{v0} \ge 2/3$, lowering $\bar{\gamma}_0$ and moving closer to decelerating EdS.
* **Tidal-torque wall virialization (Case 1B, $h_r = \frac{2}{3}(1-\alpha_{\mathrm{vir}} f_v^p)$):** Linear virialization ($p=1, \alpha_{\mathrm{vir}}=0.231$) boosts $\bar{\gamma}_0 \to 1.712$ and $H_0^{\mathrm{dr}} \to 65.89$, but Buchert integrability lowers $\bar{\Omega}_{M0}$ ($0.224 \to 0.124$), leaving $\omega_m^{\mathrm{eff}} = 0.1303$, $\chi^2_{\mathrm{CMB}} = 1131.7/215$, $\chi^2_{\mathrm{DESI}} = 132.16$ (vs. $\Lambda\mathrm{CDM}$ $11.62$), and $\Delta\chi^2_{\mathrm{SN}} = +14.52$. Quadratic/steep virialization ($p=2,4$) collapses back to $\alpha_{\mathrm{vir}} = 0$.

## 4. Task 9 — Beyond Two-Domain Timescape: $\Lambda=0$ Challengers vs. Flat $\Lambda\mathrm{CDM}$ (`results/task9_beyond_lcdm_challengers.json`, Fig. 7)
Testing $\Lambda_{\mathrm{bare}}=0$ mechanisms that preserve the exact Planck 2018 early universe ($\omega_m=0.1424, r_d=147.1\text{ Mpc}$) via full `dynesty` nested sampling (`P+1690` + DESI DR2 13-pt + Planck $\theta_*$ & $\omega_m$) + exact `CAMB 2.0.5` 215-bin $TT+TE+EE$ and 8-pt RSD verification:
* **Flat $\Lambda\mathrm{CDM}$ is strongly disfavoured** by $w_0 w_a\mathrm{CDM}$ ($\Delta\ln Z = +7.28 / +10.66$, $\Delta\mathrm{BIC} = -8.34 / -15.96$, $\chi^2_{\mathrm{CMB}} = 237.2/215$, $\chi^2_{\mathrm{DESI}} = 8.46$) and by **Cosmologically Coupled Black Holes with general NEC-satisfying coupling $k = 2.27$** (`CCBH_general_k`, fixed Madau–Dickinson 2014 SFRD, $\Lambda_{\mathrm{bare}}=0$, 1 fewer parameter than $w_0 w_a\mathrm{CDM}$): **$\Delta\ln Z = +7.73 / +10.00$, $\Delta\mathrm{BIC} = -12.96 / -17.15$**, $\chi^2_{\mathrm{CMB}} = 243.0/215$ (vs. $\Lambda\mathrm{CDM}$ $250.1/215$), $\chi^2_{\mathrm{DESI}} = 9.57$ (vs. $14.84$), emerging from $w_{\mathrm{eff}}(2)=-1.21 \to w_{\mathrm{eff}}(0)=-0.77$ without any phantom ghost.
* **Open tension in `CCBH_general_k`:** Requires converting $f_{\mathrm{dep}} = 20.9\%$ of total matter (exceeding the $15.7\%$ baryon fraction) and lowers $S_8 = 0.680$ ($\chi^2_{\mathrm{RSD}} = 18.4$ vs. $7.0$). Fixed $k=3$ CCBH ($\Delta\ln Z = -7.53$ / $-0.45$ with free $z_{\mathrm{peak}}=4.85$) and Collapse Morphon ($\Delta\ln Z = -8.25$) fail to reproduce the $z<0.5$ thawing decay.

## 5. Remaining Frontier
Any complete replacement for $\Lambda\mathrm{CDM}$ must either resolve the $f_{\mathrm{dep}}/S_8$ growth budget in general-$k$ CCBH (e.g., high-$z$ Pop III / dark-matter-coupled BH formation) or move to full 3+1 numerical relativity ($128^3\text{--}256^3$ Einstein Toolkit + `Phantom` GR-SPH) beyond the two-domain Buchert ansatz.
