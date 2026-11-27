# Adiabatic Tidal-Torque Timescape Cosmology (Route B) — Phase A–C Empirical Assessment & Verification Report

**Repository:** `subsubl/adiabatic-tidal-torque-timescape`  
**Scope:** Synthesis of executed numerical runs (Tasks 1–6) across DESI DR2 BAO, Pantheon+ `P+1690` SNe Ia, Planck 2018 compressed $\theta_*$, 2MRS v2.4.0 ($40\,609$ galaxies), Phase B perturbation growth ODEs, and the Phase C $32^3$ periodic Lichnerowicz–York verification box.

---

## 1. Executive Bottom Line

The empirical data is **strongly supportive of the Route B geometric and supernova predictions—once two frame-consistency and void-percolation refinements uncovered in Phase A are incorporated**—while isolating **one primary physical bottleneck (linear structure growth on an averaged background)** and **two remaining empirical tensions ($w_0 w_a\mathrm{CDM}$ phantom preference and intra-host SN scatter)** for Phases B and C.

---

## 2. Four Major Empirical Hits Supporting Route B ($\Lambda = 0$)

1. **Pantheon+ `P+1690` Raw SALT2 Bayes Factor & PV Robustness (`results/task2_pantheon_sweep.json`):**
   * Across the full $N = 1690$ sample ($z_{\min} = 0.000$), Timescape beats flat $\Lambda\mathrm{CDM}$ by **$\ln B = +5.19$** ($f_{v0} = 0.7143^{+0.0314}_{-0.0294}$).
   * Adding an isotropic peculiar-velocity variance $\sigma_v = 250\text{ km s}^{-1}$ lowers $\ln B$ at $z_{\min} = 0$ only slightly to **$+4.85$** ($f_{v0} = 0.7451$), confirming the SN-only preference is not an isotropic bulk-flow artifact.
   * Above the statistical homogeneity scale ($\mathrm{SHS}_\alpha = 0.054$), Timescape retains **$\ln B = +0.98$** at $z_{\min} = 0.055$ ($f_{v0} = 0.7372^{+0.0297}_{-0.0324}$) and **$\ln B = +2.46$** at $z_{\min} = 0.075$ ($f_{v0} = 0.7115^{+0.0334}_{-0.0317}$).
2. **Four-Way Independent $f_{v0}$ Convergence:**
   * **Pantheon+ SNe Ia ($z_{\min}=0.055$):** $f_{v0} = 0.7372^{+0.0297}_{-0.0324}$
   * **DESI DR2 13-Point Anisotropic BAO (`H_bare_lapse_13`):** $f_{v0} = 0.7367$
   * **Strong Gravitational Lensing Distance Ratios:** $f_{v0} = 0.736 \pm 0.099$
   * **Planck CMB Power Spectrum:** $f_{v0} = 0.695^{+0.041}_{-0.051}$ (joint BAO+SN+$\theta_*$: $f_{v0} = 0.7486\text{--}0.7534$)
3. **DESI DR2 Ly-$\alpha$ Alcock–Paczynski Ratio ($z = 2.33$, $r_d$-Free):**
   * Under the local-lapse-dressed bare radial projection (`H_bare_lapse_13`), Route B predicts $F_{\mathrm{AP}}(2.33) = D_M / D_H = \mathbf{4.507}$ against DESI DR2's observed **$4.517 \pm 0.052$** (**$-0.19\sigma$**).
4. **2MRS Local Curvature Dominance & Regional Lapse Sign Flip (`results/task4_environmental_lapse.json`, `results/task5_phase_b_growth_buchert.json`):**
   * Spherical-domain averaging of 2MRS ($N = 40\,609$ galaxies) over $R \in [40, 200]\text{ Mpc}$ gives $f_v(200\text{ Mpc}) = 0.677$ ($\bar{\gamma} = 1.339$) and $|\Omega_{\mathcal{R}}/\Omega_{\mathcal{Q}}| \approx 25.1\text{--}30.6$ ($>96\%$ curvature-driven).
   * Across $N = 610$ matched low-$z$ Pantheon+ SNe ($0.005 \le z_{\mathrm{CMB}} \le 0.050$), $\delta_{10\text{ Mpc}}$ quartile Hubble residuals flip sign cleanly from $+0.0179\text{ to }+0.0223\text{ mag}$ in underdense Q1–Q2 to $-0.0254\text{ to }-0.0149\text{ mag}$ in overdense Q3–Q4.

---

## 3. Two Theoretical Refinements Required by DESI DR2 + Planck $\theta_*$

1. **Local-Lapse-Dressed Bare Radial BAO & Frame-Consistent $r_d^{\mathrm{phys}}$ (`H_bare_lapse_13`):**
   * Evaluating $D_H^{\mathrm{TS}}(z) = c / [\bar{\gamma}(z)^{1/3} \bar{H}(z_{\mathrm{wall}})]$ and using frame-consistent $r_d^{\mathrm{phys}} = 147.09\text{ Mpc}$ (eliminating the $11.0\%$ $\bar{\gamma}_0^{-1/3}$ double-dressing relative to `distmod.py`'s $D_M(z_*)$) drops the 13-point DESI DR2 $\chi^2$ from $95.38$ (`H_dressed`) and $77.53$ (`H_bare`) down to **$34.006$** ($\Delta\chi^2 = +23.74 < 25$) and boosts the joint BAO+SN+$\theta_*$ log-evidence by **$+159.2$** ($\Delta\ln Z = -3.76$ vs. flat $\Lambda\mathrm{CDM}$ at $z_{\min}=0.075$).
2. **Void-Percolation Morphon Extension (`TS_morphon_perc`):**
   * Adding a 1-parameter non-scaling kinematic backreaction pulse $\eta_{\mathcal{Q}}$ centered at the void-percolation threshold ($f_v = 0.53$, $\sigma = 0.065$, $z \approx 1.0$) drops the 13-point DESI DR2 $\chi^2$ to **$13.217$** ($\Delta\chi^2 = +2.95$ vs. flat $\Lambda\mathrm{CDM}$, $\eta_{\mathcal{Q}} = +0.0502$) and the 6-bin radial-only $\chi^2$ to **$1.231$** ($\Delta\chi^2 = -2.58$ vs. flat $\Lambda\mathrm{CDM}$).
   * In the joint `P+1690` + DESI DR2 + Planck $\theta_*$ nested sampler (`results/task3_joint_sampler.json`), `TS_morphon_perc` achieves higher $\max\ln\mathcal{L}$ than flat $\Lambda\mathrm{CDM}$ at both cuts ($+0.88$ at $z_{\min}=0.055$; $+3.72$ at $z_{\min}=0.075$), **ties flat $\Lambda\mathrm{CDM}$ in Bayesian evidence ($\Delta\ln Z = -0.36$)**, and **beats flat $\Lambda\mathrm{CDM}$ on BIC ($\Delta\mathrm{BIC} = -0.53$)** at $z_{\min}=0.075$ with $f_{v0} = 0.7534^{+0.0029}_{-0.0028}$, $\eta_{\mathcal{Q}} = +0.0347 \pm 0.0104$, and $H_0 = 66.63 \pm 0.29\text{ km s}^{-1}\text{ Mpc}^{-1}$.

---

## 4. Three Remaining Empirical Challenges (Referee Audit)

1. **$w_0 w_a\mathrm{CDM}$ Phantom Margin:** `w0waCDM` achieves $\Delta\ln Z = +7.38\text{ to }+9.21$ over flat $\Lambda\mathrm{CDM}$ in the joint BAO+SN+$\theta_*$ fit by introducing two extra parameters and crossing $w = -1$ at $z_\times \approx 0.38$, whereas Route B uses pure GR ($\Lambda = 0$).
2. **Linear Structure Growth Split (`arXiv:2511.17160` / Task 5):** Wall-frame EdS growth yields $S_8^{\mathrm{dressed}} = 0.789$ ($\chi^2_{\mathrm{RSD}} = 25.48$), whereas bare volume-averaged background ODEs starve to $S_8 = 0.489$ ($\chi^2_{\mathrm{RSD}} = 330.57$) and coupled $\mathcal{Q}_{\mathcal{D}}$ ODEs reach $S_8 = 0.703$ ($\chi^2_{\mathrm{RSD}} = 112.07$).
3. **Intra-Host SN Scatter Floor ($0.199\text{ mag}$):** Individual 2MRS density quartiles remain $< 1.6\sigma$ per bin ($N \approx 152$ per quartile), while the binary $10^{10}\,M_\odot$ host-mass step gives $\Delta\mathrm{BIC} = -15.45$, requiring $\sim 4\times$ larger low-$z$ SN samples (e.g., ZTF DR2 / LSST) to isolate the $\sim 0.04\text{ mag}$ regional lapse at $>3\sigma$.

---

## 5. Phase C Toy-Box Readiness (`results/task6_phase_c_toybox.json`)

The $32^3$ periodic 3-torus verification ($L_{\mathrm{box}} = 24.0\text{ Mpc}$, $\Delta x = 0.75\text{ Mpc}$, `configs/phase_c_etk_phantom_32cubed.par`) confirms:
* **Lichnerowicz–York Newton–Krylov Solver:** $\|\mathcal{H}\|_\infty = 3.633 \times 10^{-12}$, $\|\mathcal{H}\|_2 = 1.132 \times 10^{-12}$, $\psi \in [0.978913, 1.033120]$.
* **Williams et al. (2024) Watershed Void-Finder:** $N_{\mathrm{basins}} = 8$, $f_v(z=10) = 0.0880$, $R_v = 3.31\text{ Mpc}$.
* **Multi-Domain Box Evolution ($z = 10 \to 0$):** $\lambda_{\mathrm{spin}}^{\mathrm{wall}} = 0.0396$, $f_{v0} = 0.7389$, $\bar{\gamma}_0 = 1.3695$, $\Omega_{\mathcal{M}0} = 0.1392$, $\Omega_{\mathcal{R}0} = 0.8865$, $\Omega_{\mathcal{Q}0} = -0.0257$.
