# Unimodular Cosmic-Web Cosmology

**Can the Universe accelerate without a cosmological constant ($\Lambda_{\mathrm{bare}} = 0$) — driven instead by the growth of cosmic-web structure?**

**Author:** Matic Šubelj  
**Interactive Explorer & Animations (GitHub Pages):** **[subsubl.github.io/unimodular-cosmic-web-cosmology](https://subsubl.github.io/unimodular-cosmic-web-cosmology/)**  
**Manuscript:** [`paper/main.tex`](paper/main.tex) · **Master Compendium:** [`docs/adiabatic_timescape_compendium.pdf`](docs/adiabatic_timescape_compendium.pdf) · **Lean 4 Proofs:** [`formal/`](formal/README.md) · **Self-Test:** [`scripts/verify_all.py`](scripts/verify_all.py)

---

## What This Project Is About (In Plain English)

Standard cosmology ($\Lambda$CDM) explains the accelerating expansion of the Universe by adding a mysterious constant energy density $\Lambda$. In this 32-task investigation, we tested whether cosmic acceleration can emerge **without any bare cosmological constant ($\Lambda_{\mathrm{bare}} = 0$)** from the gravitational formation of cosmic structure — and confronted every candidate against real data from **Planck 2018**, **DESI DR2**, **Pantheon+**, **Union3**, **DES-SN5YR**, **2MRS**, and **$128^3$ N-body simulations**:

1. **What Failed — Two-Domain Timescape & Rival $\Lambda = 0$ Models:**  
   Wiltshire's Two-Domain Timescape fits late-time supernovae, but a full `CAMB` Boltzmann calculation shows its early-universe matter density drops $32\%$ below Planck ($\omega_m^{\mathrm{eff}} = 0.0963$), breaking the Planck 2018 CMB spectrum ($\chi^2 = 2616.5 / 215$). Eight other rival models ($R_h = ct$, DGP, open $o$CDM, Chaplygin gas, unvirialized CCBH, and canonical/Horndeski $G_3$ scalar fields) also fail the joint data or cannot produce phantom-crossing + late-time thawing.
2. **What Failed — Stellar/IMBH Point Lenses:**  
   Using $250{,}000$-ray lensing simulations against $2{,}651$ real supernovae excludes compact point-mass dark-energy carriers above $10^{-3}\,M_\odot$ at **$12.1\sigma$**, and covariant perturbation equations exclude halo-biased stellar conversion at **$12.8\sigma$**.
3. **What Survived — A $\Lambda_{\mathrm{bare}} = 0$ Unimodular Cosmic-Web Condensate:**  
   When dark matter in expanding cosmic-web filaments ($\theta_+ = \nabla_\mu u^\mu_c > 0$) transfers energy into a smooth unimodular condensate via Henneaux–Teitelboim trace-free gravity — and **automatically shuts off** inside collapsed, virialized galaxy clusters ($\theta_+ \le 0$) — the Universe naturally crosses $w_{\mathrm{eff}}(1.5) \approx -1.12$ and thaws to $w_{\mathrm{eff}}(0) \approx -0.91$ today without ghosts, without $\Lambda_{\mathrm{bare}}$, and without losing baryons.

---

## Interactive 3D Viewer & Animations

* **Web Dashboard (Plotly + Videos):** [subsubl.github.io/unimodular-cosmic-web-cosmology](https://subsubl.github.io/unimodular-cosmic-web-cosmology/)
* **3D Cosmic-Web Flythrough (`2.79 MB`):** [`results/figures/anim3_3d_cosmic_web_flythrough.mp4`](results/figures/anim3_3d_cosmic_web_flythrough.mp4) — $360^\circ$ rotating `CAMB`-initialized cosmic-web cube ($256\,\mathrm{Mpc}/h$, $z = 4.5 \to 0$) showing diffuse filaments vs. gold virialized halos.
* **2D Slab + $w_{\mathrm{eff}}(z)$ Evolution (`1.39 MB`):** [`results/figures/anim1_cosmic_web_and_weff.mp4`](results/figures/anim1_cosmic_web_and_weff.mp4)
* **32-Task 6-Probe Gauntlet (`0.39 MB`):** [`results/figures/anim2_32task_probe_gauntlet.mp4`](results/figures/anim2_32task_probe_gauntlet.mp4)
* **Local Interactive 3D PyVista Explorer:** Inspect the exported $128^3$ N-body VTK grid ([`results/task29_nbody_128.vti`](results/task29_nbody_128.vti)) and 40,609 2MRS galaxies locally:
  ```bash
  .venv/bin/python src/pyvista_3d_viewer.py              # side-by-side 128^3 N-body web + 2MRS galaxies
  .venv/bin/python src/pyvista_3d_viewer.py --mode nbody # 128^3 cosmic web only
  .venv/bin/python src/pyvista_3d_viewer.py --mode 2mrs  # 40,609 2MRS galaxies + displacement flow
  ```

---

## Headline Results at a Glance

### Official `Cobaya` Planck 2018 (`lowT + SimAll lowE + Plik-lite + Lensing`) + DESI DR2 + DES-SN5YR + 32 CC (Task 31, $N_{\mathrm{eff}} = 2{,}547$)

| Model | $\Lambda_{\mathrm{bare}}$ | $\Delta\chi^2$ vs. $\Lambda$CDM | $\Delta\mathrm{BIC}$ vs. $\Lambda$CDM | $S_8$ | Verdict |
| :--- | :---: | :---: | :---: | :---: | :--- |
| **`PS_VD_CCBH_MD14`** | $0$ | **$-11.23$** | **$-3.39$** | $0.790$ | **Surviving macro-law** (virialization thawing) |
| **`NBody_ZeroLambda_Mmin`** | $0$ | **$-8.75$** | **$-0.91$** | $0.803$ | **Surviving N-body HT condensate** ($128^3$ PM web) |
| **Flat $\Lambda$CDM** | $\neq 0$ | $0.00$ | $0.00$ | $0.811$ | Baseline reference |
| **$w_0 w_a$CDM (CPL)** | $\neq 0$ | $-10.83$ | $+4.86$ | $0.827$ | Penalized by BIC (2 extra free shape parameters) |

In the uncompressed 2,081-point full-Boltzmann `CAMB` fit (Tasks 16–19), `PS_VD_CCBH_MD14` reaches **$\Delta\chi^2 = -23.75$ ($4.87\sigma$, $\Delta\mathrm{BIC} = -16.11$)** with CMB lensing **$A_{\phi\phi} = 1.0010$**, wins **5 out of 5** blind zero-shot out-of-sample splits ($\Sigma\Delta\chi^2_{\mathrm{test}} = -89.87$, vs. $+36.77$ for $w_0 w_a$CDM), and holds $\Delta\mathrm{DIC} = -14.55$ in 24-walker `CAMB` MCMC.

![Task 32 Covariant Action Landscape](results/figures/fig19_covariant_action.png)
*Figure 19 — All tested $P(X,\phi)$ and Horndeski $G_3$ scalar Lagrangians miss the DESI DR2 phantom-crossing + thawing target, while the Henneaux–Teitelboim $\theta_+$-screened action lands squarely inside (`w_eff`: $-1.123 \to -0.909$, $\Lambda_{\mathrm{bare}} = 0$).*

---

## Core Equation & Upcoming Observational Tests

Partitioning cosmic matter between expanding filaments ($\theta_+ > 0$) and virialized galaxy groups/clusters ($\theta_+ \le 0$) gives a zero-free-shape decoupling law:

$$k_{\mathrm{eff}}(z) = 3\left[1 - f_{\mathrm{vir}}^{\mathrm{PS}}(z; \sigma_0)\right], \qquad f_{\mathrm{vir}}^{\mathrm{PS}}(z; \sigma_0) = \mathrm{erfc}\!\left(\frac{1.686}{\sqrt{2}\,\sigma_0\,D(z)/D(0)}\right).$$

**Falsifiable predictions for upcoming surveys:**
1. **DESI Y5 & Euclid:** $\max|\Delta H(z)/H_{\Lambda\mathrm{CDM}}(z)| = 1.4\%$–$1.7\%$ at $z \approx 0.3$–$0.5$, with exact GR gravitational slip ($\eta_{\mathrm{slip}} = 1.000$) and $S_8 \in [0.77, 0.80]$.
2. **ELT / ANDES 20-Year Redshift Drift:** $\Delta v(z = 0.7) \approx +4.75\,\mathrm{cm\,s^{-1}}$ (vs. $+5.15$–$5.48\,\mathrm{cm\,s^{-1}}$ in $\Lambda$CDM).
3. **Sub-Planetary Microlensing:** Any compact-object fraction must have $M \ll 10^{-3}\,M_\odot$ (Roman / Subaru HSC).

---

<details>
<summary><strong>Detailed 32-Task Breakdown (Tasks 1–32)</strong></summary>

1. **Tasks 1–8 & 18 (Two-Domain Timescape Falsified):** Fits late-time Pantheon+ ($\ln B = +5.19$) and free-$r_d$ DESI BAO ($f_{v0} \approx 0.737$), but `CAMB 2.0.5` proves $\omega_m^{\mathrm{eff}} = 0.0963$ fails Planck 2018 ($\chi^2 = 2616.5/215$, joint $\Delta\ln Z = -55$ to $-134$), non-tracker Buchert ODEs fail ($\chi^2_{\mathrm{DESI}} \ge 132.2$), and an exact GR LTB $30\,\mathrm{Mpc}/h$ void gives a lapse $9{,}813\times$ too small.
2. **Tasks 9–19 (`PS-VD-CCBH` Macro-Law):** Adds 1 parameter ($\sigma_0$) with $\Lambda_{\mathrm{bare}} = 0$ and NEC $0 \le k_{\mathrm{eff}} \le 3$. Beats both $\Lambda$CDM and $w_0 w_a$CDM across Pantheon+, Union3, and DES-SN5YR ($\Delta\ln Z = +8.79 / +4.33 / +2.98$), recovering $M_{\mathrm{vir}} \sim 10^{13.2}$–$10^{14.0}\,M_\odot$.
3. **Tasks 17, 20, 21, 22 (Lensing, Shootout & Perturbations):** Excludes $M \ge 10^{-3}\,M_\odot$ point lenses at $12.1\sigma$ ($\Delta\chi^2 = +147.38$, $\alpha_{\mathrm{compact}} < 0.13$); eliminates 8 rival cosmologies on $\Delta\mathrm{BIC}$; excludes halo-biased conversion at $12.8\sigma$ while unbiased conversion matches all 18 linear-structure points ($\chi^2 = 7.91$, $S_8 = 0.774$).
4. **Tasks 23–25 (3D 2LPT, Zero-Shot & `CAMB` MCMC):** Sheth–Tormen collapse improves DES-SN5YR ($\Delta\mathrm{BIC} = -3.73$); wins 5/5 blind zero-shot splits ($\Sigma\Delta\chi^2 = -89.87$ vs. $+36.77$ for $w_0 w_a$CDM); 24-walker `CAMB` MCMC confirms $\Delta\mathrm{DIC} = -14.55$.
5. **Tasks 26–28 (USDSG, Disformal & Zero-Kinetic Unimodular):** Isolates Unimodular CDM $\to$ Condensate; proves canonical scalar kinetic energy blocks phantom crossing (Canonical Kinetic No-Go); zero-kinetic unimodular 3D-web transfer sweeps all 3 SN surveys ($\Delta\ln Z = +3.90 / +6.58 / +3.90$).
6. **Tasks 29–32 ($128^3$ PM N-Body, $P(X,\phi)$ No-Go, Cobaya & HT Action):** Real $128^3$ PM N-body ($256^3$ mesh, FoF halos) shows $\sim 10\%$ late-time quenching and still sweeps all 3 SN surveys ($\Delta\ln Z = +3.93 / +6.52 / +4.15$, $\log_{10} M_{\min} \approx 13.7$–$14.0\,M_\odot/h$); proves $P(X,\phi)$ and Horndeski $G_3$ no-go theorems; passes official `Cobaya 3.6.2` Planck 2018 likelihoods; and derives the covariant Henneaux–Teitelboim $\theta_+$-screened action.

</details>

<details>
<summary><strong>Machine-Checked Lean 4 Proofs (12 Modules, 0 sorrys)</strong></summary>

Verified in **Lean 4 (`v4.36.0`) + `Mathlib`** with **zero `sorry`s** and standard axioms only (`(cd formal && ./check_proofs.sh)`):

| Lean 4 Module | Verified Theorems | Task |
| :--- | :--- | :---: |
| [`TimescapeIdentity.lean`](formal/LambdaCDM/TimescapeIdentity.lean) | Exact $\omega_m^{\mathrm{eff}} = \bar{\Omega}_{M0}\bar{h}^2\bar{\gamma}_0^3 < 0.10$ bound | Task 7 |
| [`PSVDCCBH.lean`](formal/LambdaCDM/PSVDCCBH.lean) | $k_{\mathrm{eff}} \in [0, 3]$, NEC $\rho + p \ge 0$, virial decoupling | Tasks 11–18 |
| [`GRTurnaroundLTB.lean`](formal/LambdaCDM/GRTurnaroundLTB.lean) | Exact LTB Hamiltonian constraint & turnaround $k_{\mathrm{loc}} = 0$ | Task 18 |
| [`RedshiftDrift.lean`](formal/LambdaCDM/RedshiftDrift.lean) | Exact Sandage–Loeb drift sign & zero-crossing | Task 19 |
| [`CovariantPerturbations.lean`](formal/LambdaCDM/CovariantPerturbations.lean) | Covariant Bianchi sum, Mo–White bias damping, 2LPT turnaround | Tasks 22–23 |
| [`UnimodularScreenedGravity.lean`](formal/LambdaCDM/UnimodularScreenedGravity.lean) | Trace-free $\Lambda_{\mathrm{QFT}}$ decoupling & screened GR restoration | Task 26 |
| [`DisformalMicroAction.lean`](formal/LambdaCDM/DisformalMicroAction.lean) | Disformal screening bounds & canonical non-phantom bound | Task 27 |
| [`DissipativeUnimodular.lean`](formal/LambdaCDM/DissipativeUnimodular.lean) | Zero-kinetic master identity & Pure-$\Lambda$ No-Thawing | Task 28 |
| [`KessenceNoGo.lean`](formal/LambdaCDM/KessenceNoGo.lean) | Causal $c_s^2 \in [1/3, 1]$ & $P(X,\phi)$ kinetic obstruction | Task 30 |
| [`UnimodularCovariantAction.lean`](formal/LambdaCDM/UnimodularCovariantAction.lean) | Covariant $\theta_+ = \max(\theta, 0)$ switch & HT Bianchi balance | Task 32 |

</details>

<details>
<summary><strong>Quick Reproduction & Repository Structure</strong></summary>

```bash
# 1. Setup & data
python3 -m venv .venv && .venv/bin/pip install -r requirements.txt
.venv/bin/python scripts/fetch_data.py

# 2. Fast verification suite (< 5s): physics invariants, 32 JSONs, 19 PNGs, 12 Lean files, LaTeX
.venv/bin/python scripts/verify_all.py

# 3. Rebuild GitHub Pages dashboard from results/
.venv/bin/python src/generate_gh_pages.py
```

| Path | Description |
| :--- | :--- |
| [`index.html`](index.html) | Interactive Plotly + MP4 GitHub Pages dashboard (`src/generate_gh_pages.py`) |
| [`paper/main.tex`](paper/main.tex) | Submission-ready arXiv / JCAP LaTeX manuscript |
| [`docs/adiabatic_timescape_compendium.pdf`](docs/adiabatic_timescape_compendium.pdf) | Complete theoretical derivations, tables, and figures |
| [`formal/`](formal/README.md) | Lean 4 `v4.36.0` + `Mathlib` formal proofs (12 files, 0 `sorry`s) |
| `src/` | Analysis scripts (`task1`–`task32`), figure/animation generators, and `pyvista_3d_viewer.py` |
| `results/` | Executed JSONs (`task1`–`task32`), `task29_nbody_128.vti`, `figures/` (`fig1`–`fig19`, `anim1`–`anim3`) |

</details>

## Citation & License

Please cite using [`CITATION.cff`](CITATION.cff). Source code is licensed under MIT ([`LICENSE`](LICENSE)); manuscript text, figures, and numerical tables are licensed under CC-BY-4.0.
