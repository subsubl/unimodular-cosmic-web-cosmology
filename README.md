# Unimodular Cosmic-Web Cosmology

Can the Universe accelerate with **zero bare cosmological constant** — with dark energy emerging instead from the gravitational growth of cosmic-web structure? A 32-task numerical confrontation against real survey data, one 128³ N-body simulation, and twelve machine-checked Lean 4 proofs.

**Author:** Matic Šubelj ·
**Interactive demo:** [subsubl.github.io/unimodular-cosmic-web-cosmology](https://subsubl.github.io/unimodular-cosmic-web-cosmology/) ·
**Master compendium:** [`docs/adiabatic_timescape_compendium.pdf`](docs/adiabatic_timescape_compendium.pdf) ·
**Lean 4 proofs:** [`formal/`](formal/README.md) ·
**Manuscript draft:** [`paper/main.tex`](paper/main.tex) ·
**Self-test (< 5 s):** [`scripts/verify_all.py`](scripts/verify_all.py)

---

## What is this?

A self-contained research repository asking whether late-time cosmic acceleration can be explained **without a bare cosmological constant** (`Λ_bare = 0`). Every candidate model is confronted against executed analyses of **Planck 2018** (official Cobaya likelihoods and full 215-bin CAMB spectra), **DESI DR2 BAO**, **Pantheon+**, **Union3**, **DES-SN5YR Dovekie**, 32 cosmic chronometers, RSD/weak-lensing/ISW compilations, 2MRS (40,609 galaxies), and a home-grown **128³ particle-mesh N-body simulation**. All executed outputs (JSONs, figures, animations, VTK grids) are committed, so the conclusions can be read — and the arithmetic audited — without rerunning anything.

## The idea

In unimodular gravity the metric determinant is fixed, the Einstein equations become trace-free, and `Λ` appears only as an integration constant — which this work sets to zero. Dark energy then has to come from somewhere else. The surviving mechanism (Tasks 26–32) is a **two-phase cosmic-web condensate**:

- Cosmic matter splits by local expansion scalar `θ = ∇μ uᵘ`: dusty matter in *expanding* filaments and walls (`θ₊ = max(θ, 0) > 0`) feeds energy into a smooth condensate via Henneaux–Teitelboim trace-free exchange (`∇ᵥΛ̃ = −8πG Jᵥ`), while matter in *virialized*, collapsed structures (`θ ≤ 0`) automatically decouples — the condensate is screened inside galaxy groups and clusters by a disformal density factor `S_dis(ρ) = 1/(1 + ρ/ρ_dis)`.
- With `Λ_bare = 0` this yields an effective equation of state that ghost-free crosses `w_eff ≈ −1.12` at `z ≈ 1.5` and thaws to `w_eff ≈ −0.91` today, matching the DESI DR2 phantom-crossing + thawing preference without any scalar field potential (canonical and Horndeski `G₃` Lagrangians are shown to fail this target — a no-go proven numerically and in Lean).
- An earlier, purely phenomenological version of the same idea — the virialization-decoupled coupling law `k_eff(z) = 3[1 − f_vir^PS(z; σ₀)]`, adding one parameter (`σ₀`) with `Λ_bare = 0` and NEC-satisfying `0 ≤ k_eff ≤ 3` — beats flat ΛCDM and w₀wₐCDM across all three supernova compilations (Tasks 9–25).
- Two-domain Buchert/Timescape backreaction (Tasks 1–8) was tested first and **falsified**: its tracker implies an early-universe matter density `ω_m^eff = 0.0963` (a 32% deficit vs. Planck), giving `χ² = 2616.5/215` against the 215-bin Planck TT+TE+EE spectra.

All core identities (NEC bounds, LTB Hamiltonian constraints, screening/quenching inequalities, no-go theorems) are formalized in Lean 4 + Mathlib with zero `sorry`s.

## Highlights

- **Datasets confronted:** Planck 2018 (Cobaya `lowT + SimAll lowE + Plik-lite + Lensing`, `N_eff = 2,547`; plus full CAMB 215-bin fits), DESI DR2, Pantheon+ P+1690, Union3, DES-SN5YR Dovekie, 32 CC, 2MRS v2.4.0, SDSS/eBOSS/DESI RSD, DES-Y3/KiDS/HSC weak lensing, ISW.
- **Real simulation:** 128³-particle / 256³-mesh PM N-body run (`L = 256 Mpc/h`, Zel'dovich ICs at z = 39, FoF halo catalogue), with VTK export ([`results/task29_nbody_128.vti`](results/task29_nbody_128.vti)) and an interactive [PyVista viewer](src/pyvista_3d_viewer.py).
- **Formal proofs:** 12 Lean 4 modules (`v4.36.0` + Mathlib, 0 `sorry`s, standard axioms) in [`formal/`](formal/README.md); rebuild with `cd formal && ./check_proofs.sh`.
- **Web demo:** Plotly dashboard + three MP4 animations (cosmic web & `w_eff` evolution, 32-task probe gauntlet, 3D flythrough), generated from committed results by [`src/generate_gh_pages.py`](src/generate_gh_pages.py).
- **Reproducibility plumbing:** SHA-256-verified dataset fetcher ([`scripts/fetch_data.py`](scripts/fetch_data.py)) and a fast standalone verification suite that re-checks physics invariants, result-file integrity, manuscript consistency and repo hygiene.

## Results at a glance

Official Cobaya Planck 2018 + DESI DR2 + DES-SN5YR + 32 CC joint audit (Task 31, committed in [`results/task31_cobaya_planck_plik.json`](results/task31_cobaya_planck_plik.json)):

| Model | Λ_bare | Δχ² vs ΛCDM | ΔBIC vs ΛCDM | S₈ | Verdict |
| :-- | :-: | :-: | :-: | :-: | :-- |
| `PS_VD_CCBH_MD14` | 0 | −11.23 | **−3.39** | 0.790 | Survives (virialization-thawing macro-law) |
| `NBody_ZeroLambda_Mmin` | 0 | −8.75 | **−0.91** | 0.803 | Survives (N-body HT condensate, Λ = 0) |
| Flat ΛCDM | ≠ 0 | 0.00 | 0.00 | 0.811 | Baseline |
| w₀wₐCDM (CPL) | ≠ 0 | −10.83 | +4.86 | 0.827 | Penalized by BIC (2 extra shape parameters) |

In the uncompressed 2,081-point full-Boltzmann CAMB fit (Tasks 16–19), `PS_VD_CCBH_MD14` reaches **Δχ² = -23.75** (4.87σ, ΔBIC = -16.11) with CMB-lensing amplitude `A_φφ = 1.0010`, wins 5/5 blind zero-shot out-of-sample splits, and holds ΔDIC = −14.55 in 24-walker CAMB MCMC. The real N-body refit quenches only ~10% of the screening at late times (vs. 22.6% in the 2LPT toy) yet still sweeps all three SN surveys (Δln Z = +3.93 / +6.52 / +4.15). Stage-IV forecasts: max |ΔH/H_ΛCDM| ≈ 1.4–1.7% at z ≈ 0.3–0.5 (DESI Y5 / Euclid) and a Sandage–Loeb drift Δv(z = 0.7) ≈ +4.75 cm/s (ELT/ANDES). Full derivations, tables and figures live in [`docs/`](docs/) and every number traces to a JSON in [`results/`](results/).

![Task 32 covariant action landscape](results/figures/fig19_covariant_action.png)
*Figure 19 — Tested P(X, φ) and Horndeski G₃ scalar Lagrangians miss the DESI DR2 phantom-crossing + thawing target, while the Henneaux–Teitelboim θ₊-screened action lands inside (`w_eff`: −1.123 → −0.909, Λ_bare = 0).*

## Reproduce

```bash
# 1. Environment and datasets (SHA-256 verified downloads; see scripts/fetch_data.py)
python3 -m venv .venv && .venv/bin/pip install -r requirements.txt
.venv/bin/python scripts/fetch_data.py

# 2. Fast self-test (< 5 s): physics invariants, 32 result JSONs, 19 figures,
#    12 Lean files, LaTeX/BibTeX consistency, file-size limits
.venv/bin/python scripts/verify_all.py

# 3. Rebuild the GitHub Pages dashboard from results/
.venv/bin/python src/generate_gh_pages.py

# 4. Lean 4 proofs (requires elan/lake; toolchain pinned in formal/lean-toolchain)
cd formal && ./check_proofs.sh
```

Notes on effort, stated honestly: the analysis tasks (`src/task1…task32`) range from seconds (self-test, figure generation) to nested-sampling and Boltzmann campaigns that take minutes-to-hours per model on a laptop; the heavy joint Cobaya/CAMB runs are the slowest. You do not need to rerun them to evaluate the claims — the executed outputs are committed. Caveats the repository itself states: the N-body check is a single realization in a ΛCDM background with PM force resolution limiting trustworthy halos to ≳10¹³·⁸ M⊙/h, and the compact-object lensing exclusion restricts stellar/IMBH carriers to ≲13% of the vacuum budget.

The confrontation extras — `cobaya` (official Planck 2018 likelihoods), `distmod` (distance conversions) and `pyvista` (interactive 3D viewer) — are listed at the bottom of [`requirements.txt`](requirements.txt); they pull heavier dependency trees than the core analysis stack.

## Project structure

```
├── index.html                 # Generated GitHub Pages dashboard (Plotly + MP4s)
├── configs/                   # Frozen fiducial parameters (Phase A JSON, Phase C Einstein-Toolkit par)
├── docs/                      # Master compendium (MD/HTML/PDF) + Phase A–C verification report
├── formal/                    # Lean 4 + Mathlib proofs (12 modules, 0 sorrys) + check_proofs.sh
├── paper/                     # LaTeX manuscript draft + BibTeX (20 refs)
├── results/                   # Executed outputs: task1–task32 JSONs, npz/vti data, figures/ (fig1–19, anim1–3)
├── scripts/                   # fetch_data.py (SHA-256 verified), verify_all.py, compendium PDF builder
└── src/                       # task1–task32 analysis scripts, figure/animation generators, pyvista viewer
```

## Citation & license

If you use this work, please cite via [`CITATION.cff`](CITATION.cff). Source code (`src/`, `scripts/`, `configs/`, `formal/`) is MIT licensed; manuscript text, figures and numerical tables are CC-BY-4.0 — see [`LICENSE`](LICENSE) for the dual-licensing notice. Dataset credits: Planck 2018 (IRSA), Pantheon+ (Zenodo 12729746), Union3 (CobayaSampler/sn_data), DES-SN5YR, DESI DR2 BAO (CobayaSampler/bao_data), 2MRS v2.4.0 (Harvard TDC) — fetched by `scripts/fetch_data.py`.
