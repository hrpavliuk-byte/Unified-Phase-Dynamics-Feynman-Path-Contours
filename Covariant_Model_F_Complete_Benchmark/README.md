# Covariant Model F Across All Scales: SPARC Galaxies, DESI DR2 Unimodular Diffusion, 3D Particle-Mesh Dynamics, CMB Lensing, and nuHDM Benchmark

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24788213.svg)](https://doi.org/10.5281/zenodo.24788213)
[![License: CC BY 4.0](https://img.shields.io/badge/License-CC%20BY%204.0-lightgrey.svg)](https://creativecommons.org/licenses/by/4.0/)

- **Author:** H. Pavliuk (Hryhorii Pavliuk), Independent Researcher ([ORCID: 0009-0000-0899-3463](https://orcid.org/0009-0000-0899-3463))
- **Edition:** Version `1.2.0` (December 14, 2026; harmonized with Research Treatise `v2.8.3` [457 pp., 112 Lean 4.36.0 theorems] and Single-Action Synthesis `v2.5.0`)
- **Permanent Zenodo Concept DOI (always resolves to latest version):** [10.5281/zenodo.24788213](https://doi.org/10.5281/zenodo.24788213)
- **Consolidated Research Treatise (`v2.8.3`, 457 pp., 11 chapters, 112 Lean 4.36.0 theorems) Concept DOI:** [10.5281/zenodo.24747001](https://doi.org/10.5281/zenodo.24747001)
- **Single-Action Synthesis (`v2.5.0`) Concept DOI:** [10.5281/zenodo.24799502](https://doi.org/10.5281/zenodo.24799502)
- **Lean 4.36.0 Formal Verification:** `Formal_Lean4_Verification/` (112 audited theorems, 767 checks across 38 live JSONs, `0 sorry`)
- **Companion Permanent Concept DOIs:**
  - Dedicated SPARC 175-Galaxy RAR (`v5.1.0`): [10.5281/zenodo.24293023](https://doi.org/10.5281/zenodo.24293023)
  - All-Sky Live ESA Gaia DR4 Wide Binaries (`v6.1.0`): [10.5281/zenodo.24496118](https://doi.org/10.5281/zenodo.24496118)
  - Khronon-Jacobi Weyl Tidal Coherence & Deep Gaia DR4 (`v1.1.0`): [10.5281/zenodo.24885830](https://doi.org/10.5281/zenodo.24885830)
  - Relativistic Lensing & Merging Clusters: [10.5281/zenodo.24293793](https://doi.org/10.5281/zenodo.24293793)
  - CMB Acoustic Peaks & Perturbations: [10.5281/zenodo.24301701](https://doi.org/10.5281/zenodo.24301701)
  - Universal Emergent Gravitation: [10.5281/zenodo.24348874](https://doi.org/10.5281/zenodo.24348874)

---

## Overview (`v1.1.0`)

This directory contains the complete standalone manuscript PDF, full LaTeX source files, verified numerical benchmark tables, citation metadata (`CITATION.cff`, `zenodo_metadata.json`), cryptographic manifest (`MANIFEST_SHA256.txt`), and high-resolution figures for the multi-scale empirical and three-dimensional computational benchmark of **Covariant Model F** within the **Unified Phase Dynamics of Feynman Path Contours**.

Containing **neither fundamental WIMPs nor sterile neutrinos**, Covariant Model F describes a single metric coupled to a non-thermal coherent phase continuum (Mode 1, `m_mode = 11.848 eV/c^2`, empirical cosmological ratio `Omega_1/Omega_b ~ 5.364`), a superfluid vacuum-polarization sector (Mode 0, `a_0 = c H_0 / (2*pi)`, asymptotic phase dispersion closure `c_s0 = 500 km/s`), and late-time vacuum relaxation (Mode 2).

### Summary of Verified Results (`v1.1.0`)

1. **Galactic Scale, `D = 1` Uniqueness, Solar System, & Live Gaia DR4 (`SPARC 175`, High-z Disks):**
   - Exact Noether momentum-conservation recoil theorem restricts Mode-1 galactic double-counting to `<= 0.018%`.
   - One-dimensional Feynman path contours (`D === 1`) uniquely select Milgrom's law `a_* = sqrt(g_N a_0)` inside the scale-covariant oscillator family `m_k = kappa_D omega_k^(-D)` (`omega_hyb^2(D)/omega_2^2 = (y^2 + y^D)/(1 + y^D)`), with the unit-prefactor contour-length convention absorbed into `a_0 = c H_0 / (2*pi)` (vs. infinite-overtone Euclidean path-integral prefactor `sqrt(3)/pi = 0.5513`).
   - Gauge-invariant Frobenius tidal screening (`omega_* = 1.5e-13 s^-1`, `R_scr = 16.28 kAU (M_*/M_sun)^(1/3)`) clears Cassini (`-1.00 sigma`) while excluding single-field split-AQUAL Yukawa and local overdensity screening. Harmonized with the live RV-corrected ESA Gaia DR4 blind wide-binary audit (`+2.57 sigma` Golden / `+2.51 sigma` Diamond; Newtonian `p = 0.059-0.101`, not yet excluded at `>3 sigma`) and Khronon-Jacobi Weyl tidal coherence (`omega_*^Khronon = 4.81e-13 s^-1`, `R_scr(1 M_sun) = 7.49 kAU`, Cassini `-0.46 sigma`, Diamond + Cassini `AIC_cov = 3.30` ranked #1 across ten gravity models).
   - Compound-Poisson random-phase walk `nu_tilde(y) = [exp(sqrt(y)) - 1]^(-1)` achieves zero-fit SPARC RAR `RMS = 0.1337 dex` (`0.1338 dex` at Planck `H_0`; Newtonian `0.5145 dex`) and 123-galaxy BTFR `RMS = 0.0770 dex`.
2. **Cosmological Unimodular Diffusion & Full-Covariance DESI DR2:**
   - Causally gated ghost-free unimodular diffusion (`U2`, `r_a = 1.96`, `w_1 = 0`, `w_Lambda = -1`) reduces `chi^2_DESI,13` from `52.98` to `22.78` (`Delta AIC_25 = -6.48`), while an irreducible homogeneous kinematic floor (`~14.05`) favors spatially inhomogeneous void-unpinning relaxation (`M5`, `chi^2_DESI,13 = 8.51`, `Plik 215 = 200.39`).
3. **Three-Dimensional Particle-Mesh (PM) Nonlinear Dynamics & `32^3 -> 64^3 -> 128^3` Convergence:**
   - **Bullet Cluster (`64^3` HLL + `128^3` FFT, Planck 2018 `Sigma_crit = 2.7519e9 M_sun/kpc^2`):** Automatic superfluid melting (`f_BEC = 0`) gives `kappa_max,bul = 0.458` (`5.1x` stronger than baryon-only QUMOND `0.090`), `Delta_kappa-X = 419.3 kpc`, and `Delta_kappa-gal = 15.1 kpc`.
   - **Cosmological `96^3` Box (`128 Mpc/h`):** On coarse `1.33 Mpc/h` cells, `V_crit^BEC = 15.2 << sigma_v = 203.1 km/s` yields `f_BEC = 0` and `S_8 = 0.8294` (`0.8198` with `U2`) without ad hoc `A_mod` tuning (open sub-kpc AMR resolution boundary).
   - **Matched-Phase `32^3 -> 64^3 -> 128^3` PM Audit (`2.1M` particles, `128 Mpc/h`, `v1.1.0`):** Upgrading to the minimal covariant Raychaudhuri shear invariant `I_cov^Raych = Y + (2c/(3a_0))^2 (theta_+^2 + 6 sigma^2)` (`R_s === 0`, zero extra fields or constants) tends monotonically toward General Relativity: `S_8/S_8^GR = 1.0056 -> 1.0042 -> 1.0025` (GR baseline `S_8^GR = 0.656 -> 0.744 -> 0.774`; `P(0.25)/P_GR = 1.013x -> 1.009x -> 1.005x`; continuum limit beyond `128^3` open), while confirming the 3D `S_8-H_0` exclusion bound up to `128^3` (late unscreening `z < 0.5`: `1.1925`, `P/P_GR = 1.443x`; uniform cosmic-web EFE `y_0 = 0.055`: `S_8 = 6.04`, `P/P_GR = 78.4x`).
   - **NGC 1052-DF2/DF4 (`64^3`, `4.0 Gyr`) & Kinematic Foliation Shear `sigma_munu` (`v1.1.0`):** Host 3D EFE drives first-infall expansion (`R_e: 1.37 -> 3.50 kpc`, `sigma_LOS -> 10.86 km/s`, apocenter `9.36 km/s`). Crucially, kinematic foliation shear `sigma_ij = -(1/(2 alpha)) d_t gamma_ij^TF` vanishes identically in stationary SPARC disks (`partial_t gamma_ij = 0`) yet conditionally suppresses actively stretched DF2 (`y_shear ~ 209`) to the Newtonian floor: `6.99 km/s` (`-0.49 sigma`) under Wolf half-light normalization (`M_1/2 = M_*/2`) or `9.89 km/s` (`+0.6 sigma`) using full stellar mass `M_*`.
4. **Ab Initio Parameter Audit, CMB Lensing Forecasts, & Benchmark vs. nuHDM:**
   - Excludes thermal `11.848 eV` Mode-1 production via Lyman-alpha (`k_fs = 0.0182 h/Mpc`), keeps `Omega_1/Omega_b` as an empirical cosmological input awaiting UV `f_theta` closure, and forecasts opposite-sign `CMB-S4` lensing tomography for `U2` (`-2.44%`, `6.49 sigma`) vs. `M5` (`+1.41%`, `4.20 sigma`).
   - Head-to-head comparison against Hybrid Milgromian Cosmology (`nuHDM`, `fid` 11.2 eV & `opt` 12.2 eV) across identical `CAMB 2.0.5`, DESI DR2, corrected bolometric COBE/FIRAS, Tremaine-Gunn, and 3D QUMOND pipelines confirms strong tensions in `opt-nuHDM` (`Plik 215 = 1048.7`, DESI `1275.92`, `N_eff = 4.046` DESI `2299.84`, age `14.64 Gyr`, GR lensing `A_L = 0.6869`, and `z = 0` QUMOND over-collapse `sigma_8^box = 7.91-9.07`).

---

## Contents (All Direct Unpacked Files)

- **Manuscript PDF:** `Pavliuk_2026_Covariant_Model_F_Complete_Benchmark.pdf` (29 pages, 5,226,862 bytes, SHA-256: `5608d1187eba33c348da32824ad90807953c8ef6379bcc12244c356facf8cfba`)
- **Main LaTeX Source:** `Pavliuk_2026_Covariant_Model_F_Complete_Benchmark.tex`
- **LaTeX Source Archive:** `Pavliuk_2026_Covariant_Model_F_Complete_Benchmark_LaTeX_source.zip` (4,834,380 bytes, SHA-256: `12205576710c1fe85e0ebb853d9b069f5e9896a325a63e434a5a6f0bce3e4d9a`)
- **Numerical Auxiliary Files:** `numbers_p08_sparc_galaxies_rar.tex`, `numbers_modelF_3d_pm_desi_cmbl.tex`, `numbers_nuhdm_vs_modelF.tex`
- **Metadata & Integrity:** `CITATION.cff`, `zenodo_metadata.json`, `MANIFEST_SHA256.txt`
- **Figures (`fig01`–`fig10`):**
  - `fig01_sparc_galaxies_rar.png`
  - `fig02_unimodular_diffusion_desi.png`
  - `fig03_bullet_cluster_3d.png`
  - `fig04_cosmo_s8_3d_pm.png`
  - `fig05_df2_df4_3d_tidal.png`
  - `fig06_ab_initio_audit.png`
  - `fig07_cmb_lensing_forecast.png`
  - `fig08_nuhdm_stage1_cmb_desi.png`
  - `fig09_nuhdm_stage2_3d_pm.png`
  - `fig10_nuhdm_stage3_firas_cmbl.png`

## Compilation

```bash
tectonic Pavliuk_2026_Covariant_Model_F_Complete_Benchmark.tex
```

## Citation (Permanent Concept DOI)

> Pavliuk, H. (2026). *Covariant Model F Across All Scales: SPARC Galaxies, DESI DR2 Unimodular Diffusion, 3D Particle-Mesh Dynamics, CMB Lensing, and nuHDM Benchmark* (v1.1.0). Zenodo Concept DOI: `10.5281/zenodo.24788213` (https://doi.org/10.5281/zenodo.24788213).
