# Covariant Model F Across All Scales: SPARC Galaxies, DESI DR2 Unimodular Diffusion, 3D Particle-Mesh Dynamics, CMB Lensing, and nuHDM Benchmark

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24788213.svg)](https://doi.org/10.5281/zenodo.24788213)
[![License: CC BY 4.0](https://img.shields.io/badge/License-CC%20BY%204.0-lightgrey.svg)](https://creativecommons.org/licenses/by/4.0/)

- **Author:** H. Pavliuk (Hryhorii Pavliuk), Independent Researcher ([ORCID: 0009-0000-0899-3463](https://orcid.org/0009-0000-0899-3463))
- **Permanent Zenodo Concept DOI (always resolves to latest version):** [10.5281/zenodo.24788213](https://doi.org/10.5281/zenodo.24788213)
- **Core Theory Living Monograph (Second Edition Concept DOI):** [10.5281/zenodo.24747001](https://doi.org/10.5281/zenodo.24747001)
- **Companion Permanent Concept DOIs:**
  - Dedicated SPARC / Model F Foundation: [10.5281/zenodo.24293023](https://doi.org/10.5281/zenodo.24293023)
  - Relativistic Lensing & Merging Clusters: [10.5281/zenodo.24293793](https://doi.org/10.5281/zenodo.24293793)
  - CMB Acoustic Peaks & Perturbations: [10.5281/zenodo.24301701](https://doi.org/10.5281/zenodo.24301701)
  - Gaia DR3 Wide Binaries: [10.5281/zenodo.24496118](https://doi.org/10.5281/zenodo.24496118)
  - Universal Emergent Gravitation: [10.5281/zenodo.24348874](https://doi.org/10.5281/zenodo.24348874)

---

## Overview

This directory contains the complete standalone manuscript PDF, full LaTeX source files, deterministic auto-generated numerical macro tables, and high-resolution figures (published without archive containers) for the multi-scale empirical and three-dimensional computational benchmark of **Covariant Model F** within the **Unified Phase Dynamics of Feynman Path Contours**.

Containing **neither fundamental WIMPs nor sterile neutrinos**, Covariant Model F describes a single metric coupled to a non-thermal coherent phase continuum (Mode 1, `m_mode = 11.848 eV/c^2`, cosmological ratio `Omega_1/Omega_b ~ 5.364` `[INPUT]`), a superfluid vacuum-polarization sector (Mode 0, `a_0 = c H_0 / (2*pi)`, asymptotic phase dispersion `c_s0 = 500 km/s` `[POSTULATE]`), and late-time vacuum relaxation (Mode 2).

### Summary of Verified Results

1. **Galactic Scale & Microscopic Action (`SPARC 175`, Solar System, High-z Disks):**
   - Exact Noether momentum-conservation recoil theorem restricts Mode-1 galactic double-counting to `<= 0.018%`.
   - Gauge-invariant Frobenius tidal screening (`omega_* = 1.5e-13 s^-1`, `R_scr = 16.28 kAU (M_*/M_sun)^(1/3)`) clears Cassini (`-1.00 sigma`) while excluding single-field split-AQUAL Yukawa and local overdensity screening `[NO-GO]`.
   - Compound-Poisson random-phase walk `nu_tilde(y) = [exp(sqrt(y)) - 1]^(-1)` achieves zero-fit SPARC RAR `RMS = 0.1337 dex` (`0.1338 dex` at Planck `H_0`) and 123-galaxy BTFR `RMS = 0.0770 dex`.
2. **Cosmological Unimodular Diffusion & Full-Covariance DESI DR2:**
   - Causally gated ghost-free unimodular diffusion (`U2`, `r_a = 1.96`, `w_1 = 0`, `w_Lambda = -1`) reduces `chi^2_DESI,13` from `52.98` to `22.78` (`Delta AIC_25 = -6.48`), while an irreducible homogeneous kinematic floor (`~14.05`) favors spatially inhomogeneous void-unpinning relaxation (`M5`, `chi^2_DESI,13 = 8.51`, `Plik 215 = 200.39`).
3. **Three-Dimensional Particle-Mesh (PM) Nonlinear Dynamics:**
   - **Bullet Cluster (`64^3` HLL + `128^3` FFT, Planck 2018 `Sigma_crit = 2.7519e9 M_sun/kpc^2`):** Automatic superfluid melting (`f_BEC = 0`) gives `kappa_max,bul = 0.458` (`5.1x` stronger than baryon-only QUMOND `0.090`), `Delta_kappa-X = 419.3 kpc`, and `Delta_kappa-gal = 15.1 kpc`.
   - **Cosmological `96^3` Box (`128 Mpc/h`):** On coarse `1.33 Mpc/h` cells, `V_crit^BEC = 15.2 << sigma_v = 203.1 km/s` yields `f_BEC = 0` and `S_8 = 0.8294` (`0.8198` with `U2`) without ad hoc `A_mod` tuning `[OPEN]`.
   - **NGC 1052-DF2/DF4 (`64^3`, `4.0 Gyr`):** Host External Field Effect drives first-infall expansion (`R_e: 1.37 -> 3.50 kpc`, `sigma_LOS -> 10.86 km/s`, apocenter `9.36 km/s`).
4. **Ab Initio Parameter Audit, CMB Lensing Forecasts, & Benchmark vs. nuHDM:**
   - Excludes thermal `11.848 eV` Mode-1 production via Lyman-alpha (`k_fs = 0.0182 h/Mpc` `[NO-GO]`), keeps `Omega_1/Omega_b` explicitly `[INPUT]`, and forecasts opposite-sign `CMB-S4` lensing tomography for `U2` (`-2.44%`, `6.49 sigma`) vs. `M5` (`+1.41%`, `4.20 sigma`).
   - Head-to-head comparison against Hybrid Milgromian Cosmology (`nuHDM`, `fid` 11.2 eV & `opt` 12.2 eV) across identical `CAMB 2.0.5`, DESI DR2, corrected bolometric COBE/FIRAS, Tremaine-Gunn, and 3D QUMOND pipelines confirms strong tensions in `opt-nuHDM` (`Plik 215 = 1048.7`, DESI `1275.92`, `N_eff = 4.046` DESI `2299.84`, age `14.64 Gyr`, GR lensing `A_L = 0.6869`, and `z = 0` QUMOND over-collapse `sigma_8^box = 7.91-9.07`).

---

## Contents (All Direct Unpacked Files)

- **Manuscript PDF:** `Pavliuk_2026_Covariant_Model_F_Complete_Benchmark.pdf` (25 pages, 5,199,428 bytes, SHA-256: `a06b42863ff1eabd79127efc3e39011491da35f720c573a3159b986266f88259`)
- **Main LaTeX Source:** `Pavliuk_2026_Covariant_Model_F_Complete_Benchmark.tex`
- **Auto-Generated Numerical Macro Libraries:** `numbers_p08_sparc_galaxies_rar.tex`, `numbers_modelF_3d_pm_desi_cmbl.tex`, `numbers_nuhdm_vs_modelF.tex`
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

> Pavliuk, H. (2026). *Covariant Model F Across All Scales: SPARC Galaxies, DESI DR2 Unimodular Diffusion, 3D Particle-Mesh Dynamics, CMB Lensing, and nuHDM Benchmark*. Zenodo Concept DOI: `10.5281/zenodo.24788213` (https://doi.org/10.5281/zenodo.24788213).
