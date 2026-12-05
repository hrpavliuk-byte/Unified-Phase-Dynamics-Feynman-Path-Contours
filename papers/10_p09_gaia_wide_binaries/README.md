# Gaia DR3 Wide Binaries, Galactic External Field Effect, and Local Tidal Screening in Covariant IR Q_D Phase Medium

**Author:** H. Pavliuk (Hryhorii Pavliuk), ORCID `0009-0000-0899-3463`
**Paper Permanent Concept DOI:** [10.5281/zenodo.24496118](https://doi.org/10.5281/zenodo.24496118)
**Core Monograph Permanent Concept DOI:** [10.5281/zenodo.24747001](https://doi.org/10.5281/zenodo.24747001)
**Edition:** Version `5.0.0` (Unified Phase Dynamics of Feynman Path Contours)

## Overview

Self-contained English manuscript and reproducible Python verification suite evaluating Solar-neighborhood wide binaries, the QUMOND/AQUAL Galactic External Field Effect (EFE), the Cassini Solar-System quadrupole `Q_2` constraint, local gauge-invariant tidal-frequency screening, and the Gaia DR4 `M_*^(1/3)` vs `M_*^(1/2)` scaling discriminator in single-metric Covariant IR Q_D Phase Medium.

### Key Verified Results
- **Exact QUMOND Galactic EFE (`g_MW = 2.092e-10 m/s^2`, `a_0 = 1.04571e-10 m/s^2`):** `e_N = 1.3839`, asymptotic boost `alpha_QUMOND = 1.3195` (`gamma_v = 1.1487`), matching exact AQUAL `1.3038` to `1.2%` and linearized PDE check `4.57e-5`.
- **Cassini `Q_2` Resolution via Tidal Screening (`omega_* = 1.5e-13 s^-1`):** Unscreened `Q_2 = +2.05e-26 s^-2` (`+5.84 sigma`) drops to `+1.2e-29 s^-2` (`-1.00 sigma`, `<= 1 sigma`), while preserving `S_tidal = 0.99963` at `R = 2 kpc` inside SPARC galaxies.
- **Transparent Dual Gaia DR3 Audit:** Unscreened IR Q_D Phase Medium matches Chae (2024b) at `-0.40 sigma` (but fails Cassini and Banik+ 2024); tidal-screened IR Q_D Phase Medium matches Banik+ (2024) at `+1.30 sigma` (`alpha_grav = 0.064`) while sitting at `-6.10 sigma` below Chae (2023).
- **Decisive Gaia DR4 Prediction:** `R_scr(M_*) = 16.28 kAU (M_*/M_sun)^(1/3)` yields `R_scr(2 M_sun) / R_scr(0.5 M_sun) = 1.5874` vs `2.0000` for any acceleration-threshold theory.

## Reproduction

```bash
python -I code/verify_gaia_wide_binaries.py
```

Cryptographic checksums for all package files are recorded in `MANIFEST_SHA256.txt`.
