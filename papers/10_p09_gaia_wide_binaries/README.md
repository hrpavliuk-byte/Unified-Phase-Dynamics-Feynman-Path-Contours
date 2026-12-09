# Gaia DR4 All-Sky Wide Binaries (<250 pc), Galactic External Field Effect, and Local Tidal Screening in the Covariant IR Q_D Phase Medium

**Author:** H. Pavliuk (Hryhorii Pavliuk), ORCID `0009-0000-0899-3463`  
**Paper Permanent Concept DOI:** [10.5281/zenodo.24496118](https://doi.org/10.5281/zenodo.24496118)  
**Research Treatise (v2.4.0, 402 pp., 11 chapters) Permanent Concept DOI:** [10.5281/zenodo.24747001](https://doi.org/10.5281/zenodo.24747001)  
**Single-Action Foundation (v2.4.0) Permanent Concept DOI:** [10.5281/zenodo.24799502](https://doi.org/10.5281/zenodo.24799502)  
**Companion Tidal Coherence & Deep Gaia DR4 Diamond Audit (v1.1.0) Permanent Concept DOI:** [10.5281/zenodo.24885830](https://doi.org/10.5281/zenodo.24885830)  
**Edition:** Version `6.1.0` (December 9, 2026 — RV-Perspective-Corrected & Full-Covariance Live ESA Gaia DR4 All-Sky `<250 pc` Edition)

## Overview

Self-contained English manuscript and reproducible Python verification suite deriving exact Solar-neighborhood wide-binary predictions of the single-metric covariant IR Q_D phase medium (Unified Phase Dynamics of Feynman Path Contours), resolving the Cassini Saturn quadrupole `Q_2` constraint via gauge-invariant Weyl tidal-frequency screening, and confronting unscreened, fixed-threshold tidal, and Khronon--Jacobi tidal-coherence predictions with a complete **360-degree all-sky (`<250 pc`) blind wide-binary test on live ESA Gaia Data Release 4 (Gaia DR4)**.

### Key Verified Results (v6.1.0)
- **Exact QUMOND Galactic EFE (`g_MW = 2.092e-10 m/s^2`, `a_0 = 1.04571e-10 m/s^2`):** `e_N = 1.3839`, asymptotic boost `alpha_QUMOND = 1.3195` (`gamma_v = 1.1487`), matching exact AQUAL `1.3038` to `1.2%` and linearized PDE check `4.57e-5`.
- **Cassini `Q_2` Resolution via Local Weyl Tidal Screening:** Unscreened `Q_2 = +2.05e-26 s^-2` (`+5.84 sigma`) drops to `+1.2e-29 s^-2` (`-1.00 sigma`) at the conservative fixed benchmark `omega_* = 1.5e-13 s^-1` (`R_scr = 16.28 kAU (M_*/M_sun)^(1/3)`, `S_tidal(2 kpc) = 0.99963`) and to `+1.61e-27 s^-2` (`-0.46 sigma`) at the analytical Khronon--Jacobi coherence scale `omega_*^Khronon = 4.81e-13 s^-1` (`R_scr(1 M_sun) = 7.49 kAU`, `S_tidal(2 kpc) = 0.999964`, Concept DOI `10.5281/zenodo.24885830`).
- **Live ESA Gaia DR4 All-Sky 360-deg Test (`<250 pc`, 48 HEALPix tiles, `1,008,830` unique stars):**
  - Double DR4 hidden-triple purge (`gaiadr4.all_source_flags` `non_single_star == 0` + `gaiadr4.nss_acceleration_astro`) removes `3,182` hidden multiples (`253` astrometric acceleration companions), leaving `6,947` Golden binaries (`3,407` Newtonian anchors in `0.5-2.0 kAU`, `1,926` intermediate in `2.0-5.5 kAU`, `1,325` wide binaries in `5.5-32 kAU`, and `289` in catalog margins `0.4-0.5` and `32-40 kAU`).
  - Exact radial-velocity perspective correction verified against full 3D space-velocity tangent-plane projection across all `6,947` Golden pairs (median relative difference `5.0e-10`, 95th percentile `5.7e-8`, max `4.9e-5`), paired with unordered (`i < j`) 5-shift synthetic coordinate background CDF subtraction (`22` shifted matches, `4.4 pairs/sky` across `0.4-40 kAU`, `2.4 pairs/sky` in `5.5-32 kAU`, `<= 0.5%` in `20-32 kAU`).
  - RV-perspective-corrected Golden velocity ratio: `1.0647 +/- 0.0304` (`5.5-13 kAU`, `+2.13 sigma`), `1.1012 +/- 0.0461` (`13-32 kAU`, `+2.20 sigma`), `1.1321 +/- 0.0585` (`18-35 kAU`, `+2.26 sigma`), `1.1446 +/- 0.0652` (`20-32 kAU`, `N = 216`, `+2.24 sigma` pooled), and `1.0746 +/- 0.0290` across `5.5-32 kAU` (`+2.57 sigma` vs Newton, `-0.51 sigma` vs Khronon--Jacobi tidal `Q_D`).
  - Full shared-anchor covariance goodness of fit (`s >= 3.5 kAU`, `ndof = 5`, `1.39%` common anchor uncertainty): Newton `chi^2_cov = 10.65` (`p = 0.059`), Pure unscreened `Q_D` `7.34` (`p = 0.197`), Fixed-threshold tidal `Q_D` `5.72` (`p = 0.334`), and Khronon--Jacobi tidal `Q_D` `2.42` (`p = 0.788`, `Delta chi^2_cov = 8.23` relative to Newton). Stated candidly, Newtonian gravity (`p = 0.059`) is not yet excluded at `>3 sigma`.
  - Consistent positive excess across all distance (`<150 pc` vs `150-250 pc`), Galactic-latitude (`|b| >= 25 deg` vs `< 25 deg`), and mass splits; exact 180k-orbit Keplerian MC shows super-thermal eccentricity (`alpha: 1.0 -> 1.3`) shifts `median(v_tilde)` by `-2.32%` (downward), and 120k-orbit forward MC of unresolved `15-80 AU` triples (`f = 10-15%`) yields only `+2.1-3.4%` at `25 kAU`.

## Reproduction

```bash
# 1. Analytical QUMOND/AQUAL EFE, Cassini Q_2, and tidal-screening verification:
python -I code/verify_gaia_wide_binaries.py

# 2. Live ESA Gaia DR4 48-tile HEALPix download + all-sky blind wide-binary analysis:
python code/download_gaia_dr4_healpix.py
python code/analyze_gaia_dr4_allsky_pub.py

# 3. Deterministic RV-perspective-corrected & full-shared-anchor-covariance audit:
python code/verify_gaia_dr4_rv_corrected.py
python code/verify_gaia_dr4_covariance.py
```

Exact output JSON ledgers are archived in `data/results_gaia_wide_binaries.json` and `data/results_gaia_dr4_rv_corrected.json`.
