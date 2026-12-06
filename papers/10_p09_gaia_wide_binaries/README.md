# Gaia DR4 All-Sky Wide Binaries (<250 pc), Galactic External Field Effect, and Local Tidal Screening in the Covariant IR Q_D Phase Medium

**Author:** H. Pavliuk (Hryhorii Pavliuk), ORCID `0009-0000-0899-3463`  
**Paper Permanent Concept DOI:** [10.5281/zenodo.24496118](https://doi.org/10.5281/zenodo.24496118)  
**Core Monograph Permanent Concept DOI:** [10.5281/zenodo.24747001](https://doi.org/10.5281/zenodo.24747001)  
**Single-Action Foundation Permanent Concept DOI:** [10.5281/zenodo.24799502](https://doi.org/10.5281/zenodo.24799502)  
**Edition:** Version `6.0.0` (December 6, 2026 — Live ESA Gaia DR4 All-Sky `<250 pc` Empirical Update)

## Overview

Self-contained English manuscript and reproducible Python verification suite deriving exact Solar-neighborhood wide-binary predictions of the single-metric covariant IR Q_D phase medium (Unified Phase Dynamics of Feynman Path Contours), resolving the Cassini Saturn quadrupole `Q_2` constraint via gauge-invariant Weyl tidal-frequency screening, and confronting both unscreened and tidal-screened predictions with a complete **360-degree all-sky (`<250 pc`) blind wide-binary test on live ESA Gaia Data Release 4 (Gaia DR4)**.

### Key Verified Results (v6.0.0)
- **Exact QUMOND Galactic EFE (`g_MW = 2.092e-10 m/s^2`, `a_0 = 1.04571e-10 m/s^2`):** `e_N = 1.3839`, asymptotic boost `alpha_QUMOND = 1.3195` (`gamma_v = 1.1487`), matching exact AQUAL `1.3038` to `1.2%` and linearized PDE check `4.57e-5`.
- **Cassini `Q_2` Resolution via Local Weyl Tidal Screening (`omega_* = 1.5e-13 s^-1`):** Unscreened `Q_2 = +2.05e-26 s^-2` (`+5.84 sigma`) drops to `+1.2e-29 s^-2` (`-1.00 sigma`, `<= 1 sigma`), while preserving `S_tidal = 0.99963` at `R = 2 kpc` inside SPARC galaxies.
- **Live ESA Gaia DR4 All-Sky 360-deg Test (`<250 pc`, 48 HEALPix tiles, 1,008,830 unique stars):**
  - Double DR4 hidden-triple purge (`gaiadr4.all_source_flags` `non_single_star == 0` + `gaiadr4.nss_acceleration_astro`) removes `3,182` hidden multiples (`253` astrometric acceleration companions), leaving `6,947` Golden binaries (`3,407` Newtonian anchors in `0.5-2.0 kAU`, `1,325` wide binaries in `5.5-32 kAU`) with 5-shift chance background `9.6 pairs/sky` (`<= 1.0%` at `25 kAU`, CDF-subtracted).
  - Background-subtracted Golden velocity ratio: `1.0726 +/- 0.0278` (`5.5-13 kAU`, `+2.61 sigma`), `1.1306 +/- 0.0422` (`13-32 kAU`, `+3.10 sigma` vs Newton, `-0.51 sigma` vs Pure Q_D, `+1.43 sigma` vs Tidal Q_D), `1.1533 +/- 0.0513` (`20-32 kAU`, `N = 215`), and `1.0833 +/- 0.0256` across `5.5-32 kAU` (`+3.25 sigma` vs Newton).
  - Goodness of fit (`s >= 3.5 kAU`, `ndof = 5`): Newton `chi^2 = 19.17`, Pure Q_D `chi^2 = 9.09` (`Delta chi^2 = 10.08`), Tidal-Screened Q_D `chi^2 = 9.59` (`Delta chi^2 = 9.58`).
  - Consistent positive signal across all distance (`<150 pc` vs `150-250 pc`), Galactic-latitude (`|b| >= 25 deg` vs `< 25 deg`), and mass splits; exact 180k-orbit Keplerian MC shows super-thermal eccentricity (`alpha: 1.0 -> 1.3`) shifts `median(v_tilde)` by `-2.32%` (opposite sign), and 120k-orbit forward MC of unresolved `15-80 AU` triples (`f = 10-15%`) yields only `+2.1-3.4%` at `25 kAU`.

## Reproduction

```bash
# 1. Analytical QUMOND/AQUAL EFE, Cassini Q_2, and tidal-screening verification:
python -I code/verify_gaia_wide_binaries.py

# 2. Live ESA Gaia DR4 48-tile HEALPix download + all-sky blind wide-binary analysis:
python code/download_gaia_dr4_healpix.py
python code/analyze_gaia_dr4_allsky_pub.py
```

Exact output JSON ledgers are archived in `data/results_gaia_wide_binaries.json` and `data/gaia_dr4_allsky_pub_results.json`.
