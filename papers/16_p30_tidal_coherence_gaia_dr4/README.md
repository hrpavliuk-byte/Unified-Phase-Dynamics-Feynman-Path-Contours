# First-Principles Weyl Tidal Coherence, Deep Gaia DR4 (G < 21) and WDS Speckle Companion Audit, Mass-Scaling Measurement, and Multi-Model Gravity Comparison

**Author:** H. Pavliuk (Hryhorii Pavliuk), ORCID `0009-0000-0899-3463`  
**Paper Permanent Concept DOI:** [10.5281/zenodo.24885830](https://doi.org/10.5281/zenodo.24885830)  
**Companion Gaia DR4 Paper Concept DOI:** [10.5281/zenodo.24496118](https://doi.org/10.5281/zenodo.24496118)  
**Core Monograph Concept DOI:** [10.5281/zenodo.24747001](https://doi.org/10.5281/zenodo.24747001)  
**Single-Action Foundation Concept DOI:** [10.5281/zenodo.24799502](https://doi.org/10.5281/zenodo.24799502)  
**Version:** `1.0.0` (December 6, 2026)

## Overview

Self-contained English manuscript and reproducible verification code resolving three open problems in wide-binary gravity tests within the Unified Phase Dynamics of Feynman Path Contours (UPD):

1. **First-Principles Weyl Tidal Coherence (`omega_*`):** Symbolic SymPy proof of the traceless Weyl electric tidal invariant (`E_ij E^ij = 6 Omega_K^4`), 1-loop Jacobi-Lyapunov radial squeezing fidelity `S_tidal = exp(-(omega_tidal/omega_*)^2)` with exact `R_scr ~ M_*^(1/3)` scaling, and zero-new-parameter Khronon-Jacobi threshold `omega_* = (3/2)^(1/4) sqrt(2) c mu_K delta_0^(-1/4) = 4.81e-13 s^-1` (`R_scr(1 M_sun) = 7.49 kAU`, Cassini `Q_2 = +1.61e-27 s^-2` = `-0.46 sigma`, SPARC `S_tidal(2 kpc) = 0.999964`).
2. **All-Sky WDS (`73,349` `< 5"` doubles) + SB9 (`4,079` orbits) + Deep ESA Gaia DR4 (`G < 21`, `0.2"-3.5"`) Audit:** Directly vets the `80-250 AU` faint-companion window across all `1,325` wide Golden DR4 binaries (`5.5-32 kAU`), removing `79` flagged pairs (`6.0%`: `5` wide WDS sub-arcsecond triples in `90-298 AU`, `0` SB9 survivors, `74` deep DR4 `G < 21` candidate physical faint companions) to form the `6,843`-pair *Diamond* catalog (`1,246` wide), where the boost survives at `gamma_tilde = 1.0770 +/- 0.0261` (`+2.95 sigma`, rising to `1.1646 +/- 0.0539`, `+3.05 sigma` in `20-32 kAU`).
3. **Direct `omega_*` and Mass-Scaling Exponent `beta` Measurement & 10-Model Comparison:** Joint Diamond DR4 + Cassini `Q_2` fit measures `omega_* = 6.57e-13 s^-1` (`68%` CI `[4.99, 8.26]e-13 s^-1`), enclosing the zero-new-parameter Khronon-Jacobi prediction, which ranks **#1 overall by Akaike Information Criterion (`AIC = 4.82`)** across ten competing models (Newton/LCDM `18.16`, MOG/Vainshtein `22.16`, AeST/Pure Q_D `43.92`, MOND Simple `48.52`, Verlinde EG `> 2.5e5`).

## Files
- `Pavliuk_2026_Tidal_Coherence_Gaia_DR4_Models.pdf` — Complete 12-page manuscript
- `Pavliuk_2026_Tidal_Coherence_Gaia_DR4_Models.tex` & `numbers_p30_tidal_dr4.tex` — LaTeX source & auto-generated macro ledger
- `fig_p30_tidal_dr4_models.png` — 4-panel verification & multi-model comparison figure
- `code/run_p30_master_analysis.py` — Symbolic SymPy proof, Diamond analysis, 15-cell `beta` fit, and 10-model benchmark
- `data/results_p30_tidal_dr4.json` — Complete archived numerical results
