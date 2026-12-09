# First-Principles Weyl Tidal Coherence, Deep Gaia DR4 (G < 21) and WDS Speckle Companion Audit, Mass-Scaling Measurement, and Multi-Model Gravity Comparison

**Author:** H. Pavliuk (Hryhorii Pavliuk), ORCID `0009-0000-0899-3463`  
**Paper Permanent Concept DOI:** [10.5281/zenodo.24885830](https://doi.org/10.5281/zenodo.24885830)  
**Companion Gaia DR4 Paper Concept DOI:** [10.5281/zenodo.24496118](https://doi.org/10.5281/zenodo.24496118) (Version 6.1.0)  
**Research Treatise Concept DOI:** [10.5281/zenodo.24747001](https://doi.org/10.5281/zenodo.24747001) (Version 2.4.0, 402 pp., 11 chapters)  
**Single-Action Foundation Concept DOI:** [10.5281/zenodo.24799502](https://doi.org/10.5281/zenodo.24799502) (Version 2.4.0)  
**Version:** `1.1.0` (December 9, 2026)

## Overview

Self-contained English manuscript and reproducible verification code addressing three open questions in wide-binary gravity tests within the Unified Phase Dynamics of Feynman Path Contours (UPD), fully synchronized with Chapter 5 of the published Research Treatise (v2.4.0):

1. **First-Principles Weyl Tidal Coherence (`omega_*`):** Symbolic SymPy proof of the traceless Weyl electric tidal invariant (`E_ij E^ij = 6 Omega_K^4`), 1-loop Jacobi-Lyapunov radial squeezing fidelity `S_tidal = exp(-(omega_tidal/omega_*)^2)` with exact `R_scr ~ M_*^(1/3)` scaling, and zero-new-parameter Khronon-Jacobi threshold `omega_* = (3/2)^(1/4) sqrt(2) c mu_K delta_0^(-1/4) = 4.81e-13 s^-1` (`R_scr(1 M_sun) = 7.49 kAU`, Cassini `Q_2 = +1.61e-27 s^-2` = `-0.46 sigma`, SPARC `S_tidal(2 kpc) = 0.999964`).
2. **All-Sky WDS (`73,349` `< 5"` doubles) + SB9 (`4,079` orbits) + Deep ESA Gaia DR4 (`G < 21`, `0.2"-3.5"`) Audit (RV-Perspective Corrected):** Directly vets the `80-250 AU` faint-companion window across all `1,325` wide Golden DR4 binaries (`5.5-32 kAU`), removing `79` flagged pairs (`6.0%`: `5` wide WDS sub-arcsecond triples in `90-298 AU`, `0` SB9 survivors, `74` deep DR4 `G < 21` candidate physical faint companions) to form the `6,843`-pair *Diamond* catalog (`3,395` inner anchor, `1,246` wide). With exact radial-velocity perspective projection (cross-checked against 3D tangent-plane projection to `5.0e-10` median relative difference), the wide-binary excess persists at `gamma_tilde = 1.0689 +/- 0.0274` (`+2.51 sigma` vs. Newton across `5.5-32 kAU`, rising to `1.1507 +/- 0.0680`, `+2.22 sigma` in `20-32 kAU`, matching Khronon-Jacobi `1.1438` within `+0.10 sigma`).
3. **Full-Covariance `omega_*` and 15-Cell `beta` Evaluation & 10-Model Comparison:** Joint Diamond DR4 (5 test bins `s >= 3.5 kAU` with the full `1.36%` shared-anchor covariance matrix) + Cassini `Q_2` fit measures `omega_* = 5.74e-13 s^-1` (`68%` CI `[3.21, 7.82]e-13 s^-1`, `R_scr(1 M_sun) = 6.65 kAU`, `chi^2_DR4,cov = 3.05`, `chi^2_tot,cov = 3.07`), directly enclosing the Khronon-Jacobi prediction within `0.48 sigma` (`Delta chi^2_tot,cov = +0.23`). Across 15 mass-separation cells (block-diagonal tertile-anchor covariance + Cassini `Q_2`), Weyl tidal screening (`beta = 1/3`, `chi^2_tot,cov = 17.85`) improves over Newton (`22.78`) by `Delta chi^2_cov = 4.93` and over unscreened `Q_D` (`59.17`) by `41.32`; candidly, Gaia DR4 alone does not separate `beta = 1/3` from `beta = 1/2` (`17.22`, `Delta chi^2_cov = 0.63`), so preference for `beta = 1/3` rests on simultaneous SPARC RAR consistency. Across ten competing gravity models, Khronon-Jacobi `Q_D` attains the lowest joint full-covariance Akaike Information Criterion (`AIC_cov = 3.30` vs. `5.07` 1-parameter joint fit, `7.63` fixed-threshold tidal, `10.22` Newton/LCDM [`chi^2_DR4,cov = 9.22`, `p = 0.101`, not yet excluded at `>3 sigma`], `12.66` MOND Standard, `14.22` MOG/Vainshtein, `42.63` AeST/Pure `Q_D`, `45.54` MOND Simple, and `> 2.5e5` Verlinde EG).

## Files

- `Pavliuk_2026_Tidal_Coherence_Gaia_DR4_Models.pdf` — Complete compiled English manuscript (Version 1.1.0)
- `Pavliuk_2026_Tidal_Coherence_Gaia_DR4_Models.tex` & `numbers_p30_tidal_dr4.tex` — LaTeX source & synchronized macro ledger
- `fig_p30_tidal_dr4_models.png` — 4-panel RV-corrected full-covariance verification & multi-model comparison figure
- `code/verify_gaia_dr4_rv_corrected.py` — Deterministic full-covariance & RV-perspective verification pipeline
- `code/run_p30_master_analysis.py` — Symbolic SymPy Weyl tidal proof, QUMOND/Cassini solvers, and full-covariance multi-model benchmark
- `code/analyze_gaia_dr4_allsky_pub.py` — All-sky Gaia DR4 catalog loader and exact RV-perspective pair builder
- `data/results_gaia_dr4_rv_corrected.json` — Complete archived RV-corrected full-covariance numerical ledger
- `data/results_p30_tidal_dr4.json` — Structured symbolic proof, Diamond counts, 15-cell tertiles, and 10-model benchmark archive
- `CITATION.cff`, `zenodo_metadata.json`, `LICENSE`, `MANIFEST_SHA256.txt` — Citation metadata, CC-BY-4.0 license, and SHA-256 verification ledger
