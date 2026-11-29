# Galactic Rotation Curves and the Radial Acceleration Relation (Branch 4 Paper 08)

**Author:** H. Pavliuk (Hryhorii Pavliuk), ORCID `0009-0000-0899-3463`  
**Paper Permanent Concept DOI:** [10.5281/zenodo.24293023](https://doi.org/10.5281/zenodo.24293023)  
**Core Monograph Concept DOI:** [10.5281/zenodo.24226129](https://doi.org/10.5281/zenodo.24226129)  
**Edition:** Version `4.2.0-B4` (Unified Phase Dynamics of Feynman Path Contours)

## Overview

Self-contained English manuscript and reproducible Python verification suite evaluating galactic rotation curves, the Radial Acceleration Relation (RAR), the strict Baryonic Tully-Fisher Relation (BTFR), microscopic 3D Bose-Einstein condensate (BEC) superfluidity (`m_mode = 11.848 eV`), Solar-System tidal coherence screening (`R_scr = 26.4 kAU`), and dwarf-satellite External Field Effects (EFE) inside single-metric Covariant Model F coupled to the causally relaxing Mode-1 phase medium.

### Key Verified Results (`a_0 = c H_0 / (2 pi) = 1.04571e-10 m/s^2`, `H_0 = 67.627 km/s/Mpc`)
- **Microscopic 3D BEC Derivation (`v4.2.0-B4`):** Setting `T = T_c` at `v_crit = 500 km/s` and `rho_gal = 0.01 Msun/pc^3` uniquely derives `m_mode = 11.848 eV`, automatically yielding superfluid condensate fractions `f_sf = 0.999` (dwarf), `0.915` (spiral), `0.407` (galaxy group), and `0.000` (Bullet Cluster at `T/T_c = 7.29`). Exact Euler-Lagrange variation of `L_ph = (2/3) K_0 |grad theta_w|^3 - g_c theta_w rho_b` derives deep-MOND RAR `g = sqrt(g_N a_0)`.
- **Solar-System Tidal Screening & Strict `[NO-GO]` Proofs (`v4.2.0-B4`):** Tidal coherence breaking at `R_scr = 26.4 kAU` screens the Solar Galactic-EFE quadrupole `Q_2` from `+7.42 sigma` (`[NO-GO]`) to `-1.00 sigma` vs Cassini (linking to Paper P09). Strict `[NO-GO]` proofs exclude `5.033 GeV` ADM (`T/T_c = 1.97e22`) and thermal `11.85 eV` WDM (`lambda_FS = 40.7 Mpc`, failing Lyman-alpha by `447x`), requiring non-thermal coherent misalignment (Paper P11).
- **Five-Variant Microscopic Discrimination:** Uniquely selects the locked single-channel (`gamma = 1`) compound-Poisson random-phase walk `nu_tilde(y) = [exp(sqrt(y)) - 1]^(-1)` (50,000-trial Monte Carlo max error `0.60%`, deep-acceleration ratio `1.005`, Saturn anomaly `10^-344.3`).
- **Zero Galactic Double-Counting:** Causal Mode-1 heating to `c_s1 = 440.1 km/s > v_flat` keeps hydrostatic double-counting at `0.0004%` (10 kpc) to `0.036%` (120 kpc) in the Milky Way and `<= 0.018%` across all 2,700 clean SPARC radial points.
- **Full SPARC 175-Galaxy Benchmark (Zero Per-Galaxy Fitting):** `RMS = 0.1337 dex` across 2,700 clean points (149 galaxies, fixed `Ups_disk = 0.50`, `Ups_bul = 0.70`), median `|Delta V|/V = 8.93%`, and `RMS = 0.0770 dex` (`82.9%` within `2 sigma`) on the 123-galaxy strict BTFR.
- **Honest Dwarf-Satellite EFE Audit:** Crater II matches Ji+ (2021) at `-1.32 sigma` (`1.94 km/s`), while residual equilibrium tensions in NGC 1052-DF2 (`+2.25 sigma` with group neighbors) and NGC 1052-DF4 (`+3.29 sigma` with aligned neighbors and observed tidal tails) are explicitly flagged as `[OPEN]`.

## Reproduction

```bash
python -I code/verify_p08_sparc_galaxies_rar.py
```

The script works portably in both `code/`+`data/` and flat layouts, loading `data/sparc_175_dataset.json` and regenerating `data/results_p08_sparc_galaxies_rar.json`, `numbers_p08_sparc_galaxies_rar.tex` (47 macros), and `fig_p08_sparc_galaxies_rar.png`.
