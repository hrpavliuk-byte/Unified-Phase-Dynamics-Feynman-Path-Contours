# Galactic Rotation Curves and the Radial Acceleration Relation (Branch 4 Paper 08)

**Author:** H. Pavliuk (Hryhorii Pavliuk), ORCID `0009-0000-0899-3463`  
**Paper Permanent Concept DOI:** [10.5281/zenodo.24293023](https://doi.org/10.5281/zenodo.24293023)  
**Core Monograph Concept DOI:** [10.5281/zenodo.24226129](https://doi.org/10.5281/zenodo.24226129)  
**Edition:** Version `4.4.0-B4` (Unified Phase Dynamics of Feynman Path Contours)

## Overview (`v4.4.0-B4`)

Self-contained English manuscript and reproducible Python verification suite evaluating galactic rotation curves, the Radial Acceleration Relation (RAR), the strict Baryonic Tully-Fisher Relation (BTFR), exact Noether momentum conservation of the QUMOND-Yukawa action, Solar-System tidal coherence screening (`R_scr = 16.28 kAU`, synchronized with Paper P09), high-redshift rotation-disk `a_0(z)` evolution (`RC100` + `Genzel+ 2020`), dwarf-satellite External Field Effects (EFE), and an honest open globular-cluster audit (`NGC 2419`) inside single-metric Covariant Model F coupled to the causally relaxing Mode-1 phase medium (`sigma/m === 0`).

### Key Verified Results (`a_0 = c H_0 / (2 pi) = 1.04571e-10 m/s^2`, `H_0 = 67.627 km/s/Mpc`)
- **Cross-Domain Planck-CMB Out-of-Sample SPARC Control (`v4.4.0-B4`):** Locking `a_0 = c H_0 / (2 pi) = 1.04158e-10 m/s^2` strictly from Planck 2018 CMB `H_0 = 67.36` (zero galactic amplitude fitting; fixed `Ups_disk = 0.50`, `Ups_bul = 0.70`, V3 RAR functional form `[exp(sqrt(y))-1]^(-1)`) yields `RMS = 0.1338 dex` (`bias = +0.0178 dex`, strict BTFR `0.0778 dex`) across all 2,700 clean SPARC points vs. Newtonian baryons (`0.5145 dex`), canonical Branch 4 (`0.1337 dex`), and empirical McGaugh+16 (`0.1328 dex`).
- **Covariant QUMOND-Yukawa Action, Exact Noether Recoil & Screening `[NO-GO]` Bounds:** Proves the exact momentum-conservation recoil theorem `int [-rho_tot grad Phi_chi + rho_1 a_back] d^3x = 0` (`a_back = -grad(2 psi Phi_chi / c_s1^2)`, spectral numerical residual `1.51e-3`), driving 60-shell Milky Way Mode-1 outflow to `R_1/2 = 8.63 Mpc` (`0.0%` double-counting inside `120 kpc`). Quantitative `[NO-GO]` exclusions rule out single-field split-AQUAL Yukawa (`-7,047 mas/cy` retrograde Saturn precession, `17,618 sigma` vs Cassini) and local overdensity screening (`chi^2 = 164.3` across 11 Coma UDGs, `+1.28 dex` deficit).
- **P09-Synchronized Solar Tidal Screening & High-`z` `a_0` Proof:** Frobenius tidal-frequency screening (`omega_* = 1.5e-13 s^-1`, `R_scr = 16.28 kAU (M_*/M_sun)^(1/3)`) suppresses the Solar Galactic-EFE quadrupole `Q_2` from `+5.84 sigma` (`[NO-GO]`) to `-1.00 sigma` vs Cassini (matching Paper P09). Across 5 high-redshift disk bins (`z = 0.90..2.20`, `RC100` + `Genzel+ 2020`, `Omega_m = 0.310`), constant `a_0 = c H_0 / (2 pi)` achieves `chi^2 = 3.00` vs running `a_0(z) = c H(z) / (2 pi)` at `chi^2 = 13.28` (`Delta chi^2 = +10.28`, `3.21 sigma` preference).
- **Five-Variant Microscopic Discrimination:** Uniquely selects the locked single-channel (`gamma = 1`) compound-Poisson random-phase walk `nu_tilde(y) = [exp(sqrt(y)) - 1]^(-1)` (50,000-trial Monte Carlo max error `0.60%`, deep-acceleration ratio `1.005`, Saturn anomaly `10^-344.3`).
- **Zero Galactic Double-Counting:** Causal Mode-1 relaxation (`tau_rel = 7.38 Gyr`, `c_s0 = 500 km/s` `[POSTULATE]`) heats mature galactic halos to `c_s1 = 440.1 km/s > v_flat`, keeping hydrostatic double-counting at `0.0004%` (`10 kpc`) to `0.036%` (`120 kpc`) in the Milky Way and `<= 0.018%` across all 2,700 clean SPARC radial points.
- **Full SPARC 175-Galaxy Benchmark (Zero Per-Galaxy Fitting):** `RMS = 0.1337 dex` across 2,700 clean points (149 galaxies, fixed `Ups_disk = 0.50`, `Ups_bul = 0.70`), median `|Delta V|/V = 8.93%`, and `RMS = 0.0770 dex` (`82.9%` within `2 sigma`) on the 123-galaxy strict BTFR.
- **Honest Dwarf-Satellite & Globular-Cluster `[OPEN]` Audit:** Crater II matches Ji+ (2021) at `-1.32 sigma` (`1.94 km/s`), while residual equilibrium tensions in NGC 1052-DF2 (`+2.25 sigma`), NGC 1052-DF4 (`+3.29 sigma`, tidal tails), and outer globular cluster NGC 2419 (`R_scr = 7.62 pc < r_h = 21.0 pc`, isotropic `6.34 km/s` vs `4.14 km/s`) are explicitly flagged `[OPEN]`.

## Reproduction

```bash
python -I code/verify_p08_sparc_galaxies_rar.py
```

The script works portably in both `code/`+`data/` and flat layouts, loading `data/sparc_175_dataset.json` and regenerating `data/results_p08_sparc_galaxies_rar.json`, `numbers_p08_sparc_galaxies_rar.tex` (52 macros), and `fig_p08_sparc_galaxies_rar.png`.
