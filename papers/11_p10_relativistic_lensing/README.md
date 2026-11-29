# Relativistic Gravitational Lensing and Merging Clusters (Branch 4 Paper 10)

**Author:** H. Pavliuk (Hryhorii Pavliuk), ORCID `0009-0000-0899-3463`  
**Paper Permanent Concept DOI:** [10.5281/zenodo.24293793](https://doi.org/10.5281/zenodo.24293793)  
**Core Monograph Concept DOI:** [10.5281/zenodo.24226129](https://doi.org/10.5281/zenodo.24226129)  
**Edition:** Version `4.2.0-B4` (Unified Phase Dynamics of Feynman Path Contours)

## Overview

Self-contained English manuscript and reproducible Python verification suite establishing single-metric relativistic gravitational lensing (`Phi = Psi`, `gamma = 1`, `c_T = c`) in Covariant Model F and proving how the microscopic dual-phase 3D superfluid transition (`v_crit = 500 km/s`, `m_mode = 11.85 eV`, `sigma/m = 0`) resolves both the Bullet Cluster 100 kpc BCG core deficit and spatial lensing-gas decoupling without WIMPs.

### Key Verified Results
- **Single-Metric Lensing:** Exact `Phi = Psi`, `gamma = 1`, zero gravitational slip, exact Solar deflection `1.7512 arcsec`, luminal tensor speed `c_T = c` (retiring disformal metrics).
- **Galaxy-Galaxy Weak Lensing (KiDS-1000):** `DeltaSigma = 17.53 Msun/pc^2` (`11.7x` boost) at `100 kpc` and `1.68 Msun/pc^2` (`112.3x` boost) at `1 Mpc`.
- **Quantitative `[NO-GO]` of Pure Galactic RAR in Bullet Core (`v4.2.0-B4`):** On the Clowe+ (2006) 100 kpc BCG aperture (`0.36 +/- 0.06`), Newtonian baryons give `0.0698` (`-4.84 sigma`) and pure galactic RAR gives `0.1177` (`-4.04 sigma`, `3.06x` deficit) while peaking on shocked gas (`kappa_gas = 0.642 > kappa_gal = 0.620`).
- **Dual-Phase Superfluid Resolution (`v4.2.0-B4`):** Bullet Cluster virial velocities (`1350 km/s > v_crit = 500 km/s`; shock core `4500 km/s`) drive `T/T_c = 7.29` (`81.0` in shock core) and `f_sf = 0.000`, melting the `11.85 eV` neutral 3D continuum cleanly into its normal collisionless wave-inertia phase (`sigma/m = 0`, zero WIMPs). Analytic projected NFW yields `kappa = 0.403` (`+0.72 sigma`, `c=2.0`) to `0.452` (`+1.54 sigma`, `c=2.5`), while Jeans-cored Model F + Mode 1 (`r_c = 23.4 kpc << 100 kpc`, `c_s1 = 373.0 km/s`) gives `0.399` (`+0.65 sigma`) to `0.448` (`+1.47 sigma`) with `kappa_chi < 0.002` and galaxy-centroid peaking (`kappa_gal = 1.234 > kappa_gas = 0.717`).
- **El Gordo & Open Work:** Audited at Planck `f_b = 0.1571` (`M_b = 3.35e14 Msun`). Full 2D hydro/caustic strong-lensing simulation is tagged `[OPEN]`.

## Reproduction

```bash
python -I code/verify_p10_relativistic_lensing.py
```

Regenerates `data/results_p10_relativistic_lensing.json`, `numbers_p10_relativistic_lensing.tex` (45 macros), and `fig_p10_relativistic_lensing.png`.
