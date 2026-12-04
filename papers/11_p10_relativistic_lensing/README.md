# Relativistic Gravitational Lensing and Merging Clusters in Covariant IR Q_D phase medium

**Author:** H. Pavliuk (Hryhorii Pavliuk), ORCID `0009-0000-0899-3463`  
**Paper Permanent Concept DOI:** [10.5281/zenodo.24293793](https://doi.org/10.5281/zenodo.24293793)  
**Core Monograph (Second Edition) Permanent Concept DOI:** [10.5281/zenodo.24747001](https://doi.org/10.5281/zenodo.24747001)
**Edition:** Version `5.0.0` (Unified Phase Dynamics of Feynman Path Contours)

## Overview

Self-contained English manuscript and reproducible Python verification suite establishing single-metric relativistic gravitational lensing (`Phi = Psi`, `gamma = 1`, `c_T = c`) in Covariant IR Q_D phase medium (QUMOND-Yukawa) coupled to a collisionless causally relaxing wave phase-medium (`c_s0 = 500 km/s` `[POSTULATE]`, `sigma/m = 0`), auditing isolated galaxy weak lensing out to `1 Mpc` (KiDS-1000 & Mistele+ 2024), Bullet Cluster `100 kpc` core convergence and spatial lensing-gas decoupling, and 22 cluster-member galaxies in Coma and Fornax.

### Key Verified Results
- **Single-Metric Lensing:** Exact `Phi = Psi`, `gamma = 1`, zero gravitational slip, exact Solar deflection `1.7512 arcsec`, luminal tensor speed `c_T = c` (retiring disformal metrics).
- **Galaxy-Galaxy Weak Lensing (KiDS-1000 & Mistele+ 2024):** `DeltaSigma = 17.53 Msun/pc^2` (`11.7x` boost) at `100 kpc` and `1.68 Msun/pc^2` (`112.3x` boost) at `1 Mpc`; across the four Mistele+ (2024) isolated-lens bins (`R < 1 Mpc`), dispersed Mode 1 (`lambda_chi = 6.64 Mpc`) maintains flat circular velocities (`chi^2 = 4.9` with 2-halo vs `12.6` flat baseline; `V(<1000)/V(<300)` decline ratio `chi^2 = 4.3`).
- **Quantitative `[NO-GO]` of Pure Galactic RAR in Bullet Core:** On the Clowe+ (2006) 100 kpc BCG aperture (`0.36 +/- 0.06`), Newtonian baryons give `0.0698` (`-4.84 sigma`) and pure galactic RAR gives `0.1177` (`-4.04 sigma`, `3.06x` deficit) while peaking on shocked gas (`kappa_gas = 0.642 > kappa_gal = 0.620`).
- **Collisionless Mode-1 Cluster Resolution & Member-Galaxy Yukawa Screening:** Because Bullet Cluster virial velocities (`~1718 km/s` at `M_200 = 1.5e15 Msun`) exceed the Lacey-Cole EPS Mode-1 dispersion (`c_s1 = 265.8 km/s` on `Omega_m = 0.310`, `265.6 km/s` on `Omega_m = 0.314`, `v_vir / c_s1 = 6.47`, `sigma/m = 0`), Mode 1 remains gravitationally bound (`Omega_1/Omega_b = 5.33` `[INPUT]`). Analytic projected NFW (`1.2e15 Msun`) yields `kappa = 0.403` (`+0.72 sigma`, `c=2.0`) to `0.452` (`+1.54 sigma`, `c=2.5`), while the exact 1D spherical Jeans-cored IR Q_D phase medium Helmholtz BVP (`1.5e15 Msun`, `r_c = 10.8-13.6 kpc << 100 kpc`) gives `0.443` (`+1.39 sigma`) to `0.498` (`+2.31 sigma`) with `kappa_chi = 0.0011` and galaxy-centroid peaking (`kappa_gal = 1.238 > kappa_gas = 0.718`). Inside Coma and Fornax, `(nabla^2 - m_chi^2) psi = 4 pi G rho_tot` cancels `>= 98.7%` (Coma) and `>= 85.9%` (Fornax) of the host external field, yielding Jacobi-equilibrated 2D QUMOND-Yukawa `chi^2 = 62.5` across 22 member galaxies (`Delta chi^2 = -0.1` vs field-RAR null `62.6`; Milgrom 2010 `S^2` Gauss cross-check `58.0`).
- **El Gordo & Open Work:** Audited at Planck `f_b = 0.1571` (`M_b = 3.35e14 Msun`). Full 2D/3D hydro-entropic cosh-dust caustic simulations and intrinsic UDG scatter above the field RAR are tagged `[OPEN]`.

## Reproduction

```bash
python -I code/verify_relativistic_lensing.py
```

Regenerates the numerical results archive under `data/` and `fig_relativistic_lensing.png`.

Cryptographic checksums for all package files are recorded in `MANIFEST_SHA256.txt`.
