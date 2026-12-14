# CMB Acoustic Peaks, Causal Two-Mode VFP Cold Limit, and Linear Cosmological Perturbations in Covariant Model F

**Author:** H. Pavliuk (Hryhorii Pavliuk, ORCID: `0009-0000-0899-3463`), Independent Researcher  
**Programme:** *Unified Phase Dynamics of Feynman Path Contours* (Version `5.1.0`, 2026-12-14)  
**Permanent Concept DOI:** [`10.5281/zenodo.24301701`](https://doi.org/10.5281/zenodo.24301701)  
**Core Monograph Permanent Concept DOI (v2.8.3, 457 pp., 112 Lean 4.36.0 theorems):** [10.5281/zenodo.24747001](https://doi.org/10.5281/zenodo.24747001)  
**Lean 4.36.0 Formal Verification:** `Formal_Lean4_Verification/` (112 audited theorems, 767 checks across 38 live JSONs, `0 sorry`)  
**Repository:** [https://github.com/hrpavliuk-byte/Unified-Phase-Dynamics-Feynman-Path-Contours](https://github.com/hrpavliuk-byte/Unified-Phase-Dynamics-Feynman-Path-Contours)  
**License:** CC-BY-4.0

---

## Overview (`5.1.0`)

Version `5.1.0` adds explicit 3-state Normal Ordering massive-neutrino full-Boltzmann CAMB verification (`Sum m_nu = 0.06 eV`: shifts `100 theta_*` from `1.03968` [`-4.58 sigma`] to `1.04123` [`+0.42 sigma`], `RMS TT/EE = 0.15%`, joint Planck+DESI DR2 `H_0 = 68.43`, `chi^2_tot = 15.69`), pre-inflationary `SO(10)->SM` acoustic-peak protection (`<= 1.04e-5` across the 63-point 2D CAMB scan), and bundled standalone **Lean 4.36.0** verification (`Formal_Lean4_Verification/`).

This standalone technical manuscript and reproducible computational verification package presents the Unified Phase Dynamics (`5.0.0`) linear-order CMB consistency audit, first-principles COBE/FIRAS spectral-distortion upper bounds, and causal early-universe cold limit of the Two-Mode Vlasov-Fokker-Planck (VFP) phase medium within **Single-Metric Covariant Model F**:

- **Causal Two-Mode VFP Cold Recombination Limit:** Integrates the exact causal Israel-Stewart dispersion relaxation ODE (`DOP853`) from deep radiation domination (`z_init = 10^6`) to `z = 0` under `c_s0 = 500 km/s`, `alpha_theta = 0.10`, and `tau_rel = 7.38 Gyr`, matching exact analytical integrating-factor quadrature to `7.65e-12` relative accuracy. At recombination (`z_* = 1089.9`), `c_{s,bg}^2(z_*)/c^2 = 9.02e-22` (`3.56e15x` below the Thomas+ 2016 Planck GDM 99.7% CL upper bound `3.21e-6`, and `1.23e-10` at `z = 3`), whereas an unrelaxed constant-`c_s0` warm medium yields `(c_s0/c)^2 = 2.78e-6` and erases structure above `k_J(0) = 0.13 h/Mpc` (excluded). The cosmic ratio `Omega_1 / Omega_b = 5.327` (Planck reference `5.364`) is supplied as an external input (ab initio derivation from `Psi[Sigma]` remains open).
- **First-Principles COBE/FIRAS 43-Channel Consistency / Upper-Bound Check (New in `5.0.0`):** Integrating the causal VFP ODE (`z = 10^7 -> 1090`) with Chluba-Sunyaev visibility kernels at `100%` photon coupling (`epsilon_gamma = 1`) bounds `mu_VFP_max = 1.05e-31` and `y_VFP_max = 1.23e-21` (vastly below Silk damping `mu_Silk = 1.40e-8`), yielding `chi^2 = 45.03 / 43` on all 43 official NASA LAMBDA COBE/FIRAS channels (raw GLS 95% CL bounds `|mu| < 7.25e-5`, `|y| < 5.54e-6`; consistency / upper-bound check, non-discriminating vs. LCDM).
- **Linear-Order Reduction Consistency:** Because `c_{s,bg}^2(z_*)/c^2 = 9.02e-22` and 30-order Debye-Jeans screening (`Phi_chi / Phi_N = 5.91e-30` at `z = 1100`) reduce Model F mathematically to cold pressureless matter / LCDM at linear order once `Omega_1 / Omega_b` is supplied as an external input, the 5-ODE 6-peak check (fed Planck's `omega_1 = 0.1200, omega_b = 0.02237`, matching `ell_1.. ell_6 = 1698.2` within `1.7% - 4.6%`, `H_3/H_2 = 1.132` vs. pure-baryon `0.644` (excluded)) and full lensed CAMB spectra (`ell_1 = 220`, `ell_2 = 536`, `ell_3 = 814`, `A_1/A_3 = 2.267`, RMS `TT = 0.42%`, `EE = 0.58%` across `ell in [30, 2000]`) serve explicitly as **linear-order consistency checks by reduction to LCDM**, not independent parameter-free peak predictions.
- **Viable Einstein-Aether Window, 1PN & 4x4 FLRW Stability:** Across the broad viable Einstein-Aether window `c_13 = 0`, `0 < c_14 <= 3e-9`, `1.6e-4 <= c_2 <= 0.08` (superluminal aether modes `c_V, c_S ~ 10^2 - 3e3 c`, moving-galaxy backreaction `< 5%`, `|Delta G_BBN / G| < 0.12`, zero new screening parameters) and on the luminal spin-0 reference curve `c_2 = c_14/(1 - 2 c_14)` (`c_14 = 1e-7`, `c_T^2 === 1`, `c_S^2 === 1`, `alpha_1 = -4.00e-7`, `|alpha_2| < 1e-22`, `Delta G_BBN / G = -2.00e-7`), `det A = k^4 (k^2 + m_chi^2)^2 > 0` across 9 decades (max relative error `8.65e-15`).

---

## Reproduction

```bash
python -I code/verify_cmb_perturbations.py
```

Regenerates the numerical results archive under `data/` and `fig_cmb_perturbations.png` (300 dpi, 4-panel).

Cryptographic checksums for all package files are recorded in `MANIFEST_SHA256.txt`.
