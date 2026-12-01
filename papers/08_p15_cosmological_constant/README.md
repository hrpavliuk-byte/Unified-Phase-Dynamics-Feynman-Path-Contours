# Branch 4 Paper P15: Cosmological Constant Problem — Exact Unimodular SDiff(M) Vacuum Decoupling, Mode-2 CMB/DESI Audit, and External Buchert–Wiltshire Void–Wall Backreaction

- **Author:** H. Pavliuk (Hryhorii Pavliuk), ORCID `0009-0000-0899-3463`
- **Paper Concept DOI:** [10.5281/zenodo.24338193](https://doi.org/10.5281/zenodo.24338193)
- **Core Monograph Concept DOI:** [10.5281/zenodo.24226129](https://doi.org/10.5281/zenodo.24226129)
- **Version:** `4.3.0-B4` (Unified Phase Dynamics Branch 4 Complete 28-Paper Programme)
- **License:** CC-BY-4.0

## Summary of Key Computed Results (`v4.3.0-B4`)
1. **Unimodular `SDiff(M)` Vacuum Decoupling (`[AXIOM]` / `[DERIVED]`):** Under the Branch 4 double quartic Lee–Wick / Anselmi fakeon propagator (`N_G = 48`, `s_min = 5.44e-72 m^2`, `M_UV = 8.459e19 GeV`), the Standard Model bare zero-point density (`A_0 = -62`, `5.24e115 J/m^3`, 124.99 orders above observed `rho_DE = 5.33e-10 J/m^3`, `rho_2^(1/4) = 2.25 meV` anchoring Papers P00 and P26) decouples algebraically via trace-free Einstein projection with decoupling factor `= 0` and bare `Omega_Lambda === 0`.
2. **Official Full-Covariance DESI DR2 (`13x13`) & SDSS/BOSS/eBOSS DR16 (`12` pts) Audit (`v4.3.0-B4`):** With `H_0` solved strictly from Planck 2018 `100*theta_* = 1.04119` (`+0.29 sigma`, zero DESI/SDSS fitting of `H_0`) against flat LCDM (`DESI chi2_13 = 29.81`, diag `24.56`; `SDSS chi2_12 = 16.62`):
   - **Homogeneous Mode-2 Tension (`[MODEL]` / `[OPEN]`):** Fixing `H0 = 67.36` gives `DESI chi2_13 = 16.77` only by breaking Planck `100*theta_* = 1.04554` (`+14.32 sigma`); locking `H0 = 65.97` to Planck `100*theta_*` degrades DESI DR2 to `chi2_13 = 52.94` and SDSS DR16 to `chi2_12 = 23.07`.
   - **External 1-Parameter Buchert–Wiltshire-Inspired Effective FLRW `w(z)` Ansatz (`[MODEL]` / `[INPUT]`, external to `Psi[Sigma]`, NOT full non-FLRW dressed timescape):** Full 11-point scan across `f_v0 in [0.600, 0.800]` (noting explicitly that transplanting `f_v0` from non-FLRW dressed timescape fits into this FLRW `w(z)` ansatz is a phenomenological assumption):
     - **Pan et al. (2012) SDSS DR7 VoidFinder `f_v0 = 0.620` (62%):** `H0 = 74.44`, `w_0 = -1.070`, fails DESI DR2 (`chi2_13 = 67.20`) and SDSS DR16 (`39.72`).
     - **Wiltshire canonical timescape `f_v0 = 0.695`:** `H0 = 70.98`, DESI `chi2_13 = 28.90` (~LCDM), SDSS `22.64`.
     - **Seifert et al. (2025) Pantheon+ SN-only anchor `f_v0 = 0.737` (text for `z_min >= 0.055`, `0.737 +/- 0.029`; 0 BAO in fit):** `H0 = 69.01`, `z_pk = 0.252`, `w_0 = -0.895`, DESI `chi2_13 = 14.87` (`Delta chi2 = -14.94`), SDSS `chi2_12 = 16.12`.
     - **Wiltshire (2009) PRD 80 123512 Table I joint CMB+BAO+SNe tracker `f_v0 = 0.762` (not SN-only, not out-of-sample for BAO):** `H0 = 67.81`, `z_pk = 0.368`, `w_0 = -0.857`, DESI `chi2_13 = 10.48` (`Delta chi2 = -19.34`), SDSS `chi2_12 = 13.82`.
     - **1-parameter DESI BAO optimum `f_v0 = 0.785` (not Pan+ 2012):** `H0 = 66.69`, `z_pk = 0.494`, `w_0 = -0.823`, DESI `chi2_13 = 9.97` (`Delta chi2 = -19.84`), SDSS `chi2_12 = 13.10`, pure `f*sigma_8` `chi2_4 = 3.92`.
3. **Preserved Homogeneous Mode-2 Debye–Maxwell Baseline & 62-Mode Conformal Audit (`[MODEL]` / `[DERIVED]`):** Causal Kramers–Kronig analyticity proves `p = 2` (error `3.3e-16`), `min(1+w) = 0.0289 > 0`, `w(0) = -0.9711`, `|Delta D_L / D_L(z=1)| = 0.70%`, CMB decoupling `7.01e-9` at `z = 1100`, cosmic age `13.72 Gyr` (`+0.53 sigma` vs. Valcin+ 2025); alternative 62-mode conformal sum-rule `(56 dof @ 24.78 GeV, 6 dof @ 201.78 GeV, n_2 < 7.79)`.

## Reproducibility
Run the self-contained verification engine (works both in `code/`+`data/` and flat layouts):
```bash
python -I code/verify_p15_cosmological_constant.py
```
This regenerates `data/results_p15_cosmological_constant.json`, `numbers_p15_cosmological_constant.tex` (83 macros), and `fig_p15_cosmological_constant.png` (300 dpi).
