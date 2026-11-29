# Branch 4 Paper P15: Cosmological Constant Problem — Exact Unimodular SDiff(M) Vacuum Decoupling and Zero-Shape-Parameter Buchert–Wiltshire Void–Wall Relaxation

- **Author:** H. Pavliuk (Hryhorii Pavliuk), ORCID `0009-0000-0899-3463`
- **Paper Concept DOI:** [10.5281/zenodo.24338193](https://doi.org/10.5281/zenodo.24338193)
- **Core Monograph Concept DOI:** [10.5281/zenodo.24226129](https://doi.org/10.5281/zenodo.24226129)
- **Version:** `4.2.0-B4` (Unified Phase Dynamics Branch 4 Complete 28-Paper Programme)
- **License:** CC-BY-4.0

## Summary of Key Computed Results (`v4.2.0-B4`)
1. **Unimodular `SDiff(M)` Vacuum Decoupling (`[AXIOM]` / `[DERIVED]`):** Under the Branch 4 double quartic Lee–Wick / Anselmi fakeon propagator (`N_G = 48`, `s_min = 5.44e-72 m^2`, `M_UV = 8.459e19 GeV`), the Standard Model bare zero-point density (`A_0 = -62`, `5.24e115 J/m^3`, 124.99 orders above observed `rho_DE = 5.33e-10 J/m^3`, `rho_2^(1/4) = 2.25 meV` anchoring Papers P00 and P26) decouples algebraically via trace-free Einstein projection with decoupling factor `= 0` and bare `Omega_Lambda === 0`.
2. **Zero-Shape-Parameter Buchert–Wiltshire Void–Wall Closure (`[DERIVED]` / `[MODEL]` — New in `v4.2.0-B4`):** Closes the `+2` free phenomenological Mode-2 parameters `(r_a, w_amp)` previously left `[OPEN]` via `Omega_rel^Buchert(z) = Omega_rel,0 * [f_v(z)^2 (1 - f_v(z))] / [f_v0^2 (1 - f_v0)]` (`Omega_Lambda === 0`) with exact analytical `z_pk` and `w_0`. Direct evaluation against 13-bin DESI DR2 BAO and Planck 2018 `100*theta_*` with **0 free DE shape parameters**:
   - **SDSS DR7 observed void fraction `f_v0 = 0.785` (Pan+ 2012):** `H0 = 66.69`, `100*theta_* = 1.04120` (`+0.32 sigma`), `z_pk = 0.494`, `w_0 = -0.823`, **DESI DR2 `chi2_13 = 9.99` vs. flat LCDM `25.91` (`Delta chi2 = -15.92` WIN)**.
   - **Wiltshire tracker benchmark `f_v0 = 0.762` (Seifert, Lane & Wiltshire 2025):** `H0 = 67.78`, `100*theta_* = 1.04111` (`+0.04 sigma`), `z_pk = 0.368`, `w_0 = -0.857`, **DESI DR2 `chi2_13 = 10.98` (`Delta chi2 = -14.93` WIN)**.
3. **Preserved Homogeneous Mode-2 Debye–Maxwell Baseline & 62-Mode Conformal Audit (`[MODEL]` / `[DERIVED]`):** Causal Kramers–Kronig analyticity proves `p = 2` (error `3.3e-16`), `min(1+w) = 0.0289 > 0`, `w(0) = -0.9711`, `|Delta D_L / D_L(z=1)| = 0.70%`, CMB decoupling `7.01e-9` at `z = 1100`, cosmic age `13.72 Gyr` (`+0.53 sigma` vs. Valcin+ 2025); alternative 62-mode conformal sum-rule `(56 dof @ 24.78 GeV, 6 dof @ 201.78 GeV, n_2 < 7.79)`.

## Reproducibility
Run the self-contained verification engine (works both in `code/`+`data/` and flat layouts):
```bash
python -I code/verify_p15_cosmological_constant.py
```
This regenerates `data/results_p15_cosmological_constant.json`, `numbers_p15_cosmological_constant.tex` (56 macros), and `fig_p15_cosmological_constant.png` (300 dpi).
