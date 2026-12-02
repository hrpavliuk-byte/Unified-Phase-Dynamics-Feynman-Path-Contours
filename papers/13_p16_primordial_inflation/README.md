# Branch 4 Paper P16: Primordial Inflation from Conformal Phase Curvature — Spectral Observables (n_s, r), One-Loop Scale Audit, and Critical Phase-Boundary Closure

- **Author:** H. Pavliuk (Hryhorii Pavliuk), ORCID `0009-0000-0899-3463`
- **Paper Concept DOI:** [10.5281/zenodo.24338709](https://doi.org/10.5281/zenodo.24338709)
- **Core Monograph Concept DOI:** [10.5281/zenodo.24747001](https://doi.org/10.5281/zenodo.24747001)
- **Version:** `4.1.0-B4` (Unified Phase Dynamics Branch 4 Complete 28-Paper Programme)
- **License:** CC-BY-4.0

## Summary of Key Computed Results
1. **Exact Einstein-Frame Klein-Gordon + Friedmann ODE (`[DERIVED]`):** Across `N_* = 55-60` e-folds before exact inflation termination (`epsilon_H = 1` at `phi_end = 0.615 M_Pl_red`), conformal phase curvature predicts `n_s = 0.96444-0.96736`, `r = 0.00364-0.00308`, and `alpha_s = -6.36e-4` to `-5.36e-4`, agreeing within `<1 sigma` with Planck 2018 (`-0.11 sigma` at `N_* = 55`) and sitting `9.9x` below BICEP/Keck BK18 (`r < 0.036`), while transparently noting `-2.90 sigma` (`N_* = 55`) to `-2.04 sigma` (`N_* = 60`) tension with ACT DR6 2025.
2. **One-Loop Trace-Anomaly Audit (`[DERIVED]` / `[OPEN]` for pure `R^2`):** Matching Planck `A_s = 2.100e-9` requires `M_req = 3.03e13 GeV` and dimensionless `alpha_req = (M_Pl_red / M_req)^2 = 6.45e9`, whereas the 1-loop Standard Model trace anomaly gives `alpha_1L = 0.1195` (`A_s = 113.4`, shortfall `5.40e10x` / `10^10.73`).
3. **Three-Mechanism Boundary-State Audit (`v4.1.0-B4`):**
   - **Mechanism 16A (Horizon Entropy & Dvali Species):** Dynamic `N_edge(H) ~ 1/R` fails algebraically (`alpha(R)*R^2 -> R`, `[DERIVED]` no-go); a frozen boundary tower requires `N_sp = 5.63e10` at the Dvali species scale `Lambda_sp = 1.03e13 GeV` (`0.70 H_inf`, `[POSTULATE]/[OPEN]`).
   - **Mechanism 16C (Fakeon UV Pole):** `(H_inf / M_UV)^4 = 9.03e-28` (exact ODE `9.79e-28`), guaranteeing UV stability while giving a no-go for `alpha` enhancement (`[DERIVED]`).
   - **Mechanism 16B (Breakthrough — Critical Phase-Boundary `xi * R * chi^2`):** Near the Core Monograph Ch. 5 (`10.5281/zenodo.24747001`) electroweak metastability boundary `lambda_eff in [1e-6, 1e-4]`, the Einstein-frame potential matches Starobinsky identically (`n_s = 0.96498`, `r = 0.00350`, `A_s = 2.100e-9`) with moderate `xi = 47.3-473.4`, keeping the vacuum unitarity scale `Lambda_U_vac = M_Pl_red / xi = 5.14e15-5.14e16 GeV` strictly `351x-3,508x` above `H_inf = 1.47e13 GeV` — closing the `10^10.73` gap (`[DERIVED]/[POSTULATE]`).

## Reproducibility
```bash
python -I code/verify_p16_primordial_inflation.py
```
Generates `data/results_p16_primordial_inflation.json`, `numbers_p16_primordial_inflation.tex` (54 macros), and `fig_p16_primordial_inflation.png` (300 dpi).
