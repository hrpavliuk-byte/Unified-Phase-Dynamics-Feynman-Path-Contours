# Primordial Inflation from Conformal Phase Curvature: Spectral Observables (n_s, r), One-Loop Scale Audit, and Critical Phase-Boundary Closure

- **Author:** H. Pavliuk (Hryhorii Pavliuk), ORCID `0009-0000-0899-3463`
- **Paper Concept DOI:** [10.5281/zenodo.24338709](https://doi.org/10.5281/zenodo.24338709)
- **Core Monograph Concept DOI (v2.8.3, 457 pp., 112 Lean 4.36.0 Theorems):** [10.5281/zenodo.24747001](https://doi.org/10.5281/zenodo.24747001)
- **Version:** `5.2.0` (2026-12-14, Unified Phase Dynamics of Feynman Path Contours)
- **License:** CC-BY-4.0

## Summary of Key Computed Results (`5.2.0`)
0. **Version 5.2.0 Closures (`[LEAN 4 CHECKED]`):** Zero-bare-gravity UV shielding ($A_1 < 192$, Lean 4 Thm. 7.6) + BK18 sharpens Mechanism 16B via exact Einstein-frame ODEs to `0.0163 < xi_BS^Higgs < 7.96` (`lambda_eff < 2.89e-8`, `r >= 0.00372`, `Lambda_U_vac/H >= 20,654x`) and `xi_BS^chi < 31.67`; 63-point 2D `(N_tot, w_N)` Mukhanov–Sasaki + CAMB scan of pre-inflationary $SO(10)\to\mathrm{SM}$ sets profile `N_tot >= 61.69`, sufficient `N_tot >= 64.03`, candid `Delta AIC = +5.16 > 0`, acoustic-peak shift `<= 1.04e-5`, and LiteBIRD `3.55 sigma` (realistic) / `7.89 sigma` (idealized); and the self-consistent reheating bridge from single-$\tau_q$ Type-I leptogenesis (`M_1 = 3.45e11 GeV`) locks `N_* = 55.57`, `n_s = 0.9653` (`+0.10 sigma` Planck 2018), `r = 0.0035` at `w_reh = 1/3` (`52.61` thermal / `49.66` non-thermal at `w_reh = 0`).
1. **Exact Einstein-Frame Klein-Gordon + Friedmann ODE (`[DERIVED]`):** Across `N_* = 55-60` e-folds before exact inflation termination (`epsilon_H = 1` at `phi_end = 0.615 M_Pl_red`), conformal phase curvature predicts `n_s = 0.96444-0.96736`, `r = 0.00364-0.00308`, and `alpha_s = -6.36e-4` to `-5.36e-4`, agreeing within `<1 sigma` with Planck 2018 (`-0.11 sigma` at `N_* = 55`) and sitting `9.9x` below BICEP/Keck BK18 (`r < 0.036`), while transparently noting `-2.90 sigma` (`N_* = 55`) to `-2.04 sigma` (`N_* = 60`) tension with ACT DR6 2025.
2. **One-Loop Trace-Anomaly Audit (`[DERIVED]` / `[OPEN]` for pure `R^2`):** Matching Planck `A_s = 2.100e-9` requires `M_req = 3.03e13 GeV` and dimensionless `alpha_req = (M_Pl_red / M_req)^2 = 6.45e9`, whereas the 1-loop Standard Model trace anomaly gives `alpha_1L = 0.1195` (`A_s = 113.4`, shortfall `5.40e10x` / `10^10.73`).
3. **Three-Mechanism Boundary-State Audit (`5.0.0`):**
   - **Mechanism 16A (Horizon Entropy & Dvali Species):** Dynamic `N_edge(H) ~ 1/R` fails algebraically (`alpha(R)*R^2 -> R`, `[DERIVED]` no-go); a frozen boundary tower requires `N_sp = 5.63e10` at the Dvali species scale `Lambda_sp = 1.03e13 GeV` (`0.70 H_inf`, `[POSTULATE]/[OPEN]`).
   - **Mechanism 16C (Fakeon UV Pole):** `(H_inf / M_UV)^4 = 9.03e-28` (exact ODE `9.79e-28`), guaranteeing UV stability while giving a no-go for `alpha` enhancement (`[DERIVED]`).
   - **Mechanism 16B (Breakthrough — Critical Phase-Boundary `xi * R * chi^2`):** Near the Core Monograph Ch. 5 (`10.5281/zenodo.24747001`) electroweak metastability boundary `lambda_eff in [1e-6, 1e-4]`, the Einstein-frame potential matches Starobinsky identically (`n_s = 0.96498`, `r = 0.00350`, `A_s = 2.100e-9`) with moderate `xi = 47.3-473.4`, keeping the vacuum unitarity scale `Lambda_U_vac = M_Pl_red / xi = 5.14e15-5.14e16 GeV` strictly `351x-3,508x` above `H_inf = 1.47e13 GeV` — closing the `10^10.73` gap (`[DERIVED]/[POSTULATE]`).

## Machine-Checked Formal Verification (Lean 4.36.0)

The bundled `Formal_Lean4_Verification/` directory contains the standalone, portable **Lean 4.36.0** verification suite synchronized with Monograph `v2.8.3` (`10.5281/zenodo.24747001`): **112 audited theorems** (`77` symbolic proofs + `35` ledger theorems verifying **767 exact rational/integer assertions** across `38` live JSON benchmarks, **0 `sorry`**, **0 custom axioms**).

## Reproducibility
```bash
python -I code/verify_primordial_inflation.py
lean Formal_Lean4_Verification/UPD_Monograph_Formal_Proofs.lean
lean Formal_Lean4_Verification/UPD_Monograph_All_Calculations_Ledger.lean
```
Reproduces all numerical benchmarks, tables, and `fig_primordial_inflation.png` (300 dpi).

Cryptographic checksums for all package files are recorded in `MANIFEST_SHA256.txt`.
