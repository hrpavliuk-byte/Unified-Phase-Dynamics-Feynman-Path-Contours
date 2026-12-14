# Regular Black Holes, Closure III-SE Cauchy-Horizon Stability, and Unitary Page Curve from Double Quartic UV Saturation

**Author:** H. Pavliuk (Hryhorii Pavliuk), Independent Researcher ([ORCID 0009-0000-0899-3463](https://orcid.org/0009-0000-0899-3463))  
**Permanent Paper Concept DOI:** [10.5281/zenodo.24312841](https://doi.org/10.5281/zenodo.24312841)  
**Core Monograph Permanent Concept DOI (v2.8.3, 457 pp., 112 Lean 4.36.0 Theorems):** [10.5281/zenodo.24747001](https://doi.org/10.5281/zenodo.24747001)  
**Version:** 5.2.0 (2026-12-14)

## Overview

This package provides the self-contained English manuscript and deterministic verification suite for *Regular Black Holes, Closure III-SE Cauchy-Horizon Stability, and Unitary Page Curve from Double Quartic UV Saturation* (`5.2.0`) within *Unified Phase Dynamics of Feynman Path Contours* (UPD), synchronized with Consolidated Research Treatise `v2.8.3` and Single-Action Emergent Gravity `v2.5.0`. In addition to Closure III-SE / III-Kerr ($\kappa_- \equiv 0$, strict WEC+NEC+DEC everywhere) and unitary Page-curve evaporation, Version `5.2.0` adds fourth-order $f(R)$ closed ($k=+1$) interior collapse and 2D Padé basin maps (`51.0%` GR-consistent UV-core corridor), the exact Deruelle–Sasaki–Sendouda / Senovilla sharp-junction audit, the exact SM one-loop $S^4$ spectral action deriving a parameter-free stable conformal-Higgs vacuum de Sitter core ($r_0^{\mathrm{dyn}} = 0.586\,\ell_P$, $m_{\mathrm{eff}}^2 = +0.0833\,M_{\mathrm{UV}}^2 > 0$), Coleman existence of a globally smooth $C^\infty$ radially inhomogeneous core soliton ($\mathcal{P}_{\mathrm{DL}} \equiv 0$ and $[\partial_n R] \equiv 0$, Sturm–Liouville inner-horizon stabilization $r_- = 4.09\text{--}4.20\,M_{\mathrm{UV}}^{-1} \ll R_{\mathrm{crit}} = 19.20\,M_{\mathrm{UV}}^{-1}$), and direct $\ell = 2$ Regge–Wheeler echo ODE integration matching Boltzmann reflectivity to $3.77\times 10^{-5}$ without an Eckart ansatz.

## Headline Verified Numbers (`5.2.0`)

- **Closure III-SE Constructive Resolution of Cauchy-Horizon Mass Inflation:** At $M/r_0 = 3715.3$ ($t_{\mathrm{out}}=3.0$), exact $C^\infty$ triple-root profile yields $\kappa_- = 2.66 \times 10^{-15} < 10^{-14}$ ($|f(R_-)| = 5.33 \times 10^{-15}$, $|f''(R_-)| = 1.07 \times 10^{-14}$), strict WEC+NEC+DEC everywhere ($s(R) \in [0.0000, 4.0000]$, contrasting Hayward's DEC failure beyond $R > 1.260\,R_*$), $\varepsilon_{\mathrm{vac}}/\varepsilon_0 \ge 0$, uniform curvature $K_{\max}/K(0) = 1.00001$, preserved Schwarzschild exterior ($T_H/T_{\mathrm{Schw}} = 0.99997$, $R_+/(2M) = 0.99453$), and reduction of Poisson--Israel blowup from $2.78 \times 10^{14}\,\varepsilon_0$ at $v=25$ to exponential factor **$1.00$** (Price tail $1.10 \times 10^{-6}\,\varepsilon_0$).
- **Vacuum-Depletion Floor Boundary Scaling at $r_0 = 2\ell_P$:** $\varepsilon_0 = \frac{3}{32\pi}\varepsilon_P = 0.02984\,\varepsilon_P = 1.383 \times 10^{112}\,\mathrm{J\,m}^{-3}$; Closure III-S critical mass $m_{\mathrm{crit}} = 3.03013$ and continuous peak Hawking energy $k_B T_{\max} = 4.872 \times 10^{16}\,\mathrm{GeV}$ (matching GUT/Seesaw scale; $0.14\%$ refinement of coarse-grid $4.865 \times 10^{16}\,\mathrm{GeV}$).
- **Exact Kretschmann ceiling & rational remnant at $\ell_0$:** $K(0) = 24/\ell_c^4$ ($55296\,\ell_P^{-4}$ at $\ell_0$, $1.50\,\ell_P^{-4}$ at $r_0=2\ell_P$); $M_{\mathrm{crit}}(\ell_0) = \frac{3}{16} M_P = 0.1875\,M_P = 4.081 \times 10^{-9}\,\mathrm{kg}$ at $r_{\mathrm{ext}} = 0.25\,\ell_P$.
- **Unitary Page curve:** Ideal turnover $t_{\mathrm{Page}}/t_{\mathrm{evap}} = 0.64645$ ($\beta=1$), Page 2013 greybody turnover $0.53810$ ($\beta = 1.4847$), and RK45 micro-BH stall toward $M = 2.599\,M_P$.

## Machine-Checked Formal Verification (Lean 4.36.0)

The bundled `Formal_Lean4_Verification/` directory contains the standalone, portable **Lean 4.36.0** verification suite synchronized with Monograph `v2.8.3` (`10.5281/zenodo.24747001`): **112 audited theorems** (`77` symbolic proofs + `35` ledger theorems verifying **767 exact rational/integer assertions** across `38` live JSON benchmarks, **0 `sorry`**, **0 custom axioms**).

## Reproduction

```bash
python -I code/verify_regular_black_holes.py
lean Formal_Lean4_Verification/UPD_Monograph_Formal_Proofs.lean
lean Formal_Lean4_Verification/UPD_Monograph_All_Calculations_Ledger.lean
```

Reproduces all numerical benchmarks, tables, and `fig_regular_black_holes.png` (300 dpi). Cryptographic hashes are stored in `MANIFEST_SHA256.txt`.
