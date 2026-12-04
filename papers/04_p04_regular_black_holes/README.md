# Regular Black Holes, Closure III-SE Cauchy-Horizon Stability, and Unitary Page Curve from Double Quartic UV Saturation

**Author:** H. Pavliuk (Hryhorii Pavliuk), Independent Researcher ([ORCID 0009-0000-0899-3463](https://orcid.org/0009-0000-0899-3463))  
**Permanent Paper Concept DOI:** [10.5281/zenodo.24312841](https://doi.org/10.5281/zenodo.24312841)  
**Core Monograph (Second Edition) Permanent Concept DOI:** [10.5281/zenodo.24747001](https://doi.org/10.5281/zenodo.24747001)
**Version:** 5.0.0 (2026-12-03)

## Overview

This package provides the self-contained English manuscript and isolated-mode verification engine for *Regular Black Holes, Closure III-SE Cauchy-Horizon Stability, and Unitary Page Curve from Double Quartic UV Saturation* (`5.0.0`) within *Unified Phase Dynamics of Feynman Path Contours* (UPD). In addition to synchronizing Hayward-class nonsingular black holes and unitary Page-curve evaporation with the double quartic Lee--Wick / Anselmi fakeon UV scale $\ell_0 = \sqrt{s_{\min}} = \ell_P / \sqrt{48} = 2.333 \times 10^{-36}\,\mathrm{m}$ and $r_0 = 2\ell_P$, this edition integrates the constructive **Closure III-SE** $C^\infty$ triple-root inner-horizon family ($\kappa_- \equiv 0$, exact WEC+NEC+DEC everywhere) eliminating Poisson--Israel exponential Cauchy-horizon mass inflation at the metric level, together with the vacuum-depletion floor boundary scaling at $r_0 = 2\ell_P$.

## Headline Verified Numbers (`5.0.0`)

- **Closure III-SE Constructive Resolution of Cauchy-Horizon Mass Inflation (`[DERIVED]`):** At $M/r_0 = 3715.3$ ($t_{\mathrm{out}}=3.0$), exact $C^\infty$ triple-root profile yields $\kappa_- = 2.66 \times 10^{-15} < 10^{-14}$ ($|f(R_-)| = 5.33 \times 10^{-15}$, $|f''(R_-)| = 1.07 \times 10^{-14}$), strict WEC+NEC+DEC everywhere ($s(R) \in [0.0000, 4.0000]$, contrasting Hayward's DEC failure beyond $R > 1.260\,R_*$), $\varepsilon_{\mathrm{vac}}/\varepsilon_0 \ge 0$, uniform curvature $K_{\max}/K(0) = 1.00001$, preserved Schwarzschild exterior ($T_H/T_{\mathrm{Schw}} = 0.99997$, $R_+/(2M) = 0.99453$), and reduction of Poisson--Israel blowup from $2.78 \times 10^{14}\,\varepsilon_0$ at $v=25$ to exponential factor **$1.00$** (Price tail $1.10 \times 10^{-6}\,\varepsilon_0$).
- **Vacuum-Depletion Floor Boundary Scaling at $r_0 = 2\ell_P$ (`[DERIVED]`):** $\varepsilon_0 = \frac{3}{32\pi}\varepsilon_P = 0.02984\,\varepsilon_P = 1.383 \times 10^{112}\,\mathrm{J\,m}^{-3}$; Closure III-S critical mass $m_{\mathrm{crit}} = 3.03013$ and continuous peak Hawking energy $k_B T_{\max} = 4.872 \times 10^{16}\,\mathrm{GeV}$ (matching GUT/Seesaw scale; $0.14\%$ refinement of coarse-grid $4.865 \times 10^{16}\,\mathrm{GeV}$).
- **Exact Kretschmann ceiling & rational remnant at $\ell_0$:** $K(0) = 24/\ell_c^4$ ($55296\,\ell_P^{-4}$ at $\ell_0$, $1.50\,\ell_P^{-4}$ at $r_0=2\ell_P$); $M_{\mathrm{crit}}(\ell_0) = \frac{3}{16} M_P = 0.1875\,M_P = 4.081 \times 10^{-9}\,\mathrm{kg}$ at $r_{\mathrm{ext}} = 0.25\,\ell_P$.
- **Unitary Page curve:** Ideal turnover $t_{\mathrm{Page}}/t_{\mathrm{evap}} = 0.64645$ ($\beta=1$), Page 2013 greybody turnover $0.53810$ ($\beta = 1.4847$), and RK45 micro-BH stall toward $M = 2.599\,M_P$.

## Reproduction

```bash
python -I code/verify_regular_black_holes.py
```

Reproduces all numerical benchmarks, tables, and `fig_regular_black_holes.png` (300 dpi). Cryptographic hashes are stored in `MANIFEST_SHA256.txt`.

Cryptographic checksums for all package files are recorded in `MANIFEST_SHA256.txt`.
