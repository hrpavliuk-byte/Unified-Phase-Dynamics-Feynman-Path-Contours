# Dual-Certified Convex Bootstrap and Uniform Strong-Coupling Spectral Gap Bounds for Four-Dimensional $SU(3)$ Yang–Mills Theory on Foliated Voronoi–Delaunay Complexes

[![Permanent Concept DOI](https://img.shields.io/badge/Zenodo%20Concept%20DOI-10.5281%2Fzenodo.25141157-blue)](https://doi.org/10.5281/zenodo.25141157)
[![ORCID](https://img.shields.io/badge/ORCID-0009--0000--0899--3463-green)](https://orcid.org/0009-0000-0899-3463)
[![License: CC BY 4.0](https://img.shields.io/badge/License-CC%20BY%204.0-lightgrey.svg)](https://creativecommons.org/licenses/by/4.0/)

**Author:** H. Pavliuk ([ORCID: 0009-0000-0899-3463](https://orcid.org/0009-0000-0899-3463)), Independent Researcher  
**Permanent Zenodo Concept DOI:** [10.5281/zenodo.25141157](https://doi.org/10.5281/zenodo.25141157) (`v1.0.0`, always resolves to the latest version)  
**Verification Standard:** **0% Monte Carlo · 0 free parameters · 0 random-matrix sampling** (all single-link kernels proved analytically via pencil-and-paper $SU(3)$ Weingarten–Jensen Lemmas A1–A4; every conic SDP/SOCP bound independently certified via **30-digit `mpmath.iv` interval-arithmetic conic dual verification** with interval Cholesky factorization on every dual PSD cone, 100% `IV_OK = True`, max dual–primal gap $\le 2.9\times 10^{-6}$).

**Companion Permanent Concept DOIs:**
- 4D Foliated Voronoi–Delaunay Gauge Spectrum: [10.5281/zenodo.24500936](https://doi.org/10.5281/zenodo.24500936)
- Constructive Loop-Space Measure & 4D $SU(3)$ Mass Gap on $\mathbb{R}^4$: [10.5281/zenodo.24315867](https://doi.org/10.5281/zenodo.24315867)
- Single-Action Emergent Gravity: [10.5281/zenodo.24799502](https://doi.org/10.5281/zenodo.24799502)
- Consolidated Monograph (*Unified Phase Dynamics of Feynman Path Contours*): [10.5281/zenodo.24747001](https://doi.org/10.5281/zenodo.24747001)

---

## Key Zero-Sampling, Dual-IV Certified Results (Head-to-Head vs. Hypercubic $\mathbb{Z}^4$)

Every bound is dual-labeled in $(\beta = 6/g_0^2,\; \alpha_0 = \frac{3}{2\pi\beta})$ at unit spatial density $n_0 = 1$ and exact continuum speed of light $c_{\mathrm{eff}} \equiv 1$ ($S_{\mathrm{mag}}/V = S_{\mathrm{el}}/V = I_3$ to $2.2\times 10^{-16}$):

| Certified Observable / Theorem | Hypercubic $\mathbb{Z}^4/\mathbb{Z}^3$ (ref.) | 4D Foliated BCC Voronoi–Delaunay ($\epsilon = 0$) | Uniform Random Ensemble $\mathcal{E}_{\mathrm{BCC}}(\epsilon)$ |
|---|---|---|---|
| **Simplicial Plaquette Hessian** | $-\frac{2}{3} I_{32}$ (square, $L=4$) | **$-\frac{1}{2} I_{24}$** (triangle, $L=3$: **25% sharper!**) | Exact for all realizations |
| **4D Euclidean Bakry–Émery LSI** | $\beta < 0.2250$ | **$\beta < 0.27818$ ($\xi=1$, +23.6%) / $\mathbf{0.33403}$ ($\xi_*$, +48.5%!)** | Above $0.225$ uniformly through $\epsilon = 0.02$ ($0.2611$ at $\xi_*$) |
| **3D Witten–Dirichlet $\hat{H}_{W,\mathrm{VD}}$ Curvature** | $\beta < 1.5000$ ($\hat{H}_{W,\mathbb{Z}^3}$) | **$\beta < \sqrt{20/3} \approx 2.58199$ (+72.1%!)** | Above $1.500$ uniformly through $\epsilon = 0.04$ ($1.5664$) |
| **All-$\beta$ Contraction Ceiling $K_{\max}$** | $K = 6.000$ | **$K_1 = 5.7071$, $K_2 = 3.4898$** ($\xi_*$: $4.899, 2.858$) | Uniform $K_{1,\max}(\epsilon), K_{2,\max}(\epsilon)$ |
| **1-Link Infinite-Volume Gap ($t\to\infty$, zero sampling)** | $\beta \le 0.3000$ | **$\beta \le 0.3961$ ($\xi=1$, +32.0%) / $\mathbf{0.4782}$ ($\xi_*$, +59.4%!)** | Above $0.300$ uniformly through $\epsilon = 0.04$ ($\xi_*$) |
| **Spatial-Star Infinite-Volume Gap ($t\to\infty$, zero sampling)** | $\beta \le 0.5800$ (gap $0.106$ at $0.58$) | **$\beta \le 0.4911$ ($\xi=1$) / $\mathbf{0.5868}$ ($\xi_*$: gap $\mathbf{0.8813}$ at $0.58$!)** | Uniform $\beta_{\max}^{\mathrm{Star}}(\epsilon)$ for $\epsilon \in [0, 0.08]$ |
| **Pure Area-Law Spatial Creutz Band (Dual-IV)** | $\beta \le 0.4579$ ($\mathcal{R}_4$, 3rd moment) | **$\beta \le 0.507$ (1st-moment Lemma A4 + Dual-IV!)** | $\chi_{\mathrm{VD}}^{\mathrm{spatial}}(0.20) \ge +2.0687$ |
| **Zero-VEV Spin-2 ($2^{++}$) Quadrupole (Dual-IV)** | Not certified | **$a m_{\mathrm{eff}}^{(2^{++})}(0\to 2) \ge 2.127$ ($\beta=0.20$), $>0$ to $\beta=0.60$** | 100% `IV_OK=True` |
| **Scaling-Window Short-Time Macro-Rhombus (Dual-IV)** | 39/39 (FP64) | **39/39 to $\beta=10.00$ (100% Dual-IV, Lemma A3)** | **5/5 random ensembles $\epsilon \in [0, 0.08]$ to $\beta=10.00$!** |
| **4D Metric Anisotropy Stability ($V_4=1, G_{\mathrm{bare}}=0$)** | Rigid (not variable) | **Unique convex min $\xi_{\min} \in [0.32, 0.49]$ ($\partial^2\Gamma/\partial\xi^2 \in [+18.7, +240.6]$)** | Smoothly deformable DEC weights |
| **Curved-DEC Emergent Gravity Sign Flip ($G_{\mathrm{bare}}=0$)** | Rigid (no Regge $R$) | **Pure $SU(3)$: $-5.29$ (anti-screening) $\to$ Full SM $+0.038 > 0$, SM+$3\nu_R$ $+0.521 > 0$!** | Exact DEC Kähler–Dirac ($+0.322$) + YM ($-0.661$) |
| **Curved 4D 600-Cell $\{3,3,5\}\times S^1_\tau$ ($S^3\times S^1$, $R_{3\mathrm{D}}=+1.84$)** | Rigid (flat $\mathbb{Z}^4$ only) | **$\beta_{\mathrm{BE}}^{4\mathrm{D}}(\xi_*)=0.44938$ (+99.7% vs $\mathbb{Z}^4$!), $\beta_{\max}^{1\mathrm{L}}(\xi_*)=0.5664$, 8/8 Dual-IV (`gap` $\le 1.4\times 10^{-10}$)** | Exact `Betti=[1,0,0,1]`, 240/240 edge-disjoint tris |

### Scope Calibration
- **True infinite-volume ($t\to\infty$) spectral gaps** are proved strictly at strong coupling (up to $\beta = 0.5868$ at parameter-free Hodge equipartition $\xi_* = \sqrt{w_{\tau,1}/w_\triangle}$ with $c_{\mathrm{eff}} \equiv 1$, and uniformly across $\mathcal{E}_{\mathrm{BCC}}(\epsilon)$).
- **Short-time effective masses $a m_{\mathrm{eff}}(0\to 2) > 0$** strictly certify local correlator decay $C(2) < C(0)$ and do not imply an asymptotic $t\to\infty$ mass gap (cf. the massless Coulomb phase of 4D $U(1)$).
- **Witten–Dirichlet $\hat{H}_{W,\mathrm{VD}}$ vs. Kogut–Susskind $\hat{H}_{\mathrm{KS,VD}}$:** $\hat{H}_{W,\mathrm{VD}} = \hat{H}_{\mathrm{KS,VD}} + \frac{1}{4}|\nabla_w W|^2 + \mathrm{const}$ differs from literal $\hat{H}_{\mathrm{KS,VD}}$ by its nonnegative gradient-squared potential; literal $\hat{H}_{\mathrm{KS,VD}}$ is bounded separately by exact 276-irrep ground-state brackets (Theorem 3.2).
- **Open continuum step:** No Migdal–Kadanoff approximations are used; closing the exact reflection-positive RG crossover into $\mathcal{D}_{\mathrm{DS}}^{\mathrm{VD}}$ remains open for the local lattice DEC action.

---

## Independent Verification

```bash
python code/verify_all_vd_certificates.py
python code/verify_zenodo_concept_dois.py
```

## Directory Structure

- `manuscript/`: Journal-grade LaTeX (`.tex`), print-ready HTML (`.html`), and compiled PDF (`.pdf`).
- `figures/`: All 6 dual-$(\beta, \alpha_0)$ and curved-DEC figures in both vector `.pdf` and 300-DPI `.png`.
- `data/`: Certified JSON datasets (`vd_geometry_and_ensembles.json`, `vd_analytical_gaps.json`, `vd_convex_bootstrap_sdp.json`, `vd_mc_sanity_audit.json`, `vd_emergent_metric_response.json`).
- `code/`: Complete self-contained Python calculation engines, `mpmath.iv` dual-certificate Clarabel SDP/SOCP solvers, figure/manuscript builders, independent $3^3 \times 4$ MC sanity check, and zero-trust verifiers.
