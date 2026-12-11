# Machine-Verifiable Non-Perturbative Convex Bootstrap and Infinite-Volume Spectral Gap Certification for Four-Dimensional $SU(3)$ Lattice Yang–Mills Theory

**Author:** H. Pavliuk (Hryhorii Pavliuk), Independent Researcher  
**ORCID:** [0009-0000-0899-3463](https://orcid.org/0009-0000-0899-3463)  
**Permanent Zenodo Concept DOI:** [10.5281/zenodo.25107529](https://doi.org/10.5281/zenodo.25107529) (CC-BY-4.0; always resolves to latest version)  
**Methodology:** Strictly **0% Monte Carlo**, **0 free parameters**, deterministic IEEE-754 double-precision (FP64) SDP/SOCP + constructive QFT certification on $\mathbb{Z}^4$ and $\mathbb{Z}^3$.  
**Dual Coupling Convention:** $\beta = \frac{6}{g_0^2} = \frac{3}{2\pi\alpha_0}$, $\quad \alpha_0 = \frac{g_0^2}{4\pi} = \frac{3}{2\pi\beta} \approx \frac{0.477465}{\beta}$.

---

## Overview of Certified Results ($\beta \in [0.20, 10.00]$, $\alpha_0 \in [0.0477, 2.387]$, and Analytic All-$\beta \in (0, \infty)$)

This repository archives the complete manuscript (with self-contained proofs of all theorems, lemmas, and propositions in Sections 2–8), 7 deterministic dual-axis publication figures (300-DPI PNG + vector PDF), all 9 certified JSON datasets, SHA-256 digests, and an independent zero-trust verification suite for four-dimensional pure $SU(3)$ Yang–Mills theory.

| Certified Frontier / Theorem | Coupling Domain $(\beta,\; \alpha_0)$ | Certified Result (0% MC, 0 Free Parameters) |
| :--- | :---: | :--- |
| **$\mathcal{R}_4$ Pure Area-Law Creutz Band** (Thm. 6.1 + Thms. 5.1–5.2) | $\beta \in [0.20, 0.45]$ ($\alpha_0 \in [1.061, 2.387]$) | **6 strictly positive points** $\chi(2,2)_{\mathrm{LB}} > 0$; **`+1.5641`** at $\beta = 0.20$ ($126.7\times$ $\mathbb{E}[R_e^6]$ compression; exact crossing $\beta_{\mathrm{Creutz}} \approx 0.4579$) |
| **Scaling-Window Macro-Plaquettes & Zero-VEV $C=-1$** (Thm. 6.2) | All **39 couplings** $\beta \in [0.20, 10.00]$ ($\alpha_0 \in [0.0477, 2.387]$) | Strictly positive $a m_{\mathrm{eff}}(0\to 2) > 0$ at every coupling (`min_eig >= -8.91e-08`); at $\beta = 6.00$ ($\alpha_0 = 0.0796$): $\|Z_{7\times 7}\| \ge \mathbf{0.463}$, zero-VEV $C=-1$ $Y_{9\times 9} \ge \mathbf{0.270}$ |
| **Closed-Form Computer-Free All-$\beta$ Certificate** (Thm. 6.3) | **ALL $\beta \in (0, \infty)$** (verified to $\beta = 10^6$, $\alpha_0 = 4.77\times 10^{-7}$) | 5-line Lie-algebraic proof $\|M(H)\|_{\mathrm{op}} \le s_*(\beta) = e^{-\operatorname{arcsinh}(1/(3\beta))} < 1$, $\mathbb{E}[\|\nabla_e S_W\|^2] = 8\beta P(\beta) \le 8\beta s_*(\beta)$, strictly $>0$ connected $\|Z_{L\times L}\|$ & $C=-1$ $Y_{L\times L}$ |
| **First 0%-MC Zero-VEV Spin-2 ($2^{++}$) & $1^{+-}$ Glueballs** (Thm. 6.4) | $\beta \in [0.20, 1.50]$ ($\alpha_0 \in [0.318, 2.387]$) | $2^{++}$ ($X_{12}-X_{23}$) strictly $>0$ up to **$\beta = 1.50$** (`0.6008`, `min_eig = -1.1e-11`); $1^{+-}$ ($Y_{12}$) up to **$\beta = 0.75$** (`0.3575`) |
| **True Infinite-Volume ($t\to\infty$) Spectral Gap $V_\star$** (Thm. 7.1) | $\beta \in (0, 0.58]$ ($\alpha_0 \ge 0.823$) | 4-tier Dobrushin–Shlosman ladder (`0.30 -> 0.37 -> 0.48 -> 0.58`); $a\Delta_{\mathrm{TRUE}}(0.58) \ge \mathbf{0.1056} > 0$, $a\Delta_{\mathrm{TRUE}}(0.50) \ge \mathbf{1.5847}$ |
| **RG-Stable Ball $\mathcal{D}_{\mathrm{DS}}$ & 4 Improved Actions** (Thm. 7.2) | Wilson $\beta \le 0.58$; Symanzik, Iwasaki, DBW2, Lüscher–Weisz | Explicit non-local polymer radius $\varepsilon_{\mathrm{RG}}^{\max}(0.50) = 0.02395$; all 4 improved lattice-QCD actions certified strictly inside $\mathcal{D}_{\mathrm{DS}}$ ($a\Delta_{\mathrm{TRUE}} \ge 1.76\text{--}3.16$, $\varepsilon_{\mathrm{RG}}^{\max} \in [0.17, 0.61]$) |
| **Conditional Continuum RG-Bridge** (Thm. 7.3) | $\beta_0 \in \{4, 6, 8, 10\} \to \mathcal{D}_{\mathrm{DS}}$ | Exact 276-irrep $SU(3)$ Weyl-torus MK/Tomboulis benchmark enters $\mathcal{D}_{\mathrm{DS}}$ at $n = 6, 9, 13, 16$ |
| **Non-Balaban $(3+1)$D Kogut–Susskind** (Thms. 8.1–8.2) | $\hat{H}_W$ gap: $\beta \in (0, 1.50)$ ($\alpha_0 > 0.318$); Brackets: $\beta \in [0.10, 10.0]$ | Exact Bakry–Émery curvature gap $a\Delta(\hat{H}_W) \ge \rho_{\mathrm{LSI}}(\hat{H}_W) \ge \frac{9}{4\beta}-\beta > 0$ + exact $\mathbb{Z}^3$ 4-packing perfect-tiling energy/plaquette brackets ($e_0^{\mathrm{LB}}(\infty) = 4$) |
| **Non-Balaban Checkerboard Decimation $E_{x,\mathrm{even}}$** (Thm. 8.3) | $\beta \in (0, 0.35]$ ($\alpha_0 \ge 1.364$) | Exact zero-approximation integration annihilates **100%** of $x$-plaquettes on $\mathbb{Z}^4$; $2.4\times$ higher gap (`1.5282`) and $10\times$ wider RG ball (`0.1526`) at $\beta = 0.30$ |

---

### Certified Nine-Point $\mathcal{R}_4$ Pure Area-Law Creutz Band (Dual $\beta,\; \alpha_0$)

| $\beta$ | $\alpha_0 = \frac{3}{2\pi\beta}$ | $P_{\max}$ | $W_{1\times 2}^{\min}$ | $W_{2\times 2}^{\max}$ | $R_6^{\mathrm{ub}}$ | $\chi(2,2)_{\mathrm{LB}}$ | $\chi_{\mathrm{SC}}(\beta)$ | $\min\lambda(X)$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `0.20` | `2.387` | `0.01131` | `1.2749e-04` | `3.0075e-07` | `368.2` | **`+1.5641`** | `4.4833` | `-2.90e-08` |
| `0.30` | `1.592` | `0.01712` | `2.9170e-04` | `1.8081e-06` | `396.7` | **`+1.0112`** | `4.0697` | `-5.54e-09` |
| `0.35` | `1.364` | `0.02008` | `3.9908e-04` | `3.5853e-06` | `414.7` | **`+0.7938`** | `3.9114` | `-1.29e-06` |
| `0.40` | `1.194` | `0.02310` | `5.2107e-04` | `7.1425e-06` | `435.4` | **`+0.4983`** | `3.7739` | `-1.99e-07` |
| `0.44` | `1.085` | `0.02555` | `6.3155e-04` | `1.4255e-05` | `454.2` | **`+0.0910`** | `3.6754` | `-5.09e-10` |
| `0.45` | `1.061` | `0.02617` | `6.6074e-04` | `1.6024e-05` | `459.3` | **`+0.0404`** | `3.6521` | `-6.14e-10` |
| `0.46` | `1.038` | `0.02679` | `6.9059e-04` | `1.7989e-05` | `464.5` | `-0.0106` | `3.6294` | `-5.37e-10` |
| `0.50` | `0.9549` | `0.02931` | `8.1636e-04` | `2.7992e-05` | `486.7` | `-0.2100` | `3.5427` | `-1.22e-09` |
| `0.75` | `0.6366` | `0.04623` | `1.8832e-03` | `2.6450e-04` | `690.2` | `-1.3929` | `3.1174` | `-5.98e-11` |

---

## Honest Scope Calibration

- **Unconditionally Certified (0% MC, 0 Free Parameters):** Two-sided plaquette brackets $[P_{\min}, P_{\max}]$, macroscopic Wilson-loop decay $\sigma_{L_1\times L_2}^{\mathrm{LB}} > 0$ to $\beta = 10.00$, perimeter-free pure area-law Creutz ratios $\chi(2,2)_{\mathrm{LB}} > 0$ on $\beta \in [0.20, 0.45]$, finite-time ($t = 0\to 2$) connected $|Z_{L\times L}|$ and zero-VEV $C=-1$ effective masses across all 39 couplings to $\beta = 10.00$ and analytically for **all $\beta \in (0, \infty)$**, zero-VEV $2^{++}$ glueball effective masses up to $\beta = 1.50$, the **true infinite-volume ($t\to\infty$) transfer-matrix spectral gap** $a\Delta_{\mathrm{TRUE}}(\beta) > 0$ up to $\beta = 0.58$ plus an open RG-stable ball $\mathcal{D}_{\mathrm{DS}}$ containing four improved lattice-QCD actions, $(3+1)$D Kogut–Susskind Bakry–Émery curvature gap on $\hat{H}_W$ up to $\beta = 1.50$ plus exact $\mathbb{Z}^3$ 4-packing brackets to $\beta = 10.00$, and exact checkerboard sublattice decimation on $\mathbb{Z}^4$.
- **Single Remaining Open Continuum Step (Section 10):** Proving unconditionally that a reflection-positive exact RG flow carries the local cubic Wilson lattice action across the non-perturbative bulk crossover $\beta \in (0.58, 5.7)$ into our certified RG-stable ball $\mathcal{D}_{\mathrm{DS}}$.

---

## Repository Structure

```text
├── manuscript/
│   ├── Certified_4D_SU3_Convex_Bootstrap.pdf    # Complete print-ready manuscript (PDF)
│   ├── Certified_4D_SU3_Convex_Bootstrap.tex    # Complete arXiv / PRD / JHEP / CMP LaTeX source
│   └── Certified_4D_SU3_Convex_Bootstrap.html   # Archival HTML edition
├── figures/                                     # 7 dual-axis 300-DPI PNG + vector PDF figures
├── data/                                        # All 9 certified JSON datasets + SHA256SUMS.txt
├── code/
│   ├── verify_all_certificates.py               # Standalone zero-trust verifier (audits all 9 datasets)
│   ├── generate_figures.py                      # Deterministic 7-figure dual-axis builder
│   ├── build_manuscript.py                      # Programmatic LaTeX + HTML + PDF builder
│   ├── manuscript_tex_en.py                     # Complete LaTeX source module
│   ├── manuscript_html_en.py                    # Print-grade HTML/PDF module
│   ├── bootstrap_psi_4d_su3_level10b.py         # 39-coupling R_2 normalized SDP/SOCP runner
│   ├── bootstrap_psi_4d_su3_level11a.py         # Scaling-window macro-plaquette & C=-1 micro-SDP
│   ├── bootstrap_psi_4d_su3_level11b.py         # Multi-step OS2 Hankel + 2++/1+- glueball SDP
│   ├── level11c_r6_thm104_106_creutz.py         # Third-moment E[R_e^6] R_4 Creutz band solver
│   ├── level12a_all_beta_theorem.py             # Closed-form all-beta in (0, inf) verifier
│   ├── level12b_rg_dobrushin_ball.py            # 13-link spatial star V_* & RG ball D_DS
│   ├── level12c_mk_tomboulis_bridge.py          # Conditional RG bridge & 276-irrep MK/Tomboulis
│   ├── level13a_hamiltonian_ks_bakry_emery.py   # (3+1)D Kogut-Susskind Bakry-Emery & 4-packing
│   └── level13b_exact_checkerboard_decimation.py# Exact zero-approximation checkerboard decimation
├── CITATION.cff
├── zenodo_metadata.json
└── LICENSE
```

## Independent Verification

```bash
python code/verify_all_certificates.py
python code/generate_figures.py
python code/build_manuscript.py
```

## Companion Works (Permanent Zenodo Concept DOIs)

- **Consolidated Monograph:** [10.5281/zenodo.24747001](https://doi.org/10.5281/zenodo.24747001)
- **Constructive Loop-Space Measure & 4D $SU(3)$ Mass Gap on $\mathbb{R}^4$:** [10.5281/zenodo.24315867](https://doi.org/10.5281/zenodo.24315867)
- **4D $SU(3)$ Gauge Spectrum on Voronoi–Delaunay Complexes:** [10.5281/zenodo.24500936](https://doi.org/10.5281/zenodo.24500936)
