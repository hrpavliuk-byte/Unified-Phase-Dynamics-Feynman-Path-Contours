# Paper P20 (v4.3.0-B4): Four-Dimensional Foliated Voronoi-Delaunay SU(3) Gauge Dynamics

**Author:** H. Pavliuk (Hryhorii Pavliuk, ORCID: `0009-0000-0899-3463`), Independent Researcher  
**Paper Permanent Concept DOI:** [`10.5281/zenodo.24500936`](https://doi.org/10.5281/zenodo.24500936)  
**Core Monograph Permanent Concept DOI:** [`10.5281/zenodo.24226129`](https://doi.org/10.5281/zenodo.24226129)  
**Repository:** [https://github.com/hrpavliuk-byte/Unified-Phase-Dynamics-Feynman-Path-Contours](https://github.com/hrpavliuk-byte/Unified-Phase-Dynamics-Feynman-Path-Contours)  
**Version:** `4.3.0-B4` (Branch 4 Complete 28-Paper Unified Programme)  
**License:** CC-BY-4.0

## Summary of Verified Results (`v4.3.0-B4`)

- **Foliated $T^3 \times S^1$ Complex:** $N_V = 128$, $N_\tau = 12$, $994$ spatial edges, $1732$ triangles, exact Euler characteristic $\chi(T^3) = 0$, strictly positive discrete Hodge-$\star_2$ weights, $\langle z_{3D}\rangle = 15.531$ (Poisson) / $14.750$ (two-step Lloyd), and $SO(3)$ fourth-moment isotropy $A_4 = 0.5928$ ($-1.20\%$ vs. exact $0.6000$, vs. $1.0000$ on $\mathbb{Z}^3$).
- **Strict OS2 Reflection Positivity:** Exact $SU(3)$ maximal-torus Weyl integration verifies Haar normalization $1.000000000$, strictly positive character coefficients $c_{\mathbf{1}}, c_{\mathbf{3}}, c_{\mathbf{8}}, c_{\mathbf{6}} > 0$ for all $\kappa > 0$, and Hankel reflection positivity $|\lambda_{\min}/\lambda_{\max}| \le 10^{-15}$ (contrasted with legacy $\mathcal{E}_2$ violation $-0.1169$).
- **200,000-Edge 4D $SO(4)$ Isotropy Benchmark:** Eliminates the deterministic $\frac{1}{16}(pa)^2$ hypercubic artifact of $a\mathbb{Z}^4$, achieving $2.9\times$ ($pa=0.2$), $17.9\times$ ($pa=0.5$), $45.6\times$ ($pa=0.8$), and $71.0\times$ ($pa=1.0$) anisotropy suppression down to the physical UV floor $a_{\min} = r_0 = 2\ell_P$.
- **Physical UV Coherence Floor $a_{\min} = r_0 = 2\ell_P$ Closure (`[DERIVED]`):** At $\mu_{\mathrm{UV}} = M_{\mathrm{Pl}}/2 = 6.104\times 10^{18}\,\mathrm{GeV}$, pure $SU(3)_c$ gives $\alpha_s(r_0) = 0.01225$, Wilson coupling $\beta(r_0) = 38.97$, $c_{\mathrm{fund}}(r_0) = 0.9024 > 0$, and $64.1$ finite two-loop Migdal-Kadanoff steps to $\mu_{\mathrm{conf}} = 0.31\,\mathrm{GeV}$ and $F_{\mathrm{vortex}}(1.5\,\mathrm{fm}) = 6.61\times 10^{-6}$ ($\sigma > 0$, $\Delta > 0$).
- **Balaban-Tomboulis Smooth UV-IR Crossover Tied to Voronoi Scaling (`[DERIVED / MODEL]`):** Reproduces 16 published 4D $SU(3)_c$ lattice plaquette benchmarks across $\beta \in [1, 10]$ (RMS `0.0084`), displays a smooth finite specific-heat peak $C_V = 6.02$ at $\beta_c = 5.49$ (zero first-order deconfining jump), matches Necco & Sommer (2002) string tensions across $\beta \in [5.7, 6.92]$ via tadpole-improved two-loop scaling to `4.14%` RMS across the Voronoi $SO(4)$ scaling window, preserves heat-kernel OS2 everywhere ($\min c_{\mathrm{fund}} = 4.54\times 10^{-5} > 0$), and cleanly isolates the pure-mathematics $r_0 \equiv 0$, $a_s \to 0$ continuum limit to a single uniform-in-$a$ crossover lemma across $\beta \in [5.4, 6.2]$.
- **Continuum Scaling, Spectrum, and RG Bridge:** Quantifies Parisi-Lepage volume requirement ($N_V \approx 8{,}765$ for $L=2.5\,\mathrm{fm}$ at $a_s=0.15\,\mathrm{fm}$), multi-state glueball ratios ($M_{2^{++}}/M_{0^{++}} = 1.581$ vs. AT2020 $1.437$, Table 14), and 2-loop $C_F\alpha_s=1$ RG bridge ($1.794$ vs. lattice $1.927$, $-0.87\sigma$).

## Reproduction

```bash
python -I code/verify_p20_voronoi_4d_gauge.py
```

Generates `data/results_p20_voronoi_4d_gauge.json`, `numbers_p20_voronoi_4d_gauge.tex` (44 macros), and `fig_p20_voronoi_4d_gauge.png` (300 dpi).
