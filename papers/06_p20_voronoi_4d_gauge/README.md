# Four-Dimensional Foliated Voronoi-Delaunay SU(3) Gauge Dynamics

**Author:** H. Pavliuk (Hryhorii Pavliuk, ORCID: `0009-0000-0899-3463`), Independent Researcher  
**Paper Permanent Concept DOI:** [`10.5281/zenodo.24500936`](https://doi.org/10.5281/zenodo.24500936)  
**Core Research Treatise (v2.4.0, 402 pp., 11 chapters) Permanent Concept DOI:** [`10.5281/zenodo.24747001`](https://doi.org/10.5281/zenodo.24747001)  
**Repository:** [https://github.com/hrpavliuk-byte/Unified-Phase-Dynamics-Feynman-Path-Contours](https://github.com/hrpavliuk-byte/Unified-Phase-Dynamics-Feynman-Path-Contours)  
**Version:** 5.1.0 (2026-12-09)  
**License:** CC-BY-4.0

## Summary of Verified Results (`v5.1.0`)

- **Foliated $T^3 \times S^1$ Complex:** $N_V = 128$, $N_\tau = 12$, $994$ spatial edges, $1732$ triangles, exact Euler characteristic $\chi(T^3) = 0$, strictly positive discrete Hodge-$\star_2$ weights, $\langle z_{3D}\rangle = 15.531$ (Poisson) / $14.750$ (two-step Lloyd), and $SO(3)$ fourth-moment isotropy $A_4 = 0.5928$ ($-1.20\%$ vs. exact $0.6000$, vs. $1.0000$ on $\mathbb{Z}^3$).
- **Strict OS2 Reflection Positivity:** Exact $SU(3)$ maximal-torus Weyl integration verifies Haar normalization $1.000000000$, strictly positive character coefficients $c_{\mathbf{1}}, c_{\mathbf{3}}, c_{\mathbf{8}}, c_{\mathbf{6}} > 0$ for all $\kappa > 0$, and Hankel reflection positivity $|\lambda_{\min}/\lambda_{\max}| \le 10^{-15}$ (contrasted with legacy $\mathcal{E}_2$ violation $-0.1169$) for every finite spacing $a > 0$.
- **200,000-Edge 4D $SO(4)$ Isotropy Benchmark:** Eliminates the deterministic $\frac{1}{16}(pa)^2$ hypercubic artifact of $a\mathbb{Z}^4$, achieving $2.9\times$ ($pa=0.2$), $17.9\times$ ($pa=0.5$), $45.6\times$ ($pa=0.8$), and $71.0\times$ ($pa=1.0$) anisotropy suppression down to the physical UV floor $a_{\min} = r_0 = 2\ell_P$.
- **Approximate Migdal-Kadanoff Blocking Witness at the Physical UV Floor $a_{\min} = r_0 = 2\ell_P$:** At $\mu_{\mathrm{UV}} = M_{\mathrm{Pl}}/2 = 6.104\times 10^{18}\,\mathrm{GeV}$, pure $SU(3)_c$ gives $\alpha_s(r_0) = 0.01225$, Wilson coupling $\beta(r_0) = 38.97$, and exact finite-$a$ OS2 weight $c_{\mathrm{fund}}(r_0) = 0.9024 > 0$. Integrating the two-loop running coupling requires $64.1$ dyadic blocking steps to $\mu_{\mathrm{conf}} = 0.31\,\mathrm{GeV}$ and illustrates 't Hooft-Tomboulis vortex suppression to $F_{\mathrm{vortex}}(1.5\,\mathrm{fm}) = 6.61\times 10^{-6}$, furnishing an effective single-plaquette crossover witness rather than a multi-plaquette constructive proof.
- **Effective Balaban-Tomboulis Smooth UV-IR Crossover Tied to Voronoi Scaling:** Reproduces 16 published 4D $SU(3)_c$ lattice plaquette benchmarks across $\beta \in [1, 10]$ (RMS `0.0084`), displays a smooth finite specific-heat peak $C_V = 6.02$ at $\beta_c = 5.49$, matches Necco & Sommer (2002) string tensions across $\beta \in [5.7, 6.92]$ via tadpole-improved two-loop scaling to `4.14%` RMS across the Voronoi $SO(4)$ scaling window, and preserves heat-kernel OS2 everywhere ($\min c_{\mathrm{fund}} = 4.54\times 10^{-5} > 0$).
- **Reduced Single-Plaquette Mathematical Audit of the $\beta \in [5.4, 6.2]$ Crossover Window:** Over a 136-irrep $SU(3)$ Weyl basis (orthonormality error $1.11\times 10^{-14}$), the single-plaquette Tomboulis-Migdal-Kadanoff (TMK) map preserves Littlewood-Richardson OS2 cone closure ($\min c_R \ge -4.41\times 10^{-17}$) and its truncated 12-step recursion illustrates $\mathbb{Z}_3$-vortex suppression ($k_{\mathrm{cond}} = 9$--$10$ for heat-kernel, as an approximate single-plaquette witness with $\mathcal{O}(4\times)$ weak-coupling distortion rather than a multi-plaquette transfer-matrix bound); orthogonal $(\beta_F^{\mathrm{eff}}, \beta_A^{\mathrm{eff}})$ projection shows the bare heat-kernel trajectory runs strictly into $\beta_A^{\mathrm{eff}} < 0$ ($\beta_A^{\mathrm{eff}}/\beta_F^{\mathrm{eff}} = -0.289$ at $\beta=5.8$), steering away from the $\beta_A > 0$ bulk critical endpoint; rational Pade fits to lattice plaquettes place all complex-$\beta$ poles at $|\operatorname{Im}\beta_0| \ge 0.52 > 0$ while a 2D complex 1-step TMK scan is zero-free in $[5.4, 6.2] + i[-0.3, 0.3]$ ($\min|c_1|/c_1^{\mathrm{re}} = 0.9941$); a quenched Voronoi Hodge-$\star_2$ response model suppresses $C_V^{\max}$ by `56.0%` (Lloyd-2) and `66.8%` (Poisson) via the Aizenman-Wehr mechanism; and a two-sided phenomenological Voronoi mass-gap window yields $c_{\mathrm{geom}}\sqrt{\sigma} \lesssim \Delta_{0^{++}} \lesssim 2\sqrt{\pi}\sqrt{\sigma}$ ($c_{\mathrm{geom}} = 0.9298$, $442.2\,\mathrm{MeV}$--$1.686\,\mathrm{GeV}$ Sommer). A full multi-plaquette constructive analytic continuum bridge across $\beta \in [5.4, 6.2]$ (uniform-in-$a$ crossover lemma $\mathcal{L}_{\mathrm{cross}}$ as $a_s \to 0$) remains explicitly open.
- **Continuum Scaling, Spectrum, and RG Bridge:** Quantifies Parisi-Lepage volume requirement ($N_V \approx 8{,}765$ for $L=2.5\,\mathrm{fm}$ at $a_s=0.15\,\mathrm{fm}$), multi-state glueball ratios ($M_{2^{++}}/M_{0^{++}} = 1.581$ vs. AT2020 $1.437$, Table 14), and 2-loop $C_F\alpha_s=1$ RG bridge ($1.794$ vs. lattice $1.927$, $-0.87\sigma$).

## Reproduction

```bash
python -I code/verify_voronoi_4d_gauge.py
```

Generates the numerical verification archive under `data/`, `fig_voronoi_4d_gauge.png` (300 dpi), and `fig_voronoi_4d_crossover.png` (300 dpi).

Cryptographic checksums for all package files are recorded in `MANIFEST_SHA256.txt`.
