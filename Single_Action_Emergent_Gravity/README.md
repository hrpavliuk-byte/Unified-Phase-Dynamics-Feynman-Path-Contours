# Single-Action Emergent Gravity (Version 2.0.0)

**Author:** H. Pavliuk (Hryhorii Pavliuk, ORCID: [0009-0000-0899-3463](https://orcid.org/0009-0000-0899-3463))  
**Permanent Paper Concept DOI:** [10.5281/zenodo.24799502](https://doi.org/10.5281/zenodo.24799502)  
**Core Monograph (Second Edition) Concept DOI:** [10.5281/zenodo.24747001](https://doi.org/10.5281/zenodo.24747001)  
**Target Journal:** *Physical Review D* (single-column 11pt preprint edition)

## Summary of Version 2.0.0 Upgrades

1. **Clean Single-Column Preprint Typography:** Formatted in single-column `11pt` A4 academic layout with section-locked figures and tables (`placeins`), full Table of Contents, and zero overfull or displaced floats.
2. **Closure of All Three Version 1.0 Open Mathematical Bridges:**
   - 4D Poisson--Voronoi--Delaunay bare-Laplacian real-ghost proof (`[NO-GO]`), unique 2+3-step Symanzik holonomy operator, and local 4th-order cell Helmholtz filter matching $G_{\mathrm{LW}}^{(2)}(k)$ through $\mathcal{O}(k^8)$ ($0.42\%$ RMS on real $\mathbb{R}^4$ Delaunay complexes).
   - Bulk thermal QFT `[NO-GO]` ($9.75\times 10^{-124}$) vs.\ Gibbons--Hawking horizon-mode equipartition $\times\frac{1}{6\pi^2}$ reproducing $a_0^2/(8\pi G) = 6.5189\times 10^{-12}\,\mathrm{J\,m^{-3}}$ identically.
   - Exact Legendre duality between shift-symmetric $\cosh$-dust and a smooth convex entropic Bose condensate bridging Gross--Pitaevskii and Bialynicki--Birula limits.
3. **Strong-Field and 3D Nonlinear Verification:** Exact $C^\infty$ degenerate regular black holes ($\kappa_- = 2.66\times 10^{-15}$, WEC/NEC/DEC everywhere), $(1+1)$D Regge--Wheeler ringdown & Planck echoes, $64^3$ 3D Bullet Cluster lensing decoupling, and $48^3$ 3D Particle-Mesh cosmology.
4. **Standard Model Frontier, Fundamental Constants & Inflationary Bridge:** Exact chiral anomaly uniqueness, Witten $N_c=3$, $G_{\mathrm{SM}}/\mathbb{Z}_6$, a dynamical three-generation selection theorem ($N_g^*=3$ from Sakharov--Visser induced-$G$ positivity combined with minimal Bogomol'nyi flux action, fixing $N_G=48$), honest 2-loop gauge non-unification ($\Delta\alpha_3^{-1}=-4.86$), $U(1)_Y$ gravitational antiscreening bracketing $\alpha_{\mathrm{em}}^{-1}(0)=137.036$, zero-parameter 2-loop multiple-point-criticality $(m_t,m_H)$ directly at $\mu_{\mathrm{floor}}=M_{\mathrm{Pl}}/2$, and a quantitative $\Omega_1/\Omega_b$ misalignment audit.
5. **Reconciled Falsification Criteria & Modern Citations:** Reconciles laboratory optomechanics with Gran Sasso HPGe (Donadi *et al.* 2021) and XENONnT via the unitary BMV vs.\ superconducting $^{192}\mathrm{Os}$ Channel III discriminator, presents dual Gaia DR4 wide-binary scaling ($M^{1/2}$ vs.\ $M^{1/3}$), and cites Anselmi (*Phys. Rev. D* 114, 065009 (2026)), Skordis & Zlosnik (*Phys. Rev. Lett.* 127, 161302 (2021)), Harst & Reuter (*JHEP* 05, 119 (2011)), and Eichhorn & Versteegen (*JHEP* 01, 030 (2018)).

## Package Contents

- `Pavliuk_2026_Single_Action_Emergent_Gravity.tex` / `.pdf` — Single-column `11pt` manuscript (compiles both flat and with `figures/` subdirectory via `\graphicspath{{./}{figures/}}`)
- `numbers_v2_prd.tex` — Programmatically synced numerical macros (155 macros)
- `figures/fig1_single_action_core.png` .. `fig5_fundamental_constants.png` — Five 300-dpi publication figures
- `data/results_single_action_v2.json` — Consolidated v2.0 verification outputs
- `data/sparc_175_dataset.json` — Complete 175-galaxy SPARC empirical benchmark dataset
- `code/verify_flagship_prd.py` — Standalone verification suite for the core single-action sector
- `CITATION.cff`, `LICENSE`, `requirements.txt`, `MANIFEST_SHA256.txt`
