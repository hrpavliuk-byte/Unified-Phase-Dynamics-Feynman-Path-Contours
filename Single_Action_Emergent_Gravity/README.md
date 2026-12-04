# Single-Action Emergent Gravity (Version 2.3.0 — Complete Boundary-Closure Edition)

**Author:** H. Pavliuk (Hryhorii Pavliuk), Independent Researcher ([ORCID: 0009-0000-0899-3463](https://orcid.org/0009-0000-0899-3463))  
**Permanent Paper Concept DOI:** [10.5281/zenodo.24799502](https://doi.org/10.5281/zenodo.24799502)  
**Core Monograph (Second Edition) Concept DOI:** [10.5281/zenodo.24747001](https://doi.org/10.5281/zenodo.24747001)  
**License:** CC-BY-4.0

## Overview

Version 2.3.0 consolidates the complete local single-metric covariant action $S_{\mathrm{UPD}}[e^a{}_\mu, \Theta, v_\mu, \psi]$ of *Unified Phase Dynamics of Feynman Path Contours* across all physical regimes—from all-loop UV fakeon quantum gravity to galactic kinematics, regular spinning Kerr black holes, covariant $(3+1)$D nonlinear cosmology, asymptotic $dS_4$ horizon bounds, and $SO(10)$ / Voronoi Standard Model boundary closures—into one single-column manuscript accompanied by 23 publication-grade figures (`figures/fig01`–`fig23`) and 14 end-to-end verification scripts (`code/verify_01`–`verify_14`).

### New Fundamental Closures in Version 2.3.0 (Building on Version 2.2.0)

1. **Exact $SO(10) \to \text{Pati--Salam}$ Closure of Microscopic Killing Weights (`verify_12`, `fig21`):** Symbolic trace universality $\mathrm{Tr}(T_a^2)\equiv 2N_g=6$ rules out pure SM $1:1:1$ matching at $\mu_{\mathrm{floor}}$ ($41.5\%$ spread), and Super-Kamiokande excludes single-step Planck dim-5 $SU(5)\,\mathbf{24}$ and $\mathbf{75}$ ($\tau_p=10^{33.81}\,\mathrm{yr}<10^{34.38}\,\mathrm{yr}$). Minimal $D$-broken $SO(10)\to SU(4)_c\times SU(2)_L\times SU(2)_R$ ($\Phi_{10_\mathbb{C}}+\Delta_R(\mathbf{126}_\mathbb{C})$) collapses all three Schur Killing weights into one $\alpha_{\mathrm{GUT}}^{-1}=44.39$ at $M_{\mathrm{GUT}}=10^{15.61}\,\mathrm{GeV}$ ($0.00\%$ match, $M_{\mathrm{PS}}=10^{11.78}\,\mathrm{GeV}$, $\tau_p=10^{34.78}\,\mathrm{yr}$ inside Hyper-K's discovery reach), while $\mathbf{126}_\mathbb{C}$ simultaneously maintains attractive induced gravity ($A_1=+185>0$).
2. **Spontaneous Hexagonal Voronoi CP Violation & $SO(10)$ DUNE/Hyper-K Amplification (`verify_13`, `fig22`):** The 1-loop modular Casimir potential destabilizes CP-conserving $\operatorname{Re}\tau=0$ ($V_{\mathrm{Cas}}(0)/V_{\mathrm{Cas}}(\frac{1}{2})=1.0058$) and dynamically rolls into exact hexagonal twin minima $\operatorname{Re}\tau=\pm\frac{1}{2}$, where the $|M|=3, M_H=6$ relative $T$-phase $e^{i\pi M_H/4}=-i$ spontaneously breaks CP ($J_{\mathrm{CP}}(\pm\frac{1}{2})=\pm 4.939\times 10^{-4}$). Pre-inflationary breaking ($M_{\mathrm{GUT}}/H_{\mathrm{inf}}=255$) dilutes CP domain walls by $10^{-74.3}$ while $J_{\mathrm{CP}}^{\mathrm{CKM}}>0$ selects our Hubble patch. Physical $SO(10)$ fits ($n=40$, $\min\chi^2=0.00$) prove $\operatorname{sign}(\sin\delta_{\mathrm{PMNS}})$ is unlocked ($50.0\%$), while strengthening the falsifiable DUNE/Hyper-K $\cos\delta_{\mathrm{PMNS}}>0$ bias to $85.0\%$ ($+4.4\sigma$).
3. **Origin of $\xi_\Theta=0.0651$ & $\Omega_1/\Omega_b=5.364$ via Two Falsifiable Branches (`verify_14`, `fig23`):** Exact Jordan-to-Einstein Weyl rescaling amplifies $\phi_E$ by $6.14\times$ (`[NO-GO]`). The condensate sector closes cleanly via either **(Branch A)** exact 1-loop $O(2)$ RG flow from minimal UV coupling $\xi(\mu_{\mathrm{floor}})\equiv 0$ to $\xi(H_*)=0.06508$ at perturbative $\lambda_4(\mu_{\mathrm{floor}})=1.504$ (predicting CMB-S4 $\beta_{\mathrm{iso}}=2.0\times 10^{-3}$), or **(Branch B)** a zero-$\xi$ post-inflationary phase transition ($T_{\max}=1.98\times 10^{12}\,\mathrm{GeV}>f_\Theta=1.15\times 10^{11}\,\mathrm{GeV}$, matching $M_{\mathrm{PS}}(10_\mathbb{R})$ within $2.94\times$, strictly $\beta_{\mathrm{iso}}\equiv 0$, microlensing-safe miniclusters $M_{\mathrm{mc}}=1.74\times 10^{-25}\,M_\odot$).
4. **Asymptotic $dS_4$ Horizon Constant $H_\infty$ (`verify_10`, `fig19`):** Exact symbolic $S^4$ vanishing of $C\mathcal{F}_{\mathrm{UV}}(\Box)C$ and $R\mathcal{F}_{\mathrm{UV}}(\Box)R$ yields $I_E(S^4;\Lambda)\equiv -S_{dS}=-3.285\times 10^{122}$ ($N_{\mathrm{cells}}=6.307\times 10^{124}$), Padmanabhan equipartition evolves from $+0.528$ today to $+1.000$ (with CosMIn $36\pi^2=355.3$ exponential sensitivity audited), and exact nonlinear coupled-UPD Weinberg collapse ($a_0\propto\sqrt{\Lambda}$) caps $\Lambda$ at $14.2\times$ ($1\sigma$) / $113.7\times$ ($2\sigma$) with Hartle–Hawking $e^{+S_{dS}}$ weighting—establishing $H_\infty$ as the single irreducible global IR boundary constant of cosmology.
5. **Covariant Raychaudhuri 3D Screening Law & $S_8$–$H_0$ Exclusion Theorem (`verify_11`, `fig20`):** The zero-new-field covariant invariant $\mathcal{I}_{\mathrm{cov}}=Y+(2c\vartheta_+/(3a_0))^2=Y+(4\pi H_{\mathrm{loc},+}/H_0)^2$ ($\vartheta\equiv 3H$ in FLRW, $\vartheta\equiv 0$ in bound systems) unifies Cassini/PPN, SPARC RAR, 3D Particle-Mesh $S_8=0.836$ ($P/P_{\mathrm{GR}}=1.015$), JWST collapse ($z_{\mathrm{coll}}(3\sigma)=10.50$), and JWST TRGB ($H_0^{\mathrm{loc}}=68.17$). Direct $32^3$ 3D PM scans prove a strict `[NO-GO]` for any scale-independent screening reaching SH0ES $73.04$ ($S_8$ explodes to $2.97\text{--}3.22$, $P/P_{\mathrm{GR}}=15.1\text{--}17.8\times$).

## Reproducibility

```bash
pip install -r requirements.txt
python code/run_all_verifications.py
tectonic Pavliuk_2026_Single_Action_Emergent_Gravity.tex
```

All file SHA-256 checksums are recorded in `MANIFEST_SHA256.txt`.
