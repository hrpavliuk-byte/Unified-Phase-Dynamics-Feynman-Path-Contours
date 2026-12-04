# Neutrino Mass Spectrum, DESI Cosmological Bounds, Unified Boundary Seesaw, and A_4-Vortex PMNS Mixing at N_eff = 3.044

**Author:** H. Pavliuk (Hryhorii Pavliuk, ORCID: `0009-0000-0899-3463`), Independent Researcher  
**Paper Permanent Concept DOI:** [`10.5281/zenodo.24445777`](https://doi.org/10.5281/zenodo.24445777)  
**Core Monograph (Second Edition) Permanent Concept DOI:** [10.5281/zenodo.24747001](https://doi.org/10.5281/zenodo.24747001)
**Programme:** Unified Phase Dynamics Complete 28-Paper Unified Programme (`5.0.0`)  
**Repository:** [https://github.com/hrpavliuk-byte/Unified-Phase-Dynamics-Feynman-Path-Contours](https://github.com/hrpavliuk-byte/Unified-Phase-Dynamics-Feynman-Path-Contours)  
**License:** CC-BY-4.0

---

## Summary of Quantitative Results (5.0.0)

- **Oscillation Mass Floors & Mode-2 Relaxation (`[DERIVED]`):** NuFIT 5.3 splittings set $\sum m_\nu^{\mathrm{NO,min}} = 0.0587\,\mathrm{eV}$ and $\sum m_\nu^{\mathrm{IO,min}} = 0.0992\,\mathrm{eV}$ (below KATRIN $m_\beta < 0.45\,\mathrm{eV}$; Majorana IO $|m_{\beta\beta}| \in [18.7, 48.4]\,\mathrm{meV}$ vs. KamLAND-Zen $28$–$122\,\mathrm{meV}$). Unified Phase Dynamics Unimodular Mode-2 cosmology ($w_2(0\text{--}2) = -0.9711, -0.9360, -0.9012$, $\Delta D_M/D_M(z=1) = 0.70\%$) relaxes the DESI + Planck flat-$\Lambda$CDM bound ($0.072\,\mathrm{eV}$) into $0.11$–$0.17\,\mathrm{eV}$.
- **Mechanism 26C — Bare UV Seesaw No-Go (`[DERIVED]`):** $v_h^2 / M_{\mathrm{UV}} = 0.358\,\mu\mathrm{eV}$ ($1.40\times 10^5\times$ below $m_3$) proves rigorously $M_R \ll M_{\mathrm{UV}} = 8.4586\times 10^{19}\,\mathrm{GeV}$.
- **Mechanism 26B — Inflationary and Leptogenesis Seesaw Boundaries (`[DERIVED]` / `[POSTULATE]`):** Anchoring $M_3 = M_{\mathrm{inf}} = 2.97\times 10^{13}\,\mathrm{GeV}$ (conformal inflationary scalaron scale) reproduces $m_3 = 50.16\,\mathrm{meV}$ with natural $\mathcal{O}(1)$ Yukawa $y_{\nu 3} = 0.222$, while $M_1 = 2.5\times 10^{11}\,\mathrm{GeV}$ (Core Monograph Ch. 5 leptogenesis) gives $m_1 = 2.25\,\mathrm{meV}$ with $y_{\nu 1} = 0.0043$, strictly preserving $N_{\mathrm{eff}} = 3.044$ and $A_1 = +1$.
- **Mechanism 26A — IR Mode-2 Horizon Boundary Anchor (`[POSTULATE]`):** Anchoring $m_1 = \rho_2^{1/4} = 2.25\,\mathrm{meV}$ predicts Normal Ordering $(m_1, m_2, m_3) = (2.25, 8.90, 50.16)\,\mathrm{meV}$, $\sum m_\nu = 61.31\,\mathrm{meV}$ (passing BOTH DESI $\Lambda$CDM $< 72\,\mathrm{meV}$ AND DESI Mode-2 $< 114\,\mathrm{meV}$), $m_\beta = 9.07\,\mathrm{meV}$, and $|m_{\beta\beta}| \in [0.00, 5.27]\,\mathrm{meV}$, testable at $4.09\sigma > 4\sigma$ by Euclid + CMB-S4.
- **$A_4$-Vortex PMNS Mixing Matrix Closure (`[DERIVED]` / `[MODEL]` / `[NO-GO]`):** Pure $A_4$ tri-bimaximal (TBM) mixing ($\theta_{13} = 0^\circ$) is ruled out at $-71.2\sigma$ (`[NO-GO]`), and naive 1-angle Cabibbo-TBM yields $\theta_{13} = 9.13^\circ$ ($+4.89\sigma$). Perturbing $U_{\mathrm{TBM}}$ by the 2-angle charged-lepton 3D vortex rotation $U_e(c_{12}\lambda_C, c_{23}\lambda_C^2)$ ($\lambda_C = 0.22431$, $c_{12} = 0.874$, $c_{23} = -1.612$, $\phi_{12} = 72.65^\circ$) reproduces ALL THREE NuFIT 5.3 angles simultaneously to $\le 0.00\sigma$ ($\theta_{12} = 33.41^\circ$, $\theta_{23} = 49.10^\circ$, $\theta_{13} = 8.54^\circ$, unitarity $2.22\times 10^{-16}$) and predicts leptonic Jarlskog invariant $J_{\mathrm{lep}} = -0.0323$.

## Reproduction

```bash
python -I code/verify_neutrino_mass_spectrum.py
```

Reproduces all numerical benchmarks, tables, and `fig_neutrino_mass_spectrum.png` (300 dpi).

Cryptographic checksums for all package files are recorded in `MANIFEST_SHA256.txt`.
