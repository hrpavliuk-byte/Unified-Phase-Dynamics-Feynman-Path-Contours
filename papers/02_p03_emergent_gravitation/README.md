# Universal Emergent Gravitation: Fakeon Two-Loop Finiteness, $2\to 2$ Quantum Scattering & Unitarity, Tetrad/TEGR Bridge, Unimodular Decoupling, and Geometric WEP/SEP

**Author:** H. Pavliuk (Hryhorii Pavliuk), Independent Researcher ([ORCID 0009-0000-0899-3463](https://orcid.org/0009-0000-0899-3463))  
**Permanent Paper Concept DOI:** [10.5281/zenodo.24348874](https://doi.org/10.5281/zenodo.24348874)  
**Core Monograph Concept DOI:** [10.5281/zenodo.24226129](https://doi.org/10.5281/zenodo.24226129)  
**Version:** 4.2.0-B4 (Branch 4 Unified Edition) | **License:** CC-BY-4.0

## Overview

This package provides the self-contained English manuscript and isolated-mode computational verification engine for Paper 3 (`v4.2.0-B4`) of the Branch 4 Unified Programme of *Unified Phase Dynamics of Feynman Path Contours* (UPD). It derives the Einstein--Hilbert action under the Unified UV-Regulator Hierarchy ($r_0 = 2\ell_P$ primary floor + effective fakeon $G_{\mathrm{LW}}^{(2)}$ with shielding margin $8\sqrt{3} = 13.856$), establishes two-loop Goroff--Sagnotti finiteness, computes explicit $2\to 2$ quantum gravitational scattering amplitudes ($e^-e^-\to e^-e^-$ and $\gamma\gamma\to\gamma\gamma$) with optical-theorem unitarity checks across $s_{\mathrm{th}} = 2M_{\mathrm{UV}}^2$, presents a rigorous tetrad/TEGR comparison against Partanen--Tulkki *Unified Gravity* (2025), and proves unimodular decoupling and geometric WEP/SEP across five benchmark experiments.

## Headline Verified Numbers (`v4.2.0-B4`)

- **UV-Regulator Hierarchy & Two-Loop Finiteness:** $I_1 = \pi/4 = 0.7854$, finite $I_0 = 0.5000$, integer $N_G = 48.00$, $M_{\mathrm{UV}} = 8.4586 \times 10^{19}\,\mathrm{GeV}$, primary floor $\mu_{\mathrm{floor}} = 6.1045 \times 10^{18}\,\mathrm{GeV}$ (margin $M_{\mathrm{UV}}/\mu_{\mathrm{floor}} = 8\sqrt{3} = 13.856$), $I_{\mathrm{GS}}^{(2)} = 1.399 \times 10^{-6}$ (41.8% tighter than $\mathcal{E}_2$).
- **$2\to 2$ Quantum Gravitational Scattering:** Møller LHC $14\,\mathrm{TeV}$ deviation `1.50e-63`, Solar limb `2.53e-178`, finite static potential $V_{\mathrm{LW}}^{(2)}(r)$ verified to `1.11e-16` ($V(0) = -0.5303\,Gm_1m_2M_{\mathrm{UV}}$); $\gamma\gamma\to\gamma\gamma$ $\theta=\pi/2$ peak at $\sqrt{s}/M_{\mathrm{UV}} = 0.881$, ratio `1.63e-3` at $\sqrt{s}=2M_{\mathrm{UV}}$ with $s^{-7}$ UV falloff.
- **Optical-Theorem Unitarity ($s_{\mathrm{th}} = 2M_{\mathrm{UV}}^2$):** Naive real-pole ghost $\operatorname{Im} = -9.95\times 10^{-3} < 0$ and naive LW cut $+1.72\times 10^{-2}$ at $s=4M_{\mathrm{UV}}^2$ vs. Anselmi fakeon average residual $\le 6.05\times 10^{-17}$ ($S^\dagger S = \mathbf{1}$).
- **Tetrad/TEGR, WKB & Geometric WEP/SEP:** Exact symbolic TEGR identity residual `0`; solar bending $1.7512''$ ($\gamma=1$); GW170817 $\Delta t \equiv 0$; axial torsion $7.68 \times 10^{-59}$ (43.5 orders below MICROSCOPE); 5/5 experimental PASS within $\pm 0.56\sigma$.

## Reproduction

```bash
python -I code/verify_p03_emergent_gravitation.py
```

Generates `data/results_p03_emergent_gravitation.json`, `numbers_p03_emergent_gravitation.tex` (44 macros), and `fig_p03_emergent_gravitation.png` (300 dpi) identically in both structured and flat layouts. Cryptographic checksums are recorded in `MANIFEST_SHA256.txt`.
