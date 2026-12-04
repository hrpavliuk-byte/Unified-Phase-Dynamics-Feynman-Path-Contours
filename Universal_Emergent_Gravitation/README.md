# Universal Emergent Gravitation: Fakeon Two-Loop Finiteness, $2\to 2$ Quantum Scattering & Unitarity, Tetrad/TEGR Bridge, Unimodular Decoupling, and Geometric WEP/SEP

**Author:** H. Pavliuk (Hryhorii Pavliuk), Independent Researcher ([ORCID 0009-0000-0899-3463](https://orcid.org/0009-0000-0899-3463))  
**Version:** 5.0.0 (2026-12-03)  
**Permanent Paper Concept DOI:** [10.5281/zenodo.24348874](https://doi.org/10.5281/zenodo.24348874)  
**Core Monograph (Second Edition) Concept DOI:** [10.5281/zenodo.24747001](https://doi.org/10.5281/zenodo.24747001)  
**License:** CC-BY-4.0

## Overview

This package provides the self-contained English manuscript (`Pavliuk_2026_Universal_Emergent_Gravitation.pdf`) and isolated-mode computational verification engine for *Universal Emergent Gravitation* within *Unified Phase Dynamics of Feynman Path Contours* (UPD). It derives the Einstein--Hilbert action under the Unified UV-Regulator Hierarchy ($r_0 = 2\ell_P$ primary floor + effective fakeon $G_{\mathrm{LW}}^{(2)}$ with shielding margin $8\sqrt{3} = 13.856$, interpreting the fakeon physically as the finite phase-operation capacity of spacetime with $N_G = 48$ independent contour-phase channels per Planck area $s_{\min} = \ell_P^2/48$), establishes two-loop Goroff--Sagnotti finiteness, computes explicit $2\to 2$ quantum gravitational scattering amplitudes ($e^-e^-\to e^-e^-$ and $\gamma\gamma\to\gamma\gamma$) with optical-theorem unitarity checks across $s_{\mathrm{th}} = 2M_{\mathrm{UV}}^2$, presents a rigorous tetrad/TEGR comparison against Partanen--Tulkki *Unified Gravity* (2025), derives the single-metric covariant effective action $S[g_{\mu\nu},\Theta]$ ($\lambda$-free Khronon-class normalization yielding $\Psi=\Phi$, $\gamma=1$, AQUAL Poisson equation, and $c_T \equiv c$), establishes the WKB Compton-gradient weight benchmark ($1\,\mathrm{kg}$ vs.\ neutron across $26.8$ orders of magnitude), derives the anisotropic 50/50 $g_{00}$/radial-$g_{rr}$ wave-refraction split and $\beta=1$ closure, formulates Feynman-path gravitomagnetism across GP-B, LAGEOS, and GINGER, and establishes unimodular decoupling and geometric WEP/SEP with Nordtvedt self-gravity cancellation, preferred-frame pulsar timing bounds ($|\alpha_1|, |\alpha_2|$), Cassini quadrupole screening, and the galactic EFE scale boundary across five benchmark experiments.

## Headline Verified Numbers

- **UV-Regulator Hierarchy & Two-Loop Finiteness:** $I_1 = \pi/4 = 0.7854$, finite $I_0 = 0.5000$, integer $N_G = 48.00$ ($s_{\min} = \ell_P^2/48$), $M_{\mathrm{UV}} = 8.4586 \times 10^{19}\,\mathrm{GeV}$, primary floor $\mu_{\mathrm{floor}} = 6.1045 \times 10^{18}\,\mathrm{GeV}$ (margin $M_{\mathrm{UV}}/\mu_{\mathrm{floor}} = 8\sqrt{3} = 13.856$), $I_{\mathrm{GS}}^{(2)} = 1.399 \times 10^{-6}$ (41.8% tighter than $\mathcal{E}_2$).
- **$2\to 2$ Quantum Gravitational Scattering:** Møller LHC $14\,\mathrm{TeV}$ deviation `1.50e-63`, Solar limb `2.53e-178`, finite static potential $V_{\mathrm{LW}}^{(2)}(r)$ verified to `1.11e-16` ($V(0) = -0.5303\,Gm_1m_2M_{\mathrm{UV}}$); $\gamma\gamma\to\gamma\gamma$ $\theta=\pi/2$ peak at $\sqrt{s}/M_{\mathrm{UV}} = 0.881$, ratio `1.63e-3` at $\sqrt{s}=2M_{\mathrm{UV}}$ with $s^{-7}$ UV falloff.
- **Optical-Theorem Unitarity ($s_{\mathrm{th}} = 2M_{\mathrm{UV}}^2$):** Naive real-pole ghost $\operatorname{Im} = -9.95\times 10^{-3} < 0$ and naive LW cut $+1.72\times 10^{-2}$ at $s=4M_{\mathrm{UV}}^2$ vs. Anselmi fakeon average residual $\le 6.05\times 10^{-17}$ ($S^\dagger S = \mathbf{1}$).
- **Single-Metric Action, WKB Weight, 50/50 Wave Refraction, Gravitomagnetism & External Fields:** Exact symbolic TEGR identity residual `0`; single-metric Khronon-class normalization $a_i = \partial_i N/N$ residual `0` ($\Psi=\Phi$, $\gamma=1$, $c_T\equiv c$); WKB Compton-gradient weight across `26.8` orders ($1\,\mathrm{kg}$ vs. neutron); anisotropic 50/50 $g_{00}$/radial-$g_{rr}$ refractive split (`1.7512''` 1PN + `10.9 uas` 2PN, Mercury $\beta=1$ `42.98''/cy` vs. areal-exp $\beta=2$ `28.65''/cy`); Feynman-path gravitomagnetism (GP-B `39.1` vs. `19.5 mas/yr`, LAGEOS `9.8 sigma` excl. of $\gamma=0$, GINGER target `2.30e-10`); GW170817 $\Delta t \equiv 0$; Nordtvedt $\eta_N=4\beta-\gamma-3-\alpha_1+\frac{2}{3}\alpha_2=0$, pulsar preferred-frame bounds ($|\alpha_1|\le 1.0\times 10^{-5}$, $|\alpha_2|\le 2.0\times 10^{-9}$), Solar screening $\log_{10}\tilde{\nu}=-3271$, Cassini $Q_2=(3\pm 3)\times 10^{-27}\,\mathrm{s}^{-2}$, galactic Milky Way EFE scale ($g_{\mathrm{ext}}/a_0 = 1.67$ vs. Solar $4.9\times 10^7$); axial torsion $7.68 \times 10^{-59}$ (43.5 orders below MICROSCOPE); 5/5 experimental PASS within $\pm 0.56\sigma$.

## Reproduction

```bash
pip install -r requirements.txt
python -I code/verify_emergent_gravitation.py   # structured repo layout
python -I verify_emergent_gravitation.py        # flat Zenodo upload layout
```

Reproduces all numerical benchmarks, tables, and the publication figure in `data/results_emergent_gravitation.json` and `fig_emergent_gravitation.png` (300 dpi) identically in both structured and flat layouts. Cryptographic checksums for all package files are recorded in `MANIFEST_SHA256.txt`.
