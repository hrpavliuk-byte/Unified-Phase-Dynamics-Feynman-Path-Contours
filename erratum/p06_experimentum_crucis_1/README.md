# Experimentum Crucis 1: Seven-Bound Channel III Synthesis, Legacy Erratum Audit, Superconducting Meissner $^{192}\mathrm{Os}$/$^{208}\mathrm{Pb}$ Interferometry, and Tier-1 vs. Tier-2 Hierarchy

**Author:** H. Pavliuk (Hryhorii Pavliuk, ORCID: `0009-0000-0899-3463`), Independent Researcher
**Dedicated Permanent Concept DOI:** [`10.5281/zenodo.24339964`](https://doi.org/10.5281/zenodo.24339964)
**Core Monograph Permanent Concept DOI:** [10.5281/zenodo.24747001](https://doi.org/10.5281/zenodo.24747001)
**Edition:** Unified Phase Dynamics Programme (`5.0.0`)
**Repository:** [https://github.com/hrpavliuk-byte/Unified-Phase-Dynamics-Feynman-Path-Contours](https://github.com/hrpavliuk-byte/Unified-Phase-Dynamics-Feynman-Path-Contours)
**License:** CC-BY-4.0

---

## Summary of Unified Phase Dynamics (`5.0.0`) Results

- **Core Unitary Master-Functional Baseline:** Strictly unitary UPD ($\Delta C = GM/(Rc^2) = 4.77 \times 10^{-38}$ for an $81.1\,\mathrm{nm}$ sphere) predicts **zero $10\,\mathrm{ms}$ spontaneous collapse** and **positive QGEM (Quantum Gravity-Induced Entanglement of Masses) gravitational entanglement**. EC1 + QGEM serves as the long-term **Tier-2** discriminator against optional non-Markovian Channel III.
- **Simultaneous Seven-Experiment Empirical Audit (Adding XENONnT):**
  - Markovian white-noise collapse at $r_{\mathrm{loc}}=205\,\mathrm{fm}$ is **excluded by $1.83 \times 10^7\times$** (Gran Sasso HPGe) and **$1.06 \times 10^{10}\times$** (XENONnT keV X-rays, $R_0 > 0.45\,\mathrm{nm}$, $\omega_{\mathrm{keV}} = 1.52 \times 10^{18}\,\mathrm{rad\,s}^{-1}$).
  - Colored non-Markovian dissipative Channel III ($\Omega_c = 10^6\,\mathrm{rad\,s}^{-1}$, $T_n = 2.7255\,\mathrm{K}$) passes all **7/7** bounds: HPGe ($1.26 \times 10^{23}\times$), **XENONnT ($2.18 \times 10^{14}\times$)**, Earth heating ($4.82 \times 10^{11}\times$), dDP friction ($4.54 \times 10^{11}\times$), Vinante cantilever ($2.92 \times 10^7\times$), Fadel sapphire cat ($3.31 \times 10^3\times$), and LISA Pathfinder ($116.4\times$).
- **Explicit Legacy Erratum Audit:** For an $81.1\,\mathrm{nm}$ $^{28}\mathrm{Si}$ sphere ($5.204 \times 10^{-18}\,\mathrm{kg} = 3.134 \times 10^9\,\mathrm{amu}$, $N_{\mathrm{Si}} = 1.12 \times 10^8$), honest uniform-sphere self-energy gives $\tau_{\mathrm{sphere}} = 3943\,\mathrm{s}$ and incoherent nuclear summing gives $\tau_{\mathrm{nuc}} = 1.12 \times 10^6\,\mathrm{s}$; reaching $\tau_{\mathrm{DP}} = 10.0\,\mathrm{ms}$ in $^{28}\mathrm{Si}$ requires a microsphere ($R = 1.067\,\mu\mathrm{m}$, $7.14 \times 10^{12}\,\mathrm{amu}$ at $d \gg 2R$; $R = 1.189\,\mu\mathrm{m}$, $9.86 \times 10^{12}\,\mathrm{amu}$ at $d = 2R$).
- **21-Channel Cryo-XHV Noise Budgets & Orthogonal Discriminators ($10\,\mathrm{mK}$, $10^{-16}\,\mathrm{mbar}$):**
  - SC Meissner $^{192}\mathrm{Os}$ ($R = 479.0\,\mathrm{nm}$, $6.26 \times 10^{12}\,\mathrm{amu}$, $\tau_{\mathrm{env}} = 2.63\,\mathrm{s}$): **$\mathrm{SNR} = 263.3:1$**; SC $^{208}\mathrm{Pb}$ ($R = 631.0\,\mathrm{nm}$, $7.19 \times 10^{12}\,\mathrm{amu}$, $\tau_{\mathrm{env}} = 1.52\,\mathrm{s}$): **$\mathrm{SNR} = 151.7:1$**; $^{28}\mathrm{Si}$: $0.43:1$ at $10^{-14}\,\mathrm{mbar}$ (fail), $42.6:1$ at $10^{-16}\,\mathrm{mbar}$.
  - Radius fingerprint: $\Gamma_{\mathrm{DP}} \propto R^{5.000}$ vs. $\Gamma_{\mathrm{env}} \propto R^{1.999}$; 1,000-shot MC ($15.0\,\mathrm{ms}$): **$22.2\sigma$**; QGEM fork ($D = 10.96\,\mu\mathrm{m}$): $t_{\mathrm{QGEM},\pi} = 0.503\,\mathrm{s}$, $\Gamma_{\mathrm{DP}}/\Omega_{\mathrm{QGEM}} = 16.0$.
- **2025--2026 TRL & Tier-1 vs. Tier-2 Hierarchy:** Current interferometry ($1.7 \times 10^5\,\mathrm{amu}$) lies $7.6$ decades below $6.26 \times 10^{12}\,\mathrm{amu}$, establishing DESI/Euclid/LSST (``), Gaia DR4 wide binaries (``), and galaxy clusters/JWST (``, Core Monograph Ch. 3) as **Tier-1 (2026--2030)** tests of the core unitary theory and EC1+QGEM as the **Tier-2** laboratory discriminator.

## Reproduction

```bash
python -I code/verify_experimentum_crucis_1.py
```

Reproduces all numerical benchmarks, tables, and `fig_experimentum_crucis_1.png` (300 dpi) in both structured (`code/`+`data/`) and flat layouts.

Cryptographic checksums for all package files are recorded in `MANIFEST_SHA256.txt`.
