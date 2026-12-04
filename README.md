# Unified Phase Dynamics of Feynman Path Contours — Second Edition

[![Core Monograph Concept DOI](https://img.shields.io/badge/Core%20Monograph%20DOI-10.5281%2Fzenodo.24747001-blue)](https://doi.org/10.5281/zenodo.24747001)
[![First Edition Archive](https://img.shields.io/badge/First%20Edition%20Archive-10.5281%2Fzenodo.24226129-lightgrey)](https://doi.org/10.5281/zenodo.24226129)
[![ORCID](https://img.shields.io/badge/ORCID-0009--0000--0899--3463-green)](https://orcid.org/0009-0000-0899-3463)
[![GitHub Release](https://img.shields.io/badge/Release-v7.0.0--Second--Edition-1b7a46)](https://github.com/hrpavliuk-byte/Unified-Phase-Dynamics-Feynman-Path-Contours/releases/tag/v7.0.0-Second-Edition)
[![License: CC BY 4.0](https://img.shields.io/badge/License-CC%20BY%204.0-lightgrey.svg)](https://creativecommons.org/licenses/by/4.0/)

**Author:** H. Pavliuk (Hryhorii Pavliuk, Independent Researcher)
**Second Edition Permanent Concept DOI:** [`10.5281/zenodo.24747001`](https://doi.org/10.5281/zenodo.24747001) *(supersedes archived First Edition [`10.5281/zenodo.24226129`](https://doi.org/10.5281/zenodo.24226129))*
**Compiled Monograph PDF:** [`monograph/Unified_Phase_Dynamics_of_Feynman_Path_Contours_Second_Edition.pdf`](monograph/Unified_Phase_Dynamics_of_Feynman_Path_Contours_Second_Edition.pdf) (192 pages, 5 parts, 11 chapters, 2 appendices, 364 references)

## Repository Layout (All Sources Unpacked)
- [`monograph/`](monograph/) — Complete 192-page Second Edition monograph PDF and unpacked [`latex_source/`](monograph/latex_source/) (`main.tex`, chapters, bibliography, numerical macro tables, and 30 figures).
- [`formula_library/`](formula_library/) — Importable NumPy/SciPy formula library ([`upd_formulas.py`](formula_library/upd_formulas.py)), unit test suite ([`test_formulas.py`](formula_library/test_formulas.py)), Markdown reference ([`FORMULAS_REFERENCE.md`](formula_library/FORMULAS_REFERENCE.md), `EQ-01`–`EQ-18`), and JSON equation catalog ([`formulas_catalog.json`](formula_library/formulas_catalog.json)).
- [`simulations/`](simulations/) — Self-contained deterministic Python computation suites and figure generators for Chapters 1–11.
- [`data/`](data/) — Portable observational/hardware input JSON datasets (`sparc_175_dataset.json`, Gaia DR3, CMB, lensing, IBM Quantum $SU(3)$, nuclear/hadronic data), TeX numerical tables, and [`reference_outputs/`](data/reference_outputs/).
- [`papers/`](papers/) and [`erratum/`](erratum/) — Standalone companion papers and EC1 erratum archive corresponding to their Permanent Zenodo Concept DOIs.

## Reproducibility Quick Start
```bash
pip install -r requirements.txt
python -I formula_library/test_formulas.py
python -I run_all.py --quick --figures
```
To include the full ~10-minute 4D $SU(3)$ lattice heat-bath Monte Carlo sweep in Chapter 3, run `python -I run_all.py --full --figures`.

## Companion Publications (Permanent Zenodo Concept DOIs)
| # | Topic | Permanent Concept DOI |
|---:|---|---|
| 01 | Emergent Gravitation, 2-Loop Unitarity & Quantum WEP | [`10.5281/zenodo.24348874`](https://doi.org/10.5281/zenodo.24348874) |
| 02 | Constructive Loop-Space Measure & 4D SU(3) Mass Gap on R^4 | [`10.5281/zenodo.24315867`](https://doi.org/10.5281/zenodo.24315867) |
| 03 | 4D Foliated Voronoi-Delaunay SU(3) Gauge Theory | [`10.5281/zenodo.24500936`](https://doi.org/10.5281/zenodo.24500936) |
| 04 | Truncated Plaquette Benchmarks on 156-Qubit IBM Hardware | [`10.5281/zenodo.24561412`](https://doi.org/10.5281/zenodo.24561412) |
| 05 | SPARC 175-Galaxy RAR & Covariant Two-Mode Model F | [`10.5281/zenodo.24293023`](https://doi.org/10.5281/zenodo.24293023) |
| 06 | Gaia DR3 Wide Binaries & Solar Tidal Screening | [`10.5281/zenodo.24496118`](https://doi.org/10.5281/zenodo.24496118) |
| 07 | Bullet Cluster & Relativistic Lensing Without WIMPs | [`10.5281/zenodo.24293793`](https://doi.org/10.5281/zenodo.24293793) |
| 08 | Causal Vacuum Phase Fluid CMB Spectra & FIRAS Bounds | [`10.5281/zenodo.24301701`](https://doi.org/10.5281/zenodo.24301701) |
| 09 | Primordial Inflation via Critical-Boundary xi R chi^2 Closure | [`10.5281/zenodo.24338709`](https://doi.org/10.5281/zenodo.24338709) |
| 10 | Unimodular Vacuum Decoupling & DESI DR2 Confrontation | [`10.5281/zenodo.24338193`](https://doi.org/10.5281/zenodo.24338193) |
| 11 | Regular Black Holes (Closure III-SE), QNM Echoes & Page Curve | [`10.5281/zenodo.24312841`](https://doi.org/10.5281/zenodo.24312841) |
| 12 | Neutrino Mass Spectrum, SM Anomalies & A4-Vortex Mixing | [`10.5281/zenodo.24445777`](https://doi.org/10.5281/zenodo.24445777) |
| 13 | Experimentum Crucis 1: Cryogenic Optomechanical Bounds | [`10.5281/zenodo.24339964`](https://doi.org/10.5281/zenodo.24339964) |
| 14 | Local Two-Boundary Timeless Bell Correlations | [`10.5281/zenodo.24553270`](https://doi.org/10.5281/zenodo.24553270) |
| 15 | Quantum Galileo and Equivalence Principles (Single-Frame Spin(3,1) Soldering) | [`10.5281/zenodo.24408030`](https://doi.org/10.5281/zenodo.24408030) |
| 16 | **Covariant Model F Across All Scales: SPARC, DESI DR2 Unimodular Diffusion, 3D-PM, CMB Lensing & nuHDM Benchmark** | [`10.5281/zenodo.24788213`](https://doi.org/10.5281/zenodo.24788213) |
| 17 | 4D SU(3) Balaban Crossover Window & Live 156-Qubit IBM Heron r2 ([Portal](https://hrpavliuk-byte.github.io/SU3-Balaban-Crossover-Window-IBM-Quantum/)) | [`10.5281/zenodo.24665738`](https://doi.org/10.5281/zenodo.24665738) |
| 18 | Unified 3D Vacuum-Capacity Wave Gravitation Monograph — VCWG v1.0 ([Portal](https://hrpavliuk-byte.github.io/Unified-3D-Vacuum-Capacity-Wave-Gravitation-VCWG/)) | [`10.5281/zenodo.24663245`](https://doi.org/10.5281/zenodo.24663245) |
| 19 | **Single-Action Emergent Gravity: All-Loop Fakeon Unitarity, Spinning Regular Kerr Black Holes, Covariant Raychaudhuri 3D Screening, dS4 Horizon Bounds, and SO(10) / Voronoi Standard Model Closures (v2.3.0 — Complete Boundary-Closure Edition)** | [`10.5281/zenodo.24799502`](https://doi.org/10.5281/zenodo.24799502) |
