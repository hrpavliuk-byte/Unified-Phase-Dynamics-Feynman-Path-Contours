# Unified Phase Dynamics of Feynman Path Contours

[![Core Treatise Concept DOI](https://img.shields.io/badge/Research%20Treatise%20DOI-10.5281%2Fzenodo.24747001-blue)](https://doi.org/10.5281/zenodo.24747001)
[![Single-Action Concept DOI](https://img.shields.io/badge/Single--Action%20DOI-10.5281%2Fzenodo.24799502-1b7a46)](https://doi.org/10.5281/zenodo.24799502)
[![Lean 4.36.0 Verified](https://img.shields.io/badge/Lean%204.36.0-112%20Theorems%20%7C%20767%20Checks%20%7C%200%20sorry-blueviolet)](Formal_Lean4_Verification/)
[![ORCID](https://img.shields.io/badge/ORCID-0009--0000--0899--3463-green)](https://orcid.org/0009-0000-0899-3463)
[![License: CC BY 4.0](https://img.shields.io/badge/License-CC%20BY%204.0-lightgrey.svg)](https://creativecommons.org/licenses/by/4.0/)

**Author:** H. Pavliuk (Hryhorii Pavliuk, Independent Researcher)  
**Research Treatise Permanent Concept DOI:** [`10.5281/zenodo.24747001`](https://doi.org/10.5281/zenodo.24747001) (`v2.9.0`)  
**Compiled Treatise PDF:** [`monograph/Unified_Phase_Dynamics_of_Feynman_Path_Contours.pdf`](monograph/Unified_Phase_Dynamics_of_Feynman_Path_Contours.pdf) (478 pages, 5 parts, 11 chapters, 2 appendices, 58 figures, 398 unique external references) + [7-page Synthesis Letter](monograph/journal_letter/UPD_Quantized_Emergent_Geometry_Letter_EN.pdf)  
**Single-Action Flagship Consolidation (`v2.4.0`):** [`Single_Action_Emergent_Gravity/Pavliuk_2026_Single_Action_Emergent_Gravity.pdf`](Single_Action_Emergent_Gravity/Pavliuk_2026_Single_Action_Emergent_Gravity.pdf) (43 pages, 23 figures, 14 verification suites — Concept DOI [`10.5281/zenodo.24799502`](https://doi.org/10.5281/zenodo.24799502))  
**Official Research Portal:** [https://hrpavliuk-byte.github.io/Unified-Phase-Dynamics-Feynman-Path-Contours/](https://hrpavliuk-byte.github.io/Unified-Phase-Dynamics-Feynman-Path-Contours/)

## Repository Layout (All Sources Unpacked)
- [`monograph/`](monograph/) — Complete 478-page Research Treatise PDF (`v2.9.0`), standalone 7-page Synthesis Letter ([`journal_letter/`](monograph/journal_letter/)), and unpacked [`latex_source/`](monograph/latex_source/) (`Unified_Phase_Dynamics_Treatise_EN.tex`, 11 self-contained chapters, 2 appendices, 16 programmatic macro ledgers including `numbers_v27.tex` and `numbers_ym_loop_r0.tex`, 398 unique external references, and 58 300-DPI figures).
- [`Single_Action_Emergent_Gravity/`](Single_Action_Emergent_Gravity/) — Flagship single-action consolidation paper (`v2.4.0`, Concept DOI [`10.5281/zenodo.24799502`](https://doi.org/10.5281/zenodo.24799502)), complete LaTeX source, 23 figures, 14 verification scripts, and JSON datasets.
- [`Universal_Emergent_Gravitation/`](Universal_Emergent_Gravitation/) — Standalone emergent gravitation paper (`v5.3.0`, Concept DOI [`10.5281/zenodo.24348874`](https://doi.org/10.5281/zenodo.24348874)), LaTeX source, figures, verification code, and data.
- [`verification/`](verification/) — Consolidated treatise verification scripts and JSON outputs (`verify_foundational_theorems.py` generating 122 programmatic macros, 3D particle-mesh shear convergence, quarkyonic Y-junction TOV audit, double-quartic UV threshold matching, live ESA Gaia DR4 radial-velocity-perspective-corrected and full-covariance wide-binary analysis, live FP64 OpenCL GPU 4D $SU(3)$ zero-wall Rindler/Tolman deconfinement & BC5 temporal-holonomy suite (`gpu_su3_rindler_ntau_prototype.py`, `run_local_rindler_campaign.py`, `results_rindler_ntau_local_gpu.json`, `build_v25_monograph_closures.py`), unshifted Walecka RMF + Y-junction neutron-star TOV audit (`verify_v26_yjunction_repulsion_tov.py`), 2D Mukhanov-Sasaki + CAMB $SO(10)\to\mathrm{SM}$ scan (`verify_v26_so10_camb_lowell.py`), 4th-order $f(R)$ interior bounce & 2D Padé basin-of-attraction maps (`verify_v26_dynamical_collapse_core.py`), `generate_numbers_v26.py`, exact $S^4$ spectral core & smooth $C^\infty$ soliton/Regge-Wheeler echoes (`verify_v27_s4_spectral_fR_core.py`, `verify_v27_fR_dss_junction.py`, `verify_v28_b3_inhomogeneous_s4_core_rw_echoes.py`), massive-$\nu$ CAMB (`verify_v27_camb_massive_nu_theta.py`), horizon null-winding $\mathcal{Q}_D$ & $4\pi^2 S_{\mathrm{GH}}$ trace (`verify_v27_null_winding_QD_bridge.py`, `verify_v28_b2_horizon_4pi2_modes.py`), $SO(10)$ No-Go + single-$\tau_q$ quark/PMNS/leptogenesis + exact $A_4$ Strong CP syzygy + self-consistent reheating bridge (`verify_v27_so10_nogo_and_tau_casimir.py`, `verify_v28_b1_modular_quark_hierarchy.py`, `verify_v28_seams_unified_tau_and_xi_bound.py`), `generate_numbers_v27.py`, and automated Concept DOI verifier `verify_zenodo_concept_dois.py`).
- [`formula_library/`](formula_library/) — Importable NumPy/SciPy formula library ([`upd_formulas.py`](formula_library/upd_formulas.py)), unit test suite ([`test_formulas.py`](formula_library/test_formulas.py)), Markdown reference ([`FORMULAS_REFERENCE.md`](formula_library/FORMULAS_REFERENCE.md), `EQ-01`–`EQ-18`), and JSON equation catalog ([`formulas_catalog.json`](formula_library/formulas_catalog.json)).
- [`simulations/`](simulations/) — Self-contained deterministic Python computation suites and figure generators for Chapters 1–11.
- [`data/`](data/) — Portable observational/hardware input JSON datasets (`sparc_175_dataset.json`, Gaia DR3, CMB, lensing, IBM Quantum $SU(3)$, nuclear/hadronic data), TeX numerical tables, and [`reference_outputs/`](data/reference_outputs/).
- [`papers/`](papers/) and [`erratum/`](erratum/) — Clean standalone companion papers (`Pavliuk_2026_*.pdf`, `v5.0.0`–`v6.1.0` / `v1.0.0`–`v1.1.0`) and Experimentum Crucis 1 erratum archive mapped to their Permanent Zenodo Concept DOIs.
- [`Covariant_Model_F_Complete_Benchmark/`](Covariant_Model_F_Complete_Benchmark/) — Standalone all-scales covariant IR $Q_D$ Phase Medium precision cosmology & galaxy dynamics benchmark (`v1.1.0`, Concept DOI [`10.5281/zenodo.24788213`](https://doi.org/10.5281/zenodo.24788213)).
- [`Cosmological_Horizon_QCD_Topological_Depletion/`](Cosmological_Horizon_QCD_Topological_Depletion/) — Cosmological horizon vacuum energy from non-perturbative 4D $SU(3)$ topological depletion: Chern-Simons 3-form mechanism, live FP64 GPU 3-spacing continuum lattice study, chiral EFT & DESI DR2 confrontation (`v1.0.0`, 24 archival files — Concept DOI [`10.5281/zenodo.25043319`](https://doi.org/10.5281/zenodo.25043319)).
- [`SU3_4D_Voronoi_Delaunay_Convex_Bootstrap/`](SU3_4D_Voronoi_Delaunay_Convex_Bootstrap/) — Dual-certified 0%-MC, 0%-sampling 30-digit `mpmath.iv` convex bootstrap, uniform strong-coupling infinite-volume spectral gaps (`beta <= 0.5868` at Hodge equipartition `xi_*`, `E_BCC(eps)`), curved-DEC emergent gravity sign flip (`G_bare = 0 -> G_ind > 0`: Full SM `+0.038`, SM+`3nu_R` `+0.521`), and 3D-isotropically curved 4D regular 600-cell `S^3 x S^1` certification (`v1.0.0`, 41 pp., 6 figures, 12 tables, 18/18 checks — Concept DOI [`10.5281/zenodo.25141157`](https://doi.org/10.5281/zenodo.25141157)).
- [`Formal_Lean4_Verification/`](Formal_Lean4_Verification/) — Standalone zero-dependency **Lean 4.36.0** formal verification suite (`import Std`, `0 sorry`, `0` custom axioms): **77 universal symbolic theorems** ([`UPD_Monograph_Formal_Proofs.lean`](Formal_Lean4_Verification/UPD_Monograph_Formal_Proofs.lean)) plus **35 programmatic `ExactQ` JSON threshold-consistency ledger theorems / 767 exact rational checks** (`33/35` zero-axiom kernel reductions; [`UPD_Monograph_All_Calculations_Ledger.lean`](Formal_Lean4_Verification/UPD_Monograph_All_Calculations_Ledger.lean)) bridged to `Rat` across all 11 Chapters, 42 live JSON datasets, 4D Voronoi-Delaunay Dual-IV (`10.5281/zenodo.25141157`), exact $A_4$ Strong CP syzygy (Theorem 9.7), and Closed-Contour Casimir Effect.

## Reproducibility Quick Start
```bash
pip install -r requirements.txt
python -I formula_library/test_formulas.py
python -I run_all.py --quick --figures
```
To compile the 478-page Research Treatise from source:
```bash
cd monograph/latex_source
tectonic Unified_Phase_Dynamics_Treatise_EN.tex
```
To run all 14 Single-Action verification suites:
```bash
cd Single_Action_Emergent_Gravity
python code/run_all_verifications.py
```
To include the full ~10-minute 4D $SU(3)$ lattice heat-bath Monte Carlo sweep in Chapter 3, run `python -I run_all.py --full --figures`.

To kernel-verify all 127 Lean 4.36.0 theorems and 767 JSON threshold-consistency checks (zero dependencies, ~50 s):
```bash
cd Formal_Lean4_Verification
lean UPD_Monograph_Formal_Proofs.lean
lean UPD_Monograph_All_Calculations_Ledger.lean
```

## Companion Publications (Permanent Zenodo Concept DOIs)
| # | Topic | Local PDF | Permanent Concept DOI |
|---:|---|---|---|
| 00 | **Research Treatise (`v2.9.0`, 478 pp., 11 Chapters, 58 Figures) + 7-p. Synthesis Letter** | [PDF](monograph/Unified_Phase_Dynamics_of_Feynman_Path_Contours.pdf) | [`10.5281/zenodo.24747001`](https://doi.org/10.5281/zenodo.24747001) |
| SA | **Single-Action Emergent Gravity (`v2.4.0`, 43 pp., 23 Figures, 14 Verifiers)** | [PDF](Single_Action_Emergent_Gravity/Pavliuk_2026_Single_Action_Emergent_Gravity.pdf) | [`10.5281/zenodo.24799502`](https://doi.org/10.5281/zenodo.24799502) |
| 01 | Universal Emergent Gravitation, Fakeon 2-Loop Finiteness & WEP/SEP (`v5.3.0`) | [PDF](Universal_Emergent_Gravitation/Pavliuk_2026_Universal_Emergent_Gravitation.pdf) | [`10.5281/zenodo.24348874`](https://doi.org/10.5281/zenodo.24348874) |
| 02 | Constructive Loop-Space Measure & 4D SU(3) Mass Spectrum on R^4 (`v5.1.0`) | [PDF](papers/05_p02_yang_mills_r4/Pavliuk_2026_Yang_Mills_R4.pdf) | [`10.5281/zenodo.24315867`](https://doi.org/10.5281/zenodo.24315867) |
| 03 | 4D Foliated Voronoi-Delaunay SU(3) Gauge Dynamics (`v5.1.0`) | [PDF](papers/06_p20_voronoi_4d_gauge/Pavliuk_2026_Voronoi_4D_Gauge.pdf) | [`10.5281/zenodo.24500936`](https://doi.org/10.5281/zenodo.24500936) |
| 04 | Yang-Mills Mass Gap & OS2 Benchmarks on 156-Qubit IBM Hardware (`v5.0.0`) | [PDF](papers/07_p29_ibm_quantum_hardware/Pavliuk_2026_IBM_Quantum_Hardware.pdf) | [`10.5281/zenodo.24561412`](https://doi.org/10.5281/zenodo.24561412) |
| 05 | SPARC 175-Galaxy RAR & Covariant IR Q_D Phase Medium (`v5.1.0`) | [PDF](papers/09_p08_sparc_galaxies_rar/Pavliuk_2026_SPARC_Galaxies_RAR.pdf) | [`10.5281/zenodo.24293023`](https://doi.org/10.5281/zenodo.24293023) |
| 06 | Gaia DR4 All-Sky Wide Binaries (<250 pc), Galactic EFE & Local Tidal Screening (`v6.1.0`) | [PDF](papers/10_p09_gaia_wide_binaries/Pavliuk_2026_Gaia_Wide_Binaries.pdf) | [`10.5281/zenodo.24496118`](https://doi.org/10.5281/zenodo.24496118) |
| 07 | Bullet Cluster & Relativistic Lensing in IR Q_D Phase Medium (`v5.1.0`) | [PDF](papers/11_p10_relativistic_lensing/Pavliuk_2026_Relativistic_Lensing.pdf) | [`10.5281/zenodo.24293793`](https://doi.org/10.5281/zenodo.24293793) |
| 08 | CMB Acoustic Peaks & Causal Two-Mode IR Phase Medium (`v5.0.0`) | [PDF](papers/12_p11_cmb_perturbations/Pavliuk_2026_CMB_Perturbations.pdf) | [`10.5281/zenodo.24301701`](https://doi.org/10.5281/zenodo.24301701) |
| 09 | Primordial Inflation from Conformal Phase Curvature (`v5.1.0`) | [PDF](papers/13_p16_primordial_inflation/Pavliuk_2026_Primordial_Inflation.pdf) | [`10.5281/zenodo.24338709`](https://doi.org/10.5281/zenodo.24338709) |
| 10 | Cosmological Constant, Unimodular Decoupling & DESI DR2 (`v5.1.0`) | [PDF](papers/08_p15_cosmological_constant/Pavliuk_2026_Cosmological_Constant.pdf) | [`10.5281/zenodo.24338193`](https://doi.org/10.5281/zenodo.24338193) |
| 11 | Regular Black Holes, Closure III-SE & Unitary Page Curve (`v5.1.0`) | [PDF](papers/04_p04_regular_black_holes/Pavliuk_2026_Regular_Black_Holes.pdf) | [`10.5281/zenodo.24312841`](https://doi.org/10.5281/zenodo.24312841) |
| 12 | Neutrino Mass Spectrum, Unified Seesaw & A4-Vortex PMNS Mixing (`v5.1.0`) | [PDF](papers/14_p26_neutrino_mass_spectrum/Pavliuk_2026_Neutrino_Mass_Spectrum.pdf) | [`10.5281/zenodo.24445777`](https://doi.org/10.5281/zenodo.24445777) |
| 13 | Experimentum Crucis 1: Meissner-Trap Flux Dynamics, Seven-Bound Audit & Unshielded 8 μm 208Pb QGEM (`v6.1.0`) | [PDF](erratum/p06_experimentum_crucis_1/Pavliuk_2026_Experimentum_Crucis_1.pdf) | [`10.5281/zenodo.24339964`](https://doi.org/10.5281/zenodo.24339964) |
| 14 | Quantum Entanglement, Cosmic Bell & Channel III / QGEM Cutoff (`v5.0.0`) | [PDF](papers/15_p28_bell_entanglement/Pavliuk_2026_Bell_Entanglement.pdf) | [`10.5281/zenodo.24553270`](https://doi.org/10.5281/zenodo.24553270) |
| 15 | Quantum Galileo & Equivalence Principles (`v5.0.0`) | [PDF](papers/03_p07_quantum_galileo_wep/Pavliuk_2026_Quantum_Galileo_WEP.pdf) | [`10.5281/zenodo.24408030`](https://doi.org/10.5281/zenodo.24408030) |
| 16 | First-Principles Weyl Tidal Coherence, Deep Gaia DR4 ($G<21$) & WDS Speckle Audit, and Multi-Model Gravity Comparison (`v1.1.0`) | [PDF](papers/16_p30_tidal_coherence_gaia_dr4/Pavliuk_2026_Tidal_Coherence_Gaia_DR4_Models.pdf) | [`10.5281/zenodo.24885830`](https://doi.org/10.5281/zenodo.24885830) |
| 17 | Covariant IR Q_D Phase Medium Across All Scales: SPARC, DESI DR2, 3D-PM & CMB Lensing (`v1.1.0`) | [PDF](Covariant_Model_F_Complete_Benchmark/Pavliuk_2026_Covariant_Model_F_Complete_Benchmark.pdf) | [`10.5281/zenodo.24788213`](https://doi.org/10.5281/zenodo.24788213) |
| 18 | 4D SU(3) Balaban Crossover Window & Live 156-Qubit IBM Heron r2 (`v1.0.0`, [Portal](https://hrpavliuk-byte.github.io/SU3-Balaban-Crossover-Window-IBM-Quantum/)) | — | [`10.5281/zenodo.24665738`](https://doi.org/10.5281/zenodo.24665738) |
| 19 | **Dual-Certified 4D SU(3) Voronoi-Delaunay Convex Bootstrap, Uniform Strong-Coupling Spectral Gaps & Curved-DEC Emergent Gravity (`v1.0.0`, 41 pp., 0% MC, 0% sampling, 18/18 checks)** | [PDF](SU3_4D_Voronoi_Delaunay_Convex_Bootstrap/manuscript/Certified_4D_SU3_Voronoi_Delaunay_Bootstrap.pdf) | [`10.5281/zenodo.25141157`](https://doi.org/10.5281/zenodo.25141157) |
| 20 | **Cosmological Horizon Vacuum Energy from Non-Perturbative 4D SU(3) Topological Depletion: Chern-Simons 3-Form Mechanism, 3-Spacing Lattice Study, Chiral EFT & DESI DR2 (`v1.0.0`)** | [PDF](Cosmological_Horizon_QCD_Topological_Depletion/Pavliuk_2026_Cosmological_Horizon_QCD_Topological_Depletion.pdf) | [`10.5281/zenodo.25043319`](https://doi.org/10.5281/zenodo.25043319) |
| 21 | Unified 3D Vacuum-Capacity Wave Gravitation & Continuum Framework (`VCWG v2.5.0`, alternative 3D mathematical perspective; archival restricted-files deposit) | — | [`10.5281/zenodo.24966404`](https://doi.org/10.5281/zenodo.24966404) |

## What Is New in Release v2.9.0 (2026-12-20)

- **Two-Field Single-Metric Action $S_{\mathrm{UPD}}^{\star}$:** Separates the Khronon foliation scalar $\Theta_{\mathrm{Kh}}$ ($\lambda = 10^{-3}, \beta = 0$) from the shift-symmetric dust condensate $\Theta_{\mathrm{dust}}$, removing the sub-horizon single-field tachyon ($\gamma_{\max} \approx 34.3 H_0$) of the retired single-field $S_{\mathrm{UPD}}'$.
- **Analytic Rational Tidal Screen $\mathcal{S}_{\mathrm{rat}}(\omega_a^4) = (1 + \omega_a^4/\omega_*^4)^{-1}$:** Replaces the non-analytic Gaussian cusp with a $C^\infty$ GW-blind Khronon tidal screen ($\omega_* = 3.11\times 10^{-13}\,\mathrm{s}^{-1}$ [$68\%$ CI $1.21\text{--}6.29\times 10^{-13}$], $R_{\mathrm{scr}}(1\,M_\odot) = 10.02\,\mathrm{kAU}$ [$6.26\text{--}18.77$], $M^{1/3}$ ratio $1.5874$, exact solar-system EFE quadrupole $Q_2 = +7.16\times 10^{-28}\,\mathrm{s}^{-2}$ / $-0.76\sigma$ vs. Cassini).
- **Self-Consistent $H_0 = 69.01\,\mathrm{km\,s^{-1}\,Mpc^{-1}}$ ($a_0 = 1.067\times 10^{-10}\,\mathrm{m\,s^{-2}}$):** Improves SPARC 2,700-point RAR to $0.1333\,\mathrm{dex}$ (BTFR $0.0758\,\mathrm{dex}$), establishes converged $32^3/64^3/128^3$ PM $S_8 = 0.826 \pm 0.005$ (explicitly conditional on the pressureless $c_s \approx 0$ CAMB closure), and documents the open Lagrangian $\cosh$-dust Ly-$\alpha$/JWST vs. BTFR trilemma alongside conditional Ashoke Sen $c_{\log}$ and open radiative LIV / UHECR Cherenkov frontiers.
- **4D Cell-Occupancy / Saturation Filter Synthesis:** Clarifies $F_{\mathrm{LW}}^{(2)}(k^2) = (1 + s_{\min}^2 k^4)^{-2}$ as the UV saturation response of an elementary 4D Voronoi cell (quantized via Anselmi's average-continuation contour rule without asymptotic particles; OS2 ensured by the discrete physical floor rather than $F_{\mathrm{LW}}^{(2)}$).
- **Expanded Lean 4.36.0 Verification:** Upgraded from 112 to **127 audited theorems** (`88` universal symbolic + `39` ExactQ ledger declarations checking `888` assertions across `42` live JSON datasets, `0 sorry`, `0` custom axioms).
