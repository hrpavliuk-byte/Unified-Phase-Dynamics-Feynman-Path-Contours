# Unified Phase Dynamics of Feynman Path Contours — Branch 4 Grand Synthesis (`v5.2.0-B4`)

[![Core Monograph DOI](https://img.shields.io/badge/Core%20Monograph%20DOI-10.5281%2Fzenodo.24226129-blue)](https://doi.org/10.5281/zenodo.24226129)
[![ORCID](https://img.shields.io/badge/ORCID-0009--0000--0899--3463-green)](https://orcid.org/0009-0000-0899-3463)
[![Release v5.2.0-B4](https://img.shields.io/badge/Release-v5.2.0--B4-1b7a46)](https://github.com/hrpavliuk-byte/Unified-Phase-Dynamics-Feynman-Path-Contours/releases/tag/v5.2.0-B4)
[![License: CC BY 4.0](https://img.shields.io/badge/License-CC%20BY%204.0-lightgrey.svg)](https://creativecommons.org/licenses/by/4.0/)

**Author:** H. Pavliuk (Hryhorii Pavliuk, Independent Researcher)  
**Core Monograph Permanent Concept DOI:** [`10.5281/zenodo.24226129`](https://doi.org/10.5281/zenodo.24226129) (`v5.2.0-B4`)  
**Reproducibility Standard:** Every quantitative result, figure, and LaTeX macro is generated deterministically under `python -I` from self-contained verification scripts with SHA-256 manifests and explicit epistemic tags (`[AXIOM]`, `[DERIVED]`, `[INPUT]`, `[MODEL]`, `[POSTULATE]`, `[NO-GO]`, `[OPEN]`).

---

## Key Verified Results of the Branch 4 Grand Synthesis

1. **Unified UV-Regulator Hierarchy (`P00`, `P03`, `P02`, `P20`):** The primary non-perturbative UV regulator is the physical 3D vacuum-depletion floor $\varepsilon_{\mathrm{vac}} = \varepsilon_0 - \rho_{\mathrm{eff}} \ge 0$ at $a_{\min} = r_0 = 2\ell_P$ ($\mu_{\mathrm{floor}} = M_{\mathrm{Pl}}/2 = 6.104\times 10^{18}\,\mathrm{GeV}$), preserving strict OS2 positivity without ghosts (and statistical $SO(4)$ Lorentz invariance on 4D Voronoi-Delaunay complexes) while fixing $G$ (`err 0`) and $\hbar$ (`2.03e-16`). Below the floor ($E < \mu_{\mathrm{floor}}$), the perturbative continuum fakeon propagator $G_{\mathrm{LW}}^{(2)}(k)$ ($M_{\mathrm{UV}} = \sqrt{48}\,M_{\mathrm{Pl}} = 8.459\times 10^{19}\,\mathrm{GeV}$) delivers all-loop UV finiteness, exact $2\to 2$ optical-theorem unitarity, and UV-finite 1-loop quantum WEP ($|\delta\eta_{\mathrm{WEP}}^{(1\mathrm{L})}| < 10^{-16}$), with its fakeon poles shielded above the physical floor by the exact factor $M_{\mathrm{UV}}/\mu_{\mathrm{floor}} = 8\sqrt{3} \approx 13.86$.
2. **Tier-1 Cosmology & Dark Sector Without $\Lambda$ or WIMPs (`P15`, `P08`, `P09`, `P10`, `P11`):** Zero-shape-parameter Buchert-Wiltshire void-wall relaxation ($\Omega_\Lambda^{\mathrm{bare}} \equiv 0$, SDSS $f_{v0} = 0.785$) beats flat $\Lambda\mathrm{CDM}$ on 13-bin DESI DR2 BAO by **$\Delta\chi^2 = -15.92$** ($\chi^2_{13} = 9.99$ vs. `25.91`, $w_0 = -0.823$, CMB $+0.32\sigma$). A 3D Bose-Einstein condensate mode ($m_{\mathrm{mode}} = 11.848\,\mathrm{eV}$ fixed by $v_{\mathrm{crit}} = 500\,\mathrm{km/s}$) unifies SPARC RAR (`0.1337 dex`), Gaia/Cassini tidal screening ($R_{\mathrm{scr}} = 26.4\,\mathrm{kAU}$, $-1.00\sigma$), Bullet Cluster normal-phase wave-inertia ($\sigma/m \equiv 0$, $T/T_c = 7.29$), and cold misalignment ($c_s^2 = 8.67\times 10^{-58}$, 6-peak Planck CMB).
3. **Non-Singular Strong Gravity & 4D $SU(3)_c$ Gauge Dynamics (`P04`, `P02`, `P20`, `P29`):** Closure III-SE constructs a $C^\infty$ triple-root inner horizon ($\kappa_- = 2.66\times 10^{-15} \to 0$) satisfying WEC + NEC + DEC everywhere while shutting off Cauchy mass inflation (`1.00` vs. $2.78\times 10^{14}$). Pure 4D $SU(3)_c$ exhibits a smooth Balaban-Tomboulis crossover ($C_V = 6.02$ at $\beta_c = 5.49$, Necco-Sommer `4.14%` RMS), $71\times$ Voronoi $SO(4)$ isotropy suppression, and live 156-qubit IBM Heron r2 verification (`70` circuits, `286,720` shots, $43\text{--}59\sigma$ spectral gap, $-44.2\sigma$ OS2 ghost control).
4. **Early Universe, Neutrinos & Local Quantum Correlations (`P16`, `P26`, `P28`):** Critical-boundary $\xi R\chi^2$ inflation (`16B`) reproduces Starobinsky observables ($n_s = 0.96498$, $r = 0.00350$) with $\Lambda_{U,\mathrm{vac}}/H_{\mathrm{inf}} = 351\times\text{--}3{,}508\times$; $A_4$-vortex PMNS matches all 3 NuFIT 5.3 angles to $\le 0.00\sigma$ with $\sum m_\nu = 61.31\,\mathrm{meV}$ (`4.09 sigma` Euclid+CMB-S4); and local ($v \le c_0$) Two-Boundary timeless Bell achieves $S = 2\sqrt{2}$ with exact no-signaling (`2.2e-16`) and `0.000` quasar DPI loss.

---

## Core Top-15 Flagship Publication Programme

| # | Pillar | Directory | Permanent Concept DOI | Version | Macros | EN pp | Summary |
| :---: | :--- | :--- | :--- | :---: | :---: | :---: | :--- |
| **01** | I. Foundations & Synthesis | [`p00_core_monograph`](papers/01_p00_core_monograph/) | [`10.5281/zenodo.24226129`](https://doi.org/10.5281/zenodo.24226129) | `v5.2.0-B4` | 124 | 12 | Core Monograph: Grand Synthesis of All 29 Companions, UV-Regulator Hierarchy (r_0=2 l_P + 8*sqrt(3)), and 27/27 Live Audits |
| **02** | I. Foundations & Synthesis | [`p03_emergent_gravitation`](papers/02_p03_emergent_gravitation/) | [`10.5281/zenodo.24348874`](https://doi.org/10.5281/zenodo.24348874) | `v4.2.0-B4` | 44 | 8 | Emergent Gravitation: 2-Loop Goroff-Sagnotti=0, 2->2 Scattering, Optical Theorem, TEGR Bridge & Comparison vs Partanen-Tulkki (2025) |
| **03** | I. Foundations & Synthesis | [`p07_quantum_galileo_wep`](papers/03_p07_quantum_galileo_wep/) | [`10.5281/zenodo.24408030`](https://doi.org/10.5281/zenodo.24408030) | `v4.2.0-B4` | 42 | 6 | Quantum Galileo & WEP/SEP: UV-Finite 1-Loop Ward Proof (|d eta^(1L)| < 10^-16), Spin(3,1) Soldering & 5-Experiment Audit |
| **04** | II. Non-Singular Strong Gravity | [`p04_regular_black_holes`](papers/04_p04_regular_black_holes/) | [`10.5281/zenodo.24312841`](https://doi.org/10.5281/zenodo.24312841) | `v4.2.0-B4` | 52 | 7 | Regular Black Holes (Closure III-SE): C^infty Triple-Root Core (kappa_- === 0, WEC+NEC+DEC), Cauchy Mass-Inflation Closure & Page Curve |
| **05** | III. 4D SU(3) YM & Hardware | [`p02_yang_mills_r4`](papers/05_p02_yang_mills_r4/) | [`10.5281/zenodo.24315867`](https://doi.org/10.5281/zenodo.24315867) | `v4.2.0-B4` | 44 | 11 | 4D SU(3) Yang-Mills on R^4: Physical UV Floor a_min=r_0 (64.1 MK Steps), Balaban-Tomboulis Crossover & Glueball Spectrum |
| **06** | III. 4D SU(3) YM & Hardware | [`p20_voronoi_4d_gauge`](papers/06_p20_voronoi_4d_gauge/) | [`10.5281/zenodo.24500936`](https://doi.org/10.5281/zenodo.24500936) | `v4.2.0-B4` | 44 | 7 | 4D Foliated Voronoi-Delaunay SU(3) Gauge Theory: 71x SO(4) Isotropy, Exact Weyl OS2 & Necco-Sommer Scaling (4.14% RMS) |
| **07** | III. 4D SU(3) YM & Hardware | [`p29_ibm_quantum_hardware`](papers/07_p29_ibm_quantum_hardware/) | [`10.5281/zenodo.24561412`](https://doi.org/10.5281/zenodo.24561412) | `v4.0.0-B4` | 35 | 9 | 156-Qubit IBM Quantum Hardware (ibm_marrakesh & ibm_fez): 286,720 Shots, 43-59 sigma Spectral Gap & -44.2 sigma OS2 Control |
| **08** | IV. Tier-1 Cosmology & BEC | [`p15_cosmological_constant`](papers/08_p15_cosmological_constant/) | [`10.5281/zenodo.24338193`](https://doi.org/10.5281/zenodo.24338193) | `v4.2.0-B4` | 56 | 8 | Zero-Lambda Buchert-Wiltshire Void-Wall Relaxation: 0 Free DE Shape Params, DESI DR2 Delta chi^2 = -15.92 (w_0=-0.823, CMB +0.32 sigma) |
| **09** | IV. Tier-1 Cosmology & BEC | [`p08_sparc_galaxies_rar`](papers/09_p08_sparc_galaxies_rar/) | [`10.5281/zenodo.24293023`](https://doi.org/10.5281/zenodo.24293023) | `v4.2.0-B4` | 47 | 12 | SPARC 175-Galaxy RAR (0.1337 dex), Exact 3D BEC Mode Mass (11.848 eV), ADM/WDM No-Go & Tidal Screening (R_scr = 26.4 kAU) |
| **10** | IV. Tier-1 Cosmology & BEC | [`p09_gaia_wide_binaries`](papers/10_p09_gaia_wide_binaries/) | [`10.5281/zenodo.24496118`](https://doi.org/10.5281/zenodo.24496118) | `v4.0.0-B4` | 32 | 7 | Gaia DR3/DR4 Wide Binaries, Galactic External Field Effect & Solar Cassini Screening (-1.00 sigma vs Unscreened +5.84 sigma) |
| **11** | IV. Tier-1 Cosmology & BEC | [`p10_relativistic_lensing`](papers/11_p10_relativistic_lensing/) | [`10.5281/zenodo.24293793`](https://doi.org/10.5281/zenodo.24293793) | `v4.2.0-B4` | 45 | 7 | Bullet Cluster & Relativistic Lensing: Pure RAR No-Go (-4.04 sigma) vs Normal-Phase 3D Wave-Inertia (v_crit=500 km/s, sigma/m === 0) |
| **12** | IV. Tier-1 Cosmology & BEC | [`p11_cmb_perturbations`](papers/12_p11_cmb_perturbations/) | [`10.5281/zenodo.24301701`](https://doi.org/10.5281/zenodo.24301701) | `v4.2.0-B4` | 51 | 8 | 6-Peak CMB Boltzmann & Cold Misalignment: c_s^2 = 8.67e-58, CAMB TT/EE (0.42%/0.58%), Omega_wave/Omega_b = 5.364 at phi_i = 10^11.52 GeV |
| **13** | V. Early Universe, Flavor & QM | [`p16_primordial_inflation`](papers/13_p16_primordial_inflation/) | [`10.5281/zenodo.24338709`](https://doi.org/10.5281/zenodo.24338709) | `v4.1.0-B4` | 54 | 10 | Primordial Inflation: Critical-Boundary xi R chi^2 Closure (n_s=0.96498, r=0.00350, Lambda_U/H_inf = 351x-3508x) |
| **14** | V. Early Universe, Flavor & QM | [`p26_neutrino_mass_spectrum`](papers/14_p26_neutrino_mass_spectrum/) | [`10.5281/zenodo.24445777`](https://doi.org/10.5281/zenodo.24445777) | `v4.2.0-B4` | 61 | 7 | Neutrino Spectrum & A4-Vortex PMNS: Exact Mixing (<= 0.00 sigma), Unified P16+P25 Seesaw & Sum m_nu = 61.31 meV (4.09 sigma Euclid+S4) |
| **15** | V. Early Universe, Flavor & QM | [`p28_bell_entanglement`](papers/15_p28_bell_entanglement/) | [`10.5281/zenodo.24553270`](https://doi.org/10.5281/zenodo.24553270) | `v4.2.0-B4` | 45 | 8 | Local (v <= c_0) Two-Boundary Timeless Bell: Exact S = 2 sqrt(2), No-Signaling 2.2e-16, 0.000 Quasar DPI Loss & Beltrami Helicity |

---

## Erratum & Tier-2 Reframing Record (Not Promoted as Tier-1 Flagship)

| Directory | Permanent Concept DOI | Version | Macros | EN pp | Scope |
| :--- | :--- | :---: | :---: | :---: | :--- |
| [`erratum/p06_experimentum_crucis_1`](erratum/p06_experimentum_crucis_1/) | [`10.5281/zenodo.24339964`](https://doi.org/10.5281/zenodo.24339964) | `v4.2.0-B4` | 50 | 7 | Erratum & Tier-2 Reframing Only (supersedes legacy 1000x mass typo & point-mass r_loc formula on 10.5281/zenodo.24339964; adds XENONnT 7th bound & 2026 TRL) |

---

<details>
<summary><strong>Supplementary Technical Notes & Archival Consistency Checks (14 Companion Volumes Synthesized in P00)</strong></summary>

All 14 archival technical checks below are verified (`PASS`) and live-aggregated inside the Core Monograph `P00 v5.2.0-B4` (`27/27` cross-paper assertions), and are kept frozen as supplementary consistency notes rather than promoted as separate flagship papers.

| Companion | Permanent Concept DOI | Macros | QA | Disposition |
| :--- | :--- | :---: | :---: | :--- |
| `p01_master_functional` | Consolidated in [`P00`](https://doi.org/10.5281/zenodo.24226129) | 44 | **PASS** | Synthesized in P00 (Ch. 1-2) & P03 (avoids triple UV-foundation duplication) |
| `p05_qnm_gw_echoes` | Consolidated in [`P00`](https://doi.org/10.5281/zenodo.24226129) | 47 | **PASS** | Technical companion to P04 Closure III-SE; key results summarized in P00 & P04 |
| `p12_jwst_highz_galaxies` | Consolidated in [`P00`](https://doi.org/10.5281/zenodo.24226129) | 31 | **PASS** | Model-dependent star-formation efficiency; summarized in P00 |
| `p13_hubble_tension_kbc` | Consolidated in [`P00`](https://doi.org/10.5281/zenodo.24226129) | 31 | **PASS** | Secondary void-kinematics note supporting P15; summarized in P00 |
| `p14_s8_cosmic_shear` | Consolidated in [`P00`](https://doi.org/10.5281/zenodo.24226129) | 32 | **PASS** | Direct corollary of P11 Jeans screening scale; summarized in P00 |
| `p17_pbh_nanograv_sgwb` | Consolidated in [`P00`](https://doi.org/10.5281/zenodo.24226129) | 53 | **PASS** | Honest QCD domain-wall no-go & open dark 1st-order barrier; summarized in P00 |
| `p18_bbn_lithium` | Consolidated in [`P00`](https://doi.org/10.5281/zenodo.24226129) | 46 | **PASS** | GR-exact BBN consistency check + stellar diffusion Korn+ 2006; summarized in P00 |
| `p19_nuclear_eos_ns` | Consolidated in [`P00`](https://doi.org/10.5281/zenodo.24226129) | 31 | **PASS** | Standard SLy/APR4 NICER/GW170817 consistency check; summarized in P00 |
| `p21_voronoi_3d_mass_gap` | Consolidated in [`P00`](https://doi.org/10.5281/zenodo.24226129) | 35 | **PASS** | Subsumed by stronger 4D Foliated Voronoi paper P20 |
| `p22_hadronic_nucleon_mass` | Consolidated in [`P00`](https://doi.org/10.5281/zenodo.24226129) | 34 | **PASS** | Phenomenological Y-junction flux-tube check; summarized in P00 |
| `p23_electroweak_higgs` | Consolidated in [`P00`](https://doi.org/10.5281/zenodo.24226129) | 82 | **PASS** | 3D vortex/hopfion flavor & 4-way 10^11 GeV convergence synthesized in P00; 2-loop hierarchy residual remains [OPEN] |
| `p24_strong_cp_problem` | Consolidated in [`P00`](https://doi.org/10.5281/zenodo.24226129) | 38 | **PASS** | 4x4 boundary Nelson-Barr closure (BSM vector-like quark postulate); synthesized in P00 |
| `p25_primordial_baryogenesis` | Consolidated in [`P00`](https://doi.org/10.5281/zenodo.24226129) | 39 | **PASS** | Moving-wall & N1 leptogenesis bridge integrated via P26 & synthesized in P00 |
| `p27_muon_g2_leptons` | Consolidated in [`P00`](https://doi.org/10.5281/zenodo.24226129) | 31 | **PASS** | Null UV shift check aligned with Fermilab/WP25 2025 resolution; summarized in P00 |

</details>

---

## Reproducibility & Citation

Run any standalone verification engine inside its paper folder using isolated Python (`python -I`):

```bash
python -I papers/01_p00_core_monograph/code/verify_p00_core_monograph.py
```

Complete BibTeX citations (Permanent Concept DOIs only) are provided in [`REFERENCES_TOP15.bib`](REFERENCES_TOP15.bib) and [`CITATION.cff`](CITATION.cff).
