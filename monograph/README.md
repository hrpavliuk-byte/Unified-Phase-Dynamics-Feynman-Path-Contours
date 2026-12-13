# Unified Phase Dynamics of Feynman Path Contours — Research Treatise (`monograph/`)

- **Version:** `v2.6.0` (2026-12-13)
- **Permanent Concept DOI:** [`10.5281/zenodo.24747001`](https://doi.org/10.5281/zenodo.24747001)
- **Author:** H. Pavliuk (Hryhorii Pavliuk, Independent Researcher, [ORCID: 0009-0000-0899-3463](https://orcid.org/0009-0000-0899-3463))
- **Compiled Treatise PDF:** [`Unified_Phase_Dynamics_of_Feynman_Path_Contours.pdf`](Unified_Phase_Dynamics_of_Feynman_Path_Contours.pdf) (436 pages, 5 parts, 11 chapters, 2 appendices, 49 figures, 398 unique external references)
- **Unpacked LaTeX Source:** [`latex_source/`](latex_source/) (`Unified_Phase_Dynamics_Treatise_EN.tex`, `treatise_preamble_en.tex`, `frontmatter_en.tex`, `master_bib_en.tex`, `chapters/`, `numbers/` [14 programmatic macro ledgers including `numbers_v26.tex`], `figures/` [49 300-DPI figures], `BUILD_README.txt`)
- **Formal Lean 4.36.0 Verification:** [`../Formal_Lean4_Verification/`](../Formal_Lean4_Verification/) (91 audited theorems: 66 universal symbolic + 25 programmatic `ExactQ` JSON threshold-consistency ledgers / 574 exact checks, `23/25` zero-axiom, `import Std` only, `0 sorry`, `0` warnings)
- **Formula Library & Verification Suites:** [`../formula_library/`](../formula_library/), [`../simulations/`](../simulations/), [`../data/`](../data/), and [`../verification/`](../verification/) (including `verify_v26_yjunction_repulsion_tov.py`, `verify_v26_so10_camb_lowell.py`, `verify_v26_dynamical_collapse_core.py`, `generate_numbers_v26.py`, and the FP64 OpenCL GPU 4D $SU(3)$ Tolman deconfinement suite)

## Build from Source

```bash
cd monograph/latex_source
tectonic Unified_Phase_Dynamics_Treatise_EN.tex
```
