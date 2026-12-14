# Unified Phase Dynamics of Feynman Path Contours — Research Treatise (`monograph/`)

- **Version:** `v2.8.3` (2026-12-14)
- **Permanent Concept DOI:** [`10.5281/zenodo.24747001`](https://doi.org/10.5281/zenodo.24747001)
- **Author:** H. Pavliuk (Hryhorii Pavliuk, Independent Researcher, [ORCID: 0009-0000-0899-3463](https://orcid.org/0009-0000-0899-3463))
- **Compiled Treatise PDF:** [`Unified_Phase_Dynamics_of_Feynman_Path_Contours.pdf`](Unified_Phase_Dynamics_of_Feynman_Path_Contours.pdf) (457 pages, 5 parts, 11 chapters, 2 appendices, 58 figures, 398 unique external references)
- **Standalone Synthesis Letter:** [`journal_letter/UPD_Quantized_Emergent_Geometry_Letter_EN.pdf`](journal_letter/UPD_Quantized_Emergent_Geometry_Letter_EN.pdf) (7 pages, auto-synced with `numbers_v27.tex`) and unpacked [`journal_letter/UPD_Quantized_Emergent_Geometry_Letter_EN.tex`](journal_letter/UPD_Quantized_Emergent_Geometry_Letter_EN.tex)
- **Unpacked LaTeX Source:** [`latex_source/`](latex_source/) (`Unified_Phase_Dynamics_Treatise_EN.tex`, `treatise_preamble_en.tex`, `frontmatter_en.tex`, `master_bib_en.tex`, `chapters/`, `numbers/` [16 programmatic macro ledgers including `numbers_v27.tex` and `numbers_ym_loop_r0.tex`], `figures/` [58 300-DPI figures], `BUILD_README.txt`)
- **Formal Lean 4.36.0 Verification:** [`../Formal_Lean4_Verification/`](../Formal_Lean4_Verification/) (112 audited theorems: 77 universal symbolic + 35 programmatic `ExactQ` JSON threshold-consistency ledgers / 767 exact checks across 38 live JSONs, `33/35` zero-axiom, `import Std` only, `0 sorry`, `0` warnings)
- **Formula Library & Verification Suites:** [`../formula_library/`](../formula_library/), [`../simulations/`](../simulations/), [`../data/`](../data/), and [`../verification/`](../verification/) (including all `verify_v26_*`, `verify_v27_*`, `verify_v28_*`, `verify_ym_loop_r0_bridge.py`, `generate_numbers_v27.py`, and the FP64 OpenCL GPU 4D $SU(3)$ Tolman deconfinement suite)

## Build from Source

```bash
cd monograph/latex_source
tectonic Unified_Phase_Dynamics_Treatise_EN.tex
```

To compile the standalone 7-page Synthesis Letter:

```bash
cd monograph/journal_letter
tectonic UPD_Quantized_Emergent_Geometry_Letter_EN.tex
```
