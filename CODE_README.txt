Unified Phase Dynamics of Feynman Path Contours — Research Treatise (v2.2.1)
Formula Library, Datasets and Numerical Computation Suites
===========================================================================

Author:  Hryhorii Pavliuk (H. Pavliuk), Independent Researcher, ORCID 0009-0000-0899-3463
DOI:     https://doi.org/10.5281/zenodo.24747001
License: Creative Commons Attribution 4.0 International (CC-BY-4.0)

Contents
  formula_library/  Importable Python equation library (upd_formulas.py), unit tests
                    (test_formulas.py), Markdown reference (FORMULAS_REFERENCE.md),
                    and machine-readable JSON catalog (formulas_catalog.json).
  simulations/      Standalone verification and figure scripts for Chapters 1-11.
  data/             Portable input datasets (SPARC 175, Gaia DR3, CMB, lensing,
                    IBM Quantum SU(3), nuclear/hadronic JSONs), numeric TeX tables,
                    and reference outputs under data/reference_outputs/.
  run_all.py        Unified master runner (--quick default, --full for 4D SU(3) MC,
                    --figures to generate all 15 diagnostic PNG plots).

Quick Start
  pip install -r requirements.txt
  python -I formula_library/test_formulas.py
  python -I run_all.py --quick --figures

Optional Full 4D SU(3) Monte Carlo
  python -I simulations/ch03_yang_mills_crossover.py    (approx. 10 min on 4 cores)
  Note: Ch. 6 UVLF CAMB comparison runs optionally if `camb` is installed.
