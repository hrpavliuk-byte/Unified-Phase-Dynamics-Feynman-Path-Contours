Unified Phase Dynamics of Feynman Path Contours -- Reproducibility Code & Data
==============================================================================

Version: 2.4.0 (2026-12-09)
Author:  Hryhorii Pavliuk (H. Pavliuk), ORCID 0009-0000-0899-3463
License: Creative Commons Attribution 4.0 International (CC-BY-4.0)
Permanent Concept DOI: https://doi.org/10.5281/zenodo.24747001
GitHub Repository:     https://github.com/hrpavliuk-byte/Unified-Phase-Dynamics-Feynman-Path-Contours

Quick Start
-----------
  pip install -r requirements.txt
  python -I formula_library/test_formulas.py
  python -I run_all.py --quick --figures
  python -I -W error::RuntimeWarning verification/verify_foundational_theorems.py

Directory Contents
------------------
  formula_library/
      Importable NumPy/SciPy formula library (upd_formulas.py), unit test suite
      (test_formulas.py), equation catalog (formulas_catalog.json), and
      Markdown reference (FORMULAS_REFERENCE.md).
  simulations/
      Deterministic chapter computation suites and figure generators for
      Chapters 1--11 (run_all.py orchestrates the full pipeline).
  verification/
      Dedicated v2.4.0 theorem, stress-test, and empirical audit scripts:
        * verify_foundational_theorems.py        (122 programmatic macros, SymPy
                                                  Chern-Simons -kappa/8 identity,
                                                  dynamical U(1)_B-L RG audit,
                                                  Breit-frame Foldy cancellation,
                                                  D=1 dimensional uniqueness,
                                                  DF2 / PM convergence, TOV bounds)
        * verify_raychaudhuri_shear_128.py       (32^3 / 64^3 / 128^3 3D PM audit)
        * verify_yjunction_quarkyonic_tov.py     (Y-junction + quarkyonic TOV EOS)
        * verify_ori_exact_curvature.py          (exact inner-horizon Ori curvature)
        * verify_icov_smoothed_convergence.py    (smoothed covariant shear audit)
        * verify_uv_threshold_matching.py        (double-quartic UV matching)
        * verify_gaia_dr4_rv_corrected.py        (ESA Gaia DR4 RV-perspective audit)
        * verify_gaia_dr4_covariance.py          (shared-anchor Gaia DR4 covariance)
        * verify_zenodo_concept_dois.py          (automated live Concept DOI gate)
        * JSON reference receipts for all suites.
  data/
      Portable observational and hardware datasets (SPARC 175 galaxies,
      Gaia wide binaries, CMB, lensing, IBM Quantum SU(3), nuclear/hadronic),
      reference simulation JSON outputs, and programmatic TeX macro ledgers.
