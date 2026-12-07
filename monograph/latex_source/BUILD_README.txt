Unified Phase Dynamics of Feynman Path Contours -- LaTeX Source Build Guide
===========================================================================

This archive is 100% self-contained (398 pages, 12 chapters, 2 appendices,
369 references, 39 figures, and all numerical macro tables).

Recommended Compilation (XeLaTeX / Tectonic)
--------------------------------------------
The manuscript uses fontspec (Times New Roman / Arial / Consolas; any Unicode
serif/sans/mono substitute works via XeLaTeX or LuaLaTeX):

  tectonic -X compile Unified_Phase_Dynamics_Treatise_EN.tex

or with XeLaTeX (3 passes for full cross-references and Table of Contents):

  xelatex Unified_Phase_Dynamics_Treatise_EN.tex
  xelatex Unified_Phase_Dynamics_Treatise_EN.tex
  xelatex Unified_Phase_Dynamics_Treatise_EN.tex

Directory Layout
----------------
  Unified_Phase_Dynamics_Treatise_EN.tex  Master book document
  treatise_preamble_en.tex                Typography, environments, packages
  frontmatter_en.tex                      Title page, preface, glossary, contents
  chapters/                               12 chapters + appendices_en.tex
  numbers/                                Verified numerical macro tables
  figures/                                39 publication figures
  master_bib_en.tex                       Complete bibliography (369 entries)
