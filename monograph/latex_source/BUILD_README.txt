Unified Phase Dynamics of Feynman Path Contours -- LaTeX Source Build Guide
===========================================================================

Version: 2.6.0 (2026-12-13)
Permanent Concept DOI: https://doi.org/10.5281/zenodo.24747001

This source set is 100% self-contained (436 pages, 5 parts, 11 chapters,
2 technical appendices, 398 unique external references, 49 figures,
and 14 programmatic numerical macro ledgers including numbers_v26.tex).

Recommended Compilation (Tectonic / XeLaTeX)
--------------------------------------------
The manuscript uses fontspec (Times New Roman / Arial / Consolas; any Unicode
serif/sans/mono substitute works via Tectonic, XeLaTeX, or LuaLaTeX):

  tectonic Unified_Phase_Dynamics_Treatise_EN.tex

or with XeLaTeX (3 passes for full cross-references and Table of Contents):

  xelatex Unified_Phase_Dynamics_Treatise_EN.tex
  xelatex Unified_Phase_Dynamics_Treatise_EN.tex
  xelatex Unified_Phase_Dynamics_Treatise_EN.tex

Directory Layout
----------------
  Unified_Phase_Dynamics_Treatise_EN.tex  Master book document
  treatise_preamble_en.tex                Typography, environments, packages
  frontmatter_en.tex                      Title page, preface, glossary, contents
  chapters/                               11 chapters + appendices_en.tex
  numbers/                                14 programmatic numerical macro tables
  figures/                                49 publication figures (300 DPI)
  master_bib_en.tex                       Complete external bibliography (398 entries)
