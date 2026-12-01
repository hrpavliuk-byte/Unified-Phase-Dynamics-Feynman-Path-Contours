# Unified Phase Dynamics of Feynman Path Contours — Complete Book Edition (`v6.0.0-B4`)

- **Edition:** Complete Single-Volume Book Edition (`v6.0.0-B4`, 212 pages)
- **Author:** H. Pavliuk (Hryhorii Pavliuk, Independent Researcher, ORCID [`0009-0000-0899-3463`](https://orcid.org/0009-0000-0899-3463))
- **Permanent Zenodo Concept DOI:** [`10.5281/zenodo.24226129`](https://doi.org/10.5281/zenodo.24226129)
- **License:** Creative Commons Attribution 4.0 International (`CC-BY-4.0`)

## Contents & Verified Metrics
- **PDF (`Unified_Phase_Dynamics_Monograph_v6_0_0_B4_EN.pdf`):** `212` pages, `24,791,861` bytes, `SHA-256[:16] = 306633763827d9a6`
- **Architecture:** 5 Parts, Prologue + 10 Chapters integrating all **30 verified Branch 4 modules (`P00`–`P29`)** grounded in the `v5.4.0-B4` corpus
- **Programmatic Precision:** `1,516` unique zero-drift LaTeX macros (`numbers_book_master.tex`), `30` high-resolution 300-DPI figures, `350/350` cited unified bibliography
- **Quality Audit:** `0` undefined references/citations, `0` `"??"` markers in compiled PDF text, `0` overfull boxes `> 6 pt`, `0` missing characters

## Rebuilding from Source
1. Download `Unified_Phase_Dynamics_Monograph_v6_0_0_B4_EN_Source_Package.zip` from [Zenodo `10.5281/zenodo.24226129`](https://doi.org/10.5281/zenodo.24226129) or [GitHub Release `v6.0.0-B4`](https://github.com/hrpavliuk-byte/Unified-Phase-Dynamics-Feynman-Path-Contours/releases/tag/v6.0.0-B4) (includes all 30 high-resolution figures in `figures/`).
2. Compile with Tectonic (or XeLaTeX):
   ```bash
   tectonic Unified_Phase_Dynamics_Monograph_v6_0_0_B4_EN.tex
   ```
3. Run the 27/27 live cross-module zero-drift verification engine in isolated Python mode:
   ```bash
   python -I verification/verify_p00_core_monograph.py
   ```
