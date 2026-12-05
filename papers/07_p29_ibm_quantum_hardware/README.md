# Non-Perturbative Yang-Mills Spectral Mass Gap, Confinement Area Law, and OS2 Reflection Positivity on 156-Qubit IBM Quantum Hardware (`ibm_marrakesh` & `ibm_fez`)

**Author:** H. Pavliuk (Hryhorii Pavliuk, ORCID: `0009-0000-0899-3463`), Independent Researcher
**Paper Permanent Concept DOI:** [`10.5281/zenodo.24561412`](https://doi.org/10.5281/zenodo.24561412)
**Core Monograph Permanent Concept DOI:** [10.5281/zenodo.24747001](https://doi.org/10.5281/zenodo.24747001)
**Repository:** [https://github.com/hrpavliuk-byte/Unified-Phase-Dynamics-Feynman-Path-Contours](https://github.com/hrpavliuk-byte/Unified-Phase-Dynamics-Feynman-Path-Contours)
**Version:** 5.0.0 (2026-12-03)
**License:** CC-BY-4.0

## Live IBM Quantum Hardware Campaigns Audited

- **`ibm_marrakesh` (156-qubit Heron r2):** Job ID `dc42sadhdvas73boss30`, 33 circuits x 4,096 shots = **135,168 raw hardware measurements** (`data/ibm_marrakesh_raw.json`, max depth 37, max 10 CZ gates, wall time 48.62 s).
- **`ibm_fez` (156-qubit Heron r2):** Job ID `dc4d5nds2omc738f731g`, 37 circuits x 4,096 shots = **151,552 raw hardware measurements** (`data/ibm_fez_raw.json`, max depth 76, max 19 CZ gates, wall time 52.36 s).
- **Combined dataset:** **70 circuits, 286,720 raw measurements** with zero error mitigation and zero post-selection.

## Summary of Verified Results

- **3-Plaquette Open Chain (`ibm_marrakesh`, $g^2 \in [1.00, 2.50]$):** Independent $8\times 8$ exact diagonalization reproduces all archived targets within $4.2\times 10^{-7}$; raw hardware gaps stay strictly positive at $49.3\sigma$--$59.9\sigma > 0$ ($\Delta_{\mathrm{QPU}} = 1.2396 \pm 0.0243$ at $g^2=1.60$), with monotonic Wilson-loop exponential area-law decay ($\sigma_{\mathrm{lat,QPU}} \in [0.1253, 0.8418]$, $R^2 \ge 0.980$).
- **4-Plaquette Closed Periodic Ring (`ibm_fez`, $g^2 \in [1.00, 2.00]$):** Independent $16\times 16$ exact diagonalization matches within $4.7\times 10^{-7}$; raw 4-qubit hardware circuits confirm strictly positive gaps at $43.1\sigma$--$53.0\sigma > 0$ and four-length area-law decay ($\sigma_{\mathrm{lat,QPU}} \in [0.1122, 0.6038]$, $R^2 \ge 0.979$).
- **Euclidean Transfer-Matrix Decay:** Direct raw-count reconstruction $C(\tau)=\sqrt{n_{01}/n_{00}}$ on `ibm_marrakesh` ($g^2=1.60$) gives $\Delta_{\mathrm{QPU}} = 1.3118$ vs. exact $1.3243$ ($0.95\%$ discrepancy); `ibm_fez` glueball-tower encodings yield $1.5615\,\mathrm{GeV}$ ($0^{++}$, target $1.654\,\mathrm{GeV}$) and $2.1003\,\mathrm{GeV}$ ($2^{++}$, target $2.390\,\mathrm{GeV}$).
- **$\mathbb{Z}_3$ Center-Vortex Triality & Sommer Scale Bridge:** `ibm_fez` interferometry measures trivial $k=0$ ($+0.9985$), confined quarks $k=1,2$ ($-0.4829$, $-0.5112$; Poisson area-law factor $1 - \bar{z}_{\mathbf{3}} = 1.4971$ vs. exact $3/2$), and 3-quark baryon singlet ($+0.9990$). The Rayleigh-Ritz minimum at $R_*=0.1265\,\mathrm{fm}$ gives $1.5637 \pm 0.0234\,\mathrm{GeV}$ ($+0.17\sigma$ vs. legacy $440\,\mathrm{MeV}$ curve), rescaling under the Unified Phase Dynamics Sommer convention ($\sqrt{\sigma}=475.6\,\mathrm{MeV}$) to $1.6902\,\mathrm{GeV}$ ($-0.20\sigma$ vs. Chen et al. 2006).
- **OS2 Reflection Positivity & Unified Phase Dynamics Fakeon Ghost Projection:** All physical swap-test overlaps are strictly positive across both processors (Voronoi $\lambda_{\min}=0.4131$ measured at $+0.3643$ on `ibm_marrakesh` and $+0.4326$ on `ibm_fez`), contrasting with the naive Ostrogradsky ghost control ($-0.5684 \pm 0.0129$, $-44.2\sigma < 0$). Linked directly to the Unified Phase Dynamics double quartic Lee-Wick / Anselmi fakeon propagator $G_{\mathrm{LW}}^{(2)}$ ($\min S_{\mathrm{LW}}^{(2)} = 2.38\times 10^{-6} > 0$) and companion 4D Voronoi $SO(4)$ isotropy ($2.9\times$--$71.0\times$, Concept DOI `10.5281/zenodo.24500936`).

## Reproduction

```bash
python -I code/verify_ibm_quantum_hardware.py
```

Reads `data/ibm_marrakesh_raw.json` and `data/ibm_fez_raw.json` directly and generates the numerical verification archive under `data/` and `fig_ibm_quantum_hardware.png` (300 dpi) identically in structured (`code/`+`data/`) or flat layouts.

Cryptographic checksums for all package files are recorded in `MANIFEST_SHA256.txt`.
