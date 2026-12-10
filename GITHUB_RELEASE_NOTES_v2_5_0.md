# Unified Phase Dynamics of Feynman Path Contours — Release `v2.5.0` (2026-12-10)

- **Permanent Treatise Concept DOI:** [`10.5281/zenodo.24747001`](https://doi.org/10.5281/zenodo.24747001)
- **Compiled Monograph PDF (Direct Inline Preview):** [`monograph/Unified_Phase_Dynamics_of_Feynman_Path_Contours.pdf`](monograph/Unified_Phase_Dynamics_of_Feynman_Path_Contours.pdf) (`414` pages, `0` TeX errors, `0` undefined refs/citations)
- **Zero-Archive Distribution:** All `84` deposit files on Zenodo and all repository files on GitHub are distributed directly without `.zip`/`.tar` archives.

## Summary of Changes in `v2.5.0`

1. **Entire Schwinger–Voronoi Form-Factor Bridge (Chapter 1 & Appendix A):**
   - Exact entire-function Schwinger contour regularization ($N_G^{\mathrm{entire}} = 24\sqrt{2\pi} = 60.159$) and 4D Voronoi ball averaging $W_{B_4}(kR) = 8 J_2(kR)/(kR)^2$ matching $e^{-(kR)^2/12}$ to $\mathrm{RMS} = 3.80 \times 10^{-3}$ on $kR \in [0, 2]$.
   - Explicit epistemic boundary (`rem:ch1_entire_scope`, Appendix B, Chapter 11) separating proven perturbative Anselmi fakeon unitarity from the open non-perturbative curved-background problem.
2. **Covariant Foliation 2-Jet Unification (Chapters 5–6):**
   - Unifies $Y$, $3 K_{\mu\nu}K^{\mu\nu} \equiv \vartheta^2 + 6\sigma^2$, and $c^4(D_{\langle i} a_{j\rangle})^2 \equiv 6(GM_*/r^3)^2 \equiv \omega_{\mathrm{tidal}}^4$ as projections of one covariant 2-jet of $u_\mu$, while explicitly recording non-perturbative RG derivation of $\nu(y)$ and $(a_0, \omega_*)$ as open.
3. **Non-Perturbative QCD Horizon Topological Depletion Without Spatial Meissner Walls (Chapter 7, Section 7.7 & Figure 21):**
   - **Stokes–Tolman Theorem:** Gibbons–Hawking Euclidean cigar regularity forces temporal holonomy $W_\tau(s) = \mathbf{1} + \mathcal{O}(s^2)$ automatically without artificial spatial Meissner walls, yielding $\xi_\chi = s_c(\pi/b)/\sin(\pi/b)$.
   - **Live FP64 OpenCL GPU 4D $SU(3)$ Verification (100% periodic BCs, zero frozen links):**
     - `EXP 1A` ($\beta=5.70, a=0.171\text{ fm}$): $\xi_\chi = 0.1109 \pm 0.0170\text{ fm}$ (`+6.5σ`).
     - `EXP 1B` ($\beta=5.85, a=0.123\text{ fm}$): $\xi_\chi = 0.1310 \pm 0.0303\text{ fm}$ (`+4.3σ`).
     - **Combined zero-wall pure-$SU(3)$ skin:** $\bar{\xi}_\chi = 0.1157 \pm 0.0148\text{ fm}$ (`+7.8σ`, spacing consistency `+0.58σ`, matching analytical continuum `0.1201 fm` to `-0.29σ` / `3.8%`).
     - **Single-lattice temporal-only holonomy `BC5`** ($U_\tau|_{z=0}=\mathbf{1}$, all spatial links free): `+0.1295 ± 0.0506 fm (+2.6σ)`.
4. **Self-Contained Internal Cross-Referencing & Audited Bibliography:**
   - All external author self-citations replaced with internal clickable `\ref{...}` chapter/section links; bibliography audited to `384` unique external references (`0` duplicates, `0` uncited, `0` external self-citations).
