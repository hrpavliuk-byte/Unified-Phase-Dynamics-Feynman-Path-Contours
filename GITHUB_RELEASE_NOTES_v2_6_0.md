# Unified Phase Dynamics of Feynman Path Contours — Release `v2.6.0` (2026-12-13)



- **Permanent Treatise Concept DOI:** [`10.5281/zenodo.24747001`](https://doi.org/10.5281/zenodo.24747001)

- **Compiled Monograph PDF (Direct Inline Preview on Zenodo):** [`monograph/Unified_Phase_Dynamics_of_Feynman_Path_Contours.pdf`](monograph/Unified_Phase_Dynamics_of_Feynman_Path_Contours.pdf) (`436` pages, `49` figures, `398` unique external references, `14` programmatic macro ledgers, `0` TeX errors, `0` undefined refs/citations, `0` hyperref PDF-string warnings)

- **Machine-Checked Formal Verification:** [`Formal_Lean4_Verification/`](Formal_Lean4_Verification/) — **`91` kernel-verified Lean 4.36.0 theorems** (`66` universal symbolic + `25` programmatic `ExactQ` JSON threshold-consistency ledger theorems / `574` exact checks, `23/25` zero-axiom, `import Std` only, `0 sorry`, `0` warnings)

- **Unarchived GitHub Distribution:** All repository files and GitHub Release assets are distributed directly without `.zip`/`.tar` archives (Zenodo provides `97` files including all flat LaTeX sources, key v2.6/Lean files, plus one optional convenience ZIP).



## Summary of Scientific & Formal Upgrades in `v2.6.0`



1. **Closed-Contour Casimir Benchmark, Curved-DEC Emergent Gravity & Gauge-Dominated UV de Sitter Corridor (Chapters 1–2, Thms. 2.10–2.11, Fig. 2.5):**

   - Closed-contour $U(1)$ Casimir benchmark ($10^{-69}$ torsion-balance safety), curved-DEC zero-bare-gravity emergence ($G_{\mathrm{bare}} = 0 \implies G_{\mathrm{ind}} > 0$), and the ghost- and tachyon-free gauge-dominated ($A_1 < 0$) de Sitter core / pre-inflationary $SO(10)\to\mathrm{SM}$ corridor ($\alpha_R > 0.652$).

2. **Dual-Certified 4D $SU(3)$ Voronoi–Delaunay Convex Bootstrap & 600-Cell Certification (Chapter 3, consolidated into the Research Treatise [`10.5281/zenodo.24747001`](https://doi.org/10.5281/zenodo.24747001)):**

   - Zero-sampling 30-digit `mpmath.iv` dual-certified convex bootstrap across flat BCC and curved 600-cell $S^3 \times S^1_\tau$ (`+99.7%` Bakry–Émery log-Sobolev doubling).

3. **Unshifted Walecka RMF + Y-Junction Neutron-Star EOS (Chapter 4, Prop. 4.5, Table 4.7, Fig. 4.2):**

   - Zero pressure shift ($\Delta P_{\mathrm{shift}} \equiv 0.000\,\mathrm{MeV\,fm}^{-3}$) continuous barotropic $P(\varepsilon)$ matching to Read et al. SLy4 across 7 models: bare Y-percolation (`1.666 M_sun`), bare KSRF (`1.689–2.044 M_sun`), and tight RMF dipole (`1.930 M_sun`) documented candidly as failing `< 2.08 M_sun`, while standard nuclear-matter Walecka RMF + composite dipole EOS (`g_omega = 12.0, 1.2 m_omega`; `g_omega = 11.5, 1.5 m_omega`) clear all PSR/NICER/GW170817 constraints (`M_max = 2.178–2.269 M_sun`, `R_1.4 = 12.41–12.51 km`, `Lambda_1.4 = 473.4–503.8`, dipole $c_s^2 < 1/3$ across $100\text{--}500\,n_0$ vs. monopole $> 1/3$).

4. **Exact Mukhanov–Sasaki + Relativistic CAMB 2D $(N_{\mathrm{tot}}, w_N)$ Audit (Chapter 7, Rem. 7.2, Table 7.2, Fig. 7.2):**

   - 100-mode exact Mukhanov–Sasaki ODE + 63-point 2D CAMB Boltzmann scan across $w_N \in [0.35, 1.00]$ (fixed $\gamma_{\mathrm{SB}} = 1.75$, $\operatorname{sech}^2$ ansatz): profile lower bound $N_{\mathrm{tot}} \gtrsim 61.69$, width-independent sufficient condition $N_{\mathrm{tot}} \ge 64.03$, candid $\Delta\mathrm{AIC} = +5.16 > 0$ (consistent with Planck low-$\ell$ TT within cosmic variance, no preference over pure Starobinsky), acoustic-peak protection $\le 1.04\times 10^{-5}$ (allowed), and dual LiteBIRD forecast (`3.55 sigma` realistic mission target $\delta r \lesssim 10^{-3}$ vs. `7.89 sigma` idealized foreground-free ceiling).

5. **Closed ($k = +1$) Fourth-Order $f(R)$ Interior Bounce & 2D Padé Basin-of-Attraction Maps (Chapter 8, Prop. 8.2, Table 8.2, Figs. 8.1–8.2):**

   - Exact cubic flat ($k = 0$) no-bounce obstruction and closed ($k = +1$) bounce criterion (Part I), four forward-in-time ($H_0 < 0$) bounces in an interpolating $[2/1]$ Padé $f(R)$ ansatz including exact GR-consistent dust ($R_0 = \rho_0 = 10.0, H_0 = -0.60, a_{\min}/a_0 = 0.546, |C_{\mathrm{rel}}| = 2.44\times 10^{-12}$; Part II), and two full $21\times 21 = 441$-point 2D basin-of-attraction maps at $R_{\mathrm{tr}} = 25$ (classified by $\tau = 12$; Slice A: `40.6%` UV core / `51.4%` low-$R$ / `8.0%` singularity; exact GR-consistent Slice B: open `51.0%` UV-core capture corridor for $\rho_0 \ge 6.90$ vs. `14.7%` slow-infall low-$R$ bounces and `34.2%` fast-infall singularities cross-checked with stiff `Radau`; Part III), with explicit exterior $f(R)$ junction caveats.

6. **Lean 4.36.0 Formal Suite & Zero-Drift Macro Automation (Appendix B.2, `numbers_v26.tex`):**

   - `91` audited Lean 4.36.0 theorems (`66` symbolic + `25` `ExactQ` JSON threshold-consistency ledgers / `574` checks), `329` auto-generated LaTeX macros (`numbers_v26.tex`), provenance-stamped JSONs (`3/3` live `script_sha256_16` match), and `0` hyperref PDF-string warnings.

