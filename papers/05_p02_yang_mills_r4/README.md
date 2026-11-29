# Paper P02 (v4.2.0-B4): Constructive Loop-Space Measure and Non-Perturbative Mass Spectrum for 4D SU(3) Yang-Mills Theory on R^4

**Author:** H. Pavliuk (Hryhorii Pavliuk, ORCID: `0009-0000-0899-3463`), Independent Researcher  
**Paper Permanent Concept DOI:** [`10.5281/zenodo.24315867`](https://doi.org/10.5281/zenodo.24315867)  
**Core Monograph Permanent Concept DOI:** [`10.5281/zenodo.24226129`](https://doi.org/10.5281/zenodo.24226129)  
**Repository:** [https://github.com/hrpavliuk-byte/Unified-Phase-Dynamics-Feynman-Path-Contours](https://github.com/hrpavliuk-byte/Unified-Phase-Dynamics-Feynman-Path-Contours)  
**Version:** `4.2.0-B4` (Branch 4 Complete 28-Paper Unified Programme)  
**License:** CC-BY-4.0

## Summary of Verified Results (`v4.2.0-B4`)

- **UV Regulator & OS2 Audit:** Double quartic Lee-Wick / Anselmi fakeon propagator $G_{\mathrm{LW}}^{(2)}(k) = [k^2(1+s_{\min}^2 k^4)^2]^{-1}$ ($s_{\min} = 5.44\times 10^{-72}\,\mathrm{m}^2$, $M_{\mathrm{UV}} = 8.46\times 10^{19}\,\mathrm{GeV}$) eliminates complex-plane growth wedges ($\max|F|=1.56\times 10^{-4}$ vs. legacy $\mathcal{E}_2$ $1.51\times 10^{35}$ at $R=3$), preserves strict Schwinger positivity ($\min S_{\mathrm{LW}}^{(2)} = 2.38\times 10^{-6} > 0$, partial-fraction verified to $1.33\times 10^{-12}$), and complements exact Osterwalder-Seiler OS2 positivity verified across all 16 low-lying $SU(3)$ lattice heat-kernel weights at $\beta=6.0$.
- **Physical UV Coherence Floor $a_{\min} = r_0 = 2\ell_P$ Closure (`[DERIVED]`):** At $\mu_{\mathrm{UV}} = M_{\mathrm{Pl}}/2 = 6.104\times 10^{18}\,\mathrm{GeV}$, pure $SU(3)_c$ gives $\alpha_s(r_0) = 0.01225$, Wilson coupling $\beta(r_0) = 38.97$, strictly positive heat-kernel transfer weight $c_{\mathrm{fund}}(r_0) = 0.9024 > 0$, and $64.1$ finite two-loop Migdal-Kadanoff blocking steps down to $\mu_{\mathrm{conf}} = 0.31\,\mathrm{GeV}$, driving 't Hooft-Tomboulis twisted vortex free energy to $F_{\mathrm{vortex}}(1.5\,\mathrm{fm}) = 6.61\times 10^{-6}$ (area law $\sigma > 0$, spectral mass gap $\Delta > 0$).
- **4D $SU(3)_c$ Balaban-Tomboulis Smooth UV-IR Crossover Bridge (`[DERIVED / MODEL]`):** Smoothly links Tomboulis-Yaffe strong-coupling center-vortex confinement ($\beta \le 5.0$) into Balaban two-loop asymptotic freedom ($\beta \ge 7.0$), reproducing 16 published 4D $SU(3)_c$ lattice plaquette benchmarks across $\beta \in [1, 10]$ (RMS `0.0084`), showing a smooth finite specific-heat peak $C_V = 6.02$ at $\beta_c = 5.49$ (zero first-order deconfining jump), matching Necco & Sommer (2002) string tensions across $\beta \in [5.7, 6.92]$ via tadpole-improved two-loop scaling to `4.14%` relative RMS, and verifying strict heat-kernel OS2 positivity everywhere ($\min c_{\mathrm{fund}} = 4.54\times 10^{-5} > 0$). The pure-mathematics $r_0 \equiv 0$, $a \to 0$ continuum idealization on $\mathbb{R}^4$ is isolated transparently as `[OPEN]` to a single uniform-in-$a$ crossover lemma across $\beta \in [5.4, 6.2]$.
- **$\mathbb{Z}_3$ Center-Vortex Area Law:** Poisson summation derives $\sigma = \frac{3}{2}\rho_v$ ($\rho_v = 3.873\,\mathrm{fm}^{-2}$ at Sommer $475.6\,\mathrm{MeV}$; $3.315\,\mathrm{fm}^{-2}$ at legacy $440\,\mathrm{MeV}$) and exact asymptotic adjoint screening $\sigma_{\mathbf{8}}^{\mathrm{vortex}} \equiv 0$.
- **Scale-Free $2\sqrt{\pi}$ & Thick Flux Tube:** $\Delta_{0^{++}}/\sqrt{\sigma} = 2\sqrt{\pi} = 3.5449$ matches Chen et al. (2006) at $-0.43\sigma$ ($1.686\,\mathrm{GeV}$ at Sommer $475.6\,\mathrm{MeV}$ vs. $1.560\,\mathrm{GeV}$ at legacy $440\,\mathrm{MeV}$). Finite-core thick flux-tube regularization lifts the Lüscher-corrected ground state from $2.447$ ($r_{\mathrm{core}}=0$) to $3.256$ at $r_{\mathrm{core}}=0.35\,\mathrm{fm}$ ($-4.4\%$ vs. AT2020) with zero free rigidity.
- **Two-Gluon Casimir Salpeter Spectrum:** Exact $SU(3)$ factors ($\sigma_{\mathrm{adj}} = \frac{9}{4}\sigma$, $V_C = -3\alpha_s/r$) reproduce $0^{++}\ (3.228) < 2^{++}\ (5.105) < 0^{-+}\ (6.303) < 0^{++*}\ (6.319)$ while transparently flagging the $+23.1\%$ $0^{-+}$ instanton-channel gap as `[OPEN]`.
- **Two-Loop RG Scale Bridge:** $C_F \alpha_s^{(2\text{-loop})}(\mu_{\mathrm{conf}}) = 1$ yields $\mu_{\mathrm{conf}}/\Lambda_{\overline{\mathrm{MS}}} = 1.794$ vs. continuum lattice $1.927 \pm 0.154$ ($-0.87\sigma$).

## Reproduction

```bash
python -I code/verify_p02_yang_mills_r4.py
```

Generates `data/results_p02_yang_mills_r4.json`, `numbers_p02_yang_mills_r4.tex` (44 macros), and `fig_p02_yang_mills_r4.png` (300 dpi) identically in structured (`code/`+`data/`) or flat layouts.
