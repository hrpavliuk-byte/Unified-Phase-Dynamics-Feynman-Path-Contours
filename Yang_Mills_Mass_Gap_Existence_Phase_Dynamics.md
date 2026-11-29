# Constructive Loop-Space Framework, Reflection-Positivity Audit, $\mathbb{Z}_3$ Center-Vortex Area Law, and Flux-Tube Mass-Gap Model for 4D $SU(3)$ Yang–Mills Theory on $\mathbb{R}^4$

**Author:** H. Pavliuk (Hryhorii Pavliuk, ORCID: [0009-0000-0899-3463](https://orcid.org/0009-0000-0899-3463), Independent Researcher)  
**Version:** 4.1.0 (November 2026)  
**Permanent Paper Concept DOI:** [10.5281/zenodo.24315867](https://doi.org/10.5281/zenodo.24315867)  
**Foundational Paper 1 Concept DOI:** [10.5281/zenodo.24406587](https://doi.org/10.5281/zenodo.24406587)  
**Voronoi–Delaunay Companion Concept DOI:** [10.5281/zenodo.24500936](https://doi.org/10.5281/zenodo.24500936)  
**Core Monograph Concept DOI:** [10.5281/zenodo.24226129](https://doi.org/10.5281/zenodo.24226129)

---

## Summary of Verified Results (v4.1.0)

1. **Gravity Decoupling ($G \to 0$):** Pure $SU(3)_c$ ($N_v = 8$, $\mathcal{A}_1 = -32$) decouples cleanly from one-loop induced gravity ($s_{\min} = 6.1409\times 10^{-72}\,\mathrm{m}^2$, $M_{\mathrm{UV}} = 7.963\times 10^{19}\,\mathrm{GeV}$ in Master-Functional v4.0.0) into an autonomous 4D Euclidean gauge theory on $\mathbb{R}^4$.
2. **Constructive Measure & OS2 Audit:**
   - All 16 low-lying $SU(3)$ character heat-kernel weights $w_{(p,q)} = d_{(p,q)} e^{-C_2(p,q)/(2\beta)}$ are strictly positive at $\beta = 6.0$, ensuring exact lattice Osterwalder–Schrader reflection positivity (OS2) for all $a > 0$ (Osterwalder & Seiler 1978) and weak compactness on $\overline{\mathcal{A}/\mathcal{G}}$ (Ashtekar & Lewandowski 1995).
   - Direct Hankel-matrix audit confirms that the non-local quartic continuum regulator $\mathcal{E}_2(\Box) = \exp(-s_{\min}^2\Box^2)$ violates OS2 at finite cutoff ($\lambda_{\min}(H) = -3.259\times 10^{-2}$, $S_2$ minimum $-1.019\times 10^{-4}$ at $\tau = 8.55\sqrt{s_{\min}}$ for $\omega\sqrt{s_{\min}} = 1$; normalized UV/IR ratio $-3.19\times 10^{-2} \to -6.04\times 10^{-10}$ for $\omega\sqrt{s_{\min}} = 0.2$), recovering strict OS2 only in the continuum limit $s_{\min} \to 0$.
   - The conditional transfer-matrix spectral gap $\Delta > 0$ given a continuum area law is `[DERIVED]` (Glimm & Jaffe 1987); proving existence of a unique 4D continuum limit $a \to 0$ with $\sigma > 0$ and continuous $SO(4)$ restoration remains `[OPEN]`.
3. **$\mathbb{Z}_3$ Center-Vortex Area Law & Adjoint Screening:** Independent Poisson vortex piercings give exact $\langle W_{\mathbf{3}}(\partial\Sigma) \rangle = \exp(-\frac{3}{2}\rho_v A)$ ($\sigma = \frac{3}{2}\rho_v$) and exact adjoint screening $\sigma_{\mathbf{8}}^{\mathrm{vortex}} \equiv 0$. With lattice `[INPUT]` $\sqrt{\sigma} = 440\,\mathrm{MeV}$ ($\sigma = 0.1936\,\mathrm{GeV}^2$), $\rho_v = 0.1291\,\mathrm{GeV}^2 = 3.31\,\mathrm{fm}^{-2}$.
4. **Circular Flux-Tube Variational Model & Lüscher Sign Audit (`[MODEL]`):**
   - Minimizing $E(R) = \hbar c/(2R) + 2\pi\sigma R$ gives $R_* = 0.1265\,\mathrm{fm}$ and $\Delta_{0^{++}}^{\mathrm{model}} = 2\sqrt{\pi}\sqrt{\sigma} = 1.5598\,\mathrm{GeV}$ ($-1.59\sigma$ vs. Chen et al. 2006 $1.71\,\mathrm{GeV}$; $-1.80\sigma$ vs. Morningstar & Peardon 1999 $1.73\,\mathrm{GeV}$).
   - Adding the attractive transverse Lüscher term $-\pi\hbar c/(12R)$ lowers the $1/R$ coefficient to $0.2382$ and shifts the thin-string minimum downward to $1.0766\,\mathrm{GeV}$ ($R_*^{\mathrm{L}} = 0.0873\,\mathrm{fm}$).
   - Open vs. closed-string Regge slopes: $\alpha'_{\mathrm{open}} = 0.8221\,\mathrm{GeV}^{-2}$ (mesons) and $\alpha'_{\mathrm{closed}} = 0.2055\,\mathrm{GeV}^{-2}$ (soft Pomeron, exact $1/4$ ratio).
5. **1-Loop & 2-Loop Pure-$SU(3)$ Dimensional Transmutation (`[ILLUSTRATION]`):** With $b_0 = 0.069658$ and $b_1 = 0.004090$, matching quenched $\Lambda_{\overline{\mathrm{MS}}}^{(n_f=0)} = 0.250\,\mathrm{GeV}$ requires $g_0^2(M_{\mathrm{Pl}}) = 0.1583$ (1L, $\alpha_s^{-1} = 79.4$) / $0.1519$ (2L, $\alpha_s^{-1} = 82.7$) and $g_0^2(M_{\mathrm{UV}}) = 0.1520$ (1L, $\alpha_s^{-1} = 82.7$) / $0.1461$ (2L, $\alpha_s^{-1} = 86.0$).

See `SU3_Yang_Mills_Mass_Gap_v4_1_0.pdf` for complete step-by-step derivations, tables, figures, and bibliography.
