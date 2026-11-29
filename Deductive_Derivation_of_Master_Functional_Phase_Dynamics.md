# Axiomatic Formulation, Consistent $\mathcal{E}_2$ Spectral Regularization, Internal Phase Time, and Path-Contour Overlap Decoherence of the Universal Feynman Master-Functional $\mathbf{\Psi}[\Sigma]$

**Author:** H. Pavliuk (Hryhorii Pavliuk, ORCID: [0009-0000-0899-3463](https://orcid.org/0009-0000-0899-3463), Independent Researcher)  
**Version:** 4.0.0 (November 2026)  
**Permanent Paper Concept DOI:** [10.5281/zenodo.24406587](https://doi.org/10.5281/zenodo.24406587)  
**Core Monograph Concept DOI:** [10.5281/zenodo.24226129](https://doi.org/10.5281/zenodo.24226129)  
**Open Repository:** [https://github.com/hrpavliuk-byte/Unified-Phase-Dynamics-Feynman-Path-Contours](https://github.com/hrpavliuk-byte/Unified-Phase-Dynamics-Feynman-Path-Contours)

---

## Abstract

We establish the complete, self-contained axiomatic and computational foundation of the universal Feynman path-contour master-functional $\mathbf{\Psi}[\Sigma]$ underlying *Unified Phase Dynamics of Feynman Path Contours* (UPD). Motivated by the two-loop perturbative non-renormalizability of Einstein gravity (Goroff & Sagnotti 1986) and Dyson's operational bound against detecting isolated single gravitons (Dyson 2013), local perturbative spin-2 quanta are replaced by gauge-invariant path holonomies spanning two distinct contour families: closed proper-time loops ($\mathcal{F}_\Sigma^{\mathrm{closed}}$) and light-speed null contours ($\mathcal{F}_\Sigma^{\mathrm{null}}$) reaching the causal horizon. Every derivation is carried out step by step and verified directly by `code/verify_master_functional_v4_unified.py` (`86` programmatic LaTeX macros in `numbers.tex`, zero hardcoded outputs).

## 1. Motivation, Dyson's Bound, and Authoritative Conventions

- **Two-loop non-renormalizability:** Expanding $S_{\mathrm{EH}} = \frac{c^3}{16\pi G}\int d^4x\,\sqrt{-g}\,R$ yields divergence degree $\mathcal{D}(L) = 2 + 2L$ and the non-vanishing on-shell Goroff–Sagnotti cubic-Weyl counterterm at two loops. Local higher-derivative terms introduce negative-residue Ostrogradsky ghosts.
- **Dyson's operational single-graviton bound (`[DERIVED]`):** A single graviton of wavelength $\lambda_g$ carries strain $h \sim \sqrt{32\pi\ell_P^2/A}$, giving absorption probability $P \sim \mathcal{O}(1)\,r_s/\lambda_g$ ($P \lesssim 2.96\times 10^{-11}$ for an Earth-mass detector at $1\,\mathrm{Hz}$). Requiring $P \sim 1$ and spatial coherence $R \lesssim \lambda_g$ forces $R \lesssim \mathcal{O}(1)\,r_s$.
- **Dimensional audit:** All 17 SI and natural-unit operator identities are verified via exact rational arithmetic (`[s_min] = L^2`, `[\Box] = L^{-2}`, `[S_EH] = [\hbar]`, dimensionless surface damping `s_min/(2\hbar^2)\int \mathrm{Tr}(\mathcal{F}^2)\,d\sigma`).

## 2. Axiomatic Euclidean Master-Functional (`[AXIOM]`)

Separating the connection 1-form $\mathbf{\mathcal{B}}_\mu(x)$ from the canonical momentum operator $\mathbf{\Pi}_\mu \equiv -i\hbar D_\mu = p_\mu\mathbf{I} - \mathbf{\mathcal{B}}_\mu$ gives $\mathcal{F}_{\mu\nu} = -\frac{i}{\hbar}[\mathbf{\Pi}_\mu, \mathbf{\Pi}_\nu] = \partial_\mu\mathbf{\mathcal{B}}_\nu - \partial_\nu\mathbf{\mathcal{B}}_\mu - \frac{i}{\hbar}[\mathbf{\mathcal{B}}_\mu, \mathbf{\mathcal{B}}_\nu]$ (operator commutator residual $1.7\times 10^{-15}$). In Euclidean signature $(+,+,+,+)$:

$$\mathcal{W}_E[\Sigma;\mathbf{\mathcal{B}}] \equiv \frac{1}{\dim\mathcal{R}}\mathrm{Tr}_{\mathcal{R}}\!\left[\mathcal{P}\exp\!\left(\frac{i}{\hbar}\oint_{\partial\Sigma}\mathbf{\mathcal{B}}_\mu\,dx^\mu\right)\right]\exp\!\left(-\frac{s_{\min}}{2\hbar^2}\int_\Sigma \mathrm{Tr}(\mathcal{F}_{\mu\nu}\mathcal{F}^{\mu\nu})\,d\sigma\right),$$

$$\mathbf{\Psi}_E[\Sigma] \equiv \frac{1}{\mathcal{Z}}\int\mathcal{D}\mathbf{\mathcal{B}}\,\Delta_{\mathrm{FP}}[\mathbf{\mathcal{B}}]\,\mathcal{W}_E[\Sigma;\mathbf{\mathcal{B}}]\,\exp\!\left(-S_E^{\mathrm{reg}}[\mathbf{\mathcal{B}}]\right), \qquad \mathcal{E}_2(\Delta_E) = \exp\!\big(-s_{\min}^2 \Delta_E^2\big).$$

### Ontology of Fields vs. Path Contours
- **Eliminated fundamental fields:** No bare elementary spin-2 graviton $h_{\mu\nu}$, no bare $G$, and no non-baryonic dark-matter particle fields (minimal Standard Model UV spectrum only).
- **Retained microscopic integration variables:** Path-holonomy expectation values are still evaluated operationally by integrating over the local Standard Model connection 1-form $\mathbf{\mathcal{B}}_\mu(x)$ and matter fields; a completely field-free continuum loop-space measure on the full group $\mathcal{G}$ remains `[OPEN]`.
- **Macroscopic collective / effective fields:** Coarse-graining $\ln\mathbf{\Psi}[\Sigma_x] = \chi(x) + i\Theta(x)$ produces continuum collective fields ($g_{\mu\nu}, \mathcal{U}_\mu, \psi, \chi, f_1$) analogous to velocity and pressure fields in hydrodynamics (and a postulated external stochastic metric-noise field if Channel III collapse is invoked).

## 3. Unified Bundles, $\mathrm{Spin}(3,1)$, and Dressed Non-Abelian Stokes (`[DERIVED]`)

- **Direct sum ($\dim = 10$, additive trace residual $5.0\times 10^{-16}$) vs. tensor product ($\dim = 24$, multiplicative trace residual $1.1\times 10^{-16}$):** Bosonic gauge actions live on $\mathbf{V}_\oplus$, while simultaneously charged Standard Model fermions (such as left-handed quark doublets) require $\mathbf{V}_\otimes$. The Dirac Clifford and $\mathrm{Spin}(3,1)$ algebras ($S_{ab} = \frac{i}{4}[\gamma_a,\gamma_b]$, $\gamma^0 S_{ab}^\dagger\gamma^0 = S_{ab}$) hold to exact floating-point zero (`0.0`).
- **Dressed Non-Abelian Stokes theorem:** Across six $SU(3)$ $2\times 2$ mesh scales $h \in [0.005, 0.2]$, exact parallel-transport dressed lassos match $W(\partial\Sigma)$ to $\le 4.0\times 10^{-15}$ and dressed midpoint exponentials converge as $O(h^4)$ ($1.83\times 10^{-8}$ at $h=0.005$), whereas undressed surface products fail at $O(h^3)$ ($5.01\times 10^{-6}$).

## 4. Quartic Form-Factor $\mathcal{E}_2$: UV Finiteness, Complex Wedges, and OS2 Audit

- **Tree-level ghost freedom & complex wedges:** $\mathcal{E}_2(k^2) = e^{-s_{\min}^2 k^4}$ has no finite complex poles and decays on both the Euclidean ($\theta=0$) and Lorentzian ($\theta=\pi/2$) axes, while diverging in the $45^\circ$ complex-$k_0$ wedges (leaving all-orders Lorentzian unitarity `[OPEN]`).
- **2-loop Euclidean prototype (`[ILLUSTRATION]`):** The $D=6$ two-loop integral obeys $I_{\mathrm{GS}}(s_{\min}) = 5.6986\times 10^{-6}\,s_{\min}^{-3}$.
- **OS2 Hankel-matrix audit (`[DERIVED]`):** By Bernstein's theorem, finite $s_{\min}>0$ strictly violates OS2 at Planckian separations ($\lambda_{\min}/\lambda_{\max} = -3.19\times 10^{-2}$ on $[0.1,3.1]\sqrt{s_{\min}}$) while recovering OS2 exponentially in the infrared ($-6.04\times 10^{-10}$ on $[14,17]\sqrt{s_{\min}}$) and strictly as $s_{\min}\to 0$.

## 5. Consistent $\mathcal{E}_2$ Spectral Regularization of Induced $G$ and Vacuum Energy

Evaluating both heat-kernel spectral moments under canonical $g(\lambda) = \mathcal{E}_2(\lambda) = e^{-s_{\min}^2\lambda^2}$ gives $I_1^{\mathcal{E}_2}s_{\min} = \sqrt{\pi}/2 = 0.886227$ and $I_0^{\mathcal{E}_2}s_{\min}^2 = 1/4 = 0.2500$, yielding:

$$G = \frac{24\sqrt{\pi}\,c^3 s_{\min}}{\hbar\mathcal{A}_1}, \qquad N_G^{\mathcal{E}_2} = 24\sqrt{\pi} = 42.5389.$$

For the minimal Standard Model ($N_s=4, \xi=0, N_{\mathrm{Weyl}}=45, N_v=12$), $\mathcal{A}_1 = +1$ gives canonical $s_{\min} = 6.1409\times 10^{-72}\,\mathrm{m}^2$, $\sqrt{s_{\min}} = 2.4781\times 10^{-36}\,\mathrm{m}$, and $M_{\mathrm{UV}} = 7.963\times 10^{19}\,\mathrm{GeV}$ (while conformal $\xi=1/6$ yields $\mathcal{A}_1=-3 \implies G<0$). The uncancelled quartic vacuum term ($\mathcal{A}_0 = -62$) yields $\rho_{\mathrm{vac}}^{\mathcal{E}_2} = -1.97\times 10^{78}\,\mathrm{GeV}^4$ ($10^{124.89}\rho_\Lambda$, explicitly `[OPEN]`).

## 6. Closed Five-Step Chain to Internal Phase Time & Constant Horizon $a_0$

From $\mathbf{\Psi}[\Sigma]$ (no bare $G$) $\to$ one-loop induced Einstein--Hilbert $\to$ $G_{\mu\nu} = 8\pi G T_{\mu\nu}/c^4$ (WEP) $\to$ own-path Compton clock $\omega_C = mc^2/\hbar$ $\to$ universal weak-field clock rate $d\tau/dt = (1+\Phi/c^2)\sqrt{1-v^2/c^2}$: mass cancels across $e^-, p, {}^{28}\mathrm{Si}, {}^{133}\mathrm{Cs}$ to $4.4\times 10^{-16}$, WKB free fall cancels mass to $1.8\times 10^{-15}\,\mathrm{m\,s}^{-2}$, CERN muon ring matches Bailey+ 1977 ($64.431$ vs. $64.419\pm 0.058\,\mu\mathrm{s}$, $+0.20\sigma$), and MICROSCOPE matches $\eta = 0$ at $+0.55\sigma$. From null horizon contours, $T_{\mathrm{loop}} = \hbar H_0/(4\pi^2 k_B) = 4.240\times 10^{-31}\,\mathrm{K}$ fixes constant $a_0 = cH_0/(2\pi) = 1.0457\times 10^{-10}\,\mathrm{m\,s}^{-2}$ ($H_0 = 67.627\,\mathrm{km\,s}^{-1}\mathrm{Mpc}^{-1}$) and Bose–Einstein RAR $\tilde{\nu}(y) = 1/(e^{\sqrt{y}}-1)$.

## 7. Path-Contour Superposition Overlaps: Unitary No-Go vs. Stochastic Six-Bound Audit

- **Pure unitary $\mathbf{\Psi}[\Sigma]$ (`[DERIVED]`):** Adiabatic static Newtonian contour dressing recoheres identically ($\Gamma_{\mathrm{static,recomb}} \equiv 0$); quadrupole graviton radiation ($N_{\mathrm{rad}} = 3.7\times 10^{-78}$) and de Sitter horizon flux ($\Gamma_{\mathrm{hor}}^{\mathrm{dS}} = 1.8\times 10^{-174}\,\mathrm{s}^{-1}$) are $>60$ orders of magnitude below laboratory sensitivity.
- **Stochastic colored+dissipative extension (`[POSTULATE]`):** With $r_{\mathrm{loc}} = 0.205\,\mathrm{pm}$, $\Omega_c = 10^6\,\mathrm{rad\,s}^{-1}$, $T_n = 2.7255\,\mathrm{K}$ (all three scales `[OPEN]`), exact 3D granular local-density DP passes **all 6 empirical bounds** (Donadi+ 2021, Earth/cryo heat, IGM protons, LISA Pathfinder $115\times$ safe, Fadel $3.3\times 10^3\times$ / $1.7\times 10^3\times$ safe, Vinante+ 2020 $4.7\times 10^7\times$ safe), placing $\tau_{\mathrm{crit}} = 9.97\,\mathrm{ms}$ at $^{28}\mathrm{Si}$ $M_{\mathrm{crit}} = 7.15\text{--}9.88\times 10^{12}\,\mathrm{amu}$ ($R_0 = 1.068\text{--}1.189\,\mu\mathrm{m}$) or $^{197}\mathrm{Au}$ $4.68\text{--}6.47\times 10^{12}\,\mathrm{amu}$ ($458\text{--}510\,\mathrm{nm}$).

See `Master_Functional_Psi_Sigma_v4_0_0.pdf` for complete step-by-step proofs, tables, figures, and bibliography.
