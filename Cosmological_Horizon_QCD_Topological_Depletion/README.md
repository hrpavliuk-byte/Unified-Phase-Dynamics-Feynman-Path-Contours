# Cosmological Horizon Vacuum Energy from Non-Perturbative 4D SU(3) Topological Depletion

**Author:** H. Pavliuk (Hryhorii Pavliuk), Independent Researcher  
**ORCID:** [0009-0000-0899-3463](https://orcid.org/0009-0000-0899-3463)  
**Permanent Zenodo Concept DOI:** [10.5281/zenodo.25043319](https://doi.org/10.5281/zenodo.25043319)  
**License:** Creative Commons Attribution 4.0 International (CC-BY-4.0)  
**Related Consolidated Monograph Concept DOI:** [10.5281/zenodo.24747001](https://doi.org/10.5281/zenodo.24747001)  
**Related Concept DOIs:** [10.5281/zenodo.24799502](https://doi.org/10.5281/zenodo.24799502) (Single-Action Emergent Gravity), [10.5281/zenodo.24315867](https://doi.org/10.5281/zenodo.24315867) (4D $SU(3)$ Yang--Mills on $\mathbb{R}^4$), [10.5281/zenodo.24500936](https://doi.org/10.5281/zenodo.24500936) (4D Voronoi--Delaunay Gauge Theory)

---

## Overview

This repository and Zenodo deposit archive the complete 22-page manuscript (`Pavliuk_2026_Cosmological_Horizon_QCD_Topological_Depletion.pdf`, `.tex`), zero-drift numerical macro file (`numbers.tex`), four publication-grade figures (`figures/`), raw FP64 GPU 4D $SU(3)$ lattice JSON checkpoints (`data/`), and reproducible symbolic/numerical verification scripts (`code/`) for:

> *Cosmological Horizon Vacuum Energy from Non-Perturbative 4D $SU(3)$ Topological Depletion: Chern--Simons 3-Form Mechanism, 3-Spacing Continuum Lattice Study, $N_f = 2+1$ Chiral EFT, and DESI DR2 Accretion Constraints*

### Key Verified Findings

1. **Covariant Chern--Simons 3-Form $C_3$ Mechanism:**
   - Exact smooth-$S^4$ redshift no-go ($V_4^{\mathrm{skin}} = 4\pi^2 \xi^2 L^2 \propto L^2$).
   - Composite QCD 3-form $C_3$ with HDJ boundary term gives strictly positive $\rho_{C_3} = +f^2/(2\chi) > 0$, exact $w \equiv -1$, Birkhoff bypass ($\partial_\mu(f/\chi) \equiv 0$), strong-CP nEDM safety ($\theta_{\mathrm{eff}} = 1.25 \times 10^{-21} \ll 10^{-10}$), smooth high-$T$ turn-off $\rho_{C_3}(T) \to 0$ for $T \gg 155\,\mathrm{MeV}$ (BBN/inflation safety), and identically vanishing linear cosmological perturbations ($\delta\rho_{C_3} \equiv \delta p_{C_3} \equiv \delta q_i \equiv \delta\Pi_{ij} \equiv 0$, $\Phi = \Psi$, zero ghosts).

2. **Hartle--Hawking Localization and Honest $O(2\pi)$ Corridor:**
   - Local covariant Euclidean action $I_E(L) = -\pi L^2 / G = -S_{\mathrm{dS}}(L)$ localizes $P(L) \propto \exp(+S_{\mathrm{dS}}(L))$ onto the stability boundary $L_{\max}$ with fractional width $(2 S_{\mathrm{dS}})^{-1} = 1.52 \times 10^{-123}$.
   - Explicitly compares Horizon IR Mode Capacity ($\eta = 1/(2\pi)$), the Generalized Second Law (GSL) thermodynamic maximum ($L_{\mathrm{GSL}} = (6 G \chi \xi)^{-1}$), and the strict Bekenstein bound ($\eta = 1$).

3. **3-Spacing FP64 GPU 4D $SU(3)$ Continuum Study ($16^4, 20^4, 24^4, 28^4$):**
   - Flat interior plateau confirmed out to $z = 2.50\,\mathrm{fm}$ on $20^4$ ($5.00\,\mathrm{fm}$), volume-invariant $\chi_{\mathrm{bulk}}$ ($-0.40\sigma$), and approach to continuum pure-$SU(3)$ $\chi_{\mathrm{bulk}}^{1/4} = 188.2\,\mathrm{MeV}$ on $28^4$ ($\beta = 5.85$, $a = 0.123\,\mathrm{fm}$).
   - Parameter-free 3-point continuum extrapolations ($a = 0.250, 0.171, 0.123\,\mathrm{fm}$, matched $R_{\mathrm{cool}} \approx 0.43\,\mathrm{fm}$):
     - **Frozen-holonomy Meissner screening:** survives at $+4.3\sigma$ with $\xi_\chi(0) = 0.366 \pm 0.086\,\mathrm{fm}$ ($O(a^2)$, $\chi^2/\mathrm{dof} = 0.72/1$).
     - **Open causal boundary (L\"uscher--Schaefer cut):** vanishes as $O(a)$ to $-0.067 \pm 0.149\,\mathrm{fm}$ ($-0.45\sigma$).
   - Explicitly documents and excludes two audited thermal-profile lattice artifacts (isotropic $a(\beta(z))^4$ modulation and strong-coupling high anisotropy $\gamma_0 = 10$).

4. **Dynamical $N_f = 2+1$ Light Quarks:**
   - Di Vecchia--Veneziano--Witten 3-flavor BVP ($\chi_{\mathrm{QCD}}^{1/4} = 75.27\,\mathrm{MeV}$) with Tolman crossover ($T_c = 155\,\mathrm{MeV}$) yields $\xi_\chi^{\mathrm{QCD}} = +0.2105\,\mathrm{fm}$ ($+0.2093\,\mathrm{fm}$ for split $155/270\,\mathrm{MeV}$), with zero $1.46\,\mathrm{fm}$ pion-tail blowup.

5. **DESI DR2, Supernovae, Full Planck Prior, RSD Growth, and ISW:**
   - Hawking's Area Theorem enforces $w \ge -1$ (forbidding phantom dark energy).
   - Under the full Planck 2018 compressed CMB prior ($\theta_* + \omega_c = 0.1200 \pm 0.0012$), discrete non-phantom horizon accretion retains a $2.75\sigma$--$3.22\sigma$ preference over $\Lambda$CDM on DESI DR2 + DES-Y5 ($1.65\sigma$--$1.73\sigma$ on Pantheon+), improves linear growth $f\sigma_8(z)$ on 18 RSD points ($\Delta\chi^2_{\mathrm{RSD}} = -1.66$), and predicts a falsifiable ISW$\times$galaxy tomographic sign-flip ($-2.5\%$ at $z=0.05$ to $+4.1\%$--$+7.2\%$ at $z=0.50$--$1.00$), while unconstrained phantom CPL achieves a lower $\chi^2$ once the full Planck $\omega_c$ prior is enforced.

---

## Deposit Structure

- `Pavliuk_2026_Cosmological_Horizon_QCD_Topological_Depletion.pdf` --- Compiled 22-page camera-ready manuscript (0 overfull boxes).
- `Pavliuk_2026_Cosmological_Horizon_QCD_Topological_Depletion.tex`, `numbers.tex` --- LaTeX source and auto-generated zero-drift numerical macros.
- `figures/` --- Four 300-DPI figures (`fig1_horizon_profiles.png` through `fig4_desi_accretion_growth_isw.png`).
- `data/` --- Verified FP64 GPU 4D $SU(3)$ lattice checkpoints (`gpu_su3_horizon_results.json`, `gpu_su3_clean_continuum_results.json`).
- `code/` --- Reproducible Python/SymPy/OpenCL verification and build scripts.
- `CITATION.cff`, `LICENSE`, `requirements.txt`, `MANIFEST_SHA256.txt` --- Standardized citation, CC-BY-4.0 license, Python dependencies, and cryptographic checksums.
