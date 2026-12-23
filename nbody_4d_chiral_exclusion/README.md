# Four-Dimensional Chiral Cell-Exclusion Operator, Collision-Free Three-Body and N-Body Dynamics, and 20,000-Year Solar System Verification from the Flat-Complex Master-Functional

**Author:** H. Pavliuk (ORCID: [0009-0000-0899-3463](https://orcid.org/0009-0000-0899-3463)), Independent Researcher  
**Permanent Concept DOI:** [10.5281/zenodo.25551988](https://doi.org/10.5281/zenodo.25551988) (v1.0.0: `10.5281/zenodo.25551989`)  
**Version:** v1.0.0 (December 23, 2026)  
**License:** CC-BY-4.0  
**Companion Master-Functional Treatise Concept DOI:** [10.5281/zenodo.25545172](https://doi.org/10.5281/zenodo.25545172)  
**Core Repository:** [Unified-Phase-Dynamics-Feynman-Path-Contours](https://github.com/hrpavliuk-byte/Unified-Phase-Dynamics-Feynman-Path-Contours)

---

## Executive Summary

This standalone archival package provides the complete 18-page APS `revtex4-2` manuscript (`Pavliuk_2026_4D_Chiral_Exclusion_CollisionFree_NBody_SolarSystem.pdf`), single-file LaTeX source (`Pavliuk_2026_4D_Chiral_Exclusion_CollisionFree_NBody_SolarSystem.tex`), six self-contained Python/SymPy/SciPy/Numba verification scripts, four multi-panel high-resolution figures, JSON audit logs, and standalone pure **Lean 4.36.0** formal proofs (`import Std` only, zero `sorry`, zero warnings, zero custom axioms).

### Key Verified Results

1. **Microscopic 4D Derivation of `w_LW2(u)` from `M_4D` (`sector10_saw_phase_derivation_w_lw2.py`):**
   - Exact Hodge splitting $\Lambda^2(\mathbb{R}^4) = \Lambda^2_+ \oplus \Lambda^2_-$ ($\mathrm{Spin}(4) = SU(2)_+ \times SU(2)_-$) and exact 4D $D_4$ chiral isotropy ($\langle|\mathbf{b}^+|^2\rangle = \langle|\mathbf{b}^-|^2\rangle = 432/576 = 3/4$, $\langle\mathbf{b}^+\cdot\mathbf{b}^-\rangle = 0$ over all 576 link pairs).
   - Five-state coherent cell-exclusion generator $\mathbf{M}_{4D}$ with purely imaginary spectrum $\{0, \pm i, \pm i\}$ satisfying $\langle 0_{\mathrm{free}}|\exp(u\mathbf{M}_{4D})|\Pi_+,\mathrm{occ}\rangle \equiv 1 - \cos u - \frac{1}{2}u\sin u \equiv w_{\mathrm{LW2}}(u)$, algebraic partition conservation $v_0 + v_1 + v_3 \equiv 1$, and resolvent $[z(1+z^2)^2]^{-1}$ (explaining exponent $n = 2$ from $D = 4$ with zero new parameters).
   - Two honest lattice no-go theorems on 4D $D_4$: exact SAW enumeration through $L = 4$ ($1, 24, 552, 12\,504, 281\,112$) and $N = 8{,}000$ random-turn $SU(2)_+ \times SU(2)_-$ Monte Carlo (`min trace = +0.5579 > 0`) proving incoherent random-sign turns decay monotonically and isolating coherent proper-time phase progression $e^{i\tau/s_{\min}}$ as the exact microscopic postulate.

2. **Collision-Free Three-Body & N-Body Dynamics (`sector11_three_body_simulator_psi_mod.py`):**
   - Exact SymPy Euler--Lagrange verification of 3-body 1PN Einstein--Infeld--Hoffmann (EIH) acceleration (`rel_err = 1.059e-14`).
   - Exact closed-form elementary elliptical orbits for arbitrary $(m_1, m_2, m_3)$ inside the UV core ($r_{ij} \ll \sqrt{s_{\min}}$, $\Omega_{\mathrm{core}} = \sqrt{8\sqrt{6}\,G M_{\mathrm{tot}}/\ell_P^3}$) and all-scale arbitrary-mass Lagrange equilateral orbits (while strictly respecting Bruns--Poincare--Morales--Ramis non-integrability in the IR).
   - Direct head-on symmetric triple collision passes smoothly through $R = 0$ ($a(0) \equiv 0$, $v_{\max}$ accurate to `3.93e-5`, 4-bounce $|\Delta E/E| = 8.07\times 10^{-11}$); fixed-step symplectic Yoshida-4 integration achieves `1.2e12x` (Burrau) and `3.2e10x` (triple collision) superior stability over Newton with zero KS regularization.
   - At identical peak force ceiling $F_{\max}$, $\mu_{\mathrm{LW2}}$ outperforms standard Plummer softening by **`45,536x`** on live Figure-Eight orbits and **`77,445x`** in long-range force accuracy at $r = 30\sqrt{s_{\min}}$.
   - Live 20-year 3D Sun--Earth--Moon simulation (`1PN EIH + Solar/Earth J_2`, $|\Delta E/E| = 1.36\times 10^{-13}$) reproduces lunar 8.96-yr apsidal & 18.83-yr nodal cycles, three-body relativistic de Sitter precession (`+1.71"/cy` vs `+1.92"/cy`), Earth $J_2$ shifts (`-14.26"/yr` node, `+8.02"/yr` perigee), and null Nordtvedt SEP polarization ($\eta_N = 0$, `0.0 mm`).

3. **Emergent Time & Chaos Boundary (`sector12_emergent_time_chaos_audit.py`):**
   - Classical gravitational clock slowing alone rescales $\lambda_\tau \approx \lambda_t / \langle C \rangle > 0$ (`1.0174` vs `1.0192`).
   - Exact timeless Page--Wootters evolution $\hat{\mathcal{H}}_{\mathrm{tot}}|\mathbf{\Psi}_{\mathrm{mod}}\rangle = 0$ maintains constant state overlap (`drift = 6.6e-13`, $\lambda_{\mathrm{state}} \equiv 0$) and suppresses centroid divergence by `568x-855x`, bridging to macroscopic chaos via the Ehrenfest time $t_E = t_L \ln(S/\hbar)$.

4. **20,000-Year 3D Nine-Body Solar System Verification (`sector13`, `sector14`, `sector15`):**
   - 100-year `DOP853` run: Mercury `+42.976"/cy` vs GR/MESSENGER `+42.980"/cy` (`0.009%`), Venus `+8.640"/cy`, Earth `+3.851"/cy`, Mars `+1.351"/cy` (`0.037%`), plus MESSENGER $3\sigma$ softening wall $\ell_{\mathrm{eff}} \le 0.04\,\mathrm{AU}$ ($5.98\times 10^6\,\mathrm{km}$).
   - Continuous 20,000-year symplectic arc (`8000 BCE -> J2000 -> +12000 CE`, `12.175M` Yoshida-4 steps, zero secular energy drift, end $|\Delta E/E| \le 3.0\times 10^{-10}$) matching inner planetary periods to `0.0007%-0.0034%` vs NASA JPL, Early Holocene Earth eccentricity $e(\text{8000 BCE}) = 0.01944$ (`<0.5%` vs Laskar La2004), and anti-phase Jupiter--Saturn exchange.

5. **Standalone Lean 4.36.0 Formal Proofs (`M4D_NBody_Formal_Proofs.lean`, `M4D_NBody_Ledger_Checks.lean`):**
   - 7 universal/exact algebraic theorems (`3` strictly zero-axiom) + 34 zero-axiom rational checks across all 6 computational modules (`ALL_PASSED = True`).

---

## Reproducibility

```bash
# Run Lean 4.36.0 formal proofs and rational ledger verification (~9 s)
python -u -I -W error::RuntimeWarning verify_nbody_lean4.py

# Re-run fast computational modules (Sectors 10-13) + Lean 4
python -u -I -W error::RuntimeWarning run_all_nbody_verification.py --fast

# Re-run full suite including both 10,000-year Solar System runs (Sectors 10-15) + Lean 4
python -u -I -W error::RuntimeWarning run_all_nbody_verification.py

# Recompile PDF from single-file LaTeX source
tectonic Pavliuk_2026_4D_Chiral_Exclusion_CollisionFree_NBody_SolarSystem.tex
```

## Companion Unified Phase Dynamics Portfolio (Permanent Zenodo Concept DOIs)

- **Consolidated UPD Monograph:** [10.5281/zenodo.24747001](https://doi.org/10.5281/zenodo.24747001)
- **Unified Wave-Vortex Dynamics (UWVD):** [10.5281/zenodo.24966404](https://doi.org/10.5281/zenodo.24966404)
- **Single-Action Emergent Gravity:** [10.5281/zenodo.24799502](https://doi.org/10.5281/zenodo.24799502)
- **Universal Emergent Gravitation:** [10.5281/zenodo.24348874](https://doi.org/10.5281/zenodo.24348874)
- **Experimentum Crucis 1:** [10.5281/zenodo.24339964](https://doi.org/10.5281/zenodo.24339964)
- **Pure Master-Functional Flat-Space Emergent Physics:** [10.5281/zenodo.25545172](https://doi.org/10.5281/zenodo.25545172)
