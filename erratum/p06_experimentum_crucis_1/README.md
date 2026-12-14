# Experimentum Crucis 1: Cryogenic Meissner-Trap Flux Dynamics, Seven-Bound Empirical Safety Audit, Surface-Spin Echo, and the Unshielded $R = 8\,\mu\mathrm{m}$ $^{208}\mathrm{Pb}$ Zero-Field Free-Fall QGEM Regime

**Author:** H. Pavliuk (Hryhorii Pavliuk, ORCID: `0009-0000-0899-3463`), Independent Researcher  
**Permanent Article Concept DOI:** [`10.5281/zenodo.24339964`](https://doi.org/10.5281/zenodo.24339964) (Version `6.2.0`, 2026-12-14)  
**Core Research Treatise Concept DOI:** [`10.5281/zenodo.24747001`](https://doi.org/10.5281/zenodo.24747001) (Version `2.8.3`, 457 pp., 11 chapters, 112 Lean 4.36.0 theorems)  
**Lean 4.36.0 Formal Verification:** `Formal_Lean4_Verification/` (112 audited theorems, 767 checks across 38 live JSONs, `0 sorry`)  
**Repository:** [https://github.com/hrpavliuk-byte/Unified-Phase-Dynamics-Feynman-Path-Contours](https://github.com/hrpavliuk-byte/Unified-Phase-Dynamics-Feynman-Path-Contours)  
**License:** CC-BY-4.0

---

## Summary of Version `6.2.0` Results

- **Quantized Emergent Geometry Without a Fundamental Graviton ($G_{\mathrm{bare}} \equiv 0$, Lean 4 Thm. 2.13):** Core unitary UPD induces Einstein--Hilbert gravity purely from quantum matter/gauge contours ($G_{\mathrm{ind}}^{-1} = A_1/(48 s_{\min})$), so metric perturbations propagate as collective spin-2 quasiparticles governed by $G_{\mathrm{LW}}^{(2)}(k)$ without requiring an elementary UV graviton. A positive free-fall QGEM signal ($\mathcal{C}(t_\pi) > 0$) therefore tests the quantum coherence of emergent contour-induced geometry. All 7-bound safety, Meissner-trap, electromagnetic no-go, and $R = 8.0\,\mu\mathrm{m}$ $^{208}\mathrm{Pb}$ QGEM calculations remain unchanged and are accompanied by bundled standalone **Lean 4.36.0** verification (`Formal_Lean4_Verification/`).

- **Core Unitary Master Functional vs. Optional Collapse Extension:** Core unitary Unified Phase Dynamics (UPD), governed by the double-quartic Anselmi--Piva fakeon propagator $G_{\mathrm{LW}}^{(2)}(k) = [k^2(1 + s_{\min}^2 k^4)^2]^{-1}$ ($s_{\min} = \ell_P^2/48$, $M_{\mathrm{UV}} = \sqrt{48}\,M_{\mathrm{Pl}}$), interprets the heavy complex-conjugate fakeon sector geometrically as the collective, non-propagating dispersive response summing short-distance virtual phase and geometric fluctuations inside an elementary four-volume $\sqrt{s_{\min}} \times \tau_{\mathrm{acausal}}$ with $\operatorname{Im}\mathcal{A}_{\mathrm{fakeon}}^{\mathrm{heavy}} \equiv 0$. It therefore predicts zero spontaneous spatial collapse ($\Gamma_{\mathrm{collapse}}^{\mathrm{core}} \equiv 0$), zero anomalous heating, and positive gravitational entanglement in QGEM. On Earth, both UV corrections ($(s_{\min}/R^2)^2 = 7.23\times 10^{-123}$ at $R = 8.0\,\mu\mathrm{m}$) and IR Khronon tidal enhancements ($\mathcal{Q}_D - 1 < 10^{-20}$) are completely screened.
- **Seven-Bound Empirical Safety Audit (Gran Sasso HPGe + XENONnT + Five Bounds):**
  - Markovian white-noise gravitational collapse at $r_{\mathrm{loc}} = 205\,\mathrm{fm}$ is excluded by $1.83\times 10^7\times$ (Gran Sasso HPGe), $1.06\times 10^{10}\times$ (XENONnT keV X-rays, $R_0 > 0.45\,\mathrm{nm}$), and $1.46\times 10^4\times$ (Earth geothermal heat flux).
  - The optional colored, dissipative non-Markovian collapse extension ($\Omega_c = 10^6\,\mathrm{rad\,s}^{-1}$, $T_n = 2.7255\,\mathrm{K}$) clears all 7/7 empirical bounds: HPGe ($1.26\times 10^{23}\times$), XENONnT ($2.18\times 10^{14}\times$), Earth heat ($4.82\times 10^{11}\times$), dissipative friction ($4.54\times 10^{11}\times$), Vinante cryogenic cantilever ($2.92\times 10^7\times$), Bild/Fadel sapphire cat ($3.31\times 10^3\times$), and LISA Pathfinder ($116.4\times$, tightest existing constraint).
- **Physical Exclusion of Candidate Levitation Architectures:**
  - *Sub-micron optical $^{28}\mathrm{Si}$ nanospheres:* An $R = 81.1\,\mathrm{nm}$ $^{28}\mathrm{Si}$ sphere ($M = 5.204\times 10^{-18}\,\mathrm{kg} = 3.134\times 10^9\,\mathrm{amu}$, $N_{\mathrm{Si}} = 1.12\times 10^8$) has hour-scale gravitational self-energy time $\tau_{\mathrm{sphere}} = 3943\,\mathrm{s}$ (incoherent nuclear sum $\tau_{\mathrm{nuc}} = 1.12\times 10^6\,\mathrm{s}$); reaching $\tau_{\mathrm{coll}} = 10.0\,\mathrm{ms}$ in $^{28}\mathrm{Si}$ requires $R = 1.067\,\mu\mathrm{m}$ ($d \gg 2R$) or $1.189\,\mu\mathrm{m}$ ($d = 2R$), where optical photon recoil and gas scattering at $10^{-14}\,\mathrm{mbar}$ overwhelm spatial coherence ($\mathrm{SNR} = 0.43:1$).
  - *Static sub-micron $^{192}\mathrm{Os}$/$^{208}\mathrm{Pb}$ superconducting traps:* Enforcing spherical demagnetization $B_{\mathrm{op}} < \frac{2}{3}B_c$ couples paramagnetic surface unpaired electron spins ($\sigma_s \approx 10^{17}\,\mathrm{m}^{-2}$) to the static levitation gradient, yielding $\Gamma_{\mathrm{spin}}^{\mathrm{stat}} = 8.92\times 10^{14}\,\mathrm{s}^{-1}$ ($479\,\mathrm{nm}$ $^{192}\mathrm{Os}$) and $2.25\times 10^{10}\,\mathrm{s}^{-1}$ ($631\,\mathrm{nm}$ $^{208}\mathrm{Pb}$), while collinear Casimir--Polder phase exceeds gravity by $>10^6\times$. Static magnetic-trap interferometry is physically excluded, making free-fall trap release mandatory.
- **Four Solid-State Noise Channels & Two Electromagnetic No-Go Constraints:**
  - Anderson--Kim vortex flux creep, $1/f$ flux-driven heating (exceeding optional collapse heating by $>10^5\times$ in a $0.43\,\mathrm{mg}$ trap), surface-spin $1/f$ dephasing with exact zero-field Hahn-echo $\ln 2$ variance, and single-turn SQUID scaling ($0.3\,\mathrm{pm}/\sqrt{\mathrm{Hz}}$ at $R = 8.0\,\mu\mathrm{m}$ $^{208}\mathrm{Pb}$).
  - Uniform magnetic bias fields induce diamagnetic dipole--dipole coupling $\sim 10^{13}\times$ larger than gravity, enforcing $B_{\mathrm{res}} \le 1.41\,\mathrm{nT}$ (achievable inside expanding Pb-bag shields such as Gravity Probe B at $\le 0.01\,\mathrm{nT}$). A collinear conducting Faraday plate induces branch-asymmetric sphere--plate phases requiring picometer plate stability.
- **Unshielded Zero-Field Free-Fall QGEM Regime ($R = 8.0\,\mu\mathrm{m}$ $^{208}\mathrm{Pb}$):**
  - Two Type-I $^{208}\mathrm{Pb}$ spheres ($R = 8.0\,\mu\mathrm{m}$, $M = 2.43\times 10^{-11}\,\mathrm{kg} = 1.46\times 10^{16}\,\mathrm{amu}$, spacing $D = 200\,\mu\mathrm{m}$, splitting $d = 16\,\mu\mathrm{m}$, no plate, $B_{\mathrm{ff}} = 0$, $P = 10^{-16}\,\mathrm{mbar}$, $T = 10\,\mathrm{mK}$): differential Casimir--Polder ratio $\Delta\phi_{\mathrm{CP}}/\Delta\phi_{\mathrm{grav}} = 0.27 < 1$, $t_\pi = 0.130\,\mathrm{ms}$ (vertical drop $0.083\,\mu\mathrm{m}$), optional collapse contrast $\Gamma_{\mathrm{coll}} t_\pi = 4{,}268\times$, and two-sphere visibility $V_{\mathrm{QGEM}} = 87.2\%$ at $G_{\mathrm{stray}} = 10^{-6}\,\mathrm{T/m}$ ($94.6\%$ at $10^{-7}\,\mathrm{T/m}$), conditional on undemonstrated coherent splitting and interferometric witness readout.

## Reproduction

```bash
python -I code/verify_experimentum_crucis_1.py
```

Reproduces all 104 numerical macros (`numbers_experimentum_crucis_1.tex`), the full machine-readable output (`data/results_experimentum_crucis_1.json`), and both publication figures (`fig_meissner_flux_dynamics.png`, `fig_meissner_qgem_sweetspot.png`) in both structured (`code/` + `data/`) and flat layouts.

Cryptographic SHA-256 checksums for all package files are recorded in `MANIFEST_SHA256.txt`.
