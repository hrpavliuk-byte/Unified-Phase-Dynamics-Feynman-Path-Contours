# Quantum Entanglement, Tsirelson CHSH Correlations, Cosmic Bell Two-Boundary Resolution, and the Channel III / BMV Macroscopic Cutoff

**Author:** H. Pavliuk (Hryhorii Pavliuk, ORCID: `0009-0000-0899-3463`), Independent Researcher  
**Dedicated Permanent Concept DOI:** [`10.5281/zenodo.24553270`](https://doi.org/10.5281/zenodo.24553270)  
**Core Monograph Concept DOI:** [`10.5281/zenodo.24226129`](https://doi.org/10.5281/zenodo.24226129)  
**Edition:** Branch 4 Unified Programme (`v4.2.0-B4`)  
**Repository:** [https://github.com/hrpavliuk-byte/Unified-Phase-Dynamics-Feynman-Path-Contours](https://github.com/hrpavliuk-byte/Unified-Phase-Dynamics-Feynman-Path-Contours)  
**License:** CC-BY-4.0

---

## Summary of Branch 4 Results (`v4.2.0-B4`)

- **Standard Quantum Mechanics Foundations (`[STANDARD QM]` / `[DERIVED]`):**
  - Antisymmetric singlet $|\Psi^-\rangle$ saturates the Tsirelson bound $|S_{\mathrm{CHSH}}| = 2\sqrt{2} = 2.8284$ (precision $4.44\times 10^{-16}$, Landau–Tsirelson operator identity $\mathcal{B}^2 = 4\mathbb{I} - [A_0,A_1]\otimes[B_0,B_1]$ verified to machine zero).
  - Three-qubit GHZ paradox achieves Mermin polynomial $\langle M_3\rangle = 4.0000$ vs. classical ceiling $2$.
- **Strict Relativistic No-Signaling (`[DERIVED]`):**
  - Verified algebraically and numerically across 21 evolution times, 19 analyzer angles, and variable remote Channel III Lindblad decoherence rates: $\max\|\Delta\rho_A\|_1 = 1.14\times 10^{-16}$ (PASS).
- **Cosmic Bell Horizon Bounce & Shannon DPI `[NO-GO]` (`[DERIVED]`):**
  - Rauch et al. (2018) quasars ($z_A = 0.27, z_B = 3.91, \theta = 150^\circ$) already overlap at $z_{\mathrm{common}} = 5.77$ (`12.82 Gyr` lookback), and even opposite CMB sky patches ($z_* = 1089.92, \theta = 180^\circ$, `27,179 Mpc` post-Big-Bang deficit) are causally closed by the vacuum-floor bounce ($N_{\min} = 73.9$ e-folds).
  - Shannon's Data-Processing Inequality proves `[NO-GO]` for classical past-only hidden signals traversing turbulent quasar plasma ($N_{\mathrm{scat}} = 10^{10} \implies \epsilon_{\max} = 3.07\times 10^{-10}$ per scattering to preserve Hall's $0.0463\,\mathrm{bits/pair}$).
- **Strictly Local ($v \le c_0$) Two-Boundary Timeless Resolution (`[DERIVED]`):**
  - Explicit wave-polarization measure $\rho_{\mathrm{2B}}(\lambda|a,b)$ on $\lambda \in [0, 2\pi)$ reproduces exact CHSH **$S = 2.828427 = 2\sqrt{2}$** (Tsirelson err `4.71e-16`) and the full singlet curve $E(a,b) = -\cos 2(a-b)$ (max abs err `5.55e-16`), enforces exact no-signaling marginals (`2.22e-16` Alice / `2.22e-16` Bob) with strict measure positivity ($\min\rho_{\mathrm{2B}} = 0.0108 > 0$), saturates Hall's optimal path information **$I_{\mathrm{2B}} = 0.0463\,\mathrm{bits/pair}$** with **`0.000` quasar DPI scattering loss**, and is supported by exact symbolic (`SymPy`) 3D Beltrami superfluid helicity conservation ($dH/d\lambda \equiv 0$).
- **Microscopic Immunity vs. Macroscopic $^{192}\mathrm{Os}$ Bell Cutoff & Dual-Arm BMV Fork:**
  - All optical, superconducting microwave, NV-center, and $^{87}\mathrm{Rb}$ Bell tests sit strictly below $\Gamma_{\mathrm{DP}} < 10^{-30}\,\mathrm{s}^{-1}$; $25\,\mathrm{kDa}$ macromolecules suffer visibility loss $4.00\times 10^{-15}$.
  - Superconducting Meissner $^{192}\mathrm{Os}$ ($R=479.0\,\mathrm{nm}$, $M=6.26\times 10^{12}\,\mathrm{amu}$, $\Gamma_{\mathrm{DP}}=100.0\,\mathrm{s}^{-1}$, $\Gamma_{\mathrm{env}}=0.380\,\mathrm{s}^{-1}$) crosses $S=2$ at **$t_{\mathrm{Bell}} = 3.47\,\mathrm{ms}$** ($3.45\,\mathrm{ms}$ total vs. $912.6\,\mathrm{ms}$ unitary; $1.73\,\mathrm{ms}$ dual-arm; $t_{\mathrm{GHZ}}=2.31\,\mathrm{ms}$). At $15\,\mathrm{ms}$, $S_{\mathrm{ChIII}}=0.628$ vs. $S_{\mathrm{Unitary}}=2.812$.
  - Dual-$^{192}\mathrm{Os}$ BMV fork ($D=10.96\,\mu\mathrm{m}$, $t_{\mathrm{BMV},\pi}=0.503\,\mathrm{s}$, $\Gamma_{\mathrm{DP}}/\Omega_{\mathrm{BMV}}=16.0$): Unitary QG reaches $C_{\max}=0.688$, $S_{\mathrm{Hor},\max}=2.354 > 2$; Channel III yields $C\equiv 0$, $S_{\mathrm{Hor}} \le 2.000$.

## Reproduction

```bash
python -I code/verify_p28_bell_entanglement.py
```

Generates `data/results_p28_bell_entanglement.json`, `numbers_p28_bell_entanglement.tex` (45 macros), and `fig_p28_bell_entanglement.png` (300 dpi) in both structured and flat layouts.
