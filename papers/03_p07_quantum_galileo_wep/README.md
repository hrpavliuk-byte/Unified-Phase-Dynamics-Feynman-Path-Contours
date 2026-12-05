# Quantum Galileo and Equivalence Principles: Single-Frame Spin(3,1) Soldering, 1-Loop UV-Finite Quantum WEP Ward--Takahashi Proof, Axial Torsion Bounds, and 5-Experiment Audit

**Author:** H. Pavliuk (Hryhorii Pavliuk, ORCID: `0009-0000-0899-3463`), Independent Researcher
**Dedicated Permanent Concept DOI:** [`10.5281/zenodo.24408030`](https://doi.org/10.5281/zenodo.24408030)
**Core Monograph Permanent Concept DOI:** [10.5281/zenodo.24747001](https://doi.org/10.5281/zenodo.24747001)
**Edition:** Unified Phase Dynamics Programme (`5.0.0`)
**Repository:** [https://github.com/hrpavliuk-byte/Unified-Phase-Dynamics-Feynman-Path-Contours](https://github.com/hrpavliuk-byte/Unified-Phase-Dynamics-Feynman-Path-Contours)
**License:** CC-BY-4.0

---

## Summary of Unified Phase Dynamics Results (`5.0.0`)

- **1-Loop UV-Finite Quantum WEP Proof ($m_g^{\mathrm{ren}}/m_i^{\mathrm{ren}} \equiv 1$):**
  - Explicit 4D evaluation of gravitational self-energy $\Sigma_g^{(1\mathrm{L})}(p)$ and fermion--graviton vertex $\Gamma_{\mu\nu}^{(1\mathrm{L})}(p,p)$ under $G_{\mathrm{LW}}^{(2)}(k)$ ($M_{\mathrm{UV}} = 8.4586 \times 10^{19}\,\mathrm{GeV}$): strictly UV-finite with zero $1/\varepsilon$ counterterm ($I_0 = 0.5000$, $I_1 = \pi/4 = 0.7854$, universal UV coefficient $c_{\mathrm{univ}} = -23\pi/64 = -1.1290$).
  - Finite species-dependent radiative mass shifts $|\delta m_{\mathrm{rad}}^{(1\mathrm{L})}/m|$: $^{48}\mathrm{Ti}$ (`1.78e-34`), $^{195}\mathrm{Pt}$ (`2.85e-33`), $^{85}\mathrm{Rb}$ (`5.51e-34`), $^{87}\mathrm{Rb}$ (`5.77e-34`), Earth (`6.15e-35`), Moon (`4.53e-35`).
  - Exact $\mathrm{SDiff}(\mathcal{M})$ Ward--Takahashi cancellation ($d_e \equiv 0$): $|\delta\eta_{\mathrm{WEP}}^{(1\mathrm{L})}| < 1.00 \times 10^{-16}$ across all six species (verified by comparing independent 4D Feynman vertex assembly and dual-number self-energy differentiation).
  - Hypothetical non-universal dilaton $2\sigma$ bounds: $|d_e| < 3.75 \times 10^{-5}$ (MICROSCOPE), $< 8.66 \times 10^{-4}$ (LLR), $< 7.68 \times 10^{-3}$ (Stanford).
- **Single-Frame $\mathrm{Spin}(3,1)$ Soldering & Damour--Donoghue Charges:** Exact classical monopole WEP ($\eta_{\mathrm{mono}} \equiv 0$, LEO Ti--Pt drop difference `0.00 m`) across $^{48}\mathrm{Ti}$, $^{195}\mathrm{Pt}$, $^{9}\mathrm{Be}$, $^{85}\mathrm{Rb}$, $^{87}\mathrm{Rb}$, Earth, and Moon.
- **Higher-Order Spin Bounds (100% polarized $^{48}\mathrm{Ti}$ in LEO):** MPD spin--curvature dipole `2.34e-29`; Einstein--Cartan axial torsion `7.68e-59` (**43.5 orders below MICROSCOPE**).
- **Quantum Galileo & Five-Experiment Audit (5/5 PASS within $\pm 0.56\sigma$):** Stanford $\Delta\phi = 1.44 \times 10^8\,\mathrm{rad}$, atom-chip $\Delta\Phi = 79.66\,\mathrm{rad}$ ($\tau(^{87}\mathrm{Rb}) \ge 4.11 \times 10^5\,\mathrm{yr}$), IR Q_D Phase Medium LEO screening $10^{-119744}$; MICROSCOPE (`+0.56 sigma`), Eöt-Wash (`-0.17 sigma`), Stanford (`-0.31 sigma`), LLR (`+0.19 sigma`), PSR J0337+1715 (`+0.26 sigma`).

## Reproduction

```bash
python -I code/verify_quantum_galileo_wep.py
```

Reproduces all numerical benchmarks, tables, and `fig_quantum_galileo_wep.png` (300 dpi) in both structured and flat layouts.

Cryptographic checksums for all package files are recorded in `MANIFEST_SHA256.txt`.
