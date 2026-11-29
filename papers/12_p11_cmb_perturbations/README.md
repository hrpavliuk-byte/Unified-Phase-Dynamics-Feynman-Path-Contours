# CMB Acoustic Peaks, Non-Thermal Coherent Misalignment, and Linear Cosmological Perturbations in Covariant Model F (Branch 4 Paper 11)

**Author:** H. Pavliuk (Hryhorii Pavliuk, ORCID: `0009-0000-0899-3463`), Independent Researcher  
**Programme:** *Unified Phase Dynamics of Feynman Path Contours* — Branch 4 Complete 28-Paper Unified Programme (Paper 11, Version `4.2.0-B4`)  
**Permanent Concept DOI (Paper 11):** [`10.5281/zenodo.24301701`](https://doi.org/10.5281/zenodo.24301701)  
**Core Monograph Concept DOI:** [`10.5281/zenodo.24226129`](https://doi.org/10.5281/zenodo.24226129)  
**Repository:** [https://github.com/hrpavliuk-byte/Unified-Phase-Dynamics-Feynman-Path-Contours](https://github.com/hrpavliuk-byte/Unified-Phase-Dynamics-Feynman-Path-Contours)  
**License:** CC-BY-4.0

---

## Overview (`v4.2.0-B4`)

This standalone technical manuscript and reproducible computational verification package presents the Branch 4 (`v4.2.0-B4`) resolution of Cosmic Microwave Background (CMB) acoustic oscillations, the non-thermal coherent misalignment origin of `Omega_wave / Omega_b = 5.364`, and linear cosmological perturbation stability within **Single-Metric Covariant Model F** coupled to the **Two-Mode Causal Phase Medium**:

- **Non-Thermal Coherent Misalignment Origin (`v4.2.0-B4`, `[DERIVED]`/`[MODEL]`):** Integrates the exact radiation-era Klein-Gordon misalignment ODE (`DOP853`) for the `m_mode = 11.848 eV` 3D superfluid continuum mode (Paper P08) against the analytical Bessel solution `Gamma(5/4)(2/x)^(1/4) J_{1/4}(x)` (max error `9.38e-7`, `kappa_rad = 0.4026`). Oscillations begin at `T_osc = 53.02 TeV`, relaxing to cold dust (`<w> = -0.0014 -> 0`) with quantum-pressure sound speed `c_s^2(CMB) = 8.67e-58` (`c_s^2(Ly-alpha) = 1.17e-58`), matching Planck `Omega_wave / Omega_b = 5.364` at `phi_i = 3.274e11 GeV` (`10^11.52 GeV`) — converging directly onto the unified `10^10 - 10^11.5 GeV` intermediate boundary of the Core Monograph Ch. 5 Higgs metastability (`mu_inst`), Nelson-Barr CP (`M_NB`), and seesaw leptogenesis (`M_1 = 2.50e11 GeV`).
- **Coupled 5-ODE 6-Peak Relativistic Einstein-Boltzmann Verification (`v4.2.0-B4`, `[DERIVED]`/`[MODEL]`):** Independently of CAMB, direct 5-ODE tight-coupling integration plus exact spherical-Bessel line-of-sight projection at `z_* = 1090` reproduces all 6 Planck 2018 acoustic peaks (`ell_1 .. ell_6 = 1698.2`) within `1.7% - 4.6%` (`H_3/H_2 = 1.132` vs Planck `0.962` and pure-baryon `0.644` `[NO-GO]`).
- **Exact 1PN, Tensor-Speed & 4x4 FLRW Stability (`[DERIVED]`):** `c_T^2 === 1`, `c_S^2 === 1`, `c_V^2 = 2.0`, `alpha_1 = -4.00e-7`, `|alpha_2| < 1e-22`, `Delta G_BBN / G = -2.00e-7`, and `det A = k^4 (k^2 + m_chi^2)^2 > 0` across 9 decades (max relative error `8.65e-15`).
- **30-Order Recombination Screening & Full CAMB Concordance (`[DERIVED]`/`[MODEL]`):** At `z = 1100`, `Phi_chi / Phi_N = 1.22e-30` (`k_J = 3.99e8 h/Mpc`); full lensed CAMB spectra reproduce `ell_1 = 220`, `ell_2 = 536`, `ell_3 = 814` (`A_1/A_3 = 2.267` vs Planck `2.256`, pure-baryon failure `4.87`) with `0.42%` TT RMS across `ell in [30, 2000]`.

---

## Reproduction

```bash
python -I code/verify_p11_cmb_perturbations.py
```

Regenerates `data/results_p11_cmb_perturbations.json`, `numbers_p11_cmb_perturbations.tex` (51 macros), and `fig_p11_cmb_perturbations.png` (300 dpi, 4-panel).
