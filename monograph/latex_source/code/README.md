# Unified Phase Dynamics Living Monograph — Consolidated Simulation Suite

All 30 verification, macro-generation, and figure-building scripts in `treatise_en/code/`
are organized into **6 self-contained domain modules** plus **1 master runner**
(`run_all_monograph_simulations.py`), while preserving 100% of every JSON ledger contract
consumed by `formal_lean4/generate_and_verify_lean4_ledgers.py`.

## Quick Commands
```bash
python -u -I -W error::RuntimeWarning run_all_monograph_simulations.py --list
python -u -I -W error::RuntimeWarning run_all_monograph_simulations.py --verify-json-contracts
python -u -I -W error::RuntimeWarning run_all_monograph_simulations.py --fast
python -u -I -W error::RuntimeWarning sim_03_galaxies_gaia_lensing_h69.py --task v28_ad087_h69_a0_recalc
```

## Domain Module Map

| Module | Task | Speed | Consolidated From | Description |
| :--- | :--- | :--- | :--- | :--- |
| `sim_01_foundations_casimir_wep.py` | `foundational_theorems` | `fast` | `verify_foundational_theorems.py` | Foundational theorems & Ch. 1-2 analytical proofs |
| `sim_01_foundations_casimir_wep.py` | `d300_uv_threshold_matching` | `fast` | `verify_d300_uv_threshold_matching.py` | UV threshold matching & 1-loop spectral coefficients |
| `sim_01_foundations_casimir_wep.py` | `v27_null_winding_QD_bridge` | `fast` | `verify_v27_null_winding_QD_bridge.py` | Null-winding contour bridge to IR Q_D response |
| `sim_01_foundations_casimir_wep.py` | `v26_thm211_fig` | `fast` | `generate_v26_thm211_fig.py` | Theorem 2.11 SO(10) sign-flip & S^4 UV-core figure |
| `sim_01_foundations_casimir_wep.py` | `numbers_bridges` | `fast` | `generate_numbers_bridges.py` | Deterministic macro generator for Bridges 1 & 2 (numbers_bridges.tex) |
| `sim_01_foundations_casimir_wep.py` | `zenodo_concept_dois` | `network` | `verify_zenodo_concept_dois.py` | Live Zenodo Concept DOI HTTP-200 & conceptrecid verifier |
| `sim_02_yang_mills_hadrons_ns.py` | `ym_loop_r0_bridge` | `fast` | `verify_ym_loop_r0_bridge.py` | 4D SU(3) Yang-Mills loop-space & dual UV-floor bridge |
| `sim_02_yang_mills_hadrons_ns.py` | `v26_yjunction_repulsion_tov` | `medium` | `verify_v26_yjunction_repulsion_tov.py` | Y-junction sigma-omega repulsion & continuous SLy4 TOV solver |
| `sim_02_yang_mills_hadrons_ns.py` | `s3_mclerran_reddy_shell` | `fast` | `verify_S3_mclerran_reddy_shell.py` | Quarkyonic McLerran-Reddy momentum-shell cross-check |
| `sim_02_yang_mills_hadrons_ns.py` | `s3_yjunction_bag_quarkyonic` | `fast` | `verify_S3_yjunction_bag_quarkyonic.py` | Y-junction bag quarkyonic EOS audit |
| `sim_02_yang_mills_hadrons_ns.py` | `s1_s2_s3_stresstests` | `medium` | `solve_S1_S2_S3_stresstests.py` | Hadronic & neutron-star stress tests S1-S3 |
| `sim_03_galaxies_gaia_lensing_h69.py` | `v28_ad087_h69_a0_recalc` | `slow` | `verify_v28_ad087_h69_a0_recalc.py` | AD-087 live recalculation at H0=69.01 (SPARC, Gaia DR4, Lensing, KBC) -> numbers_ad087_h69_override.tex |
| `sim_03_galaxies_gaia_lensing_h69.py` | `d320_gaia_dr4_corrected` | `slow` | `verify_d320_gaia_dr4_corrected.py` | Full offline ESA Gaia DR4 1,008,830-star wide-binary & figure builder |
| `sim_03_galaxies_gaia_lensing_h69.py` | `d319_gaia_covariance` | `fast` | `verify_d319_gaia_covariance.py` | Shared-anchor Gaia DR4 full-covariance matrix audit |
| `sim_03_galaxies_gaia_lensing_h69.py` | `v28_b2_horizon_4pi2_modes` | `fast` | `verify_v28_b2_horizon_4pi2_modes.py` | Horizon S^2 UV-regulated spherical-harmonic 4*pi^2 mode-counting audit |
| `sim_04_cosmology_camb_pm_kbc.py` | `v28_rev167_camb_omega_a` | `slow` | `verify_v28_rev167_camb_omega_a.py` | Live CAMB + Planck 2018 + DESI DR2 + omega_a + PPN/Cherenkov -> numbers_rev167.tex |
| `sim_04_cosmology_camb_pm_kbc.py` | `v27_camb_massive_nu_theta` | `slow` | `verify_v27_camb_massive_nu_theta.py` | Massive-neutrino CAMB acoustic scale theta_* audit |
| `sim_04_cosmology_camb_pm_kbc.py` | `v26_so10_camb_lowell` | `slow` | `verify_v26_so10_camb_lowell.py` | Pre-inflationary SO(10) -> SM CAMB low-ell CMB scan |
| `sim_04_cosmology_camb_pm_kbc.py` | `a1_raychaudhuri_shear_128` | `slow` | `solve_A1_raychaudhuri_shear_128.py` | 128^3 3D Raychaudhuri shear & PM convergence solver |
| `sim_04_cosmology_camb_pm_kbc.py` | `icov_smoothed_convergence` | `slow` | `verify_icov_smoothed_convergence.py` | Smoothed I_cov 32^3-128^3 mesh convergence test |
| `sim_05_black_holes_s4_qnm.py` | `v26_dynamical_collapse_core` | `medium` | `verify_v26_dynamical_collapse_core.py` | 4th-order f(R) closed collapse, bounce & 21x21 Pade basin-of-attraction map |
| `sim_05_black_holes_s4_qnm.py` | `v27_fR_dss_junction` | `fast` | `verify_v27_fR_dss_junction.py` | Deruelle-Sasaki-Sendouda / Senovilla metric f(R) junction & double-layer audit |
| `sim_05_black_holes_s4_qnm.py` | `v27_s4_spectral_fR_core` | `fast` | `verify_v27_s4_spectral_fR_core.py` | Spectral S^4 de Sitter core f(R) fixed-point audit |
| `sim_05_black_holes_s4_qnm.py` | `v28_b3_inhomogeneous_s4_core_rw_echoes` | `medium` | `verify_v28_b3_inhomogeneous_s4_core_rw_echoes.py` | Smooth C^infty inhomogeneous S^4 core & Regge-Wheeler ODE echo audit |
| `sim_05_black_holes_s4_qnm.py` | `a4_ori_exact` | `fast` | `verify_A4_ori_exact.py` | Exact Ori inner-horizon mass-inflation suppression audit |
| `sim_06_flavor_sm_macros.py` | `v27_so10_nogo_and_tau_casimir` | `fast` | `verify_v27_so10_nogo_and_tau_casimir.py` | SO(10) no-go theorem & tau-modulus Casimir energy |
| `sim_06_flavor_sm_macros.py` | `v28_b1_modular_quark_hierarchy` | `fast` | `verify_v28_b1_modular_quark_hierarchy.py` | Z_3^ST modular quark mass hierarchy & SM+3nu_R Casimir shift |
| `sim_06_flavor_sm_macros.py` | `v28_seams_unified_tau_and_xi_bound` | `fast` | `verify_v28_seams_unified_tau_and_xi_bound.py` | Unified 15-observable modulus tau_q & shielded inflationary (n_s, r) corridor |
| `sim_06_flavor_sm_macros.py` | `numbers_v26` | `fast` | `generate_numbers_v26.py` | Deterministic macro generator for v2.6 (numbers_v26.tex) |
| `sim_06_flavor_sm_macros.py` | `numbers_v27` | `fast` | `generate_numbers_v27.py` | Deterministic macro generator for v2.7 & Lean 4 counts (numbers_v27.tex) |
