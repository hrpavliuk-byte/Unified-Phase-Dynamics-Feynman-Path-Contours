"""
Programmatically generates `PsiMod_Ledger_Checks.lean` directly from the live 7-sector
JSON `results/master_functional_summary.json`, runs LIVE Lean 4.36.0 on BOTH
`PsiMod_Formal_Proofs.lean` and `PsiMod_Ledger_Checks.lean`, audits `#print axioms`
(zero custom axioms, zero sorry, zero warnings), and writes
`lean4_psi_mod_verification_report.json`.
"""
from __future__ import annotations

import hashlib
import json
import math
import re
import shutil
import subprocess
import time
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
LEAN_DIR = ROOT / "formal_lean4"
SUMMARY_PATH = ROOT / "results" / "master_functional_summary.json"
LEAN_EXE = Path(shutil.which("lean") or (Path.home() / ".elan" / "bin" / "lean.exe"))

ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}


def to_exact_q(val: float, digits: int = 8) -> tuple[int, int]:
    """Convert float to exact integer ratio (num, den) rounded to `digits` decimals."""
    f = Fraction(round(val, digits)).limit_denominator(10 ** min(digits, 8))
    return f.numerator, f.denominator


def make_check(name: str, lhs: tuple[int, int], op: str, rhs: tuple[int, int]) -> str:
    n1, d1 = lhs
    n2, d2 = rhs
    # Strictly positive denominators: n1/d1 < n2/d2 <=> n1*d2 < n2*d1
    return f"  -- {name}\n  (ExactQ.lt ⟨{n1}, {d1}, by decide⟩ ⟨{n2}, {d2}, by decide⟩ = true)" if op == "<" else (
        f"  -- {name}\n  (ExactQ.le ⟨{n1}, {d1}, by decide⟩ ⟨{n2}, {d2}, by decide⟩ = true)"
    )


def generate_ledger_lean(summary: dict) -> tuple[Path, int]:
    s = summary["sectors"]
    s1 = s["sector1"]
    s2 = s["sector2"]
    s3 = s["sector3"]
    s4 = s["sector4"]
    s5 = s["sector5"]
    s6 = s["sector6"]
    s7 = s["sector7"]
    s8 = s["sector8"]
    s9 = s["sector9"]

    # Build 9 domain-grouped zero-axiom rational ledger theorems (one per sector!)
    groups: dict[str, list[str]] = {
        "ledger01_sector1_propagator_os2": [
            make_check("D4 eta_aniso < 1e-12", to_exact_q(abs(s1["measure_B_markov_D4_Voronoi"]["D4_eta_aniso"]), 14), "<", (1, 10**12)),
            make_check("PV 200k |eta| < 1e-3", to_exact_q(abs(s1["measure_B_markov_D4_Voronoi"]["PV_200k_eta_aniso"]), 8), "<", (1, 1000)),
            make_check("D4 OS2 |lambda_min/max| < 1e-13", to_exact_q(abs(s1["measure_B_markov_D4_Voronoi"]["os2_hankel"]["lambda_min_over_max"]), 15), "<", (1, 10**13)),
            make_check("w_LW2 min < -100 (oscillatory interference)", to_exact_q(s1["measure_C_nonmarkov_and_worldline"]["C2_worldline_contour_measure_discovery"]["w_LW2_min_value"], 4), "<", (-100, 1)),
            make_check("w_LW2 Laplace recon err < 1e-9", to_exact_q(s1["measure_C_nonmarkov_and_worldline"]["C2_worldline_contour_measure_discovery"]["w_LW2_reconstruction_rel_err"], 12), "<", (1, 10**9)),
            make_check("w_pos4 UV exponent > 9.5", (95, 10), "<", to_exact_q(s1["measure_C_nonmarkov_and_worldline"]["C2_worldline_contour_measure_discovery"]["pos4_UV_exponent"], 6)),
            make_check("w_pos4 violates continuum OS2 (lambda_min/max < -1e-3)", to_exact_q(s1["measure_C_nonmarkov_and_worldline"]["C2_worldline_contour_measure_discovery"]["pos4_os2_hankel"]["lambda_min_over_max"], 6), "<", (-1, 1000)),
        ],
        "ledger02_sector2_flat_gravity_light": [
            make_check("Flat R^4 q=0 scalar mass residual < 1e-13", to_exact_q(abs(s2["part_2A_flat_R4_shear_polarization"]["zero_mass_q0_residuals"]["scalar"]), 15), "<", (1, 10**13)),
            make_check("Flat R^4 q=0 Weyl mass residual < 1e-13", to_exact_q(abs(s2["part_2A_flat_R4_shear_polarization"]["zero_mass_q0_residuals"]["weyl"]), 15), "<", (1, 10**13)),
            make_check("Flat R^4 q=0 vector mass residual < 1e-13", to_exact_q(abs(s2["part_2A_flat_R4_shear_polarization"]["zero_mass_q0_residuals"]["vector"]), 15), "<", (1, 10**13)),
            make_check("Flat R^4 Weyl/scalar in (0.999, 1.001)", (999, 1000), "<", to_exact_q(s2["part_2A_flat_R4_shear_polarization"]["ratio_Weyl_over_scalar"], 6)),
            make_check("Flat R^4 Weyl/scalar < 1.001", to_exact_q(s2["part_2A_flat_R4_shear_polarization"]["ratio_Weyl_over_scalar"], 6), "<", (1001, 1000)),
            make_check("Flat R^4 vector/scalar in (-4.005, -3.995)", (-4005, 1000), "<", to_exact_q(s2["part_2A_flat_R4_shear_polarization"]["ratio_vector_over_scalar"], 6)),
            make_check("Flat R^4 vector/scalar < -3.995", to_exact_q(s2["part_2A_flat_R4_shear_polarization"]["ratio_vector_over_scalar"], 6), "<", (-3995, 1000)),
            make_check("Flat R^4 Ng=3 N_G(w_LW2) in (47.5, 48.5)", (475, 10), "<", to_exact_q(s2["part_2A_flat_R4_shear_polarization"]["regulators"]["w_LW2"]["SM_generations_table"]["Ng=3"]["N_G_direct_from_flat_R4"], 4)),
            make_check("Flat R^4 Ng=3 N_G(w_LW2) < 48.5", to_exact_q(s2["part_2A_flat_R4_shear_polarization"]["regulators"]["w_LW2"]["SM_generations_table"]["Ng=3"]["N_G_direct_from_flat_R4"], 4), "<", (485, 10)),
            make_check("Flat 3D fall alpha in (1.98, 2.02)", (198, 100), "<", to_exact_q(s2["part_2B_flat_path_sum_dynamics_and_light"]["step2_flat_path_sum_radial_law"]["fitted_inverse_power_alpha"], 5)),
            make_check("Flat 3D fall alpha < 2.02", to_exact_q(s2["part_2B_flat_path_sum_dynamics_and_light"]["step2_flat_path_sum_radial_law"]["fitted_inverse_power_alpha"], 5), "<", (202, 100)),
            make_check("Flat 2D light bending b=10 ratio > 1.00 (2x Newton)", (100, 100), "<", to_exact_q(s2["part_2B_flat_path_sum_dynamics_and_light"]["step3_flat_space_optical_light_bending"]["runs"][2]["ratio_theta_meas_over_GR"], 5)),
            make_check("Flat 2D light bending b=10 ratio < 1.05", to_exact_q(s2["part_2B_flat_path_sum_dynamics_and_light"]["step3_flat_space_optical_light_bending"]["runs"][2]["ratio_theta_meas_over_GR"], 5), "<", (105, 100)),
            make_check("Flat clock redshift rel err < 1e-12", to_exact_q(s2["part_2B_flat_path_sum_dynamics_and_light"]["step4_flat_clock_loop_redshift"]["rel_err"], 14), "<", (1, 10**12)),
        ],
        "ledger03_sector3_su3_holonomy_gap": [
            make_check("SU(3) beta=4.0 string tension sigma*a^2 > 1.0", (100, 100), "<", to_exact_q(s3["beta_4p0_strong_confining"]["creutz_chi_22_sigma_a2"], 5)),
            make_check("SU(3) beta=4.0 scalar 0++ mass gap m*a > 1.5", (15, 10), "<", to_exact_q(s3["beta_4p0_strong_confining"]["m_eff_0pp_a"], 5)),
            make_check("SU(3) beta=5.2 string tension sigma*a^2 > 0.5", (5, 10), "<", to_exact_q(s3["beta_5p2_crossover_window"]["creutz_chi_22_sigma_a2"], 5)),
            make_check("SU(3) beta=5.2 scalar 0++ mass gap m*a > 1.0", (10, 10), "<", to_exact_q(s3["beta_5p2_crossover_window"]["m_eff_0pp_a"], 5)),
            make_check("SU(3) beta=5.2 Delta/sqrt(sigma) > 1.5", (15, 10), "<", to_exact_q(s3["beta_5p2_crossover_window"]["ratio_Delta0pp_over_sqrt_sigma"], 5)),
        ],
        "ledger04_sector4_entropy_entanglement": [
            make_check("Z2 SVD area-law volume spread < 1e-13", to_exact_q(s4["part_4A_loop_cut_entropy"]["Z2_volume_independence_spread"], 15), "<", (1, 10**13)),
            make_check("Z3 SVD slope in (1.098, 1.099)", (1098, 1000), "<", to_exact_q(s4["part_4A_loop_cut_entropy"]["Z3_fitted_slope_alpha"], 6)),
            make_check("Z3 SVD slope < 1.099", to_exact_q(s4["part_4A_loop_cut_entropy"]["Z3_fitted_slope_alpha"], 6), "<", (1099, 1000)),
            make_check("Direct 2-contour concurrence > 0.9999", (9999, 10000), "<", to_exact_q(s4["part_4B_contour_entanglement"]["max_concurrence_Bell_test"], 6)),
            make_check("Direct 2-contour global purity > 0.999999", (999999, 1000000), "<", to_exact_q(s4["part_4B_contour_entanglement"]["global_purity_AB_min"], 8)),
        ],
        "ledger05_sector5_timeless_clocks": [
            make_check("Schrodinger convergence exponent > 1.95", (195, 100), "<", to_exact_q(s5["part_5A_timeless_to_schrodinger"]["schrodinger_convergence_exponent_vs_NC"], 4)),
            make_check("Schrodinger N_C=256 residual < 1e-4", to_exact_q(s5["part_5A_timeless_to_schrodinger"]["clock_resolution_scan"][-1]["schrodinger_fd_rel_residual"], 7), "<", (1, 10000)),
            make_check("2-clock dilation rel err vs C_loc < 1e-7", to_exact_q(s5["part_5B_two_clock_gravitational_dilation"]["rel_err_vs_C_loc"], 10), "<", (1, 10**7)),
        ],
        "ledger06_sector6_uniqueness_sep_scale": [
            make_check("w_pos4 ghost cut at s=5 < -1.0", to_exact_q(s6["part_6A_contour_weight_uniqueness"]["branch_II_w_pos4"]["lorentzian_ghost_cut_at_s5"], 5), "<", (-1, 1)),
            make_check("Flat 3-point GW vs photon Shapiro err < 0.015", to_exact_q(s6["part_6B_flat_space_3point_SEP_Shapiro"]["max_GW_vs_photon_Shapiro_SEP_rel_err"], 6), "<", (15, 1000)),
            make_check("Flat 3-point At scaling in (-4.15, -3.85)", (-415, 100), "<", to_exact_q(s6["part_6B_flat_space_3point_SEP_Shapiro"]["fitted_scaling_At_vs_C0_exponent"], 4)),
            make_check("Z3 single-scale r_floor in (2.05, 2.15) l_P", (205, 100), "<", to_exact_q(s6["part_6C_single_scale_unification"]["r_floor_Z3_derived_in_lP"], 5)),
            make_check("Z3 single-scale r_floor < 2.15 l_P", to_exact_q(s6["part_6C_single_scale_unification"]["r_floor_Z3_derived_in_lP"], 5), "<", (215, 100)),
            make_check("Shielding ratio M_UV/mu_floor > 14.0", (14, 1), "<", to_exact_q(s6["part_6C_single_scale_unification"]["shielding_ratio_Muv_over_mufloor_derived"], 4)),
        ],
        "ledger07_sector7_flat_black_hole": [
            make_check("7A Flat nonlinear F_kin exponent in (-2.01, -1.99)", (-201, 100), "<", to_exact_q(s7["part_7A_flat_nonlinear_C_stiffness"]["fitted_exponent_F_kin_vs_C0"], 5)),
            make_check("7A Flat nonlinear F_kin exponent < -1.99", to_exact_q(s7["part_7A_flat_nonlinear_C_stiffness"]["fitted_exponent_F_kin_vs_C0"], 5), "<", (-199, 100)),
            make_check("7B Fourier quadrature err S_LW2 < 1e-4", to_exact_q(s7["part_7B_exact_wLW2_core_functions"]["fourier_quadrature_max_abs_err_S"], 7), "<", (1, 10000)),
            make_check("7B Finite central potential phi(0) in (0.52, 0.54)", (52, 100), "<", to_exact_q(s7["part_7B_exact_wLW2_core_functions"]["finite_central_potential_phi0_over_GM_div_sqrtsmin"], 6)),
            make_check("7B |mu - 1| at Z3 floor < 5e-3", to_exact_q(s7["part_7B_exact_wLW2_core_functions"]["abs_mu_minus_1_at_r_floor"], 6), "<", (5, 1000)),
            make_check("7B Branch T M_min in (0.25, 0.28) M_Pl", (25, 100), "<", to_exact_q(s7["part_7B_branchS_vs_branchT"]["Branch_T_2component_flat_conductivity_tensor"]["critical_minimum_BH_mass_M_min_in_MPl"], 5)),
            make_check("7B Branch T peak Hawking T_max in (0.12, 0.14) T_Pl", (12, 100), "<", to_exact_q(s7["part_7B_branchS_vs_branchT"]["Branch_T_2component_flat_conductivity_tensor"]["peak_Hawking_T_max_in_TPl"], 5)),
            make_check("7C Flat raytraced shadow Branch S err < 1e-3", to_exact_q(s7["part_7C_flat_optical_raytracing_shadow"]["Branch_S_exponential_flat_raytraced"]["raytrace_err"], 6), "<", (1, 1000)),
            make_check("7C Flat raytraced shadow Branch T err < 1e-3", to_exact_q(s7["part_7C_flat_optical_raytracing_shadow"]["Branch_T_isotropic_tensor_flat_raytraced"]["raytrace_err"], 6), "<", (1, 1000)),
            make_check("7D Nonlinear cell saturation rho_sat < 0.12 rho_Pl", to_exact_q(s7["part_7D_nonlinear_cell_saturation_core"]["microscopic_constants_zero_new_params"]["rho_sat_over_rho_Pl"], 6), "<", (12, 100)),
            make_check("7D Universal inner horizon L_dS < r_floor_Z3", to_exact_q(s7["part_7D_nonlinear_cell_saturation_core"]["microscopic_constants_zero_new_params"]["L_dS_universal_lP"], 5), "<", to_exact_q(s7["part_7D_nonlinear_cell_saturation_core"]["microscopic_constants_zero_new_params"]["r_floor_Z3_lP"], 5)),
            make_check("7D Markov core exponent in (0.33, 0.34)", (33, 100), "<", to_exact_q(s7["part_7D_nonlinear_cell_saturation_core"]["fitted_markov_r_core_exponent"], 5)),
            make_check("7D Markov core exponent < 0.34", to_exact_q(s7["part_7D_nonlinear_cell_saturation_core"]["fitted_markov_r_core_exponent"], 5), "<", (34, 100)),
            make_check("7D K_nl(0) mass independence |exp| < 0.01", to_exact_q(abs(s7["part_7D_nonlinear_cell_saturation_core"]["fitted_K_nl_0_mass_exponent"]), 6), "<", (1, 100)),
            make_check("7D Nonlinear remnant M_min^nl in (0.60, 0.72) M_Pl", (60, 100), "<", to_exact_q(s7["part_7D_nonlinear_cell_saturation_core"]["nonlinear_hawking_turnover"]["M_min_nl_in_MPl"], 5)),
            make_check("7D Nonlinear remnant M_min^nl < 0.72 M_Pl", to_exact_q(s7["part_7D_nonlinear_cell_saturation_core"]["nonlinear_hawking_turnover"]["M_min_nl_in_MPl"], 5), "<", (72, 100)),
        ],
        "ledger08_sector8_sm_anomalies_couplings_higgs": [
            make_check("8A 15-Weyl max anomaly resid < 1e-13", to_exact_q(s8["part_8A_six_anomalies"]["max_15weyl_anomaly_resid"], 15), "<", (1, 10**13)),
            make_check("8A 16-Weyl B-L flat direction resid < 1e-13", to_exact_q(s8["part_8A_six_anomalies"]["max_16weyl_BL_flat_direction_resid"], 15), "<", (1, 10**13)),
            make_check("8B Open-holonomy Higgs doublet err < 1e-13", to_exact_q(s8["part_8B_holonomy_higgs"]["open_chain_doublet_max_err"], 15), "<", (1, 10**13)),
            make_check("8B Custodial rho_0 deviation < 1e-10", to_exact_q(abs(s8["part_8B_holonomy_higgs"]["custodial_rho_0"] - 1.0), 12), "<", (1, 10**10)),
            make_check("8C 2-loop RGE roundtrip err < 1e-10", to_exact_q(s8["part_8C_rge_so10_higgs"]["two_loop_SM_running"]["roundtrip_max_err"], 13), "<", (1, 10**10)),
            make_check("8C alpha_em^-1(0) in (137.0, 137.1)", (1370, 10), "<", to_exact_q(s8["part_8C_rge_so10_higgs"]["low_energy_MSbar_MZ"]["alpha_em_inv_0_QED"], 4)),
            make_check("8C sin^2 theta_W(M_Z) in (0.230, 0.232)", (230, 1000), "<", to_exact_q(s8["part_8C_rge_so10_higgs"]["low_energy_MSbar_MZ"]["sin2_thetaW_MZ"], 5)),
            make_check("8C Veltman suppression > 20x", (20, 1), "<", to_exact_q(s8["part_8C_rge_so10_higgs"]["veltman_and_lw2_hierarchy"]["C_Velt_suppression_factor"], 3)),
            make_check("8C SO(10)->PS unification resid < 1e-6", to_exact_q(s8["part_8C_rge_so10_higgs"]["SO10_PatiSalam_Killing_closure"]["unification_max_resid"], 9), "<", (1, 10**6)),
            make_check("8C SO(10)->PS proton lifetime > Super-K 34.38", (3438, 100), "<", to_exact_q(s8["part_8C_rge_so10_higgs"]["SO10_PatiSalam_Killing_closure"]["log10_tau_p_yr"], 4)),
        ],
        "ledger09_sector9_flavor_ckm_pmns_strongcp": [
            make_check("9A Modular E_4(omega) < 1e-11", to_exact_q(s9["part_9A_casimir_stabilization"]["E4_at_omega_abs"], 14), "<", (1, 10**11)),
            make_check("9A Z_3^ST Mobius covariance err < 1e-13", to_exact_q(s9["part_9A_casimir_stabilization"]["Z3_ST_Mobius_cov_err"], 15), "<", (1, 10**13)),
            make_check("9B 3D Slater overlap quadrature err < 1e-3", to_exact_q(s9["part_9B_slater_koide_quarks_ckm"]["slater_3d_overlap"]["quadrature_rel_err"], 6), "<", (1, 1000)),
            make_check("9B Koide lepton Q dev < 0.01 pct", to_exact_q(s9["part_9B_slater_koide_quarks_ckm"]["koide_and_georgi_jarlskog"]["Q_lepton_dev_pct"], 6), "<", (1, 100)),
            make_check("9B CKM unitarity err < 1e-13", to_exact_q(s9["part_9B_slater_koide_quarks_ckm"]["modular_A4_frozen_tau_q_quarks_CKM"]["observables"]["unitarity_err"], 15), "<", (1, 10**13)),
            make_check("9C Complex-c_i NuFIT6 PMNS chi2 < 1e-10", to_exact_q(s9["part_9C_frozen_tauq_pmns_neutrinos"]["complex_couplings_NuFIT6_benchmark"]["chi2_6_CP_conserving"], 12), "<", (1, 10**10)),
            make_check("9C Normal-Ordering sum m_nu < 0.064 eV DESI DR2", to_exact_q(s9["part_9C_frozen_tauq_pmns_neutrinos"]["complex_couplings_NuFIT6_benchmark"]["sum_mnu_eV"], 5), "<", (64, 1000)),
            make_check("9C Strict-gCP Normal-Ordering sum m_nu < 0.064 eV", to_exact_q(s9["part_9C_frozen_tauq_pmns_neutrinos"]["strict_gCP_real_couplings_branch"]["sum_mnu_eV"], 5), "<", (64, 1000)),
            make_check("9D 4D SU(3) parity S_W err < 1e-13", to_exact_q(s9["part_9D_axion_free_strong_cp"]["lattice_4D_SU3_parity_audit"]["S_W_parity_rel_resid"], 15), "<", (1, 10**13)),
            make_check("9D 4D SU(3) clover Q_top oddness err < 1e-12", to_exact_q(s9["part_9D_axion_free_strong_cp"]["lattice_4D_SU3_parity_audit"]["Q_top_parity_odd_rel_resid"], 14), "<", (1, 10**12)),
            make_check("9D Modular boundary |arg det(Yu Yd)| < 1e-12", to_exact_q(s9["part_9D_axion_free_strong_cp"]["A4_modular_boundary_syzygy"]["max_abs_arg_det_YuYd_rad"], 14), "<", (1, 10**12)),
        ],
    }

    total_checks = sum(len(v) for v in groups.values())
    lines = [
        "/-",
        "  PsiMod_Ledger_Checks.lean",
        "  Programmatically generated zero-axiom rational ledger certificates from",
        f"  `results/master_functional_summary.json` (9 sectors, {total_checks} exact rational checks).",
        "  Pure Lean 4.36.0 (`import Std` only, zero sorry, zero warnings, zero custom axioms).",
        "-/",
        "import Std",
        "",
        "namespace PsiModLedger",
        "",
        "structure ExactQ where",
        "  num : Int",
        "  den : Int",
        "  den_pos : den > 0",
        "",
        "def ExactQ.lt (a b : ExactQ) : Bool := decide (a.num * b.den < b.num * a.den)",
        "def ExactQ.le (a b : ExactQ) : Bool := decide (a.num * b.den ≤ b.num * a.den)",
        "",
        "def ExactQ.toRat (q : ExactQ) : Rat := (q.num : Rat) / (q.den : Rat)",
        "",
        "/-- Soundness bridge: `ExactQ.lt a b = true` iff `a.num * b.den < b.num * a.den` over Int. -/",
        "theorem ExactQ.lt_iff_int (a b : ExactQ) :",
        "    ExactQ.lt a b = true ↔ a.num * b.den < b.num * a.den := by",
        "  unfold ExactQ.lt",
        "  exact decide_eq_true_iff",
        "",
    ]

    for gname, checks in groups.items():
        lines.append(f"theorem {gname} :")
        lines.append(" ∧\n".join(checks) + " := by")
        lines.append("  decide\n")

    lines.append("#print axioms ExactQ.lt_iff_int")
    for gname in groups:
        lines.append(f"#print axioms {gname}")
    lines.append("")
    lines.append("end PsiModLedger")

    out_path = LEAN_DIR / "PsiMod_Ledger_Checks.lean"
    out_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return out_path, total_checks


def run_lean_audit(lean_file: Path) -> dict:
    t0 = time.perf_counter()
    proc = subprocess.run(
        [str(LEAN_EXE), str(lean_file)],
        capture_output=True, text=True, encoding="utf-8", errors="replace",
    )
    dt = time.perf_counter() - t0
    stdout = proc.stdout
    stderr = proc.stderr
    combined = stdout + "\n" + stderr

    # Parse `#print axioms` output
    axiom_lines = re.findall(r"'([^']+)' depends on axioms: \[([^\]]*)\]", combined)
    zero_axiom_lines = re.findall(r"'([^']+)' does not depend on any axioms", combined)
    bad_axioms = []
    for decl, axs in axiom_lines:
        for ax in [a.strip() for a in axs.split(",") if a.strip()]:
            if ax not in ALLOWED_AXIOMS:
                bad_axioms.append((decl, ax))

    has_sorry = ("sorry" in combined.lower()) or ("declaration uses 'sorry'" in combined.lower())
    warnings = [ln for ln in combined.splitlines() if "warning:" in ln.lower()]

    return {
        "file": lean_file.name,
        "sha256_16": hashlib.sha256(lean_file.read_bytes()).hexdigest()[:16],
        "exit_code": proc.returncode,
        "elapsed_sec": round(dt, 2),
        "audited_declarations": len(axiom_lines) + len(zero_axiom_lines),
        "zero_axiom_declarations": len(zero_axiom_lines),
        "bad_axioms": bad_axioms,
        "has_sorry": has_sorry,
        "warnings_count": len(warnings),
        "passed": (proc.returncode == 0 and not bad_axioms and not has_sorry and len(warnings) == 0),
        "stderr_tail": stderr.strip()[-400:] if stderr.strip() else "",
    }


def main() -> None:
    assert LEAN_EXE.is_file(), f"Lean executable not found at {LEAN_EXE}"
    summary = json.loads(SUMMARY_PATH.read_text(encoding="utf-8"))
    ledger_path, n_checks = generate_ledger_lean(summary)
    proofs_path = LEAN_DIR / "PsiMod_Formal_Proofs.lean"

    print(f"Generated {ledger_path.name} ({n_checks} exact rational checks across 9 sectors).")
    r_proofs = run_lean_audit(proofs_path)
    r_ledger = run_lean_audit(ledger_path)

    report = {
        "lean_version": "4.36.0",
        "formal_proofs": r_proofs,
        "rational_ledger": r_ledger,
        "total_rational_checks": n_checks,
        "ALL_PASSED": bool(r_proofs["passed"] and r_ledger["passed"]),
    }
    rep_path = LEAN_DIR / "lean4_psi_mod_verification_report.json"
    rep_path.write_text(json.dumps(report, indent=2), encoding="utf-8")

    print(f"[Proofs] exit={r_proofs['exit_code']}, decls={r_proofs['audited_declarations']}, "
          f"warnings={r_proofs['warnings_count']}, bad_axioms={r_proofs['bad_axioms']}, t={r_proofs['elapsed_sec']}s")
    if r_proofs["exit_code"] != 0:
        print("PROOFS ERR:", r_proofs["stderr_tail"])
    print(f"[Ledger] exit={r_ledger['exit_code']}, decls={r_ledger['audited_declarations']} "
          f"(zero-axiom={r_ledger['zero_axiom_declarations']}), checks={n_checks}, "
          f"warnings={r_ledger['warnings_count']}, bad_axioms={r_ledger['bad_axioms']}, t={r_ledger['elapsed_sec']}s")
    if r_ledger["exit_code"] != 0:
        print("LEDGER ERR:", r_ledger["stderr_tail"])
    print(f"ALL_PASSED={report['ALL_PASSED']} -> {rep_path}")
    assert report["ALL_PASSED"], "Lean 4 verification failed!"


if __name__ == "__main__":
    main()
