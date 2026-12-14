#!/usr/bin/env python3
"""
Auto-generate treatise_en/numbers_v27.tex (and mirror to treatise_ru/numbers_v27.tex)
strictly from the 2 live v2.7.0 JSON audit datasets + lean4_verification_report.json:
  - results_v27_camb_massive_nu_theta.json
  - results_v27_fR_dss_junction.json
  - formal_lean4/lean4_verification_report.json

Zero hand-typed numbers anywhere in prose or tables.
Author: H. Pavliuk (ORCID: 0009-0000-0899-3463)
"""
from __future__ import annotations

import json
import math
import shutil
from pathlib import Path

CODE_DIR = Path(__file__).resolve().parent
TREATISE_EN = CODE_DIR.parent
MONO_ROOT = TREATISE_EN.parent
TREATISE_RU = MONO_ROOT / "treatise_ru"
OUT_TEX_EN = TREATISE_EN / "numbers_v27.tex"
OUT_TEX_RU = TREATISE_RU / "numbers_v27.tex"

CAMB_JSON = CODE_DIR / "results_v27_camb_massive_nu_theta.json"
DSS_JSON = CODE_DIR / "results_v27_fR_dss_junction.json"
S4_JSON = CODE_DIR / "results_v27_s4_spectral_fR_core.json"
QD_JSON = CODE_DIR / "results_v27_null_winding_QD_bridge.json"
SC_JSON = CODE_DIR / "results_v27_so10_nogo_and_tau_casimir.json"
B1_JSON = CODE_DIR / "results_v28_b1_modular_quark_hierarchy.json"
B2_JSON = CODE_DIR / "results_v28_b2_horizon_4pi2_modes.json"
B3_JSON = CODE_DIR / "results_v28_b3_inhomogeneous_s4_core_rw_echoes.json"
SM_JSON = CODE_DIR / "results_v28_seams_unified_tau_and_xi_bound.json"
LEAN_JSON = MONO_ROOT / "formal_lean4" / "lean4_verification_report.json"


def fmt_signed(x: float, dec: int = 2) -> str:
    return f"+{x:.{dec}f}" if x > 0 else f"{x:.{dec}f}"


def fmt_sci(x: float, sig: int = 2) -> str:
    if x == 0.0:
        return "0"
    exp = int(math.floor(math.log10(abs(x))))
    mant = x / (10.0 ** exp)
    return rf"{mant:.{sig}f}\times 10^{{{exp}}}"


def main() -> int:
    c = json.loads(CAMB_JSON.read_text(encoding="utf-8"))
    d = json.loads(DSS_JSON.read_text(encoding="utf-8"))
    s4 = json.loads(S4_JSON.read_text(encoding="utf-8"))
    qd = json.loads(QD_JSON.read_text(encoding="utf-8"))
    sc = json.loads(SC_JSON.read_text(encoding="utf-8"))
    b1 = json.loads(B1_JSON.read_text(encoding="utf-8"))
    b2 = json.loads(B2_JSON.read_text(encoding="utf-8"))
    b3 = json.loads(B3_JSON.read_text(encoding="utf-8"))
    sm = json.loads(SM_JSON.read_text(encoding="utf-8"))
    lean = json.loads(LEAN_JSON.read_text(encoding="utf-8")) if LEAN_JSON.exists() else None

    macros: list[tuple[str, str]] = []
    def add(name: str, val: str) -> None:
        macros.append((name, val))

    # ------------------------------------------------------------------
    # B1: Ch. 6 Massive-Neutrino Full-Boltzmann CAMB + Planck 2018 + DESI DR2
    # ------------------------------------------------------------------
    m = c["models"]
    lp = c["laplace_1sigma_joint"]
    dec = c["decomposition_legacy_theta_star"]

    add("vTwoSevenCambCanonMnuZeroTheta", f"{m['canonical_massless_camb']['theta_star_100']:.5f}")
    add("vTwoSevenCambCanonMnuZeroPull", fmt_signed(m["canonical_massless_camb"]["theta_star_pull_sigma"], 2))
    add("vTwoSevenCambCanonTheta", f"{m['canonical_mnu006_camb']['theta_star_100']:.5f}")
    add("vTwoSevenCambCanonPull", fmt_signed(m["canonical_mnu006_camb"]["theta_star_pull_sigma"], 2))
    add("vTwoSevenCambCanonChiCmb", f"{m['canonical_mnu006_camb']['chi2_Planck_P18_3']:.2f}")
    add("vTwoSevenCambCanonChiDesi", f"{m['canonical_mnu006_camb']['chi2_DESI_DR2_13']:.2f}")
    add("vTwoSevenCambCanonRmsTT", f"{m['canonical_mnu006_camb']['rms_TT_pct_30_2200']:.2f}")
    add("vTwoSevenCambCanonRmsEE", f"{m['canonical_mnu006_camb']['rms_EE_pct_30_2200']:.2f}")
    add("vTwoSevenCambShiftMnu", fmt_signed(dec["delta_mnu0_to_mnu006"], 5))

    p18 = m["planck18_ref_mnu006"]
    add("vTwoSevenCambPEighteenTheta", f"{p18['theta_star_100']:.5f}")
    add("vTwoSevenCambPEighteenPull", fmt_signed(p18["theta_star_pull_sigma"], 2))
    add("vTwoSevenCambPEighteenChiCmb", f"{p18['chi2_Planck_P18_3']:.2f}")
    add("vTwoSevenCambPEighteenChiDesi", f"{p18['chi2_DESI_DR2_13']:.2f}")

    mj = m["joint_planck_desi_mnu006"]
    add("vTwoSevenCambJointHZero", f"{mj['H0']:.2f}")
    add("vTwoSevenCambJointHZeroErr", f"{lp['H0_err']:.2f}")
    add("vTwoSevenCambJointOmb", f"{mj['ombh2']:.5f}")
    add("vTwoSevenCambJointOmbErr", f"{lp['ombh2_err']:.5f}")
    add("vTwoSevenCambJointOmOne", f"{mj['om1h2']:.5f}")
    add("vTwoSevenCambJointOmOneErr", f"{lp['om1h2_err']:.5f}")
    add("vTwoSevenCambJointOmM", f"{mj['Omega_m']:.4f}")
    add("vTwoSevenCambJointRatio", f"{mj['Omega_1_over_Omega_b']:.3f}")
    add("vTwoSevenCambJointRs", f"{mj['r_s_Mpc']:.2f}")
    add("vTwoSevenCambJointRdrag", f"{mj['r_drag_Mpc']:.2f}")
    add("vTwoSevenCambJointTheta", f"{mj['theta_star_100']:.5f}")
    add("vTwoSevenCambJointPull", fmt_signed(mj["theta_star_pull_sigma"], 2))
    add("vTwoSevenCambJointChiCmb", f"{mj['chi2_Planck_P18_3']:.2f}")
    add("vTwoSevenCambJointChiDesi", f"{mj['chi2_DESI_DR2_13']:.2f}")
    add("vTwoSevenCambJointChiTot", f"{mj['chi2_joint_16']:.2f}")
    add("vTwoSevenCambJointRmsTT", f"{mj['rms_TT_pct_30_2200']:.2f}")
    add("vTwoSevenCambJointRmsEE", f"{mj['rms_EE_pct_30_2200']:.2f}")
    add("vTwoSevenCambJointSEight", f"{mj['S8_linear']:.4f}")
    add("vTwoSevenCambJointAge", f"{mj['age_Gyr']:.2f}")

    mn3 = m["joint_3state_no_00588"]
    add("vTwoSevenCambNoThreeHZero", f"{mn3['H0']:.2f}")
    add("vTwoSevenCambNoThreeOmM", f"{mn3['Omega_m']:.4f}")
    add("vTwoSevenCambNoThreeTheta", f"{mn3['theta_star_100']:.5f}")
    add("vTwoSevenCambNoThreePull", fmt_signed(mn3["theta_star_pull_sigma"], 2))
    add("vTwoSevenCambNoThreeChiDesi", f"{mn3['chi2_DESI_DR2_13']:.2f}")
    add("vTwoSevenCambNoThreeChiTot", f"{mn3['chi2_joint_16']:.2f}")
    add("vTwoSevenCambNoThreeSEight", f"{mn3['S8_linear']:.4f}")
    add("vTwoSevenCambNoThreeRmsTT", f"{mn3['rms_TT_pct_30_2200']:.2f}")

    mf = m["joint_fixed_ratio_5327"]
    add("vTwoSevenCambFixHZero", f"{mf['H0']:.2f}")
    add("vTwoSevenCambFixOmM", f"{mf['Omega_m']:.4f}")
    add("vTwoSevenCambFixRatio", f"{mf['Omega_1_over_Omega_b']:.4f}")
    add("vTwoSevenCambFixTheta", f"{mf['theta_star_100']:.5f}")
    add("vTwoSevenCambFixPull", fmt_signed(mf["theta_star_pull_sigma"], 2))
    add("vTwoSevenCambFixChiCmb", f"{mf['chi2_Planck_P18_3']:.2f}")
    add("vTwoSevenCambFixChiDesi", f"{mf['chi2_DESI_DR2_13']:.2f}")
    add("vTwoSevenCambFixRmsTT", f"{mf['rms_TT_pct_30_2200']:.2f}")
    add("vTwoSevenCambCoshClShift", fmt_sci(c["cosh_dust_sound_speed_bound"]["max_fractional_cl_shift_ell2800"], 2))

    # ------------------------------------------------------------------
    # B2: Ch. 8 Exact DSS (2008) / Senovilla (2013) f(R) Junction & Double Layer
    # ------------------------------------------------------------------
    pv = d["pade_vacuum_and_core"]
    tr = d["trajectories"]
    add("vTwoSevenDssMsVac", f"{pv['m_s_vac_Mpl']:.4f}")
    add("vTwoSevenDssLamVac", f"{pv['lambda_s_vac_lpl']:.2f}")
    add("vTwoSevenDssFpCore", f"{pv['fp_core']:.2f}")
    add("vTwoSevenDssPdlCore", f"{pv['P_DL_core_schw']:.2f}")
    add("vTwoSevenDssHairRatio", fmt_sci(pv["r_plus_3Msun_over_lambda_s"], 2))
    add("vTwoSevenDssHairLogSupp", f"{abs(pv['log10_exterior_hair_suppression_3Msun']):.2e}".replace("e+36", r"\times 10^{36}"))

    for tag, key in [
        ("GrCons", "gr_cons_dust_Rtr25"),
        ("SelGr", "sel_gr_phase_dust_Rtr25"),
        ("ZeroDust", "sel_zero_rd_dust_Rtr25"),
        ("ZeroRad", "sel_zero_rd_rad_Rtr25"),
    ]:
        row = tr[key]
        add(f"vTwoSevenDss{tag}MRat", f"{row['M_MS_bounce_over_M0']:.4f}")
        add(f"vTwoSevenDss{tag}DmErr", fmt_sci(row["dM_MS_identity_rel_err"], 2))
        add(f"vTwoSevenDss{tag}PdlZero", f"{row['P_DL_0']:.2f}")
        add(f"vTwoSevenDss{tag}PdlBounce", f"{row['P_DL_bounce']:.2f}")
        add(f"vTwoSevenDss{tag}DnRBounce", f"{row['jump_dnR_bounce']:.1f}")
        add(f"vTwoSevenDss{tag}TauShell", f"{row['tau_shell_R_bounce']:.1f}")
        add(f"vTwoSevenDss{tag}Crel", fmt_sci(row["max_C_rel"], 2))

    # ------------------------------------------------------------------
    # B3 (Upgrade 2A): Ch. 8 Non-Perturbative S^4 Spectral Action & Dynamic dS Core
    # ------------------------------------------------------------------
    s4m = s4["sm_xi0_s4"]
    s4c = s4["sm_conformal_higgs_ds_core"]
    add("vTwoSevenSFourLFlatErr", fmt_sci(s4["l_flat_rel_err"], 2))
    add("vTwoSevenSFourRInfl", f"{s4m['r_infl_Muv2']:.3f}")
    add("vTwoSevenSFourCoreMargin", f"{s4m['core_convex_margin']:.1f}")
    add("vTwoSevenSFourFInf", f"{s4m['f_inf_exact']:.2f}")
    add("vTwoSevenSFourPadeAlphaTwo", f"{s4m['pade21_alpha2']:.2f}")
    add("vTwoSevenSFourPadeRs", f"{s4m['pade21_rs']:.2f}")
    add("vTwoSevenSFourPadeMaxErr", f"{s4m['pade21_max_rel_err_pct']:.1f}")
    add("vTwoSevenSFourPadeRmsErr", f"{s4m['pade21_rms_rel_err_pct']:.1f}")
    add("vTwoSevenSFourRdS", f"{s4c['r_dS_Muv2']:.6f}")
    add("vTwoSevenSFourRZeroDyn", f"{s4c['r0_dynamic_lP']:.3f}")
    add("vTwoSevenSFourFdS", f"{s4c['f_dS']:.2f}")
    add("vTwoSevenSFourFpdS", f"{s4c['fp_dS']:.2f}")
    add("vTwoSevenSFourFppdS", f"{s4c['fpp_dS']:.2f}")
    add("vTwoSevenSFourMeffSq", f"{s4c['m2_eff_Muv2']:.4f}")
    add("vTwoSevenSFourEdsRes", fmt_sci(s4c["eds_residual"], 2))
    add("vTwoSevenSFourGridDiff", fmt_sci(s4c["grid_conv_diff"], 2))

    # ------------------------------------------------------------------
    # B4 (Upgrade 2B): Ch. 5 Horizon Null-Contour Winding Derivation of Q_{D,ren}(Z)
    # ------------------------------------------------------------------
    add("vTwoSevenQdMaxErr", fmt_sci(qd["max_numerical_identity_err"], 2))
    add("vTwoSevenQdDeepU", f"{qd['deep_mond_u_ratio_y1e4']:.4f}")
    add("vTwoSevenQdDeepF", f"{qd['deep_mond_f_ratio_y1e4']:.2f}")
    add("vTwoSevenQdNchOverSgh", f"{qd['N_ch_over_S_GH']:.2f}")
    add("vTwoSevenQdSghVal", fmt_sci(qd["S_GH_H0_67p4"], 2))
    add("vTwoSevenQdNchVal", fmt_sci(qd["N_ch_holographic"], 2))
    add("vTwoSevenQdNOneTen", f"{qd['n1_dominance_y10'] * 100.0:.2f}")
    add("vTwoSevenQdNOneHundred", f"{qd['n1_dominance_y100'] * 100.0:.4f}")

    # ------------------------------------------------------------------
    # B5 (Upgrades 3 & 4): Ch. 9 SO(10) Universal No-Go & 2D Modular Casimir Im(tau)
    # ------------------------------------------------------------------
    s10 = sc["so10_nogo_and_zero_tuning"]
    cas = sc["voronoi_casimir_im_tau"]
    add("vTwoSevenSoTenNChains", str(s10["num_chains_audited"]))
    add("vTwoSevenSoTenMinSensAll", f"{s10['min_sens_all_chains']:.1f}")
    add("vTwoSevenSoTenMinSensPos", f"{s10['min_sens_positive_A1_chains']:.1f}")
    add("vTwoSevenSoTenMaxSensAll", f"{s10['max_sens_all_chains']:.1f}")
    add("vTwoSevenSoTenZeroTuneAOne", f"{s10['canon_10C_126C_xi0_A1']:.2f}")
    add("vTwoSevenSoTenZeroTuneNG", f"{s10['canon_10C_126C_xi0_NG']:.4f}")
    add("vTwoSevenSoTenZeroTuneMuv", fmt_sci(s10["canon_10C_126C_xi0_Muv_GeV"], 2))
    add("vTwoSevenSoTenZeroTuneMuvRat", f"{s10['canon_10C_126C_xi0_Muv_over_mu_floor']:.2f}")
    add("vTwoSevenSoTenZeroTuneLZero", f"{s10['canon_10C_126C_xi0_l0_lP']:.3f}")
    add("vTwoSevenSoTenVlBeta", f"{s10['conformal_heavy_vl_fermion_b_SO10']:.2f}")

    add("vTwoSevenCasOmegaIm", f"{cas['omega_im']:.4f}")
    add("vTwoSevenCasVOmega", f"{cas['V_Cas_omega']:.4f}")
    add("vTwoSevenCasVi", f"{cas['V_Cas_i']:.4f}")
    add("vTwoSevenCasVOneEighty", f"{cas['V_Cas_180']:.4f}")
    add("vTwoSevenCasVOneEightyRat", f"{cas['V_Cas_180_over_omega']:.3f}")
    add("vTwoSevenCasVOmHess", f"{cas['V_Cas_omega_hess_eigs'][0]:.3f}")
    add("vTwoSevenCasViHessNeg", f"{cas['V_Cas_i_hess_eigs'][0]:.3f}")
    add("vTwoSevenCasViHessPos", f"{cas['V_Cas_i_hess_eigs'][1]:.3f}")
    add("vTwoSevenCasETwoOmega", f"{cas['E2_omega']:.4f}")
    add("vTwoSevenCasETwoi", f"{cas['E2_i']:.4f}")
    add("vTwoSevenCasETwoOneEighty", f"{cas['E2_180']:.4f}")
    add("vTwoSevenCasETwoRat", f"{cas['E2_180_over_omega']:.3f}")
    add("vTwoSevenCasETwoOmHess", f"{cas['E2_omega_hess_eigs'][0]:.3f}")
    add("vTwoSevenCasETwoiHessNeg", f"{cas['E2_i_hess_eigs'][0]:.3f}")
    add("vTwoSevenCasJcpOmBench", fmt_sci(cas["J_CP_benchmark_omega_plus"], 2))
    add("vTwoSevenCasFitOmRms", f"{cas['fit_omega_O1_bounded']['rms_dex']:.3f}")
    add("vTwoSevenCasFitOmSpreadU", f"{cas['fit_omega_O1_bounded']['weight_spread_u']:.2f}")
    add("vTwoSevenCasFitOmSpreadD", f"{cas['fit_omega_O1_bounded']['weight_spread_d']:.2f}")
    add("vTwoSevenCasFitOmJcp", fmt_sci(abs(cas["fit_omega_O1_bounded"]["J_CP"]), 2))
    add("vTwoSevenCasFitOmMcMt", f"{cas['fit_omega_O1_bounded']['mc_over_mt']:.3f}")
    add("vTwoSevenCasFitOmMsMb", f"{cas['fit_omega_O1_bounded']['ms_over_mb']:.3f}")

    # ------------------------------------------------------------------
    # Breakthrough B1: Ch. 9 Z_3^ST Modular Quark Hierarchy & SM + 3 nu_R Casimir
    # ------------------------------------------------------------------
    b1_sm = b1["sm_casimir_stabilization"]
    b1_ap = b1_sm["branches"][1]
    b1_ch = b1_sm["branches"][3]
    b1_qf = b1["a4_quark_fit_near_omega"]
    b1_o = b1_qf["observables"]
    add("vTwoEightBOneMinusAZero", str(b1_sm["minus_A0_SM"]))
    add("vTwoEightBOneApImTau", f"{b1_ap['im_tau']:.4f}")
    add("vTwoEightBOneApDist", f"{b1_ap['dist_omega']:.4f}")
    add("vTwoEightBOneApAbsU", f"{b1_ap['abs_u']:.4f}")
    add("vTwoEightBOneChReTau", f"{b1_ch['re_tau']:.4f}")
    add("vTwoEightBOneChImTau", f"{b1_ch['im_tau']:.4f}")
    add("vTwoEightBOneChDist", f"{b1_ch['dist_omega']:.4f}")
    add("vTwoEightBOneChAbsU", f"{b1_ch['abs_u']:.4f}")
    add("vTwoEightBOneFitReTau", f"{b1_qf['re_tau']:.4f}")
    add("vTwoEightBOneFitImTau", f"{b1_qf['im_tau']:.4f}")
    add("vTwoEightBOneFitAbsU", f"{b1_qf['abs_u']:.4f}")
    add("vTwoEightBOneFitRms", f"{b1_qf['rms_dex']:.3f}")
    add("vTwoEightBOneFitMinC", f"{b1_qf['min_abs_coupling']:.2f}")
    add("vTwoEightBOneFitMaxC", f"{b1_qf['max_abs_coupling']:.2f}")
    add("vTwoEightBOneFitMuMt", fmt_sci(b1_o["mu_mt"]["pred"], 2))
    add("vTwoEightBOneFitMcMt", fmt_sci(b1_o["mc_mt"]["pred"], 2))
    add("vTwoEightBOneFitMdMb", fmt_sci(b1_o["md_mb"]["pred"], 2))
    add("vTwoEightBOneFitMsMb", fmt_sci(b1_o["ms_mb"]["pred"], 2))
    add("vTwoEightBOneFitVus", f"{b1_o['Vus']['pred']:.3f}")
    add("vTwoEightBOneFitVcb", f"{b1_o['Vcb']['pred']:.4f}")
    add("vTwoEightBOneFitVub", f"{b1_o['Vub']['pred']:.5f}")
    add("vTwoEightBOneFitJcp", fmt_sci(b1_o["Jcp"]["pred"], 2))

    # ------------------------------------------------------------------
    # Breakthrough B2: Ch. 5 Horizon S^2 Spectral Mode-Counting Audit of 4 pi^2 S_GH
    # ------------------------------------------------------------------
    b2_s = b2["symbolic_identities"]
    b2_c = b2["discrete_convergence_at_100"]
    b2_k = b2["key_brackets"]
    add("vTwoEightBTwoEnullRatio", f"{b2_s['E_null_0_over_SGH_kBTGH_pi2_45']:.4f}")
    add("vTwoEightBTwoNOneLwTwo", f"{b2_s['N1_F_LW2_over_SGH']:.0f}")
    add("vTwoEightBTwoNOneEntire", f"{b2_s['N1_Entire_over_SGH']:.2f}")
    add("vTwoEightBTwoNOneHeatK", f"{b2_s['N1_HeatK_over_SGH']:.2f}")
    add("vTwoEightBTwoConstLwTwo", f"{b2_c['const_F_LW2']:.6f}")
    add("vTwoEightBTwoRatThreeLwTwo", f"{b2_k['ratio_3dof_F_LW2']:.3f}")
    add("vTwoEightBTwoRatFourEntire", f"{b2_k['ratio_4dof_Entire']:.3f}")
    add("vTwoEightBTwoRatFourLwTwo", f"{b2_k['ratio_4dof_F_LW2']:.3f}")
    add("vTwoEightBTwoFourEntireSgh", f"{4.0 * b2_s['N1_Entire_over_SGH']:.2f}")
    add("vTwoEightBTwoRatSmBos", f"{b2_k['ratio_28dof_F_LW2_excluded']:.2f}")
    add("vTwoEightBTwoRatSmAll", f"{b2_k['ratio_118dof_F_LW2_excluded']:.2f}")

    # ------------------------------------------------------------------
    # Breakthrough B3: Ch. 8 Smooth Inhomogeneous S^4 Core & Direct RW Echo ODE
    # ------------------------------------------------------------------
    b3_c = b3["inhomogeneous_s4_core"]
    b3_o = b3["direct_rw_and_core_ode"]
    add("vTwoEightBThreeVDiff", fmt_sci(b3_c["V_diff_coleman"], 2))
    add("vTwoEightBThreeUCenter", f"{b3_c['u0_center']:.4f}")
    add("vTwoEightBThreeRHalf", f"{b3_c['r_half_Muv_inv']:.2f}")
    add("vTwoEightBThreeMir", f"{b3_c['m_IR_Muv']:.4f}")
    add("vTwoEightBThreeMTailFit", f"{b3_c['m_tail_fit_Muv']:.4f}")
    add("vTwoEightBThreeMTailErrPct", f"{100.0 * b3_c['m_tail_rel_err']:.2f}")
    add("vTwoEightBThreeHairSupp", fmt_sci(b3_c["log10_hair_supp_3Msun"], 2))
    add("vTwoEightBThreeRwUnitErr", fmt_sci(b3_o["max_rw_unitarity_err"], 2))
    add("vTwoEightBThreeOdeBoltzErr", fmt_sci(b3_o["max_ode_vs_boltz_rel_err_le_060"], 2))
    add("vTwoEightBThreeOdeQnm", fmt_sci(b3_o["R_ode_qnm_A200"], 3))
    add("vTwoEightBThreeBoltzQnm", fmt_sci(b3_o["R_boltz_qnm"], 3))
    add("vTwoEightBThreeCavMax", f"{b3_o['max_cavity_stability_product']:.3f}")
    add("vTwoEightBThreeEchoRat", f"{b3_o['echo1_over_prompt_schwarzschild']:.4f}")
    add("vTwoEightBThreeSlWZeroSq", f"{b3_c['sturm_liouville_l0_w0_sq_Muv2']:+.4f}")
    add("vTwoEightBThreeSlWOneSq", f"{b3_c['sturm_liouville_l0_w1_sq_Muv2']:+.4f}")
    add("vTwoEightBThreeSlLOneZero", fmt_sci(abs(b3_c["sturm_liouville_l1_zero_mode_Muv2"]), 2))
    add("vTwoEightBThreeTauInst", f"{b3_c['flat_breathing_tau_Muv_inv']:.2f}")
    add("vTwoEightBThreeRCrit", f"{b3_c['dirichlet_R_crit_Muv_inv']:.2f}")
    add("vTwoEightBThreeRdSHor", f"{b3_c['r_dS_horizon_Muv_inv']:.2f}")
    add("vTwoEightBThreeRMinusLow", f"{b3_c['curved_r_minus_u0_99_Muv_inv']:.2f}")
    add("vTwoEightBThreeRMinusHigh", f"{b3_c['curved_r_minus_u0_95_Muv_inv']:.2f}")

    # ------------------------------------------------------------------
    # Seam Closures v2.8.2: 15-Obs tau_q (Casimir+PMNS+Leptogenesis) & Shielded Inflation Corridor
    # ------------------------------------------------------------------
    sm1 = sm["seam1_unified_tau_leptons_pmns"]
    sm1_o = sm1["triplet_seesaw_observables"]
    sm1_c = sm1["massive_casimir_alignment"]
    sm1_l = sm1["leptogenesis_from_frozen_tau_q"]
    sm1_s = sm1["strong_cp_syzygy_audit"]
    sm2 = sm["seam2_xi_shielding_ceiling"]
    sm2_r = sm2["reheating_Nstar_bridge"]
    sm3 = sm["seam3_bmode_decoupling"]
    add("vTwoEightSeamLepChiTwo", f"{sm1_o['chi2_pmns_4obs']:.4f}")
    add("vTwoEightSeamLepSumMnu", f"{sm1_o['sum_mnu_eV']:.4f}")
    add("vTwoEightSeamLepMOne", f"{sm1_o['m1_meV']:.2f}")
    add("vTwoEightSeamLepMbb", f"{sm1_o['m_bb_meV']:.2f}")
    add("vTwoEightSeamLepDeltaCp", fmt_signed(sm1_o["delta_cp_deg"], 1))
    add("vTwoEightSeamLepCosDelta", fmt_signed(sm1_o["cos_delta_cp"], 3))
    add("vTwoEightSeamLepJlep", fmt_signed(sm1_o["J_lep"], 4))
    add("vTwoEightSeamLepMinC", f"{sm1['min_abs_coupling']:.2f}")
    add("vTwoEightSeamLepMaxC", f"{sm1['max_abs_coupling']:.2f}")
    add("vTwoEightSeamCasMuStar", f"{sm1_c['mu_L_star_exact_u_q']:.2f}")
    add("vTwoEightSeamCasDistTauQ", f"{sm1_c['dist_to_tau_q']:.4f}")
    add("vTwoEightSeamCasNtwTwoU", f"{sm1_c['massless_BL_ntw2_abs_u']:.4f}")
    add("vTwoEightSeamCasNtwThreeU", f"{sm1_c['massless_BL_ntw3_abs_u']:.4f}")
    add("vTwoEightSeamLeptoMRatTwo", f"{sm1_l['M2_over_M1']:.2f}")
    add("vTwoEightSeamLeptoMRatThree", f"{sm1_l['M3_over_M1']:.2f}")
    add("vTwoEightSeamLeptoKOne", f"{sm1_l['K1_washout']:.1f}")
    add("vTwoEightSeamLeptoMtilde", f"{sm1_l['m_tilde_1_eV']:.4f}")
    add("vTwoEightSeamLeptoEpsDI", f"{sm1_l['eps1_over_DI']:.2f}")
    add("vTwoEightSeamLeptoMOneTh", fmt_sci(sm1_l["M1_thermal_etaB_GeV"], 2))
    add("vTwoEightSeamLeptoEpsTh", fmt_sci(abs(sm1_l["eps1_thermal"]), 2))
    add("vTwoEightSeamLeptoYZeroTh", f"{sm1_l['y0_thermal']:.4f}")
    add("vTwoEightSeamLeptoEpsNonTh", fmt_sci(abs(sm1_l["eps1_nonthermal"]), 2))
    add("vTwoEightSeamLeptoTrehNonTh", fmt_sci(sm1_l["T_reh_nonthermal_GeV"], 2))
    add("vTwoEightSeamThetaBOne", fmt_signed(sm1_s["b1_unconstrained_theta_bar_rad"], 3))
    add("vTwoEightSeamThetaGcpInt", fmt_signed(sm1_s["gcp_interior_9argE4_rad"], 4))
    add("vTwoEightSeamBoundImTau", f"{sm1_s['boundary_conj_im_tau']:.4f}")
    add("vTwoEightSeamBoundPhi", fmt_signed(sm1_s["boundary_conj_phi_rad"], 3))
    add("vTwoEightSeamBoundRms", f"{sm1_s['boundary_conj_rms_dex']:.3f}")
    add("vTwoEightSeamBoundJcp", fmt_sci(sm1_s["boundary_conj_Jcp"], 2))
    add("vTwoEightSeamBoundTheta", fmt_sci(abs(sm1_s["boundary_conj_theta_bar_rad"]), 2))
    add("vTwoEightSeamTqZeroRms", f"{sm1_s['frozen_tau_q_zero_theta_rms_dex']:.3f}")
    add("vTwoEightSeamTqZeroTheta", fmt_sci(abs(sm1_s["frozen_tau_q_zero_theta_rad"]), 2))
    add("vTwoEightSeamXiBkMin", f"{sm2['xi_BS_min_BK18_N55']:.4f}")
    add("vTwoEightSeamNsBkMin", f"{sm2['ns_BK18_min_N55']:.4f}")
    add("vTwoEightSeamLamBkMin", fmt_sci(sm2["lam_eff_min_BK18_N55"], 2))
    add("vTwoEightSeamXiHiggsMax", f"{sm2['xi_BS_max_higgs_Ns4']:.2f}")
    add("vTwoEightSeamXiBlMax", f"{sm2['xi_BS_max_BL_PhiR_Ns2']:.2f}")
    add("vTwoEightSeamXiSingMax", f"{sm2['xi_BS_max_singlet_Ns1']:.2f}")
    add("vTwoEightSeamLamHiggsMax", fmt_sci(sm2["lam_eff_max_higgs_N55"], 2))
    add("vTwoEightSeamLamBlMax", fmt_sci(sm2["lam_eff_max_BL_N55"], 2))
    add("vTwoEightSeamLamSingMax", fmt_sci(sm2["lam_eff_max_singlet_N55"], 2))
    add("vTwoEightSeamRHiggsCeilSr", f"{sm2['r_higgs_ceil_sr_N55']:.5f}")
    add("vTwoEightSeamRHiggsCeilOde", f"{sm2['r_higgs_ceil_ode_N55']:.5f}")
    add("vTwoEightSeamRSingCeilOde", f"{sm2['r_singlet_ceil_ode_N55']:.5f}")
    add("vTwoEightSeamNsHiggsCeilOde", f"{sm2['ns_higgs_ceil_ode_N55']:.4f}")
    add("vTwoEightSeamDrHiggsPct", f"{sm2['dr_higgs_ceil_over_staro_pct']:.2f}")
    add("vTwoEightSeamVacUnitHiggs", f"{sm2['vac_unitarity_over_H_higgs_ceil']:,.0f}".replace(",", "{,}"))
    add("vTwoEightSeamVacUnitSing", f"{sm2['vac_unitarity_over_H_singlet_ceil']:,.0f}".replace(",", "{,}"))
    add("vTwoEightSeamNstarNonTh", f"{sm2_r['nonth_w0_Nstar']:.2f}")
    add("vTwoEightSeamNsNonTh", f"{sm2_r['nonth_w0_ns']:.4f}")
    add("vTwoEightSeamRNonTh", f"{sm2_r['nonth_w0_r']:.4f}")
    add("vTwoEightSeamNstarThWZero", f"{sm2_r['th_w0_Nstar']:.2f}")
    add("vTwoEightSeamNsThWZero", f"{sm2_r['th_w0_ns']:.4f}")
    add("vTwoEightSeamRThWZero", f"{sm2_r['th_w0_r']:.4f}")
    add("vTwoEightSeamNstarThWThird", f"{sm2_r['th_w13_Nstar']:.2f}")
    add("vTwoEightSeamNsThWThird", f"{sm2_r['th_w13_ns']:.4f}")
    add("vTwoEightSeamRThWThird", f"{sm2_r['th_w13_r']:.4f}")
    add("vTwoEightSeamRgXiUv", f"{sm2['rg_xiE_0_to_Muv']:.4f}")
    add("vTwoEightSeamRgAOneUv", f"{sm2['rg_A1_at_Muv_from_0']:.3f}")
    add("vTwoEightSeamRgShield", f"{sm2['rg_shield_ratio_from_0']:.2f}")
    add("vTwoEightSeamShieldFifty", f"{sm2['shield_higgs_xiBS50']:.3f}")
    add("vTwoEightSeamShieldFiveHun", f"{sm2['shield_higgs_xiBS500']:.3f}")
    add("vTwoEightSeamBmodeBase", fmt_sci(sm3["uv_supp_baseline_A1_1"], 2))
    add("vTwoEightSeamBmodeCeil", fmt_sci(sm3["uv_supp_ceiling_A1_192"], 2))

    # Lean 4.36.0 v2.7/v2.8 counts (split clearly between symbolic proofs and JSON threshold ledgers!)
    if lean is not None:
        add("vTwoSevenLeanSymThms", str(lean["formal_proofs"]["audited_theorems"]))
        add("vTwoSevenLeanLedgerThms", str(lean["calculations_ledger"]["audited_theorems"]))
        add("vTwoSevenLeanLedgerZeroAx", str(lean["calculations_ledger"]["zero_axiom_theorems"]))
        add("vTwoSevenLeanLedgerChecks", str(lean["calculations_ledger"]["ledger_checks_count"]))
        add("vTwoSevenLeanTotalThms", str(lean["total_audited_theorems"]))

    lines = [
        "% ============================================================================",
        "% AUTO-GENERATED FILE — DO NOT EDIT MANUALLY!",
        "% Generated by treatise_en/code/generate_numbers_v27.py from live v2.7.0 JSONs:",
        f"%   - results_v27_camb_massive_nu_theta.json (sha: {c['provenance']['script_sha256_16']})",
        f"%   - results_v27_fR_dss_junction.json       (sha: {d['provenance']['script_sha256_16']})",
        "% ============================================================================",
    ]
    for k, v in macros:
        lines.append(rf"\newcommand{{\{k}}}{{{v}}}")
    content = "\n".join(lines) + "\n"
    OUT_TEX_EN.write_text(content, encoding="utf-8")
    if TREATISE_RU.is_dir():
        shutil.copy2(OUT_TEX_EN, OUT_TEX_RU)
    print(f"Generated {len(macros)} macros in {OUT_TEX_EN} (mirrored to {OUT_TEX_RU})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
