#!/usr/bin/env python3
"""
Auto-generate treatise_en/numbers_v26.tex strictly from the 3 live v2.6.1 JSON
audit files (and formal_lean4/lean4_verification_report.json when available).
Zero hand-typed numbers anywhere in prose or tables (WORK_PROTOCOL.md Sec. 3.2).

Author: H. Pavliuk (ORCID: 0009-0000-0899-3463)
"""

from __future__ import annotations

import json
import math
from pathlib import Path

CODE_DIR = Path(__file__).resolve().parent
TREATISE_EN = CODE_DIR.parent
MONO_ROOT = TREATISE_EN.parent
OUT_TEX = TREATISE_EN / "numbers_v26.tex"

CAMB_JSON = CODE_DIR / "results_v26_so10_camb_lowell.json"
NS_JSON = CODE_DIR / "results_v26_yjunction_vmd_tov.json"
OS_JSON = CODE_DIR / "results_v26_dynamical_collapse_core.json"
LEAN_JSON = MONO_ROOT / "formal_lean4" / "lean4_verification_report.json"


def fmt_sci(x: float, sig: int = 2) -> str:
    """Format positive float as clean LaTeX a.bb\\times 10^{n}."""
    if x == 0.0:
        return "0"
    exp = int(math.floor(math.log10(abs(x))))
    mant = x / (10.0 ** exp)
    return rf"{mant:.{sig}f}\times 10^{{{exp}}}"


def fmt_signed(x: float, dec: int = 2) -> str:
    return f"+{x:.{dec}f}" if x > 0 else f"{x:.{dec}f}"


def main() -> int:
    c = json.loads(CAMB_JSON.read_text(encoding="utf-8"))
    ns = json.loads(NS_JSON.read_text(encoding="utf-8"))
    os_d = json.loads(OS_JSON.read_text(encoding="utf-8"))
    lean = json.loads(LEAN_JSON.read_text(encoding="utf-8")) if LEAN_JSON.exists() else None

    macros: list[tuple[str, str]] = []

    def add(name: str, val: str) -> None:
        macros.append((name, val))

    # ------------------------------------------------------------------
    # A1: Pre-inflationary SO(10) -> SM Mukhanov-Sasaki + CAMB 2D Scan
    # ------------------------------------------------------------------
    ps = c["pure_starobinsky"]
    add("vTwoSixCambNs", f"{ps['n_s_MS']:.5f}")
    add("vTwoSixCambR", f"{ps['r_MS']:.5f}")
    add("vTwoSixCambDTwoPure", f"{ps['D2_TT_uK2']:.1f}")
    add("vTwoSixCambLbReioIdeal", f"{ps['litebird_snr_reio_2_10_ideal']:.2f}")
    add("vTwoSixCambLbRecoIdeal", f"{ps['litebird_snr_reco_30_150_ideal']:.2f}")
    add("vTwoSixCambLbTotIdeal", f"{ps['litebird_snr_total_ideal']:.2f}")
    add("vTwoSixCambLbRealistic", f"{ps['litebird_snr_realistic_mission_target']:.2f}")

    for tag, key in [
        ("Opt", "SO10_g1p50_N7p30"),
        ("Edge", "SO10_g1p75_N6p75"),
        ("Tens", "SO10_g2p00_N6p20"),
        ("Excl", "SO10_g1p50_N5p50"),
    ]:
        s = c["scenarios"][key]
        add(f"vTwoSixCamb{tag}Ntot", f"{s['N_tot_efolds']:.2f}")
        add(f"vTwoSixCamb{tag}Ksb", fmt_sci(s["k_SB_Mpc_inv"], 1))
        add(f"vTwoSixCamb{tag}Pt", f"{s['MS_PT_ratio_1e5']:.3f}")
        add(f"vTwoSixCamb{tag}PtAn", f"{s['analytic_tensor_boost']:.3f}")
        add(f"vTwoSixCamb{tag}DTwo", f"{s['D2_TT_uK2']:.1f}")
        add(f"vTwoSixCamb{tag}DropPct", f"{s['D2_TT_suppression_pct']:.1f}")
        add(f"vTwoSixCamb{tag}DLogL", fmt_signed(s["Delta_lowell_TT_minus2lnL"], 2))
        add(f"vTwoSixCamb{tag}DAIC", fmt_signed(s["Delta_AIC_3param"], 2))
        add(f"vTwoSixCamb{tag}Shift", fmt_sci(s["max_rel_TT_shift_220_2000"], 2))
        add(f"vTwoSixCamb{tag}BBTwo", f"{s['BB_boost_ell2']:.3f}")
        add(f"vTwoSixCamb{tag}DipMin", f"{s['MS_Pzeta_dip_min_ratio']:.4f}")
        add(f"vTwoSixCamb{tag}DipK", fmt_sci(s["MS_Pzeta_dip_k_Mpc_inv"], 1))
        add(f"vTwoSixCamb{tag}PzOneE", f"{s['MS_Pzeta_ratio_1e5']:.2f}")

    aps = c["acoustic_peak_protection_summary"]
    add("vTwoSixCambMaxShiftAllowed", fmt_sci(aps["max_rel_TT_220_2000_planck_allowed"], 2))
    add("vTwoSixCambMaxShiftAll", fmt_sci(aps["max_rel_TT_220_2000_all_4_incl_excluded"], 2))

    # 2D (N_tot, w_N) bounds
    s2d = c["scan_2d_Ntot_wN"]
    bw = s2d["N_tot_min_95CL_by_wN"]
    for wtag, wkey in [
        ("WThirtyFive", "0.35"), ("WForty", "0.40"), ("WFifty", "0.50"),
        ("WSixty", "0.60"), ("WSeventy", "0.70"), ("WEightyFive", "0.85"), ("WOneHundred", "1.00"),
    ]:
        add(f"vTwoSixCambNmin{wtag}", f"{bw[wkey]['N_tot_min_95CL']:.2f}")
        add(f"vTwoSixCambMinLL{wtag}", fmt_signed(bw[wkey]["min_Delta_minus2lnL"], 2))
    add("vTwoSixCambNminProfile", f"{s2d['profile_lower_bound_N_tot_min_95CL_wN_0p35_to_1p00']:.2f}")
    add("vTwoSixCambNminSuff", f"{s2d['sufficient_N_tot_min_95CL_wN_0p35_to_1p00']:.2f}")

    # Sensitivity table (8 rows)
    sens_tags = [
        "SensOneFiveWThirtyFive", "SensOneFiveWFifty", "SensOneFiveWSeventy", "SensOneFiveWOneHundred",
        "SensOneSevenWThirtyFive", "SensOneSevenWFifty", "SensOneSevenWSeventy", "SensOneSevenWOneHundred",
    ]
    for stag, row in zip(sens_tags, c["width_sensitivity_table"]):
        add(f"vTwoSixCamb{stag}LL", fmt_signed(row["Delta_minus2lnL"], 2))
        add(f"vTwoSixCamb{stag}AIC", fmt_signed(row["Delta_AIC_3param"], 2))
        add(f"vTwoSixCamb{stag}Peak", f"{row['max_Pzeta_ratio']:.2f}")
        add(f"vTwoSixCamb{stag}DTwo", f"{row['D2_TT_uK2']:.1f}")

    # Spinodal roll mapping
    spin_by_eta = {int(r["eta_m"]): r["w_N_roll"] for r in c["microscopic_spinodal_width_mapping"]}
    add("vTwoSixSpinWThree", f"{spin_by_eta[3]:.2f}")
    add("vTwoSixSpinWSix", f"{spin_by_eta[6]:.2f}")
    add("vTwoSixSpinWTen", f"{spin_by_eta[10]:.2f}")
    add("vTwoSixSpinWTwelve", f"{spin_by_eta[12]:.2f}")
    add("vTwoSixSpinWSixteen", f"{spin_by_eta[16]:.2f}")

    # ------------------------------------------------------------------
    # A2: Unshifted Walecka sigma-omega-rho + Y-Junction Percolation TOV
    # ------------------------------------------------------------------
    fi = ns["fixed_inputs"]
    add("vTwoSixNsGrhoKsrf", f"{fi['g_rho_KSRF']:.3f}")
    add("vTwoSixNsGomKsrf", f"{fi['g_omega_VMD_3_2_grho']:.3f}")
    add("vTwoSixNsVcore", f"{fi['v_core_fm3']:.3f}")

    for tag, key in [
        ("Bare", "Bare_Perc_g0_Walecka"),
        ("KsrfDipOne", "KSRF_g8p92_Dipole_mOm"),
        ("KsrfDipOneFive", "KSRF_g8p92_Dipole_1p5mOm"),
        ("KsrfMonoOneFive", "KSRF_g8p92_Monopole_1p5mOm"),
        ("RmfElevenDipOne", "RMF_g11p5_Dipole_mOm"),
        ("RmfElevenDipOneFive", "RMF_g11p5_Dipole_1p5mOm"),
        ("RmfTwelveDipOneTwo", "RMF_g12p0_Dipole_1p2mOm"),
    ]:
        m = ns["models"][key]
        add(f"vTwoSixNs{tag}Mstar", f"{m['M_star_over_MN_sat']:.3f}")
        add(f"vTwoSixNs{tag}EpsCross", f"{m['eps_cross_SLy_MeV_fm3']:.1f}")
        add(f"vTwoSixNs{tag}PCross", f"{m['P_cross_SLy_MeV_fm3']:.2f}")
        add(f"vTwoSixNs{tag}MaxCsSq", f"{m['max_cs2_in_star']:.3f}")
        add(f"vTwoSixNs{tag}CsThirtyFive", f"{m['asymp_cs2_35n0']:.3f}")
        add(f"vTwoSixNs{tag}CsHundred", f"{m['asymp_cs2_100n0']:.3f}")
        add(f"vTwoSixNs{tag}CsFiveHundred", f"{m['asymp_cs2_500n0']:.3f}")
        add(f"vTwoSixNs{tag}Mmax", f"{m['M_max_Msun']:.3f}")
        add(f"vTwoSixNs{tag}ROneFour", f"{m['R_1p4_km']:.2f}")
        add(f"vTwoSixNs{tag}LamOneFour", f"{m['Lambda_1p4']:.1f}")
        add(f"vTwoSixNs{tag}Onset", f"{m['quark_drip_onset_n_over_n0']:.2f}")
        add(f"vTwoSixNs{tag}FqMmax", f"{m['fq_at_Mmax']:.2f}")
        if m["R_2p07_km"] is not None:
            add(f"vTwoSixNs{tag}RTwoZeroSeven", f"{m['R_2p07_km']:.2f}")

    # ------------------------------------------------------------------
    # A3: 4th-Order f(R) Collapse — Pure Forward-in-Time Pade + UV Core
    # ------------------------------------------------------------------
    cc = os_d["core_constants"]
    add("vTwoSixOsRcore", f"{cc['R_core_Mpl2']:.2f}")
    add("vTwoSixOsHds", f"{cc['H_dS_Mpl']:.3f}")
    add("vTwoSixOsAlphaCrit", f"{cc['alpha_R_crit_cubic']:.3f}")

    p25 = os_d["global_pade_models"]["Pade_Rtr25"]
    p15 = os_d["global_pade_models"]["Pade_Rtr15"]
    add("vTwoSixPadeRsTwentyFive", f"{p25['R_s']:.1f}")
    add("vTwoSixPadeRsFifteen", f"{p15['R_s']:.1f}")
    add("vTwoSixPadeMinFp", f"{p25['global_min_fprime_on_0_inf']:.2f}")
    add("vTwoSixPadeMinFpp", f"{p25['global_min_fprimeprime_on_0_inf']:.2f}")
    add("vTwoSixPadeRAOneZero", f"{p25['R_A1_sign_flip']:.2f}")
    add("vTwoSixPadeRsad", f"{p25['R_scalaron_saddle']:.2f}")
    add("vTwoSixPadeMeffSq", f"{p25['m_eff_sq_at_Rcore']:.3f}")

    for tag, section, key in [
        ("CubOne", "trajectories", "Cubic_a1a2a3_Dust_aR1p0"),
        ("CubTwo", "trajectories", "Cubic_a1a2a3_Dust_aR2p0"),
        ("CubRad", "trajectories", "Cubic_a1a2a3_Rad_aR2p0"),
        ("LogOneFive", "trajectories", "Log_1Loop_Dust_aR1p5"),
        ("FwdGrDust", "forward_in_time_trajectories", "Pade_Fwd_GRBasin_Dust"),
        ("FwdGrCons", "forward_in_time_trajectories", "Pade_Fwd_GRCons_Dust"),
        ("FwdZeroDust", "forward_in_time_trajectories", "Pade_Fwd_ZeroRd_Dust"),
        ("FwdZeroRad", "forward_in_time_trajectories", "Pade_Fwd_ZeroRd_Rad"),
    ]:
        t = os_d[section][key]
        add(f"vTwoSixOs{tag}Hzero", f"{t['H0_collapsing']:.2f}")
        add(f"vTwoSixOs{tag}Rzero", f"{t['R0_initial']:.1f}")
        add(f"vTwoSixOs{tag}TauBounce", f"{t['tau_bounce_tPlred']:.3f}")
        add(f"vTwoSixOs{tag}TauSingGr", f"{t['tau_singularity_GR_tPlred']:.3f}")
        add(f"vTwoSixOs{tag}AminRatio", f"{t['a_min_over_a0']:.3f}")
        add(f"vTwoSixOs{tag}Rbounce", f"{t['R_at_bounce']:.1f}")
        add(f"vTwoSixOs{tag}RmaxRatio", f"{t['R_max_over_Rcore']:.3f}")
        add(f"vTwoSixOs{tag}MinFp", f"{t['min_fprime']:.1f}")
        add(f"vTwoSixOs{tag}MinFpp", f"{t['min_fprimeprime']:.2f}")
        add(f"vTwoSixOs{tag}RelErrR", fmt_sci(t["rel_err_R_final_vs_Rcore"], 2))
        add(f"vTwoSixOs{tag}MaxCrel", fmt_sci(t["max_friedmann_constraint_rel_err"], 2))
        if "A1_eff_initial" in t:
            add(f"vTwoSixOs{tag}AoneZero", fmt_signed(t["A1_eff_initial"], 3))

    # Part III: 2D Pade Basin-of-Attraction Maps & Counterexamples
    bm = os_d["pade_basin_of_attraction_maps"]
    sA = bm["slice_A_scalaron_R0_Rdot0"]
    sB = bm["slice_B_GR_consistent_rho0_H0"]
    add("vTwoSixBasinAValid", str(sA["valid_closed_points"]))
    add("vTwoSixBasinANoCl", str(sA["no_closed_points"]))
    add("vTwoSixBasinAUvCnt", str(sA["uv_core_bounce_count"]))
    add("vTwoSixBasinAUvPct", f"{sA['uv_core_bounce_pct_valid']:.1f}")
    add("vTwoSixBasinALowCnt", str(sA["low_R_bounce_count"]))
    add("vTwoSixBasinALowPct", f"{sA['low_R_bounce_pct_valid']:.1f}")
    add("vTwoSixBasinASingCnt", str(sA["singularity_count"]))
    add("vTwoSixBasinASingPct", f"{sA['singularity_pct_valid']:.1f}")
    add("vTwoSixBasinBValid", str(sB["valid_closed_points"]))
    add("vTwoSixBasinBUvCnt", str(sB["uv_core_bounce_count"]))
    add("vTwoSixBasinBUvPct", f"{sB['uv_core_bounce_pct_valid']:.1f}")
    add("vTwoSixBasinBLowCnt", str(sB["low_R_bounce_count"]))
    add("vTwoSixBasinBLowPct", f"{sB['low_R_bounce_pct_valid']:.1f}")
    add("vTwoSixBasinBSingCnt", str(sB["singularity_count"]))
    add("vTwoSixBasinBSingPct", f"{sB['singularity_pct_valid']:.1f}")
    add("vTwoSixBasinBMinRho", f"{sB['min_rho0_for_GR_consistent_uv_capture_on_grid']:.2f}")
    dg = bm["diagnostic_counterexamples_and_gr_benchmarks"]
    add("vTwoSixDiagRdZeroRend", f"{dg['Counterex_R0_4_Rd0_0_rho10_H-0p3']['R_end']:.2f}")
    add("vTwoSixDiagRdFiveRend", f"{dg['Counterex_R0_4_Rd0_5_rho10_H-0p3']['R_end']:.2f}")
    add("vTwoSixDiagGrTenSlowRend", f"{dg['Counterex_GRcons_rho10_H-0p3']['R_end']:.2f}")
    add("vTwoSixDiagGrFourSlowRend", f"{dg['Counterex_GRcons_rho4_H-0p3']['R_end']:.2f}")

    # ------------------------------------------------------------------
    # Lean 4 Verification Ledger Counts
    # ------------------------------------------------------------------
    if lean is not None:
        add("vTwoSixLeanSymThms", str(lean["formal_proofs"]["audited_theorems"]))
        add("vTwoSixLeanLedgerThms", str(lean["calculations_ledger"]["audited_theorems"]))
        add("vTwoSixLeanTotalThms", str(lean["total_audited_theorems"]))
        add("vTwoSixLeanLedgerChecks", str(lean["calculations_ledger"]["ledger_checks_count"]))

    out_lines = [
        "% ============================================================================",
        "% AUTO-GENERATED FILE — DO NOT EDIT MANUALLY!",
        "% Generated by treatise_en/code/generate_numbers_v26.py from live v2.6.1 JSONs:",
        f"%   - results_v26_so10_camb_lowell.json        (script sha: {c['provenance']['script_sha256_16']})",
        f"%   - results_v26_yjunction_vmd_tov.json       (script sha: {ns['provenance']['script_sha256_16']})",
        f"%   - results_v26_dynamical_collapse_core.json (script sha: {os_d['provenance']['script_sha256_16']})",
        "% ============================================================================",
    ]
    for name, val in macros:
        out_lines.append(f"\\newcommand{{\\{name}}}{{{val}}}")

    OUT_TEX.write_text("\n".join(out_lines) + "\n", encoding="utf-8")
    print(f"Generated {OUT_TEX} with {len(macros)} auto-generated macros.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
