#!/usr/bin/env python3
"""
Programmatically generates UPD_v4_0_0_AD090_Ledger.lean directly from the 5 live
verified AD-090 JSON datasets (Parts 15-18 + P03 v6.0.0) and compiles BOTH
UPD_v4_0_0_AD090_Formal_Proofs.lean (12 universal ordered-field theorems) AND
UPD_v4_0_0_AD090_Ledger.lean (8 zero-axiom ExactQ ledger theorems) live on
Lean 4.36.0. Writes LF-only lean4_v4_0_0_verification_report.json.
"""
from __future__ import annotations

import hashlib
import json
import os
import pathlib
import re
import shutil
import subprocess
import sys
import time
from fractions import Fraction

FDIR = pathlib.Path(__file__).resolve().parent
ROOT = FDIR.parent.parent
FRONTIER = ROOT / "open4_foundations_collab" / "antigravity_frontier_closures"
P03_JSON = ROOT / "papers_28" / "p03_emergent_gravitation" / "zenodo_github_en" / "data" / "results_emergent_gravitation.json"

JSON_FILES = {
    "part15": FRONTIER / "results_part15_clean_slate_cosmo_AB.json",
    "part16": FRONTIER / "results_part16_upd_v4_topological_vortex_dm.json",
    "part17": FRONTIER / "results_part17_v4_microphysics_5abc.json",
    "part18": FRONTIER / "results_part18_v4_claude_rev182_closures.json",
    "p03_v6": P03_JSON,
}


def sha16(p: pathlib.Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()[:16]


def to_exactq(val: float | int) -> str:
    """Exact decimal rational representation without floating-point binary noise."""
    s = f"{val:.12g}" if isinstance(val, float) else str(val)
    fr = Fraction(s)
    return f"⟨{fr.numerator}, {fr.denominator}, by decide⟩"


def q_lt(a: float | int, b: float | int) -> str:
    return f"ExactQ.lt ({to_exactq(a)}) ({to_exactq(b)})"


def q_le(a: float | int, b: float | int) -> str:
    return f"ExactQ.le ({to_exactq(a)}) ({to_exactq(b)})"


def q_eq(a: float | int, b: float | int) -> str:
    return f"ExactQ.eq ({to_exactq(a)}) ({to_exactq(b)})"


def build_ledger_lean() -> tuple[pathlib.Path, int]:
    data = {k: json.loads(p.read_text(encoding="utf-8")) for k, p in JSON_FILES.items()}
    fps = {k: sha16(p) for k, p in JSON_FILES.items()}

    p15 = data["part15"]
    p16 = data["part16"]
    p17 = data["part17"]
    p18 = data["part18"]
    p03 = data["p03_v6"]

    # Extract exact live values from each JSON
    a1 = p15["Hypothesis_A_TopologicalVortices_Relaxation_Voids"]["A1_core_checks"]
    wp3 = p17["part2_gate_5b_relic_and_exact_yukawa"]["exact_Yukawa_SIDM_candidates"]["WP3_Born_m8p0_med7p0_a3p5e-4"]
    wp3_sparc = p17["part3_live_sparc_exact_yukawa"]["WP3_Born_m8p0_med7p0_a3p5e-4"]
    portal = p17["part1_gate_5a_sm_decoupling"]["vector_portal_kinetic_mixing_NoGo"]
    grav_rate = p17["part1_gate_5a_sm_decoupling"]["pure_gravity_and_Planck_lattice_rates"]
    neff40 = p17["part1_gate_5a_sm_decoupling"]["decoupled_dark_sector_Delta_N_eff"]["xi_0.40"]["Delta_N_eff_g2"]

    wi2 = p18["part1_workitem2_lattice_lorentz"]
    wi3_don = p18["part2_workitem3_ec1_donadi_unitarity"]["Donadi2021_and_XENONnT_audit"]
    wi3_qgem = p18["part2_workitem3_ec1_donadi_unitarity"]["unitarity_reconciliation_with_Page_curve"]["QGEM_unshielded_Pb208_R8um_D200um_dx20um"]
    wi3_ch3 = p18["part2_workitem3_ec1_donadi_unitarity"]["exact_3D_homogeneous_sphere_10ms_Channel_III"]
    wi4 = p18["part3_workitem4_planck_desi_dr2_refit"]["UPD_v4_flat_Lambda_Planck_plus_DESI_DR2"]
    wi4_w0 = p18["part3_workitem4_planck_desi_dr2_refit"]["w0wa_comparison_Planck_plus_DESI_DR2"]
    wi5 = p18["part4_workitem5_gravothermal_sidm_sparc"]["WP3_Born_gravothermal_evolution_149_SPARC"]

    p03_ig = p03["induced_gravity_and_gs"]
    p03_wep = p03["unimodular_and_wep_sep"]
    p03_gm = p03["refractive_split_gm_nordtvedt"]

    # Build 8 structured zero-axiom ledger theorems
    theorems: list[tuple[str, str, list[str]]] = [
        (
            "ledger_part15_hypothesis_A_core_and_coma",
            "Part 15: Hypothesis A exact GR optical lensing, luminal GW, Coma r_500, and Bullet pass.",
            [
                q_eq(a1["g_lens_over_g_dyn"], 1),
                q_eq(a1["c_GW_over_c_gamma"], 1),
                q_eq(a1["Hughes_Drever_LIV"], 0),
                q_lt(5.5, a1["Coma_r500_Mtot_over_Mb"]),
                q_lt(a1["Coma_r500_Mtot_over_Mb"], 7.5),
                q_lt(-1.0, a1["Coma_r500_sigma"]),
                q_lt(a1["Coma_r500_sigma"], 1.0),
                q_lt(a1["Bullet_optical_depth_sig0p3"], 0.2),
            ],
        ),
        (
            "ledger_part17_portal_nogo_and_dark_bath",
            "Part 17 (Gate 5a): LZ 2024 vs BBN vector-portal no-go (eps_LZ < eps_BBN), pure-gravity rate << LZ, and Delta N_eff <= 0.0564 < 0.285.",
            [
                q_lt(portal["eps_max_from_LZ_2024"], portal["eps_min_from_BBN_tau_lt_0p1s"]),
                q_lt(1.0, portal["Aprime_lifetime_at_eps_LZ_s"]),
                q_lt(1e-44, portal["sigma_VN_at_eps_BBN_cm2"]),
                q_lt(40.0, grav_rate["orders_below_LZ_gravity"]),
                q_lt(60.0, grav_rate["orders_below_LZ_Planck6"]),
                q_lt(0.0, neff40),
                q_lt(neff40, 0.285),
            ],
        ),
        (
            "ledger_part17_wp3_born_yukawa_and_sparc",
            "Part 17 (Gate 5b): Canonical WP3_Born perturbative Yukawa SIDM bounds & live 149-galaxy SPARC isothermal RAR.",
            [
                q_eq(wp3["m_V_GeV"], 8),
                q_eq(wp3["m_med_MeV"], 7),
                q_lt(0.0, wp3["Born_kappa"]),
                q_lt(wp3["Born_kappa"], 1.0),
                q_lt(0.5, wp3["sigT_50kms_cm2_g"]),
                q_lt(wp3["sigT_50kms_cm2_g"], 3.0),
                q_lt(wp3["sigT_200kms_cm2_g"], wp3["sigT_50kms_cm2_g"]),
                q_lt(wp3["sigT_1000kms_cm2_g"], 0.1),
                q_lt(wp3["tau_Bullet"], 0.001),
                q_lt(0.5, wp3["ADM_etaV_over_etaB"]),
                q_lt(wp3["ADM_etaV_over_etaB"], 1.0),
                q_lt(wp3_sparc["RAR_rms_all_dex"], 0.155),
                q_lt(-0.01, wp3_sparc["RAR_bias_dwarfs_dex"]),
                q_lt(wp3_sparc["RAR_bias_dwarfs_dex"], 0.01),
            ],
        ),
        (
            "ledger_part18_wi2_4d_poisson_voronoi_isotropy",
            "Part 18 (WI 2 / Test 5.2): 4D Poisson-Voronoi N=200,000 SO(4) statistical isotropy and 10.9 orders below Hughes-Drever.",
            [
                q_eq(wi2["MC_4D_Voronoi_N"], 200000),
                q_lt(2.95, wi2["ratio_T0000_over_T0011_exact_3"]),
                q_lt(wi2["ratio_T0000_over_T0011_exact_3"], 3.05),
                q_lt(-0.01, wi2["anisotropy_eta_Voronoi"]),
                q_lt(wi2["anisotropy_eta_Voronoi"], 0.01),
                q_eq(wi2["anisotropy_eta_hypercubic_Z4"], 0.25),
                q_lt(10.0, wi2["margin_below_Hughes_Drever_orders"]),
                q_eq(wi2["1loop_dim4_LIV_from_covariant_FUV"], 0),
                q_lt(wi2["dim6_UV_correction_at_1e20eV"], 1e-15),
            ],
        ),
        (
            "ledger_part18_wi3_unitary_ec1_donadi_qgem",
            "Part 18 (WI 3 / Test 5.4): Legacy Markovian 205 fm exclusion by Donadi+ 2021 & XENONnT, QGEM t_pi, and optional Channel III targets.",
            [
                q_lt(1e7, wi3_don["legacy_Markovian_205fm_excl_HPGe_Donadi2021"]),
                q_lt(1e10, wi3_don["legacy_Markovian_205fm_excl_XENONnT"]),
                q_lt(wi3_don["nonMarkovian_Omega_c_1e6_suppression_at_10keV"], 1e-25),
                q_lt(0.0, wi3_qgem["t_QGEM_pi_ms"]),
                q_lt(wi3_qgem["t_QGEM_pi_ms"], 0.1),
                q_lt(1.0, wi3_qgem["classic_Bose2017_1e-14kg_t_pi_s"]),
                q_lt(wi3_qgem["classic_Bose2017_1e-14kg_t_pi_s"], 5.0),
                q_lt(400.0, wi3_ch3["Os192_Meissner"]["R_nm_for_10ms_touching"]),
                q_lt(wi3_ch3["Os192_Meissner"]["R_nm_for_10ms_touching"], wi3_ch3["Pb208_Meissner"]["R_nm_for_10ms_touching"]),
                q_lt(wi3_ch3["Pb208_Meissner"]["R_nm_for_10ms_touching"], wi3_ch3["Si28"]["R_nm_for_10ms_touching"]),
            ],
        ),
        (
            "ledger_part18_wi4_camb_planck_desi_dr2",
            "Part 18 (WI 4 / Tests 7.3-7.4): Live CAMB 2.0.5 joint Planck 2018 + DESI DR2 (13 BAO) refit, KBC void, S_8 vs DES Y6 & KiDS-Legacy, and CMB peaks.",
            [
                q_lt(68.0, wi4["H0_bestfit_km_s_Mpc"]),
                q_lt(wi4["H0_bestfit_km_s_Mpc"], 69.5),
                q_eq(wi4["Omega_m_bestfit"], 0.3),
                q_lt(146.5, wi4["r_d_CAMB_Mpc"]),
                q_lt(wi4["r_d_CAMB_Mpc"], 148.5),
                q_lt(wi4["chi2_DESI_DR2_13pts"], 13.0),
                q_lt(0.79, wi4["S_8_refit_CAMB"]),
                q_lt(wi4["S_8_refit_CAMB"], 0.82),
                q_lt(wi4["S_8_sigma_vs_DES_Y6_0p789pm0p012"], 2.0),
                q_lt(-1.0, wi4["S_8_sigma_vs_KiDS_Legacy2025_0p815pm0p018"]),
                q_lt(wi4["S_8_sigma_vs_KiDS_Legacy2025_0p815pm0p018"], 1.0),
                q_lt(71.5, wi4["KBC_local_void_H0_eff"]),
                q_lt(wi4["KBC_local_void_H0_eff"], 73.5),
                q_eq(wi4["CMB_peaks"]["ell_1"], 220),
                q_lt(530, wi4["CMB_peaks"]["ell_2"]),
                q_lt(wi4["CMB_peaks"]["ell_2"], 545),
                q_lt(805, wi4["CMB_peaks"]["ell_3"]),
                q_lt(wi4["CMB_peaks"]["ell_3"], 820),
                q_lt(wi4_w0["Delta_chi2_Lambda_vs_w0wa"], 12.0),
            ],
        ),
        (
            "ledger_part18_wi5_gravothermal_sidm_149_sparc",
            "Part 18 (WI 5 / Test 6.1): Gravothermal SIDM evolution across 149 live SPARC galaxies beats NFW without runaway field-dwarf collapse.",
            [
                q_eq(wi5["n_galaxies"], 149),
                q_eq(wi5["n_core_expansion_lt_0p15"], 149),
                q_eq(wi5["n_collapse_onset_ge_0p70"], 0),
                q_lt(0.0, wi5["median_tau_gt_all"]),
                q_lt(wi5["median_tau_gt_all"], 0.15),
                q_lt(wi5["median_tau_gt_dwarfs"], wi5["high_conc_plus2sig_dwarf_tau_gt"]),
                q_lt(wi5["high_conc_plus2sig_dwarf_tau_gt"], 0.70),
                q_lt(wi5["SPARC_RAR_rms_Gravothermal_SIDM_dex"], wi5["SPARC_RAR_rms_NFW_dex"]),
            ],
        ),
        (
            "ledger_p03_v6_uv_hierarchy_and_exact_gr_wep_sep",
            "P03 v6.0.0: Induced-gravity N_G = 48, A1 = +1, shielding margin M_UV / mu_floor > 13, exact GR alpha1 = alpha2 = Q2 = 0, and 5/5 sub-1-sigma WEP/SEP pulls.",
            [
                q_eq(p03_ig["A1_SM"], 1),
                q_eq(p03_ig["N_G_map"]["LW_quartic_sq"], 48),
                q_lt(13.0, p03_ig["shielding_margin_Muv_over_mufloor"]),
                q_lt(p03_ig["I_GS_map"]["LW_quartic_sq"], p03_ig["I_GS_map"]["E2"]),
                q_eq(p03_wep["n_pass"], 5),
                q_eq(p03_wep["eta_nordtvedt_exact_gr"], 0),
                q_eq(p03_wep["delta_sep_pulsar_exact_gr"], 0),
                q_lt(p03_wep["max_abs_pull_sigma"], 1.0),
                q_eq(p03_gm["alpha1_v4"], 0),
                q_eq(p03_gm["alpha2_v4"], 0),
                q_eq(p03_gm["q2_saturn_v4"], 0),
                q_eq(p03_gm["sympy_beta_schwarzschild"], 1),
                q_eq(p03_gm["sympy_nordtvedt_eta_gr"], 0),
            ],
        ),
    ]

    total_checks = sum(len(cs) for _, _, cs in theorems)

    lines = [
        "/-",
        "================================================================================",
        "UPD v4.0.0 (AD-090) — ZERO-AXIOM COMPUTATIONAL LEDGER CERTIFICATES (LEAN 4.36.0)",
        "================================================================================",
        "Author:       H. Pavliuk (Hryhorii Pavliuk, ORCID: 0009-0000-0899-3463)",
        "Active 5-Work Concept DOIs:",
        "  - UPD Monograph v4.0.0:          10.5281/zenodo.24747001",
        "  - UWVD Monograph v5.0.0:         10.5281/zenodo.24966404",
        "  - Single-Action Flagship v4.0.0: 10.5281/zenodo.24799502",
        "  - Universal Emergent Grav P03:   10.5281/zenodo.24348874",
        "  - Experimentum Crucis 1 P06:     10.5281/zenodo.24339964",
        "",
        f"Programmatically generated from 5 live verified v4.0.0 JSON ledgers ({len(theorems)} theorems,",
        f"{total_checks} exact rational threshold checks). Every ledger theorem is checked by",
        "pure Lean 4.36.0 kernel reduction (`by decide` -> ZERO axioms, ZERO sorry).",
        "",
        "Source JSON SHA-256 Fingerprints (16-hex prefix):",
        f"  - part15 : {fps['part15']}  (results_part15_clean_slate_cosmo_AB.json)",
        f"  - part16 : {fps['part16']}  (results_part16_upd_v4_topological_vortex_dm.json)",
        f"  - part17 : {fps['part17']}  (results_part17_v4_microphysics_5abc.json)",
        f"  - part18 : {fps['part18']}  (results_part18_v4_claude_rev182_closures.json)",
        f"  - p03_v6 : {fps['p03_v6']}  (results_emergent_gravitation.json)",
        "================================================================================",
        "-/",
        "",
        "import Std",
        "",
        "namespace UPDv4AD090Ledger",
        "",
        "structure ExactQ where",
        "  num  : Int",
        "  den  : Nat",
        "  hden : 0 < den",
        "",
        "abbrev ExactQ.lt (a b : ExactQ) : Prop := a.num * (b.den : Int) < b.num * (a.den : Int)",
        "abbrev ExactQ.le (a b : ExactQ) : Prop := a.num * (b.den : Int) ≤ b.num * (a.den : Int)",
        "abbrev ExactQ.eq (a b : ExactQ) : Prop := a.num * (b.den : Int) = b.num * (a.den : Int)",
        "def ExactQ.toRat (a : ExactQ) : Rat := (a.num : Rat) / ((a.den : Int) : Rat)",
        "",
        "/-- Soundness bridge: `ExactQ.lt a b` is logically equivalent to `a.toRat < b.toRat`. -/",
        "theorem ExactQ.lt_iff_toRat (a b : ExactQ) : a.lt b ↔ a.toRat < b.toRat := by",
        "  unfold ExactQ.lt ExactQ.toRat",
        "  have hai : (0 : Int) < (a.den : Int) := by have := a.hden; omega",
        "  have hbi : (0 : Int) < (b.den : Int) := by have := b.hden; omega",
        "  have ha : (0 : Rat) < ((a.den : Int) : Rat) := Rat.intCast_lt_intCast.mpr hai",
        "  have hb : (0 : Rat) < ((b.den : Int) : Rat) := Rat.intCast_lt_intCast.mpr hbi",
        "  have hab : (0 : Rat) < ((a.den : Int) : Rat) * ((b.den : Int) : Rat) := by",
        "    have h := Rat.mul_lt_mul_of_pos_right ha hb; grind",
        "  have hiff : (a.num : Rat) / ((a.den : Int) : Rat) < (b.num : Rat) / ((b.den : Int) : Rat) ↔",
        "              (a.num : Rat) * ((b.den : Int) : Rat) < (b.num : Rat) * ((a.den : Int) : Rat) := by",
        "    constructor <;> intro h",
        "    · have hm := Rat.mul_lt_mul_of_pos_right h hab",
        "      have hneA : ((a.den : Int) : Rat) ≠ 0 := by grind",
        "      have hneB : ((b.den : Int) : Rat) ≠ 0 := by grind",
        "      grind",
        "    · have hinv : (0 : Rat) < 1 / (((a.den : Int) : Rat) * ((b.den : Int) : Rat)) := by",
        "        have hne : ((a.den : Int) : Rat) * ((b.den : Int) : Rat) ≠ 0 := by grind",
        "        by_cases hp : (0 : Rat) < 1 / (((a.den : Int) : Rat) * ((b.den : Int) : Rat))",
        "        · exact hp",
        "        · have hle : 1 / (((a.den : Int) : Rat) * ((b.den : Int) : Rat)) ≤ 0 := by grind",
        "          have hmul : (1 / (((a.den : Int) : Rat) * ((b.den : Int) : Rat))) * (((a.den : Int) : Rat) * ((b.den : Int) : Rat)) ≤ 0 := by",
        "            by_cases heq : 1 / (((a.den : Int) : Rat) * ((b.den : Int) : Rat)) = 0",
        "            · rw [heq]; grind",
        "            · have hlt : 1 / (((a.den : Int) : Rat) * ((b.den : Int) : Rat)) < 0 := by grind",
        "              have hm := Rat.mul_lt_mul_of_pos_right hlt hab",
        "              grind",
        "          have h1 : (1 / (((a.den : Int) : Rat) * ((b.den : Int) : Rat))) * (((a.den : Int) : Rat) * ((b.den : Int) : Rat)) = 1 := by grind",
        "          grind",
        "      have hm := Rat.mul_lt_mul_of_pos_right h hinv",
        "      have hneA : ((a.den : Int) : Rat) ≠ 0 := by grind",
        "      have hneB : ((b.den : Int) : Rat) ≠ 0 := by grind",
        "      grind",
        "  rw [hiff]",
        "  have hcast : ((a.num * (b.den : Int) : Int) : Rat) < ((b.num * (a.den : Int) : Int) : Rat) ↔",
        "               a.num * (b.den : Int) < b.num * (a.den : Int) := Rat.intCast_lt_intCast",
        "  grind",
        "",
    ]

    for name, doc, checks in theorems:
        lines.append(f"/-- {doc} -/")
        lines.append(f"theorem {name} :")
        for idx, chk in enumerate(checks):
            sep = " ∧" if idx < len(checks) - 1 else " := by"
            lines.append(f"    ({chk}){sep}")
        lines.append("  decide")
        lines.append("")

    lines.append("end UPDv4AD090Ledger")
    lines.append("")
    lines.append("-- ============================================================================")
    lines.append("-- KERNEL AXIOM AUDIT: ZERO `sorryAx`, ZERO CUSTOM AXIOMS!")
    lines.append("-- ============================================================================")
    lines.append("#print axioms UPDv4AD090Ledger.ExactQ.lt_iff_toRat")
    for name, _, _ in theorems:
        lines.append(f"#print axioms UPDv4AD090Ledger.{name}")
    lines.append("")

    out_path = FDIR / "UPD_v4_0_0_AD090_Ledger.lean"
    out_path.write_bytes("\n".join(lines).encode("utf-8"))
    return out_path, total_checks


def find_lean() -> str:
    for cand in [
        os.environ.get("LEAN_EXE", ""),
        os.environ.get("LEAN_BIN", ""),
        str(pathlib.Path.home() / ".elan" / "bin" / "lean.exe"),
        shutil.which("lean") or "",
    ]:
        if cand and pathlib.Path(cand).exists():
            return cand
    raise FileNotFoundError("lean executable not found")


def audit_lean(lean_bin: str, lean_file: pathlib.Path) -> dict:
    t0 = time.perf_counter()
    proc = subprocess.run([lean_bin, str(lean_file)], capture_output=True, text=True, encoding="utf-8")
    dt = time.perf_counter() - t0
    out = proc.stdout + "\n" + proc.stderr
    allowed = {"propext", "Classical.choice", "Quot.sound"}
    bad = []
    audited = 0
    zero_ax = 0
    for ln in out.splitlines():
        if "does not depend on any axioms" in ln:
            audited += 1
            zero_ax += 1
        elif "depends on axioms:" in ln:
            audited += 1
            m = re.search(r"\[([^\]]+)\]", ln)
            if m:
                for ax in (x.strip() for x in m.group(1).split(",") if x.strip()):
                    if ax not in allowed:
                        bad.append(ax)
    sorry_hits = sum(1 for ln in out.splitlines() if "sorryAx" in ln or "declaration uses 'sorry'" in ln)
    warn_hits = sum(1 for ln in out.splitlines() if ": warning:" in ln)
    err_hits = sum(1 for ln in out.splitlines() if ": error" in ln)
    return {
        "file": lean_file.name,
        "sha256_16": sha16(lean_file),
        "exit_code": proc.returncode,
        "elapsed_sec": round(dt, 2),
        "audited_declarations": audited,
        "zero_axiom_declarations": zero_ax,
        "sorry_count": sorry_hits,
        "warning_count": warn_hits,
        "error_count": err_hits,
        "bad_axioms": bad,
        "PASS": bool(proc.returncode == 0 and sorry_hits == 0 and warn_hits == 0 and err_hits == 0 and not bad),
        "tail": out.splitlines()[-20:] if proc.returncode != 0 else [],
    }


def main() -> int:
    ledger_path, total_checks = build_ledger_lean()
    formal_path = FDIR / "UPD_v4_0_0_AD090_Formal_Proofs.lean"
    lean_bin = find_lean()
    ver = subprocess.run([lean_bin, "--version"], capture_output=True, text=True).stdout.strip()

    r_formal = audit_lean(lean_bin, formal_path)
    r_ledger = audit_lean(lean_bin, ledger_path)
    r_ledger["ledger_checks_count"] = total_checks

    cyr = []
    for p in (formal_path, ledger_path):
        if re.search(r"[\u0400-\u04FF]", p.read_text(encoding="utf-8")):
            cyr.append(p.name)

    report = {
        "edition": "UPD v4.0.0 (AD-090)",
        "date": "2026-12-21",
        "lean_version": ver.split("version ")[-1].split(",")[0] if "version " in ver else ver,
        "v4_formal_proofs": r_formal,
        "v4_calculations_ledger": r_ledger,
        "total_v4_audited_declarations": r_formal["audited_declarations"] + r_ledger["audited_declarations"],
        "total_v4_zero_axiom_declarations": r_formal["zero_axiom_declarations"] + r_ledger["zero_axiom_declarations"],
        "total_v4_ledger_checks": total_checks,
        "source_json_fingerprints": {k: sha16(p) for k, p in JSON_FILES.items()},
        "cyrillic_hits": cyr,
        "ALL_PASSED": bool(
            r_formal["PASS"]
            and r_ledger["PASS"]
            and r_formal["audited_declarations"] == 12
            and r_ledger["audited_declarations"] == 9
            and len(cyr) == 0
        ),
    }
    rep_path = FDIR / "lean4_v4_0_0_verification_report.json"
    rep_path.write_bytes((json.dumps(report, indent=2, ensure_ascii=True) + "\n").encode("utf-8"))
    print(json.dumps(report, indent=2))
    return 0 if report["ALL_PASSED"] else 1


if __name__ == "__main__":
    sys.exit(main())
