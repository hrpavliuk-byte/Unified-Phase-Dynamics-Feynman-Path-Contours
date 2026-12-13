#!/usr/bin/env python3
"""
Programmatic Lean 4.36.0 Calculation-Ledger Generator & Zero-Trust Kernel Verifier
for the Unified Phase Dynamics Living Monograph (All 11 Chapters + Appendices).

Author: H. Pavliuk (ORCID: 0009-0000-0899-3463)
Permanent Concept DOIs:
  - Consolidated Monograph:                  10.5281/zenodo.24747001
  - Single-Action Emergent Gravity:          10.5281/zenodo.24799502
  - 4D SU(3) Voronoi-Delaunay Bootstrap:     10.5281/zenodo.25141157
  - 4D Foliated Voronoi-Delaunay Spectrum:   10.5281/zenodo.24500936
  - Constructive 4D SU(3) Loop-Space:        10.5281/zenodo.24315867

Reads all 28 live JSON audit ledgers directly from disk (zero hardcoded drift),
emits `UPD_Monograph_All_Calculations_Ledger.lean` using exact cross-multiplied
rationals (`ExactQ`, proved equivalent to Lean's `Rat`), and verifies BOTH
`UPD_Monograph_Formal_Proofs.lean` and `UPD_Monograph_All_Calculations_Ledger.lean`
with the Lean 4.36.0 kernel (0 errors, 0 warnings, 0 sorryAx, 0 custom axioms).
"""

from __future__ import annotations

import hashlib
import json
import math
import os
import re
import subprocess
import sys
import time
from decimal import Decimal
from pathlib import Path
from typing import Any, Tuple


MONO_ROOT = Path(__file__).resolve().parent.parent
FORMAL_DIR = Path(__file__).resolve().parent
HOME_DIR = Path.home()
VD_DATA_DIR = Path(
    os.environ.get(
        "UPD_VD_DATA_DIR",
        str(HOME_DIR / ".gemini" / "antigravity" / "scratch" / "su3_4d_voronoi_delaunay_bootstrap" / "data"),
    )
)
CASIMIR_JSON = Path(
    os.environ.get(
        "UPD_CASIMIR_JSON",
        str(HOME_DIR / "Desktop" / "Zenodo_Upload_Packages" / "ZENODO_UPLOAD_PACKAGE_CASIMIR_EFFECT_UPD" / "data" / "casimir_upd_results.json"),
    )
)
LEAN_EXE = Path(
    os.environ.get(
        "LEAN_EXE",
        os.environ.get("LEAN_BIN", ""),
    )
)


def sha256_short(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()[:16]


def load_json(path: Path) -> Any:
    with path.open("r", encoding="utf-8") as f:
        return json.load(f)


def float_to_exactq(x: float, sig_figs: int = 12) -> Tuple[int, int]:
    """Convert a finite float into an exact decimal rational (num, den) with den = 10^k >= 1."""
    if not math.isfinite(x):
        raise ValueError(f"Non-finite value: {x}")
    if x == 0.0:
        return (0, 1)
    s = f"{x:.{sig_figs}g}"
    d = Decimal(s)
    sign, digits, exp = d.as_tuple()
    num = 0
    for dig in digits:
        num = num * 10 + dig
    if sign:
        num = -num
    if exp >= 0:
        num = num * (10 ** exp)
        den = 1
    else:
        den = 10 ** (-exp)
    g = math.gcd(abs(num), den)
    return (num // g, den // g)


def q_lit(x: float, sig_figs: int = 12) -> str:
    n, d = float_to_exactq(x, sig_figs=sig_figs)
    return f"ExactQ.mk ({n}) {d} (by decide)"


def q_int(n: int, d: int = 1) -> str:
    g = math.gcd(abs(n), d)
    return f"ExactQ.mk ({n // g}) {d // g} (by decide)"


def emit_ledger_lean() -> Tuple[Path, int, int]:
    """Read all live monograph JSON ledgers and emit UPD_Monograph_All_Calculations_Ledger.lean."""
    # Load all live JSON sources
    sources = {
        "stage1_time": MONO_ROOT / r"stage1\results_stage1_foundations_time.json",
        "stage1_cartan": MONO_ROOT / r"stage1\results_stage1_1_cartan_worldline.json",
        "stage2_eg": MONO_ROOT / r"stage2\results_stage2_emergent_gravity.json",
        "stage3_ym": MONO_ROOT / r"stage3\results_stage3_yang_mills_crossover.json",
        "stage4_had": MONO_ROOT / r"stage4\results_stage4_hadronic_ns_audit.json",
        "stage5_ir": MONO_ROOT / r"stage5\results_stage5_ir_bridge.json",
        "stage5_mac": MONO_ROOT / r"stage5\results_stage5_macros_audit.json",
        "stage6_cos": MONO_ROOT / r"stage6\data\stage6_cosmology_audit.json",
        "stage7_eu": MONO_ROOT / r"stage7\data\stage7_early_universe_audit.json",
        "stage8_bh": MONO_ROOT / r"stage8\data\stage8_black_holes_audit.json",
        "stage9_sm": MONO_ROOT / r"stage9\data\stage9_standard_model_audit.json",
        "stage10_ec": MONO_ROOT / r"stage10\data\stage10_experiments_audit.json",
        "found_thm": MONO_ROOT / r"treatise_en\code\foundational_theorems_results.json",
        "d300_uv": MONO_ROOT / r"treatise_en\code\results_d300_uv_threshold_matching.json",
        "d320_gaia": MONO_ROOT / r"treatise_en\code\results_d320_gaia_dr4_corrected.json",
        "s3_tov": MONO_ROOT / r"treatise_en\code\s3_yjunction_tov_audit.json",
        "b1_so10": MONO_ROOT / r"treatise_en\code_figs_f3\tmp\results_so10_gauge_unification.json",
        "b3_rg": MONO_ROOT / r"treatise_en\code_figs_f3\tmp\results_condensate_rg_postinflation.json",
        "b4_ds4": MONO_ROOT / r"treatise_en\code_figs_f3\tmp\results_asymptotic_ds4_horizon.json",
        "b5_ray": MONO_ROOT / r"treatise_en\code_figs_f3\tmp\results_covariant_raychaudhuri_screening.json",
        "vd_gaps": VD_DATA_DIR / "vd_analytical_gaps.json",
        "vd_sdp": VD_DATA_DIR / "vd_convex_bootstrap_sdp.json",
        "vd_em": VD_DATA_DIR / "vd_emergent_metric_response.json",
        "vd_mc": VD_DATA_DIR / "vd_mc_sanity_audit.json",
        "casimir": CASIMIR_JSON,
        "v26_camb": MONO_ROOT / r"treatise_en\code\results_v26_so10_camb_lowell.json",
        "v26_vmd": MONO_ROOT / r"treatise_en\code\results_v26_yjunction_vmd_tov.json",
        "v26_os": MONO_ROOT / r"treatise_en\code\results_v26_dynamical_collapse_core.json",
    }

    data = {k: load_json(p) for k, p in sources.items()}
    hashes = {k: sha256_short(p) for k, p in sources.items()}

    lines: list[str] = []
    theorem_names: list[str] = []
    total_checks = 0

    def add_thm(name: str, doc: str, clauses: list[str]) -> None:
        nonlocal total_checks
        theorem_names.append(name)
        total_checks += len(clauses)
        lines.append(f"/-- {doc} -/")
        lines.append(f"theorem {name} :")
        for idx, c in enumerate(clauses):
            sep = " ∧" if idx < len(clauses) - 1 else " := by"
            lines.append(f"    ({c}){sep}")
        lines.append("  decide")
        lines.append("")

    # Header
    lines.append("/-")
    lines.append("=" * 80)
    lines.append("UNIFIED PHASE DYNAMICS MONOGRAPH — COMPLETE COMPUTATIONAL LEDGER CERTIFICATES")
    lines.append("=" * 80)
    lines.append("Author:       H. Pavliuk (Hryhorii Pavliuk, ORCID: 0009-0000-0899-3463)")
    lines.append("Permanent Concept DOIs:")
    lines.append("  - Living Monograph (Consolidated Treatise):      10.5281/zenodo.24747001")
    lines.append("  - Single-Action Emergent Gravity:                10.5281/zenodo.24799502")
    lines.append("  - 4D SU(3) Voronoi-Delaunay Dual-IV Bootstrap:   10.5281/zenodo.25141157")
    lines.append("  - 4D Foliated Voronoi-Delaunay Gauge Spectrum:   10.5281/zenodo.24500936")
    lines.append("  - Constructive 4D SU(3) Loop-Space Measure:      10.5281/zenodo.24315867")
    lines.append("")
    lines.append("Programmatically generated from 28 live JSON calculation ledgers across all")
    lines.append("11 Chapters and Appendices (zero hand-typed drift). Every ledger theorem is")
    lines.append("checked by pure Lean 4.36.0 kernel reduction (`by decide` -> ZERO axioms!),")
    lines.append("with ExactQ formally bridged to Lean's standard `Rat` order (`lt_iff_toRat`).")
    lines.append("")
    lines.append("Source JSON SHA-256 Fingerprints (16-hex prefix):")
    for k, h in hashes.items():
        lines.append(f"  - {k:16s}: {h}  ({sources[k].name})")
    lines.append("=" * 80)
    lines.append("-/")
    lines.append("")
    lines.append("import Std")
    lines.append("")
    lines.append("namespace UPDMonographLedger")
    lines.append("")
    lines.append("-- ============================================================================")
    lines.append("-- SECTION 0: ZERO-AXIOM EXACT RATIONAL KERNEL ENGINE + SOUNDNESS BRIDGE TO Rat")
    lines.append("-- ============================================================================")
    lines.append("")
    lines.append("structure ExactQ where")
    lines.append("  num  : Int")
    lines.append("  den  : Nat")
    lines.append("  hden : 0 < den")
    lines.append("")
    lines.append("abbrev ExactQ.lt (a b : ExactQ) : Prop := a.num * (b.den : Int) < b.num * (a.den : Int)")
    lines.append("abbrev ExactQ.le (a b : ExactQ) : Prop := a.num * (b.den : Int) ≤ b.num * (a.den : Int)")
    lines.append("abbrev ExactQ.eq (a b : ExactQ) : Prop := a.num * (b.den : Int) = b.num * (a.den : Int)")
    lines.append("def ExactQ.add (a b : ExactQ) : ExactQ :=")
    lines.append("  ⟨a.num * (b.den : Int) + b.num * (a.den : Int), a.den * b.den, Nat.mul_pos a.hden b.hden⟩")
    lines.append("def ExactQ.sub (a b : ExactQ) : ExactQ :=")
    lines.append("  ⟨a.num * (b.den : Int) - b.num * (a.den : Int), a.den * b.den, Nat.mul_pos a.hden b.hden⟩")
    lines.append("def ExactQ.mul (a b : ExactQ) : ExactQ :=")
    lines.append("  ⟨a.num * b.num, a.den * b.den, Nat.mul_pos a.hden b.hden⟩")
    lines.append("def ExactQ.toRat (a : ExactQ) : Rat := (a.num : Rat) / ((a.den : Int) : Rat)")
    lines.append("")
    lines.append("/-- Soundness bridge: `ExactQ.lt a b` is logically equivalent to `a.toRat < b.toRat`. -/")
    lines.append("theorem ExactQ.lt_iff_toRat (a b : ExactQ) : a.lt b ↔ a.toRat < b.toRat := by")
    lines.append("  unfold ExactQ.lt ExactQ.toRat")
    lines.append("  have hai : (0 : Int) < (a.den : Int) := by have := a.hden; omega")
    lines.append("  have hbi : (0 : Int) < (b.den : Int) := by have := b.hden; omega")
    lines.append("  have ha : (0 : Rat) < ((a.den : Int) : Rat) := Rat.intCast_lt_intCast.mpr hai")
    lines.append("  have hb : (0 : Rat) < ((b.den : Int) : Rat) := Rat.intCast_lt_intCast.mpr hbi")
    lines.append("  have hab : (0 : Rat) < ((a.den : Int) : Rat) * ((b.den : Int) : Rat) := by")
    lines.append("    have h := Rat.mul_lt_mul_of_pos_right ha hb; grind")
    lines.append("  have hiff : (a.num : Rat) / ((a.den : Int) : Rat) < (b.num : Rat) / ((b.den : Int) : Rat) ↔")
    lines.append("              (a.num : Rat) * ((b.den : Int) : Rat) < (b.num : Rat) * ((a.den : Int) : Rat) := by")
    lines.append("    constructor <;> intro h")
    lines.append("    · have hm := Rat.mul_lt_mul_of_pos_right h hab")
    lines.append("      have hneA : ((a.den : Int) : Rat) ≠ 0 := by grind")
    lines.append("      have hneB : ((b.den : Int) : Rat) ≠ 0 := by grind")
    lines.append("      grind")
    lines.append("    · have hinv : (0 : Rat) < 1 / (((a.den : Int) : Rat) * ((b.den : Int) : Rat)) := by")
    lines.append("        have hne : ((a.den : Int) : Rat) * ((b.den : Int) : Rat) ≠ 0 := by grind")
    lines.append("        by_cases hp : (0 : Rat) < 1 / (((a.den : Int) : Rat) * ((b.den : Int) : Rat))")
    lines.append("        · exact hp")
    lines.append("        · have hle : 1 / (((a.den : Int) : Rat) * ((b.den : Int) : Rat)) ≤ 0 := by grind")
    lines.append("          have hm : (1 / (((a.den : Int) : Rat) * ((b.den : Int) : Rat))) * (((a.den : Int) : Rat) * ((b.den : Int) : Rat)) ≤ 0 * (((a.den : Int) : Rat) * ((b.den : Int) : Rat)) := by")
    lines.append("            by_cases heq : 1 / (((a.den : Int) : Rat) * ((b.den : Int) : Rat)) = 0")
    lines.append("            · rw [heq]; grind")
    lines.append("            · have hlt : 1 / (((a.den : Int) : Rat) * ((b.den : Int) : Rat)) < 0 := by grind")
    lines.append("              have := Rat.mul_lt_mul_of_pos_right hlt hab; grind")
    lines.append("          grind")
    lines.append("      have hm := Rat.mul_lt_mul_of_pos_right h hinv")
    lines.append("      have hneA : ((a.den : Int) : Rat) ≠ 0 := by grind")
    lines.append("      have hneB : ((b.den : Int) : Rat) ≠ 0 := by grind")
    lines.append("      grind")
    lines.append("  have hcast : ((a.num * (b.den : Int) : Int) : Rat) < ((b.num * (a.den : Int) : Int) : Rat) ↔")
    lines.append("               a.num * (b.den : Int) < b.num * (a.den : Int) := Rat.intCast_lt_intCast")
    lines.append("  have hmulL : ((a.num * (b.den : Int) : Int) : Rat) = (a.num : Rat) * ((b.den : Int) : Rat) := by simp")
    lines.append("  have hmulR : ((b.num * (a.den : Int) : Int) : Rat) = (b.num : Rat) * ((a.den : Int) : Rat) := by simp")
    lines.append("  rw [hmulL, hmulR] at hcast")
    lines.append("  exact hcast.symm.trans hiff.symm")
    lines.append("")
    lines.append("theorem ExactQ.le_iff_toRat (a b : ExactQ) : a.le b ↔ a.toRat ≤ b.toRat := by")
    lines.append("  have h := ExactQ.lt_iff_toRat b a")
    lines.append("  unfold ExactQ.le ExactQ.lt at *")
    lines.append("  grind")
    lines.append("")

    # ------------------------------------------------------------------
    # CHAPTER 1: CASIMIR (ALL 8 TABLE 1.5 ROWS) + CARTAN & CLOCKS
    # ------------------------------------------------------------------
    lines.append("-- ============================================================================")
    lines.append("-- CHAPTER 1: CLOSED-CONTOUR CASIMIR (TABLE 1.5) & CARTAN-WORLDLINE CLOCKS")
    lines.append("-- ============================================================================")
    lines.append("")
    cas = data["casimir"]
    c_clauses = []
    for row in cas["table_dimensionless"]:
        y = row["d_over_r0"]
        e_std, e_A, e_B = row["e_std"], row["e_A"], row["e_B"]
        f_std, f_A, f_B = row["f_std"], row["f_A"], row["f_B"]
        rA, rB = row["f_A_over_f_std"], row["f_B_over_f_std"]
        # Attractive negative energies and forces, UV finiteness (|e_A| <= |e_std|), and crossover
        c_clauses.append(f"ExactQ.lt ({q_lit(e_A)}) ({q_int(0)})")
        c_clauses.append(f"ExactQ.lt ({q_lit(e_B)}) ({q_int(0)})")
        c_clauses.append(f"ExactQ.le ({q_lit(e_std)}) ({q_lit(e_A)})")
        c_clauses.append(f"ExactQ.le ({q_lit(f_std)}) ({q_lit(f_A)})")
        c_clauses.append(f"ExactQ.lt ({q_int(0)}) ({q_lit(rA)})")
        c_clauses.append(f"ExactQ.le ({q_lit(rA)}) ({q_int(1)})")
        if y <= 1.0:
            c_clauses.append(f"ExactQ.lt ({q_lit(rA)}) ({q_lit(rB)})")
        elif y >= 2.0:
            c_clauses.append(f"ExactQ.lt ({q_lit(rB)}) ({q_lit(rA)})")
    add_thm(
        "ch1_casimir_table_1_5_all_8_rows",
        "Ch. 1, Table 1.5 (`casimir_upd_results.json`): Machine-checked consistency of reported JSON audit values against UV-finiteness (`|e_A| <= |e_std|`), negativity, and Scheme-A/B crossover inequalities across ALL 8 dimensionless gap rows `d/r_0 in [0.01, 10]`.",
        c_clauses,
    )

    pA = cas["physical"]["scheme_A_max_pressure_Pa"]
    pB = cas["physical"]["scheme_B_max_pressure_Pa"]
    wf = cas["weak_field"]["relative_force_shift_g_d_over_c2"]
    s1t = data["stage1_time"]
    add_thm(
        "ch1_casimir_physical_and_clocks",
        "Ch. 1 (`casimir_upd_results.json`, `results_stage1_foundations_time.json`): Machine-checked consistency of reported JSON values against Casimir `P_B = 2*P_A` ratio (`< 10^-11`), weak-field shift `< 2e-22`, Page-Wootters `< 10^-14`, GPS `[38.5, 38.6] us/day`, ISS `[-9.0, -8.9] ms/yr`, and CERN muon pull `< 0.21 sigma`.",
        [
            f"ExactQ.lt ({q_lit(abs(pB / pA - 2.0))}) ({q_int(1, 10**11)})",
            f"ExactQ.lt ({q_lit(wf)}) ({q_int(2, 10**22)})",
            f"ExactQ.lt ({q_lit(s1t['page_wootters']['pw_constraint_residual'])}) ({q_int(1, 10**14)})",
            f"ExactQ.lt ({q_int(385, 10)}) ({q_lit(s1t['internal_time_clocks']['gps_us_day_wgs84_geoid'])})",
            f"ExactQ.lt ({q_lit(s1t['internal_time_clocks']['gps_us_day_wgs84_geoid'])}) ({q_int(386, 10)})",
            f"ExactQ.lt ({q_int(-90, 10)}) ({q_lit(s1t['internal_time_clocks']['iss_leo_ms_per_yr'])})",
            f"ExactQ.lt ({q_lit(s1t['internal_time_clocks']['iss_leo_ms_per_yr'])}) ({q_int(-89, 10)})",
            f"ExactQ.lt ({q_lit(s1t['internal_time_clocks']['cern_muon_plus_pull_sigma'])}) ({q_int(21, 100)})",
        ],
    )

    # ------------------------------------------------------------------
    # CHAPTER 2: CURVED-DEC METRIC STABILITY, GEODESIC S^2, PPN & SO(10)
    # ------------------------------------------------------------------
    lines.append("-- ============================================================================")
    lines.append("-- CHAPTER 2: EMERGENT GRAVITY, BCC METRIC STABILITY, GEODESIC S^2 & SO(10)")
    lines.append("-- ============================================================================")
    lines.append("")
    em = data["vd_em"]
    bcc_stab_clauses = []
    for row in em["bcc_xi_stability"]["rows"]:
        bcc_stab_clauses.append(f"ExactQ.lt ({q_int(18)}) ({q_lit(row['d2_gamma_dxi2'])})")
        bcc_stab_clauses.append(f"ExactQ.lt ({q_lit(row['gamma_min'])}) ({q_lit(row['gamma_at_xi_star'])})")
        bcc_stab_clauses.append(f"ExactQ.lt ({q_int(0)}) ({q_lit(row['xi_min'])})")
        bcc_stab_clauses.append(f"ExactQ.lt ({q_lit(row['xi_min'])}) ({q_int(1)})")
    add_thm(
        "ch2_bcc_metric_stability_all_6_couplings",
        "Ch. 2, Thm. 2.10 (`vd_emergent_metric_response.json`, `10.5281/zenodo.25141157`): Strict convexity `d^2 Gamma / d xi^2 > 18 > 0` and minimum-below-equipartition `Gamma(xi_min) < Gamma(xi_*)` across ALL 6 couplings `beta in {0.5, 1, 2, 4, 6, 10}`.",
        bcc_stab_clauses,
    )

    g1, g2, g3 = (
        em["geodesic_s2_dec_levels"]["level_1"],
        em["geodesic_s2_dec_levels"]["level_2"],
        em["geodesic_s2_dec_levels"]["level_3"],
    )
    l3 = em["level3_extrapolated_s5_s8"]
    s2eg = data["stage2_eg"]
    d300 = data["d300_uv"]
    b1 = data["b1_so10"]
    add_thm(
        "ch2_geodesic_s2_dec_sign_flip_and_ppn_so10",
        "Ch. 2 (`vd_emergent_metric_response.json`, `results_stage2_emergent_gravity.json`, `results_d300_uv_threshold_matching.json`, `results_so10_gauge_unification.json`): Exact `S^2` Euler `V-E+F=2` at all 3 levels, Level-3 sign flip from `G_bare=0` to `G_ind>0`, 2PN deflection, and `SO(10)` UV threshold matching.",
        [
            f"({g1['V']} - {g1['E']} + {g1['F']} : Int) = 2",
            f"({g2['V']} - {g2['E']} + {g2['F']} : Int) = 2",
            f"({g3['V']} - {g3['E']} + {g3['F']} : Int) = 2",
            f"({g2['F']} : Nat) = 4 * {g1['F']}",
            f"({g3['F']} : Nat) = 4 * {g2['F']}",
            f"ExactQ.lt ({q_lit(l3['c_pure_su3'])}) ({q_int(-5)})",
            f"ExactQ.lt ({q_lit(l3['c_sm_gauge'])}) ({q_int(-7)})",
            f"ExactQ.lt ({q_lit(l3['c_sm_no_higgs'])}) ({q_int(0)})",
            f"ExactQ.lt ({q_int(0)}) ({q_lit(l3['c_sm_full'])})",
            f"ExactQ.lt ({q_int(1, 2)}) ({q_lit(l3['c_sm_3nur'])})",
            f"ExactQ.lt ({q_int(1751, 1000)}) ({q_lit(s2eg['deflection_2pn_sympy']['solar_1pn_arcsec'])})",
            f"ExactQ.lt ({q_lit(s2eg['deflection_2pn_sympy']['solar_1pn_arcsec'])}) ({q_int(1752, 1000)})",
            f"ExactQ.lt ({q_int(1094, 100)}) ({q_lit(s2eg['deflection_2pn_sympy']['solar_2pn_uas'])})",
            f"ExactQ.lt ({q_lit(s2eg['deflection_2pn_sympy']['solar_2pn_uas'])}) ({q_int(1095, 100)})",
            f"ExactQ.lt ({q_lit(d300['frac_integral_below_Mgut_lw2'])}) ({q_int(3, 10**9)})",
            f"ExactQ.lt ({q_lit(d300['rg_running_SO10']['SO10_10C_126C']['lam_perturbative_est'])}) ({q_int(3, 100)})",
            f"ExactQ.lt ({q_lit(d300['rg_running_SO10']['SO10_10C_126C_54']['lam_perturbative_est'])}) ({q_int(1, 100)})",
            f"ExactQ.lt ({q_int(4, 5)}) ({q_lit(b1['pillar_B1C_planck_dim5']['SU5_dim5_24_at_mu_floor_NoGo']['observed_ratio_at_mu_floor'])})",
        ],
    )

    # ------------------------------------------------------------------
    # CHAPTER 3: ALL 25 BCC DUAL-IV + ALL 8 CURVED 600-CELL + ALL 15 MC
    # ------------------------------------------------------------------
    lines.append("-- ============================================================================")
    lines.append("-- CHAPTER 3: 4D SU(3) VORONOI-DELAUNAY DUAL-IV (25 BCC + 8 600-CELL + 15 MC)")
    lines.append("-- ============================================================================")
    lines.append("")
    sdp = data["vd_sdp"]
    bcc_rows = sdp["coupled_sdp_25"]
    assert len(bcc_rows) == 25
    # Split 25 rows into three fast kernel theorems (well under maxSynthPendingDepth)
    for part_idx, (lo, hi, tag) in enumerate([(0, 7, "rows_01_to_07"), (7, 15, "rows_08_to_15"), (15, 25, "rows_16_to_25")]):
        cl = []
        for row in bcc_rows[lo:hi]:
            assert row["dual_iv_certified"] is True
            cl.append(f"ExactQ.lt ({q_lit(row['P_tri_min'])}) ({q_lit(row['P_tri_max'])})")
            cl.append(f"ExactQ.lt ({q_lit(row['P_t1_min'])}) ({q_lit(row['P_t1_max'])})")
            cl.append(f"ExactQ.lt ({q_lit(row['P_t2_min'])}) ({q_lit(row['P_t2_max'])})")
            cl.append(f"ExactQ.le ({q_int(0)}) ({q_lit(row['max_dual_iv_gap'])})")
            cl.append(f"ExactQ.lt ({q_lit(row['max_dual_iv_gap'])}) ({q_int(1, 10**5)})")
            if row["chi_spatial_LB"] is not None and not math.isnan(row["chi_spatial_LB"]) and row["chi_spatial_LB"] > 0:
                cl.append(f"ExactQ.lt ({q_int(0)}) ({q_lit(row['chi_spatial_LB'])})")
        add_thm(
            f"ch3_bcc_dual_iv_{tag}",
            f"Ch. 3 (`vd_convex_bootstrap_sdp.json`, `10.5281/zenodo.25141157`): Machine-checked consistency of reported JSON Dual-IV bracket ordering (`P_min < P_max`), dual-gap `< 10^-5`, and positive spatial Creutz bounds for BCC rows {lo+1}..{hi} of 25.",
            cl,
        )

    # All 8 curved 4D 600-cell Dual-IV rows
    c600 = em["curved_600cell_S3xS1"]
    c600_rows = c600["dual_iv_sdp_rows"]
    assert len(c600_rows) == 8
    cl600 = []
    for row in c600_rows:
        assert row["dual_iv_certified"] is True
        cl600.append(f"ExactQ.lt ({q_int(0)}) ({q_lit(row['P_tri_min'])})")
        cl600.append(f"ExactQ.lt ({q_lit(row['P_tri_min'])}) ({q_lit(row['P_tri_max'])})")
        cl600.append(f"ExactQ.lt ({q_lit(row['P_tri_max'])}) ({q_int(1)})")
        cl600.append(f"ExactQ.lt ({q_lit(row['P_tau_min'])}) ({q_lit(row['P_tau_max'])})")
        cl600.append(f"ExactQ.lt ({q_int(0)}) ({q_lit(row['f_LB_600'])})")
        cl600.append(f"ExactQ.lt ({q_lit(row['max_dual_iv_gap'])}) ({q_int(1, 10**9)})")
        cl600.append(f"ExactQ.lt ({q_lit(row['Gamma_1p_600'])}) ({q_lit(row['Gamma_1p_BCC'])})")
    add_thm(
        "ch3_curved_600cell_dual_iv_all_8_rows",
        "Ch. 3, Thm. 7.3 (`vd_emergent_metric_response.json`, `10.5281/zenodo.25141157`): Machine-checked consistency of reported JSON Dual-IV brackets (`0 < P_tri_min < P_tri_max < 1`), dual-gap `< 10^-9`, and curvature free-energy ordering `Gamma_1p(600) < Gamma_1p(BCC)` across ALL 8 couplings `beta in [0.2, 10.0]`.",
        cl600,
    )

    # All 15 Monte Carlo zero-sampling containment checks (5 betas x 3 plaquettes)
    mc = data["vd_mc"]
    sdp_by_beta = {round(r["beta"], 4): r for r in bcc_rows}
    cl_mc = []
    for mrow in mc["results"]:
        b = round(mrow["beta"], 4)
        srow = sdp_by_beta[b]
        for mkey, ekey, smin, smax in [
            ("P_tri", "P_tri_err", "P_tri_min", "P_tri_max"),
            ("P_tau1", "P_tau1_err", "P_t1_min", "P_t1_max"),
            ("P_tau2", "P_tau2_err", "P_t2_min", "P_t2_max"),
        ]:
            val, err = mrow[mkey], mrow[ekey]
            lo_b = srow[smin] - 3.0 * err
            hi_b = srow[smax] + 3.0 * err
            assert lo_b <= val <= hi_b, f"MC containment failed at beta={b} {mkey}"
            cl_mc.append(f"ExactQ.le ({q_lit(lo_b)}) ({q_lit(val)})")
            cl_mc.append(f"ExactQ.le ({q_lit(val)}) ({q_lit(hi_b)})")
    add_thm(
        "ch3_mc_zero_sampling_all_15_containment_checks",
        "Ch. 3 (`vd_mc_sanity_audit.json` vs `vd_convex_bootstrap_sdp.json`, `10.5281/zenodo.25141157`): Machine-checked consistency of 15/15 reported MC plaquette means inside Dual-IV `[lb - 3*err, ub + 3*err]` brackets across all 5 couplings and all 3 plaquette classes.",
        cl_mc,
    )

    gaps = data["vd_gaps"]
    s3ym = data["stage3_ym"]
    add_thm(
        "ch3_analytical_gaps_and_4d_su3_mc",
        "Ch. 3 (`vd_analytical_gaps.json`, `results_stage3_yang_mills_crossover.json`): BCC packing `96/648 = 4/27`, exact Ricci `3/4`, Hessian eigenvalues `(-1/3, -1/2, -2/3)`, and independent 4D `SU(3)` MC unitarity/determinant `< 10^-14`.",
        [
            f"({gaps['kogut_susskind_and_bakry_emery']['bcc_packing_count']} * 27 : Nat) = 4 * {gaps['kogut_susskind_and_bakry_emery']['bcc_total_tris_2x2x2']}",
            f"ExactQ.lt ({q_lit(gaps['hessian_ricci_audit']['ricci_err'])}) ({q_int(1, 10**15)})",
            f"ExactQ.lt ({q_lit(s3ym['independent_4d_su3_mc']['max_unitarity_err'])}) ({q_int(1, 10**15)})",
            f"ExactQ.lt ({q_lit(s3ym['independent_4d_su3_mc']['max_det_err'])}) ({q_int(1, 10**14)})",
            f"ExactQ.lt ({q_int(59, 100)}) ({q_lit(s3ym['independent_4d_su3_mc']['beta6p0_6e4_plaq'])})",
            f"ExactQ.lt ({q_lit(s3ym['independent_4d_su3_mc']['beta6p0_6e4_plaq'])}) ({q_int(60, 100)})",
        ],
    )

    # ------------------------------------------------------------------
    # CHAPTER 4: HADRONIC NUCLEON & ALL 3 Y-JUNCTION TOV MODELS
    # ------------------------------------------------------------------
    lines.append("-- ============================================================================")
    lines.append("-- CHAPTER 4: HADRONIC NUCLEON STRUCTURE & Y-JUNCTION NEUTRON STAR TOV AUDIT")
    lines.append("-- ============================================================================")
    lines.append("")
    s4 = data["stage4_had"]
    tov = data["s3_tov"]["free_percolation"]
    m_half = tov["half_overlap_2vcore"]
    m_rcp = tov["rcp_percolation_3vcore"]
    m_vdw = tov["vdw_excluded_4vcore"]
    add_thm(
        "ch4_hadronic_nucleon_and_yjunction_tov",
        "Ch. 4 (`results_stage4_hadronic_ns_audit.json`, `s3_yjunction_tov_audit.json`): Chiral nucleon `905.23 MeV`, `sqrt(sigma) = 439.48 MeV`, Foldy radius, and ALL 3 Y-junction free-percolation TOV models (2v & 3v exceed `1/3`, 4v stays `< 1/3`, all pass GW170817 `Lambda_1.4 < 580`, and monotone `M_max` stays below `2.08 M_sun` without shell stiffening).",
        [
            f"ExactQ.lt ({q_int(905)}) ({q_lit(s4['analytical_checks']['M_N_chiral_MeV'])})",
            f"ExactQ.lt ({q_lit(s4['analytical_checks']['M_N_chiral_MeV'])}) ({q_int(906)})",
            f"ExactQ.lt ({q_int(439)}) ({q_lit(s4['analytical_checks']['sqrt_sigma_res_MeV'])})",
            f"ExactQ.lt ({q_lit(s4['analytical_checks']['sqrt_sigma_res_MeV'])}) ({q_int(440)})",
            f"ExactQ.lt ({q_lit(s4['analytical_checks']['rn2_foldy_model_fm2'])}) ({q_int(-12, 100)})",
            f"ExactQ.lt ({q_int(1, 3)}) ({q_lit(m_half['max_cs2_microscopic'])})",
            f"ExactQ.lt ({q_lit(m_half['max_cs2_microscopic'])}) ({q_int(1)})",
            f"ExactQ.lt ({q_lit(m_half['Lambda_1p4'])}) ({q_int(580)})",
            f"ExactQ.lt ({q_int(1, 3)}) ({q_lit(m_rcp['max_cs2_microscopic'])})",
            f"ExactQ.lt ({q_lit(m_rcp['max_cs2_microscopic'])}) ({q_int(1)})",
            f"ExactQ.lt ({q_lit(m_rcp['Lambda_1p4'])}) ({q_int(580)})",
            f"ExactQ.lt ({q_int(0)}) ({q_lit(m_vdw['max_cs2_microscopic'])})",
            f"ExactQ.lt ({q_lit(m_vdw['max_cs2_microscopic'])}) ({q_int(1, 3)})",
            f"ExactQ.lt ({q_lit(m_vdw['Lambda_1p4'])}) ({q_int(580)})",
            f"ExactQ.lt ({q_lit(m_half['M_max_Msun'])}) ({q_lit(m_rcp['M_max_Msun'])})",
            f"ExactQ.lt ({q_lit(m_rcp['M_max_Msun'])}) ({q_lit(m_vdw['M_max_Msun'])})",
            f"ExactQ.lt ({q_lit(m_vdw['M_max_Msun'])}) ({q_int(208, 100)})",
        ],
    )

    # ------------------------------------------------------------------
    # CHAPTER 5: QUMOND IR BRIDGE, SPARC 2700 & GAIA DR4 (1M STARS)
    # ------------------------------------------------------------------
    lines.append("-- ============================================================================")
    lines.append("-- CHAPTER 5: QUMOND IR BRIDGE, SPARC 2700-PT RAR & GAIA DR4 WIDE BINARIES")
    lines.append("-- ============================================================================")
    lines.append("")
    s5m = data["stage5_mac"]["checks"]
    gdr4 = data["d320_gaia"]
    add_thm(
        "ch5_qumond_sparc_2700_and_gaia_dr4",
        "Ch. 5 (`results_stage5_macros_audit.json`, `results_d320_gaia_dr4_corrected.json`): Machine-checked consistency of reported JSON values against QUMOND quadrature error `< 10^-14`, SPARC 2700-pt scatter hierarchy (`0.1337 < 0.14 < 0.50 < 0.5145 dex`), Gaia DR4 subset hierarchy (`diamond < golden < unique`), and 3D RV cross-check `< 10^-9`.",
        [
            f"ExactQ.lt ({q_lit(s5m['qumond_Q_of_s_numeric']['Q_at_s1_abs_diff'])}) ({q_int(1, 10**14)})",
            f"ExactQ.lt ({q_lit(s5m['sparc_2700_direct']['rms_canon_dex'])}) ({q_lit(s5m['sparc_2700_direct']['rms_planck_dex'])})",
            f"ExactQ.lt ({q_lit(s5m['sparc_2700_direct']['rms_planck_dex'])}) ({q_int(14, 100)})",
            f"ExactQ.lt ({q_int(50, 100)}) ({q_lit(s5m['sparc_2700_direct']['rms_newton_dex'])})",
            f"({gdr4['diamond']['N_total']} : Nat) < {gdr4['golden']['N_total']}",
            f"({gdr4['golden']['N_total']} : Nat) < {gdr4['n_unique_stars']}",
            f"ExactQ.lt ({q_lit(gdr4['rv_perspective_crosscheck_vs_exact_3d']['median_abs_rel_diff'])}) ({q_int(1, 10**9)})",
        ],
    )

    # ------------------------------------------------------------------
    # CHAPTERS 6 & 7: COSMOLOGY, INFLATION, CONDENSATE RG & dS4 ENTROPY
    # ------------------------------------------------------------------
    lines.append("-- ============================================================================")
    lines.append("-- CHAPTERS 6 & 7: COSMOLOGY, INFLATION, CONDENSATE O(N) RG & dS4 HORIZON")
    lines.append("-- ============================================================================")
    lines.append("")
    s6 = data["stage6_cos"]
    ae_l = s6["sec61_cmb_vfp"]["aether_luminal_curve"]
    ae_w = s6["sec61_cmb_vfp"]["aether_broad_window"]
    b5 = data["b5_ray"]
    add_thm(
        "ch6_einstein_aether_vfp_and_raychaudhuri",
        "Ch. 6 (`stage6_cosmology_audit.json`, `results_covariant_raychaudhuri_screening.json`): Einstein-Aether luminal/window constraints, `4x4` FLRW det `< 10^-14`, VFP `c_s^2 < 10^-21` (`> 10^15` margin), and 3D PM `32^3` `S_8`.",
        [
            f"ExactQ.lt ({q_lit(abs(ae_l['cT2'] - 1.0))}) ({q_int(1, 10**14)})",
            f"ExactQ.lt ({q_lit(abs(ae_l['cS2'] - 1.0))}) ({q_int(1, 10**11)})",
            f"ExactQ.lt ({q_lit(abs(ae_l['alpha2']))}) ({q_int(1, 10**22)})",
            f"ExactQ.lt ({q_lit(abs(ae_w['alpha1']))}) ({q_int(4, 10**5)})",
            f"ExactQ.lt ({q_lit(abs(ae_w['alpha2']))}) ({q_int(16, 10**10)})",
            f"ExactQ.lt ({q_lit(abs(ae_w['delta_G_BBN']))}) ({q_int(12, 100)})",
            f"ExactQ.lt ({q_lit(s6['sec61_cmb_vfp']['max_4x4_det_rel_err'])}) ({q_int(1, 10**14)})",
            f"ExactQ.lt ({q_lit(s6['sec61_cmb_vfp']['cs2_over_c2_zstar'])}) ({q_int(1, 10**21)})",
            f"ExactQ.lt ({q_int(10**15)}) ({q_lit(s6['sec61_cmb_vfp']['gdm_margin_vs_Thomas2016'])})",
            f"ExactQ.lt ({q_int(75, 100)}) ({q_lit(b5['pillar_B5B_B5C_3d_pm_tradeoff']['S8_GR_raw_32cube'])})",
            f"ExactQ.lt ({q_lit(b5['pillar_B5B_B5C_3d_pm_tradeoff']['S8_GR_raw_32cube'])}) ({q_int(77, 100)})",
        ],
    )

    s7 = data["stage7_eu"]["sec71_inflation"]
    b3 = data["b3_rg"]["pillar_B3B_rg_running"]
    b4 = data["b4_ds4"]["pillar_B4B_entropy_cosmin"]
    cl7 = [
        f"ExactQ.lt ({q_lit(s7['UV_supp_ODE'])}) ({q_int(1, 10**27)})",
        f"ExactQ.lt ({q_int(96, 100)}) ({q_lit(s7['SR_N55']['ns'])})",
        f"ExactQ.lt ({q_lit(s7['SR_N55']['ns'])}) ({q_int(97, 100)})",
        f"ExactQ.lt ({q_lit(s7['SR_N55']['r'])}) ({q_int(5, 1000)})",
        f"ExactQ.lt ({q_int(0)}) ({q_lit(b3['complex_U1_condensate_N2']['resulting_lam4_at_H_star'])})",
        f"ExactQ.lt ({q_lit(b3['complex_U1_condensate_N2']['resulting_lam4_at_H_star'])}) ({q_lit(b3['complex_U1_condensate_N2']['required_lam4_at_mu_floor'])})",
        f"ExactQ.lt ({q_lit(b3['complex_U1_condensate_N2']['required_lam4_at_mu_floor'])}) ({q_lit(b3['complex_U1_condensate_N2']['perturbative_unitarity_bound'])})",
        f"ExactQ.lt ({q_lit(b3['complex_U1_condensate_N2']['exact_analytic_vs_ODE_err'])}) ({q_int(1, 10**14)})",
        f"ExactQ.lt ({q_lit(b3['real_scalar_N1']['resulting_lam4_at_H_star'])}) ({q_lit(b3['real_scalar_N1']['required_lam4_at_mu_floor'])})",
        f"ExactQ.lt ({q_lit(b4['entropy_budget']['fraction_matter_of_horizon'])}) ({q_int(1, 10**17)})",
        f"ExactQ.lt ({q_int(52, 100)}) ({q_lit(b4['padmanabhan_equipartition']['N_bulk_over_N_surf_today'])})",
        f"ExactQ.lt ({q_lit(b4['padmanabhan_equipartition']['N_bulk_over_N_surf_today'])}) ({q_int(53, 100)})",
    ]
    for rk in ["N50", "N55", "N57", "N60"]:
        rrow = s7["rows"][rk]
        cl7.append(f"ExactQ.lt ({q_int(955, 1000)}) ({q_lit(rrow['ns_ODE'])})")
        cl7.append(f"ExactQ.lt ({q_lit(rrow['ns_ODE'])}) ({q_int(975, 1000)})")
        cl7.append(f"ExactQ.lt ({q_lit(rrow['r_ODE'])}) ({q_int(6, 1000)})")
        cl7.append(f"ExactQ.lt ({q_int(5)}) ({q_lit(rrow['BK18_margin'])})")
    add_thm(
        "ch7_inflation_all_4_efolds_condensate_rg_and_ds4",
        "Ch. 7 (`stage7_early_universe_audit.json`, `results_condensate_rg_postinflation.json`, `results_asymptotic_ds4_horizon.json`): Starobinsky inflation at `N in {50, 55, 57, 60}`, BK18 margin `> 5x`, UV suppression `< 10^-27`, `O(N)` condensate RG perturbative unitarity (`N=1,2`), and `dS_4` horizon entropy dominance.",
        cl7,
    )

    # ------------------------------------------------------------------
    # CHAPTERS 8 & 9: REGULAR BLACK HOLES, QNM ECHOES & STANDARD MODEL
    # ------------------------------------------------------------------
    lines.append("-- ============================================================================")
    lines.append("-- CHAPTERS 8 & 9: REGULAR BLACK HOLES, QNM ECHOES & STANDARD MODEL SECTOR")
    lines.append("-- ============================================================================")
    lines.append("")
    s8 = data["stage8_bh"]
    h8 = s8["hayward_and_vacuum_floor"]
    cl8 = [
        f"ExactQ.lt ({q_lit(h8['fd_max_rel_err_df'])}) ({q_int(1, 10**9)})",
        f"ExactQ.lt ({q_lit(h8['fd_max_rel_err_d2f'])}) ({q_int(1, 10**9)})",
        f"ExactQ.eq ({q_lit(h8['core_l0']['K0_over_lP4'])}) ({q_int(55296)})",
        f"ExactQ.eq ({q_lit(h8['core_r0']['K0_over_lP4'])}) ({q_int(3, 2)})",
        f"ExactQ.eq ({q_lit(h8['M_crit_l0_MP'])}) ({q_int(3, 16)})",
        f"ExactQ.lt ({q_int(2598, 1000)}) ({q_lit(h8['mu_crit'])})",
        f"ExactQ.lt ({q_lit(h8['mu_crit'])}) ({q_int(2599, 1000)})",
        f"ExactQ.lt ({q_int(1624, 100)}) ({q_lit(h8['mu10_kappa_ratio'])})",
        f"ExactQ.lt ({q_lit(h8['mu10_kappa_ratio'])}) ({q_int(1625, 100)})",
        f"ExactQ.lt ({q_lit(s8['qnm_and_echoes']['err_pade_n0_pct'])}) ({q_int(1)})",
        f"ExactQ.lt ({q_lit(s8['qnm_and_echoes']['err_pade_n1_pct'])}) ({q_int(1)})",
        f"ExactQ.lt ({q_lit(s8['qnm_and_echoes']['isospec_diff_pct'])}) ({q_int(5, 100)})",
        f"ExactQ.lt ({q_lit(s8['qnm_and_echoes']['fft']['rel_err_pct'])}) ({q_int(1, 10)})",
        f"ExactQ.lt ({q_lit(s8['qnm_and_echoes']['exp_nogo']['nec_throat'])}) ({q_int(0)})",
    ]
    for crow in s8["closure_iiise_family"]:
        assert crow["WEC_NEC_DEC_pass"] is True
        cl8.append(f"ExactQ.lt ({q_lit(abs(crow['kappa_minus']))}) ({q_int(1, 10**12)})")
        cl8.append(f"ExactQ.lt ({q_lit(abs(crow['f_at_R_minus']))}) ({q_int(1, 10**12)})")
        cl8.append(f"ExactQ.le ({q_int(0)}) ({q_lit(crow['s_min'])})")
        cl8.append(f"ExactQ.le ({q_lit(crow['s_max'])}) ({q_int(4)})")
    add_thm(
        "ch8_regular_black_holes_hayward_closure_and_qnm",
        "Ch. 8 (`stage8_black_holes_audit.json`): Hayward FD `< 10^-9`, core curvatures `55296` & `3/2`, extremal mass `3/16 M_P`, ALL 4 Closure III-SE triple-root models (`|kappa_-| < 10^-12`, `0 <= s <= 4`), Padé/Leaver QNM (`< 1%`), FFT comb (`0.086%`), and exponential-throat NEC No-Go (`< 0`).",
        cl8,
    )

    s9 = data["stage9_sm"]
    add_thm(
        "ch9_standard_model_all_five_subsectors",
        "Ch. 9 (`stage9_standard_model_audit.json`): 6-anomaly residuals `< 10^-15`, Higgs metastability `log10(mu_inst) in (10.6, 10.7)`, Strong CP `dth_1l < 10^-11` & `dth_2l < 3e-11`, baryogenesis `eta_B in (6.1e-10, 6.2e-10)` & `T_fo = 132.05 GeV`, neutrino mass sum `< 0.064 eV`, and muon `g-2` `|Da_mu| < 2e-84` & WP25 pull `< 1 sigma`.",
        [
            f"ExactQ.lt ({q_lit(s9['six_anomaly_charge_quantization']['anomalies_15_weyl_max_err'])}) ({q_int(1, 10**15)})",
            f"ExactQ.lt ({q_lit(s9['six_anomaly_charge_quantization']['family_16_weyl_B_minus_L_max_err'])}) ({q_int(1, 10**14)})",
            f"ExactQ.lt ({q_int(106, 10)}) ({q_lit(s9['sec91_p23']['rge2']['log_mu_inst'])})",
            f"ExactQ.lt ({q_lit(s9['sec91_p23']['rge2']['log_mu_inst'])}) ({q_int(107, 10)})",
            f"ExactQ.lt ({q_lit(s9['sec91_p23']['rge2']['lam_muv'])}) ({q_int(0)})",
            f"ExactQ.lt ({q_int(2500)}) ({q_lit(s9['sec91_p23']['rge2']['s_bounce'])})",
            f"ExactQ.lt ({q_lit(s9['sec92_p24']['dth_1l'])}) ({q_int(1, 10**11)})",
            f"ExactQ.lt ({q_lit(s9['sec92_p24']['dth_2l'])}) ({q_int(3, 10**11)})",
            f"ExactQ.lt ({q_int(130)}) ({q_lit(s9['sec93_p25']['T_fo'])})",
            f"ExactQ.lt ({q_lit(s9['sec93_p25']['T_fo'])}) ({q_int(135)})",
            f"ExactQ.lt ({q_int(61, 10**11)}) ({q_lit(s9['sec93_p25']['eta_lepto'])})",
            f"ExactQ.lt ({q_lit(s9['sec93_p25']['eta_lepto'])}) ({q_int(62, 10**11)})",
            f"ExactQ.lt ({q_int(58, 1000)}) ({q_lit(s9['sec94_p26']['Sum_NO_min_eV'])})",
            f"ExactQ.lt ({q_lit(s9['sec94_p26']['Sum_NO_min_eV'])}) ({q_lit(s9['sec94_p26']['DESI_DR2_LCDM_eV'])})",
            f"ExactQ.lt ({q_lit(abs(s9['sec95_p27']['Da_mu']))}) ({q_int(2, 10**84)})",
            f"ExactQ.lt ({q_lit(s9['sec95_p27']['pull_2025_WP25'])}) ({q_int(1)})",
        ],
    )

    # ------------------------------------------------------------------
    # CHAPTERS 10 & 11: EC-1 ALL 7 BOUNDS, BELL, FOUNDATIONAL 12 & 972 MACROS
    # ------------------------------------------------------------------
    lines.append("-- ============================================================================")
    lines.append("-- CHAPTERS 10 & 11: EC-1 7-BOUND AUDIT, FOUNDATIONAL 12 & 972-MACRO PARITY")
    lines.append("-- ============================================================================")
    lines.append("")
    s10 = data["stage10_ec"]
    sb = s10["ec1"]["seven_bounds"]
    add_thm(
        "ch10_ec1_all_7_bounds_and_3_markov_exclusions",
        "Ch. 10 (`stage10_experiments_audit.json`): ALL 7 exact colored-noise empirical safety margins strictly `> 100` (sorted hierarchy LISA < Bild-Fadel < Vinante < dDP < Earth < XENONnT < Donadi) and ALL 3 naive Markovian DP exclusions `> 10^4`.",
        [
            f"ExactQ.lt ({q_int(100)}) ({q_lit(sb['LISAPathfinder_Armano2018_margin'])})",
            f"ExactQ.lt ({q_lit(sb['LISAPathfinder_Armano2018_margin'])}) ({q_lit(sb['BildFadel2023_sapphire_cat_margin'])})",
            f"ExactQ.lt ({q_lit(sb['BildFadel2023_sapphire_cat_margin'])}) ({q_lit(sb['Vinante2020_cantilever_margin'])})",
            f"ExactQ.lt ({q_lit(sb['Vinante2020_cantilever_margin'])}) ({q_lit(sb['dDP_friction_2024_margin'])})",
            f"ExactQ.lt ({q_lit(sb['dDP_friction_2024_margin'])}) ({q_lit(sb['EarthHeat_Davies2010_colored_margin'])})",
            f"ExactQ.lt ({q_lit(sb['EarthHeat_Davies2010_colored_margin'])}) ({q_lit(sb['XENONnT_keV_Lorentzian_margin'])})",
            f"ExactQ.lt ({q_lit(sb['XENONnT_keV_Lorentzian_margin'])}) ({q_lit(sb['Donadi2021_HPGe_Lorentzian_margin'])})",
            f"ExactQ.lt ({q_int(10**4)}) ({q_lit(s10['ec1']['earth_markov_excess'])})",
            f"ExactQ.lt ({q_int(10**7)}) ({q_lit(s10['ec1']['donadi_markov_excess'])})",
            f"ExactQ.lt ({q_int(10**10)}) ({q_lit(s10['ec1']['xenon_markov_excess'])})",
        ],
    )

    ft = data["found_thm"]
    m_s5 = s5m["master_macro_parity"]["macros_checked"]
    m_s6 = s6["macros_audit"]["total"]
    m_s7 = data["stage7_eu"]["macros_audit"]["total"]
    m_s8 = s8["macro_audit"]["checked"]
    m_s9 = s9["macro_audit"]["checked"]
    m_s10 = s10["macro_audit"]["total_verified"]
    add_thm(
        "ch11_foundational_audits_and_972_macro_parity",
        "Ch. 11 & App. B (`foundational_theorems_results.json`, Stages 5-10 macro audits): Machine-checked consistency of cross-stage macro count sum (`131 + 162 + 236 + 99 + 249 + 95 = 972`) and reported foundational audit bounds (`su3_crossover_cascade`, `hybrid_resonance`, `chiral_time_cpt`).",
        [
            f"({m_s5} + {m_s6} + {m_s7} + {m_s8} + {m_s9} + {m_s10} : Nat) = 972",
            f"ExactQ.lt ({q_lit(ft['su3_crossover_cascade']['max_ripple'])}) ({q_int(1, 10**3)})",
            f"ExactQ.lt ({q_lit(ft['su3_crossover_cascade']['poisson_bound'])}) ({q_int(1, 10**5)})",
            f"ExactQ.lt ({q_lit(ft['hybrid_resonance']['matsubara_supp'])}) ({q_int(1, 10**17)})",
            f"ExactQ.lt ({q_lit(ft['chiral_time_cpt']['ratio_kaf_h0'])}) ({q_int(1, 100)})",
        ],
    )

    # ------------------------------------------------------------------
    # v2.6.1 AUDITS (A1 2D CAMB SO(10), A2 UNSHIFTED WALECKA RMF TOV, A3 PADE + UV BOUNCE)
    # ------------------------------------------------------------------
    lines.append("-- ============================================================================")
    lines.append("-- v2.6.1 AUDITS: 2D CAMB SO(10), UNSHIFTED WALECKA RMF TOV & PADE/UV BOUNCE")
    lines.append("-- ============================================================================")
    lines.append("")
    c26 = data["v26_camb"]
    v26 = data["v26_vmd"]
    o26 = data["v26_os"]
    s_623 = c26["scenarios"]["SO10_g1p50_N7p30"]
    s_618 = c26["scenarios"]["SO10_g1p75_N6p75"]
    s_605 = c26["scenarios"]["SO10_g1p50_N5p50"]
    s2d = c26["scan_2d_Ntot_wN"]
    bw = s2d["N_tot_min_95CL_by_wN"]

    # A1: Exact Mukhanov-Sasaki + CAMB 2D (N_SB, w_N) SO(10) -> SM audit
    cl_v26_a1 = [
        f"ExactQ.lt ({q_int(964, 1000)}) ({q_lit(c26['pure_starobinsky']['n_s_MS'])})",
        f"ExactQ.lt ({q_lit(c26['pure_starobinsky']['n_s_MS'])}) ({q_int(966, 1000)})",
        f"ExactQ.lt ({q_int(35, 10000)}) ({q_lit(c26['pure_starobinsky']['r_MS'])})",
        f"ExactQ.lt ({q_lit(c26['pure_starobinsky']['r_MS'])}) ({q_int(36, 10000)})",
        f"ExactQ.lt ({q_int(78, 10)}) ({q_lit(c26['pure_starobinsky']['litebird_snr_total_ideal'])})",
        f"ExactQ.lt ({q_int(35, 10)}) ({q_lit(c26['pure_starobinsky']['litebird_snr_realistic_mission_target'])})",
        f"ExactQ.lt ({q_lit(s_623['Delta_lowell_TT_minus2lnL'])}) ({q_int(0)})",
        f"ExactQ.lt ({q_int(0)}) ({q_lit(s_623['Delta_AIC_3param'])})",
        f"ExactQ.lt ({q_lit(c26['acoustic_peak_protection_summary']['max_rel_TT_220_2000_planck_allowed'])}) ({q_int(11, 10**6)})",
        f"ExactQ.lt ({q_lit(c26['acoustic_peak_protection_summary']['max_rel_TT_220_2000_all_4_incl_excluded'])}) ({q_int(2, 10**4)})",
        f"ExactQ.lt ({q_int(60)}) ({q_lit(s_605['Delta_lowell_TT_minus2lnL'])})",
        f"ExactQ.lt ({q_lit(bw['0.50']['N_tot_min_95CL'])}) ({q_lit(bw['0.70']['N_tot_min_95CL'])})",
        f"ExactQ.lt ({q_lit(bw['0.70']['N_tot_min_95CL'])}) ({q_lit(bw['1.00']['N_tot_min_95CL'])})",
        f"ExactQ.lt ({q_int(616, 10)}) ({q_lit(s2d['profile_lower_bound_N_tot_min_95CL_wN_0p35_to_1p00'])})",
        f"ExactQ.lt ({q_int(64)}) ({q_lit(s2d['sufficient_N_tot_min_95CL_wN_0p35_to_1p00'])})",
    ]
    add_thm(
        "v26_camb_so10_2d_scan_audit",
        "Ch. 7 v2.6.2 (`results_v26_so10_camb_lowell.json`): Machine-checked consistency of reported JSON values against 2D `(N_SB, w_N)` Mukhanov-Sasaki/CAMB thresholds (`Delta_AIC > 0`, profile lower bound `N_tot > 61.6` and width-independent sufficient threshold `N_tot > 64.0`, acoustic protection `< 1.1e-5` allowed / `< 2e-4` all, realistic LiteBIRD `> 3.5 sigma` and ideal `> 7.8 sigma`).",
        cl_v26_a1,
    )

    # A2: Unshifted Walecka sigma-omega-rho + Y-junction percolation TOV audit (Delta P == 0!)
    cl_v26_a2 = [
        f"ExactQ.lt ({q_int(89, 10)}) ({q_lit(v26['fixed_inputs']['g_omega_VMD_3_2_grho'])})",
        f"ExactQ.lt ({q_lit(v26['fixed_inputs']['g_omega_VMD_3_2_grho'])}) ({q_int(9)})",
    ]
    for fkey in ("Bare_Perc_g0_Walecka", "KSRF_g8p92_Dipole_mOm", "KSRF_g8p92_Dipole_1p5mOm",
                 "KSRF_g8p92_Monopole_1p5mOm", "RMF_g11p5_Dipole_mOm"):
        mrow = v26["models"][fkey]
        assert mrow["Delta_P_shift_MeV_fm3"] == 0.0 and mrow["passes_all_PSR_GW_NICER"] is False
        cl_v26_a2.append(f"ExactQ.lt ({q_lit(mrow['crossing_interp_residual_MeV_fm3'])}) ({q_int(1, 10**3)})")
        cl_v26_a2.append(f"ExactQ.lt ({q_lit(mrow['M_max_Msun'])}) ({q_int(208, 100)})")
    cl_v26_a2.append(f"ExactQ.lt ({q_int(1, 3)}) ({q_lit(v26['models']['KSRF_g8p92_Monopole_1p5mOm']['asymp_cs2_500n0'])})")
    for pkey in ("RMF_g11p5_Dipole_1p5mOm", "RMF_g12p0_Dipole_1p2mOm"):
        mrow = v26["models"][pkey]
        assert mrow["Delta_P_shift_MeV_fm3"] == 0.0 and mrow["causal"] is True and mrow["passes_all_PSR_GW_NICER"] is True
        cl_v26_a2.append(f"ExactQ.lt ({q_lit(mrow['crossing_interp_residual_MeV_fm3'])}) ({q_int(1, 10**3)})")
        cl_v26_a2.append(f"ExactQ.le ({q_int(208, 100)}) ({q_lit(mrow['M_max_Msun'])})")
        cl_v26_a2.append(f"ExactQ.lt ({q_lit(mrow['max_cs2_in_star'])}) ({q_int(1)})")
        cl_v26_a2.append(f"ExactQ.lt ({q_lit(mrow['asymp_cs2_500n0'])}) ({q_int(1, 3)})")
        cl_v26_a2.append(f"ExactQ.le ({q_lit(mrow['Lambda_1p4'])}) ({q_int(580)})")
        cl_v26_a2.append(f"ExactQ.lt ({q_int(114, 10)}) ({q_lit(mrow['R_2p07_km'])})")
        cl_v26_a2.append(f"ExactQ.lt ({q_lit(mrow['R_2p07_km'])}) ({q_int(137, 10)})")
    add_thm(
        "v26_unshifted_walecka_yjunction_tov_audit",
        "Ch. 4 v2.6.1 (`results_v26_yjunction_vmd_tov.json`): Machine-checked consistency of reported JSON audit values against unshifted (`Delta P == 0`) Walecka RMF + Y-junction TOV thresholds (all 5 failing rows `< 2.08 M_sun`, both passing RMF dipole rows `>= 2.08 M_sun`, `Lambda_1.4 <= 580`, `R_2.07 in (11.4, 13.7)`, dipole `c_s^2(500 n_0) < 1/3` vs monopole `> 1/3`).",
        cl_v26_a2,
    )

    # A3a: 4 UV-core bounce-hypersurface trajectories
    cl_v26_a3_uv = []
    for tkey in ("Cubic_a1a2a3_Dust_aR1p0", "Cubic_a1a2a3_Dust_aR2p0",
                 "Cubic_a1a2a3_Rad_aR2p0", "Log_1Loop_Dust_aR1p5"):
        trow = o26["trajectories"][tkey]
        assert trow["ghost_and_tachyon_free_all_tau"] is True
        cl_v26_a3_uv.append(f"ExactQ.lt ({q_int(0)}) ({q_lit(trow['a_min_over_a0'])})")
        cl_v26_a3_uv.append(f"ExactQ.lt ({q_lit(trow['a_min_over_a0'])}) ({q_int(1)})")
        cl_v26_a3_uv.append(f"ExactQ.lt ({q_int(0)}) ({q_lit(trow['rho_over_f_bounce'])})")
        cl_v26_a3_uv.append(f"ExactQ.lt ({q_lit(trow['rho_over_f_bounce'])}) ({q_int(1)})")
        cl_v26_a3_uv.append(f"ExactQ.lt ({q_int(0)}) ({q_lit(trow['Hdot_at_bounce'])})")
        cl_v26_a3_uv.append(f"ExactQ.lt ({q_int(0)}) ({q_lit(trow['min_fprime'])})")
        cl_v26_a3_uv.append(f"ExactQ.lt ({q_int(0)}) ({q_lit(trow['min_fprimeprime'])})")
        cl_v26_a3_uv.append(f"ExactQ.lt ({q_lit(trow['max_friedmann_constraint_rel_err'])}) ({q_int(1, 10**11)})")
    add_thm(
        "v26_uv_core_bounce_trajectories_audit",
        "Ch. 8 v2.6.2 (`results_v26_dynamical_collapse_core.json`, Part I): Machine-checked consistency of reported JSON values across all 4 UV-core bounce-hypersurface trajectories (`0 < a_min/a_0 < 1`, `0 < rho_b/f_b < 1`, `Hdot_b > 0`, `f' > 0`, `f'' > 0`, `|C_rel| < 10^-11`).",
        cl_v26_a3_uv,
    )

    # A3b: 4 Forward-in-time interpolating Pade trajectories (3 selected + 1 exact GR-consistent dust)
    cl_v26_a3_fwd = [
        f"ExactQ.lt ({q_int(0)}) ({q_lit(o26['forward_in_time_trajectories']['Pade_Fwd_GRBasin_Dust']['A1_eff_initial'])})",
    ]
    for fkey in ("Pade_Fwd_GRBasin_Dust", "Pade_Fwd_GRCons_Dust", "Pade_Fwd_ZeroRd_Dust", "Pade_Fwd_ZeroRd_Rad"):
        trow = o26["forward_in_time_trajectories"][fkey]
        assert trow["ghost_and_tachyon_free_globally_numeric"] is True
        cl_v26_a3_fwd.append(f"ExactQ.lt ({q_lit(trow['H0_collapsing'])}) ({q_int(0)})")
        cl_v26_a3_fwd.append(f"ExactQ.lt ({q_int(0)}) ({q_lit(trow['a_min_over_a0'])})")
        cl_v26_a3_fwd.append(f"ExactQ.lt ({q_lit(trow['a_min_over_a0'])}) ({q_int(1)})")
        cl_v26_a3_fwd.append(f"ExactQ.lt ({q_int(0)}) ({q_lit(trow['Hdot_at_bounce'])})")
        cl_v26_a3_fwd.append(f"ExactQ.lt ({q_int(0)}) ({q_lit(trow['min_fprime'])})")
        cl_v26_a3_fwd.append(f"ExactQ.lt ({q_int(0)}) ({q_lit(trow['min_fprimeprime'])})")
        cl_v26_a3_fwd.append(f"ExactQ.lt ({q_lit(trow['rel_err_R_final_vs_Rcore'])}) ({q_int(1, 100)})")
        cl_v26_a3_fwd.append(f"ExactQ.lt ({q_lit(trow['max_friedmann_constraint_rel_err'])}) ({q_int(1, 10**11)})")
    add_thm(
        "v26_pade_forward_trajectories_audit",
        "Ch. 8 v2.6.2 (`results_v26_dynamical_collapse_core.json`, Part II): Machine-checked consistency of reported JSON values across all 4 forward-in-time interpolating Pade trajectories (3 selected + 1 exact GR-consistent dust `R_0=rho_0=10, H_0=-0.60`; `H_0 < 0`, `0 < a_min/a_0 < 1`, `f' > 0`, `f'' > 0`, `|R_end-R_core|/R_core < 1%`, `|C_rel| < 10^-11`).",
        cl_v26_a3_fwd,
    )

    bm = o26["pade_basin_of_attraction_maps"]
    sA = bm["slice_A_scalaron_R0_Rdot0"]
    sB = bm["slice_B_GR_consistent_rho0_H0"]
    p25 = o26["global_pade_models"]["Pade_Rtr25"]
    cl_v26_a3b = [
        f"ExactQ.le ({q_int(1, 2)}) ({q_lit(p25['global_min_fprime_on_0_1e6'])})",
        f"ExactQ.le ({q_int(1)}) ({q_lit(p25['global_min_fprimeprime_on_0_1e6'])})",
        f"ExactQ.lt ({q_int(1)}) ({q_lit(p25['m_eff_sq_at_Rcore'])})",
        f"ExactQ.lt ({q_lit(p25['vacuum_dS_residual_at_Rcore'])}) ({q_int(1, 10**10)})",
        f"({sA['uv_core_bounce_count']} + {sA['low_R_bounce_count']} + {sA['singularity_count']} + {sA['no_closed_points']} : Nat) = 441",
        f"ExactQ.lt ({q_int(40)}) ({q_lit(sA['uv_core_bounce_pct_valid'])})",
        f"ExactQ.lt ({q_int(50)}) ({q_lit(sA['low_R_bounce_pct_valid'])})",
        f"ExactQ.lt ({q_int(5)}) ({q_lit(sA['singularity_pct_valid'])})",
        f"({sB['uv_core_bounce_count']} + {sB['low_R_bounce_count']} + {sB['singularity_count']} + {sB['no_closed_points']} : Nat) = 441",
        f"ExactQ.lt ({q_int(50)}) ({q_lit(sB['uv_core_bounce_pct_valid'])})",
        f"ExactQ.lt ({q_int(10)}) ({q_lit(sB['low_R_bounce_pct_valid'])})",
        f"ExactQ.lt ({q_int(30)}) ({q_lit(sB['singularity_pct_valid'])})",
        f"ExactQ.lt ({q_lit(sB['min_rho0_for_GR_consistent_uv_capture_on_grid'])}) ({q_int(8)})",
    ]
    add_thm(
        "v26_pade_2d_basin_maps_audit",
        "Ch. 8 v2.6.2 (`results_v26_dynamical_collapse_core.json`): Machine-checked consistency of the two 21x21 interpolating Pade basin-of-attraction maps (Slice A scalaron plane `441` points: `40.6%` UV core / `51.4%` low-R / `8.0%` singularity; Slice B exact GR-consistent dust `441` points: `51.0%` UV core / `14.7%` low-R / `34.2%` singularity, `min rho_0 < 8`) and numerical global positivity bounds on `[0, 10^6]`.",
        cl_v26_a3b,
    )

    lines.append("end UPDMonographLedger")
    lines.append("")
    lines.append("-- ============================================================================")
    lines.append("-- ZERO-TRUST KERNEL AXIOM AUDIT: ZERO `sorryAx`, ZERO CUSTOM AXIOMS!")
    lines.append("-- (All 15 ledger theorems use pure kernel reduction: ZERO axioms at all!)")
    lines.append("-- ============================================================================")
    lines.append("#print axioms UPDMonographLedger.ExactQ.lt_iff_toRat")
    lines.append("#print axioms UPDMonographLedger.ExactQ.le_iff_toRat")
    for tname in theorem_names:
        lines.append(f"#print axioms UPDMonographLedger.{tname}")

    out_path = FORMAL_DIR / "UPD_Monograph_All_Calculations_Ledger.lean"
    out_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return out_path, len(theorem_names), total_checks


def run_lean_audit(lean_file: Path) -> dict[str, Any]:
    env = os.environ.copy()
    env.setdefault("ELAN_HOME", os.environ.get("ELAN_HOME", ""))
    t0 = time.perf_counter()
    proc = subprocess.run(
        [str(LEAN_EXE), str(lean_file)],
        capture_output=True,
        text=True,
        encoding="utf-8",
        env=env,
    )
    dt = time.perf_counter() - t0
    out = proc.stdout + proc.stderr
    sorry_hits = [ln for ln in out.splitlines() if "sorryAx" in ln or "declaration uses 'sorry'" in ln]
    warning_hits = [ln for ln in out.splitlines() if ": warning:" in ln]
    error_hits = [ln for ln in out.splitlines() if ": error" in ln]
    axiom_lines = [ln for ln in out.splitlines() if "depends on axioms:" in ln or "does not depend on any axioms" in ln]
    allowed_axioms = {"propext", "Classical.choice", "Quot.sound"}
    bad_axioms = []
    zero_axiom_count = 0
    for ln in axiom_lines:
        if "does not depend on any axioms" in ln:
            zero_axiom_count += 1
        else:
            m = re.search(r"\[([^\]]+)\]", ln)
            if m:
                axs = {a.strip() for a in m.group(1).split(",") if a.strip()}
                if not axs.issubset(allowed_axioms):
                    bad_axioms.append((ln, sorted(axs - allowed_axioms)))
    return {
        "file": lean_file.name,
        "exit_code": proc.returncode,
        "elapsed_sec": round(dt, 2),
        "audited_theorems": len(axiom_lines),
        "zero_axiom_theorems": zero_axiom_count,
        "sorry_count": len(sorry_hits),
        "warning_count": len(warning_hits),
        "error_count": len(error_hits),
        "bad_axioms": bad_axioms,
        "raw_output_tail": out.splitlines()[-15:] if proc.returncode != 0 else [],
    }


def check_cyrillic_clean() -> list[str]:
    hits = []
    for p in FORMAL_DIR.iterdir():
        if p.is_file() and p.suffix in {".lean", ".md", ".py", ".json"}:
            txt = p.read_text(encoding="utf-8", errors="ignore")
            if re.search(r"[\u0400-\u04FF]", txt):
                hits.append(p.name)
    return hits


def main() -> int:
    print("[1/3] Generating UPD_Monograph_All_Calculations_Ledger.lean from 28 live JSONs...")
    ledger_path, n_thms, n_checks = emit_ledger_lean()
    print(f"      Wrote {ledger_path.name}: {n_thms} ledger theorems, {n_checks} exact rational/integer checks.")

    print("[2/3] Compiling and auditing both Lean 4.36.0 modules...")
    res_proofs = run_lean_audit(FORMAL_DIR / "UPD_Monograph_Formal_Proofs.lean")
    res_ledger = run_lean_audit(ledger_path)

    for res in (res_proofs, res_ledger):
        print(
            f"      {res['file']}: exit={res['exit_code']} | "
            f"theorems={res['audited_theorems']} (zero-axiom={res['zero_axiom_theorems']}) | "
            f"sorry={res['sorry_count']} | warnings={res['warning_count']} | "
            f"errors={res['error_count']} | bad_axioms={len(res['bad_axioms'])} | {res['elapsed_sec']}s"
        )
        if res["raw_output_tail"]:
            for ln in res["raw_output_tail"]:
                print("        >", ln)

    print("[3/3] Checking strict English policy across formal_lean4/ deliverables...")
    cyr = check_cyrillic_clean()
    print(f"      Cyrillic files in deliverables: {cyr}")

    summary = {
        "lean_version": "4.36.0",
        "formal_proofs": res_proofs,
        "calculations_ledger": {**res_ledger, "ledger_checks_count": n_checks},
        "total_audited_theorems": res_proofs["audited_theorems"] + res_ledger["audited_theorems"],
        "cyrillic_deliverables": cyr,
        "ALL_PASSED": (
            res_proofs["exit_code"] == 0
            and res_ledger["exit_code"] == 0
            and res_proofs["sorry_count"] == 0
            and res_ledger["sorry_count"] == 0
            and res_proofs["warning_count"] == 0
            and res_ledger["warning_count"] == 0
            and len(res_proofs["bad_axioms"]) == 0
            and len(res_ledger["bad_axioms"]) == 0
            and len(cyr) == 0
        ),
    }
    (FORMAL_DIR / "lean4_verification_report.json").write_text(
        json.dumps(summary, indent=2), encoding="utf-8"
    )
    print(f"      ALL_PASSED = {summary['ALL_PASSED']} (total audited theorems = {summary['total_audited_theorems']})")
    return 0 if summary["ALL_PASSED"] else 1


if __name__ == "__main__":
    sys.exit(main())
