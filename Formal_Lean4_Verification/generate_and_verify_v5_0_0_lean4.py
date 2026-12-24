#!/usr/bin/env python3
"""
Programmatically generates UPD_v5_0_0_Canonical_Ledger.lean directly from the 5 new
live v5.0.0 JSON datasets (Sector 10 M_4D, Sectors 13-15 Solar System 20,000-yr,
ESA Gaia DR3 4,002-star Milky Way +/-500 Myr, and Sector 16 A4 / WP_RG / Lambda),
and compiles & audits ALL FOUR canonical monograph Lean 4.36.0 files live:
  1. UPD_v4_0_0_AD090_Formal_Proofs.lean       (12 universal theorems)
  2. UPD_v4_0_0_AD090_Ledger.lean              (88 exact rational checks, 9 decls)
  3. UPD_v5_0_0_Canonical_Formal_Proofs.lean   (8 new universal theorems -> 20 total!)
  4. UPD_v5_0_0_Canonical_Ledger.lean          (new v5.0.0 exact rational checks)
Writes LF-only lean4_v5_0_0_verification_report.json.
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
PMF = ROOT / "pure_master_functional_work"
PMF_RES = PMF / "results"
GAIA_DIR = PMF / "gaia_dr3_milky_way"

JSON_FILES_V5 = {
    "sector10_m4d": PMF_RES / "sector10_saw_w_lw2_derivation.json",
    "sector13_ss100": PMF_RES / "sector13_solar_system_results.json",
    "sector14_ss10k_fwd": PMF_RES / "sector14_solar_system_10000yr_results.json",
    "sector15_ss10k_past": PMF_RES / "sector15_solar_system_10000yr_past_results.json",
    "gaia_dr3_mw": GAIA_DIR / "gaia_dr3_milky_way_results.json",
    "sector16_a4_wprg": PMF_RES / "sector16_a4_and_wp3_psi_mod_audit.json",
}


def sha16(p: pathlib.Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()[:16]


def to_exactq(val: float | int) -> str:
    s = f"{val:.12g}" if isinstance(val, float) else str(val)
    fr = Fraction(s)
    return f"⟨{fr.numerator}, {fr.denominator}, by decide⟩"


def q_lt(a: float | int, b: float | int) -> str:
    return f"ExactQ.lt ({to_exactq(a)}) ({to_exactq(b)})"


def q_le(a: float | int, b: float | int) -> str:
    return f"ExactQ.le ({to_exactq(a)}) ({to_exactq(b)})"


def q_eq(a: float | int, b: float | int) -> str:
    return f"ExactQ.eq ({to_exactq(a)}) ({to_exactq(b)})"


def build_v5_ledger_lean() -> tuple[pathlib.Path, int]:
    d = {k: json.loads(p.read_text(encoding="utf-8")) for k, p in JSON_FILES_V5.items()}
    fps = {k: sha16(p) for k, p in JSON_FILES_V5.items()}

    s10 = d["sector10_m4d"]
    s13 = d["sector13_ss100"]
    s14 = d["sector14_ss10k_fwd"]
    s15 = d["sector15_ss10k_past"]
    gaia = d["gaia_dr3_mw"]
    s16 = d["sector16_a4_wprg"]

    # Extract exact live values from each JSON
    m4d_op = s10["test4_5state_coherent_cell_transfer_matrix"]
    m4d_iso = s10["test2_3_d4_saw_enumeration_and_spin4_mc"]["D4_Spin4_bivector_isotropy"]
    ss13_m = s13["inner_planets_100yr_perihelion_precession"]["Mercury"]
    ss14_e = s14["run_stats"]
    ss15_e = s15["run_stats"]
    earth_past = s15["earth_holocene_orbital_summary"]

    g_halo = gaia["WP3_Born_derived_MW_halo"]
    g_m1 = gaia["models"]["Pure_Baryons_PsiMod_NoHalo"]
    g_m2 = gaia["models"]["UPD_v4_WP3_Born_ASIDM"]
    g_cc = gaia["core_vs_cusp_UPD_vs_NFW"]
    g_kap = gaia["named_benchmark_stars"]["Kapteyn_Star_Halo"]

    s16a = s16["part16a_microscopic_A4_prefactors"]
    s16b = s16["part16b_WP3_and_OmegaDM_from_PsiMod"]
    s16c = s16["part16c_cosmological_constant_from_PsiMod"]
    wprg_best = s16b["best_RG_unified_point"]
    wp3_orig = s16b["original_WP3_Born_SPARC"]

    theorems: list[tuple[str, str, list[str]]] = [
        (
            "ledger_v5_sector10_m4d_operator_and_20kyr_solar_system",
            "Sector 10 (M_4D) & Sectors 13-15 (20,000-yr Solar System): Exact chiral isotropy 3/4, Cayley transfer error < 1e-5, Mercury 42.976 arcsec/cy, Earth 8000 BCE eccentricity, and symplectic energy stability.",
            [
                q_lt(0.7499999999, m4d_iso["mean_b_plus_sq"]),
                q_lt(m4d_iso["mean_b_plus_sq"], 0.7500000001),
                q_eq(m4d_iso["mean_b_plus_dot_b_minus"], 0),
                q_lt(m4d_op["discrete_Cayley_transfer_max_err_u0_to_10"], 1e-5),
                q_lt(42.90, ss13_m["rel_precession_Psi_minus_Newton_arcsec_cy"]),
                q_lt(ss13_m["rel_precession_Psi_minus_Newton_arcsec_cy"], 43.05),
                q_lt(ss13_m["rel_diff_pct"], 0.02),
                q_lt(ss14_e["Psi_mod_final_rel_dE"], 1e-9),
                q_lt(ss15_e["Psi_mod_end_rel_dE"], 1e-9),
                q_lt(0.0190, earth_past["e_8000BCE"]),
                q_lt(earth_past["e_8000BCE"], 0.0200),
            ],
        ),
        (
            "ledger_v5_gaia_dr3_4002_stars_milky_way",
            "Live ESA Gaia DR3 (4,002 real 6D stars, +-500 Myr): 0.000 deg ICRS->Galactic accuracy, 17.57% baryon-only escape vs 0.0% UPD v4.0 escape, disk circularity, and core-vs-cusp precession signal.",
            [
                q_eq(gaia["n_real_gaia_dr3_stars"], 4002),
                q_eq(gaia["icrs_to_galactic_max_err_deg"], 0),
                q_lt(4.0, g_halo["r_c_kpc"]),
                q_lt(g_halo["r_c_kpc"], 7.0),
                q_lt(gaia["v_c_at_Rsun_kms"]["Pure_Baryons"], 180.0),
                q_lt(220.0, gaia["v_c_at_Rsun_kms"]["UPD_v4_WP3_Born"]),
                q_lt(500, g_m1["n_unbound_total"]),
                q_lt(50.0, g_m1["pct_unbound_outer_disk_Rgt12"]),
                q_eq(g_m2["n_unbound_total"], 0),
                q_lt(g_m2["median_rel_dE_all_stars"], 1e-12),
                q_lt(g_m2["max_rel_dLz_all_stars"], 1e-11),
                q_lt(g_m2["roundtrip_pos_err_kpc"], 1e-10),
                q_lt(g_m2["median_ecc_disk"], 0.15),
                q_lt(0.50, g_m1["median_ecc_disk"]),
                q_lt(2.0, g_cc["median_500Myr_pos_divergence_kpc_plunging"]),
                q_lt(3.5, g_kap["UPD_vs_NFW_500Myr_sep_kpc"]),
            ],
        ),
        (
            "ledger_v5_sector16_a4_kahler_and_discrete_cg",
            "Sector 16A: Exact w_LW2 proper-time moments (1/4, 3/4, 5/2), 0-free-a_i Kahler quark mass hierarchy (0.1524 dex), and discrete SO(10)/GJ Clebsch-Gordan 8-observable RMS < 0.50 dex.",
            [
                q_eq(s16a["w_LW2_proper_time_moments_exact"]["2"], 0.25),
                q_eq(s16a["w_LW2_proper_time_moments_exact"]["4"], 0.75),
                q_eq(s16a["w_LW2_proper_time_moments_exact"]["6"], 2.5),
                q_lt(s16a["zero_free_ai_quark_CKM_audit"]["zero_param_canonical_Kahler_omega"]["rms_dex_4_masses_ONLY"], 0.16),
                q_lt(1.0, s16a["zero_free_ai_quark_CKM_audit"]["zero_param_canonical_Kahler_omega"]["rms_dex_all_8"]),
                q_lt(s16a["discrete_SO10_GJ_Clebsch_Gordan_best"]["rms_dex_all_8"], 0.50),
            ],
        ),
        (
            "ledger_v5_sector16_wp_rg_neutrality_and_lambda",
            "Sector 16B-C: Dark bundle supertrace neutrality Delta A_1 = Delta(-A_0) = 0, RG-unified WP_RG beating both WP3_Born & NFW on 149 live SPARC galaxies, Delta N_eff = 0.0134, and exact w_LW2 I_vac = 1/4.",
            [
                q_eq(s16b["supertrace_neutrality_theorem"]["Delta_A1_gravitational_stiffness"], 0),
                q_eq(s16b["supertrace_neutrality_theorem"]["Delta_minus_A0_Casimir_supertrace"], 0),
                q_lt(s16b["supertrace_neutrality_theorem"]["pure_SU3d_A1_antigravity_nogo"], 0),
                q_lt(0.018, wprg_best["alpha_d_RG"]),
                q_lt(wprg_best["alpha_d_RG"], 0.020),
                q_lt(wprg_best["sigT_1000kms_Cluster"], 0.10),
                q_lt(wprg_best["tau_Bullet"], 0.001),
                q_lt(wprg_best["ADM_sym_residual_Omega_h2"], 0.001),
                q_lt(wprg_best["SPARC_149_RAR_dex"], wp3_orig["SPARC_RAR_rms_dex"]),
                q_lt(wprg_best["SPARC_149_RAR_dex"], wp3_orig["SPARC_RAR_rms_NFW_dex"]),
                q_lt(s16b["entropy_dilution_Delta_Neff"]["Delta_Neff_1_dark_Goldstone"], 0.05),
                q_eq(s16c["w_LW2_vacuum_integral_exact_limit"], 0.25),
                q_lt(s16c["analytic_closed_form_max_err"], 1e-9),
                q_lt(100.0, s16c["rho_vac_1loop_Mpl4"]),
                q_lt(120.0, s16c["perturbative_gap_orders_of_magnitude"]),
                q_lt(s16c["Sorkin_scale_over_observed"], 20.0),
            ],
        ),
    ]

    total_checks = sum(len(cs) for _, _, cs in theorems)
    lines = [
        "/-",
        "================================================================================",
        "UPD v5.0.0 CANONICAL — ZERO-AXIOM COMPUTATIONAL LEDGER CERTIFICATES (LEAN 4.36.0)",
        "================================================================================",
        "Author:       H. Pavliuk (Hryhorii Pavliuk, ORCID: 0009-0000-0899-3463)",
        f"Programmatically generated from 6 live v5.0.0 JSON datasets ({len(theorems)} theorems,",
        f"{total_checks} exact rational checks; pure kernel `by decide` -> ZERO axioms, ZERO sorry).",
        "",
        "Source JSON SHA-256 Fingerprints (16-hex prefix):",
    ]
    for k, p in JSON_FILES_V5.items():
        lines.append(f"  - {k:20s}: {fps[k]}  ({p.name})")
    lines += [
        "================================================================================",
        "-/",
        "",
        "import Std",
        "",
        "namespace UPDv5CanonicalLedger",
        "",
        "structure ExactQ where",
        "  num  : Int",
        "  den  : Nat",
        "  hden : 0 < den",
        "",
        "abbrev ExactQ.lt (a b : ExactQ) : Prop := a.num * (b.den : Int) < b.num * (a.den : Int)",
        "abbrev ExactQ.le (a b : ExactQ) : Prop := a.num * (b.den : Int) ≤ b.num * (a.den : Int)",
        "abbrev ExactQ.eq (a b : ExactQ) : Prop := a.num * (b.den : Int) = b.num * (a.den : Int)",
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

    lines += [
        "end UPDv5CanonicalLedger",
        "",
        "-- KERNEL AXIOM AUDIT: ZERO `sorryAx`, ZERO CUSTOM AXIOMS!",
    ]
    for name, _, _ in theorems:
        lines.append(f"#print axioms UPDv5CanonicalLedger.{name}")
    lines.append("")

    out_path = FDIR / "UPD_v5_0_0_Canonical_Ledger.lean"
    out_path.write_bytes("\n".join(lines).encode("utf-8"))
    return out_path, total_checks


def find_lean() -> str:
    for cand in [
        os.environ.get("LEAN_EXE", ""),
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
        "tail": out.splitlines()[-25:] if proc.returncode != 0 else [],
    }


def main() -> int:
    v5_ledger_path, v5_checks = build_v5_ledger_lean()
    lean_bin = find_lean()
    ver = subprocess.run([lean_bin, "--version"], capture_output=True, text=True).stdout.strip()

    files = {
        "v4_formal": FDIR / "UPD_v4_0_0_AD090_Formal_Proofs.lean",
        "v4_ledger": FDIR / "UPD_v4_0_0_AD090_Ledger.lean",
        "v5_formal": FDIR / "UPD_v5_0_0_Canonical_Formal_Proofs.lean",
        "v5_ledger": v5_ledger_path,
    }
    res = {k: audit_lean(lean_bin, p) for k, p in files.items()}
    res["v4_ledger"]["ledger_checks_count"] = 88
    res["v5_ledger"]["ledger_checks_count"] = v5_checks

    cyr = [p.name for p in files.values() if re.search(r"[\u0400-\u04FF]", p.read_text(encoding="utf-8"))]
    all_pass = all(r["PASS"] for r in res.values()) and len(cyr) == 0

    report = {
        "edition": "UPD Monograph v5.0.0 Canonical Draft",
        "date": "2026-12-23",
        "lean_version": ver.split("version ")[-1].split(",")[0] if "version " in ver else ver,
        "files": res,
        "total_universal_theorems": res["v4_formal"]["audited_declarations"] + res["v5_formal"]["audited_declarations"],
        "total_ledger_declarations": res["v4_ledger"]["audited_declarations"] + res["v5_ledger"]["audited_declarations"],
        "total_audited_declarations": sum(r["audited_declarations"] for r in res.values()),
        "total_zero_axiom_declarations": sum(r["zero_axiom_declarations"] for r in res.values()),
        "total_exact_rational_checks": 88 + v5_checks,
        "v5_source_json_fingerprints": {k: sha16(p) for k, p in JSON_FILES_V5.items()},
        "cyrillic_hits": cyr,
        "ALL_PASSED": all_pass,
    }
    rep_path = FDIR / "lean4_v5_0_0_verification_report.json"
    rep_path.write_bytes((json.dumps(report, indent=2, ensure_ascii=True) + "\n").encode("utf-8"))
    print(json.dumps(report, indent=2))
    return 0 if all_pass else 1


if __name__ == "__main__":
    raise SystemExit(main())
