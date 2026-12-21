#!/usr/bin/env python3
"""
Master Simulation & Verification Runner for the Unified Phase Dynamics Living Monograph.

Orchestrates the 6 consolidated domain modules (`sim_01`..`sim_06`) in
`monograph_v7_living_book/treatise_en/code/` and validates 100% of all JSON
ledger contracts consumed by `formal_lean4/generate_and_verify_lean4_ledgers.py`.

Usage:
  python -u -I -W error::RuntimeWarning run_all_monograph_simulations.py --list
  python -u -I -W error::RuntimeWarning run_all_monograph_simulations.py --verify-json-contracts
  python -u -I -W error::RuntimeWarning run_all_monograph_simulations.py --module sim_03_galaxies_gaia_lensing_h69 --task v28_ad087_h69_a0_recalc
  python -u -I -W error::RuntimeWarning run_all_monograph_simulations.py --fast
  python -u -I -W error::RuntimeWarning run_all_monograph_simulations.py --full
"""
from __future__ import annotations

import argparse
import importlib
import json
import pathlib
import sys
import time

HERE = pathlib.Path(__file__).resolve().parent
MONO_ROOT = HERE.parent.parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

DOMAIN_MODULES = [
    'sim_01_foundations_casimir_wep',
    'sim_02_yang_mills_hadrons_ns',
    'sim_03_galaxies_gaia_lensing_h69',
    'sim_04_cosmology_camb_pm_kbc',
    'sim_05_black_holes_s4_qnm',
    'sim_06_flavor_sm_macros',
]

# Required local JSON contracts inside monograph_v7_living_book/ consumed by Lean 4.36.0 & macro builders
LOCAL_JSON_CONTRACTS = [
    MONO_ROOT / "stage1" / "results_stage1_foundations_time.json",
    MONO_ROOT / "stage1" / "results_stage1_1_cartan_worldline.json",
    MONO_ROOT / "stage2" / "results_stage2_emergent_gravity.json",
    MONO_ROOT / "stage3" / "results_stage3_yang_mills_crossover.json",
    MONO_ROOT / "stage4" / "results_stage4_hadronic_ns_audit.json",
    MONO_ROOT / "stage5" / "results_stage5_ir_bridge.json",
    MONO_ROOT / "stage5" / "results_stage5_macros_audit.json",
    MONO_ROOT / "stage6" / "data" / "stage6_cosmology_audit.json",
    MONO_ROOT / "stage7" / "data" / "stage7_early_universe_audit.json",
    MONO_ROOT / "stage8" / "data" / "stage8_black_holes_audit.json",
    MONO_ROOT / "stage9" / "data" / "stage9_standard_model_audit.json",
    MONO_ROOT / "stage10" / "data" / "stage10_experiments_audit.json",
    HERE / "foundational_theorems_results.json",
    HERE / "results_d300_uv_threshold_matching.json",
    HERE / "results_d320_gaia_dr4_corrected.json",
    HERE / "s3_yjunction_tov_audit.json",
    HERE / "results_v26_so10_camb_lowell.json",
    HERE / "results_v26_yjunction_vmd_tov.json",
    HERE / "results_v26_dynamical_collapse_core.json",
    HERE / "results_v27_camb_massive_nu_theta.json",
    HERE / "results_v27_fR_dss_junction.json",
    HERE / "results_v27_null_winding_QD_bridge.json",
    HERE / "results_v27_s4_spectral_fR_core.json",
    HERE / "results_v27_so10_nogo_and_tau_casimir.json",
    HERE / "results_v28_b1_modular_quark_hierarchy.json",
    HERE / "results_v28_b2_horizon_4pi2_modes.json",
    HERE / "results_v28_b3_inhomogeneous_s4_core_rw_echoes.json",
    HERE / "results_v28_seams_unified_tau_and_xi_bound.json",
    HERE / "results_v28_rev167_camb_omega_a.json",
    HERE / "results_v28_ad087_h69_a0_recalc.json",
    HERE / "bridges_macros_results.json",
    HERE / "ym_loop_r0_results.json",
    MONO_ROOT / "treatise_en" / "code_figs_f3" / "tmp" / "results_so10_gauge_unification.json",
    MONO_ROOT / "treatise_en" / "code_figs_f3" / "tmp" / "results_condensate_rg_postinflation.json",
    MONO_ROOT / "treatise_en" / "code_figs_f3" / "tmp" / "results_asymptotic_ds4_horizon.json",
    MONO_ROOT / "treatise_en" / "code_figs_f3" / "tmp" / "results_covariant_raychaudhuri_screening.json",
]


def verify_json_contracts() -> int:
    missing = []
    invalid = []
    for p in LOCAL_JSON_CONTRACTS:
        if not p.exists():
            missing.append(str(p))
            continue
        try:
            json.loads(p.read_text(encoding="utf-8"))
        except Exception as exc:
            invalid.append(f"{p}: {exc}")
    print(f"[JSON CONTRACT AUDIT] Checked {len(LOCAL_JSON_CONTRACTS)} local monograph JSON ledgers.")
    if missing:
        print("  MISSING:", missing)
    if invalid:
        print("  INVALID:", invalid)
    ok = (not missing) and (not invalid)
    print(f"[JSON CONTRACT AUDIT] ALL_VALID = {ok}")
    return 0 if ok else 1


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--list", action="store_true", help="List all 6 domain modules and their 30 tasks")
    ap.add_argument("--verify-json-contracts", action="store_true", help="Verify all JSON contracts consumed by Lean 4")
    ap.add_argument("--module", action="append", choices=DOMAIN_MODULES, help="Run specific domain module(s)")
    ap.add_argument("--task", action="append", help="Run specific task name(s) inside selected/all modules")
    ap.add_argument("--fast", action="store_true", help="Run all fast tasks across selected/all modules")
    ap.add_argument("--full", action="store_true", help="Run all non-network tasks across selected/all modules")
    args = ap.parse_args(argv)

    mods = [importlib.import_module(m) for m in (args.module or DOMAIN_MODULES)]

    if args.list:
        total = 0
        for mname, mod in zip(args.module or DOMAIN_MODULES, mods):
            print(f"\n=== {mname} ({len(mod.TASKS)} tasks) ===")
            for k, (_fn, sp, desc, orig) in mod.TASKS.items():
                print(f"  {k:42s} [{sp:7s}] {desc}")
                total += 1
        print(f"\nTotal: {len(mods)} domain modules, {total} simulation tasks.")
        return 0

    if args.verify_json_contracts and not (args.task or args.fast or args.full):
        return verify_json_contracts()

    t0 = time.time()
    for mname, mod in zip(args.module or DOMAIN_MODULES, mods):
        if args.task:
            sel = [t for t in args.task if t in mod.TASKS]
        elif args.fast:
            sel = [k for k, (_fn, sp, _d, _o) in mod.TASKS.items() if sp == "fast"]
        elif args.full:
            sel = [k for k, (_fn, sp, _d, _o) in mod.TASKS.items() if sp != "network"]
        else:
            print("Specify --list, --verify-json-contracts, --fast, --full, or --task <name>.")
            return 0
        if not sel:
            continue
        print(f"\n================ {mname} ================", flush=True)
        rc = mod.run_tasks(sel)
        if rc != 0:
            return rc

    if args.verify_json_contracts:
        rc = verify_json_contracts()
        if rc != 0:
            return rc
    print(f"\n[MASTER RUNNER COMPLETE] Elapsed: {time.time() - t0:.2f}s", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
