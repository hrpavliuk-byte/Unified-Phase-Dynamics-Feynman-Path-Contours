"""
Master Runner & Aggregator for Pure First-Principles Master-Functional R&D Suite.
Runs all 5 independent first-principles computation modules strictly from Psi[Sigma]
(NO external GR/QFT/Newton/Schrodinger/BH formulas inserted as inputs) and writes
a consolidated JSON summary `results/master_functional_summary.json`.

Usage:
  python -u -I -W error::RuntimeWarning run_all_pure_master_functional.py
  python -u -I -W error::RuntimeWarning run_all_pure_master_functional.py --aggregate-only
"""
from __future__ import annotations

import argparse
import hashlib
import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
RES_DIR = ROOT / "results"

SCRIPTS = [
    "sector1_propagator_uv_os2_from_psi.py",
    "sector2_gravity_R_G_newton_clocks_from_psi.py",
    "sector3_su3_holonomy_confinement_gap_from_psi.py",
    "sector4_horizon_entropy_and_entanglement_from_psi.py",
    "sector5_timeless_wdw_to_schrodinger_from_psi.py",
    "sector6_modified_psi_nonlinear_self_coupling.py",
    "sector7_flat_black_hole_from_psi_mod.py",
    "sector8_sm_anomalies_couplings_higgs_from_psi_mod.py",
    "sector9_flavor_masses_ckm_pmns_strongcp_from_psi_mod.py",
]


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--aggregate-only", action="store_true",
                        help="Skip re-running scripts and aggregate existing sector1..5 JSONs.")
    args = parser.parse_args()

    if not args.aggregate_only:
        for script in SCRIPTS:
            print(f"\n>>> Running {script} ...")
            proc = subprocess.run(
                [sys.executable, "-u", "-I", "-W", "error::RuntimeWarning", str(ROOT / script)],
                check=True,
            )
            assert proc.returncode == 0

    summary = {"sectors": {}, "file_sha256": {}}
    for idx in range(1, 10):
        p = RES_DIR / f"sector{idx}_results.json"
        assert p.is_file(), f"Missing {p}"
        data = json.loads(p.read_text(encoding="utf-8"))
        summary["sectors"][f"sector{idx}"] = data
        summary["file_sha256"][p.name] = hashlib.sha256(p.read_bytes()).hexdigest()[:16]

    for script in SCRIPTS:
        sp = ROOT / script
        summary["file_sha256"][script] = hashlib.sha256(sp.read_bytes()).hexdigest()[:16]

    out = RES_DIR / "master_functional_summary.json"
    out.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"\n=== ALL 9 SECTORS VERIFIED & AGGREGATED -> {out} ===")


if __name__ == "__main__":
    main()
