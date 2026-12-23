#!/usr/bin/env python3
r"""
Master Reproducibility Runner for:
  "Four-Dimensional Chiral Cell-Exclusion Operator, Collision-Free Three-Body
   and N-Body Dynamics, and 20,000-Year Solar System Verification from the
   Flat-Complex Master-Functional" (H. Pavliuk, 2026).

Runs all six computation scripts under strict Python isolation (`-u -I -W error::RuntimeWarning`)
and verifies the standalone Lean 4.36.0 formal proofs and 34-check rational ledger.
Use `--fast` to skip the two 10,000-year Solar System runs (sectors 14-15) and verify existing JSONs.
"""
from __future__ import annotations

import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
FAST_SCRIPTS = [
    "sector10_saw_phase_derivation_w_lw2.py",
    "sector11_three_body_simulator_psi_mod.py",
    "sector12_emergent_time_chaos_audit.py",
    "sector13_solar_system_psi_mod.py",
]
LONG_SCRIPTS = [
    "sector14_solar_system_10000yr_psi_mod.py",
    "sector15_solar_system_10000yr_past_psi_mod.py",
]


def run_step(cmd: list[str]) -> None:
    print(f"\n>>> Running: {' '.join(cmd)}", flush=True)
    res = subprocess.run(cmd, cwd=str(HERE))
    if res.returncode != 0:
        raise SystemExit(f"FAILED (rc={res.returncode}): {cmd}")


def main() -> int:
    fast_mode = "--fast" in sys.argv
    scripts = FAST_SCRIPTS if fast_mode else (FAST_SCRIPTS + LONG_SCRIPTS)
    for sc in scripts:
        run_step([sys.executable, "-u", "-I", "-W", "error::RuntimeWarning", str(HERE / sc)])
    run_step([sys.executable, "-u", "-I", "-W", "error::RuntimeWarning", str(HERE / "verify_nbody_lean4.py")])
    print("\nALL COMPUTATIONAL MODULES AND LEAN 4.36.0 PROOFS PASSED!")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
