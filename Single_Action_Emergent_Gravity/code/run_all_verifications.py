#!/usr/bin/env python3
"""
Self-contained master verification runner for Single-Action Emergent Gravity v2.4.0.
Executes all 15 verification suites (verify_flagship_prd.py and verify_01..verify_14)
using purely local paths inside this repository and checks exit codes.
"""
from __future__ import annotations

import subprocess
import sys
from pathlib import Path

CODE_DIR = Path(__file__).resolve().parent


def main() -> None:
    scripts = sorted(CODE_DIR.glob("verify_*.py"))
    print(f"Running {len(scripts)} verification suites in {CODE_DIR} ...")
    for sc in scripts:
        print(f"  -> {sc.name} ...", flush=True)
        cp = subprocess.run([sys.executable, "-B", str(sc)], capture_output=True, text=True)
        if cp.returncode != 0:
            print(cp.stdout)
            print(cp.stderr)
            raise SystemExit(f"Verification failed: {sc.name}")
    print(f"ALL {len(scripts)} VERIFICATION SUITES PASSED.")


if __name__ == "__main__":
    main()
