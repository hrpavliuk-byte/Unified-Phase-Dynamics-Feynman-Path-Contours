#!/usr/bin/env python3
"""
Master reproduction runner for Unified Phase Dynamics of Feynman Path Contours (Second Edition).

Usage:
  python -I run_all.py                 # Formula tests + Chapters 1-10 fast suites (--skip-mc for Ch. 3)
  python -I run_all.py --figures       # Also generate all 15 diagnostic PNG figures into outputs/figures/
  python -I run_all.py --full          # Run the full ~10.5 min 4D SU(3) heat-bath Monte Carlo in Chapter 3
"""

from __future__ import annotations

import argparse
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def run_step(label: str, cmd: list[str]) -> tuple[str, float]:
    t0 = time.perf_counter()
    print(f"[RUN] {label} ...", flush=True)
    res = subprocess.run(cmd, cwd=str(ROOT), capture_output=True, text=True, encoding="utf-8", errors="replace")
    dt = time.perf_counter() - t0
    if res.returncode != 0:
        print(res.stdout)
        print(res.stderr, file=sys.stderr)
        raise SystemExit(f"FAILED: {label} (exit {res.returncode})")
    print(f"      PASS ({dt:.2f}s)", flush=True)
    return label, dt


def main() -> None:
    ap = argparse.ArgumentParser(description="Run Second Edition Formula Library & Simulation Suites")
    group = ap.add_mutually_exclusive_group()
    group.add_argument("--quick", action="store_true", help="Skip the ~10.5 min 4D SU(3) MC sweep (default)")
    group.add_argument("--full", action="store_true", help="Execute full 4D SU(3) heat-bath Monte Carlo in Ch. 3")
    ap.add_argument("--figures", action="store_true", help="Also run figure generation scripts (outputs/figures/)")
    args = ap.parse_args()

    py = sys.executable
    steps: list[tuple[str, list[str]]] = [
        ("Formula Library Unit Tests", [py, "-I", "formula_library/test_formulas.py"]),
        ("Ch. 1 Cartan & Worldline Identities", [py, "-I", "simulations/ch01_cartan_worldline.py"]),
        ("Ch. 1 Foundations, Time & Acoustic Budget", [py, "-I", "simulations/ch01_foundations_time.py"]),
        ("Ch. 2 Emergent Gravity & 2PN Deflection", [py, "-I", "simulations/ch02_emergent_gravity.py"]),
        ("Ch. 3 4D SU(3) Crossover & Hardware", [py, "-I", "simulations/ch03_yang_mills_crossover.py"] + ([] if args.full else ["--skip-mc"])),
        ("Ch. 4 Hadronic Structure & Neutron Stars", [py, "-I", "simulations/ch04_hadronic_ns.py"]),
        ("Ch. 5 Covariant Model F IR Bridge", [py, "-I", "simulations/ch05_model_f_bridge.py"]),
        ("Ch. 5 SPARC RAR, QUMOND & Parity", [py, "-I", "simulations/ch05_rar_qumond_parity.py"]),
        ("Ch. 6 Precision Cosmology, CMB, S8 & KBC", [py, "-I", "simulations/ch06_cosmology_cmb_s8_jwst.py"]),
        ("Ch. 7 Inflation, PBH/SIGW, BBN & DESI", [py, "-I", "simulations/ch07_early_universe_desi.py"]),
        ("Ch. 8 Regular Black Holes & QNM Echoes", [py, "-I", "simulations/ch08_regular_black_holes.py"]),
        ("Ch. 9 SM Charge, Flavor, Strong CP & g-2", [py, "-I", "simulations/ch09_standard_model_flavor.py"]),
        ("Ch. 10 EC1 21-Ch Budget & Two-Boundary Bell", [py, "-I", "simulations/ch10_ec1_bell_experiments.py"]),
    ]

    if args.figures:
        steps.extend([
            ("Fig. Ch. 7 Early Universe & DESI", [py, "-I", "simulations/fig_ch07_early_universe.py"]),
            ("Fig. Ch. 8 Regular Black Holes & QNM", [py, "-I", "simulations/fig_ch08_black_holes.py"]),
            ("Fig. Ch. 9 Standard Model & Flavor", [py, "-I", "simulations/fig_ch09_standard_model.py"]),
            ("Fig. Ch. 10-11 EC1, Bell & Roadmap", [py, "-I", "simulations/fig_ch10_11_experiments.py"]),
        ])

    summary = [run_step(lbl, cmd) for lbl, cmd in steps]
    total_s = sum(dt for _, dt in summary)
    print(f"\nALL_SUITES_PASSED ({len(summary)} steps, {total_s:.2f}s total). Outputs written to outputs/.")


if __name__ == "__main__":
    main()
