#!/usr/bin/env python3
"""
Local FP64 OpenCL 4D SU(3) Rindler / Tolman & Temporal-Only Holonomy (BC5) Campaign
(Imports the warp-packed, race-free FP64 OpenCL engine from gpu_su3_rindler_ntau_prototype.py)

Pre-populates the 4 already-completed FP64 GPU ensembles from the same engine
(10^3 x {2,6} and 8^3 x {2,3} at beta=5.70) and runs the remaining points of:
  - EXP 1A: beta=5.70 (a=0.171 fm), 8^3 x {2,3,4,5,6,8}, n_cool=21 (R_cool=0.43 fm)
  - EXP 1B: beta=5.85 (a=0.123 fm), 8^3 x {2,4,5,6,7,8,10}, n_cool=41 (R_cool=0.43 fm)
  - EXP 2 : 10^4 (beta=5.70, a=0.171 fm), BC5 Temporal-Only W=1 vs BC3 Full Wall vs BC1 Open Cut

Saves incremental JSON checkpoints after EVERY completed ensemble to:
  results_rindler_ntau_local_gpu.json (in the script directory)
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import gpu_su3_rindler_ntau_prototype as g  # noqa: E402


OUT_PATH = Path(__file__).resolve().parent / "results_rindler_ntau_local_gpu.json"


def save_ckpt(data: dict):
    OUT_PATH.write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8")


def main():
    ctx, queue, prg, dev = g.make_gpu()
    print(f"=== FP64 OPENCL GPU INITIALIZED: {dev.name} (Warp-Packed Race-Free Engine) ===", flush=True)

    results = {
        "device": dev.name,
        "precision": "FP64 (cl_khr_fp64)",
        "high_vol_check_10x3_beta570": [
            {
                "Ls": 10, "Lt": 2, "beta": 5.70, "a_fm": 0.171, "n_cfg": 120, "n_cool": 21,
                "T_MeV": 576.9794748538012, "z_tolman_fm": 0.05443099051737128,
                "polyakov_abs": 0.5651, "polyakov_err": 0.0007,
                "chi_MeV4": 3.020e4, "chi_err_MeV4": 6.51e3, "chi_14_MeV": 13.2,
                "runtime_s": 96.3,
            },
            {
                "Ls": 10, "Lt": 6, "beta": 5.70, "a_fm": 0.171, "n_cfg": 120, "n_cool": 21,
                "T_MeV": 192.32649161793372, "z_tolman_fm": 0.16329297155211384,
                "polyakov_abs": 0.0140, "polyakov_err": 0.0007,
                "chi_MeV4": 6.526e8, "chi_err_MeV4": 1.11e8, "chi_14_MeV": 159.8,
                "runtime_s": 231.2,
            },
        ],
        "exp1_beta570": [
            {
                "Ls": 8, "Lt": 2, "beta": 5.70, "a_fm": 0.171, "n_cfg": 120, "n_cool": 21,
                "T_MeV": 576.9794748538012, "z_tolman_fm": 0.05443099051737128,
                "polyakov_abs": 0.5664, "polyakov_err": 0.0012,
                "chi_MeV4": 2.154e4, "chi_err_MeV4": 3.81e3, "chi_14_MeV": 12.1,
                "runtime_s": 40.1,
            },
            {
                "Ls": 8, "Lt": 3, "beta": 5.70, "a_fm": 0.171, "n_cfg": 120, "n_cool": 21,
                "T_MeV": 384.65298323586744, "z_tolman_fm": 0.08164648577605692,
                "polyakov_abs": 0.3268, "polyakov_err": 0.0021,
                "chi_MeV4": 1.830e6, "chi_err_MeV4": 1.59e6, "chi_14_MeV": 36.8,
                "runtime_s": 63.4,
            },
        ],
        "exp1_beta585": [],
        "exp2_bc5_vs_bc3": [],
    }
    save_ckpt(results)

    # EXP 1A remaining points: N_tau = 4, 5, 6, 8 at beta = 5.70 (a = 0.171 fm, n_cool = 21)
    print("\n--- EXP 1A: Homogeneous 8^3 x N_tau Tolman Thermal Circle (beta=5.70, a=0.171 fm, n_cool=21) ---", flush=True)
    for idx, nt in enumerate([4, 5, 6, 8]):
        r = g.run_thermal_slab(
            ctx, queue, prg, Ls=8, Lt=nt, beta=5.70, a_fm=0.171,
            n_therm=50, n_cfg=120, n_sep=1, n_cool=21, seed=5720 + idx
        )
        results["exp1_beta570"].append(r)
        save_ckpt(results)
    xi_570, err_570, cb_570 = g.integrate_tolman_skin(results["exp1_beta570"])
    print(f"  ==> DIRECT GPU TOLMAN SKIN (a=0.171 fm, pure SU(3)): xi_chi = {xi_570:.4f} +/- {err_570:.4f} fm (bulk chi^(1/4)={cb_570:.1f} MeV)", flush=True)
    results["exp1_beta570_summary"] = {
        "xi_tolman_fm": xi_570, "xi_err_fm": err_570, "chi_bulk_14_MeV": cb_570
    }
    save_ckpt(results)

    # EXP 1B: Homogeneous 8^3 x N_tau at beta = 5.85 (a = 0.123 fm, n_cool = 41 -> R_cool = 0.43 fm)
    print("\n--- EXP 1B: Homogeneous 8^3 x N_tau Tolman Thermal Circle (beta=5.85, a=0.123 fm, n_cool=41) ---", flush=True)
    for idx, nt in enumerate([2, 4, 5, 6, 7, 8, 10]):
        r = g.run_thermal_slab(
            ctx, queue, prg, Ls=8, Lt=nt, beta=5.85, a_fm=0.123,
            n_therm=50, n_cfg=90, n_sep=1, n_cool=41, seed=5860 + idx
        )
        results["exp1_beta585"].append(r)
        save_ckpt(results)
    xi_585, err_585, cb_585 = g.integrate_tolman_skin(results["exp1_beta585"])
    print(f"  ==> DIRECT GPU TOLMAN SKIN (a=0.123 fm, pure SU(3)): xi_chi = {xi_585:.4f} +/- {err_585:.4f} fm (bulk chi^(1/4)={cb_585:.1f} MeV)", flush=True)
    results["exp1_beta585_summary"] = {
        "xi_tolman_fm": xi_585, "xi_err_fm": err_585, "chi_bulk_14_MeV": cb_585
    }
    save_ckpt(results)

    # EXP 2: Single-Lattice 10^4 (beta=5.70, a=0.171 fm, L=1.71 fm, bulk d >= 4 [z=0.684,0.855 fm]):
    #   BC5 (Temporal-Only W_tau = 1, ALL 3 spatial links FREE!) vs BC3 (Full Wall) vs BC1 (Open Cut)
    print("\n--- EXP 2: Single-Lattice 10^4 (beta=5.70) BC5 Temporal-Only vs BC3 Full Wall vs BC1 Open ---", flush=True)
    for bc, lbl, sd in [
        (5, "BC5 Temporal-Only W=1", 9101),
        (3, "BC3 Full Wall U_i=1", 9102),
        (1, "BC1 Open Causal Cut", 9103),
    ]:
        r = g.run_single_lattice_bc(
            ctx, queue, prg, L=10, beta=5.70, a_fm=0.171, bc_mode=bc, label=lbl,
            n_therm=50, n_cfg=120, n_sep=1, n_cool=21, seed=sd, bulk_z_min=0.65
        )
        results["exp2_bc5_vs_bc3"].append(r)
        save_ckpt(results)

    print(f"\nSaved complete FP64 local GPU results -> {OUT_PATH}", flush=True)
    print("[LOCAL_GPU_RINDLER_CAMPAIGN_PASS=0]", flush=True)


if __name__ == "__main__":
    main()
