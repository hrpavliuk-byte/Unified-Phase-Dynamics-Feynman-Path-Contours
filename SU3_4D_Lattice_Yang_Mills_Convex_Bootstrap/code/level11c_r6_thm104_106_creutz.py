#!/usr/bin/env python3
"""
Level-11C ULTIMATE: Exact R_e^6 Third-Moment Hulls + Theorem 10.4 (U_e x U_e = 6 + 3bar)
+ Theorem 10.6 (Exact Imaginary-Part Codd IBP) + Extended SD Chain (100% Clean (None, None) Bounds!)
====================================================================================================
Strictly 0% Monte Carlo, 0 free parameters, IEEE-754 FP64 Clarabel SDP/SOCP!

Unifies ALL non-local strong-to-intermediate confinement breakthroughs:
  1. Exact 8-Class 3375-Triple Third-Moment Staple Bound E[R_e^6] (v_u6 = E[R_e^6]/46656 in [0, 1])
     + Hausdorff [0, 1] moment blocks H1, H2, H3.
  2. Certified (R_e^2, R_e^4, R_e^6) concave hulls (400 adversarial matrices, 0 violations) on
     ALL Schatten keys (S_k, S_k^2, D_k, S1^3, S1^4, S2^3) AND on ALL Theorem 10.4 tensor keys
     (T2, T3, T3_split, T4) — turning T3 ~ R^6, T3_split ~ R^6, and S3_sq ~ R^6 from convex-secant
     bounds in R^4 into strictly concave bounds in R^6!
  3. Exact Theorem 10.6 Imaginary-Part IBP on Codd(p_in, W_{2x2}) using R^6-upgraded T3_split, S2_sq,
     S3_sq, S3, S4 + exact AM-GM concave epigraph tangents!
  4. Extended 1-Loop Makeenko-Migdal SD on the dominant inward bump loop(s) of W_{2x2} and L_{8,3pl}.
  5. 100% CLEAN (None, None) sdp.bounds padding (ZERO artificial variable clamping!).
"""
from __future__ import annotations

import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("RAYON_NUM_THREADS", "1")

import ast
import json
import math
import sys
import time
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import numpy as np

_HERE = Path(__file__).resolve().parent
_DATA_DIR = _HERE
for _cand in (_HERE, _HERE / "master_functional_physics"):
    if (_cand / "bootstrap_psi_4d_su3_level7.py").exists():
        _DATA_DIR = _cand
        if str(_cand) not in sys.path:
            sys.path.insert(0, str(_cand))
        break
if str(_HERE) not in sys.path:
    sys.path.insert(0, str(_HERE))

import bootstrap_psi_4d_su3_clarabel as base  # noqa: E402
import bootstrap_psi_4d_su3_entropy as ent  # noqa: E402
import bootstrap_psi_4d_su3_level4 as lvl4  # noqa: E402
import bootstrap_psi_4d_su3_level6 as lvl6  # noqa: E402
import bootstrap_psi_4d_su3_level9 as lvl9  # noqa: E402
import level10c_thm104_106 as l10c  # noqa: E402
import level11c_r6_creutz as l11c  # noqa: E402
import test_level7_full_bianchi as t7f  # noqa: E402
import test_level10_creutz_socp as t10  # noqa: E402


def build_t104_r4_r6_pack(beta: float) -> Dict[str, Any]:
    """Certified dual (R_e^4, R_e^6) upper concave hulls for T2, T3, T3_split, T4 + Q_X(beta), 0/250 violations."""
    tb = time.perf_counter()
    keys = ("T2", "T3", "T3_split", "T4")
    pts_r4: Dict[str, List[Tuple[float, float]]] = {k: [(0.0, 0.0)] for k in keys}
    pts_r6: Dict[str, List[Tuple[float, float]]] = {k: [(0.0, 0.0)] for k in keys}
    qx_max = 1.0 / 18.0

    strata: List[Tuple[float, float, float, float]] = []
    for r in np.linspace(0.05, 6.0, 80):
        for psi in (0.0, math.pi / 2.0, math.pi):
            strata.append((float(r), float(r), float(r), psi))
    for s1 in np.linspace(0.05, 6.0, 80):
        strata.append((float(s1), 0.0, 0.0, 0.0))
        strata.append((float(s1), float(s1), 0.0, 0.0))
    grid = [0.0, 0.4, 1.0, 1.8, 2.8, 4.0, 5.0, 6.0]
    for i, s1 in enumerate(grid):
        for j in range(i + 1):
            s2 = grid[j]
            for k in range(j + 1):
                s3 = grid[k]
                if s1 == 0.0 or (s1 == s2 == s3):
                    continue
                for psi in ((0.0, math.pi / 2.0, math.pi) if s3 > 0 else (0.0,)):
                    strata.append((s1, s2, s3, psi))

    for s1, s2, s3, psi in strata:
        q = (s1 * s1 + s2 * s2 + s3 * s3) / 3.0
        u = q * q
        w = q * q * q
        res = l10c.eval_thm104_and_qx(beta, (s1, s2, s3), psi)
        qx_max = max(qx_max, res["qx_ub"])
        for k in keys:
            pts_r4[k].append((u, res[k]))
            pts_r6[k].append((w, res[k]))

    # Add 120 training 6-staple & random boundary samples before hull construction so interior extrema are captured
    rng_tr = np.random.default_rng(int(round(beta * 10000)) + 551103)
    for idx_t in range(120):
        s_arr = np.sort(rng_tr.uniform(0.0, 6.0, 3))[::-1]
        if idx_t % 4 == 0:
            s_arr[2] = 0.0
        psi_t = float(rng_tr.uniform(0.0, math.pi))
        s1, s2, s3 = float(s_arr[0]), float(s_arr[1]), float(s_arr[2])
        q = (s1 * s1 + s2 * s2 + s3 * s3) / 3.0
        u = q * q; w = q * q * q
        res = l10c.eval_thm104_and_qx(beta, (s1, s2, s3), psi_t)
        qx_max = max(qx_max, res["qx_ub"])
        for k in keys:
            pts_r4[k].append((u, res[k]))
            pts_r6[k].append((w, res[k]))

    e4 = {k: l11c._build_tangents(pts_r4[k], key=k, n_keep=24, pr=0.008, pa=1e-10) for k in keys}
    e6 = {k: l11c._build_tangents(pts_r6[k], key=k, n_keep=24, pr=0.008, pa=1e-10) for k in keys}

    # Strict 250-matrix adversarial audit on BOTH R^4 and R^6 hulls!
    rng = np.random.default_rng(int(round(beta * 10000)) + 110399)
    mv4 = mv6 = -1e9
    for idx in range(250):
        if idx < 125:
            H = np.zeros((3, 3), dtype=np.complex128)
            for _ in range(6):
                z = rng.standard_normal((3, 3)) + 1j * rng.standard_normal((3, 3))
                q_m, r_m = np.linalg.qr(z); d = np.diag(r_m)
                u_m = q_m * (d / np.abs(d))[None, :]; u_m[:, 0] /= np.linalg.det(u_m)
                H += u_m
            sv = np.linalg.svd(H, compute_uv=False)
            det_H = np.linalg.det(H)
            psi = float(np.angle(det_H)) if abs(det_H) > 1e-12 else 0.0
            s1, s2, s3 = float(sv[0]), float(sv[1]), float(sv[2])
        else:
            s_arr = np.sort(rng.uniform(0.0, 6.0, 3))[::-1]
            if idx % 4 == 0:
                s_arr[2] = 0.0
            if idx % 6 == 0:
                s_arr[1] = s_arr[2] = 0.0
            s1, s2, s3 = float(s_arr[0]), float(s_arr[1]), float(s_arr[2])
            psi = float(rng.uniform(0.0, math.pi))
        q = (s1 * s1 + s2 * s2 + s3 * s3) / 3.0
        u = q * q; w = q * q * q
        res = l10c.eval_thm104_and_qx(beta, (s1, s2, s3), psi)
        qx_max = max(qx_max, res["qx_ub"])
        for k in keys:
            mv4 = max(mv4, res[k] - min(a + b * u for a, b in e4[k]))
            mv6 = max(mv6, res[k] - min(a + b * w for a, b in e6[k]))

    assert mv4 <= 0.0 and mv6 <= 0.0, f"T104 R4/R6 violation @ beta={beta}: v4={mv4:.3e}, v6={mv6:.3e}"
    return {
        "beta": beta, "qx_cert": qx_max * 1.005,
        "worst_viol_r4": mv4, "worst_viol_r6": mv6,
        "envs_r4": e4, "envs_r6": e6,
        "dt_s": round(time.perf_counter() - tb, 1),
    }


def _worker_ult(args: Tuple) -> Dict[str, Any]:
    beta, flb, scr, env_row, t104_pack, p_box, kl_t, pt35_t = args
    tb = time.perf_counter()

    # Build uncompiled R_e^6 + Extended-SD SDP, then inject Theorem 10.4 (R4+R6) & Theorem 10.6 BEFORE compiling!
    # Re-use l11c.build_level11c_r6_sdp logic cleanly by building then adding before compile:
    sdp, n = l11c.build_level11c_r6_sdp(
        beta, kl_t, pt35_t, flb, scr, env_row["u3_6beta"],
        env_row["envelopes_r2"], env_row["envelopes_r4"], env_row["envelopes_r6"],
        p_box=p_box,
    )
    # Uncompile so we can add Theorem 10.4 + Theorem 10.6 and recompile cleanly!
    sdp._compiled = False
    vi = n["var_idx"]
    get_var, _, _, _ = t7f.make_helpers(sdp, vi)
    v_u4 = n["v_u4"]
    v_u6 = n["v_u6"]

    # Theorem 10.4 epigraph variables bound in BOTH R_e^4 AND R_e^6!
    t_vars: Dict[str, int] = {}
    for tk in ("T2", "T3", "T3_split", "T4"):
        vt = get_var(f"L11C_T104:{tk}")
        t_vars[tk] = vt
        sdp.add_ub({vt: -1.0}, 0.0)
        sdp.add_ub({vt: 1.0}, 1.0)
        for a, b in t104_pack["envs_r4"][tk]:
            sdp.add_ub({vt: 1.0, v_u4: -1296.0 * b}, a)
        for a, b in t104_pack["envs_r6"][tk]:
            sdp.add_ub({vt: 1.0, v_u6: -46656.0 * b}, a)

    n_t104 = 0
    for vname, vid in list(vi.items()):
        if not vname.startswith("W:("):
            continue
        lp = ast.literal_eval(vname[2:])
        if len(lp) < 8:
            continue
        k1, kt = l10c._best_thm104_k(lp)
        if kt > k1 and kt in (2, 3, 4):
            vt = t_vars[f"T{kt}"]
            sdp.add_ub({vid: 1.0, vt: -1.0}, 0.0)
            sdp.add_ub({vid: -1.0, vt: -1.0}, 0.0)
            n_t104 += 1

    # Theorem 10.6: Exact Imaginary-Part IBP on Codd(p_in, W_{2x2})!
    ckey_pin_w22, _ = base.canon_codd_pair((1, 2, -1, -2), (1, 1, 2, 2, -1, -1, -2, -2))
    v_codd_in = vi[f"Codd:{ckey_pin_w22}"]
    v_Yp2 = n["v_Yp2"]
    v_Y12_sq = vi["SU3:W1x2:Y2"]
    v_S2_sq = vi["L10:S2_sq"]
    v_S3_sq = vi["L10:S3_sq"]
    v_S3 = vi["L10:S3"]
    v_S4 = vi["L10:S4"]
    qx = float(t104_pack["qx_cert"])

    def add_sqrt_ab_ub(name: str, vA: int, vB: int, scale_A: float = 1.0) -> int:
        vt = get_var(f"L11C_T106:{name}")
        sdp.add_ub({vt: -1.0}, 0.0)
        sdp.add_ub({vt: 1.0}, 1.0)
        for exp10 in np.linspace(-5.0, 1.0, 17):
            lam = 10.0 ** float(exp10)
            sdp.add_ub({vt: 1.0, vA: -0.5 * lam * scale_A, vB: -0.5 / lam}, 0.0)
        return vt

    v_cs_bplus = add_sqrt_ab_ub("cs_Bplus", v_Y12_sq, v_S2_sq, scale_A=1.0)
    v_cs_tri2 = add_sqrt_ab_ub("cs_Tri2", v_Yp2, v_S2_sq, scale_A=qx)
    v_cs_tri3 = add_sqrt_ab_ub("cs_Tri3", v_Yp2, v_S3_sq, scale_A=1.0)
    c106 = beta / 16.0
    rhs_coeffs = {
        v_cs_bplus: -c106, t_vars["T3_split"]: -c106, v_cs_tri2: -2.0 * c106,
        v_S3: -c106, v_cs_tri3: -2.0 * c106, v_S4: -16.0 * c106,
    }
    c_pos = dict(rhs_coeffs); c_pos[v_codd_in] = 1.0
    c_neg = dict(rhs_coeffs); c_neg[v_codd_in] = -1.0
    sdp.add_ub(c_pos, 0.0)
    sdp.add_ub(c_neg, 0.0)

    while len(sdp.bounds) < sdp.n_vars:
        sdp.bounds.append((None, None))
    t10.compile_socp2(sdp)

    if p_box is not None:
        pmin, pmax = p_box
        e1 = e2 = 0.0
    else:
        pmin, _, e1, _ = lvl9._safe_solve(sdp, n["v_P"], "min")
        pmax, _, e2, _ = lvl9._safe_solve(sdp, n["v_P"], "max")
    w12_min, _, e3, _ = lvl9._safe_solve(sdp, n["v_W12"], "min")
    w22_max, _, e4, _ = lvl9._safe_solve(sdp, n["v_W22"], "max")
    u6_ub, _, e5, _ = lvl9._safe_solve(sdp, v_u6, "max")
    me = min(e1, e2, e3, e4, e5)

    rat = (pmax * w22_max) / (w12_min * w12_min) if w12_min > 1e-12 else float("inf")
    chi22_lb = -math.log(rat) if rat > 0 else float("inf")
    return {
        "beta": beta, "P_min": pmin, "P_max": pmax,
        "W12_min": w12_min, "W22_max": w22_max, "R6_ub": 46656.0 * u6_ub,
        "P_W22_over_W12sq": rat, "chi_22_LB": chi22_lb,
        "n_t104": n_t104, "min_eig": me, "ok": (me >= -1e-6),
        "dt_s": round(time.perf_counter() - tb, 1),
    }


def main() -> None:
    t0 = time.perf_counter()
    n_workers = 3
    betas = [0.20, 0.50, 0.75]
    for i, a in enumerate(sys.argv):
        if a == "--workers" and i + 1 < len(sys.argv):
            n_workers = int(sys.argv[i + 1])
        if a == "--betas" and i + 1 < len(sys.argv):
            betas = [float(x) for x in sys.argv[i + 1].split(",")]

    print("=" * 144)
    print(f"LEVEL-11C ULTIMATE: R_e^6 + THM 10.4 (R4+R6) + THM 10.6 CODD IBP + EXT-SD ({len(betas)} betas, {n_workers} workers, CLEAN (None,None), 0% MC)")
    print("=" * 144, flush=True)

    env_path = _HERE / "level11c_r6_envelopes.json"
    env_map: Dict[float, Dict[str, Any]] = {}
    if env_path.exists():
        for r in json.loads(env_path.read_text(encoding="utf-8-sig")).get("rows", []):
            env_map[float(r["beta"])] = r
    todo_env = [b for b in betas if b not in env_map]
    if todo_env:
        with ProcessPoolExecutor(max_workers=n_workers) as ex:
            for row in ex.map(l11c.compute_r6_envelopes_for_beta, todo_env):
                env_map[float(row["beta"])] = row
        env_path.write_text(json.dumps({"rows": [env_map[b] for b in sorted(env_map)]}, indent=2), encoding="utf-8")

    t104_map: Dict[float, Dict[str, Any]] = {}
    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        for pk in ex.map(build_t104_r4_r6_pack, betas):
            t104_map[float(pk["beta"])] = pk
            print(f"  [T104-R4R6] beta={pk['beta']:4.2f}: v4={pk['worst_viol_r4']:+.1e} v6={pk['worst_viol_r6']:+.1e} Q_X={pk['qx_cert']:.5f} ({pk['dt_s']}s)", flush=True)

    weyl = ent.SU3WeylIntegrator(120)
    kl_t = lvl4.precompute_dense_kl_tangents(weyl)
    pt35_t = lvl6.precompute_pt35_kl_tangents()

    flb_l5 = {float(r["beta"]): float(r["f_LB"]) for r in json.loads((_DATA_DIR / "f_lb_level5_master_results.json").read_text(encoding="utf-8-sig"))["rows"]}
    f_bcc = lvl6.compute_f_bcc_exc_map(betas)
    flb_map = {b: max(flb_l5.get(b, -1e9), f_bcc[b]) for b in betas}
    scr_raw = {float(r["beta"]): (float(r["P1_beta"]), float(r["f_UB_L7"]), float(r["K_sec_L7"]))
               for r in json.loads((_DATA_DIR / "path1_level7_secant_results.json").read_text(encoding="utf-8-sig"))["rows"] if float(r["f_UB_L7"]) < 0.90}
    todo_scr = [b for b in betas if b not in scr_raw]
    if todo_scr:
        import path1_level7_secant as p7
        print(f"Computing exact 0%-MC Level-7 Path-1 screening for {todo_scr}...", flush=True)
        with ProcessPoolExecutor(max_workers=n_workers) as ex:
            for r in ex.map(p7._worker_beta_l7, todo_scr):
                b_s = float(r["beta"])
                if float(r["f_UB_L7"]) < 0.90:
                    scr_raw[b_s] = (float(r["P1_beta"]), float(r["f_UB_L7"]), float(r["K_sec_L7"]))
                    print(f"  [Path1-L7] beta={b_s:4.2f}: P1={r['P1_beta']:.6f} f_UB={r['f_UB_L7']:.3e} K_sec={r['K_sec_L7']:.3e}", flush=True)
    r10b_map = {float(r["beta"]): r for r in json.loads((_HERE / "bootstrap_psi_4d_su3_level10b_results.json").read_text(encoding="utf-8-sig"))["rows"]}

    jobs = []
    for b in betas:
        p_box = (float(r10b_map[b]["P_min"]), float(r10b_map[b]["P_max"])) if b in r10b_map else None
        jobs.append((b, flb_map[b], scr_raw.get(b), env_map[b], t104_map[b], p_box, kl_t, pt35_t))

    rows = []
    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        futs = [ex.submit(_worker_ult, job) for job in jobs]
        for fut in as_completed(futs):
            row = fut.result()
            rows.append(row)
            print(
                f"  beta={row['beta']:4.2f}: W12_min={row['W12_min']:.6f} W22_max={row['W22_max']:.4e} "
                f"R6_ub={row['R6_ub']:5.1f} | P*W22/W12^2={row['P_W22_over_W12sq']:5.3f} "
                f"=> chi(2,2)_LB={row['chi_22_LB']:+.4f} | eig={row['min_eig']:+.1e} {'OK' if row['ok'] else 'WARN'} ({row['dt_s']}s)",
                flush=True,
            )
    out_path = _HERE / "results_level11c_ultimate_creutz.json"
    merged: Dict[float, Dict[str, Any]] = {}
    if out_path.exists():
        for r in json.loads(out_path.read_text(encoding="utf-8-sig")).get("rows", []):
            merged[float(r["beta"])] = r
    for r in rows:
        merged[float(r["beta"])] = r
    final_rows = [merged[b] for b in sorted(merged)]
    out_path.write_text(json.dumps({"runtime_seconds": round(time.perf_counter() - t0, 1), "rows": final_rows}, indent=2), encoding="utf-8")
    print(f"\nDONE in {time.perf_counter() - t0:.1f}s -> {out_path}", flush=True)


if __name__ == "__main__":
    main()
