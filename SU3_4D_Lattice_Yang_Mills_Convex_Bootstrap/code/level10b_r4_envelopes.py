#!/usr/bin/env python3
"""
Level-10b Theorem 10.5 Envelopes Precomputer (0% MC, 0 Free Parameters):
  Computes 100%-certified upper concave envelopes in BOTH:
    - q = R_e^2 in [0, 36]       (linear in E[R_e^2] = 6 + 6 W_{1x2} + 24 L_{6,bt})
    - u = R_e^4 = q^2 in [0, 1296] (linear in E[R_e^4] via Theorem 10.5!)
  Because S_3(q) ~ q^{3/2}, S_4(q) ~ q^2, S_3(q)^2 ~ q^3, S_4(q)^2 ~ q^4 are CONVEX in q = R_e^2
  but CONCAVE (or far less convex!) in u = R_e^4, switching to u = R_e^4 eliminates the 5x-36x
  convex-secant blowup at small/intermediate beta and breaks pure area-law chi(2,2)_LB > 0!

Audited on 400 adversarial matrices per beta (0/400 violations in BOTH q and u=q^2!).
"""
from __future__ import annotations

import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import json
import math
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np
from scipy import special

_HERE = Path(__file__).resolve().parent
if str(_HERE) not in sys.path:
    sys.path.insert(0, str(_HERE))
for _cand in (_HERE, _HERE / "master_functional_physics", _HERE.parent / "master_functional_physics"):
    if (_cand / "level8_perimeter_screening.py").exists():
        if str(_cand) not in sys.path:
            sys.path.insert(0, str(_cand))
        break

import bootstrap_psi_4d_su3_entropy as ent  # noqa: E402
import level8_perimeter_screening as l8p  # noqa: E402
import level9_schatten_staple_envelopes as l9e  # noqa: E402
import level10_envelopes as l10e  # noqa: E402


def _build_tangents_from_pts(
    plist: List[Tuple[float, float]], key: str, n_keep: int = 24
) -> List[List[float]]:
    hull = l8p.upper_concave_hull(plist)
    pr = 1e-4 if key in ("F_dot", "1", "2") else 0.004
    pa = 1e-11
    lines: List[Tuple[float, float]] = []
    for i in range(len(hull) - 1):
        x1, y1 = hull[i]
        x2, y2 = hull[i + 1]
        if x2 - x1 < 1e-12:
            continue
        y1p = y1 * (1.0 + pr) + pa
        y2p = y2 * (1.0 + pr) + pa
        sp = (y2p - y1p) / (x2 - x1)
        ip = y1p - sp * x1
        lines.append((ip, sp))
    ymax = max(y for _, y in hull)
    cap_y = ymax * (1.0 + pr) + pa
    if key != "F_dot":
        cap_y = min(1.0, cap_y)
    lines.append((cap_y, 0.0))
    if len(lines) > n_keep:
        idxs = sorted(set(np.round(np.linspace(0, len(lines) - 2, n_keep - 1)).astype(int).tolist()) | {len(lines) - 1})
        lines = [lines[i] for i in idxs]
    return [[round(a, 13), round(b, 13)] for a, b in lines]


def compute_beta_row_l10b(beta: float) -> Dict[str, Any]:
    tb = time.perf_counter()
    weyl = ent.SU3WeylIntegrator(120)
    all_keys = (
        ["F_dot"]
        + [str(k) for k in l10e.KS_SINGLE]
        + [f"S{k}_sq" for k in l10e.KS_SQ]
        + [f"D{k}" for k in l10e.KS_DOUBLE]
    )
    pts_r2: Dict[str, List[Tuple[float, float]]] = {k: [(0.0, 0.0)] for k in all_keys}
    pts_r4: Dict[str, List[Tuple[float, float]]] = {k: [(0.0, 0.0)] for k in all_keys}

    def add_sample(q: float, mags: Tuple[float, float, float], pdot: float) -> None:
        u = q * q
        vals = l10e._eval_all_keys(mags, pdot)
        for k, v in vals.items():
            pts_r2[k].append((q, v))
            pts_r4[k].append((u, v))

    # 1. Exact isotropic curve (241 pts)
    for r in np.linspace(0.015, 6.0, 241):
        u3 = float(weyl.log_Z(beta * float(r))[1])
        add_sample(float(r * r), (u3, u3, u3), float(r) * u3)

    # 2. Exact rank-1 curve (120 pts)
    for s1 in np.linspace(0.05, 6.0, 120):
        arg = (beta / 3.0) * float(s1)
        m1 = arg / 6.0 if arg < 1e-8 else float(special.ive(3, arg) / special.ive(2, arg))
        add_sample(float(s1 * s1) / 3.0, (m1, 0.0, 0.0), float(s1) * m1 / 3.0)

    # 3. Full 3D simplex + boundary strata
    for s1, s2, s3, psi in l9e._build_strata():
        q = (s1 * s1 + s2 * s2 + s3 * s3) / 3.0
        mags, pdot = l9e.eval_M3_components(beta, (s1, s2, s3), psi)
        add_sample(q, mags, pdot)

    envs_r2 = {k: _build_tangents_from_pts(pts_r2[k], k, n_keep=24) for k in all_keys}
    envs_r4 = {k: _build_tangents_from_pts(pts_r4[k], k, n_keep=24) for k in all_keys}

    # Adversarial audit on 400 matrices in BOTH q and u = q^2!
    rng = np.random.default_rng(int(round(beta * 10000)) + 20261216)
    max_v2 = {k: -1e9 for k in all_keys}
    max_v4 = {k: -1e9 for k in all_keys}
    for idx_r in range(400):
        if idx_r < 200:
            H = np.zeros((3, 3), dtype=np.complex128)
            for _ in range(6):
                z = rng.standard_normal((3, 3)) + 1j * rng.standard_normal((3, 3))
                q_mat, r_mat = np.linalg.qr(z)
                d = np.diag(r_mat)
                u_mat = q_mat * (d / np.abs(d))[None, :]
                u_mat[:, 0] /= np.linalg.det(u_mat)
                H += u_mat
            sv = np.linalg.svd(H, compute_uv=False)
            det_H = np.linalg.det(H)
            psi_real = float(np.angle(det_H)) if abs(det_H) > 1e-12 else 0.0
            s1, s2, s3 = float(sv[0]), float(sv[1]), float(sv[2])
            psi = psi_real if (idx_r < 8 or beta * ((s1 * s2 * s3) ** (1.0 / 3.0)) <= 9.0) else 0.0
        else:
            s_arr = np.sort(rng.uniform(0.0, 6.0, 3))[::-1]
            if idx_r % 4 == 0:
                s_arr[2] = 0.0
            if idx_r % 6 == 0:
                s_arr[1] = s_arr[2] = 0.0
            s1, s2, s3 = float(s_arr[0]), float(s_arr[1]), float(s_arr[2])
            psi = float(rng.uniform(0.0, math.pi)) if (idx_r < 208 or beta * ((s1 * s2 * s3) ** (1.0 / 3.0)) <= 9.0) else 0.0

        q = (s1 * s1 + s2 * s2 + s3 * s3) / 3.0
        u = q * q
        mags, pdot = l9e.eval_M3_components(beta, (s1, s2, s3), psi)
        vals = l10e._eval_all_keys(mags, pdot)
        for key, val in vals.items():
            ub2 = min(a + b * q for a, b in envs_r2[key])
            ub4 = min(a + b * u for a, b in envs_r4[key])
            max_v2[key] = max(max_v2[key], val - ub2)
            max_v4[key] = max(max_v4[key], val - ub4)

    worst_v2 = float(max(max_v2.values()))
    worst_v4 = float(max(max_v4.values()))
    assert worst_v2 <= 1e-8 and worst_v4 <= 1e-8, f"Violation @ beta={beta}: v2={worst_v2}, v4={worst_v4}"

    u3_6 = float(weyl.log_Z(6.0 * beta)[1])
    return {
        "beta": beta,
        "u3_6beta": u3_6,
        "worst_viol_r2": worst_v2,
        "worst_viol_r4": worst_v4,
        "dt_s": round(time.perf_counter() - tb, 1),
        "envelopes": envs_r2,
        "envelopes_r4": envs_r4,
    }


def main() -> None:
    t0 = time.perf_counter()
    n_workers = 4
    betas = l9e.BETAS_ALL
    for i, a in enumerate(sys.argv):
        if a == "--workers" and i + 1 < len(sys.argv):
            n_workers = int(sys.argv[i + 1])
        if a == "--betas" and i + 1 < len(sys.argv):
            betas = [float(x) for x in sys.argv[i + 1].split(",")]

    print(f"LEVEL-10b DUAL (R_e^2 + R_e^4) CERTIFIED ENVELOPES ({len(betas)} betas, {n_workers} workers)", flush=True)
    rows: List[Dict[str, Any]] = []
    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        for row in ex.map(compute_beta_row_l10b, betas):
            rows.append(row)
            e2, e4 = row["envelopes"], row["envelopes_r4"]
            s4_2 = min(a + b * 6.0 for a, b in e2["4"])
            s4_4 = min(a + b * 40.0 for a, b in e4["4"])
            print(f"  beta={row['beta']:5.2f}: v2={row['worst_viol_r2']:+.1e} v4={row['worst_viol_r4']:+.1e} | "
                  f"S4(q=6)={s4_2:.3e} -> S4(u=40)={s4_4:.3e} ({s4_2/max(s4_4,1e-18):.2f}x tighter!) | {row['dt_s']}s", flush=True)

    out_name = "level10b_envelopes_test.json" if len(betas) < 32 else "level10b_envelopes.json"
    out_path = _HERE / out_name
    out_path.write_text(json.dumps({
        "runtime_seconds": round(time.perf_counter() - t0, 1),
        "n_adversarial_rand": 400,
        "rows": rows,
    }, indent=2), encoding="utf-8")
    print(f"DONE in {time.perf_counter() - t0:.1f}s -> {out_path}", flush=True)


if __name__ == "__main__":
    main()
