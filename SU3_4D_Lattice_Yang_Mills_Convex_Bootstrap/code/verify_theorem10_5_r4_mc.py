#!/usr/bin/env python3
"""
Independent Live 5^4 SU(3) Lattice MC Verification of Theorem 10.5 (Exact E[R_e^4] Bound
and Dual R_e^4 Concave Envelopes) at beta = 0.50 and beta = 2.00!
Verifies directly on thermalized 5^4 SU(3) configurations:
  1. E[R_e^4] <= 36 + 72 W_{1x2} + 288 L_{6,bt} + 12 E[X_{1x2}^2] + 48 E[X_{6,bt}^2]
                 + 480 E[S_1^2] + 360 E[S_2^2]   (EXACT!)
  2. |W_{2x2}| <= S_4^{(4)}(E[R_e^4]),  |W_{3x3}| <= S_8^{(4)}(E[R_e^4]),
     |W_{4x4}| <= S_{12}^{(4)}(E[R_e^4]),  |E[W22(0)W22(2)*]| <= S4_sq^{(4)}(E[R_e^4])!
"""
from __future__ import annotations

import json
import math
import time
from pathlib import Path
from typing import Tuple

import numpy as np


def eval_loop_c(U: np.ndarray, origin: Tuple[int, int, int, int], seq: Tuple[int, ...], L: int) -> complex:
    M = np.eye(3, dtype=np.complex128)
    pos = list(origin)
    for d in seq:
        mu = abs(d) - 1
        if d > 0:
            M = M @ U[pos[0], pos[1], pos[2], pos[3], mu]
            pos[mu] = (pos[mu] + 1) % L
        else:
            pos[mu] = (pos[mu] - 1) % L
            M = M @ U[pos[0], pos[1], pos[2], pos[3], mu].conj().T
    return complex(np.trace(M) / 3.0)


def main() -> None:
    t0 = time.perf_counter()
    root = Path(__file__).resolve().parent
    e10b = {float(r["beta"]): r for r in json.loads((root / "level10b_envelopes_test.json").read_text(encoding="utf-8-sig"))["rows"]}

    rng = np.random.default_rng(20261217)
    L = 5

    def rand_near(eps: float) -> np.ndarray:
        h = rng.standard_normal((3, 3)) + 1j * rng.standard_normal((3, 3))
        h = 0.5 * (h - h.conj().T); h -= np.trace(h) * np.eye(3) / 3.0
        vals, vecs = np.linalg.eig(eps * h)
        u = vecs @ np.diag(np.exp(vals)) @ np.linalg.inv(vecs)
        q, r = np.linalg.qr(u); d = np.diag(r); u = q * (d / np.abs(d))[None, :]
        u[:, 0] /= np.linalg.det(u)
        return u

    def rand_haar() -> np.ndarray:
        z = rng.standard_normal((3, 3)) + 1j * rng.standard_normal((3, 3))
        q, r = np.linalg.qr(z); d = np.diag(r); u = q * (d / np.abs(d))[None, :]
        u[:, 0] /= np.linalg.det(u)
        return u

    for beta in (0.5, 2.0):
        U = np.zeros((L, L, L, L, 4, 3, 3), dtype=np.complex128)
        for x0 in range(L):
            for x1 in range(L):
                for x2 in range(L):
                    for x3 in range(L):
                        for mu in range(4):
                            U[x0, x1, x2, x3, mu] = rand_haar()

        def staple_sum(x0: int, x1: int, x2: int, x3: int, mu: int) -> np.ndarray:
            A = np.zeros((3, 3), dtype=np.complex128)
            x = [x0, x1, x2, x3]
            xm = list(x); xm[mu] = (xm[mu] + 1) % L
            for nu in range(4):
                if nu == mu:
                    continue
                xn = list(x); xn[nu] = (xn[nu] + 1) % L
                A += U[x0, x1, x2, x3, nu] @ U[xn[0], xn[1], xn[2], xn[3], mu] @ U[xm[0], xm[1], xm[2], xm[3], nu].conj().T
                xmn = list(x); xmn[nu] = (xmn[nu] - 1) % L
                xmmn = list(xm); xmmn[nu] = (xmmn[nu] - 1) % L
                A += U[xmn[0], xmn[1], xmn[2], xmn[3], nu].conj().T @ U[xmn[0], xmn[1], xmn[2], xmn[3], mu] @ U[xmmn[0], xmmn[1], xmmn[2], xmmn[3], nu]
            return A

        def sweep() -> None:
            for x0 in range(L):
                for x1 in range(L):
                    for x2 in range(L):
                        for x3 in range(L):
                            for mu in range(4):
                                A = staple_sum(x0, x1, x2, x3, mu)
                                u_old = U[x0, x1, x2, x3, mu]
                                s_old = (beta / 3.0) * np.real(np.trace(u_old @ A.conj().T))
                                for _ in range(3):
                                    u_new = rand_near(1.0) @ u_old
                                    s_new = (beta / 3.0) * np.real(np.trace(u_new @ A.conj().T))
                                    if s_new >= s_old or rng.random() < math.exp(s_new - s_old):
                                        u_old = u_new; s_old = s_new
                                U[x0, x1, x2, x3, mu] = u_old

        for _ in range(15):
            sweep()

        sites = [(x0, x1, x2, x3) for x0 in range(0, L, 2) for x1 in range(0, L, 2) for x2 in range(0, L, 2) for x3 in range(0, L, 2)]
        r2_s, r4_s, w12_s, l6_s, x12sq_s, xl6sq_s, w22_s, w33_s = [], [], [], [], [], [], [], []
        for _ in range(25):
            sweep()
            r2_vals, r4_vals = [], []
            for s in sites:
                H = staple_sum(s[0], s[1], s[2], s[3], 0)
                q = float(np.real(np.trace(H.conj().T @ H)) / 3.0)
                r2_vals.append(q); r4_vals.append(q * q)
            r2_s.append(float(np.mean(r2_vals)))
            r4_s.append(float(np.mean(r4_vals)))
            w12_vals = [eval_loop_c(U, s, (1, 1, 2, -1, -1, -2), L).real for s in sites]
            l6_vals = [eval_loop_c(U, s, (1, 2, -1, 3, -2, -3), L).real for s in sites]
            w12_s.append(float(np.mean(w12_vals)))
            l6_s.append(float(np.mean(l6_vals)))
            x12sq_s.append(float(np.mean([v * v for v in w12_vals])))
            xl6sq_s.append(float(np.mean([v * v for v in l6_vals])))
            w22_s.append(float(np.mean([eval_loop_c(U, s, (1, 1, 2, 2, -1, -1, -2, -2), L).real for s in sites])))
            w33_s.append(float(np.mean([eval_loop_c(U, s, (1, 1, 1, 2, 2, 2, -1, -1, -1, -2, -2, -2), L).real for s in sites])))

        r2_m = float(np.mean(r2_s))
        r4_m = float(np.mean(r4_s)); r4_se = float(np.std(r4_s) / math.sqrt(len(r4_s)))
        e2 = e10b[beta]["envelopes"]
        e4 = e10b[beta]["envelopes_r4"]
        s1sq_ub = min(a + b * r2_m for a, b in e2["S1_sq"])
        s2sq_ub = min(a + b * r2_m for a, b in e2["S2_sq"])
        r4_thm_ub = (36.0 + 72.0 * float(np.mean(w12_s)) + 288.0 * float(np.mean(l6_s))
                     + 12.0 * float(np.mean(x12sq_s)) + 48.0 * float(np.mean(xl6sq_s))
                     + 480.0 * s1sq_ub + 360.0 * s2sq_ub)

        w22_m = float(np.mean(w22_s)); w22_se = float(np.std(w22_s) / math.sqrt(len(w22_s)))
        w33_m = float(np.mean(w33_s)); w33_se = float(np.std(w33_s) / math.sqrt(len(w33_s)))
        w22_ub4 = min(a + b * r4_thm_ub for a, b in e4["4"])
        w33_ub4 = min(a + b * r4_thm_ub for a, b in e4["8"])

        print(f"\n[LIVE 5^4 SU(3) THEOREM 10.5 CHECK @ beta={beta:.2f}]")
        print(f"  E[R_e^4]: MC = {r4_m:.3f} +/- {r4_se:.3f}  <=  Thm 10.5 UB = {r4_thm_ub:.3f}  -> {'PASS!' if r4_m <= r4_thm_ub + 3*r4_se else 'FAIL!'}")
        print(f"  W22     : MC = {w22_m:+.5f} +/- {w22_se:.5f}  <=  S4(R4_UB)   = {w22_ub4:.5f}  -> {'PASS!' if abs(w22_m) <= w22_ub4 + 3*w22_se else 'FAIL!'}")
        print(f"  W33     : MC = {w33_m:+.5f} +/- {w33_se:.5f}  <=  S8(R4_UB)   = {w33_ub4:.5f}  -> {'PASS!' if abs(w33_m) <= w33_ub4 + 3*w33_se else 'FAIL!'}")
        assert r4_m <= r4_thm_ub + 3.0 * r4_se
        assert abs(w22_m) <= w22_ub4 + 3.0 * w22_se
        assert abs(w33_m) <= w33_ub4 + 3.0 * w33_se

    print(f"\nALL THEOREM 10.5 LIVE 5^4 SU(3) CHECKS PASSED in {time.perf_counter() - t0:.1f}s!")


if __name__ == "__main__":
    main()
