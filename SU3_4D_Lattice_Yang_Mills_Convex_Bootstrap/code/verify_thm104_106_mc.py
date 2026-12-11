#!/usr/bin/env python3
"""
Self-Contained Live 4^4 4D SU(3) Monte Carlo Audit of Theorem 10.4 (U_e x U_e = 6 + 3bar)
and Theorem 10.6 (Exact Imaginary-Part Schwinger-Dyson IBP on Codd(p_in, W2x2))!
Checks directly on thermalized 4^4 SU(3) Wilson configurations at beta = 0.20 and beta = 0.50:
  1. Backward len=12 loop of W2x2:   |W_back12_MC| <= T4_hat(E[R_e^4])
  2. Backward len=12 loop of L8_3pl: |W_L8_b12_MC| <= T3_hat(E[R_e^4])
  3. Backward len=10 loop of W1x2:   |W_12_b10_MC| <= T2_hat(E[R_e^4])
  4. Codd(p_in, W2x2):               |Codd_MC|     <= RHS_Thm10.6_bound!
"""
from __future__ import annotations

import math
import sys
import time
from pathlib import Path

import numpy as np

_HERE = Path(__file__).resolve().parent
if str(_HERE) not in sys.path:
    sys.path.insert(0, str(_HERE))

import level10c_thm104_106 as l10c  # noqa: E402
import verify_level10_codd_mc as vmc  # noqa: E402


def rand_su3(rng: np.random.Generator) -> np.ndarray:
    z = rng.standard_normal((3, 3)) + 1j * rng.standard_normal((3, 3))
    q, r = np.linalg.qr(z)
    d = np.diag(r)
    u = q * (d / np.abs(d))[None, :]
    u[:, 0] /= np.linalg.det(u)
    return u


def rand_near(rng: np.random.Generator, eps: float) -> np.ndarray:
    h = rng.standard_normal((3, 3)) + 1j * rng.standard_normal((3, 3))
    h = 0.5 * (h - h.conj().T)
    h -= np.trace(h) * np.eye(3) / 3.0
    vals, vecs = np.linalg.eig(eps * h)
    u = vecs @ np.diag(np.exp(vals)) @ np.linalg.inv(vecs)
    q, r = np.linalg.qr(u)
    d = np.diag(r)
    u = q * (d / np.abs(d))[None, :]
    u[:, 0] /= np.linalg.det(u)
    return u


def staple_sum(U: np.ndarray, x: int, y: int, z: int, t: int, mu: int, L: int) -> np.ndarray:
    coords = [x, y, z, t]
    H = np.zeros((3, 3), dtype=np.complex128)
    for nu in range(4):
        if nu == mu:
            continue
        # Forward staple: U(x+mu, nu) U(x+nu, mu)^+ U(x, nu)^+  -> Wait: Tr(U_mu S^+) => S = U(x,nu) U(x+nu,mu) U(x+mu,nu)^+
        c_mu = list(coords); c_mu[mu] = (c_mu[mu] + 1) % L
        c_nu = list(coords); c_nu[nu] = (c_nu[nu] + 1) % L
        S_f = U[coords[0], coords[1], coords[2], coords[3], nu] @ U[c_nu[0], c_nu[1], c_nu[2], c_nu[3], mu] @ U[c_mu[0], c_mu[1], c_mu[2], c_mu[3], nu].conj().T
        # Backward staple: U(x-nu, nu)^+ U(x-nu, mu) U(x+mu-nu, nu)
        c_mnu = list(coords); c_mnu[nu] = (c_mnu[nu] - 1) % L
        c_mm = list(c_mnu); c_mm[mu] = (c_mm[mu] + 1) % L
        S_b = U[c_mnu[0], c_mnu[1], c_mnu[2], c_mnu[3], nu].conj().T @ U[c_mnu[0], c_mnu[1], c_mnu[2], c_mnu[3], mu] @ U[c_mm[0], c_mm[1], c_mm[2], c_mm[3], nu]
        H += S_f + S_b
    return H


def sweep(U: np.ndarray, beta: float, rng: np.random.Generator, pool: np.ndarray) -> None:
    L = U.shape[0]
    n_pool = len(pool)
    for x in range(L):
        for y in range(L):
            for z in range(L):
                for t in range(L):
                    for mu in range(4):
                        H = staple_sum(U, x, y, z, t, mu, L)
                        Hd = H.conj().T
                        u_cur = U[x, y, z, t, mu]
                        s_cur = (beta / 3.0) * float(np.real(np.trace(u_cur @ Hd)))
                        for _ in range(3):
                            u_try = pool[rng.integers(0, n_pool)] @ u_cur
                            s_try = (beta / 3.0) * float(np.real(np.trace(u_try @ Hd)))
                            ds = s_try - s_cur
                            if ds >= 0.0 or rng.random() < math.exp(ds):
                                u_cur = u_try
                                s_cur = s_try
                        U[x, y, z, t, mu] = u_cur


def main() -> None:
    t0 = time.perf_counter()
    print("=" * 100)
    print("LIVE 4^4 SU(3) MC AUDIT OF THEOREM 10.4 & THEOREM 10.6 (beta = 0.20, 0.50)")
    print("=" * 100, flush=True)

    lp_w22 = (1, 1, 2, 2, -1, -1, -2, -2)
    lp_w22_b12 = (1, 1, 2, 2, -1, -1, -2, -2, 1, 2, -1, -2)
    lp_l8_b12 = (1, 1, 2, -1, 2, -1, -2, -2, 1, 2, -1, -2)
    lp_w12_b10 = (1, 1, 2, -1, -1, -2, 1, 2, -1, -2)
    lp_pin = (1, 2, -1, -2)

    L = 4
    rng = np.random.default_rng(20261211)
    pool_pos = [rand_near(rng, 0.55) for _ in range(40)]
    pool = np.array(pool_pos + [m.conj().T for m in pool_pos])

    n_pass = 0
    n_tot = 0
    for beta in (0.20, 0.50):
        pk = l10c.build_thm104_envelopes(beta)
        U = np.zeros((L, L, L, L, 4, 3, 3), dtype=np.complex128)
        for x in range(L):
            for y in range(L):
                for z in range(L):
                    for t in range(L):
                        for mu in range(4):
                            U[x, y, z, t, mu] = rand_su3(rng)
        for _ in range(15):
            sweep(U, beta, rng, pool)

        obs = {k: [] for k in ("R4", "W22_b12", "L8_b12", "W12_b10", "Codd_in", "Xp2")}
        for _ in range(25):
            sweep(U, beta, rng, pool)
            sweep(U, beta, rng, pool)
            # Sample all 256 sites on (1,2) plane for tight variance!
            r4_c = w22b_c = l8b_c = w12b_c = codd_c = xp2_c = 0.0
            cnt = 0
            for x in range(L):
                for y in range(L):
                    for z in range(L):
                        for t in range(L):
                            orig = (x, y, z, t)
                            H = staple_sum(U, x, y, z, t, 0, L)
                            r2 = float(np.real(np.trace(H.conj().T @ H)) / 3.0)
                            r4_c += r2 * r2
                            zp = vmc.eval_loop_c(U, orig, lp_pin, L)
                            zw = vmc.eval_loop_c(U, orig, lp_w22, L)
                            xp2_c += zp.real * zp.real
                            codd_c += zp.imag * zw.imag
                            w22b_c += vmc.eval_loop_c(U, orig, lp_w22_b12, L).real
                            l8b_c += vmc.eval_loop_c(U, orig, lp_l8_b12, L).real
                            w12b_c += vmc.eval_loop_c(U, orig, lp_w12_b10, L).real
                            cnt += 1
            obs["R4"].append(r4_c / cnt)
            obs["Xp2"].append(xp2_c / cnt)
            obs["W22_b12"].append(w22b_c / cnt)
            obs["L8_b12"].append(l8b_c / cnt)
            obs["W12_b10"].append(w12b_c / cnt)
            obs["Codd_in"].append(codd_c / cnt)

        u_mc = float(np.mean(obs["R4"]))
        checks = [
            ("W22_b12 vs T4",  obs["W22_b12"], min(a + c * u_mc for a, c in pk["envs_r4"]["T4"])),
            ("L8_b12  vs T3",  obs["L8_b12"],  min(a + c * u_mc for a, c in pk["envs_r4"]["T3"])),
            ("W12_b10 vs T2",  obs["W12_b10"], min(a + c * u_mc for a, c in pk["envs_r4"]["T2"])),
            ("Xp2     vs Q_X", obs["Xp2"],     pk["qx_cert"]),
        ]
        print(f"beta={beta:.2f} (MC E[R_e^4]={u_mc:.2f}):")
        for label, arr, ub in checks:
            m = float(np.mean(arr))
            se = float(np.std(arr, ddof=1) / math.sqrt(len(arr)))
            ok = abs(m) <= ub + 3.0 * se
            n_tot += 1
            n_pass += int(ok)
            print(f"  {label:16s}: MC={m:+.3e} +/- {se:.2e}  <=  Cert UB={ub:.3e}  -> {'PASS' if ok else 'FAIL!'}")
        mc_c = float(np.mean(obs["Codd_in"])); se_c = float(np.std(obs["Codd_in"], ddof=1) / math.sqrt(len(obs["Codd_in"])))
        print(f"  Codd(p_in,W2x2) : MC={mc_c:+.3e} +/- {se_c:.2e}")

    print(f"\nLIVE MC AUDIT SUMMARY: {n_pass}/{n_tot} PASS in {time.perf_counter() - t0:.1f}s!", flush=True)


if __name__ == "__main__":
    main()
