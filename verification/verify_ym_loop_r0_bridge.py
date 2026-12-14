#!/usr/bin/env python3
"""
Deterministic Verification & Macro Generator for the 4D SU(3) Loop-Space,
Quark-Decoupling Anchor, Anti-Screening Sign-Flip, and Physical UV-Floor
(r_0 = 2 l_P) Audit in Chapter 3 of Unified Phase Dynamics.

Run with: python -I -W error::RuntimeWarning verify_ym_loop_r0_bridge.py
Generates: ../numbers_ym_loop_r0.tex and ym_loop_r0_results.json
"""
import json
import math
import pathlib
import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import eigh
from scipy.optimize import brentq, minimize_scalar

SCRIPT_DIR = pathlib.Path(__file__).resolve().parent
OUT_TEX = SCRIPT_DIR.parent / "numbers_ym_loop_r0.tex"
OUT_JSON = SCRIPT_DIR / "ym_loop_r0_results.json"

# Fundamental constants (CODATA 2018 & PDG 2024)
HBAR = 1.054571817e-34
C = 2.99792458e8
G = 6.67430e-11
GEV_J = 1.602176634e-10
HBAR_C_GEV_M = (HBAR * C) / GEV_J

L_P = math.sqrt(HBAR * G / C**3)
R_0 = 2.0 * L_P
M_PL = math.sqrt(HBAR * C / G) * (C**2 / GEV_J)
MU_R0 = HBAR_C_GEV_M / R_0
M_UV = math.sqrt(48.0) * M_PL

M_Z, M_B, M_C = 91.1880, 4.183, 1.273
ALPHA_MZ = 0.1180
LAMBDA0_CENTRAL, LAMBDA0_ERR = 0.250, 0.015  # FLAG 2024 pure SU(3) (GeV)


def fmt_sci_tex(val: float, digits: int = 2) -> str:
    if val == 0.0:
        return "0"
    sign = "-" if val < 0 else ""
    av = abs(val)
    exp = int(math.floor(math.log10(av)))
    mant = av / (10.0 ** exp)
    if round(mant, digits) >= 10.0:
        mant /= 10.0
        exp += 1
    return f"{sign}{mant:.{digits}f} \\times 10^{{{exp}}}"


def beta_3l(nf: int):
    B0 = (33.0 - 2.0 * nf) / 12.0
    B1 = (153.0 - 19.0 * nf) / 24.0
    B2 = (2857.0 - (5033.0 / 9.0) * nf + (325.0 / 27.0) * nf**2) / 128.0
    return B0, B1, B2


def run_3l(a0: float, m0: float, m1: float, nf: int) -> float:
    B0, B1, B2 = beta_3l(nf)
    sol = solve_ivp(
        lambda _t, y: [
            -2.0 * math.pi * (B0 * (y[0] / math.pi) ** 2 + B1 * (y[0] / math.pi) ** 3 + B2 * (y[0] / math.pi) ** 4)
        ],
        (0.0, math.log(m1 / m0)),
        [a0],
        method="DOP853",
        rtol=1e-12,
        atol=1e-14,
    )
    return float(sol.y[0, -1])


def lam_pdg(mu: float, alpha_s: float, nf: int) -> float:
    mu_hi = max(1e8, 1e6 * mu)
    a_hi = run_3l(alpha_s, mu, mu_hi, nf)
    b0 = 11.0 - 2.0 * nf / 3.0
    b1 = 102.0 - 38.0 * nf / 3.0
    return mu_hi * ((b0 * a_hi / (4.0 * math.pi)) ** (-b1 / (2.0 * b0**2))) * math.exp(-2.0 * math.pi / (b0 * a_hi))


def main() -> None:
    # 1. Quark-sector 3-loop decoupling (PDG 2024)
    a_mb5 = run_3l(ALPHA_MZ, M_Z, M_B, 5)
    a_mb4 = a_mb5 * (1.0 + (11.0 / 72.0) * (a_mb5 / math.pi) ** 2)
    a_mc4 = run_3l(a_mb4, M_B, M_C, 4)
    a_mc3 = a_mc4 * (1.0 + (11.0 / 72.0) * (a_mc4 / math.pi) ** 2)
    L5 = lam_pdg(M_Z, ALPHA_MZ, 5)
    L4 = lam_pdg(M_B, a_mb4, 4)
    L3 = lam_pdg(M_C, a_mc3, 3)

    # 2. Pure SU(3) UV floor r_0 = 2 l_P and master-functional scale M_UV = sqrt(48) M_Pl
    def solve_pure(L0: float):
        b0, b1 = 11.0, 102.0
        a_r0 = brentq(
            lambda a: MU_R0 * ((b0 * a / (4.0 * math.pi)) ** (-b1 / (2.0 * b0**2))) * math.exp(-2.0 * math.pi / (b0 * a))
            - L0,
            1e-4,
            0.05,
        )
        b_r0 = 3.0 / (2.0 * math.pi * a_r0)
        a_uv = run_3l(a_r0, MU_R0, M_UV, 0)
        b_uv = 3.0 / (2.0 * math.pi * a_uv)
        mu_p = math.exp(
            brentq(lambda lm: 3.0 / (2.0 * math.pi * run_3l(a_r0, MU_R0, math.exp(lm), 0)) - 34.34, math.log(1e10), math.log(MU_R0))
        )
        mu_6 = math.exp(
            brentq(lambda lm: 3.0 / (2.0 * math.pi * run_3l(a_r0, MU_R0, math.exp(lm), 0)) - 6.0, math.log(1.0), math.log(1e5))
        )
        mu_kp = math.exp(
            brentq(lambda lm: 3.0 / (2.0 * math.pi * run_3l(a_r0, MU_R0, math.exp(lm), 0)) - 1.252, math.log(L0 * 1.4), math.log(5.0))
        )
        return dict(
            a_r0=a_r0,
            b_r0=b_r0,
            a_uv=a_uv,
            b_uv=b_uv,
            k_p=math.log(MU_R0 / mu_p) / math.log(2.0),
            k_6=math.log(MU_R0 / mu_6) / math.log(2.0),
            k_kp=math.log(MU_R0 / mu_kp) / math.log(2.0),
            S_vort=1.5 * b_r0,
            e_vort=math.exp(-1.5 * b_r0),
        )

    uv_c = solve_pure(LAMBDA0_CENTRAL)
    uv_lo = solve_pure(LAMBDA0_CENTRAL - LAMBDA0_ERR)
    uv_hi = solve_pure(LAMBDA0_CENTRAL + LAMBDA0_ERR)
    b_uv_err = 0.5 * abs(uv_lo["b_uv"] - uv_hi["b_uv"])
    b_r0_err = 0.5 * abs(uv_lo["b_r0"] - uv_hi["b_r0"])

    # Anti-screening a_2 shift M_UV -> r_0 and Peierls UV-cell ceiling (beta(r_0) >= 34.34)
    delta_beta_a2 = -(33.0 / (4.0 * math.pi**2)) * math.log(M_UV / MU_R0)
    beta_em_flip = math.sqrt(8.0 / 3.0)
    a_peierls = 3.0 / (2.0 * math.pi * 34.34)
    L0_peierls = MU_R0 * ((11.0 * a_peierls / (4.0 * math.pi)) ** (-102.0 / 242.0)) * math.exp(-2.0 * math.pi / (11.0 * a_peierls))
    Delta_peierls_ceil = 3.405 * 1.927 * L0_peierls

    # Single-link 4D SU(3) Dobrushin uniqueness bound (analytical oscillation + fixed-seed Haar TV)
    beta_dob_osc = 1.5 * math.atanh(1.0 / 18.0)
    rng = np.random.default_rng(20261213)
    z = (rng.normal(size=(40000, 3, 3)) + 1j * rng.normal(size=(40000, 3, 3))) / math.sqrt(2.0)
    q, r = np.linalg.qr(z)
    d = np.diagonal(r, axis1=-2, axis2=-1)
    u = q * (d / np.abs(d))[:, np.newaxis, :]
    u = u * (np.linalg.det(u) ** (-1.0 / 3.0))[:, np.newaxis, np.newaxis]
    ReTr_U = np.real(np.trace(u, axis1=-2, axis2=-1))
    ReTr_UdV = -2.0 * (np.real(u[:, 0, 0]) + np.real(u[:, 1, 1]))

    def tv1(beta: float, h_bg: float) -> float:
        s0 = (beta / 3.0) * (h_bg + 1.0) * ReTr_U
        s1 = s0 + (beta / 3.0) * ReTr_UdV
        w0 = np.exp(s0 - np.max(s0)); w0 /= np.sum(w0)
        w1 = np.exp(s1 - np.max(s1)); w1 /= np.sum(w1)
        return 0.5 * float(np.sum(np.abs(w0 - w1)))

    beta_dob_haar = min(
        brentq(lambda b: 18.0 * tv1(b, 0.0) - 1.0, 0.05, 1.5),
        brentq(lambda b: 18.0 * tv1(b, 5.0) - 1.0, 0.05, 1.5),
    )

    # 3. Loop-space Gross-Ooguri transition, OS2 Hankel violation of classical catenoid, & NG/Luescher bracket
    u_max = float(minimize_scalar(lambda x: -2.0 * x / math.cosh(x), bounds=(0.5, 2.0), method="bounded").x)
    tau_max_R = 2.0 * u_max / math.cosh(u_max)
    u_go = brentq(lambda x: (x + math.sinh(x) * math.cosh(x)) / (math.cosh(x) ** 2) - 1.0, 0.1, u_max)
    tau_go_R = 2.0 * u_go / math.cosh(u_go)

    def c_go(tau_r: float) -> float:
        if tau_r >= tau_go_R:
            return 0.0
        uv = brentq(lambda x: 2.0 * x / math.cosh(x) - tau_r, 1e-9, u_max)
        acat = (uv + math.sinh(uv) * math.cosh(uv)) / (math.cosh(uv) ** 2)
        return math.exp(-4.0 * math.pi * acat) - math.exp(-4.0 * math.pi)

    tg = np.linspace(0.15, 0.95, 10)
    eig_go = np.linalg.eigvalsh(np.array([[c_go(ti + tj) for tj in tg] for ti in tg]))
    go_min_eig = float(eig_go[0])
    go_neg_cnt = int(np.sum(eig_go < -1e-12))

    def radial_ev0(shift: float) -> float:
        N, xmax = 600, 10.0
        h = xmax / N
        x = (np.arange(N) + 0.5) * h
        d0 = np.full(N, 2.0 / h**2) + x**2 + shift
        d0[0] = 1.0 / h**2 + x[0] ** 2 + shift
        H = np.diag(d0) + np.diag(np.full(N - 1, -1.0 / h**2), 1) + np.diag(np.full(N - 1, -1.0 / h**2), -1)
        return float(eigh(H, subset_by_index=[0, 0], eigvals_only=True)[0])

    r_lu2 = math.sqrt(4.0 * math.pi * radial_ev0(-2.0 / 6.0))
    r_ng2 = math.sqrt(4.0 * math.pi * radial_ev0(0.0))
    r_ngo = math.sqrt(4.5 * math.pi * radial_ev0(0.0))
    sqrt_sig = 1.927 * LAMBDA0_CENTRAL
    d_lo = r_lu2 * sqrt_sig
    d_lat = 3.405 * sqrt_sig
    d_ng2 = r_ng2 * sqrt_sig
    d_ngo = r_ngo * sqrt_sig
    uv_supp4 = (d_lat / MU_R0) ** 4

    macros = [
        ("YmQuarkLamFive", f"{L5 * 1e3:.1f}"),
        ("YmQuarkLamFour", f"{L4 * 1e3:.1f}"),
        ("YmQuarkLamThree", f"{L3 * 1e3:.1f}"),
        ("YmQuarkBetaMuv", f"{uv_c['b_uv']:.2f}"),
        ("YmQuarkBetaMuvErr", f"{b_uv_err:.2f}"),
        ("YmQuarkDeltaBetaATwo", f"{delta_beta_a2:.2f}"),
        ("YmQuarkAlphaRZero", f"{uv_c['a_r0']:.5f}"),
        ("YmQuarkBetaRZero", f"{uv_c['b_r0']:.2f}"),
        ("YmQuarkBetaRZeroErr", f"{b_r0_err:.2f}"),
        ("YmQuarkSVortexRZero", f"{uv_c['S_vort']:.1f}"),
        ("YmQuarkVortexSuppRZero", fmt_sci_tex(uv_c["e_vort"], 1)),
        ("YmPeierlsUvCeiling", f"{Delta_peierls_ceil:.0f}"),
        ("YmFiniteKPeierls", f"{uv_c['k_p']:.2f}"),
        ("YmFiniteKLatSix", f"{uv_c['k_6']:.2f}"),
        ("YmFiniteKKp", f"{uv_c['k_kp']:.2f}"),
        ("YmEmFlipBetaStar", f"{beta_em_flip:.3f}"),
        ("YmDobOscBeta", f"{beta_dob_osc:.4f}"),
        ("YmDobHaarBeta", f"{beta_dob_haar:.3f}"),
        ("YmLoopTauGo", f"{tau_go_R:.4f}"),
        ("YmLoopTauMax", f"{tau_max_R:.4f}"),
        ("YmLoopGoMinEig", fmt_sci_tex(go_min_eig, 2)),
        ("YmLoopGoNegCnt", f"{go_neg_cnt}"),
        ("YmLoopSqrtSigMeV", f"{sqrt_sig * 1e3:.1f}"),
        ("YmLoopRatioLuescher", f"{r_lu2:.3f}"),
        ("YmLoopRatioNgTwo", f"{r_ng2:.3f}"),
        ("YmLoopRatioNgOct", f"{r_ngo:.3f}"),
        ("YmLoopDeltaLuescher", f"{d_lo:.3f}"),
        ("YmLoopDeltaLattice", f"{d_lat:.3f}"),
        ("YmLoopDeltaNgTwo", f"{d_ng2:.3f}"),
        ("YmLoopDeltaNgOct", f"{d_ngo:.3f}"),
        ("YmLoopUvQuarticSupp", fmt_sci_tex(uv_supp4, 2)),
    ]

    lines = ["% Auto-generated by code/verify_ym_loop_r0_bridge.py -- DO NOT EDIT BY HAND"]
    for name, val in macros:
        lines.append(f"\\newcommand{{\\{name}}}{{{val}}}")
    OUT_TEX.write_text("\n".join(lines) + "\n", encoding="utf-8")
    OUT_JSON.write_text(json.dumps(dict(macros), indent=2), encoding="utf-8")
    print(f"Generated {len(macros)} macros -> {OUT_TEX.name}")


if __name__ == "__main__":
    main()
