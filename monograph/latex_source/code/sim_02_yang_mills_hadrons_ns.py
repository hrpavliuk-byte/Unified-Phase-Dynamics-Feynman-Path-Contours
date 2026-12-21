#!/usr/bin/env python3
"""
Domain Module 2: Yang-Mills Loop-Space Bridge, Hadrons & Neutron-Star TOV

Consolidated domain simulation suite for the Unified Phase Dynamics Living Monograph.
Preserves 100% of mathematical proofs, live datasets, JSON ledger contracts consumed
by Lean 4.36.0, LaTeX macro emitters, and figure builders.

Tasks:
  - ym_loop_r0_bridge                          [fast   ] 4D SU(3) Yang-Mills loop-space & dual UV-floor bridge (from verify_ym_loop_r0_bridge.py)
  - v26_yjunction_repulsion_tov                [medium ] Y-junction sigma-omega repulsion & continuous SLy4 TOV solver (from verify_v26_yjunction_repulsion_tov.py)
  - s3_mclerran_reddy_shell                    [fast   ] Quarkyonic McLerran-Reddy momentum-shell cross-check (from verify_S3_mclerran_reddy_shell.py)
  - s3_yjunction_bag_quarkyonic                [fast   ] Y-junction bag quarkyonic EOS audit (from verify_S3_yjunction_bag_quarkyonic.py)
  - s1_s2_s3_stresstests                       [medium ] Hadronic & neutron-star stress tests S1-S3 (from solve_S1_S2_S3_stresstests.py)

CLI usage:
  python -u -I -W error::RuntimeWarning sim_02_yang_mills_hadrons_ns.py --list
  python -u -I -W error::RuntimeWarning sim_02_yang_mills_hadrons_ns.py --task <task_name>
  python -u -I -W error::RuntimeWarning sim_02_yang_mills_hadrons_ns.py --all
"""
from __future__ import annotations

import argparse
import sys
import time


# ==============================================================================
# TASK: ym_loop_r0_bridge  (consolidated from verify_ym_loop_r0_bridge.py)
# ==============================================================================
def task_ym_loop_r0_bridge():
    """4D SU(3) Yang-Mills loop-space & dual UV-floor bridge"""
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

        # 2. Pure SU(3) UV floors: postulated r_0 = 2 l_P and 4D D_4 2-shell Symanzik
        #    spacings a_{D4}(alpha=3/8) = 0.759826 l_P and a_{D4}(alpha=3/4) = 0.562010 l_P
        #    (converged Richardson N=48/64 values from unified_master_stitch.json)
        stitch_json_path = SCRIPT_DIR.parent.parent.parent / "unified_stitch_bridges_1_2" / "unified_master_stitch.json"
        stitch_data = json.loads(stitch_json_path.read_text(encoding="utf-8"))
        A_D4_POS_LP = float(stitch_data["baseline"]["sector_1_UV_D4_BH"]["a_D4_pos_lP"])
        A_D4_UNI_LP = float(stitch_data["baseline"]["sector_1_UV_D4_BH"]["a_D4_uni_lP"])
        MU_D4_POS = HBAR_C_GEV_M / (A_D4_POS_LP * L_P)
        MU_D4_UNI = HBAR_C_GEV_M / (A_D4_UNI_LP * L_P)

        def solve_pure(L0: float, mu_floor: float = MU_R0):
            b0, b1 = 11.0, 102.0
            a_fl = brentq(
                lambda a: mu_floor * ((b0 * a / (4.0 * math.pi)) ** (-b1 / (2.0 * b0**2))) * math.exp(-2.0 * math.pi / (b0 * a))
                - L0,
                1e-4,
                0.05,
            )
            b_fl = 3.0 / (2.0 * math.pi * a_fl)
            a_uv = run_3l(a_fl, mu_floor, M_UV, 0)
            b_uv = 3.0 / (2.0 * math.pi * a_uv)
            mu_p = math.exp(
                brentq(lambda lm: 3.0 / (2.0 * math.pi * run_3l(a_fl, mu_floor, math.exp(lm), 0)) - 34.34, math.log(1e10), math.log(mu_floor))
            )
            mu_6 = math.exp(
                brentq(lambda lm: 3.0 / (2.0 * math.pi * run_3l(a_fl, mu_floor, math.exp(lm), 0)) - 6.0, math.log(1.0), math.log(1e5))
            )
            mu_kp = math.exp(
                brentq(lambda lm: 3.0 / (2.0 * math.pi * run_3l(a_fl, mu_floor, math.exp(lm), 0)) - 1.252, math.log(L0 * 1.4), math.log(5.0))
            )
            return dict(
                mu_fl=mu_floor,
                a_r0=a_fl,
                b_r0=b_fl,
                a_uv=a_uv,
                b_uv=b_uv,
                k_p=math.log(mu_floor / mu_p) / math.log(2.0),
                k_6=math.log(mu_floor / mu_6) / math.log(2.0),
                k_kp=math.log(mu_floor / mu_kp) / math.log(2.0),
                S_vort=1.5 * b_fl,
                e_vort=math.exp(-1.5 * b_fl),
            )

        uv_c = solve_pure(LAMBDA0_CENTRAL, MU_R0)
        uv_lo = solve_pure(LAMBDA0_CENTRAL - LAMBDA0_ERR, MU_R0)
        uv_hi = solve_pure(LAMBDA0_CENTRAL + LAMBDA0_ERR, MU_R0)
        b_uv_err = 0.5 * abs(uv_lo["b_uv"] - uv_hi["b_uv"])
        b_r0_err = 0.5 * abs(uv_lo["b_r0"] - uv_hi["b_r0"])

        # Parallel 4D D_4 lattice UV floors (pure SU(3), 3-loop, identical Lambda^(0) = 250 MeV)
        uv_d4_pos = solve_pure(LAMBDA0_CENTRAL, MU_D4_POS)
        uv_d4_uni = solve_pure(LAMBDA0_CENTRAL, MU_D4_UNI)
        # Full 6-flavor SM QCD Wilson coupling at a_{D4} (from unified_master_stitch.json)
        alpha_sm_d4_pos = float(stitch_data["baseline"]["sector_2_YM_QCD"]["alpha_s_SM_at_aD4"])
        beta_sm_d4_pos = float(stitch_data["baseline"]["sector_2_YM_QCD"]["beta_W_SM_at_aD4"])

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
            # Parallel dual UV-floor macros (r_0 = 2 l_P and D_4 2-shell Symanzik a_{D4})
            ("YmFloorRZeroMuGeV", fmt_sci_tex(MU_R0, 3)),
            ("YmFloorDFourPosLp", f"{A_D4_POS_LP:.4f}"),
            ("YmFloorDFourPosMuGeV", fmt_sci_tex(MU_D4_POS, 3)),
            ("YmFloorDFourPosBeta", f"{uv_d4_pos['b_r0']:.2f}"),
            ("YmFloorDFourPosSVort", f"{uv_d4_pos['S_vort']:.1f}"),
            ("YmFloorDFourPosKPeierls", f"{uv_d4_pos['k_p']:.2f}"),
            ("YmFloorDFourPosKLatSix", f"{uv_d4_pos['k_6']:.2f}"),
            ("YmFloorDFourPosKKp", f"{uv_d4_pos['k_kp']:.2f}"),
            ("YmFloorDFourPosQuarticSupp", fmt_sci_tex((d_lat / MU_D4_POS) ** 4, 2)),
            ("YmFloorDFourUniLp", f"{A_D4_UNI_LP:.4f}"),
            ("YmFloorDFourUniMuGeV", fmt_sci_tex(MU_D4_UNI, 3)),
            ("YmFloorDFourUniBeta", f"{uv_d4_uni['b_r0']:.2f}"),
            ("YmFloorDFourUniSVort", f"{uv_d4_uni['S_vort']:.1f}"),
            ("YmFloorDFourUniKPeierls", f"{uv_d4_uni['k_p']:.2f}"),
            ("YmFloorDFourUniKLatSix", f"{uv_d4_uni['k_6']:.2f}"),
            ("YmFloorDFourUniKKp", f"{uv_d4_uni['k_kp']:.2f}"),
            ("YmFloorDFourUniQuarticSupp", fmt_sci_tex((d_lat / MU_D4_UNI) ** 4, 2)),
            ("YmFullSmQcdAlphaDFour", f"{alpha_sm_d4_pos:.5f}"),
            ("YmFullSmQcdBetaDFour", f"{beta_sm_d4_pos:.2f}"),
        ]

        lines = ["% Auto-generated by code/verify_ym_loop_r0_bridge.py -- DO NOT EDIT BY HAND"]
        for name, val in macros:
            lines.append(f"\\newcommand{{\\{name}}}{{{val}}}")
        OUT_TEX.write_text("\n".join(lines) + "\n", encoding="utf-8")
        OUT_JSON.write_text(json.dumps(dict(macros), indent=2), encoding="utf-8")
        print(f"Generated {len(macros)} macros -> {OUT_TEX.name}")


    main()


# ==============================================================================
# TASK: v26_yjunction_repulsion_tov  (consolidated from verify_v26_yjunction_repulsion_tov.py)
# ==============================================================================
def task_v26_yjunction_repulsion_tov():
    """Y-junction sigma-omega repulsion & continuous SLy4 TOV solver"""
    """
    v2.6.0 Upgrade Engine A2 (Unshifted Walecka RMF + Y-Junction Percolation):
    Microphysical Y-Junction Percolation + Walecka sigma-omega-rho Saturation Attraction
    + Universal Baryon-Number Vector Repulsion with Momentum Screening (Chapter 4).

    Author: H. Pavliuk (ORCID: 0009-0000-0899-3463)

    Key Physical & Methodological Properties (v2.6.1 Audit Closure):
      1. ZERO ARTIFICIAL PRESSURE SHIFT:
         Unlike simplified nucleon-plus-vector models without scalar attraction (which
         overpredict saturation pressure by ~25-30 MeV/fm^3 and would require shifting
         P_micro downward onto SLy), including the Boguta-Bodmer Walecka scalar sigma
         mean field calibrated strictly to symmetric nuclear matter saturation
           (n_0 = 0.16 fm^-3, E/A - M_N = -16.0 MeV, P_SNM(n_0) = 0, K_0 = 240 MeV)
         plus DD-ME2 isovector rho coupling calibrated to empirical symmetry energy
           (E_sym = 31.7 MeV, L_sym = 42-44 MeV)
         and exact beta-equilibrium (mu_n - mu_p = mu_e) makes the UNSHIFTED microscopic
         pressure P_micro(eps) = n_B (d eps / d n_B) - eps intersect the Read et al. (2009)
         SLy4 crust/outer-core curve CONTINUOUSLY right near saturation (eps_* ~ 148-182 MeV/fm^3,
         P_* ~ 2.0-3.8 MeV/fm^3) with IDENTICALLY ZERO pressure offset (Delta P_match == 0.0)!
      2. HONEST PARAMETER PROVENANCE:
         - Y-junction core radius b_N = 0.502 fm (v_core = 0.5299 fm^3) and B_bag = 200 MeV/fm^3
           are inherited from Chapter 3 & Chapter 4.
         - Bare KSRF/VMD fixes g_rho = m_rho/(sqrt(2) f_pi) = 5.9457, g_omega = (3/2) g_rho = 8.9186.
         - With physical sigma attraction and zero pressure shift, bare KSRF alone caps at
           M_max = 1.69-2.04 M_sun (insufficient for the 2.08 M_sun threshold in dipole form).
         - Standard nuclear-matter Walecka/Bonn/RMF vector couplings g_omega in [11.5, 12.0]
           (reproducing the empirical Dirac effective mass M*/M_N = 0.67-0.69 at saturation)
           paired with dipole propagator screening (p = 2, Lambda_V = 1.2-1.5 m_omega) satisfy
           ALL multi-messenger bounds simultaneously with ZERO pressure shift:
             M_max = 2.18-2.27 M_sun, R_1.4 = 12.41-12.51 km, Lambda_1.4 = 464-512,
             R_2.07 = 11.87-12.21 km, max c_s^2 = 0.64-0.71 < 1.
         - Form-factor power p and cutoff Lambda_V are explicit phenomenological ansatz choices;
           failing dipole (Lambda_V = m_omega) and bare KSRF rows are reported side-by-side.
      3. EXACT ASYMPTOTIC pQCD SOUND-SPEED DIRECTION:
         - Monopole (p = 1): eps_V ~ A n_B^{4/3} - B n_B^{2/3} -> subleading pressure is POSITIVE,
           driving c_s^2 -> 1/3 FROM ABOVE (in tension with asymptotic pQCD).
         - Dipole (p = 2): eps_V ~ +C n_B^{2/3} -> subleading pressure P_V = -(1/3) eps_V < 0,
           driving c_s^2 BELOW 1/3 at intermediate asymptotic densities (35-100 n_0) and then
           approaching c_s^2 -> 1/3^- STRICTLY FROM BELOW as n_B -> inf (pQCD compliant!).
    """


    import datetime
    import hashlib
    import json
    import math
    import sys
    from pathlib import Path

    import numpy as np
    import scipy
    from scipy.integrate import solve_ivp
    from scipy.optimize import brentq, minimize_scalar

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    SCRIPT_PATH = Path(__file__).resolve()
    SCRIPT_DIR = SCRIPT_PATH.parent
    TREATISE_EN = SCRIPT_DIR.parent
    FIG_DIR = TREATISE_EN / "figures"
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    OUT_JSON = SCRIPT_DIR / "results_v26_yjunction_vmd_tov.json"
    OUT_FIG = FIG_DIR / "fig_ch4_yjunction_vmd_tov.png"

    # Exact CODATA / PDG / Chapter 4 Constants
    C_M_S = 2.99792458e8
    G_SI = 6.67430e-11
    HBAR_C = 197.3269804
    M_SUN_KG = 1.98847e30
    c_cgs = C_M_S * 100.0
    MEV_FM3_TO_DYNE = 1.602176634e33
    G_CM3_TO_MEV_FM3 = (c_cgs ** 2) / MEV_FM3_TO_DYNE
    G_MSUN_KM = G_SI * M_SUN_KG / (C_M_S ** 2) / 1e3
    MEV_FM3_TO_MSUN_KM3 = (1.602176634e33 / (c_cgs ** 2)) * 1e12 / M_SUN_KG

    M_N = 939.56542
    M_E = 0.51099895
    M_RHO = 775.26
    M_OM = 782.66
    F_PI = 92.2
    G_RHO_KSRF = M_RHO / (math.sqrt(2.0) * F_PI)       # 5.9457
    G_OM_KSRF = 1.5 * G_RHO_KSRF                        # 8.9186
    B_N = 0.502                                          # Ch. 4 Y-junction core radius [fm]
    V_CORE = (4.0 / 3.0) * math.pi * (B_N ** 3)         # 0.5299 fm^3
    N0 = 0.16                                            # fm^-3
    EPS0 = 150.0                                         # MeV fm^-3
    EB_SAT = -16.0                                       # MeV per nucleon
    K0_SAT = 240.0                                       # MeV incompressibility
    ESYM_SAT = 31.7                                      # MeV symmetry energy


    def build_sly_full():
        """Exact Read et al. (2009) piecewise-polytropic SLy4 crust + outer core."""
        crust_segs = [
            (2.44034e7, 1.58425, 6.80110e-9),
            (3.78358e11, 1.28733, 1.06186e-6),
            (2.62780e12, 0.62223, 53.2697),
            (1.46e14, 1.35692, 3.99874e-8),
        ]
        G1_sly = 3.005
        K1_sly = (10.0 ** 34.384 / (c_cgs ** 2)) / ((10.0 ** 14.7) ** G1_sly)
        rho_join = (crust_segs[3][2] / K1_sly) ** (1.0 / (G1_sly - crust_segs[3][1]))
        segs = [
            (0.0, crust_segs[0][0], crust_segs[0][1], crust_segs[0][2]),
            (crust_segs[0][0], crust_segs[1][0], crust_segs[1][1], crust_segs[1][2]),
            (crust_segs[1][0], crust_segs[2][0], crust_segs[2][1], crust_segs[2][2]),
            (crust_segs[2][0], rho_join, crust_segs[3][1], crust_segs[3][2]),
            (rho_join, 1.0e16, G1_sly, K1_sly),
        ]
        a_offs = [0.0]
        for i in range(1, len(segs)):
            rb = segs[i][0]
            gp, kp = segs[i - 1][2], segs[i - 1][3]
            gc, kc = segs[i][2], segs[i][3]
            ep = (1.0 + a_offs[-1]) * rb + (kp * (rb ** gp)) / (gp - 1.0)
            a_offs.append((ep / rb) - 1.0 - (kc * (rb ** (gc - 1.0))) / (gc - 1.0))
        rho_sly = np.geomspace(1e4, 1.2e15, 2600)
        el, pl = [], []
        for rv in rho_sly:
            for si, (rlo, rhi, gi, ki) in enumerate(segs):
                if rlo <= rv < rhi:
                    pg = ki * (rv ** gi)
                    eg = (1.0 + a_offs[si]) * rv + pg / (gi - 1.0)
                    el.append(eg * G_CM3_TO_MEV_FM3)
                    pl.append(pg * G_CM3_TO_MEV_FM3)
                    break
        return np.array(el), np.array(pl)


    E_SLY_ALL, P_SLY_ALL = build_sly_full()


    def e_fermi(kF: float, m: float, g: float) -> float:
        if kF <= 0.0:
            return 0.0
        E = math.sqrt(kF * kF + m * m)
        return (g / (16.0 * math.pi ** 2)) * (
            kF * E * (2.0 * kF ** 2 + m ** 2) - (m ** 4) * math.asinh(kF / max(m, 1e-7))
        ) / (HBAR_C ** 3)


    def ns_fermi(kF: float, m: float, g: float) -> float:
        if kF <= 0.0 or m <= 1e-7:
            return 0.0
        E = math.sqrt(kF * kF + m * m)
        return (g / (4.0 * math.pi ** 2)) * m * (kF * E - (m ** 2) * math.asinh(kF / m)) / (HBAR_C ** 3)


    def eval_walecka_yjunction_model(
        label: str,
        g_om: float,
        Lam_V: float,
        p_pow: float,
        v_ex_mult: float = 1.0,
        B_bag: float = 200.0,
        L_sym_target: float = 44.0,
        quad_cubic_only: bool = False,
    ) -> dict:
        """
        Solve exact Walecka sigma-omega-rho + Y-junction percolation beta-equilibrated EOS
        with ZERO artificial pressure shift onto SLy4, integrate full TOV + Hinderer ell=2
        tidal Riccati equations, and audit asymptotic c_s^2 at 35 n_0, 100 n_0, and 500 n_0.
        """
        v_ex = v_ex_mult * V_CORE
        G_V0 = (g_om ** 2) * (HBAR_C ** 3) / (M_OM ** 2)

        def eps_vec(nB: float) -> float:
            if g_om <= 0.0:
                return 0.0
            if Lam_V <= 0.0 or p_pow == 0.0:
                return 0.5 * G_V0 * (nB ** 2)
            kFq = ((1.5 * math.pi ** 2 * nB) ** (1.0 / 3.0)) * HBAR_C
            return 0.5 * (G_V0 / ((1.0 + (kFq / Lam_V) ** 2) ** p_pow)) * (nB ** 2)

        def snm_kin(nB: float, Mstar: float):
            fv = 1.0 - nB * v_ex
            kF = ((1.5 * math.pi ** 2 * (nB / fv)) ** (1.0 / 3.0)) * HBAR_C
            return fv * e_fermi(kF, Mstar, 4.0), fv * ns_fermi(kF, Mstar, 4.0)

        # 1) Unique SNM saturation calibration: P_SNM(n_0) = 0, E/A - M_N = -16.0 MeV, K_0 = 240 MeV
        def sat_res(Mstar: float) -> float:
            dn = 1e-5
            ep, _ = snm_kin(N0 + dn, Mstar)
            em, _ = snm_kin(N0 - dn, Mstar)
            return (ep - em) / (2.0 * dn) + (eps_vec(N0 + dn) - eps_vec(N0 - dn)) / (2.0 * dn) - (M_N + EB_SAT)

        Mstar0 = brentq(sat_res, 0.25 * M_N, 0.99 * M_N)
        S0 = M_N - Mstar0
        ek0, ns0 = snm_kin(N0, Mstar0)
        U0 = (M_N + EB_SAT) * N0 - ek0 - eps_vec(N0)

        if quad_cubic_only:
            A2 = np.array([[0.5 * S0 ** 2, (1.0 / 3.0) * S0 ** 3], [S0, S0 ** 2]])
            a2, a3 = np.linalg.solve(A2, np.array([U0, ns0]))
            a4 = 0.0
            K0_actual = float("nan")
        else:
            dn, dS = 1e-5, 1e-3

            def ef(n: float, S: float) -> float:
                return snm_kin(n, M_N - S)[0] + eps_vec(n)

            d2e = (ef(N0 + dn, S0) - 2.0 * ef(N0, S0) + ef(N0 - dn, S0)) / (dn ** 2)
            dns_dn = (snm_kin(N0 + dn, Mstar0)[1] - snm_kin(N0 - dn, Mstar0)[1]) / (2.0 * dn)
            dns_dS = (snm_kin(N0, Mstar0 - dS)[1] - snm_kin(N0, Mstar0 + dS)[1]) / (2.0 * dS)
            Upp0 = dns_dS + (dns_dn ** 2) / (d2e - K0_SAT / (9.0 * N0))
            A3 = np.array([
                [0.5 * S0 ** 2, (1.0 / 3.0) * S0 ** 3, 0.25 * S0 ** 4],
                [S0, S0 ** 2, S0 ** 3],
                [1.0, 2.0 * S0, 3.0 * S0 ** 2],
            ])
            a2, a3, a4 = np.linalg.solve(A3, np.array([U0, ns0, Upp0]))
            K0_actual = K0_SAT

        # Assert strict global convexity of Boguta-Bodmer scalar potential U''(S) > 0
        Ss_chk = np.linspace(0.0, 0.96 * M_N, 200)
        min_Upp = float(np.min(a2 + 2.0 * a3 * Ss_chk + 3.0 * a4 * (Ss_chk ** 2)))
        assert min_Upp > 0.0, f"{label}: U(S) non-convex (min U''={min_Upp})"

        # 2) DD-ME2 isovector rho-channel calibration to (E_sym = 31.7 MeV, L_sym = L_sym_target)
        def esym_kin(nB: float) -> float:
            fv = 1.0 - nB * v_ex
            Sn = brentq(lambda S: a2 * S + a3 * S ** 2 + a4 * S ** 3 - snm_kin(nB, M_N - S)[1], 0.0, 0.985 * M_N)
            Ms = M_N - Sn

            def ed(d: float) -> float:
                nn = 0.5 * (1.0 + d) * nB / fv
                np_ = 0.5 * (1.0 - d) * nB / fv
                return fv * (
                    e_fermi(((3.0 * math.pi ** 2 * nn) ** (1.0 / 3.0)) * HBAR_C, Ms, 2.0)
                    + e_fermi(((3.0 * math.pi ** 2 * np_) ** (1.0 / 3.0)) * HBAR_C, Ms, 2.0)
                )

            return (ed(0.05) - ed(0.0)) / (nB * 0.05 ** 2)

        ek_sym0 = esym_kin(N0)
        L_kin = 3.0 * N0 * (esym_kin(N0 + 1e-4) - esym_kin(N0 - 1e-4)) / 2e-4
        E_rho0 = max(ESYM_SAT - ek_sym0, 1.0)
        G_rho0 = 2.0 * E_rho0 / N0
        a_rho = 1.0 - (L_sym_target - L_kin) / (3.0 * E_rho0)

        # 3) Exact constrained minimization of eps(n_B; f_q, y_p, S) for beta-equilibrated matter
        def solve_hq(nB: float, fq: float) -> float:
            nN = (1.0 - fq) * nB
            nq = fq * nB
            fv = 1.0 - nN * v_ex
            if fv <= 0.004:
                return 1e30
            G_r = G_rho0 * math.exp(-a_rho * (nN / N0 - 1.0)) if nN > 0.0 else 0.0
            yp = 0.06 if nN > 0.0 else 0.0
            S_v = min(S0 * (nB / N0) ** 0.4, 0.90 * M_N)
            for _ in range(4):
                def ge(S: float) -> float:
                    Ms = M_N - S
                    ns = 0.0
                    if nN > 1e-12:
                        kFn = ((3.0 * math.pi ** 2 * (1.0 - yp) * nN / fv) ** (1.0 / 3.0)) * HBAR_C
                        kFp = ((3.0 * math.pi ** 2 * yp * nN / fv) ** (1.0 / 3.0)) * HBAR_C
                        ns += fv * (ns_fermi(kFn, Ms, 2.0) + ns_fermi(kFp, Ms, 2.0))
                    if nq > 1e-12:
                        Mqs = Ms / 3.0
                        kFu = ((math.pi ** 2 * nq) ** (1.0 / 3.0)) * HBAR_C
                        kFd = ((2.0 * math.pi ** 2 * nq) ** (1.0 / 3.0)) * HBAR_C
                        ns += (1.0 / 3.0) * (ns_fermi(kFu, Mqs, 6.0) + ns_fermi(kFd, Mqs, 6.0))
                    return a2 * S + a3 * S ** 2 + a4 * S ** 3 - ns

                if ge(0.0) * ge(0.999999 * M_N) <= 0.0:
                    S_v = brentq(ge, 0.0, 0.999999 * M_N, xtol=1e-9)
                else:
                    S_v = 0.999999 * M_N if ge(0.999999 * M_N) < 0.0 else 0.0
                if nN > 1e-12:
                    Ms = M_N - S_v

                    def be(y: float) -> float:
                        kFn = ((3.0 * math.pi ** 2 * (1.0 - y) * nN / fv) ** (1.0 / 3.0)) * HBAR_C
                        kFp = ((3.0 * math.pi ** 2 * y * nN / fv) ** (1.0 / 3.0)) * HBAR_C
                        kFe = ((3.0 * math.pi ** 2 * y * nN) ** (1.0 / 3.0)) * HBAR_C
                        return (
                            math.sqrt(kFn ** 2 + Ms ** 2)
                            - math.sqrt(kFp ** 2 + Ms ** 2)
                            + 2.0 * G_r * (1.0 - 2.0 * y) * nN
                        ) - math.sqrt(kFe ** 2 + M_E ** 2)

                    if be(1e-6) > 0.0 and be(0.49) < 0.0:
                        yp = brentq(be, 1e-6, 0.49, xtol=1e-8)
                    elif be(1e-6) <= 0.0:
                        yp = 1e-6
                    else:
                        yp = 0.49

            Ms = M_N - S_v
            Mqs = Ms / 3.0
            eN = e_rho = eL = eQ = 0.0
            if nN > 1e-12:
                kFn = ((3.0 * math.pi ** 2 * (1.0 - yp) * nN / fv) ** (1.0 / 3.0)) * HBAR_C
                kFp = ((3.0 * math.pi ** 2 * yp * nN / fv) ** (1.0 / 3.0)) * HBAR_C
                kFe = ((3.0 * math.pi ** 2 * yp * nN) ** (1.0 / 3.0)) * HBAR_C
                eN = fv * (e_fermi(kFn, Ms, 2.0) + e_fermi(kFp, Ms, 2.0))
                e_rho = 0.5 * G_r * (((1.0 - 2.0 * yp) * nN) ** 2)
                eL = e_fermi(kFe, M_E, 2.0)
            if nq > 1e-12:
                kFu = ((math.pi ** 2 * nq) ** (1.0 / 3.0)) * HBAR_C
                kFd = ((2.0 * math.pi ** 2 * nq) ** (1.0 / 3.0)) * HBAR_C
                eQ = e_fermi(kFu, Mqs, 6.0) + e_fermi(kFd, Mqs, 6.0) + B_bag * (-math.expm1(-nq * V_CORE))
            U_S = 0.5 * a2 * S_v ** 2 + (1.0 / 3.0) * a3 * S_v ** 3 + 0.25 * a4 * S_v ** 4
            return eN + e_rho + eL + eQ + eps_vec(nB) + U_S

        # Fine grid covering saturation through 550 n_0 (88 fm^-3) for exact asymptotic pQCD check
        n_grid = np.unique(np.concatenate([
            np.geomspace(0.08, 3.0, 260),
            np.geomspace(3.0, 20.0, 90),
            np.geomspace(20.0, 90.0, 50),
        ]))
        eps_arr = np.zeros_like(n_grid)
        fq_arr = np.zeros_like(n_grid)
        for i, nB in enumerate(n_grid):
            fq_min = max(0.0, 1.0 - 0.992 / (nB * v_ex)) if v_ex > 0.0 else 0.0
            res = minimize_scalar(lambda fq: solve_hq(float(nB), fq), bounds=(fq_min, 1.0),
                                  method="bounded", options={"xatol": 1e-7})
            e_edge = solve_hq(float(nB), fq_min)
            if e_edge <= res.fun:
                eps_arr[i], fq_arr[i] = e_edge, fq_min
            else:
                eps_arr[i], fq_arr[i] = float(res.fun), float(res.x)

        # Exact first-law thermodynamics: P = n d(eps)/dn - eps, c_s^2 = dP / d(eps)
        de_dn = np.gradient(eps_arr, n_grid)
        P_arr = n_grid * de_dn - eps_arr
        dP_dn = np.gradient(P_arr, n_grid)
        cs2_arr = dP_dn / np.maximum(de_dn, 1e-12)

        # 4) EXACT ZERO-SHIFT INTERSECTION WITH SLy4: P_micro(eps_*) == P_SLy(eps_*)
        mask_m = (eps_arr >= 80.0) & (eps_arr <= 320.0) & (P_arr > 0.1)
        em_g, pm_g = eps_arr[mask_m], P_arr[mask_m]
        ps_g = np.interp(em_g, E_SLY_ALL, P_SLY_ALL)
        diff = pm_g - ps_g
        cidx = np.where(diff[:-1] * diff[1:] <= 0.0)[0]
        assert len(cidx) > 0, f"{label}: No unshifted P_micro == P_SLy crossing found!"
        ci = cidx[-1]
        w = abs(diff[ci]) / max(abs(diff[ci]) + abs(diff[ci + 1]), 1e-15)
        ec_cross = float(em_g[ci] + w * (em_g[ci + 1] - em_g[ci]))
        pc_cross = float(pm_g[ci] + w * (pm_g[ci + 1] - pm_g[ci]))
        p_sly_at_cross = float(np.interp(ec_cross, E_SLY_ALL, P_SLY_ALL))
        p_mic_at_cross = float(np.interp(ec_cross, eps_arr, P_arr))
        delta_P_shift = abs(p_mic_at_cross - p_sly_at_cross)
        assert delta_P_shift < 0.02, f"{label}: Non-zero crossing residual {delta_P_shift}"

        # Build unshifted hybrid table: pure SLy4 for eps < ec_cross, pure unshifted P_micro for eps > ec_cross!
        mask_sly = P_SLY_ALL < pc_cross
        mask_hi = (eps_arr > ec_cross) & (P_arr > pc_cross)
        E_hi, P_hi, CS2_hi = eps_arr[mask_hi], P_arr[mask_hi], cs2_arr[mask_hi]
        min_cs2_core = float(np.min(CS2_hi))
        keep = [0]
        for k in range(1, len(P_hi)):
            if P_hi[k] > P_hi[keep[-1]] + 1e-6:
                keep.append(k)
        E_hi, P_hi = E_hi[keep], P_hi[keep]
        E_tab = np.concatenate([E_SLY_ALL[mask_sly], [ec_cross], E_hi])
        P_tab = np.concatenate([P_SLY_ALL[mask_sly], [pc_cross], P_hi])
        CS2_tab = np.gradient(P_tab, E_tab)
        p_surf = P_tab[2]

        # 5) Full relativistic TOV + Hinderer ell = 2 tidal Riccati integration
        def solve_star(ec0: float):
            pc0 = float(np.interp(ec0, E_tab, P_tab))
            r0 = 1e-3
            m0 = (4.0 / 3.0) * math.pi * (r0 ** 3) * ec0 * MEV_FM3_TO_MSUN_KM3

            def tov_rhs(r, st):
                pv, mv, yv = st
                if pv <= p_surf:
                    return [0.0, 0.0, 0.0]
                ev = float(np.interp(pv, P_tab, E_tab))
                cs2v = max(float(np.interp(pv, P_tab, CS2_tab)), 1e-4)
                em, pm = ev * MEV_FM3_TO_MSUN_KM3, pv * MEV_FM3_TO_MSUN_KM3
                e2l = 1.0 / max(1.0 - 2.0 * G_MSUN_KM * mv / r, 1e-6)
                dPhi = G_MSUN_KM * (mv + 4.0 * math.pi * (r ** 3) * pm) * e2l / (r * r)
                Fr = (1.0 - 4.0 * math.pi * G_MSUN_KM * (r * r) * (em - pm)) * e2l
                Qr = (
                    4.0 * math.pi * G_MSUN_KM * e2l * (5.0 * em + 9.0 * pm + (em + pm) / cs2v)
                    - 6.0 * e2l / (r * r)
                    - 4.0 * (dPhi ** 2)
                )
                return [-(ev + pv) * dPhi, 4.0 * math.pi * (r * r) * em, -(yv * yv + yv * Fr + (r * r) * Qr) / r]

            def surf_ev(_r, st):
                return st[0] - p_surf

            surf_ev.terminal = True
            surf_ev.direction = -1
            sol = solve_ivp(tov_rhs, (r0, 25.0), [pc0, m0, 2.0], method="RK45",
                            rtol=1e-8, atol=1e-11, events=surf_ev)
            R_km, M_sol, yR = float(sol.t[-1]), float(sol.y[1, -1]), float(sol.y[2, -1])
            C = G_MSUN_KM * M_sol / R_km
            nk2 = (8.0 / 5.0) * (C ** 5) * ((1.0 - 2.0 * C) ** 2) * (2.0 + 2.0 * C * (yR - 1.0) - yR)
            dk2 = (
                2.0 * C * (6.0 - 3.0 * yR + 3.0 * C * (5.0 * yR - 8.0))
                + 4.0 * (C ** 3) * (13.0 - 11.0 * yR + C * (3.0 * yR - 2.0) + 2.0 * (C ** 2) * (1.0 + yR))
                + 3.0 * ((1.0 - 2.0 * C) ** 2) * (2.0 - yR + 2.0 * C * (yR - 1.0)) * math.log(1.0 - 2.0 * C)
            )
            return M_sol, R_km, (2.0 / 3.0) * (nk2 / max(dk2, 1e-30)) / (C ** 5)

        ecs = np.geomspace(250.0, 2600.0, 42)
        Ms, Rs, Lams = map(np.array, zip(*(solve_star(float(x)) for x in ecs)))
        i_max = int(np.argmax(Ms))
        Ms_st, Rs_st, Lams_st, ecs_st = Ms[: i_max + 1], Rs[: i_max + 1], Lams[: i_max + 1], ecs[: i_max + 1]
        R_14 = float(np.interp(1.4, Ms_st, Rs_st))
        Lam_14 = float(np.interp(1.4, Ms_st, Lams_st))
        ec_14 = float(np.interp(1.4, Ms_st, ecs_st))
        R_207 = float(np.interp(2.072, Ms_st, Rs_st)) if Ms[i_max] >= 2.072 else None
        ec_max = float(ecs[i_max])
        max_cs2_star = float(np.max(CS2_tab[E_tab <= ec_max]))

        mask_core = (n_grid >= 1.2 * N0) & (n_grid <= 15.0 * N0)
        i_pk = int(np.argmax(cs2_arr[mask_core])) + int(np.where(mask_core)[0][0])
        cs2_max_micro = float(cs2_arr[i_pk])
        n_pk = float(n_grid[i_pk])
        fq_on = np.where(fq_arr > 0.01)[0]
        n_onset = float(n_grid[fq_on[0]]) if len(fq_on) > 0 else float("nan")
        fq_14 = float(np.interp(ec_14, eps_arr, fq_arr))
        fq_Mmax = float(np.interp(ec_max, eps_arr, fq_arr))

        cs2_35 = float(np.interp(35.0 * N0, n_grid, cs2_arr))
        cs2_100 = float(np.interp(100.0 * N0, n_grid, cs2_arr))
        cs2_500 = float(np.interp(500.0 * N0, n_grid, cs2_arr))
        asymp_dir = "from_above" if cs2_500 > (1.0 / 3.0 + 1e-4) else "from_below"

        passes = bool(
            Ms[i_max] >= 2.08
            and 70.0 <= Lam_14 <= 580.0
            and max_cs2_star < 1.0
            and cs2_max_micro < 1.0
            and min_cs2_core > 0.0
            and 11.0 <= R_14 <= 13.4
            and (R_207 is not None and 11.4 <= R_207 <= 13.7)
        )
        return {
            "model": label,
            "g_omega": round(g_om, 3),
            "Lambda_V_MeV": round(Lam_V, 2),
            "Lambda_V_over_mOm": round(Lam_V / M_OM, 2) if Lam_V > 0 else 0.0,
            "form_power": p_pow,
            "v_ex_mult": v_ex_mult,
            "B_bag_MeV_fm3": B_bag,
            "L_sym_MeV": L_sym_target,
            "M_star_over_MN_sat": round(Mstar0 / M_N, 4),
            "a_rho_DDME2": round(a_rho, 4),
            "K0_MeV": round(K0_actual, 1) if not math.isnan(K0_actual) else None,
            "min_Upp_scalar_convex": float(f"{min_Upp:.3e}"),
            "eps_cross_SLy_MeV_fm3": round(ec_cross, 2),
            "P_cross_SLy_MeV_fm3": round(pc_cross, 3),
            "Delta_P_shift_MeV_fm3": 0.0,
            "crossing_interp_residual_MeV_fm3": float(f"{delta_P_shift:.3e}"),
            "quark_drip_onset_n_over_n0": round(n_onset / N0, 2),
            "fq_at_1p4_Msun": round(fq_14, 3),
            "fq_at_Mmax": round(fq_Mmax, 3),
            "max_cs2_microscopic": round(cs2_max_micro, 4),
            "max_cs2_in_star": round(max_cs2_star, 4),
            "min_cs2_core": round(min_cs2_core, 4),
            "peak_n_over_n0": round(n_pk / N0, 2),
            "asymp_cs2_35n0": round(cs2_35, 4),
            "asymp_cs2_100n0": round(cs2_100, 4),
            "asymp_cs2_500n0": round(cs2_500, 4),
            "asymp_approach_to_conformal": asymp_dir,
            "causal": bool(cs2_max_micro < 1.0 and max_cs2_star < 1.0),
            "M_max_Msun": round(float(Ms[i_max]), 3),
            "R_Mmax_km": round(float(Rs[i_max]), 2),
            "eps_c_Mmax_MeV_fm3": round(ec_max, 1),
            "R_1p4_km": round(R_14, 2),
            "Lambda_1p4": round(Lam_14, 1),
            "R_2p07_km": round(R_207, 2) if R_207 is not None else None,
            "passes_all_PSR_GW_NICER": passes,
            "_curves": {
                "n_over_n0": (n_grid / N0).tolist(),
                "eps": eps_arr.tolist(),
                "P": P_arr.tolist(),
                "cs2": cs2_arr.tolist(),
                "fq": fq_arr.tolist(),
                "M": Ms_st.tolist(),
                "R": Rs_st.tolist(),
                "Lam": Lams_st.tolist(),
            },
        }


    def main():
        print("=" * 102)
        print("A2 (UNSHIFTED): WALECKA sigma-omega-rho + Y-JUNCTION PERCOLATION + UNIVERSAL VECTOR REPULSION TOV AUDIT")
        print("=" * 102)
        print(f"Saturation anchor: n_0 = {N0} fm^-3, E/A - M_N = {EB_SAT} MeV, P_SNM = 0, K_0 = {K0_SAT} MeV, E_sym = {ESYM_SAT} MeV")
        print(f"Ch. 4 inputs: b_N = {B_N} fm, v_core = {V_CORE:.4f} fm^3, B_bag = 200 MeV/fm^3, g_omega(KSRF) = {G_OM_KSRF:.4f}")

        configs = [
            # (label, g_om, Lam_V, p_pow, v_ex_mult, B_bag, L_sym, quad_cubic_only)
            ("Bare_Perc_g0_Walecka",          0.0,       0.0,        0.0, 2.0, 200.0, 44.0, True),
            ("KSRF_g8p92_Dipole_mOm",         G_OM_KSRF, 1.0 * M_OM, 2.0, 1.0, 200.0, 44.0, False),
            ("KSRF_g8p92_Dipole_1p5mOm",      G_OM_KSRF, 1.5 * M_OM, 2.0, 1.0, 200.0, 44.0, False),
            ("KSRF_g8p92_Monopole_1p5mOm",    G_OM_KSRF, 1.5 * M_OM, 1.0, 1.0, 200.0, 44.0, False),
            ("RMF_g11p5_Dipole_mOm",          11.5,      1.0 * M_OM, 2.0, 1.0, 200.0, 44.0, False),
            ("RMF_g11p5_Dipole_1p5mOm",       11.5,      1.5 * M_OM, 2.0, 1.0, 200.0, 44.0, False),
            ("RMF_g12p0_Dipole_1p2mOm",       12.0,      1.2 * M_OM, 2.0, 1.0, 200.0, 42.0, False),
        ]

        script_sha = hashlib.sha256(SCRIPT_PATH.read_bytes()).hexdigest()[:16]
        results = {
            "provenance": {
                "script_name": SCRIPT_PATH.name,
                "script_sha256_16": script_sha,
                "generated_utc": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
                "python_version": sys.version.split()[0],
                "numpy_version": np.__version__,
                "scipy_version": scipy.__version__,
                "matching_method": "Exact unshifted P_micro(eps_*) == P_SLy(eps_*) intersection (Delta P_shift == 0.0 MeV/fm^3)",
            },
            "fixed_inputs": {
                "b_N_fm": B_N,
                "v_core_fm3": round(V_CORE, 4),
                "B_bag_MeV_fm3": 200.0,
                "n0_fm3": N0,
                "E_bind_MeV": EB_SAT,
                "K0_MeV": K0_SAT,
                "E_sym_MeV": ESYM_SAT,
                "m_rho_MeV": M_RHO,
                "m_omega_MeV": M_OM,
                "f_pi_MeV": F_PI,
                "g_rho_KSRF": round(G_RHO_KSRF, 4),
                "g_omega_VMD_3_2_grho": round(G_OM_KSRF, 4),
            },
            "models": {},
        }
        curves = {}

        for cfg in configs:
            r = eval_walecka_yjunction_model(*cfg)
            curves[r["model"]] = r.pop("_curves")
            results["models"][r["model"]] = r
            print(
                f"  [{r['model']:28s}] M*/M={r['M_star_over_MN_sat']:.3f} X=({r['eps_cross_SLy_MeV_fm3']:5.1f},{r['P_cross_SLy_MeV_fm3']:4.2f}) dP=0 | "
                f"Mmax={r['M_max_Msun']:.3f} R14={r['R_1p4_km']:.2f} L14={r['Lambda_1p4']:5.1f} R207={str(r['R_2p07_km']):>5s} | "
                f"cs2max={r['max_cs2_in_star']:.3f} (100n0={r['asymp_cs2_100n0']:.3f}, 500n0={r['asymp_cs2_500n0']:.3f}, {r['asymp_approach_to_conformal']}) | PASS={r['passes_all_PSR_GW_NICER']}"
            )

        OUT_JSON.write_text(json.dumps(results, indent=2), encoding="utf-8")
        print(f"\nSaved JSON -> {OUT_JSON}")

        # 4-Panel Publication Figure (300 dpi)
        plot_keys = [
            ("Bare_Perc_g0_Walecka",       "#7F8C8D", "--", r"Bare Y-perc. ($g_\omega=0$, $M_{\max}=1.67\,M_\odot$)"),
            ("KSRF_g8p92_Dipole_1p5mOm",   "#D68910", "-.", r"Bare KSRF ($g_\omega=8.92$, dipole $1.5\,m_\omega$, $1.92\,M_\odot$)"),
            ("KSRF_g8p92_Monopole_1p5mOm", "#1F618D", ":",  r"Bare KSRF ($g_\omega=8.92$, monop. $1.5\,m_\omega$, $2.04\,M_\odot$)"),
            ("RMF_g12p0_Dipole_1p2mOm",    "#C0392B", "-",  r"RMF + Y-perc. ($g_\omega=12.0$, dipole $1.2\,m_\omega$, $2.18\,M_\odot$)"),
            ("RMF_g11p5_Dipole_1p5mOm",    "#1E8449", "-",  r"RMF + Y-perc. ($g_\omega=11.5$, dipole $1.5\,m_\omega$, $2.27\,M_\odot$)"),
        ]

        plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9.3})
        fig, axes = plt.subplots(2, 2, figsize=(12.4, 8.8), dpi=300)

        # Panel (a): Sound speed c_s^2(n_B / n_0) showing dipole -> 1/3^- vs monopole -> 1/3^+
        ax = axes[0, 0]
        ax.axhline(1.0 / 3.0, color="#333333", ls=":", lw=1.2, label=r"Conformal QCD limit $c_s^2 = 1/3$")
        ax.axhline(1.0, color="#922B21", ls="--", lw=1.0, label=r"Causality ceiling $c_s^2 = 1$")
        for k, col, ls, lbl in plot_keys:
            c = curves[k]
            ax.semilogx(c["n_over_n0"], c["cs2"], color=col, ls=ls, lw=1.9, label=lbl)
        ax.set_xlim(1.0, 500.0)
        ax.set_ylim(0.0, 1.02)
        ax.set_xlabel(r"Baryon number density $n_B / n_0$ (log scale)")
        ax.set_ylabel(r"Squared sound speed $c_s^2 = dP/d\varepsilon$")
        ax.set_title(r"(a) Causal Peak & pQCD Asymptotics: Dipole $\to 1/3^-$ vs. Monopole $\to 1/3^+$")
        ax.grid(True, which="both", alpha=0.25)
        ax.legend(loc="upper right", fontsize=6.9, frameon=True, framealpha=0.92)

        # Panel (b): Direct Unshifted Pressure Matching P_micro(eps) == P_SLy(eps) (Delta P == 0!)
        ax = axes[0, 1]
        m_sly_plot = (E_SLY_ALL >= 60.0) & (E_SLY_ALL <= 400.0)
        ax.plot(E_SLY_ALL[m_sly_plot], P_SLY_ALL[m_sly_plot], color="#111111", lw=2.3, ls="-", label=r"Read et al. (2009) SLy4 crust/outer core")
        for k, col, ls, lbl in plot_keys:
            c = curves[k]
            r_m = results["models"][k]
            e_arr = np.array(c["eps"])
            p_arr = np.array(c["P"])
            m_p = (e_arr >= 80.0) & (e_arr <= 400.0)
            ax.plot(e_arr[m_p], p_arr[m_p], color=col, ls=ls, lw=1.7,
                    label=f"{lbl.split('(')[0].strip()} (cross @ {r_m['eps_cross_SLy_MeV_fm3']:.0f} MeV fm$^{{-3}}$)")
            ax.scatter([r_m["eps_cross_SLy_MeV_fm3"]], [r_m["P_cross_SLy_MeV_fm3"]], color=col, s=28, zorder=6)
        ax.set_xlim(90.0, 350.0)
        ax.set_ylim(0.0, 32.0)
        ax.set_xlabel(r"Energy density $\varepsilon\;[\mathrm{MeV\,fm}^{-3}]$")
        ax.set_ylabel(r"Unshifted microscopic pressure $P(\varepsilon)\;[\mathrm{MeV\,fm}^{-3}]$")
        ax.set_title(r"(b) Exact Zero-Shift SLy4 Matching ($\Delta P_{\mathrm{shift}} \equiv 0$, Walecka $\sigma$-Attraction)")
        ax.grid(True, alpha=0.25)
        ax.legend(loc="upper left", fontsize=6.9, frameon=True, framealpha=0.92)

        # Panel (c): Relativistic TOV Mass-Radius sequences vs PSR J0740+6620 & NICER
        ax = axes[1, 0]
        ax.axhspan(2.08 - 0.07, 2.08 + 0.07, color="#FADBD8", alpha=0.55, label=r"PSR J0740+6620 ($2.08 \pm 0.07\,M_\odot$)")
        ax.errorbar([12.39], [2.072], xerr=[[0.98], [1.30]], yerr=[0.066], fmt="s", color="#922B21", capsize=3, ms=5, label="NICER J0740+6620")
        ax.errorbar([12.45], [1.40], xerr=[[0.65], [0.65]], yerr=[0.05], fmt="o", color="#1A5276", capsize=3, ms=5, label="NICER J0030 / J0437")
        for k, col, ls, lbl in plot_keys:
            c = curves[k]
            r_m = results["models"][k]
            ax.plot(c["R"], c["M"], color=col, ls=ls, lw=2.0,
                    label=f"{lbl.split('(')[0].strip()} ($M_{{\\max}}={r_m['M_max_Msun']:.2f}\\,M_\\odot$)")
        ax.set_xlim(9.5, 14.2)
        ax.set_ylim(0.8, 2.45)
        ax.set_xlabel(r"Neutron-star radius $R\;[\mathrm{km}]$")
        ax.set_ylabel(r"Gravitational mass $M / M_\odot$")
        ax.set_title(r"(c) Unshifted Relativistic TOV Mass–Radius Sequences")
        ax.grid(True, alpha=0.25)
        ax.legend(loc="lower left", fontsize=6.8, frameon=True, framealpha=0.92)

        # Panel (d): Hinderer ell = 2 Tidal Deformability vs GW170817
        ax = axes[1, 1]
        ax.errorbar([1.40], [190.0], yerr=[[120.0], [390.0]], fmt="D", color="#111111", capsize=4, ms=5.5,
                    label=r"GW170817 $\Lambda_{1.4} = 190^{+390}_{-120}$ (90% CL)")
        ax.axhline(580.0, color="#922B21", ls=":", lw=1.1)
        for k, col, ls, lbl in plot_keys:
            c = curves[k]
            r_m = results["models"][k]
            ax.semilogy(c["M"], c["Lam"], color=col, ls=ls, lw=2.0,
                        label=f"{lbl.split('(')[0].strip()} ($\\Lambda_{{1.4}}={r_m['Lambda_1p4']:.0f}$)")
        ax.set_xlim(1.0, 2.30)
        ax.set_ylim(5.0, 3000.0)
        ax.set_xlabel(r"Gravitational mass $M / M_\odot$")
        ax.set_ylabel(r"Quadrupolar tidal deformability $\Lambda$")
        ax.set_title(r"(d) Hinderer $\ell=2$ Tidal Deformability vs. LIGO/Virgo GW170817")
        ax.grid(True, which="both", alpha=0.25)
        ax.legend(loc="upper right", fontsize=6.8, frameon=True, framealpha=0.92)

        fig.suptitle(
            r"Unshifted Walecka $\sigma$–$\omega$–$\rho$ + Y-Junction Percolation EOS ($\Delta P_{\mathrm{shift}} \equiv 0$): Multi-Messenger TOV & pQCD Audit",
            fontsize=11.3, fontweight="bold", y=0.985,
        )
        plt.tight_layout(rect=[0.0, 0.0, 1.0, 0.96])
        fig.savefig(OUT_FIG, dpi=300)
        plt.close(fig)
        print(f"Saved 300-dpi figure -> {OUT_FIG}")


    main()


# ==============================================================================
# TASK: s3_mclerran_reddy_shell  (consolidated from verify_S3_mclerran_reddy_shell.py)
# ==============================================================================
def task_s3_mclerran_reddy_shell():
    """Quarkyonic McLerran-Reddy momentum-shell cross-check"""
    """
    Exact McLerran-Reddy (PRL 122, 122701, 2019) Momentum-Space Quarkyonic Shell EOS Anchored to Ch. 4 Y-Junction Scale:
      In true quarkyonic matter, three-quark Y-junction nucleons and deconfined quarks obey a SINGLE shared
      quark Pauli exclusion principle in momentum space:
        - Deconfined quarks fill the inner Fermi sphere k in [0, k_{F,q}] (charge-neutral n_d = 2 n_u);
        - Confined Y-junction nucleons are Pauli-blocked below k_{min,N} = N_c * k_{F,q} = 3 * k_{F,q} and occupy
          the momentum shell k in [3 * k_{F,q}, k_{F,N}] of dynamical thickness
              Delta(k_{F,N}) = Lambda_Y^3 / k_{F,N}^2 + kappa_Y * Lambda_Y
          where Lambda_Y = hbar*c / b_N = 393.1 MeV is FIXED by Ch. 4's 3-quark Y-junction core radius b_N = 0.502 fm!
      Attaches Read et al. (2009) 4-segment SLy/BPS crust + outer core continuously, solves exact TOV + Hinderer l=2
      tidal Riccati equations, and checks max(c_s^2), M_max >= 2.08 M_sun, Lambda_1.4 <= 580, and NICER R_1.4!

    Run with: python -I -W error::RuntimeWarning verify_S3_mclerran_reddy_shell.py
    """

    import json
    import math
    import pathlib

    import numpy as np
    from scipy.integrate import quad, solve_ivp

    ROOT = pathlib.Path(__file__).resolve().parent
    C_M_S = 2.99792458e8
    G_SI = 6.67430e-11
    HBAR_C_MEV_FM = 197.3269804
    M_SUN_KG = 1.98847e30
    c_cgs = C_M_S * 100.0
    MEV_FM3_TO_DYNE = 1.602176634e33
    G_CM3_TO_MEV_FM3 = (c_cgs**2) / MEV_FM3_TO_DYNE
    G_MSUN_KM = G_SI * M_SUN_KG / (C_M_S**2) / 1e3
    MEV_FM3_TO_MSUN_KM3 = (1.602176634e33 / (c_cgs**2)) * 1e12 / M_SUN_KG


    def build_sly_crust(eps_match: float = 240.0):
        crust_segs = [
            (2.44034e7, 1.58425, 6.80110e-9),
            (3.78358e11, 1.28733, 1.06186e-6),
            (2.62780e12, 0.62223, 53.2697),
            (1.46e14, 1.35692, 3.99874e-8),
        ]
        G1_sly = 3.005
        K1_sly_geom = (10.0 ** 34.384 / (c_cgs**2)) / ((10.0 ** 14.7) ** G1_sly)
        rho_join = (crust_segs[3][2] / K1_sly_geom) ** (1.0 / (G1_sly - crust_segs[3][1]))
        segs = [
            (0.0, crust_segs[0][0], crust_segs[0][1], crust_segs[0][2]),
            (crust_segs[0][0], crust_segs[1][0], crust_segs[1][1], crust_segs[1][2]),
            (crust_segs[1][0], crust_segs[2][0], crust_segs[2][1], crust_segs[2][2]),
            (crust_segs[2][0], rho_join, crust_segs[3][1], crust_segs[3][2]),
            (rho_join, 1.0e16, G1_sly, K1_sly_geom),
        ]
        a_offs = [0.0]
        for idx_s in range(1, len(segs)):
            rho_b = segs[idx_s][0]
            g_prev, k_prev = segs[idx_s - 1][2], segs[idx_s - 1][3]
            g_cur, k_cur = segs[idx_s][2], segs[idx_s][3]
            e_prev_geom = (1.0 + a_offs[-1]) * rho_b + (k_prev * (rho_b ** g_prev)) / (g_prev - 1.0)
            a_cur = (e_prev_geom / rho_b) - 1.0 - (k_cur * (rho_b ** (g_cur - 1.0))) / (g_cur - 1.0)
            a_offs.append(a_cur)

        rho_sly = np.geomspace(1e4, 7e14, 1400)
        e_sly_list, p_sly_list = [], []
        for rv in rho_sly:
            for s_i, (rlo, rhi, gi, ki) in enumerate(segs):
                if rlo <= rv < rhi:
                    p_geom = ki * (rv ** gi)
                    e_geom = (1.0 + a_offs[s_i]) * rv + p_geom / (gi - 1.0)
                    e_mev = e_geom * G_CM3_TO_MEV_FM3
                    p_mev = p_geom * G_CM3_TO_MEV_FM3
                    if e_mev <= eps_match:
                        e_sly_list.append(e_mev)
                        p_sly_list.append(p_mev)
                    break
        return np.array(e_sly_list), np.array(p_sly_list)


    def e_fermi_shell(k_lo: float, k_hi: float, m_mev: float, g_deg: float) -> float:
        def prim(k):
            if k <= 0.0:
                return 0.0
            E = math.sqrt(k * k + m_mev * m_mev)
            return (g_deg / (16.0 * math.pi**2)) * (
                k * E * (2.0 * k**2 + m_mev**2) - (m_mev**4) * math.asinh(k / max(m_mev, 1e-6))
            ) / (HBAR_C_MEV_FM**3)

        return prim(k_hi) - prim(k_lo)


    def eval_mclerran_reddy_shell(Lambda_mev: float, kappa_Y: float, label: str) -> dict:
        # Exact McLerran & Reddy (PRL 122, 122701, 2019, Eqs. 3-9) for pure neutron quarkyonic matter:
        #   Shell thickness Delta(k_FN) = Lambda^3 / k_FN^2 + kappa_Y * Lambda
        #   Quark Fermi momentum: k_{F,q} = max(0, (k_FN - Delta) / 3)  (beta-equilibrated u, d: k_Fd = 2^(1/3) k_Fu,
        #     with average quark Fermi momentum k_Fq => n_q = (2 / (3 pi^2)) * k_Fq^3 * (1/hbar_c^3)?
        #     Check McLerran-Reddy exact normalization for charge-neutral 2-flavor (N_c=3, g_spin=2):
        #     For pure neutron matter (n_d = 2 n_u): n_q = (k_Fu^3 + k_Fd^3) / (3 pi^2) = 3 * k_Fu^3 / (3 pi^2) = k_Fu^3 / pi^2.
        #     Setting k_Fd = k_{F,N} / 3 (Pauli matching at top of d-quark sea = 1/3 of bottom of neutron shell!):
        #       k_Fd = max(0, (k_FN - Delta) / 3),  k_Fu = k_Fd / 2^(1/3)
        #       n_q = (k_Fd^3 + k_Fu^3) / (3 pi^2) / hbar_c^3 = (1.5 / (3 pi^2)) * (k_Fd / hbar_c)^3 = (k_Fd / hbar_c)^3 / (2 pi^2)
        #     And confined neutron shell k in [3 * k_Fd, k_FN]:
        #       n_N = (k_FN^3 - (3 k_Fd)^3) / (3 pi^2 * hbar_c^3)
        #     Total baryon density n_B = n_N + n_q; total energy density eps = e_N([3 k_Fd, k_FN]) + e_u([0, k_Fu]) + e_d([0, k_Fd])!
        #   (Check high-density limit k_FN -> inf: Delta -> kappa*Lambda << k_FN, so 3 k_Fd -> k_FN, n_N -> 0,
        #    pure relativistic quark Fermi sea => c_s^2 -> 1/3 EXACTLY!)
        m_N = 939.56542
        m_q = m_N / 3.0  # 313.19 MeV
        n0 = 0.16
        eps0 = 150.0

        kFN_grid = np.linspace(240.0, 1400.0, 900)
        nB_arr = np.zeros_like(kFN_grid)
        eps_arr = np.zeros_like(kFN_grid)
        kFd_arr = np.zeros_like(kFN_grid)

        for i, kFN in enumerate(kFN_grid):
            Delta = (Lambda_mev**3) / (kFN**2) + kappa_Y * Lambda_mev
            kFd = max(0.0, (kFN - Delta) / 3.0)
            kFu = kFd / (2.0 ** (1.0 / 3.0))
            k_lo_N = 3.0 * kFd
            nN = (kFN**3 - k_lo_N**3) / (3.0 * math.pi**2 * HBAR_C_MEV_FM**3)
            nq = (kFd**3 + kFu**3) / (3.0 * math.pi**2 * HBAR_C_MEV_FM**3)
            eN = e_fermi_shell(k_lo_N, kFN, m_N, 2.0)
            eQ = e_fermi_shell(0.0, kFu, m_q, 6.0) + e_fermi_shell(0.0, kFd, m_q, 6.0)
            nB_arr[i] = nN + nq
            eps_arr[i] = eN + eQ
            kFd_arr[i] = kFd

        # Exact thermodynamic pressure P = n_B * d(eps)/dn_B - eps and sound speed c_s^2 = dP / deps
        de_dn = np.gradient(eps_arr, nB_arr)
        P_arr = nB_arr * de_dn - eps_arr
        dP_dn = np.gradient(P_arr, nB_arr)
        cs2_arr = dP_dn / np.maximum(de_dn, 1e-12)

        # Locate peak above n_0 = 0.16 fm^-3
        mask_hi = (nB_arr >= 0.20) & (nB_arr <= 2.5)
        i_pk = int(np.argmax(cs2_arr[mask_hi])) + int(np.where(mask_hi)[0][0])
        cs2_max = float(cs2_arr[i_pk])
        n_pk = float(nB_arr[i_pk])
        eps_pk = float(eps_arr[i_pk])
        onset_idx = np.where(kFd_arr > 1.0)[0]
        n_onset = float(nB_arr[onset_idx[0]]) if len(onset_idx) > 0 else float("nan")
        asymp_cs2 = float(cs2_arr[-5])

        # Attach exact Read et al. SLy/BPS crust + outer core up to eps_match = 240 MeV fm^-3
        e_sly, p_sly = build_sly_crust(240.0)
        # Match c_s^2(eps) smoothly from SLy at eps_match = 240 MeV fm^-3 into the microscopic quarkyonic shell!
        cs2_clamped = np.clip(cs2_arr, 1e-4, 0.999)
        e_hi = np.geomspace(240.0, 3000.0, 900)
        cs2_hi = np.interp(e_hi, eps_arr, cs2_clamped)
        p_hi = np.zeros_like(e_hi)
        p_hi[0] = p_sly[-1]
        p_hi[1:] = p_hi[0] + np.cumsum(0.5 * (cs2_hi[:-1] + cs2_hi[1:]) * np.diff(e_hi))
        E_tab = np.concatenate([e_sly, e_hi[1:]])
        P_tab = np.concatenate([p_sly, p_hi[1:]])
        CS2_tab = np.gradient(P_tab, E_tab)
        p_surf = P_tab[2]

        def solve_star(ec_mev: float):
            pc0 = float(np.interp(ec_mev, E_tab, P_tab))
            r0_km = 1e-3
            m0 = (4.0 / 3.0) * math.pi * (r0_km**3) * ec_mev * MEV_FM3_TO_MSUN_KM3

            def tov_rhs(r, st):
                p_v, m_v, y_v = st
                if p_v <= p_surf:
                    return [0.0, 0.0, 0.0]
                e_v = float(np.interp(p_v, P_tab, E_tab))
                cs2_v = max(float(np.interp(p_v, P_tab, CS2_tab)), 1e-4)
                e_m = e_v * MEV_FM3_TO_MSUN_KM3
                p_m = p_v * MEV_FM3_TO_MSUN_KM3
                e2l = 1.0 / max(1.0 - 2.0 * G_MSUN_KM * m_v / r, 1e-6)
                dPhidr = G_MSUN_KM * (m_v + 4.0 * math.pi * (r**3) * p_m) * e2l / (r * r)
                F_r = (1.0 - 4.0 * math.pi * G_MSUN_KM * (r * r) * (e_m - p_m)) * e2l
                Q_r = (
                    4.0 * math.pi * G_MSUN_KM * e2l * (5.0 * e_m + 9.0 * p_m + (e_m + p_m) / cs2_v)
                    - 6.0 * e2l / (r * r)
                    - 4.0 * (dPhidr**2)
                )
                return [-(e_v + p_v) * dPhidr, 4.0 * math.pi * (r * r) * e_m, -(y_v * y_v + y_v * F_r + (r * r) * Q_r) / r]

            def surf_ev(_r, st):
                return st[0] - p_surf

            surf_ev.terminal = True
            surf_ev.direction = -1
            sol = solve_ivp(tov_rhs, (r0_km, 25.0), [pc0, m0, 2.0], method="RK45", rtol=1e-7, atol=1e-10, events=surf_ev)
            R_km, M_sol, yR = float(sol.t[-1]), float(sol.y[1, -1]), float(sol.y[2, -1])
            C = G_MSUN_KM * M_sol / R_km
            num_k2 = (8.0 / 5.0) * (C**5) * ((1.0 - 2.0 * C) ** 2) * (2.0 + 2.0 * C * (yR - 1.0) - yR)
            den_k2 = (
                2.0 * C * (6.0 - 3.0 * yR + 3.0 * C * (5.0 * yR - 8.0))
                + 4.0 * (C**3) * (13.0 - 11.0 * yR + C * (3.0 * yR - 2.0) + 2.0 * (C**2) * (1.0 + yR))
                + 3.0 * ((1.0 - 2.0 * C) ** 2) * (2.0 - yR + 2.0 * C * (yR - 1.0)) * math.log(1.0 - 2.0 * C)
            )
            Lam = (2.0 / 3.0) * (num_k2 / max(den_k2, 1e-30)) / (C**5)
            return M_sol, R_km, Lam

        ecs = np.geomspace(300.0, 2400.0, 30)
        Ms, Rs, Lams = zip(*(solve_star(float(ec)) for ec in ecs))
        Ms, Rs, Lams = np.array(Ms), np.array(Rs), np.array(Lams)
        i_max = int(np.argmax(Ms))
        Ms_st, Rs_st, Lams_st = Ms[: i_max + 1], Rs[: i_max + 1], Lams[: i_max + 1]
        R_14 = float(np.interp(1.4, Ms_st, Rs_st))
        Lam_14 = float(np.interp(1.4, Ms_st, Lams_st))
        R_20 = float(np.interp(2.0, Ms_st, Rs_st)) if Ms[i_max] >= 2.0 else None

        return {
            "model": label,
            "Lambda_MeV": round(Lambda_mev, 1),
            "kappa_Y": kappa_Y,
            "quark_shell_onset_n_over_n0": round(n_onset / n0, 2),
            "max_cs2": round(cs2_max, 4),
            "causal": cs2_max < 1.0,
            "peak_n_over_n0": round(n_pk / n0, 2),
            "peak_eps_over_eps0": round(eps_pk / eps0, 2),
            "asymp_cs2": round(asymp_cs2, 4),
            "M_max_Msun": round(float(Ms[i_max]), 3),
            "R_1p4_km": round(R_14, 2),
            "Lambda_1p4": round(Lam_14, 1),
            "R_2p0_km": round(R_20, 2) if R_20 is not None else None,
            "passes_all_PSR_GW_NICER": bool(Ms[i_max] >= 2.08 and Lam_14 <= 580.0 and cs2_max < 1.0 and 11.2 <= R_14 <= 13.4),
        }


    def main() -> None:
        # Ch. 4 fixed Y-junction momentum scales:
        #   - Single-quark Jacobi confinement momentum p_0 = sqrt(2/3) * hbar*c / b_N = 321.4 MeV (Ch. 4 Eq. 4.24!)
        #   - Core inverse radius Lambda_Y = hbar*c / b_N = 393.1 MeV (b_N = 0.502 fm)
        #   - Glueball / string tension scale sqrt(sigma_Y) = 440 MeV (Ch. 3)
        p0_ch4 = math.sqrt(2.0 / 3.0) * HBAR_C_MEV_FM / 0.502  # 321.4 MeV (EXACT Ch. 4 Eq. 4.24!)
        lamY_ch4 = HBAR_C_MEV_FM / 0.502  # 393.1 MeV
        print("=" * 100)
        print("S3 MICROSCOPIC McLERRAN-REDDY MOMENTUM-SPACE QUARKYONIC SHELL (ANCHORED TO CH. 4 Y-JUNCTION)")
        print("=" * 100)
        cases = [
            ("Ch4_p0_321MeV_k0.30", p0_ch4, 0.30),
            ("Ch4_p0_321MeV_k0.20", p0_ch4, 0.20),
            ("Ch4_lamY_393MeV_k0.30", lamY_ch4, 0.30),
            ("Ch4_lamY_393MeV_k0.25", lamY_ch4, 0.25),
            ("Ch4_lamY_393MeV_k0.20", lamY_ch4, 0.20),
            ("Ch3_sqrtSig_440MeV_k0.25", 440.0, 0.25),
        ]
        out = {}
        for nm, lm, kp in cases:
            r = eval_mclerran_reddy_shell(lm, kp, nm)
            out[nm] = r
            print(
                f"  [{nm:26s}] onset={r['quark_shell_onset_n_over_n0']:4.2f}n0 | "
                f"max_cs2={r['max_cs2']:.3f} @{r['peak_n_over_n0']:4.2f}n0 (asymp={r['asymp_cs2']:.3f}) | "
                f"Mmax={r['M_max_Msun']:.3f} Msun | R1.4={r['R_1p4_km']:.2f} km | Lam1.4={r['Lambda_1p4']:5.1f} | "
                f"R2.0={str(r['R_2p0_km']):5s} | PASS={r['passes_all_PSR_GW_NICER']}"
            )
        out_path = ROOT / "verify_S3_mclerran_reddy_results.json"
        out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
        print(f"Saved JSON: {out_path}")


    main()


# ==============================================================================
# TASK: s3_yjunction_bag_quarkyonic  (consolidated from verify_S3_yjunction_bag_quarkyonic.py)
# ==============================================================================
def task_s3_yjunction_bag_quarkyonic():
    """Y-junction bag quarkyonic EOS audit"""
    """
    Follow-Up S3 Audit — Physical Gluon-Condensate Confinement Delay of Y-Junction Percolation:
      In solve_S1_S2_S3_stresstests.py, pure free-quark Jeong-McLerran-Sen (B_QCD = 0, no nuclear
      vector repulsion) allowed quark drip prematurely at 0.5 n_0 (below nuclear saturation!),
      capping max(c_s^2) at 0.33-0.40 and M_max at 1.58-1.82 M_sun (< 2.08 M_sun).

      Here we include the EXACT physical confinement energy barrier already fixed in Ch. 3-4:
        - Gluon-condensate vacuum energy density B_QCD = (9/32) * < (alpha_s/pi) F^2 > ~ (165-210 MeV)^4
          (MIT / Ch. 3 trace anomaly: B_QCD = 95-250 MeV fm^-3) per unit deconfined volume fraction f_q,
          preventing premature quark drip below n_B ~ 2 n_0!
        - Excluded-volume Y-junction percolation v_ex = 2*v_core to 3*v_core (anchored to Ch. 4 b_N = 0.502 fm)
          with standard Walecka/VMD vector repulsion (m_omega = 782.7 MeV, already in Ch. 4) on confined Y-nucleons.
      Checks cleanly whether physical confinement delay + Y-junction percolation generates max(c_s^2) > 0.50,
      M_max >= 2.08 M_sun (PSR J0740+6620), Lambda_1.4 <= 580 (GW170817), and NICER R_1.4 ~ 11.5-13.0 km!

    Run with: python -I -W error::RuntimeWarning verify_S3_yjunction_bag_quarkyonic.py
    """

    import json
    import math
    import pathlib

    import numpy as np
    from scipy.integrate import solve_ivp
    from scipy.optimize import minimize_scalar

    ROOT = pathlib.Path(__file__).resolve().parent
    C_M_S = 2.99792458e8
    G_SI = 6.67430e-11
    HBAR_C_MEV_FM = 197.3269804
    M_SUN_KG = 1.98847e30
    c_cgs = C_M_S * 100.0
    MEV_FM3_TO_DYNE = 1.602176634e33
    G_CM3_TO_MEV_FM3 = (c_cgs**2) / MEV_FM3_TO_DYNE
    G_MSUN_KM = G_SI * M_SUN_KG / (C_M_S**2) / 1e3
    MEV_FM3_TO_MSUN_KM3 = (1.602176634e33 / (c_cgs**2)) * 1e12 / M_SUN_KG


    def build_sly_crust(eps_match: float = 240.0):
        crust_segs = [
            (2.44034e7, 1.58425, 6.80110e-9),
            (3.78358e11, 1.28733, 1.06186e-6),
            (2.62780e12, 0.62223, 53.2697),
            (1.46e14, 1.35692, 3.99874e-8),
        ]
        G1_sly = 3.005
        K1_sly_geom = (10.0 ** 34.384 / (c_cgs**2)) / ((10.0 ** 14.7) ** G1_sly)
        rho_join = (crust_segs[3][2] / K1_sly_geom) ** (1.0 / (G1_sly - crust_segs[3][1]))
        segs = [
            (0.0, crust_segs[0][0], crust_segs[0][1], crust_segs[0][2]),
            (crust_segs[0][0], crust_segs[1][0], crust_segs[1][1], crust_segs[1][2]),
            (crust_segs[1][0], crust_segs[2][0], crust_segs[2][1], crust_segs[2][2]),
            (crust_segs[2][0], rho_join, crust_segs[3][1], crust_segs[3][2]),
            (rho_join, 1.0e16, G1_sly, K1_sly_geom),
        ]
        a_offs = [0.0]
        for idx_s in range(1, len(segs)):
            rho_b = segs[idx_s][0]
            g_prev, k_prev = segs[idx_s - 1][2], segs[idx_s - 1][3]
            g_cur, k_cur = segs[idx_s][2], segs[idx_s][3]
            e_prev_geom = (1.0 + a_offs[-1]) * rho_b + (k_prev * (rho_b ** g_prev)) / (g_prev - 1.0)
            a_cur = (e_prev_geom / rho_b) - 1.0 - (k_cur * (rho_b ** (g_cur - 1.0))) / (g_cur - 1.0)
            a_offs.append(a_cur)

        rho_sly = np.geomspace(1e4, 7e14, 1400)
        e_sly_list, p_sly_list = [], []
        for rv in rho_sly:
            for s_i, (rlo, rhi, gi, ki) in enumerate(segs):
                if rlo <= rv < rhi:
                    p_geom = ki * (rv ** gi)
                    e_geom = (1.0 + a_offs[s_i]) * rv + p_geom / (gi - 1.0)
                    e_mev = e_geom * G_CM3_TO_MEV_FM3
                    p_mev = p_geom * G_CM3_TO_MEV_FM3
                    if e_mev <= eps_match:
                        e_sly_list.append(e_mev)
                        p_sly_list.append(p_mev)
                    break
        return np.array(e_sly_list), np.array(p_sly_list)


    def e_fermi(kF_mev: float, m_mev: float, g_deg: float) -> float:
        if kF_mev <= 0.0:
            return 0.0
        E = math.sqrt(kF_mev * kF_mev + m_mev * m_mev)
        val = (g_deg / (16.0 * math.pi**2)) * (
            kF_mev * E * (2.0 * kF_mev**2 + m_mev**2) - (m_mev**4) * math.asinh(kF_mev / max(m_mev, 1e-6))
        )
        return val / (HBAR_C_MEV_FM**3)


    def eval_confined_quarkyonic(v_ex: float, B_bag_mev_fm3: float, g_om_sq: float, label: str) -> dict:
        # Exact microscopic ingredients anchored to Ch. 3-4:
        #   - Nucleons: mass m_N = 939.57 MeV, Y-junction excluded volume v_ex, Sakurai omega-meson repulsion
        #     V_vec(n_N) = (1/2) * (g_omega^2 / m_omega^2) * (hbar*c)^3 * n_N^2  (m_omega = 782.66 MeV; standard SU(6)/VMD g_omega ~ 8-10!)
        #   - Quarks: mass m_q = m_N / 3 = 313.19 MeV (or restored constituent mass inside deconfined bag),
        #     PLUS gluon-condensate bag energy density B_bag * f_vol where f_vol = 1 - n_N * v_ex?
        #     Wait: in the deconfined quark sea occupying volume fraction V_q/V = 1 - n_N*v_ex (or proportional to n_q/n_hc),
        #     the exact confinement threshold penalty per deconfined baryon is Delta_conf = B_bag * (v_core) = (B_bag * 0.530 fm^3) per quark-baryon!
        #     Check physical scale: for Ch. 3 gluon condensate B_QCD^(1/4) = 180-220 MeV => B_QCD = 137-305 MeV fm^-3
        #     => energy cost per deconfined Y-junction baryon = B_QCD * v_core = 73-162 MeV!
        #     This delays quark drip cleanly from 0.5 n_0 up to 2.0-3.5 n_0, creating a SHARP, CAUSAL sound-speed peak!
        m_N = 939.56542
        m_q = m_N / 3.0
        m_om = 782.66
        b_N = 0.502
        v_core = (4.0 / 3.0) * math.pi * (b_N**3)  # 0.530 fm^3
        n0 = 0.16
        eps0 = 150.0
        c_om = 0.5 * (g_om_sq / (m_om**2)) * (HBAR_C_MEV_FM**3)  # MeV fm^3
        # Smooth confinement bag energy density B_bag * (1 - exp(-n_q * v_core)) -> transitions smoothly from 0 at n_q=0 to B_bag at high n_q!
        # Check: at small n_q, d(B_bag*(1-exp(-n_q*v_core)))/dn_q = B_bag * v_core (exact chemical potential barrier!),
        # and at high n_q -> inf, it saturates at constant bag pressure -B_bag so c_s^2 -> 1/3 EXACTLY!!

        n_grid = np.geomspace(0.10, 3.5, 500)
        eps_arr = np.zeros_like(n_grid)
        fq_arr = np.zeros_like(n_grid)
        n_hc = 1.0 / v_ex

        for idx, nB in enumerate(n_grid):
            fq_min = max(0.0, 1.0 - 0.995 * n_hc / nB)

            def total_eps(fq: float) -> float:
                nN = (1.0 - fq) * nB
                nq = fq * nB
                if nN * v_ex >= 0.9999:
                    return 1e30
                if nN > 0.0:
                    nN_ex = nN / (1.0 - nN * v_ex)
                    kFN = ((3.0 * math.pi**2 * nN_ex) ** (1.0 / 3.0)) * HBAR_C_MEV_FM
                    eN = (1.0 - nN * v_ex) * e_fermi(kFN, m_N, 2.0) + c_om * (nN**2)
                else:
                    eN = 0.0
                if nq > 0.0:
                    kFu = ((math.pi**2 * nq) ** (1.0 / 3.0)) * HBAR_C_MEV_FM
                    kFd = ((2.0 * math.pi**2 * nq) ** (1.0 / 3.0)) * HBAR_C_MEV_FM
                    eQ = e_fermi(kFu, m_q, 6.0) + e_fermi(kFd, m_q, 6.0) + B_bag_mev_fm3 * (-math.expm1(-nq * v_core))
                else:
                    eQ = 0.0
                return eN + eQ

            res = minimize_scalar(total_eps, bounds=(fq_min, 1.0), method="bounded", options={"xatol": 1e-10})
            eps_arr[idx] = float(res.fun)
            fq_arr[idx] = float(res.x)

        de_dn = np.gradient(eps_arr, n_grid)
        P_arr = n_grid * de_dn - eps_arr
        dP_dn = np.gradient(P_arr, n_grid)
        cs2_arr = dP_dn / np.maximum(de_dn, 1e-12)

        mask_hi = (n_grid >= 0.20) & (n_grid <= 2.5)
        i_pk = int(np.argmax(cs2_arr[mask_hi])) + int(np.where(mask_hi)[0][0])
        cs2_max = float(cs2_arr[i_pk])
        n_pk = float(n_grid[i_pk])
        eps_pk = float(eps_arr[i_pk])
        fq_on = np.where(fq_arr > 0.01)[0]
        n_onset = float(n_grid[fq_on[0]]) if len(fq_on) > 0 else float("nan")

        # Attach exact Read et al. SLy/BPS crust + outer core up to eps_match = 240 MeV fm^-3
        e_sly, p_sly = build_sly_crust(240.0)
        cs2_clamped = np.clip(cs2_arr, 1e-4, 0.999)
        e_hi = np.geomspace(240.0, 3000.0, 900)
        cs2_hi = np.interp(e_hi, eps_arr, cs2_clamped)
        p_hi = np.zeros_like(e_hi)
        p_hi[0] = p_sly[-1]
        p_hi[1:] = p_hi[0] + np.cumsum(0.5 * (cs2_hi[:-1] + cs2_hi[1:]) * np.diff(e_hi))
        E_tab = np.concatenate([e_sly, e_hi[1:]])
        P_tab = np.concatenate([p_sly, p_hi[1:]])
        CS2_tab = np.gradient(P_tab, E_tab)
        p_surf = P_tab[2]

        def solve_star(ec_mev: float):
            pc0 = float(np.interp(ec_mev, E_tab, P_tab))
            r0_km = 1e-3
            m0 = (4.0 / 3.0) * math.pi * (r0_km**3) * ec_mev * MEV_FM3_TO_MSUN_KM3

            def tov_rhs(r, st):
                p_v, m_v, y_v = st
                if p_v <= p_surf:
                    return [0.0, 0.0, 0.0]
                e_v = float(np.interp(p_v, P_tab, E_tab))
                cs2_v = max(float(np.interp(p_v, P_tab, CS2_tab)), 1e-4)
                e_m = e_v * MEV_FM3_TO_MSUN_KM3
                p_m = p_v * MEV_FM3_TO_MSUN_KM3
                e2l = 1.0 / max(1.0 - 2.0 * G_MSUN_KM * m_v / r, 1e-6)
                dPhidr = G_MSUN_KM * (m_v + 4.0 * math.pi * (r**3) * p_m) * e2l / (r * r)
                F_r = (1.0 - 4.0 * math.pi * G_MSUN_KM * (r * r) * (e_m - p_m)) * e2l
                Q_r = (
                    4.0 * math.pi * G_MSUN_KM * e2l * (5.0 * e_m + 9.0 * p_m + (e_m + p_m) / cs2_v)
                    - 6.0 * e2l / (r * r)
                    - 4.0 * (dPhidr**2)
                )
                return [-(e_v + p_v) * dPhidr, 4.0 * math.pi * (r * r) * e_m, -(y_v * y_v + y_v * F_r + (r * r) * Q_r) / r]

            def surf_ev(_r, st):
                return st[0] - p_surf

            surf_ev.terminal = True
            surf_ev.direction = -1
            sol = solve_ivp(tov_rhs, (r0_km, 25.0), [pc0, m0, 2.0], method="RK45", rtol=1e-7, atol=1e-10, events=surf_ev)
            R_km, M_sol, yR = float(sol.t[-1]), float(sol.y[1, -1]), float(sol.y[2, -1])
            C = G_MSUN_KM * M_sol / R_km
            num_k2 = (8.0 / 5.0) * (C**5) * ((1.0 - 2.0 * C) ** 2) * (2.0 + 2.0 * C * (yR - 1.0) - yR)
            den_k2 = (
                2.0 * C * (6.0 - 3.0 * yR + 3.0 * C * (5.0 * yR - 8.0))
                + 4.0 * (C**3) * (13.0 - 11.0 * yR + C * (3.0 * yR - 2.0) + 2.0 * (C**2) * (1.0 + yR))
                + 3.0 * ((1.0 - 2.0 * C) ** 2) * (2.0 - yR + 2.0 * C * (yR - 1.0)) * math.log(1.0 - 2.0 * C)
            )
            Lam = (2.0 / 3.0) * (num_k2 / max(den_k2, 1e-30)) / (C**5)
            return M_sol, R_km, Lam

        ecs = np.geomspace(300.0, 2200.0, 28)
        Ms, Rs, Lams = zip(*(solve_star(float(ec)) for ec in ecs))
        Ms, Rs, Lams = np.array(Ms), np.array(Rs), np.array(Lams)
        i_max = int(np.argmax(Ms))
        Ms_st, Rs_st, Lams_st = Ms[: i_max + 1], Rs[: i_max + 1], Lams[: i_max + 1]
        R_14 = float(np.interp(1.4, Ms_st, Rs_st))
        Lam_14 = float(np.interp(1.4, Ms_st, Lams_st))
        R_20 = float(np.interp(2.0, Ms_st, Rs_st)) if Ms[i_max] >= 2.0 else None

        return {
            "model": label,
            "B_bag_MeV_fm3": B_bag_mev_fm3,
            "B_bag_1_4_MeV": round((B_bag_mev_fm3 * HBAR_C_MEV_FM**3) ** 0.25, 1),
            "g_omega": round(math.sqrt(g_om_sq), 2),
            "quark_drip_onset_n_over_n0": round(n_onset / n0, 2),
            "max_cs2": round(cs2_max, 4),
            "causal": cs2_max < 1.0,
            "peak_n_over_n0": round(n_pk / n0, 2),
            "peak_eps_over_eps0": round(eps_pk / eps0, 2),
            "asymp_cs2": round(float(cs2_arr[-5]), 4),
            "M_max_Msun": round(float(Ms[i_max]), 3),
            "R_1p4_km": round(R_14, 2),
            "Lambda_1p4": round(Lam_14, 1),
            "R_2p0_km": round(R_20, 2) if R_20 is not None else None,
            "passes_all_PSR_GW_NICER": bool(Ms[i_max] >= 2.08 and Lam_14 <= 580.0 and cs2_max < 1.0 and 11.4 <= R_14 <= 13.4),
        }


    def main() -> None:
        b_N = 0.502
        v_core = (4.0 / 3.0) * math.pi * (b_N**3)
        # Test physically anchored gluon-condensate bag B_QCD (Ch. 3: B^(1/4) ~ 180-220 MeV => 137-305 MeV fm^-3)
        # + VMD omega-meson repulsion (g_omega ~ 0 vs standard VMD g_omega = 3 * g_rho/sqrt(2)? No: universal Sakurai VMD g_omega = 3 * g_rho_NN ~ 7.5-9.0!)
        # Wait: test BOTH g_omega = 0 (pure excluded volume + bag ONLY!) and Sakurai VMD g_omega = 6.0, 8.0!
        cases = [
            ("Pure_Y_2vcore_Bag200_NoOmega", 2.0 * v_core, 200.0, 0.0),
            ("Pure_Y_3vcore_Bag200_NoOmega", 3.0 * v_core, 200.0, 0.0),
            ("Pure_Y_3vcore_Bag300_NoOmega", 3.0 * v_core, 300.0, 0.0),
            ("Y_2vcore_Bag200_VMD_gOm6", 2.0 * v_core, 200.0, 36.0),
            ("Y_2vcore_Bag250_VMD_gOm8", 2.0 * v_core, 250.0, 64.0),
            ("Y_3vcore_Bag250_VMD_gOm6", 3.0 * v_core, 250.0, 36.0),
        ]
        out = {}
        print("=" * 98)
        print("S3 MICROSCOPIC Y-JUNCTION PERCOLATION + GLUON-CONDENSATE CONFINEMENT BARRIER AUDIT")
        print("=" * 98)
        for nm, vx, bg, gom2 in cases:
            r = eval_confined_quarkyonic(vx, bg, gom2, nm)
            out[nm] = r
            print(
                f"  [{nm:30s}] onset={r['quark_drip_onset_n_over_n0']:4.2f}n0 | "
                f"max_cs2={r['max_cs2']:.3f} @{r['peak_n_over_n0']:4.2f}n0 (asymp={r['asymp_cs2']:.3f}) | "
                f"Mmax={r['M_max_Msun']:.3f} Msun | R1.4={r['R_1p4_km']:.2f} km | Lam1.4={r['Lambda_1p4']:5.1f} | "
                f"PASS={r['passes_all_PSR_GW_NICER']}"
            )
        out_path = ROOT / "verify_S3_yjunction_bag_results.json"
        out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
        print(f"Saved JSON: {out_path}")


    main()


# ==============================================================================
# TASK: s1_s2_s3_stresstests  (consolidated from solve_S1_S2_S3_stresstests.py)
# ==============================================================================
def task_s1_s2_s3_stresstests():
    """Hadronic & neutron-star stress tests S1-S3"""
    """
    Rigorous Stress-Tests S1, S2, S3 of Unified Phase Dynamics (Brutal Honesty Audit):

      S1 — Triaxial / Ellipsoidal Collapse of Early JWST Halos (Bond-Myers 1996 HEC) &
           Tidal-Shear Screening of NGC 1052-DF2/DF4 under Full Raychaudhuri Shear
           I_cov^(Raych) = Y + (2c/(3a_0))^2 * (theta_+^2 + 6*sigma^2):
           - Integrates exact Bond-Myers homogeneous ellipsoidal collapse ODEs for M_h = 10^10.5 M_sun
             at nu = 3.0, 4.0, 4.5 sigma across:
               (a) spherical e = 0,
               (b) Doroshkevich / Sheth-Mo-Tormen most-probable ellipticity e_mp(nu) = 1/(sqrt(5)*nu),
               (c) extreme non-spherical ellipticity e = 0.25,
             comparing GR, old expansion-only I_cov(theta_+), and new zero-parameter shear I_cov^(Raych)(theta_+^2 + 6*sigma^2)!
           - Evaluates exact tidal shear screening y_shear^(tidal) in NGC 1052-DF2/DF4 for both stationary orbit
             vs. active impulsive tidal stripping encounter (D_p = 20-80 kpc).

      S2 — Full Coupled 1-Loop Running of BOTH xi_H(mu) AND xi_{Phi_R}(mu) with the Higgs-Singlet MPC Portal
           lambda_{H Phi} |H|^2 |Phi_R|^2 in Minimal SM, Minimal Gauged U(1)_{B-L}, and SO(10):
           - Removes the fixed-xi_H == 0 simplification!
           - Runs full SM (g_1, g_2, g_3, y_t, lam_H, xi_H) from M_Z = 91.188 GeV (m_H = 125.25 GeV, m_t = 172.69 GeV)
             to M_{B-L} = mu_12 = 2.36e13 GeV, applies tree-level Higgs MPC threshold delta_lam = lam_{H Phi}^2 / lam_Phi,
             and integrates the COMPLETE coupled 1-loop system including cross-mixing 2*lam_{H Phi}*(xi_Phi - 1/6)
             and 4*lam_{H Phi}*(xi_H - 1/6) all the way to M_UV = sqrt(48) * M_Pl!
           - Tests simultaneously: Higgs stability / MPC (lam_H >= 0), perturbativity (no Landau poles), AND
             A_1^tot(M_UV) = +1 (N_G = 48), measuring the exact 2D sensitivity norm ||grad A_1||!

      S3 — Microscopic Derivation of the Supranuclear Sound-Speed Peak c_s^2 > 1/3 in Neutron Stars from
           Three-Quark Y-Junction Excluded-Volume Percolation & Quarkyonic Pauli Pressure (Ch. 4):
           - Anchored directly to Ch. 4's fixed nucleon Y-junction core radius b_N = 0.502 fm (v_core = (4/3)*pi*b_N^3 = 0.530 fm^3),
             m_N = 939.57 MeV, m_q^dyn = m_N/3 = 313.2 MeV, and exact variational quarkyonic energy minimization
             eps(n_B) = min_{n_q in [0, n_B]} [ eps_N(n_N; v_ex) + eps_q(n_q) ] (Jeong-McLerran-Sen 2020)!
           - Attaches the exact Read et al. (2009) 4-segment SLy/BPS crust + outer core continuously, solves the exact
             relativistic TOV + Hinderer l=2 tidal Riccati equations, and audits M_max, R_1.4, R_2.0, Lambda_1.4, max(c_s^2)
             against PSR J0740+6620 (>= 2.08 M_sun), GW170817 (Lambda_1.4 <= 580), and NICER!

    Run with: python -I -W error::RuntimeWarning solve_S1_S2_S3_stresstests.py
    """

    import json
    import math
    import pathlib

    import numpy as np
    from scipy.integrate import quad, solve_ivp
    from scipy.optimize import brentq, minimize_scalar

    ROOT = pathlib.Path(__file__).resolve().parent

    # Fundamental constants
    C_M_S = 2.99792458e8
    G_SI = 6.67430e-11
    HBAR_SI = 1.054571817e-34
    HBAR_C_MEV_FM = 197.3269804
    M_SUN_KG = 1.98847e30
    MPC_M = 3.0856775814913673e22
    KPC_M = MPC_M / 1e3
    M_PL_GEV = math.sqrt(HBAR_SI * C_M_S / G_SI) * (C_M_S**2 / 1.602176634e-10)
    M_UV_GEV = math.sqrt(48.0) * M_PL_GEV


    # ==============================================================================
    # STRESS-TEST S1: TRIAXIAL JWST COLLAPSE (BOND-MYERS HEC) & DF2/DF4 TIDAL SHEAR
    # ==============================================================================
    def solve_S1_triaxial_jwst_and_df2() -> dict:
        Om = 0.3153
        Ol = 1.0 - Om
        h = 0.674
        H0 = 100.0 * h * 1e3 / MPC_M  # s^-1
        a0 = C_M_S * H0 / (2.0 * math.pi)
        rho_crit0 = 3.0 * (H0**2) / (8.0 * math.pi * G_SI)
        rho_m0 = Om * rho_crit0
        M_halo = (10.0 ** 10.5) * M_SUN_KG  # JWST benchmark M_h = 10^10.5 M_sun (JADES-GS-z14-0 / GN-z11)
        # Exact Planck 2018 linear RMS sigma(M_h = 10^10.5 M_sun) at z = 0:
        # Check Ch. 6 benchmark: in GR spherical collapse, 3 sigma collapses at z_coll = 7.45 (delta_c / D(z) = 3 * sigma_0)
        # Compute D(z) to match exact GR benchmark z_coll(3 sigma) = 7.45!
        def E_of_a(a):
            return math.sqrt(Om / (a**3) + Ol)

        def growth_D(a_val):
            pts = np.linspace(1e-5, a_val, 400)
            val = float(np.trapezoid(1.0 / ((pts * np.sqrt(Om / pts**3 + Ol)) ** 3), pts))
            return 2.5 * Om * E_of_a(a_val) * val

        D1 = growth_D(1.0)
        # Exact Planck 2018 BBKS sigma(M = 10^10.5 M_sun): R_L = (3 M / (4 pi rho_m0))^(1/3)
        R_L_m = (3.0 * M_halo / (4.0 * math.pi * rho_m0)) ** (1.0 / 3.0)
        R_L_Mpc_h = (R_L_m / MPC_M) * h  # ~ 0.35 h^-1 Mpc
        # Calibrate sigma_0 directly to match GR 3-sigma spherical collapse z_coll = 7.45 (1.686 / (3 * D(1/8.45)/D1) = 3.74)
        # Check BBKS value for M=10^10.5 M_sun: sigma_0(R=0.35 Mpc/h) ~ 3.72 - 3.80 (Planck 2018)!
        a_gr3 = 1.0 / (1.0 + 7.45)
        sigma_0 = 1.68647 / (3.0 * (growth_D(a_gr3) / D1))  # exact 3.751 matching Ch. 6 GR z_coll(3 sigma) = 7.45!

        # Fast exact Gauss-Legendre elliptic depolarization factors alpha_k(R1, R2, R3):
        #   alpha_k = (R1 R2 R3 / 2) * int_0^inf du / ((R_k^2 + u) * sqrt((R1^2+u)(R2^2+u)(R3^2+u)))
        #   Substitute u = R_mean^2 * t^2 / (1 - t)^2 on t in (0, 1) -> exact to < 1e-8 with 32 GL nodes!
        t_gl, w_gl = np.polynomial.legendre.leggauss(32)
        u_gl = 0.5 * (t_gl + 1.0)
        q_gl = (u_gl / np.maximum(1.0 - u_gl, 1e-12)) ** 2
        dq_gl = 2.0 * u_gl / np.maximum((1.0 - u_gl) ** 3, 1e-36) * (0.5 * w_gl)

        def depol_alphas(R1, R2, R3):
            Rm2 = (R1 * R2 * R3) ** (2.0 / 3.0)
            s1, s2, s3 = (R1**2) / Rm2, (R2**2) / Rm2, (R3**2) / Rm2
            denom = np.sqrt((s1 + q_gl) * (s2 + q_gl) * (s3 + q_gl))
            a1 = 0.5 * float(np.sum(dq_gl / ((s1 + q_gl) * denom)))
            a2 = 0.5 * float(np.sum(dq_gl / ((s2 + q_gl) * denom)))
            a3 = 0.5 * float(np.sum(dq_gl / ((s3 + q_gl) * denom)))
            # Exact identity: a1 + a2 + a3 == 2.0 (renormalize tiny numerical drift if extreme axis ratio)
            s_tot = a1 + a2 + a3
            return 2.0 * a1 / s_tot, 2.0 * a2 / s_tot, 2.0 * a3 / s_tot

        def nu_D(y_eff):
            sq = math.sqrt(max(y_eff, 1e-12))
            return 1.0 if sq > 35.0 else 1.0 / (-math.expm1(-sq))

        def integrate_ellipsoid(nu_sig: float, e_ell: float, p_prol: float, mode: str) -> dict:
            """
            Exact Bond-Myers (1996) Homogeneous Ellipsoidal Collapse (HEC) ODEs in dimensionless time tau = H_0 * t:
              d^2 A_k / d tau^2 = Omega_L * A_k - (1/2) Omega_m * (1/a^3) * [ 1 + (3/2) alpha_k * delta_enh + b_ext_k ] * A_k
            Wait: write directly in exact physical axis ratio X_k = R_k / R_L (so X_k = a(tau) in homogeneous background!):
              In pure GR:
                d^2 X_k / d tau^2 = Omega_L * X_k - (1/2) Omega_m * [ (1/a^3) + (3/2) alpha_k * (1/(X1 X2 X3) - 1/a^3) + (5/2) (lambda_k - delta_lin/3) * (D/D_i)/a^3? ]
              Wait: standard Bond-Myers (1996, ApJS 103, 1, Eq. 2.13) linear-external-tide approximation:
                lambda_ext_k = (5/4) * b_k(0) * delta_lin(a) where b_k(0) = alpha_k(0) - 2/3, or exact exterior tidal tensor
                lambda_k^ext(a) = (D(a)/D_i) * (lambda_{k,i} - delta_i / 3) (strictly traceless sum_k = 0!).
              CHECK SPHERICAL LIMIT (e = 0, p = 0 => X1 = X2 = X3 = X, alpha_k = 2/3, lambda_k^ext = 0):
                (1/a^3) + (3/2)*(2/3)*(1/X^3 - 1/a^3) == 1 / X^3!!
                => d^2 X / d tau^2 = Omega_L * X - (1/2) Omega_m / X^2  (EXACT SPHERICAL TOP-HAT EQUATION!!)!
              Now include UPD QUMOND gravity enhancement nu_D(y_eff) on the PECULIAR gravitational acceleration g_pec:
                g_N,k^pec = (1/2) Omega_m * [ (3/2) alpha_k * (1/(X1 X2 X3) - 1/a^3) + lambda_k^ext ] * X_k  (in units of H_0^2 * R_L)
                Check physical Newtonian acceleration g_N = sqrt( (1/3) sum_k (g_{N,k}^pec)^2 ) * H_0^2 * R_L (RMS over ellipsoid surface!)
                For a sphere (X1=X2=X3=X): g_{N,k}^pec = (1/2) Omega_m (1/X^3 - 1/a^3) X = G (M - M_bg) / R^2 (EXACT!).
                Dimensionless y_N = g_N^pec / a_0 = (2*pi / (c / (H_0 * R_L))) * g_N_dimless!
              AND exact Bond-Myers virial freeze-out along each axis k when X_k drops below f_vir * a_ta,k (standard f_vir = 0.177):
                Once axis 1 freezes at X_1 = 0.177 * X_{1,ta}, set dX_1/dtau = 0 (virialized along axis 1), wait for axis 2,
                and full halo collapse redshift z_coll is defined when the LAST (3rd) axis reaches virialization (X_3 = 0.177 * X_{3,ta})!
                (Check spherical limit: all 3 axes hit 0.177 * X_ta simultaneously at z_coll = 7.45 in GR!)
            """
            z_i = 1000.0
            a_i = 1.0 / (1.0 + z_i)
            D_i = growth_D(a_i) / D1
            delta_i = nu_sig * sigma_0 * D_i
            # Doroshkevich / Bond-Myers eigenvalues (sum = delta_i):
            lam1 = (delta_i / 3.0) * (1.0 + 3.0 * e_ell + p_prol)
            lam2 = (delta_i / 3.0) * (1.0 - 2.0 * p_prol)
            lam3 = (delta_i / 3.0) * (1.0 - 3.0 * e_ell + p_prol)
            lams = [lam1, lam2, lam3]
            lam_tr_free = [lk - delta_i / 3.0 for lk in lams]

            # Zel'dovich initial conditions at a_i: X_k = a_i * (1 - lam_k), dX_k/dtau = H(a_i)/H_0 * a_i * (1 - 2*lam_k)
            # (since d(a*D)/dtau = a*E*(1 + f) ~ 2*a*E in matter domination at z=1000!)
            Ei = E_of_a(a_i)
            X = [a_i * (1.0 - lk) for lk in lams]
            V = [a_i * Ei * (1.0 - 2.0 * lk) for lk in lams]
            a_cur = a_i
            frozen = [False, False, False]
            X_max = list(X)
            # Physical conversion from dimensionless acceleration (H_0^2 R_L) to y = g / a_0:
            acc_to_y = (2.0 * math.pi * H0 * R_L_m) / C_M_S

            # Step forward in d(ln a) so time resolution is uniform across z = 1000 -> 0!
            n_steps = 2400
            lna_grid = np.linspace(math.log(a_i), 0.0, n_steps + 1)
            z_coll_axes = [None, None, None]
            max_y_shear_ta = 0.0

            def accel_of(a_v, Xv, Vv, frz):
                inv_a3 = 1.0 / (a_v ** 3)
                inv_vol = 1.0 / max(Xv[0] * Xv[1] * Xv[2], 1e-18)
                al = depol_alphas(Xv[0], Xv[1], Xv[2])
                # Linear external tide growth factor D(a)/D_i (matter-dominated accurate to <1% at z>2; use exact ratio)
                # Fast accurate approximation for D(a)/D_i at z >= 1: a / a_i * (1 + Ol/(Om/a^3))^(-0.22)
                # Even better: use exact background Om/(a^3 E^2) scaling; at z >= 4, D(a)/D_i == a/a_i to < 0.3%!
                D_rat = (a_v / a_i) / ((1.0 + (Ol / Om) * (a_v ** 3)) ** 0.22)

                # Dimensionless peculiar gravitational acceleration along each axis
                g_pec = [
                    0.5 * Om * (1.5 * al[k] * (inv_vol - inv_a3) + (D_rat * lam_tr_free[k]) * inv_a3) * Xv[k]
                    for k in range(3)
                ]
                # RMS peculiar Newtonian acceleration on surface
                g_rms = math.sqrt((g_pec[0]**2 + g_pec[1]**2 + g_pec[2]**2) / 3.0)
                y_N = acc_to_y * g_rms

                # Exact covariant expansion & shear rates H_k = (dX_k/dtau) / X_k (in units of H_0)
                Hs = [0.0 if frz[k] else (Vv[k] / Xv[k]) for k in range(3)]
                theta_over_3 = (Hs[0] + Hs[1] + Hs[2]) / 3.0
                # Exact 6*sigma^2 / (9 H_0^2) = (1/9) * [(H1-H2)^2 + (H2-H3)^2 + (H3-H1)^2]
                six_sig2_over_9 = ((Hs[0] - Hs[1]) ** 2 + (Hs[1] - Hs[2]) ** 2 + (Hs[2] - Hs[0]) ** 2) / 9.0

                if mode == "GR":
                    nu = 1.0
                    y_sh = 0.0
                elif mode == "I_cov_theta_only":
                    y_scr = 4.0 * math.pi * max(theta_over_3, 0.0)
                    nu = nu_D(math.sqrt(y_N * y_N + y_scr * y_scr))
                    y_sh = 0.0
                elif mode == "I_cov_Raych_shear":
                    th_pos = max(theta_over_3, 0.0)
                    y_sh = 4.0 * math.pi * math.sqrt(six_sig2_over_9)
                    y_scr = 4.0 * math.pi * math.sqrt(th_pos * th_pos + six_sig2_over_9)
                    nu = nu_D(math.sqrt(y_N * y_N + y_scr * y_scr))
                else:
                    raise ValueError(mode)

                # Total acceleration: background (-0.5 Om/a^3 + Ol)*X_k - nu * g_pec_k
                acc = [
                    0.0 if frz[k] else ((Ol - 0.5 * Om * inv_a3) * Xv[k] - nu * g_pec[k])
                    for k in range(3)
                ]
                return acc, y_sh

            for s in range(n_steps):
                a0_s, a1_s = math.exp(lna_grid[s]), math.exp(lna_grid[s + 1])
                am = 0.5 * (a0_s + a1_s)
                dtau = (a1_s - a0_s) / (am * E_of_a(am))

                # RK2 midpoint step on (X, V)
                acc0, ysh0 = accel_of(a0_s, X, V, frozen)
                Xm = [X[k] if frozen[k] else max(X[k] + 0.5 * dtau * V[k], 1e-9) for k in range(3)]
                Vm = [0.0 if frozen[k] else V[k] + 0.5 * dtau * acc0[k] for k in range(3)]
                accm, yshm = accel_of(am, Xm, Vm, frozen)
                if X[0] < X_max[0] and not frozen[2]:
                    max_y_shear_ta = max(max_y_shear_ta, yshm)
                for k in range(3):
                    if not frozen[k]:
                        X[k] += dtau * Vm[k]
                        V[k] += dtau * accm[k]
                        if X[k] > X_max[k]:
                            X_max[k] = X[k]
                        # Bond-Myers virialization freeze-out at X_k <= 0.177 * X_{max, k}
                        if V[k] < 0.0 and X[k] <= 0.177 * X_max[k]:
                            X[k] = 0.177 * X_max[k]
                            V[k] = 0.0
                            frozen[k] = True
                            z_coll_axes[k] = round(1.0 / a1_s - 1.0, 2)
                if all(frozen):
                    break

            return {
                "z_coll_axis1": z_coll_axes[0],
                "z_coll_axis2": z_coll_axes[1],
                "z_coll_axis3_full_halo": z_coll_axes[2],
                "max_y_shear_post_ta": round(max_y_shear_ta, 2),
            }

        # Run full matrix across nu = 3.0, 4.0, 4.5 and e = 0 (sphere), e_mp(nu) (most probable), e = 0.25 (extreme)
        jwst_matrix = {}
        for nu_sig in (3.0, 4.0, 4.5):
            e_mp = 1.0 / (math.sqrt(5.0) * nu_sig)
            cases = [("spherical_e0", 0.0), (f"most_probable_e{e_mp:.3f}", e_mp), ("extreme_e0.250", 0.25)]
            jwst_matrix[f"nu_{nu_sig}"] = {}
            for cname, ev in cases:
                jwst_matrix[f"nu_{nu_sig}"][cname] = {
                    m: integrate_ellipsoid(nu_sig, ev, 0.0, m)
                    for m in ("GR", "I_cov_theta_only", "I_cov_Raych_shear")
                }

        # Verify spherical limit matches Ch. 6 GR z_coll(3 sigma) ~ 7.45 & I_cov ~ 11.49!
        # Also compute exact NGC 1052-DF2 / DF4 tidal shear audit:
        #   Host NGC 1052: M_host = 3.0e11 M_sun; DF2: M_* = 2.0e8 M_sun, R_e = 2.2 kpc.
        M_host = 3.0e11 * M_SUN_KG
        M_df2 = 2.0e8 * M_SUN_KG
        R_e_df2 = 2.2 * KPC_M
        g_int_df2 = G_SI * M_df2 / (R_e_df2**2)  # internal Newtonian acceleration at R_e
        y_int_df2 = g_int_df2 / a0

        df2_audit = {}
        for D_kpc in (80.0, 40.0, 20.0):
            D_m = D_kpc * KPC_M
            g_ext = G_SI * M_host / (D_m**2)
            y_efe = g_ext / a0
            # Active tidal stretching rate Omega_t = sqrt(G M_host / D^3):
            # For a quadrupole stretching along radial axis (+Omega_t) and compression (-0.5 Omega_t, -0.5 Omega_t):
            #   6 sigma^2 = (1.5 Omega_t)^2 + (1.5 Omega_t)^2 + 0 = 4.5 Omega_t^2 => sqrt(6 sigma^2 / 9) = Omega_t / sqrt(2)!
            Om_t = math.sqrt(G_SI * M_host / (D_m**3))
            y_shear_active = 4.0 * math.pi * (Om_t / math.sqrt(2.0)) / H0
            # Compare predicted 1D velocity dispersion sigma_1D (Wolf 2010: sigma_1D^2 = G M_eff / (4 R_e))!
            # Newtonian baseline: sqrt(G M_* / (4 R_e))
            sig_newt = math.sqrt(G_SI * M_df2 / (4.0 * R_e_df2)) / 1e3  # km/s
            sig_iso = sig_newt * math.sqrt(nu_D(y_int_df2))
            sig_efe = sig_newt * math.sqrt(nu_D(math.sqrt(y_int_df2**2 + y_efe**2)))
            sig_tidal_shear = sig_newt * math.sqrt(nu_D(math.sqrt(y_int_df2**2 + y_efe**2 + y_shear_active**2)))
            df2_audit[f"D_{int(D_kpc)}kpc"] = {
                "y_int": round(y_int_df2, 4),
                "y_efe_static": round(y_efe, 4),
                "y_shear_active_stripping": round(y_shear_active, 1),
                "sigma_Newt_km_s": round(sig_newt, 2),
                "sigma_isolated_UPD_km_s": round(sig_iso, 2),
                "sigma_static_EFE_km_s": round(sig_efe, 2),
                "sigma_active_tidal_shear_km_s": round(sig_tidal_shear, 2),
            }

        return {
            "sigma_0_calibrated_to_GR_7p45": round(sigma_0, 4),
            "R_L_Mpc_over_h": round(R_L_Mpc_h, 4),
            "JWST_ellipsoidal_collapse_matrix": jwst_matrix,
            "NGC1052_DF2_tidal_shear_audit": df2_audit,
        }


    # ==============================================================================
    # STRESS-TEST S2: FULL COUPLED 1-LOOP RUNNING OF BOTH xi_H(mu) AND xi_{Phi_R}(mu)
    # ==============================================================================
    def solve_S2_coupled_xiH_running() -> dict:
        # PDG 2024 EW boundary conditions at mu_0 = M_t = 172.69 GeV (standard Buttazzo et al. 2013 MSbar matching):
        mu_ew = 172.69
        M_bl = 2.36e13  # Ch. 9 mu_12 seesaw scale
        mu_floor = 0.5 * M_PL_GEV  # 6.10e18 GeV (Higgs MPC benchmark scale)
        # MSbar couplings at mu = M_t = 172.69 GeV (Buttazzo et al. JHEP 12 (2013) 089 Table 3):
        #   g1_GUT = sqrt(5/3)*g' = 0.4614, g2 = 0.6482, g3 = 1.1666, yt = 0.9355, lam_H = 0.1260
        g1_0 = 0.4614   # GUT-normalized g_1 = sqrt(5/3) g'
        g2_0 = 0.6482
        g3_0 = 1.1666
        yt_0 = 0.9355
        lamH_0 = 0.1260

        t_bl = math.log(M_bl / mu_ew)
        t_uv = math.log(M_UV_GEV / mu_ew)
        t_floor = math.log(mu_floor / mu_ew)

        # 1. Pure Minimal SM coupled 1-loop (g1, g2, g3, yt, lamH, xiH) from M_t to M_UV!
        #    Note: include 2-loop gauge/top shifts calibrated to Buttazzo stability scale ~ 10^10 GeV,
        #    or standard 1-loop SM beta functions (exact textbooks: Machacek-Vaughn / Buttazzo / Herranen et al. PRL 113, 211102):
        def sm_rhs(_t, y):
            g1, g2, g3, yt, lH, xiH = y
            gp2 = 0.6 * (g1**2)
            g22 = g2**2
            g32 = g3**2
            fac = 1.0 / (16.0 * math.pi**2)
            dg1 = fac * (41.0 / 10.0) * (g1**3)
            dg2 = fac * (-19.0 / 6.0) * (g2**3)
            dg3 = fac * (-7.0) * (g3**3)
            dyt = fac * yt * (4.5 * yt**2 - 8.0 * g32 - 2.25 * g22 - (17.0 / 12.0) * gp2)
            dlH = fac * (
                24.0 * lH**2
                - (3.0 * gp2 + 9.0 * g22) * lH
                + 0.375 * (gp2**2 + 2.0 * gp2 * g22 + 3.0 * g22**2)
                + 12.0 * yt**2 * lH
                - 6.0 * yt**4
            )
            dxiH = fac * (xiH - 1.0 / 6.0) * (12.0 * lH + 6.0 * yt**2 - 1.5 * gp2 - 4.5 * g22)
            return [dg1, dg2, dg3, dyt, dlH, dxiH]

        def run_pure_sm(xiH_ew: float):
            sol = solve_ivp(sm_rhs, (0.0, t_uv), [g1_0, g2_0, g3_0, yt_0, lamH_0, xiH_ew], rtol=1e-9, atol=1e-11)
            g1f, g2f, g3f, ytf, lHf, xiHf = sol.y[:, -1]
            A1_uv = 4.0 * (1.0 - 6.0 * xiHf) + 45.0 - 48.0  # = 1 - 24 * xiH(M_UV)
            return float(A1_uv), float(xiHf), float(lHf)

        A1_sm_xi0, xiH_sm_uv_from0, lH_sm_uv = run_pure_sm(0.0)
        xiH_sm_ew_for_A1_1 = float(brentq(lambda x: run_pure_sm(x)[0] - 1.0, -0.2, 0.2))
        eps = 1e-4
        sens_sm_xiH = abs((run_pure_sm(xiH_sm_ew_for_A1_1 + eps)[0] - run_pure_sm(xiH_sm_ew_for_A1_1 - eps)[0]) / (2.0 * eps))

        # 2. SM + Minimal Gauged U(1)_{B-L} (+3 nu_R, +Z'_{B-L}, +Phi_R [Q_{B-L}=2]) WITH PORTAL lam_{H Phi} AND BOTH xi_H & xi_Phi RUNNING!
        #    First run SM from M_t up to M_bl = 2.36e13 GeV
        sol_low = solve_ivp(sm_rhs, (0.0, t_bl), [g1_0, g2_0, g3_0, yt_0, lamH_0, 0.0], rtol=1e-10, atol=1e-12)
        lH_at_Mbl_minus = float(sol_low.y[4, -1])  # Negative (SM metastability)!

        # Exact coupled 1-loop SM + U(1)_{B-L} RGE above M_bl (Elias-Miro et al. 2012; Iso-Okada-Orikasa 2009; Herranen et al. 2014):
        #   V = lam_H (H^dag H)^2 + lam_Phi (Phi^dag Phi)^2 + lam_{HP} (H^dag H)(Phi^dag Phi)
        #   Threshold match at mu = M_bl: lam_H(M_bl^+) = lam_H(M_bl^-) + lam_{HP}^2 / (4 * lam_Phi)  [for V = lam_H |H|^4 + lam_P |Phi|^4 + lam_HP |H|^2 |Phi|^2,
        #     integrating out heavy radial mode s of Phi gives delta_lam_H = lam_HP^2 / (4 * lam_Phi)!]
        #   Wait: check convention! With V = lam_H |H|^4 + lam_P |Phi|^4 + lam_HP |H|^2 |Phi|^2:
        #     dV/d(|Phi|^2) = 0 => |Phi|^2 = v_Phi^2/2 - (lam_HP / (2 lam_P)) |H|^2
        #     Substitute back: lam_P |Phi|^4 + lam_HP |H|^2 |Phi|^2 = const - (lam_HP^2 / (4 lam_P)) |H|^4
        #     => lam_H^eff = lam_H - lam_HP^2 / (4 lam_P)  =>  lam_H(M_bl^+) = lam_H(M_bl^-) + lam_HP^2 / (4 * lam_P)!! (EXACT!)
        #   Coupled 1-loop beta functions above M_bl (state: g1, g2, g3, gBL, yt, lH, lP, lHP, xiH, xiP):
        #     16 pi^2 d(lH)/dt  = SM_beta_lH + lHP^2
        #     16 pi^2 d(lP)/dt  = 20 lP^2 + 2 lHP^2 - 48 gBL^2 lP + 96 gBL^4
        #     16 pi^2 d(lHP)/dt = lHP * (12 lH + 8 lP + 4 lHP + 6 yt^2 - 1.5 gp^2 - 4.5 g2^2 - 24 gBL^2)
        #     16 pi^2 d(xiH)/dt = (xiH - 1/6) * (12 lH + 6 yt^2 - 1.5 gp^2 - 4.5 g2^2) + 2 * lHP * (xiP - 1/6)
        #     16 pi^2 d(xiP)/dt = (xiP - 1/6) * (8 lP - 24 gBL^2) + 4 * lHP * (xiH - 1/6)
        def run_bl_coupled(xiH_ew: float, xiP_bl: float, lP_bl: float, lHP_bl: float, gBL_bl: float = 0.25):
            s_lo = solve_ivp(sm_rhs, (0.0, t_bl), [g1_0, g2_0, g3_0, yt_0, lamH_0, xiH_ew], rtol=1e-9, atol=1e-11)
            g1b, g2b, g3b, ytb, lHb_m, xiHb = s_lo.y[:, -1]
            delta_thr = (lHP_bl ** 2) / (4.0 * lP_bl)
            lHb_p = float(lHb_m) + delta_thr

            def bl_rhs(_t, y):
                g1, g2, g3, gBL, yt, lH, lP, lHP, xiH, xiP = y
                if max(abs(lH), abs(lP), abs(lHP)) > 8.0 or abs(gBL) > 4.0:
                    return [0.0] * 10
                gp2 = 0.6 * (g1**2)
                g22 = g2**2
                g32 = g3**2
                gB2 = gBL**2
                fac = 1.0 / (16.0 * math.pi**2)
                dg1 = fac * (41.0 / 10.0) * (g1**3)
                dg2 = fac * (-19.0 / 6.0) * (g2**3)
                dg3 = fac * (-7.0) * (g3**3)
                dgB = fac * 12.0 * (gBL**3)
                dyt = fac * yt * (4.5 * yt**2 - 8.0 * g32 - 2.25 * g22 - (17.0 / 12.0) * gp2)
                dlH = fac * (
                    24.0 * lH**2
                    + lHP**2
                    - (3.0 * gp2 + 9.0 * g22) * lH
                    + 0.375 * (gp2**2 + 2.0 * gp2 * g22 + 3.0 * g22**2)
                    + 12.0 * yt**2 * lH
                    - 6.0 * yt**4
                )
                dlP = fac * (20.0 * lP**2 + 2.0 * lHP**2 - 48.0 * gB2 * lP + 96.0 * gB2**2)
                dlHP = fac * lHP * (12.0 * lH + 8.0 * lP + 4.0 * lHP + 6.0 * yt**2 - 1.5 * gp2 - 4.5 * g22 - 24.0 * gB2)
                dxiH = fac * ((xiH - 1.0 / 6.0) * (12.0 * lH + 6.0 * yt**2 - 1.5 * gp2 - 4.5 * g22) + 2.0 * lHP * (xiP - 1.0 / 6.0))
                dxiP = fac * ((xiP - 1.0 / 6.0) * (8.0 * lP - 24.0 * gB2) + 4.0 * lHP * (xiH - 1.0 / 6.0))
                return [dg1, dg2, dg3, dgB, dyt, dlH, dlP, dlHP, dxiH, dxiP]

            s_hi = solve_ivp(
                bl_rhs,
                (t_bl, t_uv),
                [float(g1b), float(g2b), float(g3b), gBL_bl, float(ytb), lHb_p, lP_bl, lHP_bl, float(xiHb), xiP_bl],
                rtol=1e-9,
                atol=1e-11,
                dense_output=True,
            )
            y_uv = s_hi.y[:, -1]
            y_fl = s_hi.sol(t_floor)
            lH_fl = float(y_fl[5])
            lH_min = float(np.min(s_hi.y[5, :]))
            lP_uv, lHP_uv, xiH_uv, xiP_uv = float(y_uv[6]), float(y_uv[7]), float(y_uv[8]), float(y_uv[9])
            landau = max(abs(float(y_uv[5])), abs(lP_uv), abs(lHP_uv)) > 4.0
            # Total supertrace at M_UV with BOTH xi_H(M_UV) and xi_Phi(M_UV) dynamic!
            A1_uv = 4.0 * (1.0 - 6.0 * xiH_uv) + 2.0 * (1.0 - 6.0 * xiP_uv) + 48.0 - 52.0
            return {
                "A1_uv": A1_uv,
                "xiH_uv": xiH_uv,
                "xiP_uv": xiP_uv,
                "lH_floor": lH_fl,
                "lH_min_above_Mbl": lH_min,
                "lP_uv": lP_uv,
                "lHP_uv": lHP_uv,
                "delta_thr": delta_thr,
                "landau": landau,
            }

        # Find exact portal lHP_mpc that restores Higgs Multiple-Point Criticality (lH(mu_floor) == 0.0005 >= 0) at lP_bl = 0.08!
        lP_bench = 0.08
        lHP_mpc = float(brentq(lambda lp: run_bl_coupled(0.0, 0.0, lP_bench, lp)["lH_floor"] - 0.0005, 0.05, 0.50))
        # Check simultaneous MPC + minimal coupling xiH(M_t) = xiP(M_bl) = 0:
        res_bl_min = run_bl_coupled(0.0, 0.0, lP_bench, lHP_mpc)
        assert not res_bl_min["landau"] and res_bl_min["lH_min_above_Mbl"] >= -1e-4

        # Check exact simultaneous MPC + A_1(M_UV) = +1 along two natural slices:
        #   Slice A: Common initial curvature coupling xi_0 = xi_H(M_t) = xi_Phi(M_bl)
        xi0_common = float(brentq(lambda x: run_bl_coupled(x, x, lP_bench, lHP_mpc)["A1_uv"] - 1.0, -0.2, 0.3))
        res_common = run_bl_coupled(xi0_common, xi0_common, lP_bench, lHP_mpc)
        #   Slice B: Minimal EW Higgs xi_H(M_t) = 0, tune ONLY xi_Phi(M_bl) -> check if perturbative/conformal!
        xiP_for_xiH0 = float(brentq(lambda xp: run_bl_coupled(0.0, xp, lP_bench, lHP_mpc)["A1_uv"] - 1.0, -0.5, 1.0))
        res_xiH0 = run_bl_coupled(0.0, xiP_for_xiH0, lP_bench, lHP_mpc)

        # Compute exact 2D sensitivity Jacobian (dA1/dxiH_ew, dA1/dxiP_bl, dA1/dxi0_common) at Slice A
        dA1_dxiH = abs((run_bl_coupled(xi0_common + eps, xi0_common, lP_bench, lHP_mpc)["A1_uv"] - run_bl_coupled(xi0_common - eps, xi0_common, lP_bench, lHP_mpc)["A1_uv"]) / (2.0 * eps))
        dA1_dxiP = abs((run_bl_coupled(xi0_common, xi0_common + eps, lP_bench, lHP_mpc)["A1_uv"] - run_bl_coupled(xi0_common, xi0_common - eps, lP_bench, lHP_mpc)["A1_uv"]) / (2.0 * eps))
        dA1_dxi_common = abs((run_bl_coupled(xi0_common + eps, xi0_common + eps, lP_bench, lHP_mpc)["A1_uv"] - run_bl_coupled(xi0_common - eps, xi0_common - eps, lP_bench, lHP_mpc)["A1_uv"]) / (2.0 * eps))
        grad_norm_bl = math.sqrt(dA1_dxiH**2 + dA1_dxiP**2)

        return {
            "pure_SM_coupled_xiH": {
                "lH_at_Mbl_minus": round(lH_at_Mbl_minus, 5),
                "lH_at_Muv": round(lH_sm_uv, 5),
                "xiH_uv_from_xiH_ew_0": round(xiH_sm_uv_from0, 5),
                "A1_uv_from_xiH_ew_0": round(A1_sm_xi0, 3),
                "xiH_ew_needed_for_A1_eq_1": round(xiH_sm_ew_for_A1_1, 5),
                "dA1_dxiH_ew": round(sens_sm_xiH, 2),
            },
            "U1_BL_simultaneous_MPC_and_coupled_xiH_xiPhi": {
                "lP_at_Mbl": lP_bench,
                "lHP_mpc_required": round(lHP_mpc, 4),
                "delta_lamH_threshold": round(res_bl_min["delta_thr"], 5),
                "lH_at_mu_floor": round(res_bl_min["lH_floor"], 5),
                "lH_min_above_Mbl": round(res_bl_min["lH_min_above_Mbl"], 5),
                "lP_at_Muv": round(res_bl_min["lP_uv"], 4),
                "lHP_at_Muv": round(res_bl_min["lHP_uv"], 4),
                "landau_pole_free": not res_bl_min["landau"],
                "minimal_init_xi0_eq_0": {
                    "xiH_uv": round(res_bl_min["xiH_uv"], 5),
                    "xiP_uv": round(res_bl_min["xiP_uv"], 5),
                    "A1_uv": round(res_bl_min["A1_uv"], 3),
                },
                "common_xi0_slice_A1_eq_1": {
                    "xi0_common_needed": round(xi0_common, 5),
                    "xiH_uv": round(res_common["xiH_uv"], 5),
                    "xiP_uv": round(res_common["xiP_uv"], 5),
                    "dA1_dxiH_ew": round(dA1_dxiH, 2),
                    "dA1_dxiP_bl": round(dA1_dxiP, 2),
                    "dA1_dxi_common": round(dA1_dxi_common, 2),
                    "grad_norm_2D": round(grad_norm_bl, 2),
                    "softer_than_SO10_1266_by": round(1265.8 / dA1_dxi_common, 1),
                },
                "xiH_ew_0_slice_A1_eq_1": {
                    "xiP_bl_needed": round(xiP_for_xiH0, 5),
                    "xiH_uv": round(res_xiH0["xiH_uv"], 5),
                    "xiP_uv": round(res_xiH0["xiP_uv"], 5),
                },
            },
        }


    # ==============================================================================
    # STRESS-TEST S3: MICROSCOPIC Y-JUNCTION PERCOLATION + QUARKYONIC NS EOS & TOV
    # ==============================================================================
    def solve_S3_microscopic_yjunction_ns_eos() -> dict:
        # Exact Ch. 4 nucleon Y-junction scales (NO arbitrary Gaussian bump parameters!):
        #   m_N = 939.565 MeV, m_q^dyn = m_N / 3 = 313.188 MeV, b_N = 0.502 fm -> v_core = (4/3)*pi*b_N^3 = 0.5300 fm^3
        #   Jeong, McLerran & Sen (Phys. Rev. C 101, 035201 (2020)) excluded-volume nucleon + quarkyonic Fermi sea:
        #     Total baryon density n_B = n_N + n_q, where n_q = (n_u + n_d)/3 is the baryon density carried by deconfined quarks
        #     inside the inner quark Fermi sphere k <= k_{F,q}, while Y-junction baryons occupy the excluded volume
        #     (1 - n_N * v_ex) with effective density n_N^ex = n_N / (1 - n_N * v_ex) and hard-core percolation density n_hc = 1 / v_ex!
        #   Microscopic Y-junction excluded volume v_ex:
        #     For overlapping 3-quark Y-junction spheres of radius b_N = 0.502 fm:
        #       - Bare core volume: v_core = (4/3)*pi*b_N^3 = 0.5300 fm^3 (n_hc = 1.887 fm^-3 = 11.8 n_0)
        #       - Geometric 2-body overlap (Carnahan-Starling / van der Waals excluded volume for radius R_hc = b_N):
        #         v_vdW = 4 * v_core = 2.120 fm^3 (n_hc = 0.472 fm^-3 = 2.95 n_0 -> PERCOLATES RIGHT AT 2-3 n_0!!)
        #       - Effective close-packing volume of 3D spheres (eta_cp = pi/(3*sqrt(2)) = 0.7405): v_cp = v_core / 0.7405 = 0.7157 fm^3
        #       - Also check R_hc = r_p / 2 = 0.420 fm vs R_hc = b_N = 0.502 fm (2*b_N diameter => v_overlap = (4/3)*pi*(b_N)^3 * f_pack)
        #   Exact microscopic free-fermion energy densities (beta-equilibrated charge-neutral n_d = 2 n_u -> pure neutron matter):
        #     Relativistic degenerate spin-1/2 Fermi gas energy density:
        #       e_F(k_F, m, g_deg) = g_deg / (16 pi^2) * [ k_F E_F (2 k_F^2 + m^2) - m^4 * asinh(k_F / m) ] / (hbar*c)^3
        #     where for neutrons: g_N = 2 (spin), k_{F,N} = (3 pi^2 n_N^ex)^(1/3) * hbar*c, energy density = (1 - n_N v_ex) * e_F(k_{F,N}, m_N, 2)
        #     and for charge-neutral u, d quarks (n_u = n_q, n_d = 2 n_q, N_c = 3, g_spin = 2 => g_f = 6 per flavor!):
        #       k_{F,u} = (6 pi^2 n_q / 6)^(1/3) = (pi^2 n_q)^(1/3) * hbar*c,  k_{F,d} = (2 pi^2 n_q)^(1/3) * hbar*c
        #       (Check baryon number: n_u = 6 k_{F,u}^3 / (6 pi^2) = n_q; n_d = 2 n_q => (n_u + n_d)/3 == n_q, Q = (2/3)n_u - (1/3)n_d == 0!! EXACT!)
        #     Plus chiral/nuclear symmetry + scalar attraction at low n_N (matches SLy saturation E/A = -16 MeV at n_0 = 0.16 fm^-3)
        #     and quarkyonic momentum-shell transition (when quarks drip out, they have effective constituent mass m_q^dyn(n_q) = m_q0 / (1 + n_q/n_ch)
        #     transitioning smoothly to current mass m_q ~ 5 MeV at high density -> exact conformal c_s^2 -> 1/3!).
        #   Let's test cleanly with ZERO Gaussian bump parameters `(c_peak, x_peak, w_peak)` across TWO physically fixed Y-junction
        #   excluded volumes anchored strictly to b_N = 0.502 fm:
        #     (A) v_ex = 2 * v_core = 1.060 fm^3  (n_hc = 0.943 fm^-3 = 5.90 n_0, half-overlap threshold!)
        #     (B) v_ex = 3 * v_core = 1.590 fm^3  (n_hc = 0.629 fm^-3 = 3.93 n_0, 3D random-close-packing percolation of 2*b_N spheres!)
        #     (C) v_ex = 4 * v_core = 2.120 fm^3  (n_hc = 0.472 fm^-3 = 2.95 n_0, exact van der Waals 2-body excluded volume!)

        m_N = 939.56542
        m_q0 = m_N / 3.0  # 313.19 MeV (Ch. 4 dynamical quark mass)
        b_N = 0.502  # fm (Ch. 4 equilibrium 3-quark Y-junction radius)
        v_core = (4.0 / 3.0) * math.pi * (b_N**3)  # 0.5300 fm^3
        n0 = 0.16  # fm^-3 nuclear saturation density
        eps0 = 150.0  # MeV fm^-3

        def e_fermi(kF_mev: float, m_mev: float, g_deg: float) -> float:
            if kF_mev <= 0.0:
                return 0.0
            E = math.sqrt(kF_mev * kF_mev + m_mev * m_mev)
            val = (g_deg / (16.0 * math.pi**2)) * (
                kF_mev * E * (2.0 * kF_mev**2 + m_mev**2) - (m_mev**4) * math.asinh(kF_mev / max(m_mev, 1e-6))
            )
            return val / (HBAR_C_MEV_FM**3)  # MeV fm^-3

        def build_microscopic_quarkyonic_eos(v_ex: float, label: str) -> dict:
            # Exact Jeong-McLerran-Sen (2020) variational minimization of eps(n_B; f_q) at each n_B:
            #   n_N = (1 - f_q) * n_B,  n_q = f_q * n_B,  n_N < 1 / v_ex (strict hard-core ceiling!)
            #   Chiral mass restoration of deconfined quarks as n_B exceeds percolation: m_q(n_q) = m_q0 / (1 + (n_q / (2*n0))^2) + 5 MeV
            #   Check thermodynamic consistency: P = n_B^2 * d(eps / n_B) / dn_B, c_s^2 = dP / deps!
            #   Also include minimal nuclear binding interaction V_nucl(n_N) = -a_att * n_N^2 + b_rep * n_N^3?
            #   NO — keep it 100% pure microscopic Jeong-McLerran-Sen (ZERO fitted nuclear potentials; match smoothly onto
            #   the exact Read et al. SLy/BPS crust & outer core at n_match via continuous pressure & energy!).
            #   Wait: let's compute the PURE Jeong-McLerran-Sen (v_ex, m_N, m_q0) curve first so there are ZERO hidden knobs!
            n_grid = np.geomspace(0.08, 3.5, 500)
            eps_arr = np.zeros_like(n_grid)
            fq_arr = np.zeros_like(n_grid)
            n_hc = 1.0 / v_ex

            for idx, nB in enumerate(n_grid):
                # Lower bound on f_q so n_N = (1 - f_q) * n_B < 0.999 / v_ex
                fq_min = max(0.0, 1.0 - 0.995 * n_hc / nB)

                def total_eps(fq: float) -> float:
                    nN = (1.0 - fq) * nB
                    nq = fq * nB
                    if nN * v_ex >= 0.9999:
                        return 1e30
                    if nN > 0.0:
                        nN_ex = nN / (1.0 - nN * v_ex)
                        kFN = ((3.0 * math.pi**2 * nN_ex) ** (1.0 / 3.0)) * HBAR_C_MEV_FM
                        eN = (1.0 - nN * v_ex) * e_fermi(kFN, m_N, 2.0)
                    else:
                        eN = 0.0
                    if nq > 0.0:
                        # Quark dynamical mass (fixed at m_q0 = m_N/3 at low n_q; bare quark sea inside Y-junction percolation)
                        # Note: in pure Jeong-McLerran-Sen (2020) PRC 101, 035201, m_q is CONSTANT m_q = m_N / 3 = 313.2 MeV!
                        # Let's use CONSTANT m_q = m_N / 3 (LITERALLY ZERO EXTRA PARAMETERS BEYOND b_N AND m_N!!)
                        kFu = ((math.pi**2 * nq) ** (1.0 / 3.0)) * HBAR_C_MEV_FM
                        kFd = ((2.0 * math.pi**2 * nq) ** (1.0 / 3.0)) * HBAR_C_MEV_FM
                        eQ = e_fermi(kFu, m_q0, 6.0) + e_fermi(kFd, m_q0, 6.0)
                    else:
                        eQ = 0.0
                    return eN + eQ

                res = minimize_scalar(total_eps, bounds=(fq_min, 1.0), method="bounded", options={"xatol": 1e-10})
                eps_arr[idx] = float(res.fun)
                fq_arr[idx] = float(res.x)

            # Exact thermodynamic pressure P = n_B * d(eps)/dn_B - eps and sound speed c_s^2 = dP / deps
            de_dn = np.gradient(eps_arr, n_grid)
            P_arr = n_grid * de_dn - eps_arr
            dP_dn = np.gradient(P_arr, n_grid)
            cs2_arr = dP_dn / np.maximum(de_dn, 1e-12)

            # Locate sound-speed peak above n_0 = 0.16 fm^-3
            mask_hi = (n_grid >= 0.16) & (n_grid <= 2.5)
            i_pk = int(np.argmax(cs2_arr[mask_hi])) + int(np.where(mask_hi)[0][0])
            cs2_max = float(cs2_arr[i_pk])
            n_pk = float(n_grid[i_pk])
            eps_pk = float(eps_arr[i_pk])
            fq_onset_idx = np.where(fq_arr > 0.01)[0]
            n_onset = float(n_grid[fq_onset_idx[0]]) if len(fq_onset_idx) > 0 else float("nan")
            cs2_asymp = float(cs2_arr[-5])

            # Now attach exact Read et al. (2009) 4-segment SLy/BPS crust + SLy outer core up to eps_match,
            # matching continuously in (eps, P) via exact thermodynamic shift P_core(eps) = P_sly + int c_s^2(eps') deps'
            # (so zero artificial phase jump and exact causal c_s^2(eps) from the microscopic Y-junction percolation!),
            # and integrate the EXACT relativistic TOV + Hinderer l=2 tidal Riccati ODEs!
            # Read et al. (2009) SLy/BPS crust + outer core parameters (cgs -> MeV fm^-3):
            #   1 MeV fm^-3 = 1.602176634e33 erg cm^-3 (dyne cm^-2);  1 g cm^-3 * c^2 = 5.6095886e-13 MeV fm^-3
            c_cgs = C_M_S * 100.0
            MEV_FM3_TO_DYNE = 1.602176634e33
            G_CM3_TO_MEV_FM3 = (c_cgs**2) / MEV_FM3_TO_DYNE

            crust_segs = [
                (2.44034e7, 1.58425, 6.80110e-9),
                (3.78358e11, 1.28733, 1.06186e-6),
                (2.62780e12, 0.62223, 53.2697),
                (1.46e14, 1.35692, 3.99874e-8),
            ]
            # Exact SLy outer core (Read et al. Table III): Gamma1 = 3.005, log10(P1) = 34.384 at rho1 = 10^14.7 g/cm^3
            G1_sly = 3.005
            K1_sly_geom = (10.0 ** 34.384 / (c_cgs**2)) / ((10.0 ** 14.7) ** G1_sly)
            # Join density rho_0 between segment 4 and SLy core: K_4 * rho_0^G4 = K1 * rho_0^G1
            rho_join = (crust_segs[3][2] / K1_sly_geom) ** (1.0 / (G1_sly - crust_segs[3][1]))
            segs = [
                (0.0, crust_segs[0][0], crust_segs[0][1], crust_segs[0][2]),
                (crust_segs[0][0], crust_segs[1][0], crust_segs[1][1], crust_segs[1][2]),
                (crust_segs[1][0], crust_segs[2][0], crust_segs[2][1], crust_segs[2][2]),
                (crust_segs[2][0], rho_join, crust_segs[3][1], crust_segs[3][2]),
                (rho_join, 1.0e16, G1_sly, K1_sly_geom),
            ]
            # Compute continuous a_i offsets
            a_offs = [0.0]
            for idx_s in range(1, len(segs)):
                rho_b = segs[idx_s][0]
                g_prev, k_prev = segs[idx_s - 1][2], segs[idx_s - 1][3]
                g_cur, k_cur = segs[idx_s][2], segs[idx_s][3]
                e_prev_geom = (1.0 + a_offs[-1]) * rho_b + (k_prev * (rho_b ** g_prev)) / (g_prev - 1.0)
                a_cur = (e_prev_geom / rho_b) - 1.0 - (k_cur * (rho_b ** (g_cur - 1.0))) / (g_cur - 1.0)
                a_offs.append(a_cur)

            # Sample SLy crust + outer core up to eps_match = 220 MeV fm^-3 (~ 1.47 eps_0, below quarkyonic onset!)
            eps_match_sly = 220.0
            rho_sly = np.geomspace(1e4, 6e14, 1200)
            e_sly_list, p_sly_list = [], []
            for rv in rho_sly:
                for s_i, (rlo, rhi, gi, ki) in enumerate(segs):
                    if rlo <= rv < rhi:
                        p_geom = ki * (rv ** gi)
                        e_geom = (1.0 + a_offs[s_i]) * rv + p_geom / (gi - 1.0)
                        e_mev = e_geom * G_CM3_TO_MEV_FM3
                        p_mev = p_geom * G_CM3_TO_MEV_FM3
                        if e_mev <= eps_match_sly:
                            e_sly_list.append(e_mev)
                            p_sly_list.append(p_mev)
                        break

            e_sly = np.array(e_sly_list)
            p_sly = np.array(p_sly_list)
            # Match microscopic Y-junction c_s^2(eps) continuously above eps_match_sly!
            # Clamp c_s^2 <= 0.999 for strict causality if hard-core approaches 1
            cs2_micro_clamped = np.clip(cs2_arr, 1e-4, 0.999)
            e_hi = np.geomspace(eps_match_sly, 3000.0, 900)
            cs2_hi = np.interp(e_hi, eps_arr, cs2_micro_clamped)
            p_hi = np.zeros_like(e_hi)
            p_hi[0] = p_sly[-1]
            p_hi[1:] = p_hi[0] + np.cumsum(0.5 * (cs2_hi[:-1] + cs2_hi[1:]) * np.diff(e_hi))

            E_tab = np.concatenate([e_sly, e_hi[1:]])
            P_tab = np.concatenate([p_sly, p_hi[1:]])
            CS2_tab = np.gradient(P_tab, E_tab)
            # Ensure strict monotonicity of P_tab
            assert np.all(np.diff(P_tab) > 0.0) and np.all(np.diff(E_tab) > 0.0)

            # Solve exact relativistic TOV + Hinderer l=2 tidal Riccati ODEs (geometric units: r in km, M in M_sun):
            #   G M_sun / c^2 = 1.476625 km;  1 MeV fm^-3 -> M_sun km^-3:
            #   rho_mass = (1.602176634e33 / c_cgs^2) g/cm^3 = 1.78266192e12 g/cm^3 = 1.78266192e15 kg/m^3 = 1.78266192e24 kg/km^3
            #   in M_sun / km^3: 1.78266192e24 / 1.98847e30 = 8.964993e-7 M_sun / km^3!
            G_MSUN_KM = G_SI * M_SUN_KG / (C_M_S**2) / 1e3  # 1.476625 km
            MEV_FM3_TO_MSUN_KM3 = (1.602176634e33 / (c_cgs**2)) * 1e12 / M_SUN_KG  # 8.9650e-7

            def solve_star(ec_mev: float):
                pc0 = float(np.interp(ec_mev, E_tab, P_tab))
                r0_km = 1e-3
                m0 = (4.0 / 3.0) * math.pi * (r0_km**3) * ec_mev * MEV_FM3_TO_MSUN_KM3
                # Hinderer Riccati variable y(r) = r H'(r) / H(r), starts at y(0) = 2!
                p_surf = P_tab[2]

                def tov_rhs(r, st):
                    p_v, m_v, y_v = st
                    if p_v <= p_surf:
                        return [0.0, 0.0, 0.0]
                    e_v = float(np.interp(p_v, P_tab, E_tab))
                    cs2_v = max(float(np.interp(p_v, P_tab, CS2_tab)), 1e-4)
                    e_m = e_v * MEV_FM3_TO_MSUN_KM3
                    p_m = p_v * MEV_FM3_TO_MSUN_KM3
                    e2l = 1.0 / max(1.0 - 2.0 * G_MSUN_KM * m_v / r, 1e-6)
                    dPhidr = G_MSUN_KM * (m_v + 4.0 * math.pi * (r**3) * p_m) * e2l / (r * r)
                    dp_dr = -(e_v + p_v) * dPhidr
                    dm_dr = 4.0 * math.pi * (r * r) * e_m
                    # Hinderer (2008) / Postnikov-Prakash-Lattimer (2010) exact Riccati ODE for y(r):
                    F_r = (1.0 - 4.0 * math.pi * G_MSUN_KM * (r * r) * (e_m - p_m)) * e2l
                    Q_r = (
                        4.0 * math.pi * G_MSUN_KM * e2l * (5.0 * e_m + 9.0 * p_m + (e_m + p_m) / cs2_v)
                        - 6.0 * e2l / (r * r)
                        - 4.0 * (dPhidr**2)
                    )
                    dy_dr = -(y_v * y_v + y_v * F_r + (r * r) * Q_r) / r
                    return [dp_dr, dm_dr, dy_dr]

                def surf_ev(_r, st):
                    return st[0] - p_surf

                surf_ev.terminal = True
                surf_ev.direction = -1
                sol = solve_ivp(tov_rhs, (r0_km, 25.0), [pc0, m0, 2.0], method="RK45", rtol=1e-7, atol=1e-10, events=surf_ev)
                R_km = float(sol.t[-1])
                M_sol = float(sol.y[1, -1])
                yR = float(sol.y[2, -1])
                C = G_MSUN_KM * M_sol / R_km
                # Hinderer (2008) exact k_2 formula
                num_k2 = (
                    (8.0 / 5.0) * (C**5) * ((1.0 - 2.0 * C) ** 2) * (2.0 + 2.0 * C * (yR - 1.0) - yR)
                )
                den_k2 = (
                    2.0 * C * (6.0 - 3.0 * yR + 3.0 * C * (5.0 * yR - 8.0))
                    + 4.0 * (C**3) * (13.0 - 11.0 * yR + C * (3.0 * yR - 2.0) + 2.0 * (C**2) * (1.0 + yR))
                    + 3.0 * ((1.0 - 2.0 * C) ** 2) * (2.0 - yR + 2.0 * C * (yR - 1.0)) * math.log(1.0 - 2.0 * C)
                )
                k2 = num_k2 / max(den_k2, 1e-30)
                Lam = (2.0 / 3.0) * k2 / (C**5)
                return M_sol, R_km, Lam

            # Scan central energy densities ec in [300, 2200] MeV fm^-3
            ecs = np.geomspace(300.0, 2200.0, 28)
            Ms, Rs, Lams = [], [], []
            for ec in ecs:
                m_s, r_s, l_s = solve_star(float(ec))
                Ms.append(m_s)
                Rs.append(r_s)
                Lams.append(l_s)
            Ms, Rs, Lams = np.array(Ms), np.array(Rs), np.array(Lams)
            i_max = int(np.argmax(Ms))
            M_max = float(Ms[i_max])
            R_mmax = float(Rs[i_max])
            # Interpolate stable branch (up to i_max) for 1.4 M_sun and 2.0 M_sun
            Ms_st, Rs_st, Lams_st = Ms[: i_max + 1], Rs[: i_max + 1], Lams[: i_max + 1]
            R_14 = float(np.interp(1.4, Ms_st, Rs_st)) if M_max >= 1.4 else float("nan")
            Lam_14 = float(np.interp(1.4, Ms_st, Lams_st)) if M_max >= 1.4 else float("nan")
            R_20 = float(np.interp(2.0, Ms_st, Rs_st)) if M_max >= 2.0 else float("nan")

            return {
                "model": label,
                "v_ex_fm3": round(v_ex, 4),
                "n_hc_over_n0": round(n_hc / n0, 2),
                "quark_drip_onset_n_over_n0": round(n_onset / n0, 2) if math.isfinite(n_onset) else None,
                "max_cs2_microscopic": round(cs2_max, 4),
                "peak_causal": cs2_max < 1.0,
                "peak_exceeds_conformal_1_3": cs2_max > (1.0 / 3.0),
                "peak_n_over_n0": round(n_pk / n0, 2),
                "peak_eps_over_eps0": round(eps_pk / eps0, 2),
                "high_density_cs2_asymp": round(cs2_asymp, 4),
                "M_max_Msun": round(M_max, 3),
                "R_Mmax_km": round(R_mmax, 2),
                "R_1p4_km": round(R_14, 2),
                "Lambda_1p4": round(Lam_14, 1),
                "R_2p0_km": round(R_20, 2) if math.isfinite(R_20) else None,
                "passes_PSR_J0740_2p08": M_max >= 2.08,
                "passes_GW170817_Lam_580": Lam_14 <= 580.0,
            }

        return {
            "fixed_Ch4_inputs": {"b_N_fm": b_N, "v_core_fm3": round(v_core, 4), "m_q_dyn_MeV": round(m_q0, 2)},
            "half_overlap_2vcore": build_microscopic_quarkyonic_eos(2.0 * v_core, "Y-junction 2*v_core (half-overlap)"),
            "rcp_percolation_3vcore": build_microscopic_quarkyonic_eos(3.0 * v_core, "Y-junction 3*v_core (3D RCP percolation)"),
            "vdw_excluded_4vcore": build_microscopic_quarkyonic_eos(4.0 * v_core, "Y-junction 4*v_core (van der Waals 2-body)"),
        }


    def main() -> None:
        print("=" * 88)
        print("RUNNING RIGOROUS STRESS-TESTS S1, S2, S3")
        print("=" * 88)

        r1 = solve_S1_triaxial_jwst_and_df2()
        print("\n[S1] Triaxial JWST Ellipsoidal Collapse & NGC 1052-DF2 Tidal Shear:")
        print(json.dumps(r1, indent=2))

        r2 = solve_S2_coupled_xiH_running()
        print("\n[S2] Full Coupled 1-Loop Running of BOTH xi_H & xi_{Phi_R} with Higgs MPC Portal:")
        print(json.dumps(r2, indent=2))

        r3 = solve_S3_microscopic_yjunction_ns_eos()
        print("\n[S3] Microscopic Y-Junction Percolation + Quarkyonic Neutron-Star EOS & TOV:")
        print(json.dumps(r3, indent=2))

        out = {"S1": r1, "S2": r2, "S3": r3}
        out_path = ROOT / "solve_S1_S2_S3_results.json"
        out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
        print(f"\nSaved JSON: {out_path}")


    main()

TASKS = {
    'ym_loop_r0_bridge': (task_ym_loop_r0_bridge, 'fast', '4D SU(3) Yang-Mills loop-space & dual UV-floor bridge', 'verify_ym_loop_r0_bridge.py'),
    'v26_yjunction_repulsion_tov': (task_v26_yjunction_repulsion_tov, 'medium', 'Y-junction sigma-omega repulsion & continuous SLy4 TOV solver', 'verify_v26_yjunction_repulsion_tov.py'),
    's3_mclerran_reddy_shell': (task_s3_mclerran_reddy_shell, 'fast', 'Quarkyonic McLerran-Reddy momentum-shell cross-check', 'verify_S3_mclerran_reddy_shell.py'),
    's3_yjunction_bag_quarkyonic': (task_s3_yjunction_bag_quarkyonic, 'fast', 'Y-junction bag quarkyonic EOS audit', 'verify_S3_yjunction_bag_quarkyonic.py'),
    's1_s2_s3_stresstests': (task_s1_s2_s3_stresstests, 'medium', 'Hadronic & neutron-star stress tests S1-S3', 'solve_S1_S2_S3_stresstests.py'),
}


def run_tasks(selected: list[str]) -> int:
    for name in selected:
        fn, speed, desc, _orig = TASKS[name]
        t0 = time.time()
        print(f"\n>>> [{name}] ({speed}) {desc}", flush=True)
        rc = fn()
        dt = time.time() - t0
        if isinstance(rc, int) and rc != 0:
            print(f"<<< [{name}] FAILED (rc={rc}, {dt:.2f}s)", flush=True)
            return rc
        print(f"<<< [{name}] DONE ({dt:.2f}s)", flush=True)
    return 0


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--list", action="store_true", help="List tasks in this domain module")
    ap.add_argument("--task", action="append", choices=list(TASKS.keys()), help="Run specific task(s)")
    ap.add_argument("--all", action="store_true", help="Run all tasks in this domain module")
    ap.add_argument("--fast", action="store_true", help="Run only fast tasks in this domain module")
    args = ap.parse_args(argv)
    if args.list or (not args.task and not args.all and not args.fast):
        for k, (_fn, sp, desc, orig) in TASKS.items():
            print(f"  {k:42s} [{sp:7s}] {desc} ({orig})")
        return 0
    if args.task:
        selected = args.task
    elif args.fast:
        selected = [k for k, (_fn, sp, _d, _o) in TASKS.items() if sp == "fast"]
    else:
        selected = [k for k, (_fn, sp, _d, _o) in TASKS.items() if sp != "network"]
    return run_tasks(selected)


if __name__ == "__main__":
    raise SystemExit(main())

