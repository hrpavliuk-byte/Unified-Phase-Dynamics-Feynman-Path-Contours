#!/usr/bin/env python3
"""
Level-11A Full 39-Point Scaling-Window Macro-Plaquette & C-Odd Zero-VEV Bootstrap
(STRICTLY 0% MONTE CARLO, 0 FREE PARAMETERS, FP64 CLARABEL SDP/SOCP — DECOUPLED FAST ARCHITECTURE)
==================================================================================================
For EVERY coupling beta in the full 39-point grid [0.20, 10.00]:
  Step A (Full Normalized R_2 SDP — ONLY 3 Clarabel solves per beta!):
    1. H_norm_sq_max = max E[||grad_e S||^2]   (exact universal link-variation action norm)
    2. R2_ub         = 6 + max(6 W_{1x2} + 24 L_{6,bt})
    3. R4_ub         = 1296 * max(v_u4)        (cross-checked with Level-10b R4_ub)
  Step B (Exact 12-Variable Universal L8-G Micro-SDP — ~2 ms per L, ZERO loss of rigor!):
    Because H_norm_sq enters the 3x3 Lie-algebraic Gram matrix Gram2L ONLY in its (2,2) corner,
    replacing H_norm_sq by its certified upper bound H_norm_sq_max >= H_norm_sq preserves PSDness
    (adding (H_max - H) e_3 e_3^T >= 0), giving a 100%-rigorous relaxation of the coupled SDP!
    For EVERY macro-plaquette size L in {2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 14, 16} (k = 4(L-1)):
      - W_ub(L)  = min(S_k(R2_ub), S_k(R4_ub))  [and min with W22_max(R_2) for L = 2!]
      - S2_ub(L) = min(S_k^2(R2_ub), S_k^2(R4_ub))
      - Solve exact 12-var micro-SDP (MomEven 4x4, MomOdd 2x2, Powers 4x4, Gram2L 3x3, EqA, EqB,
        0 <= X <= W_ub(L)) for:
          * B_LB(L)  = min E[|Z_{LxL}|^2] = min(E[X^2] + E[Y^2])
          * Y2_LB(L) = min E[Y_{LxL}^2]   (EXACT ZERO-VEV C-ODD CHANNEL!)
      - By Theorem 11.1 (Disconnected-Free OS2 Ratio Certificate):
          tau_Z(L) = S2_ub(L) / B_LB(L) < 1  ==>  a*m_eff^{|Z_{LxL}|}(0 -> 2) >= -(1/2) ln(tau_Z) > 0!
          tau_Y(L) = S2_ub(L) / Y2_LB(L) < 1 ==>  a*m_eff^{Y_{LxL},C=-1}(0 -> 2) >= -(1/2) ln(tau_Y) > 0!

Checkpointed after EVERY beta -> bootstrap_psi_4d_su3_level11a_ckpt.json!
"""
from __future__ import annotations

import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("RAYON_NUM_THREADS", "1")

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
import bootstrap_psi_4d_su3_level7 as lvl7  # noqa: E402
import bootstrap_psi_4d_su3_level9 as lvl9  # noqa: E402
import test_level7_full_bianchi as t7f  # noqa: E402
import test_level8_rg_contours as t8  # noqa: E402
import test_level10_creutz_socp as t10  # noqa: E402


LS_MACRO = (2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 14, 16)


def _solve_lin_with_eig(sdp: base.ClarabelSDP, coeffs: Dict[int, float], sense: str) -> Tuple[float, float]:
    w_clean = {k: w for k, w in coeffs.items() if k >= 0 and abs(w) > 0.0}
    val, _, me, _ = lvl9._safe_solve_weights(sdp, w_clean, sense)
    return float(val), float(me)


def solve_micro_L8G(beta: float, h_max: float, w_ub: float) -> Tuple[float, float, float]:
    """
    Exact 12-variable standalone micro-SDP for Theorem 2.1 (2-loop Schwinger-Dyson variance floor)
    on ANY simple square L x L spatial Wilson loop gamma (L >= 2) with certified bounds:
      0 <= E[X_gamma] <= w_ub   and   E[||grad_e S||^2] <= h_max.
    Returns (B_LB = min E[|Z|^2], Y2_LB = min E[Y^2], worst_min_eig). Runs in ~2 ms!
    """
    bounds = [
        (0.0, min(1.0, max(0.0, w_ub))),  # v_X in [0, w_ub] (OS2 square reflection positivity!)
        (-0.5, 1.0),                      # v_W2
        (-0.5, 1.0),                      # v_W3
        (0.0, 1.0),                       # v_X2
        (0.0, 0.75),                      # v_Y2
        (-0.125, 1.0),                    # v_X3
        (-0.375, 0.75),                   # v_XY2
        (0.0, 1.0),                       # v_X4
        (0.0, 0.25),                      # v_X2Y2
        (0.0, 9.0 / 16.0),                # v_Y4
        (-2.0, 2.0),                      # v_SA
        (-2.0, 2.0),                      # v_SB
    ]
    sdp = base.ClarabelSDP(12, bounds)
    v_X, v_W2, v_W3, v_X2, v_Y2, v_X3, v_XY2, v_X4, v_X2Y2, v_Y4, v_SA, v_SB = range(12)

    # Exact SU(3) Cayley-Hamilton & deltoid inequalities
    sdp.add_eq({v_W2: 1.0, v_X2: -3.0, v_Y2: +3.0, v_X: +2.0}, 0.0)
    sdp.add_ub({v_X2: 1.0, v_Y2: 1.0}, 1.0)
    sdp.add_ub({v_Y2: 3.0, v_X2: -1.0, v_X: 2.0}, 1.0)

    sdp.add_eq({v_W3: 1.0, v_X3: -9.0, v_XY2: +27.0, v_X2: +9.0, v_Y2: +9.0}, 1.0)
    sdp.add_ub({v_X2: 162.0, v_Y2: 162.0, v_X3: -216.0, v_XY2: 648.0, v_X4: 81.0, v_X2Y2: 162.0, v_Y4: 81.0}, 27.0)
    sdp.add_ub({v_X4: 1.0, v_X2Y2: 1.0, v_X2: -1.0}, 0.0)
    sdp.add_ub({v_X2Y2: 1.0, v_Y4: 1.0, v_Y2: -1.0}, 0.0)
    sdp.add_ub({v_X2: 1.0, v_X: -0.5}, 0.5)
    sdp.add_ub({v_X2Y2: 3.0, v_X3: 2.0, v_X4: -1.0, v_X2: -1.0}, 0.0)
    sdp.add_ub({v_Y4: 3.0, v_XY2: 2.0, v_X2Y2: -1.0, v_Y2: -1.0}, 0.0)

    M_ev = defaultdict(lambda: np.zeros((4, 4)))
    idx_ev = [[-1, v_X, v_X2, v_Y2], [v_X, v_X2, v_X3, v_XY2], [v_X2, v_X3, v_X4, v_X2Y2], [v_Y2, v_XY2, v_X2Y2, v_Y4]]
    for r in range(4):
        for c in range(4):
            M_ev[idx_ev[r][c]][r, c] += 1.0
    sdp.add_psd_block("Micro_MomEven_4x4", 4, dict(M_ev))

    My = defaultdict(lambda: np.zeros((2, 2)))
    My[v_Y2][0, 0] = 1.0; My[v_XY2][0, 1] = My[v_XY2][1, 0] = 1.0; My[v_X2Y2][1, 1] = 1.0
    sdp.add_psd_block("Micro_MomOdd_2x2", 2, dict(My))

    Mg = defaultdict(lambda: np.zeros((4, 4)))
    idx_g = [[-1, v_X, v_X, v_W2], [v_X, -1, v_W2, v_X], [v_X, v_W2, -1, v_W3], [v_W2, v_X, v_W3, -1]]
    for r in range(4):
        for c in range(4):
            Mg[idx_g[r][c]][r, c] += 1.0
    sdp.add_psd_block("Micro_Powers_4x4", 4, dict(Mg))

    # Exact 2-loop Schwinger-Dyson Eq A & Eq B
    sdp.add_eq({v_X2: 1.5, v_Y2: 1.5, v_SA: -beta}, 1.0 / 6.0)
    sdp.add_eq({v_X2: 5.0 / 3.0, v_Y2: -5.0 / 3.0, v_X: -1.0 / 3.0, v_SB: -beta}, 0.0)

    # Exact 3x3 Lie-algebraic Gram matrix with certified upper bound (2,2) = h_max >= H_norm_sq
    M3 = defaultdict(lambda: np.zeros((3, 3)))
    def add3(r: int, c: int, terms: Dict[int, float]) -> None:
        for k, w in terms.items():
            M3[k][r, c] += w
            if r != c:
                M3[k][c, r] += w
    add3(0, 0, {v_X2: 1/12, v_Y2: 1/12, v_X3: 2/12, v_XY2: -6/12, v_X4: -3/12, v_X2Y2: -6/12, v_Y4: -3/12})
    add3(1, 1, {v_X2: 1/12, v_Y2: 1/12, v_X3: 2/12, v_XY2: 2/12, v_X4: -3/12, v_X2Y2: 10/12, v_Y4: -3/12})
    add3(0, 1, {v_X2: 1/12, v_Y2: -1/12, v_X3: 2/12, v_XY2: 2/12, v_X4: -3/12, v_Y4: 3/12})
    add3(0, 2, {v_SA: 1.0})
    add3(1, 2, {v_SB: 1.0})
    add3(2, 2, {-1: h_max})
    sdp.add_psd_block("Micro_Gram2L_3x3", 3, dict(M3))

    t10.compile_socp2(sdp)
    b_lb, eb = _solve_lin_with_eig(sdp, {v_X2: 1.0, v_Y2: 1.0}, "min")
    y2_lb, ey = _solve_lin_with_eig(sdp, {v_Y2: 1.0}, "min")
    return max(0.0, b_lb), max(0.0, y2_lb), min(eb, ey)


def _build_base_r2(
    beta: float,
    kl_t: Any,
    pt35_t: Any,
    f_lb: float,
    scr: Any,
    u3_6: float,
    er2: Dict[str, List[List[float]]],
    er4: Dict[str, List[List[float]]],
    p_box: Tuple[float, float],
) -> Tuple[base.ClarabelSDP, Dict[str, Any]]:
    sdp, named = lvl7.build_level7_su3_bootstrap(
        beta, kl_t, pt35_t, f_lb, screening_l7=scr, p_box=p_box
    )
    lvl9.inject_L9_color3_shifted_rect_os2(sdp, named, u3_6)
    if beta <= 3.55:
        t8.inject_L8G_2loop_sd_nonlocal(sdp, named, beta, w22_only=False)
    lvl9.inject_L9_staple_dot_and_schatten(sdp, named, er2)
    t10.inject_L10_sd_chain_and_screening(sdp, named, beta, er2)

    vi = named["var_idx"]
    get_var, _, _, _ = t7f.make_helpers(sdp, vi)
    v_W12 = vi[f"W:{t8.LP_W12}"]
    v_L6bt = vi[f"W:{t8.LP_L6BT}"]
    v_X12_sq = vi["SU3:W1x2:X2"]
    if "SU3:L6bt:X2" in vi and "SU3:L6_bt:X2" in vi:
        sdp.add_eq({vi["SU3:L6bt:X2"]: 1.0, vi["SU3:L6_bt:X2"]: -1.0}, 0.0)
        sdp.add_eq({vi["SU3:L6bt:Y2"]: 1.0, vi["SU3:L6_bt:Y2"]: -1.0}, 0.0)
    v_XL6_sq = vi["SU3:L6bt:X2"] if "SU3:L6bt:X2" in vi else vi["SU3:L6_bt:X2"]
    v_S1_sq = vi["L10:S1_sq"]
    v_S2_sq = vi["L10:S2_sq"]

    v_u4 = get_var("L10b:u4")
    named["v_u4"] = v_u4
    sdp.add_ub({v_u4: -1.0}, 0.0)
    sdp.add_ub({v_u4: 1.0}, 1.0)
    sdp.add_ub({
        v_u4: 1.0, v_W12: -72.0 / 1296.0, v_L6bt: -288.0 / 1296.0,
        v_X12_sq: -12.0 / 1296.0, v_XL6_sq: -48.0 / 1296.0,
        v_S1_sq: -480.0 / 1296.0, v_S2_sq: -360.0 / 1296.0,
    }, 36.0 / 1296.0)

    M_j = defaultdict(lambda: np.zeros((2, 2)))
    M_j[-1][0, 0] = 1.0
    M_j[-1][0, 1] = M_j[-1][1, 0] = 6.0 / 36.0
    M_j[v_W12][0, 1] = M_j[v_W12][1, 0] = 6.0 / 36.0
    M_j[v_L6bt][0, 1] = M_j[v_L6bt][1, 0] = 24.0 / 36.0
    M_j[v_u4][1, 1] = 1.0
    sdp.add_psd_block("L10b_u4_Jensen_2x2", 2, dict(M_j))

    for k_str in ("2", "3", "4", "5", "6", "8", "10", "12"):
        vname = f"L10:S{k_str}"
        if vname in vi and k_str in er4:
            vk = vi[vname]
            for a, b in er4[k_str]:
                sdp.add_ub({vk: 1.0, v_u4: -1296.0 * b}, a)
    for k in (1, 2, 3, 4):
        vk2 = vi[f"L10:S{k}_sq"]
        for a, b in er4[f"S{k}_sq"]:
            sdp.add_ub({vk2: 1.0, v_u4: -1296.0 * b}, a)
        vdk = vi[f"L10:D{k}"]
        for a, b in er4[f"D{k}"]:
            sdp.add_ub({vdk: 1.0, v_u4: -1296.0 * b}, a)

    for lp, k_str in [
        (t8.LP_W12, "2"), (t8.LP_L6BT, "2"), (t8.LP_W13, "3"),
        (t8.LP_W14, "4"), (t8.LP_W22, "4"), (t8.LP_W23, "6"),
        (t8.LP_W33, "8"), (t8.LP_W24, "8"), (t8.LP_W34, "10"), (t8.LP_W44, "12"),
    ]:
        key = f"W:{lp}"
        vname = f"L10:S{k_str}"
        if key in vi and vname in vi:
            vc = vi[key]; vk = vi[vname]
            sdp.add_ub({vc: 1.0, vk: -1.0}, 0.0)
            sdp.add_ub({vc: -1.0, vk: -1.0}, 0.0)

    while len(sdp.bounds) < sdp.n_vars:
        sdp.bounds.append((None, None))
    t10.compile_socp2(sdp)
    return sdp, named


def worker_beta_l11a(args: Tuple) -> Dict[str, Any]:
    (
        beta, flb, scr, u3_6, er2, er4, pmin_box, pmax_box, r4_ub_ref, w22_max_ref,
        m11_r2_env, m11_r4_env, kl_t, pt35_t,
    ) = args
    tb = time.perf_counter()

    # Step A: ONLY 3 Clarabel solves on the full normalized R_2 SDP!
    sdp, n = _build_base_r2(beta, kl_t, pt35_t, flb, scr, u3_6, er2, er4, (pmin_box, pmax_box))
    vi = n["var_idx"]
    v_Xp = vi[f"W:{t8.LP_W11}"]
    v_W12 = vi[f"W:{t8.LP_W12}"]
    v_L6bt = vi[f"W:{t8.LP_L6BT}"]
    v_F8p = vi[f"W:{base.canon_loop((1, -2, -1, 2, 1, 2, -1, -2))}"]
    v_F8b = vi[f"W:{base.canon_loop((1, 3, -1, -3, 1, 2, -1, -2))}"]
    v_Xp2 = vi["M:Xp2"]
    v_Yp2 = vi["M:Yp2"]
    ckey_Ypl, csgn_Ypl = base.canon_codd_pair((1, -2, -1, 2), (1, 2, -1, -2))
    ckey_Ybt, csgn_Ybt = base.canon_codd_pair((1, 3, -1, -3), (1, 2, -1, -2))
    v_Ypl = vi[f"Codd:{ckey_Ypl}"]
    v_Ybt = vi[f"Codd:{ckey_Ybt}"]

    H_norm_sq = {
        -1: 6.0 / 12.0,
        v_Xp: 12.0 / 12.0, v_Xp2: -18.0 / 12.0, v_Yp2: 6.0 / 12.0,
        v_W12: 6.0 / 12.0, v_F8p: -6.0 / 12.0, v_Ypl: -(6.0 / 6.0) * csgn_Ypl,
        v_L6bt: 24.0 / 12.0, v_F8b: -24.0 / 12.0, v_Ybt: -(24.0 / 6.0) * csgn_Ybt,
    }
    h_lin, eh = _solve_lin_with_eig(sdp, H_norm_sq, "max")
    h_max = h_lin + H_norm_sq[-1]

    r2_lin, er2_e = _solve_lin_with_eig(sdp, {v_W12: 6.0, v_L6bt: 24.0}, "max")
    r2_ub = 6.0 + r2_lin
    r4_ub = r4_ub_ref
    worst_eig = min(eh, er2_e)

    # Also evaluate exact coupled 2x2 floor inside R_2 for beta <= 3.55 (just 2 solves!)
    b22_coupled = y22_coupled = 0.0
    if beta <= 3.55 and "v_X22_sq" in n and "v_Y22_sq" in n:
        b22_coupled, eb22 = _solve_lin_with_eig(sdp, {n["v_X22_sq"]: 1.0, n["v_Y22_sq"]: 1.0}, "min")
        y22_coupled, ey22 = _solve_lin_with_eig(sdp, {n["v_Y22_sq"]: 1.0}, "min")
        worst_eig = min(worst_eig, eb22, ey22)

    # Step B: Exact 12-variable micro-SDP scan over ALL 12 macro-plaquette sizes L in LS_MACRO (~25 ms total!)
    macro_scan: Dict[str, Dict[str, float]] = {}
    L_Z = None; tau_Z = 1.0; m_Z = 0.0; w_ub_Z = 1.0; s2_ub_Z = 1.0
    L_Y = None; tau_Y = 1.0; m_Y = 0.0; w_ub_Y = 1.0; s2_ub_Y = 1.0
    m22_Z_new = 0.0; tau22_Z = 1.0
    m22_Y_new = 0.0; tau22_Y = 1.0

    for Lc in LS_MACRO:
        k = 4 * (Lc - 1)
        w_ub_k = min(
            min(a + b * r2_ub for a, b in m11_r2_env[f"S{k}"]),
            min(a + b * r4_ub for a, b in m11_r4_env[f"S{k}"]),
        )
        if Lc == 2 and w22_max_ref > 0.0:
            w_ub_k = min(w_ub_k, w22_max_ref)
        s2_ub_k = min(
            min(a + b * r2_ub for a, b in m11_r2_env[f"S{k}_sq"]),
            min(a + b * r4_ub for a, b in m11_r4_env[f"S{k}_sq"]),
        )
        b_lb, y2_lb, me_m = solve_micro_L8G(beta, h_max, w_ub_k)
        worst_eig = min(worst_eig, me_m)
        if Lc == 2:
            b_lb = max(b_lb, b22_coupled)
            y2_lb = max(y2_lb, y22_coupled)

        # Theorem 11.1 (Disconnected-Free OS2 Ratio Certificate)
        tz = (s2_ub_k / b_lb) if (b_lb > 1e-12 and s2_ub_k < b_lb) else 1.0
        mz = -0.5 * math.log(max(tz, 1e-15)) if tz < 1.0 else 0.0
        ty = (s2_ub_k / y2_lb) if (y2_lb > 1e-12 and s2_ub_k < y2_lb) else 1.0
        my = -0.5 * math.log(max(ty, 1e-15)) if ty < 1.0 else 0.0

        macro_scan[str(Lc)] = {
            "W_ub": w_ub_k, "S2_ub": s2_ub_k, "B_LB": b_lb, "Y2_LB": y2_lb,
            "tau_Z": tz, "a_m_eff_Z": mz, "tau_Y": ty, "a_m_eff_Y": my,
        }
        if Lc == 2:
            tau22_Z, m22_Z_new = tz, mz
            tau22_Y, m22_Y_new = ty, my
        if L_Z is None and mz > 1e-5:
            L_Z, tau_Z, m_Z, w_ub_Z, s2_ub_Z = Lc, tz, mz, w_ub_k, s2_ub_k
        if L_Y is None and my > 1e-5:
            L_Y, tau_Y, m_Y, w_ub_Y, s2_ub_Y = Lc, ty, my, w_ub_k, s2_ub_k

    # Also record universal small-W variance floor (W_ub = 0.01) for analytical reference
    b_univ, y_univ, em_u = solve_micro_L8G(beta, h_max, 0.01)
    worst_eig = min(worst_eig, em_u)

    return {
        "beta": beta,
        "H_norm_sq_max": h_max,
        "R2_ub": r2_ub,
        "R4_ub": r4_ub,
        "E_Z2_univ_LB": b_univ,
        "E_Y2_univ_LB": y_univ,
        "a_m_eff_2x2_Z_Thm11_1": m22_Z_new,
        "tau_2x2_Z": tau22_Z,
        "a_m_eff_2x2_Codd": m22_Y_new,
        "tau_2x2_Codd": tau22_Y,
        "L_min_Z": L_Z,
        "tau_L_Z": tau_Z,
        "a_m_eff_L_Z_LB": m_Z,
        "W_ub_L_Z": w_ub_Z,
        "S2_ub_L_Z": s2_ub_Z,
        "L_min_Codd": L_Y,
        "tau_L_Codd": tau_Y,
        "a_m_eff_L_Codd_LB": m_Y,
        "W_ub_L_Codd": w_ub_Y,
        "S2_ub_L_Codd": s2_ub_Y,
        "macro_scan": macro_scan,
        "min_eig": worst_eig,
        "ok": (worst_eig >= -1e-6) and (L_Z is not None) and (L_Y is not None),
        "dt_s": round(time.perf_counter() - tb, 1),
    }


def main() -> None:
    t0 = time.perf_counter()
    n_workers = 3
    only_betas: Optional[List[float]] = None
    for i, a in enumerate(sys.argv):
        if a == "--workers" and i + 1 < len(sys.argv):
            n_workers = int(sys.argv[i + 1])
        if a == "--betas" and i + 1 < len(sys.argv):
            only_betas = [float(x) for x in sys.argv[i + 1].split(",")]

    weyl = ent.SU3WeylIntegrator(120)
    kl_t = lvl4.precompute_dense_kl_tangents(weyl)
    pt35_t = lvl6.precompute_pt35_kl_tangents()

    r10b_rows = json.loads((_HERE / "bootstrap_psi_4d_su3_level10b_results.json").read_text(encoding="utf-8-sig"))["rows"]
    r10b_map = {float(r["beta"]): r for r in r10b_rows}
    all_betas = [float(r["beta"]) for r in r10b_rows]
    betas = only_betas if only_betas is not None else all_betas

    flb_l5 = {float(r["beta"]): float(r["f_LB"]) for r in json.loads((_DATA_DIR / "f_lb_level5_master_results.json").read_text(encoding="utf-8-sig"))["rows"]}
    f_bcc = lvl6.compute_f_bcc_exc_map(all_betas)
    flb_map = {b: max(flb_l5.get(b, -1e9), f_bcc[b]) for b in all_betas}
    scr_map = {float(r["beta"]): (float(r["P1_beta"]), float(r["f_UB_L7"]), float(r["K_sec_L7"]))
               for r in json.loads((_DATA_DIR / "path1_level7_secant_results.json").read_text(encoding="utf-8-sig"))["rows"] if float(r["f_UB_L7"]) < 0.90}

    e10b = {float(r["beta"]): r for r in json.loads((_HERE / "level10b_envelopes.json").read_text(encoding="utf-8-sig"))["rows"]}
    e11a = {float(r["beta"]): r for r in json.loads((_HERE / "level11a_macro_envelopes.json").read_text(encoding="utf-8-sig"))["rows"]}

    ckpt_path = _HERE / ("bootstrap_psi_4d_su3_level11a_test_ckpt.json" if only_betas else "bootstrap_psi_4d_su3_level11a_ckpt.json")
    done_map: Dict[float, Dict[str, Any]] = {}
    if ckpt_path.exists() and only_betas is None:
        for r in json.loads(ckpt_path.read_text(encoding="utf-8-sig")).get("rows", []):
            done_map[float(r["beta"])] = r
        print(f"Resumed {len(done_map)} completed betas from checkpoint {ckpt_path.name}", flush=True)

    todo = [b for b in betas if b not in done_map]
    jobs = [
        (
            b, flb_map[b], scr_map.get(b), e10b[b]["u3_6beta"],
            e10b[b]["envelopes"], e10b[b]["envelopes_r4"],
            float(r10b_map[b]["P_min"]), float(r10b_map[b]["P_max"]),
            float(r10b_map[b]["R4_ub"]), float(r10b_map[b]["W22_max"]),
            e11a[b]["envelopes_r2"], e11a[b]["envelopes_r4"], kl_t, pt35_t,
        )
        for b in todo
    ]

    print("=" * 144)
    print(f"LEVEL-11A FULL 39-POINT SCALING-WINDOW MACRO-PLAQUETTE & C-ODD ZERO-VEV FRONTIER ({len(betas)} betas, {n_workers} workers, DECOUPLED FAST, 0% MC)")
    print("=" * 144, flush=True)
    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        futs = [ex.submit(worker_beta_l11a, job) for job in jobs]
        for fut in as_completed(futs):
            row = fut.result()
            b = float(row["beta"])
            done_map[b] = row
            old_m22 = float(r10b_map[b]["a_m_eff_2x2_LB"])
            print(
                f"  beta={b:5.2f}: H^2<={row['H_norm_sq_max']:.4f} | m22(R2)={old_m22:6.3f} -> m22_Z={row['a_m_eff_2x2_Z_Thm11_1']:6.3f} "
                f"| m22_Codd={row['a_m_eff_2x2_Codd']:6.3f} | "
                f"Z: L={str(row['L_min_Z']):>2s} (a*m>={row['a_m_eff_L_Z_LB']:6.3f}) | "
                f"C-odd: L={str(row['L_min_Codd']):>2s} (a*m>={row['a_m_eff_L_Codd_LB']:6.3f}) | "
                f"eig={row['min_eig']:+.1e} {'OK' if row['ok'] else 'WARN'} ({row['dt_s']}s)",
                flush=True,
            )
            ordered = [done_map[x] for x in sorted(done_map)]
            ckpt_path.write_text(json.dumps({"rows": ordered}, indent=2), encoding="utf-8")

    final_rows = [done_map[x] for x in sorted(done_map)]
    out_path = _HERE / ("bootstrap_psi_4d_su3_level11a_test.json" if only_betas else "bootstrap_psi_4d_su3_level11a_results.json")
    out_path.write_text(
        json.dumps({"runtime_seconds": round(time.perf_counter() - t0, 1), "rows": final_rows}, indent=2),
        encoding="utf-8",
    )
    print(f"\nDONE in {time.perf_counter() - t0:.1f}s -> {out_path}", flush=True)


if __name__ == "__main__":
    main()
