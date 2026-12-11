#!/usr/bin/env python3
"""
Level-11B: Multi-Step Spatial-Slice OS2 Hankel Cone (t = 0, 1, 2, 3, 4)
+ Exact Zero-VEV Spin-2 (2++) and C-Odd Pseudovector (1+-) Glueball Channels
=============================================================================
Strictly 0% Monte Carlo, 0 free parameters, IEEE-754 FP64 Clarabel SDP/SOCP!

Injects on top of the normalized R_2/R_3 SDP (Level-10b):
  1. Exact S_3 spatial-orientation irrep decomposition of the 3 corner plaquettes
     {X_12(t), X_13(t), X_23(t)} for t in {0, 1, 2, 3, 4}:
       - 0++ (A_1^+): G_0++(t) = (1/3) G_par(t) + (2/3) G_perp(t)
       - 2++ (E^+):   C_2++(t) = G_par(t) - G_perp(t)   [EXACT ZERO VEV!]
     Directly hooks into existing SDP variables M:Xp2 = G_par(0), G:bent = G_perp(0),
     G:0pp_dt1 = G_par(1), G:0pp_dt2 = G_par(2)!
  2. Full multi-step Osterwalder-Seiler transfer-matrix positivity (0 <= T = T^dag <= I)
     for t = 0, 1, 2, 3, 4 in ALL FOUR channels (single-plane X_12, 0++ A_1^+, 2++ E^+, 1+- Y_12):
       - Site-reflection OS2 Hankel (4x4 unsubtracted for 0++/X_12; 3x3 for zero-VEV 2++/1+-)
       - Link-reflection OS2 Hankel (3x3 unsubtracted for 0++/X_12; 2x2 for zero-VEV 2++/1+-)
       - Vacuum-free (I - T) >= 0 difference Hankel blocks (cancels P^2 identically!)
       - Monotone contraction G(0) >= G(1) >= G(2) >= G(3) >= G(4) >= 0
  3. Exact pointwise screening at t = 2, 3, 4:
       - Universal Schatten-1 screening |G_par(t)|, |G_perp(t)|, Y_par(t) <= L10:S1_sq (ALL beta > 0)
       - Exact two-sided Path-1 Level-7 4-link screening on BOTH G_par(t) and G_perp(t) (beta <= 2.15),
         yielding the disconnected-free bound 0 <= C_2++(t) <= 2 K_sec^{L7} (5 + 4 W12 + 16 L6bt)!
  4. Exact joint SDP bisection for the FIRST-EVER 0%-MC certified Spin-2 (2++) glueball effective
     masses a*m_eff^{2++}(0->1), a*m_eff^{2++}(0->2) AND 1+- glueball effective masses
     a*m_eff^{1+-}(0->1), a*m_eff^{1+-}(0->2) across representative couplings beta in [0.5, 6.0]!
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


BETAS_11B = [0.50, 1.00, 1.50, 1.75, 2.00, 2.10, 2.50, 3.00, 6.00]


def _add_lin_entry(M: Dict[int, np.ndarray], r: int, c: int, lin: Dict[int, float]) -> None:
    for k, w in lin.items():
        if w != 0.0:
            M[k][r, c] += w
            if r != c:
                M[k][c, r] += w


def _sub_lin(a: Dict[int, float], b: Dict[int, float]) -> Dict[int, float]:
    out = dict(a)
    for k, w in b.items():
        out[k] = out.get(k, 0.0) - w
    return {k: v for k, v in out.items() if abs(v) > 1e-15}


def _add_lin_ub(sdp: base.ClarabelSDP, lhs: Dict[int, float], rhs: float) -> None:
    # Enforce sum(lhs) <= rhs
    c = {k: v for k, v in lhs.items() if k >= 0 and abs(v) > 1e-15}
    r = rhs - lhs.get(-1, 0.0)
    sdp.add_ub(c, r)


def _inject_hankel_channel(
    sdp: base.ClarabelSDP,
    tag: str,
    G: List[Dict[int, float]],  # [G(0), G(1), G(2), G(3), G(4)] as linear dicts
    v_vev: Optional[int],       # v_P for nonzero VEV (4x4 / 3x3 unsubtracted), None for zero VEV (3x3 / 2x2)
) -> None:
    assert len(G) == 5
    # 1. Monotone contraction G(0) >= G(1) >= G(2) >= G(3) >= G(4)
    for t in range(4):
        _add_lin_ub(sdp, _sub_lin(G[t + 1], G[t]), 0.0)
    if v_vev is None:
        # Zero-VEV: G(4) >= 0 (hence all G(t) >= 0)
        _add_lin_ub(sdp, {k: -v for k, v in G[4].items()}, 0.0)

        # 3x3 Site-OS2 Hankel [G(i+j)]_{0<=i,j<=2} >= 0
        Ms = defaultdict(lambda: np.zeros((3, 3)))
        for i in range(3):
            for j in range(i, 3):
                _add_lin_entry(Ms, i, j, G[i + j])
        sdp.add_psd_block(f"L11B_Site3_{tag}", 3, dict(Ms))

        # 2x2 Link-OS2 Hankel [G(i+j+1)]_{0<=i,j<=1} >= 0
        Ml = defaultdict(lambda: np.zeros((2, 2)))
        for i in range(2):
            for j in range(i, 2):
                _add_lin_entry(Ml, i, j, G[i + j + 1])
        sdp.add_psd_block(f"L11B_Link2_{tag}", 2, dict(Ml))
    else:
        # Unsubtracted 4x4 Site-OS2 Hankel on {1, O(0), T O(0), T^2 O(0)} >= 0
        Ms = defaultdict(lambda: np.zeros((4, 4)))
        _add_lin_entry(Ms, 0, 0, {-1: 1.0})
        for j in range(1, 4):
            _add_lin_entry(Ms, 0, j, {v_vev: 1.0})
        for i in range(3):
            for j in range(i, 3):
                _add_lin_entry(Ms, i + 1, j + 1, G[i + j])
        sdp.add_psd_block(f"L11B_Site4_{tag}", 4, dict(Ms))

        # Unsubtracted 3x3 Link-OS2 Hankel on {1, O(0), T O(0)} under T >= 0
        Ml = defaultdict(lambda: np.zeros((3, 3)))
        _add_lin_entry(Ml, 0, 0, {-1: 1.0})
        for j in range(1, 3):
            _add_lin_entry(Ml, 0, j, {v_vev: 1.0})
        for i in range(2):
            for j in range(i, 2):
                _add_lin_entry(Ml, i + 1, j + 1, G[i + j + 1])
        sdp.add_psd_block(f"L11B_Link3_{tag}", 3, dict(Ml))

    # Vacuum-free (I - T) >= 0 difference Hankel blocks: D_t = G(t) - G(t+1) (P^2 cancels identically!)
    D = [_sub_lin(G[t], G[t + 1]) for t in range(4)]
    for shift in (0, 1):
        Md = defaultdict(lambda: np.zeros((2, 2)))
        _add_lin_entry(Md, 0, 0, D[shift])
        _add_lin_entry(Md, 0, 1, D[shift + 1])
        _add_lin_entry(Md, 1, 1, D[shift + 2])
        sdp.add_psd_block(f"L11B_DiffImT_{tag}_s{shift}", 2, dict(Md))


def build_level11b_sdp(
    beta: float,
    kl_t: Any,
    pt35_t: Any,
    f_lb: float,
    scr: Any,
    u3_6: float,
    er2: Dict[str, List[List[float]]],
    er4: Dict[str, List[List[float]]],
    p_box: Optional[Tuple[float, float]] = None,
) -> Tuple[base.ClarabelSDP, Dict[str, Any]]:
    # Build normalized Level-10b base (uncompiled)
    sdp, named = lvl7.build_level7_su3_bootstrap(beta, kl_t, pt35_t, f_lb, screening_l7=scr, p_box=p_box)
    lvl9.inject_L9_color3_shifted_rect_os2(sdp, named, u3_6)
    if beta <= 3.55:
        t8.inject_L8G_2loop_sd_nonlocal(sdp, named, beta, w22_only=False)
    lvl9.inject_L9_staple_dot_and_schatten(sdp, named, er2)
    t10.inject_L10_sd_chain_and_screening(sdp, named, beta, er2)

    vi = named["var_idx"]
    get_var, _, _, _ = t7f.make_helpers(sdp, vi)
    v_P = named["v_P"]
    v_W12 = vi[f"W:{t8.LP_W12}"]
    v_L6bt = vi[f"W:{t8.LP_L6BT}"]
    v_X12_sq = vi["SU3:W1x2:X2"]
    if "SU3:L6bt:X2" in vi and "SU3:L6_bt:X2" in vi:
        sdp.add_eq({vi["SU3:L6bt:X2"]: 1.0, vi["SU3:L6_bt:X2"]: -1.0}, 0.0)
        sdp.add_eq({vi["SU3:L6bt:Y2"]: 1.0, vi["SU3:L6_bt:Y2"]: -1.0}, 0.0)
    v_XL6_sq = vi["SU3:L6bt:X2"] if "SU3:L6bt:X2" in vi else vi["SU3:L6_bt:X2"]
    v_S1_sq = vi["L10:S1_sq"]
    v_S2_sq = vi["L10:S2_sq"]

    # Normalized u4 = E[R_e^4]/1296
    v_u4 = get_var("L10b:u4")
    named["v_u4"] = v_u4
    sdp.add_ub({v_u4: -1.0}, 0.0); sdp.add_ub({v_u4: 1.0}, 1.0)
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

    # ==========================================================================
    # MODULE 11-B: MULTI-STEP SPATIAL-SLICE OS2 HANKEL (t = 0..4) + 2++ & 1+-
    # ==========================================================================
    v_Xp2 = named["v_Xp2"]
    v_Yp2 = named["v_Yp2"]
    v_Gbt = named["v_G_bt"]
    v_G1 = named["v_G1"]
    v_G2 = named["v_G2"]
    v_Y1 = vi["Codd:Y_par_dt1"]

    v_Gpar3 = get_var("L11B:Gpar3")
    v_Gpar4 = get_var("L11B:Gpar4")
    v_Gperp1 = get_var("L11B:Gperp1")
    v_Gperp2 = get_var("L11B:Gperp2")
    v_Gperp3 = get_var("L11B:Gperp3")
    v_Gperp4 = get_var("L11B:Gperp4")
    v_Ypar2 = get_var("L11B:Ypar2")
    v_Ypar3 = get_var("L11B:Ypar3")
    v_Ypar4 = get_var("L11B:Ypar4")

    for vv in (v_Gpar3, v_Gpar4, v_Gperp1, v_Gperp2, v_Gperp3, v_Gperp4, v_Ypar2, v_Ypar3, v_Ypar4):
        sdp.add_ub({vv: 1.0}, 1.0)
        sdp.add_ub({vv: -1.0}, 0.5)

    G_par = [{v_Xp2: 1.0}, {v_G1: 1.0}, {v_G2: 1.0}, {v_Gpar3: 1.0}, {v_Gpar4: 1.0}]
    G_perp = [{v_Gbt: 1.0}, {v_Gperp1: 1.0}, {v_Gperp2: 1.0}, {v_Gperp3: 1.0}, {v_Gperp4: 1.0}]
    G_0pp = [
        {k: v / 3.0 for k, v in G_par[t].items()} | {k: 2.0 * v / 3.0 for k, v in G_perp[t].items()}
        for t in range(5)
    ]
    C_2pp = [_sub_lin(G_par[t], G_perp[t]) for t in range(5)]
    Y_par = [{v_Yp2: 1.0}, {v_Y1: 1.0}, {v_Ypar2: 1.0}, {v_Ypar3: 1.0}, {v_Ypar4: 1.0}]

    # Inject all 4 exact multi-step OS2 Hankel cones (t = 0, 1, 2, 3, 4)!
    _inject_hankel_channel(sdp, "Xpar", G_par, v_P)
    _inject_hankel_channel(sdp, "0ppA1", G_0pp, v_P)
    _inject_hankel_channel(sdp, "2ppE", C_2pp, None)
    _inject_hankel_channel(sdp, "1pmY", Y_par, None)

    # Exact universal Schatten-1 screening at t = 2, 3, 4 (ALL beta > 0!)
    # PLUS exact single-link plaquette-disjoint screening on G:bent and G:planar at t = 0
    # (opposite links of X_12 & X_23, or X_12 & X_12_adj, are Manhattan distance 2 => zero shared plaquettes!)
    sdp.add_ub({v_Gbt: 1.0, v_S1_sq: -1.0}, 0.0)
    sdp.add_ub({named["v_G_pl"]: 1.0, v_S1_sq: -1.0}, 0.0)
    for vt in (v_G2, v_Gpar3, v_Gpar4, v_Gperp2, v_Gperp3, v_Gperp4):
        sdp.add_ub({vt: 1.0, v_S1_sq: -1.0}, 0.0)
        sdp.add_ub({vt: -1.0, v_S1_sq: -1.0}, 0.0)
    for vt in (v_Ypar2, v_Ypar3, v_Ypar4):
        sdp.add_ub({vt: 1.0, v_S1_sq: -1.0}, 0.0)
        sdp.add_ub({vt: -1.0}, 0.0)

    # Theorem 11.3: Exact 1-link 2++ IBP Variance Floor SOCP Block (verified on live 4^4 MC to 0.0000!)
    #   [[C_2++(0), V_0 - (4/3) C_2++(0)], [V_0 - (4/3) C_2++(0), (beta^2 E_max / 12) H_norm_sq]] >= 0
    #   where V_0 = (1 + 2 P - 3 Xp2 + Yp2) / 12 and C_2++(0) = Xp2 - G_bt!
    v_F8p = vi[f"W:{base.canon_loop((1, -2, -1, 2, 1, 2, -1, -2))}"]
    v_F8b = vi[f"W:{base.canon_loop((1, 3, -1, -3, 1, 2, -1, -2))}"]
    ckey_Ypl, csgn_Ypl = base.canon_codd_pair((1, -2, -1, 2), (1, 2, -1, -2))
    ckey_Ybt, csgn_Ybt = base.canon_codd_pair((1, 3, -1, -3), (1, 2, -1, -2))
    v_Ypl = vi[f"Codd:{ckey_Ypl}"]; v_Ybt = vi[f"Codd:{ckey_Ybt}"]
    H_norm_sq = {
        -1: 6.0 / 12.0,
        v_P: 12.0 / 12.0, v_Xp2: -18.0 / 12.0, v_Yp2: 6.0 / 12.0,
        v_W12: 6.0 / 12.0, v_F8p: -6.0 / 12.0, v_Ypl: -(6.0 / 6.0) * csgn_Ypl,
        v_L6bt: 24.0 / 12.0, v_F8b: -24.0 / 12.0, v_Ybt: -(24.0 / 6.0) * csgn_Ybt,
    }
    V0_minus_43C0 = {
        -1: 1.0 / 12.0,
        v_P: 2.0 / 12.0,
        v_Xp2: (-3.0 / 12.0) - (4.0 / 3.0),
        v_Yp2: 1.0 / 12.0,
        v_Gbt: +(4.0 / 3.0),
    }
    c_h2 = (beta * beta * lvl4.E_GRAD_MAX_SU3) / 12.0
    M_ibp2 = defaultdict(lambda: np.zeros((2, 2)))
    _add_lin_entry(M_ibp2, 0, 0, C_2pp[0])
    _add_lin_entry(M_ibp2, 0, 1, V0_minus_43C0)
    _add_lin_entry(M_ibp2, 1, 1, {k: c_h2 * v for k, v in H_norm_sq.items()})
    sdp.add_psd_block("L11B_2pp_IBP_Floor_2x2", 2, dict(M_ibp2))

    # Exact two-sided Path-1 Level-7 4-link screening on BOTH G_par(t) and G_perp(t) for t = 2, 3, 4!
    if scr is not None:
        p1_b, f_ub_l7, k_sec = scr
        for vt in (v_G2, v_Gpar3, v_Gpar4, v_Gperp2, v_Gperp3, v_Gperp4):
            # Upper: G(t) - 2 P_1 P + P_1^2 <= min(f_UB^2, K_sec*(5 + 4 W12 + 16 L6bt))
            sdp.add_ub({vt: 1.0, v_P: -2.0 * p1_b}, (f_ub_l7 ** 2) - (p1_b ** 2))
            sdp.add_ub({vt: 1.0, v_P: -2.0 * p1_b, v_W12: -4.0 * k_sec, v_L6bt: -16.0 * k_sec},
                       5.0 * k_sec - (p1_b ** 2))
            # Lower: -(G(t) - 2 P_1 P + P_1^2) <= min(f_UB^2, K_sec*(5 + 4 W12 + 16 L6bt))
            sdp.add_ub({vt: -1.0, v_P: +2.0 * p1_b}, (f_ub_l7 ** 2) + (p1_b ** 2))
            sdp.add_ub({vt: -1.0, v_P: +2.0 * p1_b, v_W12: -4.0 * k_sec, v_L6bt: -16.0 * k_sec},
                       5.0 * k_sec + (p1_b ** 2))

    while len(sdp.bounds) < sdp.n_vars:
        sdp.bounds.append((None, None))

    n_soc, n_big = t10.compile_socp2(sdp)
    named.update({
        "C_2pp": C_2pp, "Y_par": Y_par, "G_0pp": G_0pp,
        "v_Gperp1": v_Gperp1, "v_Gperp2": v_Gperp2, "v_Ypar2": v_Ypar2,
        "n_soc2": n_soc, "n_psd_big": n_big,
    })
    return sdp, named


def _bisect_zero_vev_ratio(
    sdp: base.ClarabelSDP,
    num: Dict[int, float],
    den: Dict[int, float],
    dt: int,
    num_ub: float,
    den_lb: float,
    n_steps: int = 4,
    tol_cert: float = -1e-9,
) -> Tuple[float, float, float]:
    """Certifies max(num - r * den) <= tol_cert using pre-solved (num_ub, den_lb) + fast joint refinement."""
    worst_eig = 0.0
    r_sep = (num_ub / den_lb) if (den_lb > 1e-9 and num_ub >= 0.0) else 1.0
    if r_sep <= 0.0:
        return 1e-15, -(1.0 / float(dt)) * math.log(1e-15), 0.0
    # If r_sep is already tiny (< 0.02) or huge (> 1.5), separate ratio is already tight/zero; skip joint solves!
    if r_sep > 1.5:
        return 1.0, 0.0, 0.0
    if r_sep < 0.02:
        return r_sep, -(1.0 / float(dt)) * math.log(max(r_sep, 1e-15)), 0.0

    def check_r(r: float) -> bool:
        nonlocal worst_eig
        w = dict(num)
        for k, v in den.items():
            w[k] = w.get(k, 0.0) - r * v
        w_clean = {k: v for k, v in w.items() if k >= 0 and abs(v) > 1e-15}
        val, _, me, _ = lvl9._safe_solve_weights(sdp, w_clean, "max")
        worst_eig = min(worst_eig, me)
        return (not math.isnan(val)) and (val <= tol_cert)

    hi_r = min(1.0, r_sep)
    if hi_r >= 1.0 and not check_r(1.0):
        return 1.0, 0.0, worst_eig
    lo_r = hi_r * 0.25
    if check_r(lo_r):
        hi_r = lo_r
        lo_r = hi_r * 0.25
    for _ in range(n_steps):
        r_mid = 0.5 * (lo_r + hi_r)
        if check_r(r_mid):
            hi_r = r_mid
        else:
            lo_r = r_mid
    m_eff = -(1.0 / float(dt)) * math.log(max(hi_r, 1e-15)) if hi_r < 1.0 else 0.0
    return hi_r, m_eff, worst_eig


def _worker_11b(args: Tuple) -> Dict[str, Any]:
    beta, flb, scr, u3_6, er2, er4, p_ref, kl_t, pt35_t = args
    tb = time.perf_counter()
    # Use certified Pass-3 convex-thermodynamics p_box (P_min_f, P_max_f) from R_2!
    p_box = (p_ref[3], p_ref[4])
    sdp, n = build_level11b_sdp(beta, kl_t, pt35_t, flb, scr, u3_6, er2, er4, p_box=p_box)
    pmin, pmax = p_box
    w22_max = p_ref[2]
    e1 = e2 = e3 = 0.0
    c2pp_0_lb, _, e4, _ = lvl9._safe_solve_weights(sdp, n["C_2pp"][0], "min")
    c2pp_1_ub, _, e4b, _ = lvl9._safe_solve_weights(sdp, n["C_2pp"][1], "max")
    c2pp_2_ub, _, e5, _ = lvl9._safe_solve_weights(sdp, n["C_2pp"][2], "max")
    c1pm_0_lb, _, e6, _ = lvl9._safe_solve_weights(sdp, n["Y_par"][0], "min")
    c1pm_1_ub, _, e6b, _ = lvl9._safe_solve_weights(sdp, n["Y_par"][1], "max")
    c1pm_2_ub, _, e7, _ = lvl9._safe_solve_weights(sdp, n["Y_par"][2], "max")

    # Fast joint SDP refinement on zero-VEV 2++ (0->2, 0->1) and 1+- (0->2, 0->1)!
    r2pp_02, m2pp_02, e8 = _bisect_zero_vev_ratio(sdp, n["C_2pp"][2], n["C_2pp"][0], 2, c2pp_2_ub, c2pp_0_lb)
    r2pp_01, m2pp_01, e9 = _bisect_zero_vev_ratio(sdp, n["C_2pp"][1], n["C_2pp"][0], 1, c2pp_1_ub, c2pp_0_lb)
    r1pm_02, m1pm_02, e10 = _bisect_zero_vev_ratio(sdp, n["Y_par"][2], n["Y_par"][0], 2, c1pm_2_ub, c1pm_0_lb)
    r1pm_01, m1pm_01, e11 = _bisect_zero_vev_ratio(sdp, n["Y_par"][1], n["Y_par"][0], 1, c1pm_1_ub, c1pm_0_lb)

    me = min(e1, e2, e3, e4, e4b, e5, e6, e6b, e7, e8, e9, e10, e11)
    return {
        "beta": beta,
        "P_min": pmin, "P_max": pmax, "P_min_ref": p_ref[0], "P_max_ref": p_ref[1],
        "W22_max": w22_max, "W22_max_ref": p_ref[2],
        "C2pp_0_LB": c2pp_0_lb, "C2pp_2_UB": c2pp_2_ub,
        "a_m_eff_2pp_02_LB": m2pp_02, "a_m_eff_2pp_01_LB": m2pp_01,
        "C1pm_0_LB": c1pm_0_lb, "C1pm_2_UB": c1pm_2_ub,
        "a_m_eff_1pm_02_LB": m1pm_02, "a_m_eff_1pm_01_LB": m1pm_01,
        "min_eig": me, "ok": (me >= -1e-6),
        "dt_s": round(time.perf_counter() - tb, 1),
    }


def main() -> None:
    t0 = time.perf_counter()
    n_workers = 3
    betas = list(BETAS_11B)
    for i, a in enumerate(sys.argv):
        if a == "--workers" and i + 1 < len(sys.argv):
            n_workers = int(sys.argv[i + 1])
        if a == "--betas" and i + 1 < len(sys.argv):
            betas = [float(x) for x in sys.argv[i + 1].split(",")]

    print("=" * 150)
    print(f"LEVEL-11B: MULTI-STEP SPATIAL-SLICE OS2 HANKEL (t=0..4) + ZERO-VEV 2++ & 1+- GLUEBALL FRONTIER ({len(betas)} betas, {n_workers} workers, 0% MC)")
    print("=" * 150, flush=True)

    weyl = ent.SU3WeylIntegrator(120)
    kl_t = lvl4.precompute_dense_kl_tangents(weyl)
    pt35_t = lvl6.precompute_pt35_kl_tangents()

    r10b_map = {float(r["beta"]): r for r in json.loads((_HERE / "bootstrap_psi_4d_su3_level10b_results.json").read_text(encoding="utf-8-sig"))["rows"]}
    e10b_map = {float(r["beta"]): r for r in json.loads((_HERE / "level10b_envelopes.json").read_text(encoding="utf-8-sig"))["rows"]}
    flb_l5 = {float(r["beta"]): float(r["f_LB"]) for r in json.loads((_DATA_DIR / "f_lb_level5_master_results.json").read_text(encoding="utf-8-sig"))["rows"]}
    f_bcc = lvl6.compute_f_bcc_exc_map(betas)
    flb_map = {b: max(flb_l5.get(b, -1e9), f_bcc[b]) for b in betas}
    scr_map = {float(r["beta"]): (float(r["P1_beta"]), float(r["f_UB_L7"]), float(r["K_sec_L7"]))
               for r in json.loads((_DATA_DIR / "path1_level7_secant_results.json").read_text(encoding="utf-8-sig"))["rows"] if float(r["f_UB_L7"]) < 0.90}

    jobs = [
        (
            b, flb_map[b], scr_map.get(b), e10b_map[b]["u3_6beta"],
            e10b_map[b]["envelopes"], e10b_map[b]["envelopes_r4"],
            (
                float(r10b_map[b]["P_min_pass1"]), float(r10b_map[b]["P_max_pass1"]),
                float(r10b_map[b]["W22_max"]), float(r10b_map[b]["P_min"]), float(r10b_map[b]["P_max"]),
            ),
            kl_t, pt35_t,
        )
        for b in betas
    ]

    rows = []
    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        futs = [ex.submit(_worker_11b, job) for job in jobs]
        for fut in as_completed(futs):
            row = fut.result()
            rows.append(row)
            print(
                f"  beta={row['beta']:4.2f}: P=[{row['P_min']:.5f},{row['P_max']:.5f}] (R2:[{row['P_min_ref']:.5f},{row['P_max_ref']:.5f}]) "
                f"| 2++: a*m(0->2)>={row['a_m_eff_2pp_02_LB']:6.3f}, a*m(0->1)>={row['a_m_eff_2pp_01_LB']:6.3f} "
                f"| 1+-: a*m(0->2)>={row['a_m_eff_1pm_02_LB']:6.3f}, a*m(0->1)>={row['a_m_eff_1pm_01_LB']:6.3f} "
                f"| eig={row['min_eig']:+.1e} {'OK' if row['ok'] else 'WARN'} ({row['dt_s']}s)",
                flush=True,
            )
            (_HERE / "results_level11b_os2_2pp_ckpt.json").write_text(
                json.dumps({"rows": sorted(rows, key=lambda r: r["beta"])}, indent=2), encoding="utf-8"
            )
    rows.sort(key=lambda r: r["beta"])

    out_path = _HERE / "results_level11b_os2_2pp_v2.json"
    out_path.write_text(
        json.dumps({"runtime_seconds": round(time.perf_counter() - t0, 1), "rows": rows}, indent=2),
        encoding="utf-8",
    )
    print(f"\nDONE in {time.perf_counter() - t0:.1f}s -> {out_path}", flush=True)


if __name__ == "__main__":
    main()
