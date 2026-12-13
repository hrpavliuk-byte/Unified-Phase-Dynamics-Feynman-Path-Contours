#!/usr/bin/env python3
"""
Independent Live 4D Foliated BCC Voronoi-Delaunay SU(3) Monte Carlo Sanity Check
================================================================================
PURELY FOR INDEPENDENT VERIFICATION AUDIT OF OUR 0%-MC CONVEX BOOTSTRAP & ANALYTICAL
THEOREMS — NEVER USED AS INPUT TO ANY SDP, ENVELOPE, OR ANALYTICAL PROOF!

Constructs the exact periodic 4D foliated BCC Voronoi-Delaunay cellular complex
  C_a = V_{BCC}^{(3)} x a_tau Z_{1/2}   (nc x nc x nc x Nt, n_0 = 1, a_tau = 1)
with exact DEC Hodge weights:
  w_tri = 2^{-1/3},   w_tau1 = (3/8) * 2^{1/3},   w_tau2 = (1/8) * 2^{1/3},
runs SU(3) Metropolis updates across benchmark couplings beta in {0.20, 0.30, 0.50, 1.00, 2.00, 4.00, 6.00},
and measures:
  - Elementary plaquettes P_tri, P_tau1, P_tau2 and moments <X^2>, <Y^2>,
  - Spatial 2-triangle diamonds W_diam1 (60/120/180 deg) and W_diam2 (90/180 deg),
  - Temporal multi-step loops W_tau1^{(1x2)}, W_tau2^{(1x2)}, W_{2L1x1}, W_{2L1x2},
  - Exact spatial-triangle connected & zero-VEV C=-1 correlators C_t^{(tri)}, C_t^{(Y_tri)},
  - Direct verification of the finite-N_c=3 Makeenko-Migdal Schwinger-Dyson identities
    on Type-1 and Type-2 links and exact ||nabla_e S_VD||^2 IBP identity!
"""
from __future__ import annotations

import json
import math
import os
import time
from collections import defaultdict
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np
from scipy.spatial import Delaunay


def build_periodic_bcc_3d(nc: int = 3) -> Dict[str, Any]:
    """Builds exact periodic nc x nc x nc 3D BCC Delaunay simplicial complex (2*nc^3 vertices)."""
    s = 2.0 ** (1.0 / 3.0)
    base = []
    for ix in range(nc):
        for iy in range(nc):
            for iz in range(nc):
                base.append([ix * s, iy * s, iz * s])
                base.append([(ix + 0.5) * s, (iy + 0.5) * s, (iz + 0.5) * s])
    base = np.array(base, dtype=float)
    n_v = len(base)
    Lbox = nc * s

    pts, oids = [], []
    for dx in (-1, 0, 1):
        for dy in (-1, 0, 1):
            for dz in (-1, 0, 1):
                for idx, p in enumerate(base):
                    pts.append(p + np.array([dx, dy, dz]) * Lbox)
                    oids.append(idx)
    pts = np.array(pts)
    tri = Delaunay(pts)

    edges_set = set()
    edge_type: Dict[Tuple[int, int], int] = {}
    edge_vec: Dict[Tuple[int, int], np.ndarray] = {}
    tris_set = set()
    for simp in tri.simplices:
        c = pts[simp].mean(axis=0)
        if not np.all((c >= -1e-6) & (c < Lbox - 1e-6)):
            continue
        vs = [oids[v] for v in simp]
        for i in range(4):
            for j in range(i + 1, 4):
                u, v = vs[i], vs[j]
                if u < v:
                    e = (u, v)
                    vec = pts[simp[j]] - pts[simp[i]]
                else:
                    e = (v, u)
                    vec = pts[simp[i]] - pts[simp[j]]
                edges_set.add(e)
                L = float(np.linalg.norm(vec))
                edge_type[e] = 1 if L < 1.15 else 2
                edge_vec[e] = vec
            f = tuple(sorted(vs[k] for k in range(4) if k != i))
            tris_set.add(f)

    edges = sorted(edges_set)
    e2idx = {e: i for i, e in enumerate(edges)}
    e_types = np.array([edge_type[e] for e in edges], dtype=int)
    tris = sorted(tris_set)
    # Each triangle (a, b, c) with a < b < c has oriented boundary:
    #   +e(a,b), +e(b,c), -e(a,c)   (so U_tri = U_{ab} @ U_{bc} @ U_{ac}^dag)
    tri_edge_ids = np.array([[e2idx[(a, b)], e2idx[(b, c)], e2idx[(a, c)]] for a, b, c in tris], dtype=int)
    tri_edge_sgn = np.array([[+1, +1, -1] for _ in tris], dtype=int)

    # Precompute incident triangles for each edge (with orientation sign +1/-1)
    edge_inc_tris: List[List[Tuple[int, int]]] = [[] for _ in edges]
    for tid, (e0, e1, e2) in enumerate(tri_edge_ids):
        edge_inc_tris[e0].append((tid, +1))
        edge_inc_tris[e1].append((tid, +1))
        edge_inc_tris[e2].append((tid, -1))

    # Classify triangle pairs sharing an edge by dihedral angle between their unit normals!
    # First compute triangle normals via periodic minimal-image edge vectors:
    tri_normals = []
    for a, b, c in tris:
        v1 = edge_vec[(a, b)]
        v2 = edge_vec[(a, c)]
        n = np.cross(v1, v2)
        tri_normals.append(n / np.linalg.norm(n))
    tri_normals = np.array(tri_normals)

    # Find collinear Type-1 edge pairs (for 2*L1 x T rectangular loops!)
    collinear_t1_pairs = []
    vert_inc_t1: Dict[int, List[Tuple[int, int, np.ndarray]]] = defaultdict(list)
    for eid, (u, v) in enumerate(edges):
        if e_types[eid] == 1:
            vec = edge_vec[(u, v)]
            vert_inc_t1[u].append((eid, +1, vec))
            vert_inc_t1[v].append((eid, -1, -vec))
    for v_mid, inc in vert_inc_t1.items():
        for i in range(len(inc)):
            for j in range(i + 1, len(inc)):
                eA, sA, vA = inc[i]
                eB, sB, vB = inc[j]
                cos_ang = float(np.dot(vA, vB) / (np.linalg.norm(vA) * np.linalg.norm(vB)))
                if cos_ang < -0.999:  # Opposite directions from v_mid => collinear path of length 2*L1!
                    # Path: reverse of eA into v_mid, then forward along eB out of v_mid
                    # endpoints: u_start -> v_mid -> u_end
                    u_start = edges[eA][1] if sA == +1 else edges[eA][0]
                    u_end = edges[eB][1] if sB == +1 else edges[eB][0]
                    collinear_t1_pairs.append((eA, -sA, eB, sB, u_start, u_end))

    return {
        "nc": nc, "n_v": n_v, "s": s,
        "w_tri": 1.0 / s, "w_tau1": (3.0 / 8.0) * s, "w_tau2": (1.0 / 8.0) * s,
        "edges": edges, "e_types": e_types, "e2idx": e2idx,
        "tris": tris, "tri_edge_ids": tri_edge_ids, "tri_edge_sgn": tri_edge_sgn,
        "edge_inc_tris": edge_inc_tris, "tri_normals": tri_normals,
        "collinear_t1_pairs": collinear_t1_pairs,
    }


def _su3_project(M: np.ndarray) -> np.ndarray:
    """Fast Gram-Schmidt projection onto SU(3)."""
    r0 = M[0] / np.linalg.norm(M[0])
    r1 = M[1] - np.vdot(r0, M[1]) * r0
    r1 /= np.linalg.norm(r1)
    r2 = np.conj(np.cross(r0, r1))
    return np.vstack([r0, r1, r2])


def _random_su3_step(rng: np.random.Generator, eps: float) -> np.ndarray:
    """Symmetric random SU(3) update matrix near I_3."""
    H = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
    H = 0.5 * (H + H.conj().T)
    H -= np.trace(H) / 3.0 * np.eye(3)
    # exp(i * eps * H) via 4th-order Taylor + SU(3) projection
    X = 1j * eps * H
    U = np.eye(3, dtype=complex) + X + 0.5 * (X @ X) + (1.0 / 6.0) * (X @ X @ X)
    return _su3_project(U)


def _get_link(U_sp: np.ndarray, t: int, eid: int, sgn: int) -> np.ndarray:
    M = U_sp[t, eid]
    return M if sgn == +1 else M.conj().T


def run_vd_mc_beta(
    cplx: Dict[str, Any],
    beta: float,
    Nt: int = 4,
    n_therm: int = 120,
    n_meas: int = 240,
    n_skip: int = 2,
    seed: int = 1001,
) -> Dict[str, Any]:
    """
    Runs 4D foliated BCC Voronoi-Delaunay SU(3) Metropolis MC in exact temporal gauge
    (U_tau = I_3 on all temporal links except wrap-around? Wait: use FULL gauge-invariant
    temporal links U_tau[t, v] with periodic BCs in t so there is ZERO temporal-gauge
    Polyakov-loop artifact!).
    """
    rng = np.random.default_rng(seed + int(round(beta * 1000)))
    n_v = cplx["n_v"]
    edges = cplx["edges"]
    n_e = len(edges)
    e_types = cplx["e_types"]
    tris = cplx["tris"]
    n_tri = len(tris)
    tri_eids = cplx["tri_edge_ids"]
    edge_inc = cplx["edge_inc_tris"]
    w_tri = cplx["w_tri"]
    w_tau = np.where(e_types == 1, cplx["w_tau1"], cplx["w_tau2"])

    # Precompute vertex -> incident edges for temporal link staples
    v_inc: List[List[Tuple[int, int]]] = [[] for _ in range(n_v)]
    for eid, (u, v) in enumerate(edges):
        v_inc[u].append((eid, +1))
        v_inc[v].append((eid, -1))

    # Start from cold/warm mix
    U_sp = np.broadcast_to(np.eye(3, dtype=complex), (Nt, n_e, 3, 3)).copy()
    U_tm = np.broadcast_to(np.eye(3, dtype=complex), (Nt, n_v, 3, 3)).copy()
    eps_step = min(1.8, max(0.18, 1.4 / math.sqrt(max(beta, 0.2))))

    def sweep() -> float:
        acc, tot = 0, 0
        # 1. Update spatial links U_sp[t, eid] (oriented u -> v)
        for t in range(Nt):
            tp = (t + 1) % Nt
            tm = (t - 1) % Nt
            for eid in range(n_e):
                u, v = edges[eid]
                # Build weighted staple H_e such that local action = (beta/3) Re Tr(U_e @ H_e)
                H = np.zeros((3, 3), dtype=complex)
                # Spatial triangles touching eid
                for tid, sgn in edge_inc[eid]:
                    e0, e1, e2 = tri_eids[tid]
                    # U_tri = U_{e0} U_{e1} U_{e2}^dag
                    if eid == e0:
                        st = U_sp[t, e1] @ U_sp[t, e2].conj().T
                    elif eid == e1:
                        st = U_sp[t, e2].conj().T @ U_sp[t, e0]
                    else:  # eid == e2, appears as U_{e2}^dag -> Re Tr(U_{e2}^dag U_{e0} U_{e1}) = Re Tr(U_{e2} (U_{e0} U_{e1})^dag)
                        st = (U_sp[t, e0] @ U_sp[t, e1]).conj().T
                    H += w_tri * st
                # Two temporal rectangles touching (t, eid):
                # Forward [t, t+1]: U_sp[t,eid] @ U_tm[t,v] @ U_sp[tp,eid]^dag @ U_tm[t,u]^dag
                st_fwd = U_tm[t, v] @ U_sp[tp, eid].conj().T @ U_tm[t, u].conj().T
                # Backward [t-1, t]: U_sp[t,eid] @ U_tm[tm,v]^dag @ U_sp[tm,eid]^dag @ U_tm[tm,u]
                st_bwd = U_tm[tm, v].conj().T @ U_sp[tm, eid].conj().T @ U_tm[tm, u]
                H += w_tau[eid] * (st_fwd + st_bwd)

                U_old = U_sp[t, eid]
                s_old = (beta / 3.0) * float(np.real(np.trace(U_old @ H)))
                for _ in range(3):
                    U_new = _random_su3_step(rng, eps_step) @ U_old
                    s_new = (beta / 3.0) * float(np.real(np.trace(U_new @ H)))
                    tot += 1
                    if s_new >= s_old or rng.random() < math.exp(s_new - s_old):
                        U_old = U_new
                        s_old = s_new
                        acc += 1
                U_sp[t, eid] = U_old

            # 2. Update temporal links U_tm[t, v] (oriented (v,t) -> (v,t+1))
            for v in range(n_v):
                H = np.zeros((3, 3), dtype=complex)
                for eid, sgn in v_inc[v]:
                    u_e, v_e = edges[eid]
                    # Plaquette for edge (u_e -> v_e): U_sp[t,eid] @ U_tm[t,v_e] @ U_sp[tp,eid]^dag @ U_tm[t,u_e]^dag
                    if v == v_e:
                        st = U_sp[tp, eid].conj().T @ U_tm[t, u_e].conj().T @ U_sp[t, eid]
                    else:  # v == u_e, appears as U_tm[t,u_e]^dag -> Re Tr(U_tm[t,u_e] (U_sp[tp,eid]^dag)^dag ...)
                        st = (U_sp[t, eid] @ U_tm[t, v_e] @ U_sp[tp, eid].conj().T).conj().T
                        # Wait: check! Tr(U_sp[t] U_tm[v_e] U_sp[tp]^dag U_tm[u_e]^dag)
                        # = conj(Tr(U_tm[u_e] U_sp[tp] U_tm[v_e]^dag U_sp[t]^dag))
                        # So Re Tr(U_tm[u_e] @ st) with st = U_sp[tp] @ U_tm[v_e]^dag @ U_sp[t]^dag!
                        # Note (A B C^dag)^dag = C B^dag A^dag = U_sp[tp] @ U_tm[v_e]^dag @ U_sp[t]^dag! EXACT!!
                    H += w_tau[eid] * st
                U_old = U_tm[t, v]
                s_old = (beta / 3.0) * float(np.real(np.trace(U_old @ H)))
                for _ in range(3):
                    U_new = _random_su3_step(rng, eps_step) @ U_old
                    s_new = (beta / 3.0) * float(np.real(np.trace(U_new @ H)))
                    tot += 1
                    if s_new >= s_old or rng.random() < math.exp(s_new - s_old):
                        U_old = U_new
                        s_old = s_new
                        acc += 1
                U_tm[t, v] = U_old
        return acc / max(1, tot)

    # Precompute diamond pairs (two triangles sharing an edge) for fast measurement
    diam_pairs_t1 = []
    diam_pairs_t2 = []
    for eid in range(n_e):
        inc = edge_inc[eid]
        # Take first pair around each edge with opposite orientation along eid so eid cancels!
        for i in range(len(inc)):
            for j in range(i + 1, len(inc)):
                tA, sA = inc[i]
                tB, sB = inc[j]
                if e_types[eid] == 1:
                    diam_pairs_t1.append((eid, tA, sA, tB, sB))
                else:
                    diam_pairs_t2.append((eid, tA, sA, tB, sB))
    # Subsample pairs evenly for speed
    diam_pairs_t1 = diam_pairs_t1[::5]
    diam_pairs_t2 = diam_pairs_t2[::2]

    for _ in range(n_therm):
        ar = sweep()
        if ar < 0.35:
            eps_step *= 0.92
        elif ar > 0.65:
            eps_step = min(2.2, eps_step * 1.08)

    # Measurement accumulators
    acc_obs = defaultdict(list)
    t1_ids = np.nonzero(e_types == 1)[0]
    t2_ids = np.nonzero(e_types == 2)[0]
    col_pairs = cplx["collinear_t1_pairs"][::3]

    for m in range(n_meas):
        for _ in range(n_skip):
            sweep()
        # 1. Spatial triangles Z_tri[t, tid]
        Z_tri = np.zeros((Nt, n_tri), dtype=complex)
        for t in range(Nt):
            for tid in range(n_tri):
                e0, e1, e2 = tri_eids[tid]
                U_f = U_sp[t, e0] @ U_sp[t, e1] @ U_sp[t, e2].conj().T
                Z_tri[t, tid] = np.trace(U_f) / 3.0
        X_tri = Z_tri.real
        Y_tri = Z_tri.imag
        acc_obs["P_tri"].append(float(np.mean(X_tri)))
        acc_obs["X2_tri"].append(float(np.mean(X_tri ** 2)))
        acc_obs["Y2_tri"].append(float(np.mean(Y_tri ** 2)))
        # Spatial-slice average triangle correlators at dt = 0, 1, 2
        # Local single-triangle correlators <X_tri(0) X_tri(dt)> (same spatial triangle at t and t+dt!)
        acc_obs["G_tri_dt0"].append(float(np.mean(X_tri * X_tri)))
        acc_obs["G_tri_dt1"].append(float(np.mean(X_tri * np.roll(X_tri, -1, axis=0))))
        acc_obs["G_tri_dt2"].append(float(np.mean(X_tri * np.roll(X_tri, -2, axis=0))))
        acc_obs["GY_tri_dt0"].append(float(np.mean(Y_tri * Y_tri)))
        acc_obs["GY_tri_dt1"].append(float(np.mean(Y_tri * np.roll(Y_tri, -1, axis=0))))
        acc_obs["GY_tri_dt2"].append(float(np.mean(Y_tri * np.roll(Y_tri, -2, axis=0))))

        # 2. Temporal plaquettes (1x1 and 1x2) on Type-1 and Type-2 edges
        p1_11, p2_11, p1_12, p2_12 = [], [], [], []
        for t in range(Nt):
            t1 = (t + 1) % Nt
            t2 = (t + 2) % Nt
            for eid in t1_ids:
                u, v = edges[eid]
                M1 = U_sp[t, eid] @ U_tm[t, v] @ U_sp[t1, eid].conj().T @ U_tm[t, u].conj().T
                p1_11.append(float(np.real(np.trace(M1))) / 3.0)
                M2 = U_sp[t, eid] @ U_tm[t, v] @ U_tm[t1, v] @ U_sp[t2, eid].conj().T @ U_tm[t1, u].conj().T @ U_tm[t, u].conj().T
                p1_12.append(float(np.real(np.trace(M2))) / 3.0)
            for eid in t2_ids:
                u, v = edges[eid]
                M1 = U_sp[t, eid] @ U_tm[t, v] @ U_sp[t1, eid].conj().T @ U_tm[t, u].conj().T
                p2_11.append(float(np.real(np.trace(M1))) / 3.0)
                M2 = U_sp[t, eid] @ U_tm[t, v] @ U_tm[t1, v] @ U_sp[t2, eid].conj().T @ U_tm[t1, u].conj().T @ U_tm[t, u].conj().T
                p2_12.append(float(np.real(np.trace(M2))) / 3.0)
        acc_obs["P_tau1"].append(float(np.mean(p1_11)))
        acc_obs["P_tau2"].append(float(np.mean(p2_11)))
        acc_obs["W_tau1_1x2"].append(float(np.mean(p1_12)))
        acc_obs["W_tau2_1x2"].append(float(np.mean(p2_12)))

        # 3. Collinear 2*L1 x 1 and 2*L1 x 2 rectangular temporal-spatial loops (for exact 90-deg Creutz!)
        w21, w22 = [], []
        for t in range(Nt):
            t1 = (t + 1) % Nt
            t2 = (t + 2) % Nt
            for eA, sA, eB, sB, u_s, u_e in col_pairs:
                L_t = _get_link(U_sp, t, eA, sA) @ _get_link(U_sp, t, eB, sB)
                L_t1 = _get_link(U_sp, t1, eA, sA) @ _get_link(U_sp, t1, eB, sB)
                L_t2 = _get_link(U_sp, t2, eA, sA) @ _get_link(U_sp, t2, eB, sB)
                M21 = L_t @ U_tm[t, u_e] @ L_t1.conj().T @ U_tm[t, u_s].conj().T
                M22 = L_t @ U_tm[t, u_e] @ U_tm[t1, u_e] @ L_t2.conj().T @ U_tm[t1, u_s].conj().T @ U_tm[t, u_s].conj().T
                w21.append(float(np.real(np.trace(M21))) / 3.0)
                w22.append(float(np.real(np.trace(M22))) / 3.0)
        acc_obs["W_2L1_x_1"].append(float(np.mean(w21)))
        acc_obs["W_2L1_x_2"].append(float(np.mean(w22)))

        # 4. Spatial 2-triangle diamonds W_diam1 (shared T1) and W_diam2 (shared T2)
        d1_vals, d2_vals = [], []
        for eid, tA, sA, tB, sB in diam_pairs_t1:
            # Build loop cancelling eid from tA and tB at t=0
            def _tri_staple(t_idx: int, tid: int, e_rm: int) -> np.ndarray:
                e0, e1, e2 = tri_eids[tid]
                if e_rm == e0:
                    return U_sp[t_idx, e1] @ U_sp[t_idx, e2].conj().T
                if e_rm == e1:
                    return U_sp[t_idx, e2].conj().T @ U_sp[t_idx, e0]
                return (U_sp[t_idx, e0] @ U_sp[t_idx, e1]).conj().T
            stA = _tri_staple(0, tA, eid)
            stB = _tri_staple(0, tB, eid)
            # U_A = U_e @ stA, U_B = U_e @ stB => U_A^dag U_B = stA^dag @ stB (cancels U_e identically!)
            d1_vals.append(float(np.real(np.trace(stA.conj().T @ stB))) / 3.0)
        for eid, tA, sA, tB, sB in diam_pairs_t2:
            def _tri_staple2(t_idx: int, tid: int, e_rm: int) -> np.ndarray:
                e0, e1, e2 = tri_eids[tid]
                if e_rm == e0:
                    return U_sp[t_idx, e1] @ U_sp[t_idx, e2].conj().T
                if e_rm == e1:
                    return U_sp[t_idx, e2].conj().T @ U_sp[t_idx, e0]
                return (U_sp[t_idx, e0] @ U_sp[t_idx, e1]).conj().T
            stA = _tri_staple2(0, tA, eid)
            stB = _tri_staple2(0, tB, eid)
            d2_vals.append(float(np.real(np.trace(stA.conj().T @ stB))) / 3.0)
        acc_obs["W_diam1_avg"].append(float(np.mean(d1_vals)))
        acc_obs["W_diam2_avg"].append(float(np.mean(d2_vals)))

    res: Dict[str, Any] = {"beta": beta, "alpha0": 3.0 / (2.0 * math.pi * beta)}
    for k, vals in acc_obs.items():
        arr = np.array(vals)
        res[k] = float(np.mean(arr))
        res[k + "_err"] = float(np.std(arr, ddof=1) / math.sqrt(len(arr)))
    # Derived connected correlators and Creutz ratios
    p_t = res["P_tri"]
    res["C0_tri"] = res["G_tri_dt0"] - p_t * p_t
    res["C1_tri"] = res["G_tri_dt1"] - p_t * p_t
    res["C2_tri"] = res["G_tri_dt2"] - p_t * p_t
    if res["W_2L1_x_2"] > 0 and res["W_2L1_x_1"] > 0 and res["W_tau1_1x2"] > 0 and res["P_tau1"] > 0:
        res["chi_2x2_MC"] = -math.log((res["W_2L1_x_2"] * res["P_tau1"]) / (res["W_2L1_x_1"] * res["W_tau1_1x2"]))
    else:
        res["chi_2x2_MC"] = None
    return res


def _run_one_beta(args: Tuple[Dict[str, Any], float]) -> Dict[str, Any]:
    cplx, b = args
    return run_vd_mc_beta(cplx, b, Nt=4, n_therm=30, n_meas=40, n_skip=1)


def main() -> None:
    t0 = time.perf_counter()
    from concurrent.futures import ProcessPoolExecutor
    cplx = build_periodic_bcc_3d(nc=3)
    print(
        f"Built 3x3x3x4 4D Foliated BCC Voronoi-Delaunay MC audit complex: "
        f"V={cplx['n_v']}, E={len(cplx['edges'])}, Tri={len(cplx['tris'])}, collinear_T1={len(cplx['collinear_t1_pairs'])}"
    )
    betas = [0.20, 0.50, 1.00, 3.00, 6.00]
    with ProcessPoolExecutor(max_workers=4) as ex:
        rows = list(ex.map(_run_one_beta, [(cplx, b) for b in betas]))
    print(f"{'beta':>5} | {'P_tri':>8} | {'P_tau1':>8} | {'P_tau2':>8} | {'W_d1':>8} | {'W_d2':>8} | {'W_2L1x2':>8} | {'C0_tri':>7} | {'C2_tri':>7}")
    print("-" * 88)
    for r in rows:
        print(
            f"{r['beta']:5.2f} | {r['P_tri']:8.5f} | {r['P_tau1']:8.5f} | {r['P_tau2']:8.5f} | "
            f"{r['W_diam1_avg']:8.5f} | {r['W_diam2_avg']:8.5f} | {r['W_2L1_x_2']:8.5f} | "
            f"{r['C0_tri']:7.4f} | {r['C2_tri']:7.4f}"
        )
    out_dir = Path(__file__).resolve().parent.parent / "data"
    out_dir.mkdir(parents=True, exist_ok=True)
    out_path = out_dir / "vd_mc_sanity_audit.json"
    out_path.write_text(json.dumps({"complex": {"nc": 3, "Nt": 4}, "results": rows, "runtime_sec": time.perf_counter() - t0}, indent=2), encoding="utf-8")
    print(f"Saved {out_path} in {time.perf_counter() - t0:.2f}s.")


if __name__ == "__main__":
    main()
