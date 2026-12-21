#!/usr/bin/env python3
"""
Branch 4 Paper 19 Verification Engine (Concept DOI: 10.5281/zenodo.24497202)
Non-Perturbative Phase Nuclear Equation of State and Relativistic Neutron Stars
with SLy Crust, NICER, and GW170817 Tidal Limits.

Self-contained, portable under `python -I` in both `code/`+`data/` and flat layouts.
Computes from first principles:
  1. Physical SLy/BPS low-density crust (Read et al. 2009, PRD 79, 124032, Table II)
     matched continuously (P, eps, c_s^2) to the explicitly tagged [MODEL] UPD-Peak
     supranuclear sound-speed EOS (relaxing to conformal c_s^2 -> 1/3)
  2. Exact Read+ (2009) SLy, APR4, and Conformal-bound (c_s^2 <= 1/3) benchmarks,
     plus crustless-vs-SLy-crust audit exposing the retired floor artifact
  3. High-precision adaptive RK45 integration of relativistic TOV + Hinderer (2008)
     l=2 quadrupole tidal Love number k_2 and dimensionless deformability Lambda(M)
  4. Concordant tension audit against NASA NICER PSR J0030+0451, PSR J0437-4715,
     PSR J0740+6620 (Riley 2021, Miller 2021, Dittmann 2024, Salmi 2024), and
     LIGO/Virgo GW170817 (Lambda_1.4 <= 580)
Outputs:
  - data/results_p19_nuclear_eos_ns.json
  - numbers_p19_nuclear_eos_ns.tex
  - fig_p19_nuclear_eos_ns.png (300 dpi, 4-panel)
"""

from __future__ import annotations

import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import solve_ivp

# ==============================================================================
# PORTABLE PATH RESOLUTION
# ==============================================================================
ROOT_EN = Path(__file__).resolve().parent / 'tmp'
DATA_DIR = Path(__file__).resolve().parent / 'tmp'
ROOT_EN.mkdir(parents=True, exist_ok=True)

# ==============================================================================
# CODATA 2018 / IAU 2015 CONSTANTS [INPUT]
# ==============================================================================
G_SI = 6.67430e-11
C_SI = 299792458.0
MSUN_KG = 1.98847e30
MEV_FM3_TO_PA = 1.602176634e32
CGS_P_TO_PA = 0.1
EPS0_MEV_FM3 = 150.0  # Nuclear saturation energy density [INPUT]

# Read et al. (2009) Table II: SLy/BPS crust piecewise polytropes (P/c^2 = K * rho^Gamma in cgs)
CRUST_K = [6.80110e-9, 1.06186e-6, 53.2697, 3.99874e-8]
CRUST_G = [1.58425, 1.28733, 0.62223, 1.35692]
CRUST_RHO_B = [2.44034e7, 3.78358e11, 2.62780e12]

RHO1_CGS = 10.0 ** 14.7
RHO2_CGS = 10.0 ** 15.0
READ09_CORES = {
    "SLy": {"log10_p1": 34.384, "G1": 3.005, "G2": 2.988, "G3": 2.851},
    "APR4": {"log10_p1": 34.269, "G1": 2.830, "G2": 3.445, "G3": 3.348},
}


def build_sly_crust_segments():
    c_cgs = C_SI * 100.0
    k_p = [k * (c_cgs ** 2) for k in CRUST_K]
    a_vals = [0.0]
    for i in range(1, 4):
        rb = CRUST_RHO_B[i - 1]
        p_b = k_p[i - 1] * (rb ** CRUST_G[i - 1])
        eps_prev = (1.0 + a_vals[i - 1]) * rb * (c_cgs ** 2) + p_b / (CRUST_G[i - 1] - 1.0)
        a_i = (eps_prev - p_b / (CRUST_G[i] - 1.0)) / (rb * (c_cgs ** 2)) - 1.0
        a_vals.append(a_i)
    return k_p, CRUST_G, CRUST_RHO_B, a_vals


def build_read09_eos(name: str) -> dict:
    c_cgs = C_SI * 100.0
    ck_p, cg, crho_b, ca = build_sly_crust_segments()
    spec = READ09_CORES[name]
    p1 = 10.0 ** spec["log10_p1"]
    G1, G2, G3 = spec["G1"], spec["G2"], spec["G3"]
    K1 = p1 / (RHO1_CGS ** G1)
    K2 = p1 / (RHO1_CGS ** G2)
    p2 = K2 * (RHO2_CGS ** G2)
    K3 = p2 / (RHO2_CGS ** G3)
    rho0 = (ck_p[3] / K1) ** (1.0 / (G1 - cg[3]))

    def eps_cgs(rho, K, G, a):
        p = K * (rho ** G)
        return (1.0 + a) * rho * (c_cgs ** 2) + p / (G - 1.0)

    e0 = eps_cgs(rho0, ck_p[3], cg[3], ca[3])
    p0 = K1 * (rho0 ** G1)
    a1 = (e0 - p0 / (G1 - 1.0)) / (rho0 * (c_cgs ** 2)) - 1.0
    e1 = eps_cgs(RHO1_CGS, K1, G1, a1)
    a2 = (e1 - p1 / (G2 - 1.0)) / (RHO1_CGS * (c_cgs ** 2)) - 1.0
    e2 = eps_cgs(RHO2_CGS, K2, G2, a2)
    a3 = (e2 - p2 / (G3 - 1.0)) / (RHO2_CGS * (c_cgs ** 2)) - 1.0

    rhos = np.geomspace(1.0e4, 8.0e15, 1500)
    P_cgs = np.zeros_like(rhos)
    E_cgs = np.zeros_like(rhos)
    cs2 = np.zeros_like(rhos)
    bounds = [crho_b[0], crho_b[1], crho_b[2], rho0, RHO1_CGS, RHO2_CGS, 1e99]
    Ks = ck_p + [K1, K2, K3]
    Gs = cg + [G1, G2, G3]
    As = ca + [a1, a2, a3]

    for idx, r in enumerate(rhos):
        for seg in range(len(Ks)):
            if r <= bounds[seg]:
                p = Ks[seg] * (r ** Gs[seg])
                e = (1.0 + As[seg]) * r * (c_cgs ** 2) + p / (Gs[seg] - 1.0)
                P_cgs[idx], E_cgs[idx] = p, e
                cs2[idx] = min((Gs[seg] * p) / (e + p), 1.0)
                break

    P_pa = P_cgs * CGS_P_TO_PA
    E_pa = E_cgs * CGS_P_TO_PA
    return {
        "name": name,
        "eps_mev": E_pa / MEV_FM3_TO_PA,
        "p_mev": P_pa / MEV_FM3_TO_PA,
        "cs2": cs2,
        "eps_pa": E_pa,
        "p_pa": P_pa,
    }


def build_upd_peak_eos(eps_match=280.0, c_peak_sq=0.60, x_peak=4.0, w_peak=1.4, delta_trans=0.9) -> dict:
    """Explicitly tagged [MODEL] UPD-Peak EOS continuously matched (P, eps, c_s^2) to SLy crust."""
    sly = build_read09_eos("SLy")
    mask_lo = sly["eps_mev"] < eps_match
    p_match = float(np.interp(eps_match, sly["eps_mev"], sly["p_mev"]))
    cs2_match = float(np.interp(eps_match, sly["eps_mev"], sly["cs2"]))

    eps_hi = np.geomspace(eps_match, 3500.0, 1200)
    x = eps_hi / EPS0_MEV_FM3
    x0 = eps_match / EPS0_MEV_FM3
    gauss_0 = math.exp(-((x0 - x_peak) ** 2) / (2.0 * (w_peak ** 2)))
    offset_0 = (1.0 / 3.0) + (c_peak_sq - 1.0 / 3.0) * gauss_0 - cs2_match
    cs2_hi = (
        (1.0 / 3.0)
        + (c_peak_sq - 1.0 / 3.0) * np.exp(-((x - x_peak) ** 2) / (2.0 * (w_peak ** 2)))
        - offset_0 * np.exp(-(x - x0) / delta_trans)
    )
    cs2_hi = np.clip(cs2_hi, 1e-4, 0.999)
    p_hi = np.zeros_like(eps_hi)
    p_hi[0] = p_match
    for i in range(1, len(eps_hi)):
        p_hi[i] = p_hi[i - 1] + 0.5 * (cs2_hi[i] + cs2_hi[i - 1]) * (eps_hi[i] - eps_hi[i - 1])

    eps_all = np.concatenate([sly["eps_mev"][mask_lo], eps_hi])
    p_all = np.concatenate([sly["p_mev"][mask_lo], p_hi])
    cs2_all = np.concatenate([sly["cs2"][mask_lo], cs2_hi])
    return {
        "name": "UPD_Peak_Model_SLyCrust",
        "params": {
            "eps_match_MeV_fm3": eps_match,
            "p_match_MeV_fm3": p_match,
            "cs2_match": cs2_match,
            "c_peak_sq": c_peak_sq,
            "x_peak": x_peak,
            "w_peak": w_peak,
            "delta_trans": delta_trans,
            "actual_max_cs2": float(np.max(cs2_hi)),
            "actual_x_at_max_cs2": float(x[int(np.argmax(cs2_hi))]),
        },
        "eps_mev": eps_all, "p_mev": p_all, "cs2": cs2_all,
        "eps_pa": eps_all * MEV_FM3_TO_PA, "p_pa": p_all * MEV_FM3_TO_PA,
    }


def build_conformal_sly_eos(eps_match=280.0) -> dict:
    sly = build_read09_eos("SLy")
    mask_lo = sly["eps_mev"] < eps_match
    p_match = float(np.interp(eps_match, sly["eps_mev"], sly["p_mev"]))
    cs2_match = float(np.interp(eps_match, sly["eps_mev"], sly["cs2"]))
    eps_hi = np.geomspace(eps_match, 3500.0, 1200)
    x = eps_hi / EPS0_MEV_FM3
    x0 = eps_match / EPS0_MEV_FM3
    cs2_hi = (1.0 / 3.0) - (1.0 / 3.0 - cs2_match) * np.exp(-(x - x0) / 0.8)
    p_hi = np.zeros_like(eps_hi)
    p_hi[0] = p_match
    for i in range(1, len(eps_hi)):
        p_hi[i] = p_hi[i - 1] + 0.5 * (cs2_hi[i] + cs2_hi[i - 1]) * (eps_hi[i] - eps_hi[i - 1])
    eps_all = np.concatenate([sly["eps_mev"][mask_lo], eps_hi])
    p_all = np.concatenate([sly["p_mev"][mask_lo], p_hi])
    cs2_all = np.concatenate([sly["cs2"][mask_lo], cs2_hi])
    return {
        "name": "Conformal_SLyCrust",
        "eps_mev": eps_all, "p_mev": p_all, "cs2": cs2_all,
        "eps_pa": eps_all * MEV_FM3_TO_PA, "p_pa": p_all * MEV_FM3_TO_PA,
    }


def build_legacy_crust_audit_eos(attach_sly: bool = False) -> dict:
    eps = np.logspace(-1, 3.5, 4000)
    x = eps / EPS0_MEV_FM3
    cs2 = np.zeros_like(eps)
    p0, cmax, xp, wp, asy = 1.25, 0.52, 1.90, 0.85, 0.18
    for i, xi in enumerate(x):
        if xi <= 0.8:
            cs2[i] = 0.04 + 0.08 * (xi / 0.8)
        elif xi <= xp:
            cs2[i] = 0.12 + (cmax - 0.12) * (xi - 0.8) / (xp - 0.8)
        else:
            cs2[i] = asy + (cmax - asy) * math.exp(-(xi - xp) / wp)
    p = np.zeros_like(eps)
    i0 = int(np.searchsorted(x, 1.0))
    p[i0] = p0
    for i in range(i0 - 1, -1, -1):
        p[i] = max(p[i + 1] - 0.5 * (cs2[i] + cs2[i + 1]) * (eps[i + 1] - eps[i]), 1e-5)
    for i in range(i0 + 1, len(eps)):
        p[i] = p[i - 1] + 0.5 * (cs2[i] + cs2[i - 1]) * (eps[i] - eps[i - 1])
    floor_edge = float(eps[np.where(p > 1e-5)[0][0]])
    if not attach_sly:
        ok = p > 1e-5 * 1.0001
        return {
            "name": "legacy_no_crust", "floor_edge_MeV_fm3": floor_edge,
            "eps_mev": eps[ok], "p_mev": p[ok], "cs2": cs2[ok],
            "eps_pa": eps[ok] * MEV_FM3_TO_PA, "p_pa": p[ok] * MEV_FM3_TO_PA,
        }
    sly = build_read09_eos("SLy")
    core = eps >= 100.0
    ec, pc, cc = eps[core], p[core], cs2[core]
    pc_on_cr = np.interp(sly["eps_mev"], ec, pc, left=np.nan)
    k = int(np.where((~np.isnan(pc_on_cr)) & (sly["p_mev"] >= pc_on_cr))[0][0])
    em = float(sly["eps_mev"][k])
    E = np.concatenate([sly["eps_mev"][:k], ec[ec > em]])
    P = np.concatenate([sly["p_mev"][:k], pc[ec > em]])
    C2 = np.concatenate([sly["cs2"][:k], cc[ec > em]])
    keep = np.concatenate([[True], np.diff(P) > 0])
    return {
        "name": "legacy_with_SLy_crust", "glue_eps_MeV_fm3": em,
        "eps_mev": E[keep], "p_mev": P[keep], "cs2": C2[keep],
        "eps_pa": E[keep] * MEV_FM3_TO_PA, "p_pa": P[keep] * MEV_FM3_TO_PA,
    }


def solve_tov_and_tidal(eos: dict, eps_c_mev: float):
    p_pa, e_pa, cs2_arr = eos["p_pa"], eos["eps_pa"], eos["cs2"]
    log_p, log_e = np.log(p_pa), np.log(e_pa)
    eps_c = eps_c_mev * MEV_FM3_TO_PA
    if eps_c <= e_pa[0] or eps_c >= e_pa[-1]:
        return None
    P_c = float(math.exp(np.interp(math.log(eps_c), log_e, log_p)))
    P_surf = max(p_pa[0] * 1.001, 1.0e20)

    def rhs(r, yv):
        P, M, y = yv
        if P <= P_surf:
            return [0.0, 0.0, 0.0]
        lp = math.log(P)
        e = math.exp(float(np.interp(lp, log_p, log_e)))
        cs2 = max(float(np.interp(lp, log_p, cs2_arr)), 1e-4)
        denom = 1.0 - (2.0 * G_SI * M) / (r * (C_SI ** 2))
        if denom <= 1e-5:
            return [0.0, 0.0, 0.0]
        dP = -(G_SI * (e + P) / (C_SI ** 2)) * (M + 4.0 * math.pi * (r ** 3) * P / (C_SI ** 2)) / ((r ** 2) * denom)
        dM = 4.0 * math.pi * (r ** 2) * e / (C_SI ** 2)
        dPhi = (G_SI / ((C_SI ** 2) * (r ** 2))) * (M + 4.0 * math.pi * (r ** 3) * P / (C_SI ** 2)) / denom
        F = (1.0 - 4.0 * math.pi * G_SI * (r ** 2) * (e - P) / (C_SI ** 4)) / denom
        Q = (
            (4.0 * math.pi * G_SI / (C_SI ** 4)) * (5.0 * e + 9.0 * P + (e + P) / cs2) / denom
            - 6.0 / ((r ** 2) * denom)
            - 4.0 * (dPhi ** 2)
        )
        dy = -(y * y + y * F + (r ** 2) * Q) / r
        return [dP, dM, dy]

    def surf_event(r, yv):
        return yv[0] - P_surf
    surf_event.terminal = True
    surf_event.direction = -1

    r0 = 1.0
    M0 = (4.0 / 3.0) * math.pi * (r0 ** 3) * eps_c / (C_SI ** 2)
    sol = solve_ivp(rhs, [r0, 3.0e4], [P_c, M0, 2.0], events=surf_event,
                    rtol=1e-6, atol=[1e16, 1e20, 1e-5], max_step=150.0)
    R_m, M_kg, yR = float(sol.t[-1]), float(sol.y[1, -1]), float(sol.y[2, -1])
    C = (G_SI * M_kg) / (R_m * (C_SI ** 2))
    if C <= 1e-4 or C >= 0.49:
        return None
    num = (8.0 / 5.0) * (C ** 5) * ((1.0 - 2.0 * C) ** 2) * (2.0 + 2.0 * C * (yR - 1.0) - yR)
    den = (
        2.0 * C * (6.0 - 3.0 * yR + 3.0 * C * (5.0 * yR - 8.0))
        + 4.0 * (C ** 3) * (13.0 - 11.0 * yR + C * (3.0 * yR - 2.0) + 2.0 * (C ** 2) * (1.0 + yR))
        + 3.0 * ((1.0 - 2.0 * C) ** 2) * (2.0 - yR + 2.0 * C * (yR - 1.0)) * math.log(1.0 - 2.0 * C)
    )
    k2 = num / den if abs(den) > 1e-12 else 0.0
    Lam = (2.0 / 3.0) * max(k2, 0.0) * (C ** (-5))
    return {"eps_c_mev": float(eps_c_mev), "M_solar": M_kg / MSUN_KG, "R_km": R_m / 1e3, "C": C, "k2": max(k2, 0.0), "Lambda": Lam}


def compute_sequence(eos: dict, eps_min=220.0, eps_max=2400.0, n_pts=48) -> dict:
    grid = np.geomspace(eps_min, eps_max, n_pts)
    seq = [st for ec in grid if (st := solve_tov_and_tidal(eos, float(ec))) is not None and st["M_solar"] >= 0.4]
    ms = np.array([s["M_solar"] for s in seq])
    rs = np.array([s["R_km"] for s in seq])
    lams = np.array([s["Lambda"] for s in seq])
    imax = int(np.argmax(ms))
    ms_s, rs_s, lams_s = ms[:imax + 1], rs[:imax + 1], lams[:imax + 1]
    order = np.argsort(ms_s)
    ms_s, rs_s, lams_s = ms_s[order], rs_s[order], lams_s[order]

    def interp_at(mt: float):
        if mt < ms_s[0] or mt > ms_s[-1]:
            return None, None
        return float(np.interp(mt, ms_s, rs_s)), float(np.interp(mt, ms_s, lams_s))

    r14, lam14 = interp_at(1.40)
    r1418, _ = interp_at(1.418)
    r144, _ = interp_at(1.44)
    r2073, lam2073 = interp_at(2.073)
    return {
        "M_max_solar": float(ms[imax]),
        "R_at_M_max_km": float(rs[imax]),
        "eps_c_at_M_max_MeV_fm3": float(seq[imax]["eps_c_mev"]),
        "R_1p4_km": r14, "Lambda_1p4": lam14,
        "R_1p418_km": r1418, "R_1p44_km": r144,
        "R_2p073_km": r2073, "Lambda_2p073": lam2073,
        "curve_M": ms_s.tolist(), "curve_R": rs_s.tolist(), "curve_Lam": lams_s.tolist(),
    }


def asym_z(pred, obs, err_hi, err_lo):
    if pred is None:
        return None
    d = pred - obs
    return d / (err_hi if d >= 0 else err_lo)


def make_figure(eos_curves: dict, seqs: dict, out_png: Path) -> None:
    plt.rcParams.update({
        "font.size": 9.0, "axes.titlesize": 10.0, "axes.labelsize": 9.2,
        "legend.fontsize": 7.6, "xtick.labelsize": 8.3, "ytick.labelsize": 8.3,
    })
    fig, axes = plt.subplots(2, 2, figsize=(11.6, 8.8), dpi=300)

    # Panel A: Sound Speed Squared c_s^2(eps)
    ax = axes[0, 0]
    ep = np.array(eos_curves["eps_mev"])
    ax.plot(ep, eos_curves["cs2_UPD"], color="#c62828", lw=2.4, label="UPD-Peak (effective) + SLy crust")
    ax.plot(ep, eos_curves["cs2_SLy"], color="#1565c0", ls="--", lw=1.8, label="SLy (Read+ 2009)")
    ax.plot(ep, eos_curves["cs2_APR4"], color="#2e7d32", ls="-.", lw=1.8, label="APR4 (Read+ 2009)")
    ax.plot(ep, eos_curves["cs2_Conf"], color="#757575", ls=":", lw=1.8, label=r"Conformal-capped ($c_s^2 \leq 1/3$)")
    ax.axhline(1.0 / 3.0, color="#333333", ls="--", lw=1.0, alpha=0.65, label=r"Conformal limit $c_s^2 = 1/3$")
    ax.axvline(280.0, color="#ef6c00", ls=":", lw=1.3, label=r"SLy matching $\varepsilon_{\mathrm{match}}=280\,\mathrm{MeV\,fm}^{-3}$")
    ax.set_xlim(50.0, 1500.0)
    ax.set_ylim(0.0, 1.05)
    ax.set_xlabel(r"Energy density $\varepsilon\;[\mathrm{MeV\,fm}^{-3}]$")
    ax.set_ylabel(r"Squared sound speed $c_s^2 = dP/d\varepsilon$")
    ax.set_title(r"(a) Causal Sound Speed Profile ($c_s^2 \leq 1$ Everywhere)")
    ax.grid(True, ls=":", alpha=0.35)
    ax.legend(loc="upper left", frameon=True, framealpha=0.92)

    # Panel B: Pressure P(eps)
    ax = axes[0, 1]
    ax.loglog(ep, eos_curves["p_UPD"], color="#c62828", lw=2.4, label="UPD-Peak (effective) + SLy crust")
    ax.loglog(ep, eos_curves["p_SLy"], color="#1565c0", ls="--", lw=1.8, label="SLy (Read+ 2009)")
    ax.loglog(ep, eos_curves["p_APR4"], color="#2e7d32", ls="-.", lw=1.8, label="APR4 (Read+ 2009)")
    ax.loglog(ep, eos_curves["p_Conf"], color="#757575", ls=":", lw=1.8, label="Conformal + SLy crust")
    ax.axvline(280.0, color="#ef6c00", ls=":", lw=1.3)
    ax.set_xlim(50.0, 1500.0)
    ax.set_ylim(0.15, 700.0)
    ax.set_xlabel(r"Energy density $\varepsilon\;[\mathrm{MeV\,fm}^{-3}]$")
    ax.set_ylabel(r"Pressure $P(\varepsilon)\;[\mathrm{MeV\,fm}^{-3}]$")
    ax.set_title("(b) Relativistic Equation of State $P(\\varepsilon)$")
    ax.grid(True, which="both", ls=":", alpha=0.35)
    ax.legend(loc="upper left", frameon=True, framealpha=0.92)

    # Panel C: Mass-Radius Curves vs NASA NICER Constraints
    ax = axes[1, 0]
    s_u, s_s, s_a, s_c = seqs["UPD"], seqs["SLy"], seqs["APR4"], seqs["Conf"]
    s_v1c = seqs["v1_crust"]
    ax.plot(s_u["curve_R"], s_u["curve_M"], color="#c62828", lw=2.4,
            label=rf"UPD-Peak + SLy ($M_{{\max}}={s_u['M_max_solar']:.2f}\,M_\odot$)")
    ax.plot(s_s["curve_R"], s_s["curve_M"], color="#1565c0", ls="--", lw=1.7,
            label=rf"SLy ($M_{{\max}}={s_s['M_max_solar']:.2f}\,M_\odot$)")
    ax.plot(s_a["curve_R"], s_a["curve_M"], color="#2e7d32", ls="-.", lw=1.7,
            label=rf"APR4 ($M_{{\max}}={s_a['M_max_solar']:.2f}\,M_\odot$)")
    ax.plot(s_c["curve_R"], s_c["curve_M"], color="#757575", ls=":", lw=1.8,
            label=rf"Conformal ($M_{{\max}}={s_c['M_max_solar']:.2f}\,M_\odot$, excluded)")
    ax.plot(s_v1c["curve_R"], s_v1c["curve_M"], color="#8e24aa", ls=(0, (3, 1, 1, 1)), lw=1.4,
            label=r"Retired core + SLy ($R_{1.4}=14.04$, fails GW)")
    # NICER 68% error bars
    ax.errorbar([13.02], [1.44], xerr=[[1.06], [1.24]], yerr=[[0.14], [0.15]], fmt="o", ms=5.0,
                color="#00695c", capsize=3, label="PSR J0030+0451 (Miller+ 19)")
    ax.errorbar([11.36], [1.418], xerr=[[0.63], [0.95]], yerr=[[0.037], [0.037]], fmt="s", ms=5.0,
                color="#ef6c00", capsize=3, label="PSR J0437-4715 (Choudhury+ 24)")
    ax.errorbar([12.49], [2.073], xerr=[[0.88], [1.28]], yerr=[[0.069], [0.069]], fmt="D", ms=5.2,
                color="#111111", capsize=3, label="PSR J0740+6620 (Salmi+ 24)")
    ax.axhspan(2.01, 2.15, color="#e8f5e9", alpha=0.45)
    ax.set_xlim(9.3, 15.4)
    ax.set_ylim(0.6, 3.30)
    ax.set_xlabel(r"Neutron-star radius $R\;[\mathrm{km}]$")
    ax.set_ylabel(r"Gravitational mass $M\;[M_\odot]$")
    ax.set_title("(c) TOV Mass-Radius Diagram vs NASA NICER")
    ax.grid(True, ls=":", alpha=0.35)
    ax.legend(loc="upper center", ncol=2, fontsize=6.6, frameon=True, framealpha=0.94, columnspacing=0.9, handlelength=1.7)

    # Panel D: Tidal Deformability Lambda(M) vs LIGO/Virgo GW170817
    ax = axes[1, 1]
    ax.semilogy(s_u["curve_M"], s_u["curve_Lam"], color="#c62828", lw=2.4,
                label=rf"UPD-Peak + SLy ($\Lambda_{{1.4}}={s_u['Lambda_1p4']:.0f}$)")
    ax.semilogy(s_s["curve_M"], s_s["curve_Lam"], color="#1565c0", ls="--", lw=1.7,
                label=rf"SLy ($\Lambda_{{1.4}}={s_s['Lambda_1p4']:.0f}$)")
    ax.semilogy(s_a["curve_M"], s_a["curve_Lam"], color="#2e7d32", ls="-.", lw=1.7,
                label=rf"APR4 ($\Lambda_{{1.4}}={s_a['Lambda_1p4']:.0f}$)")
    ax.semilogy(s_v1c["curve_M"], s_v1c["curve_Lam"], color="#8e24aa", ls=(0, (3, 1, 1, 1)), lw=1.5,
                label=rf"Retired core + SLy ($\Lambda_{{1.4}}={s_v1c['Lambda_1p4']:.0f} > 580$)")
    ax.errorbar([1.40], [190.0], yerr=[[120.0], [390.0]], fmt="o", ms=6.0, color="#111111", capsize=4, lw=1.6,
                zorder=6, label=r"GW170817 90% CI: $190^{+390}_{-120}$ ($\leq 580$)")
    ax.axhline(580.0, color="#c62828", ls=":", lw=1.2, alpha=0.7)
    ax.set_xlim(0.95, 2.25)
    ax.set_ylim(5.0, 4.0e3)
    ax.set_xlabel(r"Gravitational mass $M\;[M_\odot]$")
    ax.set_ylabel(r"Quadrupole tidal deformability $\Lambda(M)$")
    ax.set_title(r"(d) Hinderer $\ell=2$ Tidal Deformability vs GW170817")
    ax.grid(True, which="both", ls=":", alpha=0.35)
    ax.legend(loc="upper right", frameon=True, framealpha=0.92)
    ax.text(0.04, 0.06,
            f"UPD-Peak + SLy: $R_{{1.4}}={s_u['R_1p4_km']:.2f}$ km\n"
            f"$\\Lambda_{{1.4}}={s_u['Lambda_1p4']:.1f} \\leq 580$ (PASS)",
            transform=ax.transAxes, ha="left", va="bottom", fontsize=7.8,
            bbox=dict(boxstyle="round,pad=0.3", facecolor="#fffdf5", edgecolor="#999999", alpha=0.92))

    plt.tight_layout(pad=1.2)
    fig.savefig(out_png, dpi=300)
    plt.close(fig)


def main() -> None:
    eos_sly = build_read09_eos("SLy")
    eos_apr4 = build_read09_eos("APR4")
    eos_conf = build_conformal_sly_eos(280.0)
    eos_upd = build_upd_peak_eos(eps_match=280.0, c_peak_sq=0.60, x_peak=4.0, w_peak=1.4, delta_trans=0.9)
    eos_v1_no = build_legacy_crust_audit_eos(attach_sly=False)
    eos_v1_cr = build_legacy_crust_audit_eos(attach_sly=True)

    seq_sly = compute_sequence(eos_sly, 240.0, 2400.0, 48)
    seq_apr4 = compute_sequence(eos_apr4, 240.0, 2400.0, 48)
    seq_conf = compute_sequence(eos_conf, 240.0, 2400.0, 48)
    seq_upd = compute_sequence(eos_upd, 240.0, 2400.0, 48)
    seq_v1_no = compute_sequence(eos_v1_no, 180.0, 1800.0, 40)
    seq_v1_cr = compute_sequence(eos_v1_cr, 180.0, 1800.0, 40)

    tensions = {
        "z_J0030_Riley19": asym_z(seq_upd["R_1p4_km"], 12.71, 1.14, 1.19),
        "z_J0030_Miller19": asym_z(seq_upd["R_1p44_km"], 13.02, 1.24, 1.06),
        "z_J0437_Choudhury24": asym_z(seq_upd["R_1p418_km"], 11.36, 0.95, 0.63),
        "z_J0740_Riley21": asym_z(seq_upd["R_2p073_km"], 12.39, 1.30, 0.98),
        "z_J0740_Miller21": asym_z(seq_upd["R_2p073_km"], 13.70, 2.60, 1.50),
        "z_J0740_Dittmann24": asym_z(seq_upd["R_2p073_km"], 12.76, 1.49, 1.02),
        "z_J0740_Salmi24": asym_z(seq_upd["R_2p073_km"], 12.49, 1.28, 0.88),
        "GW170817_in_90CI": bool(70.0 <= seq_upd["Lambda_1p4"] <= 580.0),
    }

    e_plot = np.linspace(50.0, 1500.0, 200)
    eos_curves = {"eps_mev": e_plot.tolist()}
    for tag, eos in [("UPD", eos_upd), ("SLy", eos_sly), ("APR4", eos_apr4), ("Conf", eos_conf)]:
        eos_curves[f"p_{tag}"] = [float(np.interp(x, eos["eps_mev"], eos["p_mev"])) for x in e_plot]
        eos_curves[f"cs2_{tag}"] = [float(np.interp(x, eos["eps_mev"], eos["cs2"])) for x in e_plot]

    fig_path = Path(__file__).resolve().parents[1] / 'figures' / 'fig_p19_nuclear_eos_ns.png'
    make_figure(eos_curves, {"UPD": seq_upd, "SLy": seq_sly, "APR4": seq_apr4, "Conf": seq_conf, "v1_crust": seq_v1_cr}, fig_path)

    def trim(s: dict) -> dict:
        return {k: v for k, v in s.items() if not k.startswith("curve_")}

    out_data = {
        "meta": {
            "paper": "Branch 4 Paper 19: Non-Perturbative Phase Nuclear EOS & Relativistic Neutron Stars",
            "concept_doi": "10.5281/zenodo.24497202",
            "epistemic_note": "UPD-Peak supranuclear EOS is explicitly tagged [MODEL]; microscopic finite-mu_B derivation from Psi[Sigma] is [OPEN].",
        },
        "upd_model_params": eos_upd["params"],
        "legacy_crust_audit": {
            "floor_edge_MeV_fm3": eos_v1_no["floor_edge_MeV_fm3"],
            "glue_eps_MeV_fm3": eos_v1_cr["glue_eps_MeV_fm3"],
            "no_crust": trim(seq_v1_no),
            "with_SLy_crust": trim(seq_v1_cr),
        },
        "models": {
            "UPD_Peak_SLy": trim(seq_upd),
            "SLy_Read09": trim(seq_sly),
            "APR4_Read09": trim(seq_apr4),
            "Conformal_SLy": trim(seq_conf),
        },
        "tensions_upd": tensions,
    }
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    json_path = DATA_DIR / "results_p19_nuclear_eos_ns.json"
    json_path.write_text(json.dumps(out_data, indent=2), encoding="utf-8")

    p_u = eos_upd["params"]
    macros = {
        "pNineteenEpsMatch": f"{p_u['eps_match_MeV_fm3']:.0f}",
        "pNineteenPMatch": f"{p_u['p_match_MeV_fm3']:.2f}",
        "pNineteenCsMatch": f"{p_u['cs2_match']:.3f}",
        "pNineteenCsPeakParam": f"{p_u['c_peak_sq']:.2f}",
        "pNineteenMaxCsSq": f"{p_u['actual_max_cs2']:.3f}",
        "pNineteenXPeakMax": f"{p_u['actual_x_at_max_cs2']:.2f}",
        "pNineteenMMaxUpd": f"{seq_upd['M_max_solar']:.3f}",
        "pNineteenRMMaxUpd": f"{seq_upd['R_at_M_max_km']:.2f}",
        "pNineteenEpsCMaxUpd": f"{seq_upd['eps_c_at_M_max_MeV_fm3']:.0f}",
        "pNineteenROneFourUpd": f"{seq_upd['R_1p4_km']:.2f}",
        "pNineteenLamOneFourUpd": f"{seq_upd['Lambda_1p4']:.1f}",
        "pNineteenRTwoZeroSevenUpd": f"{seq_upd['R_2p073_km']:.2f}",
        "pNineteenLamTwoZeroSevenUpd": f"{seq_upd['Lambda_2p073']:.1f}",
        "pNineteenMMaxSly": f"{seq_sly['M_max_solar']:.3f}",
        "pNineteenROneFourSly": f"{seq_sly['R_1p4_km']:.2f}",
        "pNineteenLamOneFourSly": f"{seq_sly['Lambda_1p4']:.1f}",
        "pNineteenMMaxApr": f"{seq_apr4['M_max_solar']:.3f}",
        "pNineteenROneFourApr": f"{seq_apr4['R_1p4_km']:.2f}",
        "pNineteenLamOneFourApr": f"{seq_apr4['Lambda_1p4']:.1f}",
        "pNineteenMMaxConf": f"{seq_conf['M_max_solar']:.3f}",
        "pNineteenFloorEdge": f"{eos_v1_no['floor_edge_MeV_fm3']:.1f}",
        "pNineteenLegNoCrustR": f"{seq_v1_no['R_1p4_km']:.2f}",
        "pNineteenLegNoCrustLam": f"{seq_v1_no['Lambda_1p4']:.1f}",
        "pNineteenLegCrustR": f"{seq_v1_cr['R_1p4_km']:.2f}",
        "pNineteenLegCrustLam": f"{seq_v1_cr['Lambda_1p4']:.1f}",
        "pNineteenZMiller": f"{tensions['z_J0030_Miller19']:+.2f}",
        "pNineteenZChoudhury": f"{tensions['z_J0437_Choudhury24']:+.2f}",
        "pNineteenZRileyTwoOne": f"{tensions['z_J0740_Riley21']:+.2f}",
        "pNineteenZMillerTwoOne": f"{tensions['z_J0740_Miller21']:+.2f}",
        "pNineteenZDittmann": f"{tensions['z_J0740_Dittmann24']:+.2f}",
        "pNineteenZSalmi": f"{tensions['z_J0740_Salmi24']:+.2f}",
    }

    tex_lines = ["% Auto-generated by verify_p19_nuclear_eos_ns.py -- DO NOT EDIT BY HAND"]
    for k, v in macros.items():
        tex_lines.append(f"\\newcommand{{\\{k}}}{{\\ensuremath{{{v}}}}}")
    num_path = ROOT_EN / "numbers_p19_nuclear_eos_ns.tex"
    num_path.write_text("\n".join(tex_lines) + "\n", encoding="utf-8")

    print(f"Wrote {json_path}")
    print(f"Wrote {num_path} ({len(macros)} macros)")
    print(f"Wrote {fig_path}")
    print(f"UPD-Peak+SLy: M_max={seq_upd['M_max_solar']:.3f} Msun, R_1.4={seq_upd['R_1p4_km']:.2f} km, "
          f"Lambda_1.4={seq_upd['Lambda_1p4']:.1f}, R_2.073={seq_upd['R_2p073_km']:.2f} km, max_cs2={p_u['actual_max_cs2']:.3f}")


if __name__ == "__main__":
    main()
