#!/usr/bin/env python3
"""
Pure NumPy/SciPy Verification Engine for Chapter 7 (Part III, Chapter 7:
Early Universe & Unimodular Dark Energy) of the Unified Phase Dynamics Living Monograph.

Zero SymPy, zero matplotlib imports required; runs cleanly under `python -I`.
Verifies all 236 master macros (P15: 83, P16: 54, P17: 53, P18: 46) and executes
independent first-principles numerical checks for every Chapter 7 guardrail (H1-H9):
  - Sec 7.1 (Inflation): RK45 Starobinsky ODE vs analytic (1-2/N, 12/N^2 & subleading ln N),
    pulls against Planck 2018, ACT DR6 alone, P-ACT, P-ACT-LB, SPT-3G D1, and CMB-SPA,
    one-loop 10.73-order shortfall, and Mechanisms 16A/16B/16C.
  - Sec 7.2 (PBH & PTA): Unmodified N*=55 extrapolation, Kohri-Terada 2D Gauss-Legendre
    SIGW integration, Mechanisms 17A/17B, and Hayward fakeon-saturated core (M_rem = 3/16 M_P).
  - Sec 7.3 (BBN & 7Li): High-precision (rtol=1e-12, atol=1e-18) 8-species, 12-reaction
    Radau BBN network at GR, canonical Ch. 6 broad-window (Delta G/G = -1.50e-3), and
    drag-excluded luminal curve (Delta G/G = -2.00e-7), cross-checked against analytical
    N_eff-equivalent scaling; PRIMAT calibration offsets & unified quadrature 7Li pulls;
    Tsallis Gamow quadrature (unified quadrature pulls) & published Korn+ 2006 A(Li)=2.54+/-0.10.
  - Sec 7.4 (Unimodular Lambda & DESI DR2): Trace-free unimodular decoupling, Kramers-Kronig
    p=2 kernel, Mode-2 failure on Planck theta* + full 13x13 DESI DR2, fair 1-parameter
    theta*-locked LCDM (omega_c free) & wCDM (w free) AIC/BIC comparisons vs external
    Buchert-Wiltshire-inspired FLRW w(z) ansatz, separate SDSS DR16 f*sigma8 (no BAO double
    counting), and Valcin+ 2025 globular-cluster age audit.
"""
from __future__ import annotations

import json
import math
import re
from pathlib import Path

import numpy as np
from scipy import integrate, interpolate, optimize

PKG_ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = PKG_ROOT / "data"
OUT_DIR = PKG_ROOT / "outputs"
MASTER_MACROS = DATA_DIR / "numbers_book_master.tex"
OUT_JSON = OUT_DIR / "ch07_early_universe_desi.json"

# --- Physical Constants (CODATA 2018-2022) ---
C = 2.99792458e8                  # m/s
C_KM_S = 299792.458               # km/s
HBAR = 1.054571817e-34            # J s
G_N = 6.67430e-11                 # m^3 kg^-1 s^-2
KB = 1.380649e-23                 # J / K
EV_J = 1.602176634e-19            # J / eV
GEV_J = 1.602176634e-10           # J / GeV
MPC_M = 3.0856775814913673e22     # m
YR_S = 365.25 * 86400.0           # s
GYR_S = 1.0e9 * YR_S              # s
HBAR_MEV_S = 6.582119569e-22      # MeV s
K_B_MEV_K = 8.617333262e-11       # MeV / K

L_P = math.sqrt(HBAR * G_N / (C ** 3))
M_P_KG = math.sqrt(HBAR * C / G_N)
M_P_GEV = M_P_KG * (C ** 2) / GEV_J
M_PL_RED_GEV = M_P_GEV / math.sqrt(8.0 * math.pi)
M_PL_MEV = M_P_GEV * 1.0e3
T_P_K = (M_P_KG * (C ** 2)) / KB

# UV fakeon regulator scale (N_G = 48, s_min = l_P^2 / 48)
N_G_EXACT = 48.0
S_MIN = (L_P ** 2) / N_G_EXACT
L_ZERO = math.sqrt(S_MIN)
M_UV_GEV = (HBAR * C / L_ZERO) / GEV_J

# Canonical UPD background & Planck 2018 anchors
OMEGA_M_CANON = 0.310
OMEGA_2_CANON = 0.690
OMEGA_R_CANON = 9.15e-5
H0_CANON = 67.627
H0_CANON_SI = H0_CANON * 1000.0 / MPC_M
R_A_MODE2 = 1.96
W_AMP_MODE2 = 0.14
TAU_REL_GYR = (1.0 / (R_A_MODE2 * H0_CANON_SI)) / GYR_S

T_CMB0_K = 2.7255
N_EFF_SM = 3.044
SUM_M_NU_EV = 0.06
PLANCK18_H0 = 67.36
PLANCK18_OMBH2 = 0.02237
PLANCK18_OMCH2 = 0.1200
PLANCK18_100THETA = 1.04110
PLANCK18_100THETA_SIG = 0.00031
PLANCK18_Z_STAR = 1089.92
PLANCK18_Z_DRAG = 1059.94
PLANCK18_SIGMA8_0 = 0.8111

# BBN constants (PDG 2024 & Planck 2018)
M_E_MEV = 0.51099895
Q_NP_MEV = 1.29333236
TAU_N_S = 878.4
ETA_10_PLANCK = 6.127


# ==============================================================================
# 0. Master Macro Presence Audit (236 Macros across P15-P18)
# ==============================================================================
def audit_master_macros() -> dict:
    txt = MASTER_MACROS.read_text(encoding="utf-8")
    expected = {"pFifteen": 83, "pSixteen": 54, "pSeventeen": 53, "pEighteen": 46}
    counts = {}
    empty = []
    for pref in expected:
        matches = re.findall(r"\\newcommand\{\\(" + pref + r"[A-Za-z]+)\}\{([^}]*)\}", txt)
        counts[pref] = len(matches)
        for name, val in matches:
            if not val.strip():
                empty.append(name)
    passed = (counts == expected) and (len(empty) == 0)
    return {
        "counts": counts,
        "expected": expected,
        "total": sum(counts.values()),
        "empty": empty,
        "passed": passed,
    }


# ==============================================================================
# 1. Section 7.1: Primordial Inflation (H1, H2, H3)
# ==============================================================================
def audit_sec71_inflation() -> dict:
    # Exact dimensionless Einstein-frame Starobinsky potential (M_Pl,red = 1, M = 1)
    c_sq = math.sqrt(2.0 / 3.0)

    def V(phi: float) -> float:
        e = math.exp(-c_sq * phi)
        return 0.75 * ((1.0 - e) ** 2)

    def dV(phi: float) -> float:
        e = math.exp(-c_sq * phi)
        return 1.5 * c_sq * e * (1.0 - e)

    # Slow-roll initial condition at phi0 = 5.65
    phi0 = 5.65
    h0 = math.sqrt(V(phi0) / 3.0)
    dphi0 = -dV(phi0) / (3.0 * h0)

    def rhs(t: float, y: np.ndarray) -> list[float]:
        phi, dphi, N = float(y[0]), float(y[1]), float(y[2])
        h = math.sqrt((0.5 * dphi * dphi + V(phi)) / 3.0)
        ddphi = -3.0 * h * dphi - dV(phi)
        return [dphi, ddphi, h]

    def end_event(t: float, y: np.ndarray) -> float:
        phi, dphi = float(y[0]), float(y[1])
        h2 = (0.5 * dphi * dphi + V(phi)) / 3.0
        eps_h = 0.5 * dphi * dphi / h2
        return 1.0 - eps_h

    end_event.terminal = True
    end_event.direction = -1

    sol = integrate.solve_ivp(
        rhs, (0.0, 400.0), [phi0, dphi0, 0.0],
        method="RK45", events=end_event, rtol=1e-11, atol=1e-13, dense_output=True,
    )
    assert sol.success and len(sol.t_events[0]) == 1
    t_end = float(sol.t_events[0][0])
    phi_end, dphi_end, N_end = [float(v) for v in sol.sol(t_end)]

    # Observational n_s benchmarks (H1)
    ns_datasets = {
        "Planck_2018": (0.9649, 0.0042),
        "ACT_DR6_alone": (0.9666, 0.0077),
        "P_ACT": (0.9709, 0.0038),
        "P_ACT_LB": (0.9743, 0.0034),
        "SPT3G_D1_alone": (0.9510, 0.0110),
        "CMB_SPA_joint": (0.9679, 0.0033),  # Primary CMB only (SPT-3G D1 + ACT DR6 + Planck, ell<1000 Planck; PRD 113, 2026)
    }

    # Exact potential slow-roll end point eps_V(phi_end_SR) = 1
    def eps_V(phi: float) -> float:
        e = math.exp(-c_sq * phi)
        return (4.0 / 3.0) * (e / (1.0 - e)) ** 2

    def eta_V(phi: float) -> float:
        e = math.exp(-c_sq * phi)
        return -(4.0 / 3.0) * e * (1.0 - 2.0 * e) / ((1.0 - e) ** 2)

    phi_end_sr = float(optimize.brentq(lambda p: eps_V(p) - 1.0, 0.5, 2.0))
    # Analytic e-fold integral N_SR(phi) = 3/4 [exp(c*phi) - exp(c*phi_end) - c*(phi - phi_end)]
    def N_sr_exact(phi: float) -> float:
        return 0.75 * (math.exp(c_sq * phi) - math.exp(c_sq * phi_end_sr) - c_sq * (phi - phi_end_sr))

    rows = {}
    for N_star in (50, 55, 57, 60):
        N_target = N_end - float(N_star)
        t_star = float(optimize.brentq(lambda t: float(sol.sol(t)[2]) - N_target, 0.0, t_end, xtol=1e-12))

        def eval_at_t(t_val: float) -> tuple[float, float, float, float]:
            p, dp, _ = [float(v) for v in sol.sol(t_val)]
            h2 = (0.5 * dp * dp + V(p)) / 3.0
            h = math.sqrt(h2)
            eps1 = 0.5 * dp * dp / h2
            return p, dp, h, eps1

        phi_s, dphi_s, h_s, eps1 = eval_at_t(t_star)
        dt = 1e-4
        _, _, _, ep_p = eval_at_t(t_star + dt)
        _, _, _, ep_m = eval_at_t(t_star - dt)
        dN_p = float(sol.sol(t_star + dt)[2]) - float(sol.sol(t_star)[2])
        dN_m = float(sol.sol(t_star)[2]) - float(sol.sol(t_star - dt)[2])
        eps2 = (math.log(ep_p) - math.log(ep_m)) / (dN_p + dN_m)

        # Second derivative for running alpha_s = d n_s / dN
        def ns_of_t(tv: float) -> float:
            _, _, _, e1 = eval_at_t(tv)
            _, _, _, e1p = eval_at_t(tv + dt)
            _, _, _, e1m = eval_at_t(tv - dt)
            dn = float(sol.sol(tv + dt)[2]) - float(sol.sol(tv - dt)[2])
            e2 = (math.log(e1p) - math.log(e1m)) / dn
            return 1.0 - 2.0 * e1 - e2

        ns_ode = 1.0 - 2.0 * eps1 - eps2
        r_ode = 16.0 * eps1
        dt2 = 5e-3
        alps_ode = (ns_of_t(t_star + dt2) - ns_of_t(t_star - dt2)) / (
            float(sol.sol(t_star + dt2)[2]) - float(sol.sol(t_star - dt2)[2])
        )
        As_over_M2 = (h_s ** 2) / (8.0 * (math.pi ** 2) * eps1)

        # Leading-order analytic & exact potential slow-roll comparison (H2)
        ns_lo = 1.0 - 2.0 / N_star
        r_lo = 12.0 / (N_star ** 2)
        phi_sr = float(optimize.brentq(lambda p: N_sr_exact(p) - N_star, 3.0, 7.0))
        e1_sr = eps_V(phi_sr)
        e2_sr = eta_V(phi_sr)
        ns_sr = 1.0 - 6.0 * e1_sr + 2.0 * e2_sr
        r_sr = 16.0 * e1_sr
        # Effective N_eff = (3/4)*exp(c_sq * phi_sr) showing exact logarithmic shift
        N_eff_sr = 0.75 * math.exp(c_sq * phi_sr)

        pulls = {k: (ns_ode - mu) / sig for k, (mu, sig) in ns_datasets.items()}
        rows[f"N{N_star}"] = {
            "N_star": N_star,
            "phi_star_ODE": phi_s,
            "H_over_M_ODE": h_s,
            "ns_ODE": ns_ode,
            "r_ODE": r_ode,
            "alpha_s_ODE": alps_ode,
            "As_over_M2_ODE": As_over_M2,
            "ns_LO_1m2overN": ns_lo,
            "r_LO_12overN2": r_lo,
            "phi_star_SR": phi_sr,
            "N_eff_SR_exp": N_eff_sr,
            "ns_exact_SR": ns_sr,
            "r_exact_SR": r_sr,
            "delta_ns_ODE_minus_LO": ns_ode - ns_lo,
            "delta_r_ODE_minus_LO": r_ode - r_lo,
            "BK18_margin": 0.036 / r_ode,
            "pulls": pulls,
        }

    # Scale & one-loop audit at N* = 55
    As_obs = 2.100e-9
    alpha_1L = (4 + 3 * 45 + 12 * 12) / (240.0 * (math.pi ** 2))  # 283 / (240 pi^2)
    M_req_55 = M_PL_RED_GEV * math.sqrt(As_obs / rows["N55"]["As_over_M2_ODE"])
    H_inf_55 = rows["N55"]["H_over_M_ODE"] * M_req_55
    alpha_req_55 = (M_PL_RED_GEV / M_req_55) ** 2
    alpha_req_60 = (M_PL_RED_GEV / (M_PL_RED_GEV * math.sqrt(As_obs / rows["N60"]["As_over_M2_ODE"]))) ** 2
    As_at_1L_55 = rows["N55"]["As_over_M2_ODE"] / alpha_1L
    gap_fac = alpha_req_55 / alpha_1L
    uv_supp_ode = (H_inf_55 / M_UV_GEV) ** 4

    # Slow-roll benchmark at N* = 55 for 16A/16B/16C
    phi_sr55 = rows["N55"]["phi_star_SR"]
    v_sr55 = V(phi_sr55)
    e1_sr55 = eps_V(phi_sr55)
    As_over_M2_sr55 = v_sr55 / (24.0 * (math.pi ** 2) * e1_sr55)
    M_req_sr55 = M_PL_RED_GEV * math.sqrt(As_obs / As_over_M2_sr55)
    H_inf_sr55 = math.sqrt(v_sr55 / 3.0) * M_req_sr55
    alpha_req_sr55 = (M_PL_RED_GEV / M_req_sr55) ** 2
    uv_supp_sr = (H_inf_sr55 / M_UV_GEV) ** 4

    # Mechanism 16A
    S_gh = 8.0 * (math.pi ** 2) * ((M_PL_RED_GEV / H_inf_sr55) ** 2)
    N_edge = 48.0 * S_gh
    N_sp_req = alpha_req_sr55 / alpha_1L
    Lambda_sp = M_PL_RED_GEV / math.sqrt(N_sp_req)

    # Mechanism 16B (critical Higgs / non-minimal plateau class)
    xi_over_sqrt_lam = M_PL_RED_GEV / (math.sqrt(3.0) * M_req_sr55)
    scan_16B = []
    for lam in (0.1293, 1e-4, 1e-6):
        xi = xi_over_sqrt_lam * math.sqrt(lam)
        lam_uvac = M_PL_RED_GEV / xi
        lam_uinf = M_PL_RED_GEV / math.sqrt(xi)
        scan_16B.append({
            "lambda_eff": lam,
            "xi": xi,
            "Lambda_U_vac_GeV": lam_uvac,
            "Lambda_U_inf_GeV": lam_uinf,
            "Lambda_U_vac_over_H": lam_uvac / H_inf_sr55,
            "Lambda_U_inf_over_H": lam_uinf / H_inf_sr55,
        })

    ok = (
        abs(phi_end - 0.61464) < 1e-3
        and abs(rows["N55"]["ns_ODE"] - 0.96444) < 1e-4
        and abs(rows["N55"]["r_ODE"] - 0.00364) < 5e-5
        and abs(rows["N60"]["ns_ODE"] - 0.96736) < 1e-4
        and abs(rows["N60"]["r_ODE"] - 0.00308) < 5e-5
        and abs(math.log10(gap_fac) - 10.7324) < 0.01
        and abs(xi_over_sqrt_lam - 47338.0) < 50.0
    )
    return {
        "phi_end_ODE": phi_end,
        "phi_end_SR": phi_end_sr,
        "rows": rows,
        "alpha_1L": alpha_1L,
        "As_at_1L_N55": As_at_1L_55,
        "M_req_N55_GeV": M_req_55,
        "H_inf_N55_GeV": H_inf_55,
        "alpha_req_N55": alpha_req_55,
        "alpha_req_N60": alpha_req_60,
        "gap_factor": gap_fac,
        "log10_gap": math.log10(gap_fac),
        "UV_supp_ODE": uv_supp_ode,
        "SR_N55": {
            "ns": rows["N55"]["ns_exact_SR"],
            "r": rows["N55"]["r_exact_SR"],
            "M_req_GeV": M_req_sr55,
            "H_inf_GeV": H_inf_sr55,
            "alpha_req": alpha_req_sr55,
            "alpha_R2_req": alpha_req_sr55 / 12.0,
            "UV_supp_SR": uv_supp_sr,
        },
        "mech_16A": {
            "S_GH": S_gh,
            "N_edge_cells": N_edge,
            "N_sp_req": N_sp_req,
            "Lambda_sp_GeV": Lambda_sp,
            "Lambda_sp_over_H": Lambda_sp / H_inf_sr55,
        },
        "mech_16B": {
            "xi_over_sqrt_lambda": xi_over_sqrt_lam,
            "lambda_for_xi_1": 1.0 / (xi_over_sqrt_lam ** 2),
            "scan": scan_16B,
        },
        "passed": ok,
    }


# ==============================================================================
# 2. Section 7.2: PBHs, NANOGrav 15-Year SGWB & Regular Hayward Remnants (H4)
# ==============================================================================
def audit_sec72_pbh_nanograv(sec71: dict) -> dict:
    ns = sec71["rows"]["N55"]["ns_ODE"]
    r_val = sec71["rows"]["N55"]["r_ODE"]
    alps = sec71["rows"]["N55"]["alpha_s_ODE"]
    As = 2.100e-9
    k_star = 0.05  # Mpc^-1
    f_pta = 1.0e-8  # 10 nHz
    k_pta = 2.0 * math.pi * f_pta * MPC_M / C
    M_hor = ((1.54e-9 / f_pta) ** 2)  # M_sun

    ln_kk = math.log(k_pta / k_star)
    P_unmod = As * math.exp((ns - 1.0) * ln_kk + 0.5 * alps * (ln_kk ** 2))
    c_g = 0.39
    om_r_h2 = 4.184e-5
    om_tens = (1.0 / 24.0) * c_g * om_r_h2 * r_val * As * ((k_pta / k_star) ** (-r_val / 8.0))
    om_sigw_unmod = 0.822 * c_g * om_r_h2 * (P_unmod ** 2)

    delta_c = 0.45
    sigma_unmod = math.sqrt((16.0 / 81.0) * P_unmod)
    nu_unmod = delta_c / sigma_unmod
    log10_beta_unmod = -(nu_unmod ** 2) / (2.0 * math.log(10.0))

    # NANOGrav 15-year empirical benchmarks
    A_gwb = 2.4e-15
    f_yr = 1.0 / YR_S
    H100_si = 100.0e3 / MPC_M
    om_ng_fyr = (2.0 * (math.pi ** 2) / (3.0 * (H100_si ** 2))) * (f_yr ** 2) * (A_gwb ** 2)
    om_ng_10_smbhb = om_ng_fyr * ((f_pta / f_yr) ** (2.0 / 3.0))
    om_ng_10_ref = 1.10e-9
    tens_short = om_ng_10_ref / om_tens
    sigw_short = om_ng_10_ref / om_sigw_unmod

    # Kohri-Terada 2D Gauss-Legendre integration for exploratory [MODEL] log-normal peak
    P_req_si = math.sqrt(om_ng_10_ref / (0.822 * c_g * om_r_h2))
    enh_over_As = P_req_si / As
    ceil_ratio = P_req_si / 0.030

    # Exact Kohri-Terada I_RD^2(u, v) kernel on 2D Gauss-Legendre grid
    f_p = 15.0e-9
    k_p = 2.0 * math.pi * f_p * MPC_M / C
    Delta = 0.50
    A_peak = 0.024

    def P_enh(k: np.ndarray) -> np.ndarray:
        return (A_peak / (math.sqrt(2.0 * math.pi) * Delta)) * np.exp(-0.5 * ((np.log(k / k_p) / Delta) ** 2))

    # Split t-integral cleanly at the integrable resonant log singularity t_res = sqrt(3) - 1
    tres = math.sqrt(3.0) - 1.0
    un1, uw1 = np.polynomial.legendre.leggauss(60)
    y1 = 0.5 * (un1 + 1.0)
    t1 = tres * (1.0 - y1 * y1)
    wt1 = 2.0 * tres * y1 * (0.5 * uw1)
    un2, uw2 = np.polynomial.legendre.leggauss(80)
    y2 = 0.5 * (un2 + 1.0)
    sh = np.sinh(2.5 * y2)
    ch = np.cosh(2.5 * y2)
    t2 = tres + sh * sh
    wt2 = 2.0 * sh * ch * 2.5 * (0.5 * uw2)
    t_vals = np.concatenate([t1, t2])
    w_t = np.concatenate([wt1, wt2])

    s_vals, w_s = np.polynomial.legendre.leggauss(48)
    T, S = np.meshgrid(t_vals, s_vals, indexing="ij")
    WT, WS = np.meshgrid(w_t, w_s, indexing="ij")
    U = 0.5 * (T + S + 1.0)
    V = 0.5 * (T - S + 1.0)
    arg = (3.0 * (U * U + V * V - 3.0)) / (4.0 * U ** 3 * V ** 3)
    inside = np.abs(3.0 - (U + V) ** 2)
    denom = np.abs(3.0 - (U - V) ** 2)
    log_term = np.log(np.maximum(inside, 1e-30) / np.maximum(denom, 1e-30))
    heav = (U + V >= math.sqrt(3.0)).astype(float)
    I_rd2 = 0.5 * (arg ** 2) * (
        (-4.0 * U * V + (U * U + V * V - 3.0) * log_term) ** 2
        + (math.pi ** 2) * ((U * U + V * V - 3.0) ** 2) * heav
    )
    pref = ((T * (2.0 + T) * (S * S - 1.0)) / ((1.0 - S + T) * (1.0 + S + T))) ** 2

    def eval_sigw(k_eval: float) -> float:
        integrand = pref * I_rd2 * P_enh(k_eval * U) * P_enh(k_eval * V)
        return float((c_g * om_r_h2 / 12.0) * np.sum(WT * WS * integrand))

    om_mod_10 = eval_sigw(k_pta)
    om_mod_peak = float(max(eval_sigw(k_p * r) for r in (0.9, 1.0, 1.1, 1.15, 1.2, 1.25, 1.35)))
    P_peak_max = float(P_enh(np.array([k_p]))[0])
    sig_pk = math.sqrt((16.0 / 81.0) * P_peak_max)
    beta_pk = math.erfc(delta_c / (math.sqrt(2.0) * sig_pk))
    f_pbh_pk = 1.0e9 * (M_hor ** -0.5) * beta_pk

    # Mechanism 17A: Domain walls
    sigma_qcd_cbrt = 0.4756  # GeV (from Ch. 3 / P02 string tension)
    sigma_qcd = sigma_qcd_cbrt ** 3
    dw_cases = []
    for label, T_mev, g_star in (("100MeV", 100.0, 10.75), ("155MeV", 155.0, 17.25), ("275MeV", 275.0, 22.0)):
        f_pk = 11.0 * ((g_star / 10.0) ** (1.0 / 6.0)) * (T_mev / 100.0)
        c_rad = 1.67e-5 * ((100.0 / g_star) ** (1.0 / 3.0))
        alpha_dw = math.sqrt(om_ng_10_smbhb / (c_rad * (3.0 / (32.0 * math.pi)) * 0.70))
        T_gev = T_mev * 1e-3
        H_gev = math.sqrt((math.pi ** 2 / 90.0) * g_star) * (T_gev ** 2) / M_PL_RED_GEV
        sigma_dw = 3.0 * (M_PL_RED_GEV ** 2) * H_gev * alpha_dw / (2.0 * 1.20)
        M_h_dw = 0.05 * ((10.75 / g_star) ** 0.5) * ((1000.0 / T_mev) ** 2) * (15.0 / 5.0)  # approximate reference
        dw_cases.append({
            "case": label, "T_MeV": T_mev, "f_peak_nHz": f_pk,
            "alpha_DW": alpha_dw, "sigma_cbrt_GeV": sigma_dw ** (1.0 / 3.0),
            "shortfall_vs_QCD": sigma_dw / sigma_qcd,
        })

    # Mechanism 17B: 1st-order bubble sound waves at T* = 120 MeV
    pt_cases = []
    for a_pt, bh in ((0.3, 15.0), (0.5, 20.0), (1.0, 30.0)):
        kv = a_pt / (0.73 + 0.083 * math.sqrt(a_pt) + a_pt)
        f_sw = (19.0 / 0.95) * (bh / 10.0) * (120.0 / 100.0) * ((12.0 / 10.0) ** (1.0 / 6.0))
        om_sw = 2.65e-6 * (1.0 / bh) * ((kv * a_pt / (1.0 + a_pt)) ** 2) * ((100.0 / 12.0) ** (1.0 / 3.0)) * 0.95 * 0.15
        pt_cases.append({
            "alpha_PT": a_pt, "beta_over_H": bh, "f_sw_nHz": f_sw,
            "Omega_sw_h2": om_sw, "ratio_to_NG15": om_sw / om_ng_10_smbhb,
        })

    # Hayward fakeon-saturated core (ell_0 = l_P / sqrt(48))
    x_ext = math.sqrt(3.0)
    mu_ext = 3.0 * math.sqrt(3.0) / 4.0  # m / l_0
    r_ext = x_ext * L_ZERO
    M_rem_over_MP = mu_ext * (L_ZERO / L_P)  # exact 3/16 = 0.1875
    K_max = 24.0 / (L_ZERO ** 4)
    # Verify f(x_ext) = 0 and f'(x_ext) = 0
    f_ext = 1.0 - 2.0 * mu_ext * (x_ext ** 2) / (x_ext ** 3 + 2.0 * mu_ext)
    df_ext = 2.0 * mu_ext * x_ext * (x_ext ** 3 - 4.0 * mu_ext) / ((x_ext ** 3 + 2.0 * mu_ext) ** 2)
    # Peak Hawking temperature T_H / T_P
    def T_H_over_TP(mu: float) -> float:
        # largest root of x^3 - 2*mu*x^2 + 2*mu = 0
        roots = np.roots([1.0, -2.0 * mu, 0.0, 2.0 * mu])
        xp = float(np.max(roots[np.abs(roots.imag) < 1e-10].real))
        dfdx = 2.0 * mu * xp * (xp ** 3 - 4.0 * mu) / ((xp ** 3 + 2.0 * mu) ** 2)
        return (1.0 / (4.0 * math.pi)) * (L_P / L_ZERO) * dfdx

    res_t = optimize.minimize_scalar(lambda m: -T_H_over_TP(m), bounds=(mu_ext * 1.001, 5.0), method="bounded")
    T_H_max_TP = -float(res_t.fun)

    ok = (
        abs(M_rem_over_MP - 3.0 / 16.0) < 1e-15
        and abs(f_ext) < 1e-15
        and abs(df_ext) < 1e-15
        and abs(T_H_max_TP - 0.122508) < 1e-4
        and abs(dw_cases[1]["shortfall_vs_QCD"] / 4.885e16 - 1.0) < 0.02
        and abs(om_mod_10 / 1.3906e-9 - 1.0) < 0.01
    )
    return {
        "k_PTA_Mpc_inv": k_pta,
        "M_hor_Msun": M_hor,
        "P_zeta_unmod": P_unmod,
        "Omega_tens_10nHz": om_tens,
        "Omega_sigw_unmod_10nHz": om_sigw_unmod,
        "nu_unmod": nu_unmod,
        "log10_beta_unmod": log10_beta_unmod,
        "NG15_Omega_fyr": om_ng_fyr,
        "NG15_Omega_10nHz_SMBHB": om_ng_10_smbhb,
        "NG15_Omega_10nHz_ref": om_ng_10_ref,
        "tensor_shortfall": tens_short,
        "sigw_shortfall": sigw_short,
        "P_req_SI": P_req_si,
        "enh_over_As": enh_over_As,
        "ceil_ratio": ceil_ratio,
        "model_lognormal_Om10": om_mod_10,
        "model_lognormal_OmPeak": om_mod_peak,
        "model_lognormal_fPBH_approx": f_pbh_pk,
        "mech_17A": dw_cases,
        "mech_17B": pt_cases,
        "hayward_core": {
            "ell_0_m": L_ZERO,
            "r_ext_m": r_ext,
            "M_rem_over_MP": M_rem_over_MP,
            "M_rem_kg": M_rem_over_MP * M_P_KG,
            "M_rem_GeV": M_rem_over_MP * M_P_GEV,
            "K_max_m4": K_max,
            "f_ext_err": abs(f_ext),
            "df_ext_err": abs(df_ext),
            "T_H_max_over_TP": T_H_max_TP,
            "DEC_violation_r_over_Rstar": 2.0 ** (1.0 / 3.0),
        },
        "passed": ok,
    }


# ==============================================================================
# 3. Section 7.3: High-Precision 8-Species BBN Network & 7Li Audit (H5, H6)
# ==============================================================================
def _electron_thermo(t_mev: float) -> tuple[float, float]:
    z = M_E_MEV / t_mev
    if z > 40.0:
        return 0.0, 0.0
    xs = np.linspace(1e-5, 28.0, 600)
    dx = xs[1] - xs[0]
    e = np.sqrt(xs * xs + z * z)
    f = 1.0 / (np.exp(np.minimum(e, 700.0)) + 1.0)
    rho_t4 = (2.0 / (math.pi ** 2)) * float(np.sum(xs * xs * e * f) * dx)
    p_t4 = (2.0 / (3.0 * math.pi ** 2)) * float(np.sum(((xs ** 4) / e) * f) * dx)
    return rho_t4, rho_t4 + p_t4


def _neutrino_temp_ratio(t_mev: float) -> float:
    _, se_t3 = _electron_thermo(t_mev)
    s_g = 4.0 * (math.pi ** 2) / 45.0
    s_hi = s_g * (1.0 + 7.0 / 4.0)
    return ((s_g + se_t3) / s_hi) ** (1.0 / 3.0)


def _hubble_bbn(t_mev: float, g_ratio: float = 1.0, delta_neff: float = 0.0) -> float:
    rho_e_t4, _ = _electron_thermo(t_mev)
    tnu_t = _neutrino_temp_ratio(t_mev)
    rho_g_t4 = (math.pi ** 2) / 15.0
    rho_nu_t4 = (N_EFF_SM + delta_neff) * (7.0 / 8.0) * rho_g_t4 * (tnu_t ** 4)
    rho_tot = (rho_g_t4 + rho_e_t4 + rho_nu_t4) * (t_mev ** 4)
    h_mev = math.sqrt(g_ratio * (8.0 * math.pi / 3.0) * rho_tot) / M_PL_MEV
    return h_mev / HBAR_MEV_S


def _weak_rates(t_mev: float, f0_beta: float) -> tuple[float, float]:
    tnu = t_mev * _neutrino_temp_ratio(t_mev)
    q = Q_NP_MEV / M_E_MEV
    z_g = M_E_MEV / t_mev
    z_nu = M_E_MEV / tnu
    e_max = max(q + 2.0, 1.0 + 35.0 / z_g)
    eps = np.linspace(1.0 + 1e-7, e_max, 600)
    de = eps[1] - eps[0]
    p_e = np.sqrt(np.maximum(eps * eps - 1.0, 0.0))

    e_nu_a = eps - q
    f_nu_a = 1.0 / (np.exp(np.clip(z_nu * e_nu_a, -700.0, 700.0)) + 1.0)
    om_fe_a = 1.0 / (np.exp(np.clip(-z_g * eps, -700.0, 700.0)) + 1.0)
    e_nu_b = eps + q
    fe_b = 1.0 / (np.exp(np.clip(z_g * eps, -700.0, 700.0)) + 1.0)
    om_fnu_b = 1.0 / (np.exp(np.clip(-z_nu * e_nu_b, -700.0, 700.0)) + 1.0)
    int_n2p = float(np.sum(eps * p_e * ((e_nu_a ** 2) * f_nu_a * om_fe_a + (e_nu_b ** 2) * fe_b * om_fnu_b)) * de)

    fe_a = 1.0 / (np.exp(np.clip(z_g * eps, -700.0, 700.0)) + 1.0)
    om_fnu_a = 1.0 / (np.exp(np.clip(-z_nu * e_nu_a, -700.0, 700.0)) + 1.0)
    f_nu_b = 1.0 / (np.exp(np.clip(z_nu * e_nu_b, -700.0, 700.0)) + 1.0)
    om_fe_b = 1.0 / (np.exp(np.clip(-z_g * eps, -700.0, 700.0)) + 1.0)
    int_p2n = float(np.sum(eps * p_e * ((e_nu_a ** 2) * fe_a * om_fnu_a + (e_nu_b ** 2) * f_nu_b * om_fe_b)) * de)

    norm = 1.0 / (TAU_N_S * f0_beta)
    return norm * int_n2p, norm * int_p2n


def _bbn_rates(t9: float) -> dict[str, float]:
    t9 = max(t9, 1e-4)
    t9_13 = t9 ** (1.0 / 3.0)
    t9_23 = t9_13 * t9_13
    t9_12 = math.sqrt(t9)
    t9_32 = t9 * t9_12
    r_png = max(4.742e4 * (1.0 - 0.8504 * t9_12 + 0.4895 * t9 - 0.09623 * t9_32 + 8.471e-3 * (t9 ** 2) - 2.80e-4 * (t9 ** 2.5)), 1e2)
    rev_dgp = 4.71e9 * t9_32 * math.exp(-25.815 / t9)
    r_dpg = 1.06 * 2.65e3 * (t9 ** (-2.0 / 3.0)) * math.exp(-3.720 / t9_13) * (1.0 + 0.112 * t9_13 + 1.99 * t9_23 + 1.56 * t9 + 0.162 * (t9 ** (4.0 / 3.0)) + 0.324 * (t9 ** (5.0 / 3.0)))
    rev_he3gd = 1.63e10 * t9_32 * math.exp(-63.746 / t9)
    r_ddn = 3.95e8 * (t9 ** (-2.0 / 3.0)) * math.exp(-4.259 / t9_13) * (1.0 + 0.098 * t9_13 + 0.765 * t9_23 + 0.525 * t9 + 9.61e-3 * (t9 ** (4.0 / 3.0)) + 0.0167 * (t9 ** (5.0 / 3.0)))
    rev_he3nd = 1.73 * math.exp(-37.931 / t9)
    r_ddp = 4.17e8 * (t9 ** (-2.0 / 3.0)) * math.exp(-4.259 / t9_13) * (1.0 + 0.098 * t9_13 + 0.518 * t9_23 + 0.355 * t9 - 0.010 * (t9 ** (4.0 / 3.0)) - 0.018 * (t9 ** (5.0 / 3.0)))
    rev_tpd = 1.73 * math.exp(-46.798 / t9)
    r_he3np = max(7.21e8 * (1.0 - 0.508 * t9_12 + 0.228 * t9), 1e7)
    rev_tpn = 1.00 * math.exp(-8.867 / t9)
    r_tdn = (
        1.063e11 * (t9 ** (-2.0 / 3.0)) * math.exp(-4.559 / t9_13 - (t9 / 0.0754) ** 2) * (1.0 + 0.092 * t9_13 - 0.375 * t9_23 - 0.242 * t9 + 33.82 * (t9 ** (4.0 / 3.0)) + 55.42 * (t9 ** (5.0 / 3.0)))
        + 8.047e8 * (t9 ** (-2.0 / 3.0)) * math.exp(-0.4857 / t9)
    )
    rev_he4nt = 5.50 * math.exp(-204.116 / t9)
    r_he3dp = (
        5.021e10 * (t9 ** (-2.0 / 3.0)) * math.exp(-7.144 / t9_13 - (t9 / 0.270) ** 2) * (1.0 + 0.058 * t9_13 + 0.603 * t9_23 + 0.245 * t9 + 6.97 * (t9 ** (4.0 / 3.0)) + 7.19 * (t9 ** (5.0 / 3.0)))
        + 5.212e8 * (t9 ** (-0.5)) * math.exp(-1.762 / t9)
    )
    rev_he4phe3 = 5.50 * math.exp(-212.983 / t9)
    t9a = t9 / (1.0 + 0.0495 * t9)
    r_he3ag = 5.61e6 * (t9 ** (-2.0 / 3.0)) * math.exp(-12.826 / (t9a ** (1.0 / 3.0))) * ((t9a / t9) ** (5.0 / 6.0)) * (1.0 + 0.0325 * t9_13)
    rev_be7ga = 1.11e10 * t9_32 * math.exp(-18.412 / t9)
    r_tag = 3.032e5 * (t9 ** (-2.0 / 3.0)) * math.exp(-8.090 / t9_13) * (1.0 + 0.0516 * t9_13 + 0.0229 * t9_23 + 8.28e-3 * t9 - 3.28e-3 * (t9 ** (4.0 / 3.0)) - 3.01e-3 * (t9 ** (5.0 / 3.0)))
    rev_li7ga = 1.11e10 * t9_32 * math.exp(-28.629 / t9)
    r_be7np = max(2.675e9 * (1.0 - 0.560 * t9_12 + 0.179 * t9 - 0.0283 * t9_32 + 2.21e-3 * (t9 ** 2) - 6.85e-5 * (t9 ** 2.5)), 1e8)
    rev_li7pn = 1.00 * math.exp(-19.084 / t9)
    t9b = t9 / (1.0 + 0.759 * t9)
    r_li7pa = max(
        1.096e9 * (t9 ** (-2.0 / 3.0)) * math.exp(-8.472 / t9_13)
        - 4.830e8 * ((t9b ** (5.0 / 6.0)) / (t9 ** 1.5)) * math.exp(-8.472 / (t9b ** (1.0 / 3.0)))
        + 1.06e10 * (t9 ** (-1.5)) * math.exp(-30.442 / t9),
        1e-10,
    )
    rev_he4ali7 = 4.69 * math.exp(-201.30 / t9)
    return {
        "png": r_png, "rev_dgp": rev_dgp, "dpg": r_dpg, "rev_he3gd": rev_he3gd,
        "ddn": r_ddn, "rev_he3nd": rev_he3nd, "ddp": r_ddp, "rev_tpd": rev_tpd,
        "he3np": r_he3np, "rev_tpn": rev_tpn, "tdn": r_tdn, "rev_he4nt": rev_he4nt,
        "he3dp": r_he3dp, "rev_he4phe3": rev_he4phe3, "he3ag": r_he3ag, "rev_be7ga": rev_be7ga,
        "tag": r_tag, "rev_li7ga": rev_li7ga, "be7np": r_be7np, "rev_li7pn": rev_li7pn,
        "li7pa": r_li7pa, "rev_he4ali7": rev_he4ali7,
    }


def audit_sec73_bbn_lithium() -> dict:
    # Weak beta-decay phase-space norm
    q_beta = Q_NP_MEV / M_E_MEV
    f0_beta, _ = integrate.quad(lambda e: e * math.sqrt(max(e * e - 1.0, 0.0)) * ((q_beta - e) ** 2), 1.0, q_beta, epsrel=1e-12)

    # Precompute weak table on dense x-grid (g_ratio scales dt/dx = 1/sqrt(g_ratio) identically!)
    x_start, x_mid, x_end = -math.log(3.0), -math.log(0.30), -math.log(0.008)
    x_tab = np.linspace(x_start, x_end, 400)
    dt_dx_gr = np.empty_like(x_tab)
    lnp_tab = np.empty_like(x_tab)
    lpn_tab = np.empty_like(x_tab)
    for i, xv in enumerate(x_tab):
        tm = math.exp(-float(xv))
        h = _hubble_bbn(tm, g_ratio=1.0, delta_neff=0.0)
        eps = 1e-3 * tm
        _, sp = _electron_thermo(tm + eps)
        _, sm = _electron_thermo(tm - eps)
        s_g = 4.0 * (math.pi ** 2) / 45.0
        dlns = 3.0 + tm * (math.log(s_g + sp) - math.log(s_g + sm)) / (2.0 * eps)
        dT_dt = -3.0 * h * tm / dlns
        dt_dx_gr[i] = -tm / dT_dt
        lnp_tab[i], lpn_tab[i] = _weak_rates(tm, f0_beta)

    dt_dx_spl = interpolate.CubicSpline(x_tab, dt_dx_gr)
    lnp_spl = interpolate.CubicSpline(x_tab, lnp_tab)
    lpn_spl = interpolate.CubicSpline(x_tab, lpn_tab)

    def run_net(g_ratio: float, rtol_nuc: float = 1e-12, atol_nuc: float = 1e-18) -> dict:
        rho_b_mol = 3.3690e-6 * ETA_10_PLANCK
        scale_t = 1.0 / math.sqrt(g_ratio)
        xn0 = 1.0 / (1.0 + math.exp(Q_NP_MEV / 3.0))

        def rhs_weak(x: float, y: np.ndarray) -> np.ndarray:
            dt_dx = float(dt_dx_spl(x)) * scale_t
            fw = float(lpn_spl(x)) * y[1] - float(lnp_spl(x)) * y[0]
            return np.array([fw * dt_dx, -fw * dt_dx])

        sol1 = integrate.solve_ivp(rhs_weak, (x_start, x_mid), [xn0, 1.0 - xn0], method="Radau", rtol=1e-12, atol=1e-18)
        assert sol1.success
        yn_m, yp_m = float(sol1.y[0, -1]), float(sol1.y[1, -1])
        t9_m = 0.30 / (1e9 * K_B_MEV_K)
        rb_m = rho_b_mol * (t9_m ** 3)
        yd_m = (rb_m * yp_m * yn_m) / _bbn_rates(t9_m)["rev_dgp"]
        y0_s2 = np.array([yn_m - yd_m, yp_m - yd_m, yd_m, 0.0, 0.0, 0.0, 0.0, 0.0])

        def rhs_nuc(x: float, y: np.ndarray) -> np.ndarray:
            t_mev = math.exp(-x)
            t9 = t_mev / (1e9 * K_B_MEV_K)
            dt_dx = float(dt_dx_spl(x)) * scale_t
            yn, yp, yd, yt, y3, y4, y7l, y7b = y
            dy = np.zeros(8)
            fw = float(lpn_spl(x)) * yp - float(lnp_spl(x)) * yn
            dy[0] += fw; dy[1] -= fw
            rb = rho_b_mol * (t9 ** 3)
            r = _bbn_rates(t9)
            f1 = rb * r["png"] * yp * yn - r["png"] * r["rev_dgp"] * yd
            dy[0] -= f1; dy[1] -= f1; dy[2] += f1
            f2 = rb * r["dpg"] * yd * yp - r["dpg"] * r["rev_he3gd"] * y3
            dy[2] -= f2; dy[1] -= f2; dy[4] += f2
            f3 = 0.5 * rb * r["ddn"] * yd * yd - rb * r["ddn"] * r["rev_he3nd"] * y3 * yn
            dy[2] -= 2.0 * f3; dy[4] += f3; dy[0] += f3
            f4 = 0.5 * rb * r["ddp"] * yd * yd - rb * r["ddp"] * r["rev_tpd"] * yt * yp
            dy[2] -= 2.0 * f4; dy[3] += f4; dy[1] += f4
            f5 = rb * r["he3np"] * y3 * yn - rb * r["he3np"] * r["rev_tpn"] * yt * yp
            dy[4] -= f5; dy[0] -= f5; dy[3] += f5; dy[1] += f5
            f6 = rb * r["tdn"] * yt * yd - rb * r["tdn"] * r["rev_he4nt"] * y4 * yn
            dy[3] -= f6; dy[2] -= f6; dy[5] += f6; dy[0] += f6
            f7 = rb * r["he3dp"] * y3 * yd - rb * r["he3dp"] * r["rev_he4phe3"] * y4 * yp
            dy[4] -= f7; dy[2] -= f7; dy[5] += f7; dy[1] += f7
            f8 = rb * r["he3ag"] * y3 * y4 - r["he3ag"] * r["rev_be7ga"] * y7b
            dy[4] -= f8; dy[5] -= f8; dy[7] += f8
            f9 = rb * r["tag"] * yt * y4 - r["tag"] * r["rev_li7ga"] * y7l
            dy[3] -= f9; dy[5] -= f9; dy[6] += f9
            f10 = rb * r["be7np"] * y7b * yn - rb * r["be7np"] * r["rev_li7pn"] * y7l * yp
            dy[7] -= f10; dy[0] -= f10; dy[6] += f10; dy[1] += f10
            f11 = rb * r["li7pa"] * y7l * yp - 0.5 * rb * r["li7pa"] * r["rev_he4ali7"] * y4 * y4
            dy[6] -= f11; dy[1] -= f11; dy[5] += 2.0 * f11
            return dy * dt_dx

        sol2 = integrate.solve_ivp(rhs_nuc, (x_mid, x_end), y0_s2, method="Radau", rtol=rtol_nuc, atol=atol_nuc)
        assert sol2.success
        yn_f, yp_f, yd_f, yt_f, y3_f, y4_f, y7l_f, y7b_f = [float(max(v, 0.0)) for v in sol2.y[:, -1]]
        bar = yn_f + yp_f + 2.0 * yd_f + 3.0 * (yt_f + y3_f) + 4.0 * y4_f + 7.0 * (y7l_f + y7b_f)
        return {
            "g_ratio": g_ratio,
            "baryon_err": abs(bar - 1.0),
            "Yp": 4.0 * y4_f,
            "DH": yd_f / yp_f,
            "He3H": (y3_f + yt_f) / yp_f,
            "Li7_total": (y7l_f + y7b_f) / yp_f,
        }

    # Three background points (H5, H6)
    g_broad = (1.0 - 0.5 * 1.0e-10) / (1.0 + 1.5 * 1.0e-3)   # Ch. 6 canonical broad window: dG/G = -1.4978e-3
    g_lum = (1.0 - 0.5 * 1.0e-7) / (1.0 + 1.5 * (1.0e-7 / (1.0 - 2.0e-7)))  # Luminal curve (drag-excluded): dG/G = -2.00e-7

    net_gr = run_net(1.0)
    net_broad = run_net(g_broad)
    net_lum = run_net(g_lum)

    dG_broad = g_broad - 1.0
    dG_lum = g_lum - 1.0
    # Analytical N_eff-equivalent cross-check: Delta N_eff = (g*/1.75) * (Delta G / G), Delta Yp = 0.0135 * Delta N_eff
    g_star_fo = 10.75
    dYp_broad_num = net_broad["Yp"] - net_gr["Yp"]
    dYp_lum_num = net_lum["Yp"] - net_gr["Yp"]
    dDH_broad_num = net_broad["DH"] - net_gr["DH"]
    dDH_lum_num = net_lum["DH"] - net_gr["DH"]
    slope_dYp_dlnG = dYp_broad_num / dG_broad
    dYp_broad_neff = 0.0135 * (g_star_fo / 1.75) * dG_broad
    dYp_lum_neff = 0.0135 * (g_star_fo / 1.75) * dG_lum

    # Mode-2 decoupling at T = 1 MeV
    z_bbn = (1.0 / (K_B_MEV_K * T_CMB0_K)) * ((4.0 / 11.0) ** (1.0 / 3.0))
    om2_over_omr = (OMEGA_2_CANON / OMEGA_R_CANON) * ((1.0 + z_bbn) ** (-4.0 + 3.0 * W_AMP_MODE2))
    e_bbn = math.sqrt(OMEGA_R_CANON) * ((1.0 + z_bbn) ** 2)
    debye_bbn = 1.0 / (1.0 + (e_bbn / R_A_MODE2) ** 2)

    # PRIMAT authoritative scorecard & calibration offsets (H5, H6)
    primat = {
        "Yp": (0.24709, 0.00017),
        "DH": (2.459e-5, 0.036e-5),
        "He3H": (1.074e-5, 0.026e-5),
        "Li7H": (5.623e-10, 0.247e-10),
    }
    cal_offsets = {
        "Yp_diff": net_gr["Yp"] - primat["Yp"][0],
        "DH_rel_pct": 100.0 * (net_gr["DH"] - primat["DH"][0]) / primat["DH"][0],
        "He3H_rel_pct": 100.0 * (net_gr["He3H"] - primat["He3H"][0]) / primat["He3H"][0],
        "Li7H_rel_pct": 100.0 * (net_gr["Li7_total"] - primat["Li7H"][0]) / primat["Li7H"][0],
    }

    # Unified quadrature pulls (H6)
    spite_val, spite_err = 1.58e-10, 0.31e-10
    sig_li_quad = math.hypot(primat["Li7H"][1], spite_err)
    pull_yp = (primat["Yp"][0] - 0.2453) / math.hypot(primat["Yp"][1], 0.0034)
    pull_dh_cooke = (primat["DH"][0] - 2.527e-5) / math.hypot(primat["DH"][1], 0.030e-5)
    pull_dh_pdg = (primat["DH"][0] - 2.547e-5) / math.hypot(primat["DH"][1], 0.025e-5)
    pull_he3 = (primat["He3H"][0] - 1.1e-5) / math.hypot(primat["He3H"][1], 0.2e-5)
    pull_li_raw_quad = (primat["Li7H"][0] - spite_val) / sig_li_quad

    # Mechanism 18B: Tsallis Gamow boundary with EXACT normalized sqrt(x) f_q(x) & UNIFIED quadrature pulls (H6)
    def gamow_rate_ratio(q_ts: float, E_G_mev: float, T_mev: float) -> float:
        def fq(x: float, qv: float) -> float:
            if abs(qv - 1.0) < 1e-12:
                return math.exp(-x)
            base = 1.0 + (qv - 1.0) * x
            return 0.0 if base <= 0.0 else base ** (-1.0 / (qv - 1.0))

        xmax = (1.0 / (1.0 - q_ts) - 1e-12) if q_ts < 1.0 else 400.0
        # Normalized Tsallis distribution: <sigma v>_q / <sigma v>_MB with phase-space weight x^(1/2) (E dE / sqrt(E) ~ sqrt(E))
        zq, _ = integrate.quad(lambda x: math.sqrt(x) * fq(x, q_ts), 0.0, xmax, epsrel=1e-9, limit=200)
        z1, _ = integrate.quad(lambda x: math.sqrt(x) * math.exp(-x), 0.0, 400.0, epsrel=1e-9, limit=200)
        num, _ = integrate.quad(lambda x: math.exp(-math.sqrt(E_G_mev / (T_mev * x))) * fq(x, q_ts), 1e-6, xmax, epsrel=1e-9, limit=200)
        den, _ = integrate.quad(lambda x: math.exp(-math.sqrt(E_G_mev / (T_mev * x))) * math.exp(-x), 1e-6, 400.0, epsrel=1e-9, limit=200)
        return float((num / zq) / (den / z1))

    tsallis_scan = []
    # Scan across Hou et al. (2017, ApJ 834, 165, Eq. 2) convention q_Hou = 2 - q_ours:
    # q_Hou in [1.069, 1.082] (q_ours in [0.918, 0.931]) is Hou's actual high-energy cutoff band;
    # q_Hou = 1.030 (q_ours = 0.970) and q_Hou = 0.930 (q_ours = 1.070) preserve upstream reference points.
    for q_hou in (0.930, 1.000, 1.030, 1.069, 1.075, 1.082):
        q_val = round(2.0 - q_hou, 4)
        r_dp = gamow_rate_ratio(q_val, 0.658, 0.070)
        r_34 = gamow_rate_ratio(q_val, 16.90, 0.070)
        r_7p = gamow_rate_ratio(q_val, 7.72, 0.050)
        dh_q = primat["DH"][0] * (r_dp ** -0.32)
        li_q = primat["Li7H"][0] * (r_34 ** 0.96) * (r_dp ** 0.59) * (r_7p ** -0.13)
        pull_dh_q = (dh_q - 2.527e-5) / math.hypot(primat["DH"][1], 0.030e-5)
        pull_li_q_quad = (li_q - spite_val) / sig_li_quad
        tsallis_scan.append({
            "q_Hou": q_hou,
            "q": q_val,
            "r_dp": r_dp, "r_34": r_34, "r_7p": r_7p,
            "DH_pred": dh_q, "DH_pull_quad": pull_dh_q,
            "Li7_pred": li_q, "Li7_drop_pct": 100.0 * (1.0 - li_q / primat["Li7H"][0]),
            "Li7_pull_quad": pull_li_q_quad,
        })

    # Mechanism 18C: Korn et al. (2006, Nature 442, 657) published A(Li) = 2.54 +/- 0.10 (H6)
    A_li_primat = 12.0 + math.log10(primat["Li7H"][0])
    A_li_primat_err = primat["Li7H"][1] / (primat["Li7H"][0] * math.log(10.0))
    A_li_spite = 12.0 + math.log10(spite_val)
    A_li_korn = 2.54
    A_li_korn_err = 0.10
    li_korn_central = 10.0 ** (A_li_korn - 12.0)
    li_korn_hi = 10.0 ** (A_li_korn + A_li_korn_err - 12.0) - li_korn_central
    li_korn_lo = li_korn_central - 10.0 ** (A_li_korn - A_li_korn_err - 12.0)
    pull_korn_Ali = (A_li_primat - A_li_korn) / math.hypot(A_li_primat_err, A_li_korn_err)
    pull_korn_lin_hi = (primat["Li7H"][0] - li_korn_central) / math.hypot(primat["Li7H"][1], li_korn_hi)

    ok = (
        net_gr["baryon_err"] < 1e-12
        and dYp_broad_num < 0.0 and dYp_lum_num < 0.0  # true physical sign!
        and abs(dYp_broad_num / dYp_broad_neff - 1.0) < 0.25
        and abs(dYp_lum_num / dYp_lum_neff - 1.0) < 0.25
        and abs(pull_li_raw_quad - 10.20) < 0.05
        and abs(tsallis_scan[1]["Li7_pull_quad"] - pull_li_raw_quad) < 1e-10
    )
    return {
        "broad_window_canon": {
            "c2": 1e-3, "c14": 1e-10, "g_ratio": g_broad, "delta_G_over_G": dG_broad,
            "margin_below_10pct": 0.10 / abs(dG_broad),
            "Delta_Yp_network": dYp_broad_num, "Delta_Yp_Neff_scaling": dYp_broad_neff,
            "Delta_DH_network": dDH_broad_num,
        },
        "luminal_drag_excluded": {
            "c14": 1e-7, "g_ratio": g_lum, "delta_G_over_G": dG_lum,
            "margin_below_10pct": 0.10 / abs(dG_lum),
            "Delta_Yp_network": dYp_lum_num, "Delta_Yp_Neff_scaling": dYp_lum_neff,
            "Delta_DH_network": dDH_lum_num,
        },
        "dYp_dlnG_network": slope_dYp_dlnG,
        "dYp_dlnG_Neff_scaling": 0.0135 * (g_star_fo / 1.75),
        "Mode2_at_1MeV": {"z_BBN": z_bbn, "Omega2_over_Omegar": om2_over_omr, "Debye_supp": debye_bbn},
        "born_network_GR": net_gr,
        "PRIMAT_calibration_offsets": cal_offsets,
        "PRIMAT_pulls_quad": {
            "Yp": pull_yp, "DH_Cooke18": pull_dh_cooke, "DH_PDG24": pull_dh_pdg,
            "He3H": pull_he3, "Li7H_raw_Spite": pull_li_raw_quad,
        },
        "mech_18B_tsallis_quad": tsallis_scan,
        "mech_18C_Korn2006_published": {
            "A_Li_PRIMAT": A_li_primat, "A_Li_PRIMAT_err": A_li_primat_err,
            "A_Li_Spite": A_li_spite, "req_dex_Spite": A_li_primat - A_li_spite,
            "A_Li_Korn2006": A_li_korn, "A_Li_Korn2006_err": A_li_korn_err,
            "Li7H_Korn2006": li_korn_central, "Li7H_Korn2006_plus": li_korn_hi, "Li7H_Korn2006_minus": li_korn_lo,
            "pull_A_Li_sigma": pull_korn_Ali, "pull_linear_upper_sigma": pull_korn_lin_hi,
        },
        "passed": ok,
    }


# ==============================================================================
# 4. Section 7.4: Unimodular Decoupling & Full 13x13 DESI DR2 Audit (H7, H8)
# ==============================================================================
DESI_DR2_MEAN = [
    {"z": 0.295, "type": "DV_over_rs", "obs": 7.94167639},
    {"z": 0.510, "type": "DM_over_rs", "obs": 13.58758434},
    {"z": 0.510, "type": "DH_over_rs", "obs": 21.86294686},
    {"z": 0.706, "type": "DM_over_rs", "obs": 17.35069094},
    {"z": 0.706, "type": "DH_over_rs", "obs": 19.45534918},
    {"z": 0.934, "type": "DM_over_rs", "obs": 21.57563956},
    {"z": 0.934, "type": "DH_over_rs", "obs": 17.64149464},
    {"z": 1.321, "type": "DM_over_rs", "obs": 27.60085612},
    {"z": 1.321, "type": "DH_over_rs", "obs": 14.17602155},
    {"z": 1.484, "type": "DM_over_rs", "obs": 30.51190063},
    {"z": 1.484, "type": "DH_over_rs", "obs": 12.81699964},
    {"z": 2.330, "type": "DH_over_rs", "obs": 8.631545674846294},
    {"z": 2.330, "type": "DM_over_rs", "obs": 38.988973961958784},
]


def _desi_cov() -> np.ndarray:
    cov = np.zeros((13, 13), dtype=np.float64)
    cov[0, 0] = 5.78998687e-03
    blocks = [
        (1, 2.83473742e-02, -3.26062007e-02, 1.83928040e-01),
        (3, 3.23752442e-02, -2.37445646e-02, 1.11469198e-01),
        (5, 2.61732816e-02, -1.12938006e-02, 4.04183878e-02),
        (7, 1.05336516e-01, -2.90308418e-02, 5.04233092e-02),
        (9, 5.83020277e-01, -1.95215562e-01, 2.68336193e-01),
        (11, 1.02136194e-02, -2.31395216e-02, 2.82685779e-01),
    ]
    for i0, a, b, d in blocks:
        cov[i0, i0] = a; cov[i0, i0 + 1] = b; cov[i0 + 1, i0] = b; cov[i0 + 1, i0 + 1] = d
    return cov


SDSS_FS8_Z = [0.38, 0.51, 0.698, 1.48]
SDSS_FS8_OBS = np.array([0.4974, 0.4590, 0.4730038921505922, 0.462], dtype=np.float64)
SDSS_FS8_COV = np.array([
    [2.033550e-03, 8.118290e-04, 0.0, 0.0],
    [8.118290e-04, 1.422890e-03, 0.0, 0.0],
    [0.0, 0.0, 1.961623533477494e-03, 0.0],
    [0.0, 0.0, 0.0, 2.01957e-03],
], dtype=np.float64)

# Valcin et al. (2025, JCAP 10, 030, DOI 10.1088/1475-7516/2025/10/030):
# t_U = 13.57 +0.16/-0.14 (stat) +/- 0.23 (sys) Gyr
VALCIN25_AGE = 13.57
VALCIN25_ERR_PLUS = math.hypot(0.16, 0.23)   # 0.280 Gyr
VALCIN25_ERR_MINUS = math.hypot(0.14, 0.23)  # 0.269 Gyr


def audit_sec74_unimodular_desi() -> dict:
    # 1. Unimodular decoupling
    a0_sm = 28 - 90  # -62
    rho_uv = (HBAR * C) / (S_MIN ** 2)
    rho_vac_sm = (abs(a0_sm) * 0.5 / (64.0 * math.pi * math.pi)) * rho_uv
    rho_crit0 = 3.0 * (H0_CANON_SI ** 2) * (C ** 2) / (8.0 * math.pi * G_N)
    rho_de_obs = OMEGA_2_CANON * rho_crit0
    rho_2_mev = ((rho_de_obs * ((HBAR * C) ** 3)) ** 0.25) / EV_J * 1e3
    log10_bare = math.log10(rho_vac_sm / rho_de_obs)

    g = np.diag([-1.0, 1.0, 1.0, 1.0])
    t_vac = -rho_vac_sm * g
    t_tr = t_vac - 0.25 * g * float(np.sum(g * t_vac))
    decoupling_fac = float(np.max(np.abs(t_tr))) / rho_vac_sm

    # 2. Kramers-Kronig p = 2 check
    kk_errs = []
    for x in (0.2, 0.5, 1.0, 2.0, 5.0):
        exact_re = 1.0 / (1.0 + x * x)
        im_x = x / (1.0 + x * x)

        def integ(u: float) -> float:
            if abs(u - x) < 1e-8:
                return 1.0 / ((1.0 + x * x) ** 2)
            return ((u * u / (1.0 + u * u)) - (x * im_x)) / (u * u - x * x)

        v1, _ = integrate.quad(integ, 0.0, 2.0 * x, points=[x], epsabs=1e-13, epsrel=1e-13)
        v2, _ = integrate.quad(integ, 2.0 * x, math.inf, epsabs=1e-13, epsrel=1e-13)
        kk_errs.append(abs((2.0 / math.pi) * (v1 + v2) - exact_re))

    # 3. Cosmology engine with consistent sound horizon & fair H7/H8 model comparison
    desi_cov = _desi_cov()
    u_g = (math.pi ** 2 / 15.0) * ((KB * T_CMB0_K) ** 4) / ((HBAR ** 3) * (C ** 3))
    h100_si = 100.0e3 / MPC_M
    omgh2 = (u_g / (C ** 2)) / (3.0 * (h100_si ** 2) / (8.0 * math.pi * G_N))
    nu_unit = (7.0 / 8.0) * ((4.0 / 11.0) ** (4.0 / 3.0))
    omrh2_ml = omgh2 * (1.0 + nu_unit * (N_EFF_SM - 1.0))
    omnu_rel = omgh2 * nu_unit
    omnuh2 = SUM_M_NU_EV / 93.14
    rb0 = 3.0 * PLANCK18_OMBH2 / (4.0 * omgh2)

    def build_bg(h0: float, mode: str, param: float | None = None, omch2: float = PLANCK18_OMCH2):
        h = h0 / 100.0
        h2 = h * h
        ch0 = C_KM_S / h0
        h0_s = (h0 * 1e3) / MPC_M
        om_bc = (PLANCK18_OMBH2 + omch2) / h2
        om_nu0 = math.hypot(omnuh2, omnu_rel) / h2
        om_m0 = om_bc + om_nu0
        om_r0 = omrh2_ml / h2
        om_x0 = 1.0 - om_m0 - om_r0

        if mode == "lcdm":
            def o_de(z: float) -> float:
                return om_x0
            w0_val = -1.0
        elif mode == "wcdm":
            assert param is not None
            w0_val = float(param)
            def o_de(z: float) -> float:
                return om_x0 * ((1.0 + z) ** (3.0 * (1.0 + w0_val)))
        elif mode == "mode2":
            def rhs_m2(u: float, y: np.ndarray) -> list[float]:
                o2 = float(y[0])
                opz = math.exp(u)
                om_nu = math.hypot(omnuh2 * (opz ** 3), omnu_rel * (opz ** 4)) / h2
                e2 = om_r0 * (opz ** 4) + om_bc * (opz ** 3) + om_nu + o2
                x2 = e2 / (R_A_MODE2 ** 2)
                opw = W_AMP_MODE2 * x2 / (1.0 + x2)
                return [3.0 * opw * o2]
            sol = integrate.solve_ivp(rhs_m2, (0.0, math.log(1200.0)), [om_x0], method="DOP853", rtol=1e-11, atol=1e-13, dense_output=True)
            assert sol.success
            u_cap = math.log(1200.0)
            def o_de(z: float) -> float:
                return float(sol.sol(min(math.log(1.0 + z), u_cap))[0])
            x2_0 = 1.0 / (R_A_MODE2 ** 2)
            w0_val = -1.0 + W_AMP_MODE2 * x2_0 / (1.0 + x2_0)
        elif mode == "buchert":
            assert param is not None
            fv0 = float(param)
            norm0 = (fv0 ** 2) * (1.0 - fv0)
            def o_de(z: float) -> float:
                opz = 1.0 + z
                fv_z = fv0 / (fv0 + (1.0 - fv0) * (opz ** 1.5))
                return om_x0 * ((fv_z ** 2) * (1.0 - fv_z)) / norm0
            w0_val = -1.0 + 0.5 * (3.0 * fv0 - 2.0)
        else:
            raise ValueError(mode)

        def e_func(z: float) -> float:
            opz = 1.0 + z
            om_nu = math.hypot(omnuh2 * (opz ** 3), omnu_rel * (opz ** 4)) / h2
            return math.sqrt(max(om_r0 * (opz ** 4) + om_bc * (opz ** 3) + om_nu + o_de(z), 1e-30))

        return h, ch0, h0_s, om_m0, w0_val, e_func

    def sound_horizon(ch0: float, e_func, zl: float) -> float:
        val, _ = integrate.quad(
            lambda u: 0.0 if u < 1e-12 else 1.0 / ((u ** 2) * e_func(1.0 / u - 1.0) * math.sqrt(3.0 * (1.0 + rb0 * u))),
            0.0, 1.0 / (1.0 + zl), epsrel=1e-10, limit=300,
        )
        return ch0 * val

    def solve_growth_fs8(om_m0: float, e_func) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        lna_eval = np.linspace(math.log(1e-3), 0.0, 400)
        def rhs_g(lna: float, y: list[float]) -> list[float]:
            D, Dp = y
            a = math.exp(lna)
            z = 1.0 / a - 1.0
            en = e_func(z)
            eps = 1e-5
            dlne = (math.log(e_func(math.exp(-(lna + eps)) - 1.0)) - math.log(e_func(math.exp(-(lna - eps)) - 1.0))) / (2.0 * eps)
            om_a = om_m0 * (a ** -3) / (en * en)
            return [Dp, -(2.0 + dlne) * Dp + 1.5 * om_a * D]
        sol = integrate.solve_ivp(rhs_g, (math.log(1e-3), 0.0), [1e-3, 1e-3], t_eval=lna_eval, rtol=1e-9, atol=1e-11)
        assert sol.success
        return np.exp(-lna_eval) - 1.0, sol.y[0], sol.y[1] / sol.y[0]

    # Planck 2018 reference target
    _, ch0_p, _, omm_p, _, e_p = build_bg(PLANCK18_H0, "lcdm")
    r_star_ref = sound_horizon(ch0_p, e_p, PLANCK18_Z_STAR)
    r_drag_ref = sound_horizon(ch0_p, e_p, PLANCK18_Z_DRAG)
    dm_star_p = ch0_p * integrate.quad(lambda zp: 1.0 / e_p(zp), 0.0, PLANCK18_Z_STAR, epsrel=1e-10, limit=300)[0]
    th100_target = 100.0 * r_star_ref / dm_star_p
    _, D_p, _ = solve_growth_fs8(omm_p, e_p)
    D0_ref = float(D_p[-1])

    def eval_model(h0: float, mode: str, param: float | None = None, omch2: float = PLANCK18_OMCH2, k_params: int = 0) -> dict:
        h, ch0, h0_s, om_m0, w0_val, e_func = build_bg(h0, mode, param, omch2=omch2)
        rs_star = r_star_ref if abs(omch2 - PLANCK18_OMCH2) < 1e-12 else sound_horizon(ch0, e_func, PLANCK18_Z_STAR)
        rs_drag = r_drag_ref if abs(omch2 - PLANCK18_OMCH2) < 1e-12 else sound_horizon(ch0, e_func, PLANCK18_Z_DRAG)
        dm_star = ch0 * integrate.quad(lambda zp: 1.0 / e_func(zp), 0.0, PLANCK18_Z_STAR, epsrel=1e-10, limit=300)[0]
        th100 = 100.0 * rs_star / dm_star
        pull_th = (th100 - PLANCK18_100THETA) / PLANCK18_100THETA_SIG

        rv = []
        for pt in DESI_DR2_MEAN:
            zp = pt["z"]
            dm = ch0 * integrate.quad(lambda zpp: 1.0 / e_func(zpp), 0.0, zp, epsrel=1e-10)[0]
            dh = ch0 / e_func(zp)
            if pt["type"] == "DM_over_rs":
                pr = dm / rs_drag
            elif pt["type"] == "DH_over_rs":
                pr = dh / rs_drag
            else:
                pr = ((zp * dm * dm * dh) ** (1.0 / 3.0)) / rs_drag
            rv.append(pr - pt["obs"])
        rv_arr = np.array(rv, dtype=np.float64)
        chi2_desi = float(rv_arr @ np.linalg.solve(desi_cov, rv_arr))

        # Separate SDSS DR16 f*sigma8 (4 growth points only -- NO BAO double counting, H8!)
        zg, Dg, fg = solve_growth_fs8(om_m0, e_func)
        fs_preds = []
        for zp in SDSS_FS8_Z:
            Dz = float(np.interp(zp, zg[::-1], Dg[::-1]))
            fz = float(np.interp(zp, zg[::-1], fg[::-1]))
            fs_preds.append(fz * PLANCK18_SIGMA8_0 * (Dz / D0_ref))
        dv_fs = np.array(fs_preds) - SDSS_FS8_OBS
        chi2_fs4 = float(dv_fs @ np.linalg.solve(SDSS_FS8_COV, dv_fs))

        age_int, _ = integrate.quad(lambda u: 1.0 / (u * e_func(1.0 / u - 1.0)), 1e-9, 1.0, epsrel=1e-9)
        age_gyr = (age_int / h0_s) / GYR_S
        age_err = VALCIN25_ERR_PLUS if age_gyr >= VALCIN25_AGE else VALCIN25_ERR_MINUS
        pull_age = (age_gyr - VALCIN25_AGE) / age_err

        n_desi = 13
        aic = chi2_desi + 2.0 * k_params
        bic = chi2_desi + k_params * math.log(n_desi)
        return {
            "H0": h0, "Omega_m": om_m0, "omega_c": omch2, "param": param, "w0": w0_val,
            "r_drag_Mpc": rs_drag, "100theta_star": th100, "pull_100theta": pull_th,
            "chi2_DESI_13": chi2_desi, "k_free_DESI": k_params,
            "AIC_DESI": aic, "BIC_DESI": bic,
            "chi2_SDSS_fs8_4pts": chi2_fs4,
            "age_Gyr": age_gyr, "pull_Valcin25": pull_age,
        }

    def lock_h0(mode: str, param: float | None = None, omch2: float = PLANCK18_OMCH2) -> float:
        def resid(h0_try: float) -> float:
            _, ch0, _, _, _, e_func = build_bg(h0_try, mode, param, omch2=omch2)
            rs_s = r_star_ref if abs(omch2 - PLANCK18_OMCH2) < 1e-12 else sound_horizon(ch0, e_func, PLANCK18_Z_STAR)
            dm_s = ch0 * integrate.quad(lambda zp: 1.0 / e_func(zp), 0.0, PLANCK18_Z_STAR, epsrel=1e-10, limit=300)[0]
            return 100.0 * rs_s / dm_s - th100_target
        return float(optimize.brentq(resid, 56.0, 84.0, xtol=1e-5))

    # A. Fixed Planck 2018 LCDM (k = 0)
    lcdm_fixed = eval_model(PLANCK18_H0, "lcdm", k_params=0)

    def desi_chi2_only(h0: float, mode: str, param: float | None = None, omch2: float = PLANCK18_OMCH2) -> float:
        _, ch0, _, _, _, e_func = build_bg(h0, mode, param, omch2=omch2)
        rs_drag = r_drag_ref if abs(omch2 - PLANCK18_OMCH2) < 1e-12 else sound_horizon(ch0, e_func, PLANCK18_Z_DRAG)
        rv = []
        for pt in DESI_DR2_MEAN:
            zp = pt["z"]
            dm = ch0 * integrate.quad(lambda zpp: 1.0 / e_func(zpp), 0.0, zp, epsrel=1e-9)[0]
            dh = ch0 / e_func(zp)
            if pt["type"] == "DM_over_rs":
                pr = dm / rs_drag
            elif pt["type"] == "DH_over_rs":
                pr = dh / rs_drag
            else:
                pr = ((zp * dm * dm * dh) ** (1.0 / 3.0)) / rs_drag
            rv.append(pr - pt["obs"])
        rv_arr = np.array(rv, dtype=np.float64)
        return float(rv_arr @ np.linalg.solve(desi_cov, rv_arr))

    # B. Fair H7 comparison 1: theta*-locked 1-parameter LCDM (omega_c free, k = 1, self-consistent r_*, r_d)
    def chi2_lcdm_omc(omc: float) -> float:
        h0_l = lock_h0("lcdm", omch2=omc)
        return desi_chi2_only(h0_l, "lcdm", omch2=omc)

    res_lcdm1 = optimize.minimize_scalar(chi2_lcdm_omc, bounds=(0.105, 0.130), method="bounded", options={"xatol": 1e-5})
    omc_opt = float(res_lcdm1.x)
    lcdm_1p = eval_model(lock_h0("lcdm", omch2=omc_opt), "lcdm", omch2=omc_opt, k_params=1)

    # C. Fair H7 comparison 2: theta*-locked 1-parameter wCDM (constant w free, k = 1, same fixed omega_c, r_d)
    def chi2_wcdm(w_try: float) -> float:
        h0_l = lock_h0("wcdm", param=w_try)
        return desi_chi2_only(h0_l, "wcdm", param=w_try)

    res_w1 = optimize.minimize_scalar(chi2_wcdm, bounds=(-1.25, -0.75), method="bounded", options={"xatol": 1e-4})
    w_opt = float(res_w1.x)
    wcdm_1p = eval_model(lock_h0("wcdm", param=w_opt), "wcdm", param=w_opt, k_params=1)

    # D. Homogeneous Mode-2 (UPD intrinsic -- FAILS joint CMB + DESI)
    m2_fixed = eval_model(PLANCK18_H0, "mode2", k_params=0)
    m2_locked = eval_model(lock_h0("mode2"), "mode2", k_params=0)

    # E. External 1-parameter Buchert-Wiltshire-inspired FLRW w(z) ansatz (H7)
    bw_specs = [
        (0.620, "Pan2012_SDSS_DR7", True, 0),
        (0.695, "Wiltshire_canonical", True, 0),
        (0.737, "Seifert2025_SN_only", True, 0),
        (0.762, "Wiltshire2009_joint", True, 0),
        (0.785, "DESI_1param_fit_NOT_test", False, 1),
    ]
    bw_models = {}
    for fv0, tag, indep, kp in bw_specs:
        m = eval_model(lock_h0("buchert", param=fv0), "buchert", param=fv0, k_params=kp)
        m["independent_of_DESI"] = indep
        m["Delta_chi2_vs_fixed_LCDM"] = m["chi2_DESI_13"] - lcdm_fixed["chi2_DESI_13"]
        m["Delta_chi2_vs_1p_LCDM"] = m["chi2_DESI_13"] - lcdm_1p["chi2_DESI_13"]
        m["Delta_AIC_vs_1p_LCDM"] = m["AIC_DESI"] - lcdm_1p["AIC_DESI"]
        m["Delta_BIC_vs_1p_LCDM"] = m["BIC_DESI"] - lcdm_1p["BIC_DESI"]
        bw_models[tag] = m

    # Full 11-point scan for plotting & transparency
    bw_scan11 = []
    for fv0 in (0.600, 0.620, 0.627, 0.650, 0.695, 0.720, 0.737, 0.750, 0.762, 0.785, 0.800):
        m = eval_model(lock_h0("buchert", param=fv0), "buchert", param=fv0, k_params=1)
        bw_scan11.append({"f_v0": fv0, "H0": m["H0"], "Omega_m": m["Omega_m"], "chi2_DESI_13": m["chi2_DESI_13"], "chi2_SDSS_fs8_4pts": m["chi2_SDSS_fs8_4pts"]})

    ok = (
        decoupling_fac == 0.0
        and max(kk_errs) < 1e-14
        and abs(m2_fixed["pull_100theta"] - 14.32) < 0.05
        and abs(m2_locked["chi2_DESI_13"] - 52.94) < 0.05
        and abs(lcdm_fixed["chi2_DESI_13"] - 29.81) < 0.05
        and abs(bw_models["DESI_1param_fit_NOT_test"]["chi2_DESI_13"] - 9.97) < 0.05
    )
    return {
        "unimodular": {
            "A0_SM": a0_sm, "rho_vac_SM_Jm3": rho_vac_sm, "rho_de_obs_Jm3": rho_de_obs,
            "rho_2_meV": rho_2_mev, "log10_bare_over_obs": log10_bare, "decoupling_factor": decoupling_fac,
        },
        "kramers_kronig_max_err": float(max(kk_errs)),
        "LCDM_fixed_Planck18": lcdm_fixed,
        "LCDM_1param_theta_locked": lcdm_1p,
        "wCDM_1param_theta_locked": wcdm_1p,
        "Mode2_fixed_H0": m2_fixed,
        "Mode2_theta_locked": m2_locked,
        "external_BW_models": bw_models,
        "external_BW_scan11": bw_scan11,
        "passed": ok,
    }


def main() -> None:
    m_audit = audit_master_macros()
    s71 = audit_sec71_inflation()
    s72 = audit_sec72_pbh_nanograv(s71)
    s73 = audit_sec73_bbn_lithium()
    s74 = audit_sec74_unimodular_desi()
    all_ok = all(x["passed"] for x in (m_audit, s71, s72, s73, s74))

    out = {
        "stage": "Chapter 7 (Part III, Chapter 7: Early Universe & Unimodular Dark Energy)",
        "all_checks_passed": all_ok,
        "macros_audit": m_audit,
        "sec71_inflation": s71,
        "sec72_pbh_nanograv": s72,
        "sec73_bbn_lithium": s73,
        "sec74_unimodular_desi": s74,
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(out, indent=2), encoding="utf-8")

    print(f"Chapter 7 Macros : {m_audit['total']}/236 passed={m_audit['passed']} ({m_audit['counts']})")
    r55, r60 = s71["rows"]["N55"], s71["rows"]["N60"]
    print(f"Sec 7.1 Inflat : N55 ns={r55['ns_ODE']:.5f} (LO {r55['ns_LO_1m2overN']:.5f}), r={r55['r_ODE']:.5f} (LO {r55['r_LO_12overN2']:.5f}) | "
          f"N60 ns={r60['ns_ODE']:.5f} (LO {r60['ns_LO_1m2overN']:.5f}), r={r60['r_ODE']:.5f} (LO {r60['r_LO_12overN2']:.5f}) | "
          f"gap=10^{s71['log10_gap']:.2f} | passed={s71['passed']}")
    print(f"Sec 7.2 PBH/GW : M_rem={s72['hayward_core']['M_rem_over_MP']:.6f} M_P, Tmax={s72['hayward_core']['T_H_max_over_TP']:.4f} T_P, "
          f"SIGW_mod={s72['model_lognormal_Om10']:.2e}, 17A_short={s72['mech_17A'][1]['shortfall_vs_QCD']:.2e}x | passed={s72['passed']}")
    bw_b, lum_b = s73["broad_window_canon"], s73["luminal_drag_excluded"]
    print(f"Sec 7.3 BBN/Li : Broad dG/G={bw_b['delta_G_over_G']:.3e} -> dYp={bw_b['Delta_Yp_network']:.3e} (Neff {bw_b['Delta_Yp_Neff_scaling']:.3e}) | "
          f"Lum dG/G={lum_b['delta_G_over_G']:.3e} -> dYp={lum_b['Delta_Yp_network']:.3e} (Neff {lum_b['Delta_Yp_Neff_scaling']:.3e}) | "
          f"Korn06 A(Li)=2.54 pull={s73['mech_18C_Korn2006_published']['pull_A_Li_sigma']:+.2f}s | passed={s73['passed']}")
    print(f"Sec 7.4 Unim/DE: KK_err={s74['kramers_kronig_max_err']:.2e} | DESI chi2: LCDM_fix={s74['LCDM_fixed_Planck18']['chi2_DESI_13']:.2f} "
          f"(BIC {s74['LCDM_fixed_Planck18']['BIC_DESI']:.2f}), LCDM_1p(omc={s74['LCDM_1param_theta_locked']['omega_c']:.4f}, Om={s74['LCDM_1param_theta_locked']['Omega_m']:.4f})="
          f"{s74['LCDM_1param_theta_locked']['chi2_DESI_13']:.2f} (BIC {s74['LCDM_1param_theta_locked']['BIC_DESI']:.2f}), "
          f"wCDM_1p(w={s74['wCDM_1param_theta_locked']['w0']:.3f})={s74['wCDM_1param_theta_locked']['chi2_DESI_13']:.2f} "
          f"(BIC {s74['wCDM_1param_theta_locked']['BIC_DESI']:.2f}), Mode2_lock={s74['Mode2_theta_locked']['chi2_DESI_13']:.2f}, "
          f"BW_opt={s74['external_BW_models']['DESI_1param_fit_NOT_test']['chi2_DESI_13']:.2f} (BIC {s74['external_BW_models']['DESI_1param_fit_NOT_test']['BIC_DESI']:.2f}) | passed={s74['passed']}")
    print(f"ALL_CHECKS_PASSED: {all_ok}")
    assert all_ok, "One or more Chapter 7 verification checks failed!"


if __name__ == "__main__":
    main()
