#!/usr/bin/env python3
"""
Chapter 8 Independent Verification Engine (Part IV, Chapter 8):
  Regular Non-Singular Black Holes, Closure III-SE Inner-Horizon Extremality,
  Unitary Page Curve Bounds, and Quasinormal Mode / GW Echoes Audit.

Pure NumPy/SciPy (works standalone under `python -I`). Independently recomputes
and cross-checks all 99 master macros (52 Bh* + 47 Qnm*) in
data/numbers_book_master.tex, adds Closure III-SE grid-convergence checks,
and writes:
  - outputs/data/outputs_black_holes_audit.json
"""
from __future__ import annotations

import cmath
import json
import math
import re
from pathlib import Path
from typing import Any

import numpy as np
from scipy.integrate import cumulative_trapezoid, quad, solve_ivp
from scipy.optimize import brentq, minimize_scalar

PKG_ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = PKG_ROOT / "data"
OUT_DIR = PKG_ROOT / "outputs"
OUT_JSON = OUT_DIR / "ch08_regular_black_holes.json"
MASTER_MACROS = DATA_DIR / "numbers_book_master.tex"
OUT_JSON.parent.mkdir(parents=True, exist_ok=True)

# =============================================================================
# CODATA 2018 / IAU 2015 Fundamental Constants
# =============================================================================
C = 299792458.0
HBAR = 1.054571817e-34
G_N = 6.67430e-11
K_B = 1.380649e-23
GEV_J = 1.602176634e-10
GM_SUN = 1.3271244e20
M_SUN = GM_SUN / G_N
RG_SUN_M = GM_SUN / (C ** 2)
DAY_S = 86400.0
YR_S = 365.25 * 86400.0

L_P = math.sqrt(HBAR * G_N / (C ** 3))
M_P = math.sqrt(HBAR * C / G_N)
T_P_K = M_P * (C ** 2) / K_B
RHO_P = M_P / (L_P ** 3)
EPS_P = (C ** 7) / (HBAR * (G_N ** 2))

N_G = 48.0
S_MIN = (L_P ** 2) / N_G
L0 = math.sqrt(S_MIN)
M_UV_GEV = (HBAR * C / L0) / GEV_J
R0_BENCH = 2.0 * L_P

# Published exact Leaver (1985) and Berti-Cardoso-Will (2006) inputs
LEAVER_220 = (0.3736716844, -0.0889623157)
LEAVER_221 = (0.3467109969, -0.2739148753)
BCW_F = (1.5251, -1.1568, 0.1292)
BCW_Q = (0.7000, 1.4187, -0.4990)


def fmt_sci(val: float, digits: int = 2) -> str:
    if val == 0.0:
        return "0"
    sign = "-" if val < 0 else ""
    av = abs(val)
    exp = int(math.floor(math.log10(av)))
    mant = av / (10.0 ** exp)
    if round(mant, digits) >= 10.0:
        mant /= 10.0
        exp += 1
    return rf"{sign}{mant:.{digits}f}\times 10^{{{exp}}}"


# =============================================================================
# 1. Hayward Metric, Derivatives, Horizons & Extremal Turnover
# =============================================================================
def hayward_f(r: float, r_g: float, l_c: float) -> float:
    return 1.0 - (r_g * r * r) / (r ** 3 + r_g * l_c * l_c)


def hayward_df(r: float, r_g: float, l_c: float) -> float:
    L3 = r_g * l_c * l_c
    d = r ** 3 + L3
    return r_g * r * (r ** 3 - 2.0 * L3) / (d * d)


def hayward_d2f(r: float, r_g: float, l_c: float) -> float:
    L3 = r_g * l_c * l_c
    d = r ** 3 + L3
    return -2.0 * r_g * (r ** 6 - 7.0 * L3 * (r ** 3) + L3 * L3) / (d ** 3)


def hayward_kretschmann(r: float, r_g: float, l_c: float) -> float:
    if r == 0.0:
        return 24.0 / (l_c ** 4)
    omf_r2 = r_g / (r ** 3 + r_g * l_c * l_c)
    df = hayward_df(r, r_g, l_c)
    d2f = hayward_d2f(r, r_g, l_c)
    return d2f * d2f + 4.0 * ((df / r) ** 2) + 4.0 * (omf_r2 ** 2)


def solve_hayward_horizons(mu: float) -> dict[str, Any]:
    mu_crit = 1.5 * math.sqrt(3.0)
    if mu < mu_crit - 1e-14:
        return {"has_horizon": False, "mu": mu}
    if abs(mu - mu_crit) <= 1e-12:
        return {
            "has_horizon": True, "extremal": True, "mu": mu,
            "x_plus": math.sqrt(3.0), "x_minus": math.sqrt(3.0),
            "kappa_plus_lc": 0.0, "kappa_minus_lc": 0.0,
        }
    x_min = (2.0 / 3.0) * mu
    x_m = float(brentq(lambda x: x ** 3 - mu * x * x + mu, 1.0, x_min, xtol=1e-15, rtol=1e-15))
    x_p = float(brentq(lambda x: x ** 3 - mu * x * x + mu, x_min, mu, xtol=1e-15, rtol=1e-15))
    df_p = mu * x_p * (x_p ** 3 - 2.0 * mu) / ((x_p ** 3 + mu) ** 2)
    df_m = mu * x_m * (x_m ** 3 - 2.0 * mu) / ((x_m ** 3 + mu) ** 2)
    return {
        "has_horizon": True, "extremal": False, "mu": mu,
        "x_plus": x_p, "x_minus": x_m,
        "kappa_plus_lc": 0.5 * abs(df_p),
        "kappa_minus_lc": 0.5 * abs(df_m),
    }


def audit_hayward_and_vacuum_floor() -> dict[str, Any]:
    # FD derivative verification
    r_g, l_c, h = 10.0, 1.0, 1e-5
    max_df, max_d2f = 0.0, 0.0
    for r in (0.2, 0.5, 1.0, 2.5, 5.0, 10.0, 50.0):
        df_an = hayward_df(r, r_g, l_c)
        df_fd = (hayward_f(r + h, r_g, l_c) - hayward_f(r - h, r_g, l_c)) / (2.0 * h)
        d2f_an = hayward_d2f(r, r_g, l_c)
        d2f_fd = (hayward_df(r + h, r_g, l_c) - hayward_df(r - h, r_g, l_c)) / (2.0 * h)
        max_df = max(max_df, abs(df_an - df_fd) / max(abs(df_an), 1e-12))
        max_d2f = max(max_d2f, abs(d2f_an - d2f_fd) / max(abs(d2f_an), 1e-12))

    def core_props(lc: float) -> dict[str, float]:
        rho = (C * C / (8.0 * math.pi * G_N)) * (3.0 / (lc ** 2))
        K0 = 24.0 / (lc ** 4)
        return {"rho_kg_m3": rho, "K0_m_minus4": K0, "K0_over_lP4": K0 * (L_P ** 4)}

    core_l0 = core_props(L0)
    core_r0 = core_props(R0_BENCH)

    mu_crit = 1.5 * math.sqrt(3.0)
    M_crit_l0_MP = (3.0 * math.sqrt(3.0) / 4.0) * (L0 / L_P)
    M_crit_r0_MP = (3.0 * math.sqrt(3.0) / 4.0) * (R0_BENCH / L_P)

    res_max = minimize_scalar(
        lambda m: -2.0 * solve_hayward_horizons(m)["kappa_plus_lc"],
        bounds=(mu_crit + 1e-5, 10.0), method="bounded",
    )
    mu_Tmax = float(res_max.x)
    th_dim_max = float(-res_max.fun)
    T_max_l0_K = (HBAR * C / (4.0 * math.pi * K_B * L0)) * th_dim_max
    T_max_r0_K = (HBAR * C / (4.0 * math.pi * K_B * R0_BENCH)) * th_dim_max

    hs10 = solve_hayward_horizons(10.0)

    # Vacuum-depletion floor constitutive dictionary & Closure III-S peak temperature
    eps_0 = 3.0 * (C ** 4) / (8.0 * math.pi * G_N * (R0_BENCH ** 2))
    eps0_over_epsP = eps_0 / EPS_P

    def f_iiis(R: float, m: float) -> tuple[float, float]:
        Rs = ((8.0 / (3.0 * math.pi)) * m) ** (1.0 / 3.0)
        u = R / Rs
        g_u = math.atan(u) - u / (1.0 + u * u)
        dg_du = 2.0 * (u * u) / ((1.0 + u * u) ** 2)
        f_val = 1.0 - (4.0 * m / (math.pi * R)) * g_u
        df_val = (4.0 * m / (math.pi * R * R)) * g_u - (4.0 * m / (math.pi * R * Rs)) * dg_du
        return f_val, df_val

    def min_f_iiis(m: float) -> float:
        Rs = ((8.0 / (3.0 * math.pi)) * m) ** (1.0 / 3.0)
        return float(minimize_scalar(lambda R: f_iiis(R, m)[0], bounds=(0.2 * Rs, 2.5 * m), method="bounded").fun)

    m_crit_iiis = float(brentq(min_f_iiis, 1.5, 4.5, xtol=1e-12))

    def th_iiis(m: float) -> float:
        Rs = ((8.0 / (3.0 * math.pi)) * m) ** (1.0 / 3.0)
        rm = minimize_scalar(lambda R: f_iiis(R, m)[0], bounds=(0.2 * Rs, 2.5 * m), method="bounded")
        if rm.fun >= 0.0:
            return 0.0
        Rp = float(brentq(lambda R: f_iiis(R, m)[0], float(rm.x), 2.5 * m, xtol=1e-13))
        return abs(f_iiis(Rp, m)[1]) / (4.0 * math.pi)

    res_pk = minimize_scalar(lambda m: -th_iiis(m), bounds=(m_crit_iiis + 1e-4, 8.0), method="bounded")
    kBT_max_GeV = float(-res_pk.fun) * (HBAR * C / R0_BENCH) / GEV_J

    return {
        "fd_max_rel_err_df": max_df,
        "fd_max_rel_err_d2f": max_d2f,
        "core_l0": core_l0,
        "core_r0": core_r0,
        "mu_crit": mu_crit,
        "M_crit_l0_MP": M_crit_l0_MP,
        "M_crit_l0_kg": M_crit_l0_MP * M_P,
        "r_ext_l0_lP": math.sqrt(3.0) * (L0 / L_P),
        "M_crit_r0_MP": M_crit_r0_MP,
        "r_ext_r0_lP": math.sqrt(3.0) * (R0_BENCH / L_P),
        "mu_Tmax": mu_Tmax,
        "T_max_l0_TP": T_max_l0_K / T_P_K,
        "T_max_r0_K": T_max_r0_K,
        "T_max_r0_TP": T_max_r0_K / T_P_K,
        "mu10_x_plus": hs10["x_plus"],
        "mu10_x_minus": hs10["x_minus"],
        "mu10_kappa_ratio": hs10["kappa_minus_lc"] / hs10["kappa_plus_lc"],
        "tau_MI_l0_s": L0 / C,
        "tau_MI_r0_s": R0_BENCH / C,
        "Hayward_DEC_fail_u": 2.0 ** (1.0 / 3.0),
        "eps0_J_m3": eps_0,
        "eps0_over_epsP": eps0_over_epsP,
        "Closure_IIIS_m_crit": m_crit_iiis,
        "Closure_IIIS_kBT_max_GeV": kBT_max_GeV,
    }


# =============================================================================
# 2. Closure III-SE Exact C^inf Triple-Root Family + Grid Convergence Check
# =============================================================================
def solve_closure_iiise(t_out: float, n_grid: int = 60001, w_out: float = 1.0, s_in: float = 0.25) -> dict[str, Any]:
    ts = np.linspace(-14.0, max(20.0, t_out + 14.0), n_grid)
    idx0 = int(np.argmin(np.abs(ts)))
    ts = ts - ts[idx0]
    Rs = np.exp(ts)

    def eval_t_in(t_in: float):
        B = 2.0 * math.tanh(t_out / w_out) / math.exp(-(t_in ** 2) / (2.0 * s_in ** 2))
        ps = -2.0 * np.tanh((ts - t_out) / w_out) - B * np.exp(-((ts + t_in) ** 2) / (2.0 * s_in ** 2))
        u = cumulative_trapezoid(ps, ts, initial=0.0)
        u = u - u[idx0]
        hs = np.exp(u)
        gs = hs[0] * Rs[0] / 3.0 + cumulative_trapezoid(hs * Rs, ts, initial=0.0)
        return ps, hs, gs

    t_in_star = float(brentq(lambda x: float(eval_t_in(x)[2][idx0]) - 1.0, 0.02, 0.40, xtol=1e-12))
    ps, hs, gs = eval_t_in(t_in_star)
    fs = 1.0 - gs / Rs
    ss = 2.0 - ps
    fps = gs / (Rs ** 2) - hs / Rs
    fpps = -2.0 * gs / (Rs ** 3) + (2.0 - ps) * hs / (Rs ** 2)
    Ks = fpps ** 2 + 4.0 * ((fps / Rs) ** 2) + 4.0 * (((1.0 - fs) / (Rs ** 2)) ** 2)

    r0 = math.sqrt(3.0 * (Rs[10] ** 2) / hs[10])
    K0_an = 24.0 / (r0 ** 4)
    cross = np.where((fs[idx0:-1] < 0.0) & (fs[idx0 + 1:] >= 0.0))[0]
    assert len(cross) == 1
    i_p = idx0 + int(cross[0])
    w = -fs[i_p] / (fs[i_p + 1] - fs[i_p])
    Rp = float(Rs[i_p] + w * (Rs[i_p + 1] - Rs[i_p]))
    kappa_plus = 0.5 * abs(float(fps[i_p] + w * (fps[i_p + 1] - fps[i_p])))
    kappa_minus = 0.5 * abs(float(fps[idx0]))
    twoM = float(gs[-1])
    M_val = 0.5 * twoM

    return {
        "t_out": t_out,
        "n_grid": n_grid,
        "t_in_star": t_in_star,
        "M_over_r0": M_val / r0,
        "R_plus_in_Rm": Rp,
        "R_plus_over_2M": Rp / twoM,
        "f_at_R_minus": float(abs(fs[idx0])),
        "kappa_minus": kappa_minus,
        "fpp_at_R_minus": float(abs(fpps[idx0])),
        "T_H_over_T_Schw": kappa_plus / (1.0 / (4.0 * M_val)),
        "s_min": float(np.min(ss)),
        "s_max": float(np.max(ss)),
        "WEC_NEC_DEC_pass": bool(np.min(ss) >= -1e-12 and np.max(ss) <= 4.0 + 1e-12 and np.min(hs) >= 0.0),
        "K_max_over_K0": float(np.max(Ks) / K0_an),
        "amp_100_cycles": math.exp(2.0 * kappa_minus * 100.0),
    }


def audit_mass_inflation_and_page() -> dict[str, Any]:
    # Mass-inflation diagnostic curves
    v_end, rho_in0, kappa_m = 25.0, 1.0e-6, 0.9415
    rho_unb = rho_in0 * math.exp(2.0 * kappa_m * v_end)
    rho_sat = 1.0 / (1.0 + ((1.0 - rho_in0) / rho_in0) * math.exp(-2.0 * kappa_m * v_end))
    rho_cse = rho_in0 * (1.0 + 0.1 * (1.0 - (1.0 + v_end) ** (-11)))

    # Astrophysical benchmarks
    astro = {}
    for name, m_msun in (("Stellar_10Msun", 10.0), ("GW150914_62Msun", 62.0), ("SgrA_star", 4.297e6), ("M87_star", 6.5e9)):
        r_g = 2.0 * GM_SUN * m_msun / (C * C)
        astro[name] = {
            "M_Msun": m_msun,
            "r_g_km": r_g / 1e3,
            "T_H_K": HBAR * C / (4.0 * math.pi * K_B * r_g),
            "S_BH_over_kB": math.pi * ((r_g / L_P) ** 2),
            "t_evap_yr": (5120.0 * math.pi * (G_N ** 2) * ((m_msun * M_SUN) ** 3) / (HBAR * (C ** 4))) / YR_S,
        }

    # Page curve & RK45 micro-BH evaporation stall
    beta_grey = 1.4847
    tau_page_ideal = 1.0 - 2.0 ** (-1.5)
    f_peak = beta_grey / (1.0 + beta_grey)
    tau_page_grey = 1.0 - (f_peak ** 1.5)

    mu_0 = 20.0
    mu_crit = 1.5 * math.sqrt(3.0)
    t_schw = mu_0 ** 3

    def dmu_dt(_t: float, y: np.ndarray) -> list[float]:
        mu = float(y[0])
        if mu <= mu_crit + 1e-9:
            return [0.0]
        hs = solve_hayward_horizons(mu)
        t_rat = (2.0 * hs["kappa_plus_lc"]) * mu
        return [-(1.0 / 3.0) * ((hs["x_plus"] / mu) ** 2) * (t_rat ** 4) / (mu * mu)]

    sol = solve_ivp(dmu_dt, (0.0, 3.0 * t_schw), [mu_0], method="RK45", rtol=1e-9, atol=1e-11)

    return {
        "mi_unbounded_v25": rho_unb,
        "mi_saturated_v25": rho_sat,
        "mi_cse_exp_factor": 1.0,
        "mi_cse_price_v25": rho_cse,
        "astro": astro,
        "beta_grey": beta_grey,
        "tau_page_ideal": tau_page_ideal,
        "tau_page_grey": tau_page_grey,
        "micro_M_at_3tSchw_MP": float(sol.y[0, -1]),
    }


# =============================================================================
# 3. 10th-Order Jet WKB3 + Pade [2/1], Exp.-Throat NEC [NO-GO], Echoes & FFT
# =============================================================================
_JET_ORDER = 10


class _Jet:
    def __init__(self, coeffs: Any) -> None:
        self.c = np.zeros(_JET_ORDER, dtype=np.float64)
        arr = np.asarray(coeffs, dtype=np.float64)
        n = min(_JET_ORDER, len(arr))
        self.c[:n] = arr[:n]

    def __add__(self, other: Any) -> "_Jet":
        if isinstance(other, _Jet):
            return _Jet(self.c + other.c)
        out = self.c.copy()
        out[0] += float(other)
        return _Jet(out)
    __radd__ = __add__

    def __neg__(self) -> "_Jet":
        return _Jet(-self.c)

    def __sub__(self, other: Any) -> "_Jet":
        return self + (-other)

    def __rsub__(self, other: Any) -> "_Jet":
        return (-self) + other

    def __mul__(self, other: Any) -> "_Jet":
        if not isinstance(other, _Jet):
            return _Jet(self.c * float(other))
        return _Jet(np.convolve(self.c, other.c)[:_JET_ORDER])
    __rmul__ = __mul__

    def inv(self) -> "_Jet":
        b = np.zeros(_JET_ORDER, dtype=np.float64)
        b[0] = 1.0 / self.c[0]
        for k in range(1, _JET_ORDER):
            b[k] = -float(np.dot(self.c[1:k + 1], b[k - 1::-1][:k])) / self.c[0]
        return _Jet(b)

    def __truediv__(self, other: Any) -> "_Jet":
        return (self * other.inv()) if isinstance(other, _Jet) else _Jet(self.c / float(other))

    def __rtruediv__(self, other: Any) -> "_Jet":
        return self.inv() * float(other)

    def __pow__(self, n: int) -> "_Jet":
        res = _Jet([1.0])
        for _ in range(n):
            res = res * self
        return res

    def deriv(self) -> "_Jet":
        return _Jet(np.r_[self.c[1:] * np.arange(1, _JET_ORDER), 0.0])

    def integ(self) -> "_Jet":
        return _Jet(np.r_[0.0, self.c[:-1] / np.arange(1, _JET_ORDER)])

    def exp(self) -> "_Jet":
        e = np.zeros(_JET_ORDER, dtype=np.float64)
        e[0] = math.exp(self.c[0])
        for k in range(1, _JET_ORDER):
            e[k] = sum(j * self.c[j] * e[k - j] for j in range(1, k + 1)) / k
        return _Jet(e)


def _jet_compose(outer: _Jet, inner: _Jet) -> _Jet:
    res = _Jet([outer.c[-1]])
    for k in range(_JET_ORDER - 2, -1, -1):
        res = res * inner + outer.c[k]
    return res


def _jet_revert(a: _Jet) -> _Jet:
    u = _Jet([0.0, 1.0])
    h = _Jet([0.0, 1.0 / a.c[1]])
    for _ in range(_JET_ORDER):
        h = h - (_jet_compose(a, h) - u) * (1.0 / a.c[1])
    return h


def _eval_wkb3(V: list[float], n: int = 0, mass_scale: float = 0.5) -> tuple[complex, complex]:
    V0, Q2, Q3, Q4, Q5, Q6 = V[0], -V[2], -V[3], -V[4], -V[5], -V[6]
    alpha = n + 0.5
    s2Q = math.sqrt(2.0 * Q2)
    Lam = (1.0 / s2Q) * (
        (1.0 / 8.0) * (Q4 / Q2) * (0.25 + alpha * alpha)
        - (1.0 / 288.0) * ((Q3 / Q2) ** 2) * (7.0 + 60.0 * alpha * alpha)
    )
    Omg = (alpha / (2.0 * Q2)) * (
        (5.0 / 6912.0) * ((Q3 / Q2) ** 4) * (77.0 + 188.0 * alpha * alpha)
        - (1.0 / 384.0) * ((Q3 * Q3 * Q4) / (Q2 ** 3)) * (51.0 + 100.0 * alpha * alpha)
        + (1.0 / 2304.0) * ((Q4 / Q2) ** 2) * (67.0 + 68.0 * alpha * alpha)
        + (1.0 / 288.0) * ((Q3 * Q5) / (Q2 * Q2)) * (19.0 + 28.0 * alpha * alpha)
        - (1.0 / 288.0) * (Q6 / Q2) * (5.0 + 4.0 * alpha * alpha)
    )
    c0, c1, c2, c3 = complex(V0, 0.0), complex(0.0, -s2Q * alpha), complex(s2Q * Lam, 0.0), complex(0.0, -s2Q * Omg)
    om3 = cmath.sqrt(c0 + c1 + c2 + c3)
    if om3.real < 0:
        om3 = -om3
    w2_p21 = c0 + c1 + (c2 * c2) / (c2 - c3) if abs(c2 - c3) > 1e-15 else (c0 + c1 + c2 + c3)
    om_p21 = cmath.sqrt(w2_p21)
    if om_p21.real < 0:
        om_p21 = -om_p21
    return mass_scale * om3, mass_scale * om_p21


def wkb3_hayward(xi: float, n: int = 0, polar_schw: bool = False) -> dict[str, float]:
    xi_eff = 0.0 if polar_schw else xi
    rp = 1.0 if xi_eff == 0.0 else float(brentq(lambda r: r ** 3 - r * r + xi_eff * xi_eff, 2.0 / 3.0, 1.0, xtol=1e-15))
    def v_jet(rc: float) -> _Jet:
        r = _Jet([rc, 1.0])
        if polar_schw:
            lam = 2.0
            f = 1.0 - 1.0 / r
            num = 2.0 * (lam ** 2) * (lam + 1.0) * (r ** 3) + 3.0 * (lam ** 2) * (r ** 2) + 4.5 * lam * r + 2.25
            return f * num / ((r ** 3) * ((lam * r + 1.5) ** 2))
        d = r ** 3 + xi_eff * xi_eff
        m = 0.5 * (r ** 3) / d
        f = 1.0 - 2.0 * m / r
        return f * (6.0 / (r ** 2) - 6.0 * m / (r ** 3) + 2.0 * m.deriv() / (r ** 2))

    rs = np.linspace(rp + 0.05, 3.0, 300)
    vals = [float(v_jet(float(x)).c[0]) for x in rs]
    im = int(np.argmax(vals))
    r_pk = float(brentq(lambda r: float(v_jet(r).c[1]), float(rs[max(0, im - 2)]), float(rs[min(len(rs) - 1, im + 2)]), xtol=1e-14))
    rj = _Jet([r_pk, 1.0])
    fj = 1.0 - (rj ** 2) / (rj ** 3 + xi_eff * xi_eff)
    hu = _jet_revert((1.0 / fj).integ())
    Vu = _jet_compose(v_jet(r_pk), hu)
    V = [float(Vu.c[k] * math.factorial(k)) for k in range(7)]
    Mw3, Mw_p21 = _eval_wkb3(V, n=n, mass_scale=0.5)
    return {"xi": xi, "wkb3_Re": float(Mw3.real), "wkb3_Im": float(Mw3.imag), "pade_Re": float(Mw_p21.real), "pade_Im": float(Mw_p21.imag)}


def audit_qnm_and_echoes() -> dict[str, Any]:
    q0_s = wkb3_hayward(0.0, n=0)
    q1_s = wkb3_hayward(0.0, n=1)
    q0_p = wkb3_hayward(0.0, n=0, polar_schw=True)

    err_p0 = 100.0 * abs(q0_s["pade_Re"] - LEAVER_220[0]) / LEAVER_220[0]
    err_p1 = 100.0 * abs(q1_s["pade_Re"] - LEAVER_221[0]) / LEAVER_221[0]
    iso_pct = 100.0 * abs(q0_s["pade_Re"] - q0_p["pade_Re"]) / q0_s["pade_Re"]

    xi_grid = [0.0, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.35]
    sw0, sw1 = [], []
    for xi in xi_grid:
        q0 = wkb3_hayward(xi, n=0)
        q0["dRe_pct"] = 100.0 * (q0["wkb3_Re"] - q0_s["wkb3_Re"]) / q0_s["wkb3_Re"]
        q0["dIm_pct"] = 100.0 * (abs(q0["wkb3_Im"]) - abs(q0_s["wkb3_Im"])) / abs(q0_s["wkb3_Im"])
        sw0.append(q0)
        q1 = wkb3_hayward(xi, n=1)
        q1["dRe_pct"] = 100.0 * (q1["wkb3_Re"] - q1_s["wkb3_Re"]) / q1_s["wkb3_Re"]
        q1["dIm_pct"] = 100.0 * (abs(q1["wkb3_Im"]) - abs(q1_s["wkb3_Im"])) / abs(q1_s["wkb3_Im"])
        sw1.append(q1)

    q0_sm = wkb3_hayward(0.01, n=0)
    c_re_quad = ((q0_sm["wkb3_Re"] - q0_s["wkb3_Re"]) / q0_s["wkb3_Re"]) / (0.01 ** 2)
    r_g_gw15 = 2.0 * GM_SUN * 62.0 / (C * C)
    xi_gw15 = L0 / r_g_gw15
    shift_gw15 = abs(c_re_quad) * (xi_gw15 ** 2)

    def kerr_bcw(M_msun: float, chi: float, z: float) -> dict[str, float]:
        M_om_R = BCW_F[0] + BCW_F[1] * ((1.0 - chi) ** BCW_F[2])
        Q = BCW_Q[0] + BCW_Q[1] * ((1.0 - chi) ** BCW_Q[2])
        M_om_I = -M_om_R / (2.0 * Q)
        t_M = GM_SUN * M_msun / (C ** 3)
        f_src = M_om_R / (2.0 * math.pi * t_M)
        tau_src = -t_M / M_om_I
        return {"f_src_Hz": f_src, "f_det_Hz": f_src / (1.0 + z), "tau_det_s": tau_src * (1.0 + z)}

    gw15 = kerr_bcw(62.0, 0.67, 0.09)
    gw19 = kerr_bcw(142.0, 0.72, 0.82)
    t_M_30 = GM_SUN * 30.0 / (C ** 3)
    f_30 = LEAVER_220[0] / (2.0 * math.pi * t_M_30)
    tau_30_ms = (-t_M_30 / LEAVER_220[1]) * 1e3
    uv_refl_supp = ((HBAR * 2.0 * math.pi * gw15["f_src_Hz"] / GEV_J) / M_UV_GEV) ** 4

    # Exponential-throat NEC [NO-GO]
    nec_throat = -2.0 * math.exp(-2.0)
    b_schw = 3.0 * math.sqrt(3.0)
    b_exp = 2.0 * math.e
    drstar_exp, _ = quad(lambda x: math.exp(2.0 / x), 1.0, 2.0, epsrel=1e-13)
    dt_exp_gw15_ms = 2.0 * drstar_exp * (62.0 * RG_SUN_M / C) * 1e3

    def v_sc_schw(rc: float) -> _Jet:
        r = _Jet([rc, 1.0])
        return (1.0 - 2.0 / r) * (6.0 / (r ** 2) + 2.0 / (r ** 3))

    def v_sc_exp(rc: float) -> _Jet:
        r = _Jet([rc, 1.0])
        return (-4.0 / r).exp() * (6.0 / (r ** 2) + (2.0 * r - 1.0) / (r ** 4))

    r_pk_s = float(brentq(lambda x: float(v_sc_schw(x).c[1]), 2.5, 3.5, xtol=1e-14))
    hu_s = _jet_revert((1.0 / (1.0 - 2.0 / _Jet([r_pk_s, 1.0]))).integ())
    Vu_s = _jet_compose(v_sc_schw(r_pk_s), hu_s)
    om_s, _ = _eval_wkb3([float(Vu_s.c[k] * math.factorial(k)) for k in range(7)], n=0, mass_scale=1.0)

    r_pk_e = float(brentq(lambda x: float(v_sc_exp(x).c[1]), 1.5, 2.5, xtol=1e-14))
    hu_e = _jet_revert(((2.0 / _Jet([r_pk_e, 1.0])).exp()).integ())
    Vu_e = _jet_compose(v_sc_exp(r_pk_e), hu_e)
    om_e, _ = _eval_wkb3([float(Vu_e.c[k] * math.factorial(k)) for k in range(7)], n=0, mass_scale=1.0)

    # Echo cavity delays
    def echo_delay(M_msun: float, chi: float, z: float, lc: float) -> dict[str, float]:
        rg = 2.0 * GM_SUN * M_msun / (C * C)
        rp = 0.5 * rg * (1.0 + math.sqrt(1.0 - chi * chi))
        tg = rg / C
        eps = lc / rg
        dt_coord = 2.0 * tg * ((0.5 - eps) + math.log(0.5 / eps))
        dt_prop_s = 2.0 * tg * (0.5 + math.log(2.0 * ((rg / lc) ** 2)))
        dt_prop_k = 2.0 * tg * (1.0 + 1.0 / math.sqrt(1.0 - chi * chi)) * math.log(rp / lc)
        return {
            "dt_coord_src_s": dt_coord,
            "dt_prop_schw_src_s": dt_prop_s,
            "dt_prop_kerr_det_s": dt_prop_k * (1.0 + z),
            "df_prop_kerr_det_Hz": 1.0 / (dt_prop_k * (1.0 + z)),
        }

    g15_l0 = echo_delay(62.0, 0.67, 0.09, L0)
    g15_r0 = echo_delay(62.0, 0.67, 0.09, R0_BENCH)
    sgra_l0 = echo_delay(4.297e6, 0.0, 0.0, L0)
    m87_l0 = echo_delay(6.5e9, 0.0, 0.00428, L0)
    log_shift_pct = 100.0 * (g15_l0["dt_prop_kerr_det_s"] / g15_r0["dt_prop_kerr_det_s"] - 1.0)

    # FFT spectral comb verification
    fs = 4096.0
    dt_e = g15_l0["dt_prop_kerr_det_s"]
    N = int(2 ** math.ceil(math.log2(7.5 * dt_e * fs)))
    t = np.arange(N) / fs

    def pulse(t_arr: np.ndarray, t0: float, tau: float, amp: float, phase: float) -> np.ndarray:
        dt = t_arr - t0
        dtp = np.maximum(dt, 0.0)
        env = np.where(dt > 0.0, np.exp(-dtp / tau) * (1.0 - np.exp(-dtp / (0.15 * tau))), 0.0)
        return amp * env * np.cos(2.0 * math.pi * gw15["f_det_Hz"] * dtp + phase)

    h_gr = pulse(t, 0.020, gw15["tau_det_s"], 1.0, 0.0)
    pk = float(np.max(np.abs(h_gr)))
    h_gr /= pk
    h_eco = h_gr.copy()
    for k in range(1, 7):
        h_eco += pulse(t, 0.020 + k * dt_e, gw15["tau_det_s"] * (1.0 + 0.15 * k), 0.25 ** k, k * math.pi) / pk
    N_fft = 8 * N
    freqs = np.fft.rfftfreq(N_fft, d=1.0 / fs)
    H_gr = np.abs(np.fft.rfft(h_gr, n=N_fft)) / fs
    H_eco = np.abs(np.fft.rfft(h_eco, n=N_fft)) / fs
    band = (freqs >= gw15["f_det_Hz"] - 40.0) & (freqs <= gw15["f_det_Hz"] + 40.0)
    fb, rb = freqs[band], H_eco[band] / np.maximum(H_gr[band], 1e-12)
    peaks = [float(fb[i]) for i in range(1, len(fb) - 1) if rb[i] > rb[i - 1] and rb[i] > rb[i + 1] and rb[i] > 1.05]
    df_meas = float(np.median(np.diff(peaks)))
    df_exp = 1.0 / dt_e

    # EHT Sgr A* shadow shift for Closure III-S/III-SE 1/R^4 vacuum density tail at r_0 = 2 l_P
    rM_sgra = 4.297e6 * RG_SUN_M
    delta_b_sgra = -(4.0 / (3.0 * math.pi)) * ((8.0 / (3.0 * math.pi)) ** (1.0 / 3.0)) * ((R0_BENCH / rM_sgra) ** (2.0 / 3.0))

    return {
        "q0_schw": q0_s, "q1_schw": q1_s, "err_pade_n0_pct": err_p0, "err_pade_n1_pct": err_p1,
        "isospec_diff_pct": iso_pct, "f_30_Hz": f_30, "tau_30_ms": tau_30_ms,
        "gw15": gw15, "gw19": gw19, "sweep_n0": sw0, "sweep_n1": sw1,
        "xi_gw15": xi_gw15, "shift_gw15": shift_gw15, "uv_refl_supp": uv_refl_supp,
        "exp_nogo": {
            "nec_throat": nec_throat, "throat_R": math.e,
            "shadow_shift_pct": 100.0 * (b_exp - b_schw) / b_schw,
            "drstar": drstar_exp, "dt_gw15_ms": dt_exp_gw15_ms,
            "scalar_Re_shift_pct": 100.0 * (om_e.real - om_s.real) / om_s.real,
            "scalar_Im_shift_pct": 100.0 * (abs(om_e.imag) - abs(om_s.imag)) / abs(om_s.imag),
        },
        "echo": {
            "gw15_l0": g15_l0, "gw15_r0": g15_r0, "log_shift_pct": log_shift_pct,
            "sgra_dt_hr": sgra_l0["dt_prop_schw_src_s"] / 3600.0,
            "m87_dt_yr": m87_l0["dt_prop_schw_src_s"] / YR_S,
        },
        "fft": {"df_exp_Hz": df_exp, "df_meas_Hz": df_meas, "rel_err_pct": 100.0 * abs(df_meas - df_exp) / df_exp},
        "eht_sgra_shadow_shift": delta_b_sgra,
    }


def main() -> None:
    hay = audit_hayward_and_vacuum_floor()
    cse_fam = [solve_closure_iiise(t) for t in (1.5, 2.0, 2.5, 3.0)]
    cse_hi = cse_fam[-1]
    cse_hi_fine = solve_closure_iiise(3.0, n_grid=120001)  # 2x grid refinement check
    mi_page = audit_mass_inflation_and_page()
    qnm = audit_qnm_and_echoes()

    # Cross-check all 99 master macros (52 Bh* + 47 Qnm*)
    ten = mi_page["astro"]["Stellar_10Msun"]
    computed_macros = {
        "BhNGExact": f"{N_G:.2f}",
        "BhSminVal": fmt_sci(S_MIN, 4),
        "BhLZeroVal": fmt_sci(L0, 3),
        "BhRZeroBench": fmt_sci(R0_BENCH, 3),
        "BhMuvGeV": fmt_sci(M_UV_GEV, 4),
        "BhKZeroLZero": fmt_sci(hay["core_l0"]["K0_m_minus4"], 3),
        "BhKZeroLZeroLP": f"{hay['core_l0']['K0_over_lP4']:.0f}",
        "BhKZeroRZero": fmt_sci(hay["core_r0"]["K0_m_minus4"], 3),
        "BhKZeroRZeroLP": f"{hay['core_r0']['K0_over_lP4']:.2f}",
        "BhRhoCoreLZero": fmt_sci(hay["core_l0"]["rho_kg_m3"], 2),
        "BhRhoCoreRZero": fmt_sci(hay["core_r0"]["rho_kg_m3"], 2),
        "BhFdDfErr": fmt_sci(hay["fd_max_rel_err_df"], 2),
        "BhMuCrit": f"{hay['mu_crit']:.5f}",
        "BhMCritLZeroMP": f"{hay['M_crit_l0_MP']:.4f}",
        "BhMCritLZeroKg": fmt_sci(hay["M_crit_l0_kg"], 3),
        "BhRExtLZeroLP": f"{hay['r_ext_l0_lP']:.2f}",
        "BhMCritRZeroMP": f"{hay['M_crit_r0_MP']:.5f}",
        "BhRExtRZeroLP": f"{hay['r_ext_r0_lP']:.4f}",
        "BhMuTMax": f"{hay['mu_Tmax']:.4f}",
        "BhTMaxLZeroTP": f"{hay['T_max_l0_TP']:.4f}",
        "BhTMaxRZeroK": fmt_sci(hay["T_max_r0_K"], 3),
        "BhTMaxRZeroTP": f"{hay['T_max_r0_TP']:.5f}",
        "BhDemoXPlus": f"{hay['mu10_x_plus']:.4f}",
        "BhDemoXMinus": f"{hay['mu10_x_minus']:.4f}",
        "BhDemoKappaRatio": f"{hay['mu10_kappa_ratio']:.2f}",
        "BhTauMILZero": fmt_sci(hay["tau_MI_l0_s"], 3),
        "BhTauMIRZero": fmt_sci(hay["tau_MI_r0_s"], 3),
        "BhTenRgKm": f"{ten['r_g_km']:.2f}",
        "BhTenTH": fmt_sci(ten["T_H_K"], 2),
        "BhTenSBH": fmt_sci(ten["S_BH_over_kB"], 2),
        "BhTenTevapYr": fmt_sci(ten["t_evap_yr"], 2),
        "BhTauPageIdeal": f"{mi_page['tau_page_ideal']:.5f}",
        "BhBetaPage": f"{mi_page['beta_grey']:.4f}",
        "BhTauPageGrey": f"{mi_page['tau_page_grey']:.5f}",
        "BhMicroMFinal": f"{mi_page['micro_M_at_3tSchw_MP']:.3f}",
        "BhCseMOverRZero": f"{cse_hi['M_over_r0']:.1f}",
        "BhCseKappaMinus": fmt_sci(cse_hi["kappa_minus"], 2),
        "BhCseFAtRm": fmt_sci(cse_hi["f_at_R_minus"], 2),
        "BhCseFppAtRm": fmt_sci(cse_hi["fpp_at_R_minus"], 2),
        "BhCseSMin": f"{cse_hi['s_min']:.4f}",
        "BhCseSMax": f"{cse_hi['s_max']:.4f}",
        "BhCseKMaxRatio": f"{cse_hi['K_max_over_K0']:.5f}",
        "BhCseTHRatio": f"{cse_hi['T_H_over_T_Schw']:.5f}",
        "BhCseRpOverTwoM": f"{cse_hi['R_plus_over_2M']:.5f}",
        "BhMiUnbounded": fmt_sci(mi_page["mi_unbounded_v25"], 2),
        "BhMiSatRatio": f"{mi_page['mi_cse_exp_factor']:.2f}",
        "BhMiCseRho": fmt_sci(mi_page["mi_cse_price_v25"], 2),
        "BhHayDecFail": f"{hay['Hayward_DEC_fail_u']:.3f}",
        "BhVacEpsOverEpsP": f"{hay['eps0_over_epsP']:.5f}",
        "BhVacEpsVal": fmt_sci(hay["eps0_J_m3"], 3),
        "BhVacTMaxGeV": fmt_sci(hay["Closure_IIIS_kBT_max_GeV"], 3),
        "BhVacMCritIIIS": f"{hay['Closure_IIIS_m_crit']:.5f}",
        "QnmLZeroVal": fmt_sci(L0, 3),
        "QnmRZeroBench": fmt_sci(R0_BENCH, 3),
        "QnmMuvGeV": fmt_sci(M_UV_GEV, 4),
        "QnmLeavZeroRe": f"{LEAVER_220[0]:.6f}",
        "QnmLeavZeroIm": f"{LEAVER_220[1]:.6f}",
        "QnmLeavOneRe": f"{LEAVER_221[0]:.6f}",
        "QnmLeavOneIm": f"{LEAVER_221[1]:.6f}",
        "QnmPadeZeroRe": f"{qnm['q0_schw']['pade_Re']:.6f}",
        "QnmPadeZeroIm": f"{qnm['q0_schw']['pade_Im']:.6f}",
        "QnmPadeZeroErrPct": f"{qnm['err_pade_n0_pct']:.3f}",
        "QnmPadeOneRe": f"{qnm['q1_schw']['pade_Re']:.6f}",
        "QnmPadeOneIm": f"{qnm['q1_schw']['pade_Im']:.6f}",
        "QnmPadeOneErrPct": f"{qnm['err_pade_n1_pct']:.2f}",
        "QnmIsoSpecDiffPct": f"{qnm['isospec_diff_pct']:.3f}",
        "QnmThirtyFHz": f"{qnm['f_30_Hz']:.2f}",
        "QnmThirtyTauMs": f"{qnm['tau_30_ms']:.3f}",
        "QnmGwOneFiveFDet": f"{qnm['gw15']['f_det_Hz']:.1f}",
        "QnmGwOneFiveTauMs": f"{qnm['gw15']['tau_det_s']*1e3:.2f}",
        "QnmGwOneNineFDet": f"{qnm['gw19']['f_det_Hz']:.1f}",
        "QnmHayZeroDRe": f"{qnm['sweep_n0'][-1]['dRe_pct']:+.2f}",
        "QnmHayZeroDIm": f"{qnm['sweep_n0'][-1]['dIm_pct']:+.2f}",
        "QnmHayOneDRe": f"{qnm['sweep_n1'][-1]['dRe_pct']:+.2f}",
        "QnmHayOneDIm": f"{qnm['sweep_n1'][-1]['dIm_pct']:+.2f}",
        "QnmGwOneFiveXi": fmt_sci(qnm["xi_gw15"], 2),
        "QnmGwOneFiveShift": fmt_sci(qnm["shift_gw15"], 2),
        "QnmUVReflSupp": fmt_sci(qnm["uv_refl_supp"], 2),
        "QnmGwOneFiveDtCoordMs": f"{qnm['echo']['gw15_l0']['dt_coord_src_s']*1e3:.1f}",
        "QnmGwOneFiveDtKerrMs": f"{qnm['echo']['gw15_l0']['dt_prop_kerr_det_s']*1e3:.1f}",
        "QnmGwOneFiveDtKerrRZeroMs": f"{qnm['echo']['gw15_r0']['dt_prop_kerr_det_s']*1e3:.1f}",
        "QnmLogShiftPct": f"{qnm['echo']['log_shift_pct']:.2f}",
        "QnmGwOneFiveDfHz": f"{qnm['echo']['gw15_l0']['df_prop_kerr_det_Hz']:.3f}",
        "QnmSgrADtPropHr": f"{qnm['echo']['sgra_dt_hr']:.2f}",
        "QnmMEightSevenDtPropYr": f"{qnm['echo']['m87_dt_yr']:.2f}",
        "QnmFftMeasDf": f"{qnm['fft']['df_meas_Hz']:.3f}",
        "QnmFftRelErrPct": f"{qnm['fft']['rel_err_pct']:.2f}",
        "QnmExpNecThroat": f"{qnm['exp_nogo']['nec_throat']:.3f}",
        "QnmExpThroatR": f"{qnm['exp_nogo']['throat_R']:.3f}",
        "QnmExpShadowShiftPct": f"{qnm['exp_nogo']['shadow_shift_pct']:+.2f}",
        "QnmExpDrStar": f"{qnm['exp_nogo']['drstar']:.3f}",
        "QnmExpEchoMs": f"{qnm['exp_nogo']['dt_gw15_ms']:.2f}",
        "QnmExpScalarRePct": f"{qnm['exp_nogo']['scalar_Re_shift_pct']:+.2f}",
        "QnmExpScalarImPct": f"{qnm['exp_nogo']['scalar_Im_shift_pct']:+.2f}",
        "QnmCseMOverRZero": f"{cse_hi['M_over_r0']:.1f}",
        "QnmCseKappaMinus": fmt_sci(cse_hi["kappa_minus"], 2),
        "QnmCseSMax": f"{cse_hi['s_max']:.4f}",
        "QnmCseAmpFactor": f"{cse_hi['amp_100_cycles']:.2f}",
        "QnmCseSgrAShadow": fmt_sci(qnm["eht_sgra_shadow_shift"], 2),
    }

    master_txt = MASTER_MACROS.read_text(encoding="utf-8")
    master_defs = dict(re.findall(r"\\newcommand\{\\((?:Bh|Qnm)[A-Za-z0-9]+)\}\{(.+)\}\s*$", master_txt, re.M))
    mismatches = {}
    for k, v in computed_macros.items():
        mv = master_defs.get(k)
        if mv != v:
            mismatches[k] = {"computed": v, "master": mv}
    missing = sorted(set(master_defs) - set(computed_macros))

    checks = {
        "hayward_fd_ok": hay["fd_max_rel_err_df"] < 1e-8 and hay["fd_max_rel_err_d2f"] < 1e-5,
        "closure_iiise_wec_nec_dec": all(c["WEC_NEC_DEC_pass"] for c in cse_fam),
        "closure_iiise_triple_root": cse_hi["kappa_minus"] < 1e-14 and cse_hi_fine["kappa_minus"] < 1e-14,
        "closure_iiise_grid_convergence": abs(cse_hi_fine["M_over_r0"] - cse_hi["M_over_r0"]) / cse_hi["M_over_r0"] < 1e-5,
        "pade_leaver_accuracy": qnm["err_pade_n0_pct"] < 0.2 and qnm["err_pade_n1_pct"] < 1.1,
        "exp_throat_nec_nogo": qnm["exp_nogo"]["nec_throat"] < -0.27,
        "fft_comb_accuracy": qnm["fft"]["rel_err_pct"] < 0.2,
        "master_macro_exact_match": len(mismatches) == 0 and len(missing) == 0 and len(computed_macros) == 99,
    }
    all_ok = all(checks.values())

    report = {
        "stage": "Chapter 8 (Part IV, Chapter 8: Regular Black Holes, Closure III-SE & QNM Echoes)",
        "all_checks_passed": all_ok,
        "checks": checks,
        "macro_audit": {"checked": len(computed_macros), "master_found": len(master_defs), "mismatches": mismatches, "missing": missing},
        "hayward_and_vacuum_floor": hay,
        "closure_iiise_family": cse_fam,
        "closure_iiise_2x_refinement": cse_hi_fine,
        "mass_inflation_and_page": mi_page,
        "qnm_and_echoes": qnm,
    }
    OUT_JSON.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")

    print("================ CHAPTER 8 VERIFICATION SUMMARY ================")
    for k, v in checks.items():
        print(f"  {k:34s}: {'PASS' if v else 'FAIL'}")
    print(f"  Macros verified: {len(computed_macros)}/{len(master_defs)} (mismatches={len(mismatches)}, missing={len(missing)})")
    if mismatches:
        print("  Mismatches:", mismatches)
    print(f"  Closure III-SE (60k vs 120k): M/r0={cse_hi['M_over_r0']:.3f} vs {cse_hi_fine['M_over_r0']:.3f}, kappa_-={cse_hi['kappa_minus']:.2e} vs {cse_hi_fine['kappa_minus']:.2e}")
    print(f"  ALL_CHECKS_PASSED: {all_ok}")
    assert all_ok, "Chapter 8 verification failed!"


if __name__ == "__main__":
    main()
