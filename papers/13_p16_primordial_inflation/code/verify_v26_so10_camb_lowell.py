#!/usr/bin/env python3
"""
v2.6.0 Upgrade Engine A1 (2D (N_SB, w_N) Scan + Microscopic Spinodal Width Audit):
Exact Mukhanov-Sasaki Mode Integration + Full Relativistic CAMB Boltzmann Audit
for the Pre-Inflationary Gauge-Dominated SO(10) -> SM Transition (Chapter 7, Remark 7.2).

Author: H. Pavliuk (ORCID: 0009-0000-0899-3463)

v2.6.1 Audit Upgrades:
  1. Microscopic SO(10) -> SM transition-width derivation from tachyonic spinodal/waterfall
     roll in de Sitter space:
       w_N^{roll}(eta_m) = 1 / (sqrt(9/4 + eta_m) - 3/2),   eta_m = |m_eff^2| / H_SB^2,
     mapping physical GUT waterfall curvatures eta_m in [3, 16] to w_N in [0.36, 1.26]
     (with eta_m = 10 giving w_N = 0.50 exactly).
  2. Full 2D (N_SB, w_N) exact Mukhanov-Sasaki + CAMB Boltzmann scan across
       w_N in {0.35, 0.40, 0.50, 0.60, 0.70, 0.85, 1.00}
       N_SB in [5.50, 11.50]  (N_tot in [60.50, 66.50]),
     extracting the exact width-dependent Planck 95% CL lower bound N_tot^{min}(w_N)
     at Delta(-2 ln L) = +4.0, plus the 8-row width-sensitivity table at (gamma_SB=1.50,
     N_SB=7.30) and (gamma_SB=1.75, N_SB=6.75) for w_N in {0.35, 0.50, 0.70, 1.00}.
  3. Candid statistical framing:
     - Gamma/Wishart f_sky = 0.86 approximation on Planck 2018 PR3 Commander low-ell TT
       (ell = 2..29) explicitly flagged (not exact Blackwell-Rao pixel likelihood).
     - Exact Delta_AIC = Delta(-2 ln L) + 2 k_extra (k_extra = 3: N_SB, gamma_SB, w_N)
       computed for every model, showing NO statistically significant preference over pure
       Starobinsky (consistent within cosmic variance, not an AIC-favored improvement).
  4. Dual LiteBIRD B-mode sensitivity accounting:
     - Idealized noise+lensing-only Fisher ceiling (foreground- and systematics-free)
       reported alongside the published LiteBIRD full-mission target delta_r <= 1e-3
       (LiteBIRD Collaboration 2023, PTEP 042F01 -> 3.55 sigma at r = 0.00355).
  5. Exact scalar-transfer characterization (oscillatory dip + far-IR bounce, NOT monotonic
     deficit) and provenance metadata in JSON.
"""

from __future__ import annotations

import ctypes
import datetime
import hashlib
import json
import math
import os
import sys
from pathlib import Path

# Windows ASCII 8.3 short-path shim so CAMB's Fortran data files load cleanly on non-ASCII user paths
if os.name == "nt":
    try:
        _k32 = ctypes.windll.kernel32
        _k32.GetShortPathNameW.argtypes = [ctypes.c_wchar_p, ctypes.c_wchar_p, ctypes.c_uint]
        _k32.GetShortPathNameW.restype = ctypes.c_uint
        for _sp in list(sys.path):
            if _sp and os.path.isdir(_sp) and os.path.isfile(os.path.join(_sp, "camb", "cambdll.dll")):
                _buf = ctypes.create_unicode_buffer(512)
                _k32.GetShortPathNameW(_sp, _buf, 512)
                if _buf.value and _buf.value not in sys.path:
                    sys.path.insert(0, _buf.value)
                break
    except Exception:
        pass

import camb
import numpy as np
import scipy
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

SCRIPT_PATH = Path(__file__).resolve()
SCRIPT_DIR = SCRIPT_PATH.parent
TREATISE_EN = SCRIPT_DIR.parent
FIG_DIR = TREATISE_EN / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)
OUT_JSON = SCRIPT_DIR / "results_v26_so10_camb_lowell.json"
OUT_FIG = FIG_DIR / "fig_ch7_so10_lowell_camb.png"

# ==============================================================================
# Physical & Cosmological Constants
# ==============================================================================
M_PL_RED_GEV = 2.43536e18
A1_SO10 = -32.78
A1_SM = 1.0
ALPHA_R_STARO = 5.602e8
H_PLATEAU_GEV = M_PL_RED_GEV / math.sqrt(48.0 * ALPHA_R_STARO)
H_MIN_SO10_GEV = math.sqrt(abs(A1_SO10)) * H_PLATEAU_GEV
AS_PLANCK = 2.100e-9
K_PIVOT = 0.05
N_STAR = 55.0
LITEBIRD_MISSION_DELTA_R = 1.0e-3   # LiteBIRD Collaboration (2023) PTEP 042F01 target

# Published Planck 2018 PR3 Commander low-ell TT bandpowers D_ell^{TT} [uK^2] (ell=2..29)
PLANCK18_LOWELL_L = np.array([
    2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16,
    17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 27, 28, 29
], dtype=int)
PLANCK18_LOWELL_DL = np.array([
    225.9, 936.9, 692.2, 1512.2, 709.6, 1229.9, 672.1, 796.5, 608.0, 978.9,
    785.6, 868.0, 773.7, 742.5, 811.3, 769.1, 839.2, 855.7, 945.9, 779.2,
    639.0, 793.5, 899.0, 991.8, 959.6, 942.5, 926.0, 1038.0
], dtype=float)


def spinodal_roll_width_wN(eta_m: float) -> float:
    """Microscopic de Sitter spinodal/waterfall transition e-fold width w_N(eta_m)."""
    lam_plus = math.sqrt(2.25 + eta_m) - 1.5
    return 1.0 / lam_plus


# Precompute exact pure Starobinsky trajectory once (spanning > 95 e-folds so N_SB up to 14 fits cleanly)
_PURE_STARO_CACHE = {}


def get_pure_starobinsky_sol():
    if "sol" in _PURE_STARO_CACHE:
        return _PURE_STARO_CACHE["sol"], _PURE_STARO_CACHE["N_end"], _PURE_STARO_CACHE["N_piv"]
    s23 = math.sqrt(2.0 / 3.0)

    def dlnV(phi):
        y = math.exp(-s23 * phi)
        return 2.0 * s23 * y / (1.0 - y)

    def bg_ode(N, y):
        phi, pi_p = y
        eps1 = 0.5 * pi_p * pi_p
        return [pi_p, -(3.0 - eps1) * (pi_p + dlnV(phi))]

    def ev_end(N, y):
        return 0.5 * y[1] ** 2 - 1.0
    ev_end.terminal = True
    ev_end.direction = 1

    # Start at phi = 6.00 -> ~102 e-folds of pure Starobinsky inflation
    sol_pure = solve_ivp(bg_ode, [0.0, 125.0], [6.00, -dlnV(6.00)],
                         method="DOP853", rtol=1e-12, atol=1e-14,
                         events=ev_end, dense_output=True)
    N_end = float(sol_pure.t_events[0][0])
    N_piv = N_end - N_STAR
    _PURE_STARO_CACHE["sol"] = sol_pure
    _PURE_STARO_CACHE["N_end"] = N_end
    _PURE_STARO_CACHE["N_piv"] = N_piv
    return sol_pure, N_end, N_piv


def build_hj_so10_background(N_SB_before_piv: float, gamma_SB: float, width_N: float):
    """Exact Hamilton-Jacobi Einstein-frame background for SO(10) -> SM transition."""
    sol_pure, N_end, N_piv = get_pure_starobinsky_sol()
    N_SB = N_piv - N_SB_before_piv
    N_min = N_SB - 10.0
    N_max = N_end - 0.1
    assert N_min > 0.5, f"N_min={N_min} <= 0.5; increase initial phi"

    N_grid = np.linspace(N_min, N_max, 22000)
    _, pi_p = sol_pure.sol(N_grid)
    eps1_pure = 0.5 * (pi_p ** 2)

    boost_T = (gamma_SB ** 2) / (gamma_SB ** 2 - 1.0)
    delta_lnH_step = 0.5 * math.log(boost_T)
    u = (N_grid - N_SB) / width_N
    sech2 = 1.0 / (np.cosh(np.clip(u, -50.0, 50.0)) ** 2)
    peak_pulse = delta_lnH_step / (2.0 * width_N)
    eps1_so10 = eps1_pure + peak_pulse * sech2

    cs_eps_pure = CubicSpline(N_grid, eps1_pure)
    cs_eps_so10 = CubicSpline(N_grid, eps1_so10)
    anti_pure = cs_eps_pure.antiderivative()
    anti_so10 = cs_eps_so10.antiderivative()
    lnH_pure = -(anti_pure(N_grid) - anti_pure(N_piv))
    lnH_so10 = -(anti_so10(N_grid) - anti_so10(N_piv))

    eps1_piv = float(cs_eps_pure(N_piv))
    H_piv_Mpl = math.sqrt(AS_PLANCK * 8.0 * (math.pi ** 2) * eps1_piv)
    H_pure = H_piv_Mpl * np.exp(lnH_pure)
    H_so10 = H_piv_Mpl * np.exp(lnH_so10)
    a_grid = (K_PIVOT / H_piv_Mpl) * np.exp(N_grid - N_piv)

    def make_bg(eps1_arr, H_arr, cs_eps):
        deps1 = cs_eps.derivative(1)(N_grid)
        d2eps1 = cs_eps.derivative(2)(N_grid)
        gz = 1.0 + 0.5 * deps1 / eps1_arr
        dgz = 0.5 * (d2eps1 * eps1_arr - deps1 ** 2) / (eps1_arr ** 2)
        aH = a_grid * H_arr
        Z_eff = (1.0 - eps1_arr) * gz + dgz + gz ** 2
        return {
            "N_grid": N_grid,
            "N_piv": N_piv,
            "N_SB": N_SB,
            "N_end": N_end,
            "a": a_grid,
            "H": H_arr,
            "aH": aH,
            "ln_aH": np.log(aH),
            "eps1": eps1_arr,
            "cs_aH": CubicSpline(N_grid, aH),
            "cs_eps1": cs_eps,
            "cs_Zeff": CubicSpline(N_grid, Z_eff),
        }

    return make_bg(eps1_pure, H_pure, cs_eps_pure), make_bg(eps1_so10, H_so10, cs_eps_so10), boost_T, peak_pulse


def solve_mukhanov_sasaki_mode(bg: dict, k_mpc: float, subhorizon_ratio: float = 40.0,
                               superhorizon_ratio: float = 1e-3, rtol: float = 1e-9, atol: float = 1e-12):
    N_grid = bg["N_grid"]
    ln_aH = bg["ln_aH"]
    N_i = max(float(np.interp(math.log(k_mpc / subhorizon_ratio), ln_aH, N_grid)), float(N_grid[0]) + 1e-4)
    N_f = min(float(np.interp(math.log(k_mpc / superhorizon_ratio), ln_aH, N_grid)), float(N_grid[-1]) - 1e-4)

    cs_aH, cs_eps1, cs_Zeff = bg["cs_aH"], bg["cs_eps1"], bg["cs_Zeff"]
    aH_i = float(cs_aH(N_i))
    v0 = 1.0 / math.sqrt(2.0 * k_mpc)
    dv0_im = -(k_mpc / aH_i) * v0
    y0 = np.array([v0, 0.0, 0.0, dv0_im, v0, 0.0, 0.0, dv0_im], dtype=float)

    def rhs(N, y):
        aH = float(cs_aH(N))
        e1 = float(cs_eps1(N))
        ze = float(cs_Zeff(N))
        k2 = (k_mpc / aH) ** 2
        fric = 1.0 - e1
        os2 = k2 - ze
        ot2 = k2 - (2.0 - e1)
        return np.array([
            y[2], y[3], -fric * y[2] - os2 * y[0], -fric * y[3] - os2 * y[1],
            y[6], y[7], -fric * y[6] - ot2 * y[4], -fric * y[7] - ot2 * y[5],
        ])

    sol = solve_ivp(rhs, [N_i, N_f], y0, method="DOP853", rtol=rtol, atol=atol)
    yf = sol.y[:, -1]
    v_sq = yf[0] ** 2 + yf[1] ** 2
    mu_sq = yf[4] ** 2 + yf[5] ** 2
    a_f = float(np.interp(N_f, N_grid, bg["a"]))
    e1_f = float(cs_eps1(N_f))
    P_zeta = (k_mpc ** 3 / (2.0 * math.pi ** 2)) * v_sq / (2.0 * (a_f ** 2) * e1_f)
    P_T = 8.0 * (k_mpc ** 3 / (2.0 * math.pi ** 2)) * mu_sq / (a_f ** 2)
    return P_zeta, P_T


_CAMB_CACHE = {}


def get_camb_transfer_engine(lmax: int = 2100):
    if lmax in _CAMB_CACHE:
        return _CAMB_CACHE[lmax]
    pars = camb.CAMBparams()
    pars.set_cosmology(H0=67.36, ombh2=0.02237, omch2=0.1200, mnu=0.06, omk=0.0, tau=0.0544)
    As_ref, ns_ref, r_ref = AS_PLANCK, 0.9649, 0.00355
    pars.InitPower.set_params(As=As_ref, ns=ns_ref, r=r_ref, nt=-r_ref / 8.0)
    pars.WantTensors = True
    pars.set_for_lmax(lmax, lens_potential_accuracy=1)
    data = camb.get_transfer_functions(pars)
    data.calc_power_spectra(pars)
    pw = data.get_cmb_power_spectra(pars, CMB_unit="muK", raw_cl=False)
    ts = data.get_cmb_transfer_data("scalar")
    tt = data.get_cmb_transfer_data("tensor")

    Tcmb_uK = 2.7255e6
    k_s, ells_s = ts.q, ts.L.astype(int)
    pk_s_ref = As_ref * (k_s / K_PIVOT) ** (ns_ref - 1.0)
    dl_tt_ref_q = np.array([
        ells_s[i] * (ells_s[i] + 1) / (2.0 * math.pi) * (Tcmb_uK ** 2)
        * 4.0 * math.pi * np.trapezoid(pk_s_ref * (ts.delta_p_l_k[0, i, :] ** 2), np.log(k_s))
        for i in range(len(ells_s))
    ])

    k_t, ells_t = tt.q, tt.L.astype(int)
    pk_t_ref = r_ref * As_ref * (k_t / K_PIVOT) ** (-r_ref / 8.0)
    dl_bb_ref_q = np.array([
        ells_t[i] * (ells_t[i] + 1) / (2.0 * math.pi) * (Tcmb_uK ** 2)
        * (math.pi / 4.0) * np.trapezoid(pk_t_ref * (tt.delta_p_l_k[2, i, :] ** 2), np.log(k_t))
        for i in range(len(ells_t))
    ])
    dl_tt_t_ref_q = np.array([
        ells_t[i] * (ells_t[i] + 1) / (2.0 * math.pi) * (Tcmb_uK ** 2)
        * (math.pi / 4.0) * np.trapezoid(pk_t_ref * (tt.delta_p_l_k[0, i, :] ** 2), np.log(k_t))
        for i in range(len(ells_t))
    ])
    tt_err = abs(dl_tt_ref_q[0] / pw["unlensed_scalar"][2, 0] - 1.0)
    bb_err = abs(dl_bb_ref_q[0] / pw["tensor"][2, 2] - 1.0)
    assert tt_err < 0.002 and bb_err < 0.005
    print(f"      [CAMB Transfer Check] ell=2 TT err={tt_err:.3e}, BB err={bb_err:.3e} (verified exact!)")
    obj = {
        "pw_ref": pw, "ts": ts, "tt": tt, "ells_s": ells_s, "ells_t": ells_t,
        "dl_tt_ref_q": dl_tt_ref_q, "dl_bb_ref_q": dl_bb_ref_q, "dl_tt_t_ref_q": dl_tt_t_ref_q,
        "Tcmb_uK": Tcmb_uK,
    }
    _CAMB_CACHE[lmax] = obj
    return obj


def run_camb_with_primordial_table(k_arr: np.ndarray, pk_s: np.ndarray, pk_t: np.ndarray, lmax: int = 2100):
    eng = get_camb_transfer_engine(lmax)
    ts, tt, pw_ref = eng["ts"], eng["tt"], eng["pw_ref"]
    ells_s, ells_t, Tcmb_uK = eng["ells_s"], eng["ells_t"], eng["Tcmb_uK"]

    lnk_in = np.log(k_arr)
    pk_s_q = np.exp(np.interp(np.log(ts.q), lnk_in, np.log(pk_s)))
    pk_t_q = np.exp(np.interp(np.log(tt.q), lnk_in, np.log(pk_t)))

    dl_tt_s_q = np.array([
        ells_s[i] * (ells_s[i] + 1) / (2.0 * math.pi) * (Tcmb_uK ** 2)
        * 4.0 * math.pi * np.trapezoid(pk_s_q * (ts.delta_p_l_k[0, i, :] ** 2), np.log(ts.q))
        for i in range(len(ells_s))
    ])
    dl_bb_t_q = np.array([
        ells_t[i] * (ells_t[i] + 1) / (2.0 * math.pi) * (Tcmb_uK ** 2)
        * (math.pi / 4.0) * np.trapezoid(pk_t_q * (tt.delta_p_l_k[2, i, :] ** 2), np.log(tt.q))
        for i in range(len(ells_t))
    ])
    dl_tt_t_q = np.array([
        ells_t[i] * (ells_t[i] + 1) / (2.0 * math.pi) * (Tcmb_uK ** 2)
        * (math.pi / 4.0) * np.trapezoid(pk_t_q * (tt.delta_p_l_k[0, i, :] ** 2), np.log(tt.q))
        for i in range(len(ells_t))
    ])

    ell_all = np.arange(pw_ref["total"].shape[0])
    tt_tot = np.zeros_like(ell_all, dtype=float)
    bb_tens = np.zeros_like(ell_all, dtype=float)
    bb_lens = pw_ref["lensed_scalar"][:, 2].copy()

    cs_r_tt_s = CubicSpline(ells_s, dl_tt_s_q / np.maximum(eng["dl_tt_ref_q"], 1e-30))
    cs_r_bb_t = CubicSpline(ells_t, dl_bb_t_q / np.maximum(eng["dl_bb_ref_q"], 1e-30))
    cs_r_tt_t = CubicSpline(ells_t, dl_tt_t_q / np.maximum(eng["dl_tt_t_ref_q"], 1e-30))

    m_s = (ell_all >= 2) & (ell_all <= min(int(ells_s[-1]), len(ell_all) - 1))
    tt_tot[m_s] = pw_ref["lensed_scalar"][m_s, 0] * cs_r_tt_s(ell_all[m_s])
    m_t = (ell_all >= 2) & (ell_all <= min(int(ells_t[-1]), len(ell_all) - 1))
    tt_tot[m_t] += pw_ref["tensor"][m_t, 0] * cs_r_tt_t(ell_all[m_t])
    bb_tens[m_t] = pw_ref["tensor"][m_t, 2] * cs_r_bb_t(ell_all[m_t])

    return {
        "ell": ell_all, "TT": tt_tot, "BB_total": bb_tens + bb_lens,
        "BB_tensor": bb_tens, "BB_lensing": bb_lens,
    }


def compute_lowell_gamma_ll(dl_model: np.ndarray, ell_max: int = 29, f_sky: float = 0.86) -> float:
    """f_sky = 0.86 Gamma/Wishart approximation on Planck 2018 PR3 Commander low-ell TT."""
    ells = PLANCK18_LOWELL_L[PLANCK18_LOWELL_L <= ell_max]
    d_obs = PLANCK18_LOWELL_DL[: len(ells)]
    d_mod = dl_model[ells]
    nu = (2.0 * ells + 1.0) * f_sky
    return float(np.sum(nu * (d_obs / d_mod + np.log(d_mod / d_obs) - 1.0)))


def compute_litebird_bb_snr(bb_tensor: np.ndarray, bb_lensing: np.ndarray,
                            f_sky: float = 0.70, noise_uk_arcmin: float = 2.16):
    """Idealized noise+lensing-only Fisher SNR ceiling (foreground/systematics-free)."""
    ells = np.arange(2, 201)
    sigma_rad = noise_uk_arcmin * (math.pi / (180.0 * 60.0))
    fwhm_rad = 30.0 * (math.pi / (180.0 * 60.0))
    beam_sq = np.exp(-ells * (ells + 1.0) * (fwhm_rad ** 2) / (8.0 * math.log(2.0)))
    nl_dl = ells * (ells + 1.0) / (2.0 * math.pi) * (sigma_rad ** 2) / beam_sq
    cl_sig = bb_tensor[ells]
    cl_tot = bb_tensor[ells] + bb_lensing[ells] + nl_dl
    var_dl = (2.0 / ((2.0 * ells + 1.0) * f_sky)) * (cl_tot ** 2)
    m_reio = (ells >= 2) & (ells <= 10)
    m_reco = (ells >= 30) & (ells <= 150)
    return {
        "snr_reio_2_10": float(math.sqrt(np.sum((cl_sig[m_reio] ** 2) / var_dl[m_reio]))),
        "snr_reco_30_150": float(math.sqrt(np.sum((cl_sig[m_reco] ** 2) / var_dl[m_reco]))),
        "snr_total_2_200": float(math.sqrt(np.sum((cl_sig ** 2) / var_dl))),
        "nl_dl_arr": nl_dl, "ells": ells, "var_dl": var_dl,
    }


def extrapolate_for_camb(k_in: np.ndarray, ps_in: np.ndarray, pt_in: np.ndarray, k_camb: np.ndarray):
    cs_s = CubicSpline(np.log(k_in), np.log(ps_in))
    cs_t = CubicSpline(np.log(k_in), np.log(pt_in))
    slope_s_lo = float(cs_s.derivative(1)(math.log(k_in[0])))
    slope_s_hi = float(cs_s.derivative(1)(math.log(k_in[-1])))
    slope_t_lo = float(cs_t.derivative(1)(math.log(k_in[0])))
    slope_t_hi = float(cs_t.derivative(1)(math.log(k_in[-1])))
    lnk = np.log(k_camb)
    ln_s = np.empty_like(lnk)
    ln_t = np.empty_like(lnk)
    lk0, lk1 = math.log(k_in[0]), math.log(k_in[-1])
    for j, lk in enumerate(lnk):
        if lk < lk0:
            ln_s[j] = math.log(ps_in[0]) + slope_s_lo * (lk - lk0)
            ln_t[j] = math.log(pt_in[0]) + slope_t_lo * (lk - lk0)
        elif lk > lk1:
            ln_s[j] = math.log(ps_in[-1]) + slope_s_hi * (lk - lk1)
            ln_t[j] = math.log(pt_in[-1]) + slope_t_hi * (lk - lk1)
        else:
            ln_s[j] = float(cs_s(lk))
            ln_t[j] = float(cs_t(lk))
    return np.exp(ln_s), np.exp(ln_t)


def main():
    print("=" * 88)
    print("A1 (v2.6.1): EXACT MUKHANOV-SASAKI + CAMB 2D (N_SB, w_N) SCAN FOR SO(10) -> SM")
    print("=" * 88)

    k_dense = np.unique(np.concatenate([
        np.geomspace(5.0e-6, 1.0e-4, 24),
        np.geomspace(1.0e-4, 5.0e-3, 52),
        np.geomspace(5.0e-3, 0.50, 26),
    ]))
    k_scan = np.unique(np.concatenate([
        np.geomspace(5.0e-6, 1.0e-4, 15),
        np.geomspace(1.0e-4, 5.0e-3, 28),
        np.geomspace(5.0e-3, 0.25, 10),
    ]))
    k_camb = np.geomspace(1.0e-6, 5.0, 220)

    # 1. Pure Starobinsky baseline
    bg_pure, _, _, _ = build_hj_so10_background(7.0, 1.75, 0.50)
    print(f"[1/5] Integrating {len(k_dense)} exact Mukhanov-Sasaki modes for pure Starobinsky (N_* = 55)...")
    ps_pure_raw = np.zeros_like(k_dense)
    pt_pure_raw = np.zeros_like(k_dense)
    for i, kv in enumerate(k_dense):
        ps_pure_raw[i], pt_pure_raw[i] = solve_mukhanov_sasaki_mode(bg_pure, float(kv))
    norm_factor = AS_PLANCK / float(np.interp(math.log(K_PIVOT), np.log(k_dense), ps_pure_raw))
    ps_pure = ps_pure_raw * norm_factor
    pt_pure = pt_pure_raw * norm_factor
    ps_pure_scan = np.exp(np.interp(np.log(k_scan), np.log(k_dense), np.log(ps_pure)))
    pt_pure_scan = np.exp(np.interp(np.log(k_scan), np.log(k_dense), np.log(pt_pure)))

    cs_lnPs_p = CubicSpline(np.log(k_dense), np.log(ps_pure))
    cs_lnPt_p = CubicSpline(np.log(k_dense), np.log(pt_pure))
    ns_pure_ms = 1.0 + float(cs_lnPs_p.derivative(1)(math.log(K_PIVOT)))
    r_pure_ms = float(math.exp(cs_lnPt_p(math.log(K_PIVOT)) - cs_lnPs_p(math.log(K_PIVOT))))
    lb_realistic_sigma = r_pure_ms / LITEBIRD_MISSION_DELTA_R

    ps_pure_camb, pt_pure_camb = extrapolate_for_camb(k_dense, ps_pure, pt_pure, k_camb)
    print("[2/5] Running full relativistic CAMB for pure Starobinsky baseline...")
    cmb_pure = run_camb_with_primordial_table(k_camb, ps_pure_camb, pt_pure_camb)
    chi2_pure_low = compute_lowell_gamma_ll(cmb_pure["TT"], ell_max=29)
    lb_pure = compute_litebird_bb_snr(cmb_pure["BB_tensor"], cmb_pure["BB_lensing"])
    print(f"      Pure Starobinsky: n_s={ns_pure_ms:.5f}, r={r_pure_ms:.5f} | -2lnL(2..29)={chi2_pure_low:.2f} | "
          f"D2^TT={cmb_pure['TT'][2]:.1f} | LiteBIRD ideal={lb_pure['snr_total_2_200']:.2f}sig, realistic={lb_realistic_sigma:.2f}sig")

    # Microscopic spinodal-roll width mapping
    spinodal_map = [
        {"eta_m": eta, "lambda_plus": round(math.sqrt(2.25 + eta) - 1.5, 4), "w_N_roll": round(spinodal_roll_width_wN(eta), 4)}
        for eta in [3.0, 5.0, 6.0, 8.0, 10.0, 12.0, 16.0]
    ]

    script_sha = hashlib.sha256(SCRIPT_PATH.read_bytes()).hexdigest()[:16]
    results_dict = {
        "provenance": {
            "script_name": SCRIPT_PATH.name,
            "script_sha256_16": script_sha,
            "generated_utc": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
            "python_version": sys.version.split()[0],
            "numpy_version": np.__version__,
            "scipy_version": scipy.__version__,
            "camb_version": camb.__version__,
            "lowell_likelihood_note": "f_sky=0.86 Gamma/Wishart approximation on Planck 2018 PR3 Commander bandpowers (ell=2..29); not exact pixel-based Blackwell-Rao likelihood",
        },
        "constants": {
            "A1_SO10": A1_SO10,
            "A1_SM": A1_SM,
            "alpha_R_Starobinsky": ALPHA_R_STARO,
            "H_plateau_GeV": round(H_PLATEAU_GEV, 4),
            "H_min_SO10_GeV": round(H_MIN_SO10_GEV, 4),
            "N_star": N_STAR,
            "k_pivot_Mpc_inv": K_PIVOT,
            "litebird_mission_target_delta_r": LITEBIRD_MISSION_DELTA_R,
        },
        "microscopic_spinodal_width_mapping": spinodal_map,
        "pure_starobinsky": {
            "n_s_MS": round(ns_pure_ms, 5),
            "r_MS": round(r_pure_ms, 5),
            "lowell_TT_minus2lnL_2_29": round(chi2_pure_low, 3),
            "D2_TT_uK2": round(float(cmb_pure["TT"][2]), 2),
            "D220_TT_uK2": round(float(cmb_pure["TT"][220]), 2),
            "BB_tensor_ell2_uK2": round(float(cmb_pure["BB_tensor"][2]), 6),
            "BB_tensor_ell5_uK2": round(float(cmb_pure["BB_tensor"][5]), 6),
            "BB_tensor_ell80_uK2": round(float(cmb_pure["BB_tensor"][80]), 6),
            "litebird_snr_reio_2_10_ideal": round(lb_pure["snr_reio_2_10"], 3),
            "litebird_snr_reco_30_150_ideal": round(lb_pure["snr_reco_30_150"], 3),
            "litebird_snr_total_ideal": round(lb_pure["snr_total_2_200"], 3),
            "litebird_snr_realistic_mission_target": round(lb_realistic_sigma, 2),
        },
        "scenarios": {},
        "width_sensitivity_table": [],
        "scan_2d_Ntot_wN": {},
    }

    # 2. High-precision fiducial 4 benchmark scenarios (w_N = 0.50, eta_m = 10)
    scenarios = [
        ("SO10_g1p50_N7p30", 7.30, 1.50, 0.50),
        ("SO10_g1p75_N6p75", 6.75, 1.75, 0.50),
        ("SO10_g2p00_N6p20", 6.20, 2.00, 0.50),
        ("SO10_g1p50_N5p50", 5.50, 1.50, 0.50),
    ]
    scen_curves = {}
    print("[3/5] Running 4 fiducial w_N = 0.50 benchmarks (102 MS modes each)...")
    for name, N_sb_bef, gam, wid in scenarios:
        _, bg_so10, boost_analytic, eps_so10 = build_hj_so10_background(N_sb_bef, gam, wid)
        ps_s = np.zeros_like(k_dense)
        pt_s = np.zeros_like(k_dense)
        for i, kv in enumerate(k_dense):
            p_z, p_t = solve_mukhanov_sasaki_mode(bg_so10, float(kv))
            ps_s[i] = p_z * norm_factor
            pt_s[i] = p_t * norm_factor

        ps_c, pt_c = extrapolate_for_camb(k_dense, ps_s, pt_s, k_camb)
        cmb_s = run_camb_with_primordial_table(k_camb, ps_c, pt_c)
        chi2_low = compute_lowell_gamma_ll(cmb_s["TT"], ell_max=29)
        dchi2_low = chi2_low - chi2_pure_low
        lb_s = compute_litebird_bb_snr(cmb_s["BB_tensor"], cmb_s["BB_lensing"])

        rel_tt_30_2000 = np.abs(cmb_s["TT"][30:2001] - cmb_pure["TT"][30:2001]) / cmb_pure["TT"][30:2001]
        rel_tt_220_2000 = np.abs(cmb_s["TT"][220:2001] - cmb_pure["TT"][220:2001]) / cmb_pure["TT"][220:2001]
        rel_bb_80 = abs(cmb_s["BB_tensor"][80] - cmb_pure["BB_tensor"][80]) / cmb_pure["BB_tensor"][80]
        bb_ratio_ell2 = float(cmb_s["BB_tensor"][2] / cmb_pure["BB_tensor"][2])
        bb_ratio_ell5 = float(cmb_s["BB_tensor"][5] / cmb_pure["BB_tensor"][5])
        bb_ratio_mean_2_6 = float(np.mean(cmb_s["BB_tensor"][2:7] / cmb_pure["BB_tensor"][2:7]))
        bb_ratio_mean_2_10 = float(np.mean(cmb_s["BB_tensor"][2:11] / cmb_pure["BB_tensor"][2:11]))

        ps_ratio_arr = ps_s / ps_pure
        ps_ratio_1e5 = float(np.interp(math.log(1e-5), np.log(k_dense), ps_ratio_arr))
        pt_ratio_1e5 = float(np.interp(math.log(1e-5), np.log(k_dense), pt_s / pt_pure))
        i_dip = int(np.argmin(ps_ratio_arr))
        k_dip = float(k_dense[i_dip])
        ps_dip_min = float(ps_ratio_arr[i_dip])
        ps_peak_max = float(np.max(ps_ratio_arr))
        k_sb_mpc = float(bg_so10["cs_aH"](bg_so10["N_SB"]))

        rec = {
            "gamma_SB": gam,
            "width_N": wid,
            "N_SB_before_pivot": N_sb_bef,
            "N_tot_efolds": round(N_STAR + N_sb_bef, 2),
            "k_SB_Mpc_inv": round(k_sb_mpc, 6),
            "ell_SB_approx": round(k_sb_mpc * 13870.0, 2),
            "analytic_tensor_boost": round(boost_analytic, 4),
            "eps_pulse_peak": round(eps_so10, 4),
            "MS_Pzeta_dip_min_ratio": round(ps_dip_min, 5),
            "MS_Pzeta_dip_k_Mpc_inv": float(f"{k_dip:.3e}"),
            "MS_Pzeta_peak_max_ratio": round(ps_peak_max, 4),
            "MS_Pzeta_ratio_1e5": round(ps_ratio_1e5, 4),
            "MS_PT_ratio_1e5": round(pt_ratio_1e5, 4),
            "lowell_TT_minus2lnL_2_29": round(chi2_low, 3),
            "Delta_lowell_TT_minus2lnL": round(dchi2_low, 3),
            "Delta_AIC_3param": round(dchi2_low + 6.0, 3),
            "Planck_95CL_allowed": bool(dchi2_low <= 4.0),
            "D2_TT_uK2": round(float(cmb_s["TT"][2]), 2),
            "D2_TT_suppression_pct": round(100.0 * (1.0 - float(cmb_s["TT"][2] / cmb_pure["TT"][2])), 2),
            "max_rel_TT_shift_30_2000": float(f"{np.max(rel_tt_30_2000):.3e}"),
            "max_rel_TT_shift_220_2000": float(f"{np.max(rel_tt_220_2000):.3e}"),
            "rel_BB_shift_ell80": float(f"{rel_bb_80:.3e}"),
            "BB_boost_ell2": round(bb_ratio_ell2, 3),
            "BB_boost_ell5": round(bb_ratio_ell5, 3),
            "BB_boost_mean_2_6": round(bb_ratio_mean_2_6, 3),
            "BB_boost_mean_2_10": round(bb_ratio_mean_2_10, 3),
            "litebird_snr_reio_2_10_ideal": round(lb_s["snr_reio_2_10"], 3),
            "litebird_snr_total_ideal": round(lb_s["snr_total_2_200"], 3),
        }
        results_dict["scenarios"][name] = rec
        scen_curves[name] = {"ps": ps_s, "pt": pt_s, "cmb": cmb_s, "rec": rec}
        print(f"  [{name}] N_tot={rec['N_tot_efolds']:.2f} | d(-2lnL)={dchi2_low:+.2f} (dAIC={rec['Delta_AIC_3param']:+.2f}) | "
              f"P_z dip={ps_dip_min:.4f}@{k_dip:.1e}, 1e-5={ps_ratio_1e5:.3f} | max|dTT/TT|_220..2000={rec['max_rel_TT_shift_220_2000']:.2e}")

    # Acoustic-peak shift summaries (explicitly separating allowed vs all 4 benchmarks per D-391)
    allowed_shifts = [v["max_rel_TT_shift_220_2000"] for v in results_dict["scenarios"].values() if v["Planck_95CL_allowed"]]
    all_shifts = [v["max_rel_TT_shift_220_2000"] for v in results_dict["scenarios"].values()]
    results_dict["acoustic_peak_protection_summary"] = {
        "max_rel_TT_220_2000_planck_allowed": float(f"{max(allowed_shifts):.3e}"),
        "max_rel_TT_220_2000_all_4_incl_excluded": float(f"{max(all_shifts):.3e}"),
    }

    replot_only = "--replot-from-json" in sys.argv
    if replot_only and OUT_JSON.exists():
        print("[4/5] Reusing 2D (N_SB, w_N) scan from existing JSON (--replot-from-json)...")
        prev = json.loads(OUT_JSON.read_text(encoding="utf-8"))
        results_dict["width_sensitivity_table"] = prev["width_sensitivity_table"]
        s2d = prev["scan_2d_Ntot_wN"]
        w_grid = s2d["w_N_grid"]
        N_tot_grid = s2d["N_tot_grid"]
        N_tot_min_by_w = s2d["N_tot_min_95CL_by_wN"]
        dchi_2d = np.array([N_tot_min_by_w[f"{w:.2f}"]["Delta_minus2lnL_curve"] for w in w_grid], dtype=float)
        profile_min_035_100 = min(N_tot_min_by_w[f"{w:.2f}"]["N_tot_min_95CL"] for w in w_grid)
        suff_035_100 = max(N_tot_min_by_w[f"{w:.2f}"]["N_tot_min_95CL"] for w in w_grid)
        s2d.pop("unconditional_N_tot_min_95CL_wN_0p40_to_1p00", None)
        s2d.pop("unconditional_N_tot_min_95CL_wN_0p35_to_1p00", None)
        s2d["profile_lower_bound_N_tot_min_95CL_wN_0p35_to_1p00"] = round(profile_min_035_100, 2)
        s2d["sufficient_N_tot_min_95CL_wN_0p35_to_1p00"] = round(suff_035_100, 2)
        results_dict["scan_2d_Ntot_wN"] = s2d
    else:
        # 3. Exact 8-row width-sensitivity table (directly cross-checking w_N in {0.35, 0.50, 0.70, 1.00})
        print("[4/5] Computing 8-row transition-width sensitivity table & 2D (N_SB, w_N) Planck 95% CL scan...")

        def eval_scan_point(N_sb_bef: float, gam: float, wid: float):
            _, bg_s, _, _ = build_hj_so10_background(N_sb_bef, gam, wid)
            ps_v = np.zeros_like(k_scan)
            pt_v = np.zeros_like(k_scan)
            for i, kv in enumerate(k_scan):
                pz, pt = solve_mukhanov_sasaki_mode(bg_s, float(kv), rtol=1e-7, atol=1e-10)
                ps_v[i] = pz * norm_factor
                pt_v[i] = pt * norm_factor
            ps_c, pt_c = extrapolate_for_camb(k_scan, ps_v, pt_v, k_camb)
            cmb_s = run_camb_with_primordial_table(k_camb, ps_c, pt_c)
            dchi = compute_lowell_gamma_ll(cmb_s["TT"], ell_max=29) - chi2_pure_low
            rat_s = ps_v / ps_pure_scan
            return {
                "Delta_minus2lnL": round(dchi, 2),
                "Delta_AIC_3param": round(dchi + 6.0, 2),
                "D2_TT_uK2": round(float(cmb_s["TT"][2]), 1),
                "max_Pzeta_ratio": round(float(np.max(rat_s)), 3),
                "min_Pzeta_ratio": round(float(np.min(rat_s)), 4),
                "BB_boost_ell2": round(float(cmb_s["BB_tensor"][2] / cmb_pure["BB_tensor"][2]), 3),
            }

        for gam_s, Nsb_s in [(1.50, 7.30), (1.75, 6.75)]:
            for wid_s in [0.35, 0.50, 0.70, 1.00]:
                ev = eval_scan_point(Nsb_s, gam_s, wid_s)
                row = {"gamma_SB": gam_s, "N_SB": Nsb_s, "N_tot": round(N_STAR + Nsb_s, 2), "w_N": wid_s, **ev}
                results_dict["width_sensitivity_table"].append(row)
                print(f"    [Sens] gam={gam_s:.2f} N_tot={row['N_tot']:.2f} w_N={wid_s:.2f} -> "
                      f"d(-2lnL)={row['Delta_minus2lnL']:+7.2f} | max(P_z/P_p)={row['max_Pzeta_ratio']:6.2f} | D2={row['D2_TT_uK2']:6.1f}")

        # 4. Full 2D (N_SB, w_N) grid at fiducial gamma_SB = 1.75 (7 widths x 9 N_SB = 63 exact CAMB evaluations)
        w_grid = [0.35, 0.40, 0.50, 0.60, 0.70, 0.85, 1.00]
        N_sb_grid = [5.50, 6.20, 6.75, 7.30, 8.00, 8.80, 9.80, 10.80, 12.00]
        N_tot_grid = [round(N_STAR + x, 2) for x in N_sb_grid]
        dchi_2d = np.zeros((len(w_grid), len(N_sb_grid)), dtype=float)
        N_tot_min_by_w = {}

        for iw, wv in enumerate(w_grid):
            for jn, nsb in enumerate(N_sb_grid):
                ev = eval_scan_point(nsb, 1.75, wv)
                dchi_2d[iw, jn] = ev["Delta_minus2lnL"]
            row_d = dchi_2d[iw, :]
            N_bound = N_tot_grid[0]
            for jn in range(len(N_sb_grid) - 1, 0, -1):
                if row_d[jn] <= 4.0 and row_d[jn - 1] > 4.0:
                    frac = (4.0 - row_d[jn]) / max(row_d[jn - 1] - row_d[jn], 1e-12)
                    N_bound = N_tot_grid[jn] - frac * (N_tot_grid[jn] - N_tot_grid[jn - 1])
                    break
            else:
                if row_d[-1] > 4.0:
                    N_bound = N_tot_grid[-1]
            N_tot_min_by_w[f"{wv:.2f}"] = {
                "w_N": wv,
                "N_tot_min_95CL": round(float(N_bound), 2),
                "N_SB_min_95CL": round(float(N_bound - N_STAR), 2),
                "min_Delta_minus2lnL": round(float(np.min(row_d)), 2),
                "Delta_minus2lnL_curve": [round(float(x), 2) for x in row_d],
            }
            print(f"    [2D Scan w_N={wv:.2f}] N_tot_min(95% CL, d(-2lnL)=+4) = {N_bound:.2f} | "
                  f"min d(-2lnL) = {np.min(row_d):+.2f} | curve={[round(float(x), 1) for x in row_d]}")

        suff_035_100 = max(N_tot_min_by_w[f"{w:.2f}"]["N_tot_min_95CL"] for w in w_grid)
        profile_min_035_100 = min(N_tot_min_by_w[f"{w:.2f}"]["N_tot_min_95CL"] for w in w_grid)
        results_dict["scan_2d_Ntot_wN"] = {
            "gamma_SB_fixed": 1.75,
            "w_N_grid": w_grid,
            "N_SB_grid": N_sb_grid,
            "N_tot_grid": N_tot_grid,
            "N_tot_min_95CL_by_wN": N_tot_min_by_w,
            "profile_lower_bound_N_tot_min_95CL_wN_0p35_to_1p00": round(profile_min_035_100, 2),
            "sufficient_N_tot_min_95CL_wN_0p35_to_1p00": round(suff_035_100, 2),
        }

    OUT_JSON.write_text(json.dumps(results_dict, indent=2), encoding="utf-8")
    print(f"\n[5/5] Saved JSON -> {OUT_JSON}")

    # ==========================================================================
    # Publication-Grade 4-Panel Figure (300 dpi)
    # ==========================================================================
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 9.3,
        "axes.titlesize": 10.2, "axes.labelsize": 9.3,
        "legend.fontsize": 7.5, "xtick.labelsize": 8.4, "ytick.labelsize": 8.4,
    })
    fig, axes = plt.subplots(2, 2, figsize=(12.6, 8.8), dpi=300)
    colors = {
        "SO10_g1p50_N7p30": "#1E8449",
        "SO10_g1p75_N6p75": "#1F618D",
        "SO10_g2p00_N6p20": "#D68910",
        "SO10_g1p50_N5p50": "#C0392B",
    }
    short_lbl = {
        "SO10_g1p50_N7p30": r"$N_{\mathrm{tot}}=62.3$ ($1.50\,H_{\min}$)",
        "SO10_g1p75_N6p75": r"$N_{\mathrm{tot}}=61.8$ ($1.75\,H_{\min}$)",
        "SO10_g2p00_N6p20": r"$N_{\mathrm{tot}}=61.2$ ($2.00\,H_{\min}$)",
        "SO10_g1p50_N5p50": r"$N_{\mathrm{tot}}=60.5$ ($1.50\,H_{\min}$, excl.)",
    }

    # Panel (a): Exact Mukhanov-Sasaki Primordial Ratios (fixed D-391 caption!)
    ax = axes[0, 0]
    ax.axhline(1.0, color="#444444", ls="--", lw=1.1, label="Pure Starobinsky ($N_*=55$)")
    for name, c in colors.items():
        ax.semilogx(k_dense, scen_curves[name]["pt"] / pt_pure, color=c, lw=2.0, ls="-", label=short_lbl[name] + r" [$P_T$]")
        ax.semilogx(k_dense, scen_curves[name]["ps"] / ps_pure, color=c, lw=1.5, ls=":")
    ax.axvline(K_PIVOT, color="#7F8C8D", ls="-.", lw=0.9)
    ax.text(K_PIVOT * 0.80, 2.02, r"$k_* = 0.05\,\mathrm{Mpc}^{-1}$", ha="right", fontsize=8, color="#555555")
    ax.text(3.2e-4, 1.56, "Solid: tensor $P_T/P_T^{\\mathrm{pure}}$\nDotted: scalar $P_\\zeta/P_\\zeta^{\\mathrm{pure}}$\n(oscillatory dip + far-IR bounce)",
            fontsize=7.6, color="#333333", linespacing=1.30)
    ax.set_xlim(5e-6, 0.2)
    ax.set_ylim(0.0, 2.30)
    ax.set_xlabel(r"Comoving wavenumber $k\;[\mathrm{Mpc}^{-1}]$")
    ax.set_ylabel(r"Exact Mukhanov–Sasaki ratio to pure Starobinsky")
    ax.set_title(r"(a) Exact Mukhanov–Sasaki Transfer ($w_N=0.50$, $\eta_m=10$)")
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(loc="lower right", frameon=True, framealpha=0.9, fontsize=7.2)

    # Panel (b): Low-ell TT vs Planck 2018 Commander PR3 (ell = 2..29)
    ax = axes[0, 1]
    ells_lo = np.arange(2, 30)
    cv_1sig = cmb_pure["TT"][ells_lo] * np.sqrt(2.0 / ((2.0 * ells_lo + 1.0) * 0.86))
    ax.fill_between(ells_lo, np.maximum(0.0, cmb_pure["TT"][ells_lo] - cv_1sig),
                    cmb_pure["TT"][ells_lo] + cv_1sig, color="#D5D8DC", alpha=0.55, label=r"Pure Starobinsky $\pm 1\sigma_{\mathrm{CV}}$")
    ax.plot(ells_lo, cmb_pure["TT"][ells_lo], color="#2C3E50", ls="--", lw=1.6, label="Pure Starobinsky (CAMB)")
    for name, c in colors.items():
        dchi = scen_curves[name]["rec"]["Delta_lowell_TT_minus2lnL"]
        ax.plot(ells_lo, scen_curves[name]["cmb"]["TT"][ells_lo], color=c, lw=1.8,
                label=f"{short_lbl[name]} ($\\Delta(-2\\ln\\mathcal{{L}})={dchi:+.2f}$)")
    ax.scatter(PLANCK18_LOWELL_L, PLANCK18_LOWELL_DL, s=22, color="#111111", zorder=5, label="Planck 2018 PR3 Commander")
    ax.set_xlim(1.5, 29.5)
    ax.set_ylim(0.0, 1850.0)
    ax.set_xlabel(r"Multipole $\ell$")
    ax.set_ylabel(r"$D_\ell^{TT}\;[\mu\mathrm{K}^2]$")
    ax.set_title(r"(b) Low-$\ell$ TT vs. Planck 2018 ($w_N=0.50$, $f_{\mathrm{sky}}=0.86$ Gamma $\mathcal{L}$)")
    ax.grid(True, alpha=0.25)
    ax.legend(loc="upper right", frameon=True, framealpha=0.9, fontsize=6.9)

    # Panel (c): NEW 2D (N_tot, w_N) Planck 95% CL Exclusion & Sensitivity Map (D-388!)
    ax = axes[1, 0]
    NT_m, WN_m = np.meshgrid(N_tot_grid, w_grid)
    Z_plot = np.log10(np.clip(dchi_2d + 2.0, 0.5, 1e4))
    cf = ax.contourf(NT_m, WN_m, Z_plot, levels=18, cmap="RdYlGn_r", alpha=0.82)
    # Exact 95% CL boundary curve N_tot_min(w_N) where Delta(-2lnL) = +4.0
    n_b_curve = [N_tot_min_by_w[f"{w:.2f}"]["N_tot_min_95CL"] for w in w_grid]
    prof_min = min(n_b_curve)
    ax.plot(n_b_curve, w_grid, color="#111111", lw=2.4, marker="o", ms=4.5,
            label=r"Planck 95% CL boundary $\Delta(-2\ln\mathcal{L}) = +4.0$")
    ax.axvline(prof_min, color="#145A32", ls="-.", lw=1.4,
               label=rf"Profile lower bound: $N_{{\mathrm{{tot}}}}\geq {prof_min:.2f}$")
    ax.axvline(suff_035_100, color="#1B4F72", ls="--", lw=1.6,
               label=rf"Sufficient $\forall\,w_N\in[0.35,1.0]$: $N_{{\mathrm{{tot}}}}\geq {suff_035_100:.2f}$")
    ax.axhline(1.0 / 3.0, color="#922B21", ls=":", lw=1.3, label=r"USR wall $w_N = 1/3$ ($\min\epsilon_2 = -6$)")
    ax.text(65.3, 0.88, "Planck\nallowed", fontsize=8.5, fontweight="bold", color="#145A32", ha="center",
            bbox=dict(boxstyle="round,pad=0.25", fc="white", alpha=0.82, ec="none"))
    ax.text(61.1, 0.88, "Excluded\n(low-$\\ell$ TT)", fontsize=8.3, fontweight="bold", color="#78281F", ha="center",
            bbox=dict(boxstyle="round,pad=0.25", fc="white", alpha=0.82, ec="none"))
    ax.set_xlim(60.5, 67.0)
    ax.set_ylim(0.31, 1.03)
    ax.set_xlabel(r"Total inflationary $e$-folds $N_{\mathrm{tot}} = 55 + N_{\mathrm{SB}}$")
    ax.set_ylabel(r"Transition width $w_N = (\sqrt{9/4+\eta_m}-3/2)^{-1}$")
    ax.set_title(r"(c) 2D $(N_{\mathrm{tot}}, w_N)$ Planck 95% CL Exclusion Map ($\gamma_{\mathrm{SB}}=1.75$)")
    ax.grid(True, alpha=0.25)
    ax.legend(loc="lower right", frameon=True, framealpha=0.92, fontsize=7.0)

    # Panel (d): Primordial B-Mode Reionization Bump vs LiteBIRD (D-390 dual realism!)
    ax = axes[1, 1]
    ells_bb = np.arange(2, 160)
    ax.loglog(ells_bb, cmb_pure["BB_lensing"][ells_bb], color="#95A5A6", ls=":", lw=1.4, label="Weak-lensing $B$-modes (CAMB)")
    ax.loglog(lb_pure["ells"][: len(ells_bb)], lb_pure["nl_dl_arr"][: len(ells_bb)], color="#7D3C98", ls="-.", lw=1.3,
              label=r"LiteBIRD raw noise ($2.16\,\mu\mathrm{K}'$, no FG)")
    ax.loglog(ells_bb, cmb_pure["BB_tensor"][ells_bb], color="#2C3E50", ls="--", lw=1.7,
              label=rf"Pure Starobinsky ($r={r_pure_ms:.5f}$, mission $\sim{lb_realistic_sigma:.2f}\sigma$)")
    for name, c in colors.items():
        b2 = scen_curves[name]["rec"]["BB_boost_ell2"]
        ax.loglog(ells_bb, scen_curves[name]["cmb"]["BB_tensor"][ells_bb], color=c, lw=1.9,
                  label=f"{short_lbl[name]} ($\\ell=2$: {b2:.2f}$\\times$)")
    ax.axvspan(2, 10, color="#FEF9E7", alpha=0.7, zorder=0)
    ax.text(3.8, 1.8e-5, "Reionization\n$B$-bump", fontsize=7.8, color="#7D6608", ha="center")
    ax.text(50, 2.2e-3, f"Recombination bump\n(TT shift $\\leq {max(allowed_shifts):.1e}$)", fontsize=7.6, color="#2C3E50", ha="center",
            bbox=dict(boxstyle="round,pad=0.22", fc="white", alpha=0.85, ec="#CCCCCC"))
    ax.set_xlim(2, 155)
    ax.set_ylim(1e-5, 2e-2)
    ax.set_xlabel(r"Multipole $\ell$")
    ax.set_ylabel(r"$D_\ell^{BB}\;[\mu\mathrm{K}^2]$")
    ax.set_title(r"(d) Primordial $B$-Modes vs. LiteBIRD (Mission $\delta r \lesssim 10^{-3} \Rightarrow 3.6\sigma$)")
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(loc="lower right", frameon=True, framealpha=0.92, fontsize=6.8)

    fig.suptitle(
        r"Pre-Inflationary $SO(10)\to\mathrm{SM}$ Transition: Exact Mukhanov–Sasaki + CAMB 2D $(N_{\mathrm{tot}}, w_N)$ Audit",
        fontsize=11.6, fontweight="bold", y=0.985,
    )
    plt.tight_layout(rect=[0.0, 0.0, 1.0, 0.96])
    fig.savefig(OUT_FIG, dpi=300)
    plt.close(fig)
    print(f"Saved 300-dpi figure -> {OUT_FIG}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
