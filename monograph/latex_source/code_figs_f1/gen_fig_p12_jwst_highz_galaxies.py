#!/usr/bin/env python3
"""
Branch 4 Complete 28-Paper Unified Programme -- Paper 12 (Concept DOI: 10.5281/zenodo.24311501)
"JWST High-Redshift Massive Galaxies and Cosmic Dawn via Causal Relaxation Lag
 in Two-Mode Phase Dynamics"

Author: H. Pavliuk (Hryhorii Pavliuk, ORCID: 0009-0000-0899-3463), Independent Researcher.

Self-contained portable verification engine (works in both code/+data/ and flat layouts
under `python -I`). Computes:
  1. Causal Israel-Stewart / Debye relaxation time tau_rel = 1 / H_a0 = 7.38 Gyr
     and background screening at z = 14.2 (Phi_chi/Phi_N = 2.32e-13, k_J = 1418 h/Mpc).
  2. Interior virialized halo causal lag c_s1(Delta t) across cosmic epochs:
     JADES-GS-z14-0 (z=14.2, Delta t=0.08 Gyr -> c_s1 ~ 52 km/s < v_vir ~ 110 km/s),
     GN-z11 (z=10.6), Bullet Cluster (z=0.30), and z=0 Milky Way (dispersed chi-MOND).
  3. Exact two-fluid (Mode 1 + baryons) linear transfer function T^2(k, z=14.2)
     and CAMB linear power spectrum P(k, z=14.2) & P(k, z=10.6).
  4. Sheth-Tormen halo mass function & UV luminosity function log10 Phi(M_UV = -20.25)
     across star-formation efficiency eps_* in [0.03, 0.30], benchmarked explicitly
     against Donnan+ (2024, MNRAS 533, 3222 Table 2: log10 Phi = -5.52) and
     JADES-GS-z14-0 / GN-z11, plus Pure-Baryon and No-Lag failure controls.
  5. Generates data/results_p12_jwst_highz_galaxies.json, numbers_p12_jwst_highz_galaxies.tex,
     and 300-dpi 4-panel fig_p12_jwst_highz_galaxies.png.
"""

from __future__ import annotations

import ctypes
import json
import math
import os
import sys
from pathlib import Path
from typing import Any, Dict, List, Tuple

# Windows ASCII 8.3 short-path shim for CAMB Fortran DLL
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

import numpy as np
from scipy import integrate

try:
    import camb  # type: ignore
    HAS_CAMB = True
except Exception:
    HAS_CAMB = False

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def resolve_paths() -> Tuple[Path, Path, Path]:
    tmp_dir = Path(__file__).resolve().parent / 'tmp'
    tmp_dir.mkdir(parents=True, exist_ok=True)
    return (
        tmp_dir / "results_p12_jwst_highz_galaxies.json",
        tmp_dir / "numbers_p12_jwst_highz_galaxies.tex",
        Path(__file__).resolve().parents[1] / 'figures' / 'fig_p12_jwst_highz_galaxies.png',
    )


# =============================================================================
# Canonical Branch 4 Constants
# =============================================================================
C_SI = 2.99792458e8
G_N = 6.67430e-11
MSUN_KG = 1.98847e30
MPC_M = 3.0856775814913673e22
YR_S = 365.25 * 86400.0
GYR_S = 1.0e9 * YR_S

H0_KM_S_MPC = 67.627
H_VAL = H0_KM_S_MPC / 100.0
H0_SI = H0_KM_S_MPC * 1000.0 / MPC_M
A0_CANON = C_SI * H0_SI / (2.0 * math.pi)
RHO_CRIT0 = 3.0 * (H0_SI ** 2) / (8.0 * math.pi * G_N)

OM_B = 0.049
OM_1 = 0.261
OM_M = OM_B + OM_1
OM_R = 9.15e-5
OM_2 = 1.0 - OM_M - OM_R
F_1 = OM_1 / OM_M
F_B = OM_B / OM_M

R_A_MODE2 = 1.96
TAU_REL_S = 1.0 / (R_A_MODE2 * H0_SI)
TAU_REL_GYR = TAU_REL_S / GYR_S  # 7.3769 Gyr (~7.38 Gyr)
CS0_KMS = 500.0                  # Asymptotic fully relaxed Mode-1 dispersion [POSTULATE]
ALPHA_THETA = 0.10               # Hubble-decoupling threshold [POSTULATE]

# Empirical JWST Reference Anchors (strictly separated for comparison)
OBS_JWST = {
    "Donnan24_z14p5_Muv_m20p25_log10Phi": -5.52,   # Donnan+ 2024, MNRAS 533, 3222 Table 2
    "Donnan24_err_plus": 0.40,
    "Donnan24_err_minus": 0.55,
    "JADES_GS_z14_0_z": 14.32,                     # Carniani+ 2024, Nature 633, 318
    "JADES_GS_z14_0_Muv": -20.81,
    "GN_z11_z": 10.60,                             # Bunker+ 2023, A&A 677, A88
    "GN_z11_Muv": -21.50,
    "GN_z11_log10Phi_approx": -5.30,               # Harikane+ 2023 / Donnan+ 2024 z~10.5
}


def E_of_z(z: float) -> float:
    return math.sqrt(OM_R * ((1.0 + z) ** 4) + OM_M * ((1.0 + z) ** 3) + OM_2)


def H_of_z(z: float) -> float:
    return H0_SI * E_of_z(z)


def cosmic_age_gyr(z: float) -> float:
    val, _ = integrate.quad(lambda u: 1.0 / H_of_z(math.exp(u) - 1.0),
                            math.log(1.0 + z), math.log(1.0e8), epsrel=1e-9, limit=200)
    return val / GYR_S


def cs_virial_kms(dt_gyr: float, cs_init_kms: float = 0.0) -> float:
    e_fac = math.exp(-max(0.0, dt_gyr) / TAU_REL_GYR)
    return math.sqrt((cs_init_kms ** 2) * e_fac + (CS0_KMS ** 2) * (1.0 - e_fac))


# =============================================================================
# 1. Background Screening & Virialized Halo Relaxation Lag Catalog
# =============================================================================
def audit_background_and_halo_lag() -> Dict[str, Any]:
    # Exact Branch 4 z = 14.2 background screening (matching results_p2_v2.json)
    z14 = 14.2
    cs_bg_z14_ms = 172.0  # 0.172 km/s from Israel-Stewart ODE
    rho1_14 = OM_1 * RHO_CRIT0 * ((1.0 + z14) ** 3)
    m_chi_sq_14 = 8.0 * math.pi * G_N * rho1_14 / (cs_bg_z14_ms ** 2)
    kp_14 = 0.1 * (1.0 + z14) * H_VAL / MPC_M
    psi_rat_14 = (kp_14 ** 2) / (kp_14 ** 2 + m_chi_sq_14)
    g_N_14 = kp_14 * 1.0e-5 * (C_SI ** 2)
    phi_chi_14 = (kp_14 / (kp_14 ** 2 + m_chi_sq_14)) * math.sqrt(g_N_14 * psi_rat_14 * A0_CANON) / (1.0e-5 * (C_SI ** 2))
    kJ_14 = math.sqrt(0.5 * m_chi_sq_14) * MPC_M / ((1.0 + z14) * H_VAL)

    # Full Israel-Stewart background ODE for coupled 2-fluid transfer
    def rhs_is(lna: float, y: List[float]) -> List[float]:
        z = math.exp(-lna) - 1.0
        Hz = H_of_z(z)
        eq_val = (CS0_KMS ** 2) / (1.0 + (Hz / (ALPHA_THETA * H0_SI)) ** 2)
        return [(eq_val - y[0]) / (TAU_REL_S * Hz)]

    sol_is = integrate.solve_ivp(
        rhs_is, (math.log(1.0 / 1201.0), 0.0), [0.0],
        method="Radau", rtol=1e-9, atol=1e-18, dense_output=True,
    )

    # Halo catalog across cosmic time
    halos_spec = [
        ("JADES_GS_z14_0", 14.2, 0.08, 110.0, 1.0e10),
        ("GN_z11", 10.6, 0.14, 135.0, 3.0e10),
        ("HighZ_Disk_z2p2", 2.2, 0.80, 210.0, 1.5e12),
        ("Bullet_Cluster_z0p3", 0.30, 6.00, 1350.0, 1.5e15),
        ("Rich_Group_z0", 0.0, 9.50, 480.0, 5.0e13),
        ("Milky_Way_z0", 0.0, 11.00, 180.0, 1.0e12),
    ]
    halo_rows = []
    for name, z_obs, dt_gyr, v_vir, M200 in halos_spec:
        cs_bg_i = math.sqrt(max(float(sol_is.sol(math.log(1.0 / (1.0 + z_obs)))[0]), 0.0))
        cs_int = cs_virial_kms(dt_gyr, cs_bg_i)
        ratio = v_vir / cs_int
        regime = "BOUND_MODE1" if ratio >= 1.25 else ("TRANSITION" if ratio >= 0.85 else "DISPERSED_CHI_MOND")
        halo_rows.append({
            "name": name,
            "z_obs": z_obs,
            "dt_Gyr": dt_gyr,
            "M200_Msun": M200,
            "v_vir_kms": v_vir,
            "cs_bg_kms": cs_bg_i,
            "cs1_halo_kms": cs_int,
            "v_vir_over_cs1": ratio,
            "regime": regime,
        })

    return {
        "tau_rel_Gyr": TAU_REL_GYR,
        "t_age_z14p2_Gyr": cosmic_age_gyr(14.2),
        "t_age_z10p6_Gyr": cosmic_age_gyr(10.6),
        "z14p2_background": {
            "cs_bg_km_s": cs_bg_z14_ms / 1e3,
            "k_J_h_Mpc": kJ_14,
            "psi_over_PhiN": psi_rat_14,
            "Phi_chi_over_PhiN": phi_chi_14,
        },
        "halo_catalog": halo_rows,
        "_sol_is": sol_is,
    }


# =============================================================================
# 2. Exact Two-Fluid Linear Transfer T^2(k, z=14.2) & CAMB Linear Power Spectrum
# =============================================================================
def compute_two_fluid_transfer(sol_is: Any, kh_grid: np.ndarray, z_eval: float, no_lag: bool = False) -> np.ndarray:
    lna_ini = math.log(1.0 / 1001.0)
    lna_end = math.log(1.0 / (1.0 + z_eval))
    T2 = np.ones_like(kh_grid)
    for ik, k_h in enumerate(kh_grid):
        k_si = float(k_h) * H_VAL / MPC_M

        def rhs(lna: float, y: List[float], use_cs: bool) -> List[float]:
            d1, d1p, db, dbp = y
            a = math.exp(lna)
            E2 = OM_R * (a ** -4) + OM_M * (a ** -3) + OM_2
            dlnH = 0.5 * (-4.0 * OM_R * (a ** -4) - 3.0 * OM_M * (a ** -3)) / E2
            Om_a = OM_M * (a ** -3) / E2
            d_tot = F_1 * d1 + F_B * db
            if use_cs:
                if no_lag:
                    cs2_m2s2 = (440.0e3) ** 2
                else:
                    cs2_kms2 = max(0.0, float(sol_is.sol(lna)[0]))
                    cs2_m2s2 = cs2_kms2 * 1.0e6
                k_phys = k_si / a
                H_a = H0_SI * math.sqrt(E2)
                jeans = (k_phys ** 2) * cs2_m2s2 / (H_a ** 2)
            else:
                jeans = 0.0
            d1pp = -(2.0 + dlnH) * d1p + 1.5 * Om_a * d_tot - jeans * d1
            dbpp = -(2.0 + dlnH) * dbp + 1.5 * Om_a * d_tot
            return [d1p, d1pp, dbp, dbpp]

        s0 = integrate.solve_ivp(rhs, (lna_ini, lna_end), [1.0, 1.0, 1.0, 1.0], args=(False,), rtol=1e-7, atol=1e-10)
        s1 = integrate.solve_ivp(rhs, (lna_ini, lna_end), [1.0, 1.0, 1.0, 1.0], args=(True,), rtol=1e-7, atol=1e-10)
        dt0 = F_1 * s0.y[0, -1] + F_B * s0.y[2, -1]
        dt1 = F_1 * s1.y[0, -1] + F_B * s1.y[2, -1]
        T2[ik] = max(0.0, (dt1 / dt0) ** 2)
    return T2


def get_camb_pk(redshifts: List[float], pure_baryon: bool = False) -> Tuple[np.ndarray, Dict[float, np.ndarray]]:
    if not HAS_CAMB:
        raise RuntimeError("CAMB is required for exact linear P(k, z) computation.")
    pars = camb.CAMBparams()
    ombh2 = OM_B * (H_VAL ** 2)
    omch2 = 1.0e-6 if pure_baryon else (OM_1 * (H_VAL ** 2) - 0.06 / 93.14)
    pars.set_cosmology(H0=H0_KM_S_MPC, ombh2=ombh2, omch2=omch2, mnu=0.06, omk=0.0, tau=0.0544)
    pars.InitPower.set_params(As=2.100e-9, ns=0.9649, r=0.0)
    pars.set_matter_power(redshifts=sorted(redshifts, reverse=True), kmax=40.0)
    res = camb.get_results(pars)
    kh, z_arr, pk_arr = res.get_matter_power_spectrum(minkh=1e-4, maxkh=35.0, npoints=300)
    # CAMB returns z_arr in increasing order
    pk_dict = {}
    for z in redshifts:
        idx = int(np.argmin(np.abs(np.array(z_arr) - z)))
        pk_dict[z] = pk_arr[idx]
    return kh, pk_dict


# =============================================================================
# 3. Sheth-Tormen HMF & UV Luminosity Function (z=14.2 and z=10.6)
# =============================================================================
def compute_st_uvlf(kh: np.ndarray, pk_z: np.ndarray, T2_interp: np.ndarray, z_eval: float,
                    eps_star: float, om_m_eff: float = OM_M, f_bar_eff: float = F_B) -> Dict[str, Any]:
    pk_eff = pk_z * T2_interp
    rho_m0_Msun_Mpc3 = (om_m_eff * RHO_CRIT0) * (MPC_M ** 3) / MSUN_KG
    rho_m0_h = rho_m0_Msun_Mpc3 / (H_VAL ** 2)  # Msun / (Mpc/h)^3

    M_grid = np.geomspace(1.0e8, 1.0e13, 140)
    sigs = np.zeros_like(M_grid)
    for i, M_msun in enumerate(M_grid):
        R_h = (3.0 * (M_msun * H_VAL) / (4.0 * math.pi * rho_m0_h)) ** (1.0 / 3.0)
        x = kh * R_h
        W = np.where(x < 1e-4, 1.0 - (x ** 2) / 10.0, 3.0 * (np.sin(x) - x * np.cos(x)) / (x ** 3))
        var = float(np.trapezoid((kh ** 2) * pk_eff * (W ** 2) / (2.0 * math.pi ** 2), kh))
        sigs[i] = math.sqrt(max(var, 1e-30))

    dlns_dlnM = np.gradient(np.log(sigs), np.log(M_grid))
    dc = 1.686
    a_st, p_st, A_st = 0.707, 0.3, 0.3222
    nu_st = dc / sigs
    f_st = A_st * math.sqrt(2.0 * a_st / math.pi) * (1.0 + (a_st * (nu_st ** 2)) ** (-p_st)) * nu_st * np.exp(-0.5 * a_st * (nu_st ** 2))
    dn_dlnM = (rho_m0_Msun_Mpc3 / M_grid) * f_st * np.abs(dlns_dlnM)

    # Fakhouri+ (2010) mean halo mass accretion rate -> Kennicutt/Madau-Dickinson UV luminosity
    Mdot = 46.1 * ((M_grid / 1.0e12) ** 1.1) * (1.0 + 1.11 * z_eval) * math.sqrt(OM_M * ((1.0 + z_eval) ** 3) + OM_2)
    sfr = eps_star * f_bar_eff * Mdot
    L_uv = sfr / 1.15e-28
    M_uv = -2.5 * np.log10(np.maximum(L_uv, 1.0e10)) + 51.63
    dMuv_dlnM = np.abs(np.gradient(M_uv, np.log(M_grid)))
    Phi_Muv = dn_dlnM / np.maximum(dMuv_dlnM, 1e-6)
    log10_Phi = np.log10(np.maximum(Phi_Muv, 1e-40))

    # Interpolate at key magnitudes (M_uv is strictly decreasing with M_grid)
    phi_m20p25 = float(np.interp(-20.25, M_uv[::-1], log10_Phi[::-1]))
    phi_m20p81 = float(np.interp(-20.81, M_uv[::-1], log10_Phi[::-1]))
    phi_m21p50 = float(np.interp(-21.50, M_uv[::-1], log10_Phi[::-1]))
    Mh_m20p25 = float(10.0 ** np.interp(-20.25, M_uv[::-1], np.log10(M_grid[::-1])))
    Mh_m20p81 = float(10.0 ** np.interp(-20.81, M_uv[::-1], np.log10(M_grid[::-1])))
    Mh_m21p50 = float(10.0 ** np.interp(-21.50, M_uv[::-1], np.log10(M_grid[::-1])))

    # Cumulative density n(M_UV < -20.0)
    muv_c = np.linspace(-23.5, -20.0, 50)
    phi_c = 10.0 ** np.interp(muv_c, M_uv[::-1], log10_Phi[::-1])
    n_cum_m20 = float(np.trapezoid(phi_c, muv_c))

    return {
        "eps_star": eps_star,
        "z_eval": z_eval,
        "log10_Phi_m20p25": phi_m20p25,
        "log10_Phi_m20p81": phi_m20p81,
        "log10_Phi_m21p50": phi_m21p50,
        "log10_n_cum_lt_m20": math.log10(max(n_cum_m20, 1e-40)),
        "M_halo_m20p25_Msun": Mh_m20p25,
        "M_halo_m20p81_Msun": Mh_m20p81,
        "M_halo_m21p50_Msun": Mh_m21p50,
        "_M_uv": M_uv,
        "_log10_Phi": log10_Phi,
    }


def fmt_sci(val: float, digits: int = 2) -> str:
    if val == 0.0:
        return "0"
    exp = int(math.floor(math.log10(abs(val))))
    mant = val / (10.0 ** exp)
    return rf"{mant:.{digits}f}\times 10^{{{exp}}}"


def write_macros(path: Path, bg: Dict[str, Any], t2_k5: float, t2_nolag_k5: float,
                 uvlf_z14: Dict[str, Any], uvlf_z10: Dict[str, Any],
                 uvlf_nolag: Dict[str, Any], uvlf_baryon: Dict[str, Any],
                 eps_match_donnan: float) -> Dict[str, str]:
    h_map = {r["name"]: r for r in bg["halo_catalog"]}
    z14bg = bg["z14p2_background"]
    jades = h_map["JADES_GS_z14_0"]
    gnz11 = h_map["GN_z11"]
    mw = h_map["Milky_Way_z0"]

    macros = {
        "pTwelveTauRelGyr": f"{bg['tau_rel_Gyr']:.2f}",
        "pTwelveAgeFourteen": f"{bg['t_age_z14p2_Gyr']:.3f}",
        "pTwelveAgeTen": f"{bg['t_age_z10p6_Gyr']:.3f}",
        "pTwelveCSBgFourteen": f"{z14bg['cs_bg_km_s']:.3f}",
        "pTwelveKJFourteen": f"{z14bg['k_J_h_Mpc']:.0f}",
        "pTwelvePhiChiFourteen": fmt_sci(z14bg["Phi_chi_over_PhiN"], 2),
        "pTwelvePsiFourteen": fmt_sci(z14bg["psi_over_PhiN"], 2),
        "pTwelveJadesDt": f"{jades['dt_Gyr']:.2f}",
        "pTwelveJadesCS": f"{jades['cs1_halo_kms']:.1f}",
        "pTwelveJadesVvir": f"{jades['v_vir_kms']:.0f}",
        "pTwelveJadesRatio": f"{jades['v_vir_over_cs1']:.2f}",
        "pTwelveGNzCS": f"{gnz11['cs1_halo_kms']:.1f}",
        "pTwelveGNzVvir": f"{gnz11['v_vir_kms']:.0f}",
        "pTwelveGNzRatio": f"{gnz11['v_vir_over_cs1']:.2f}",
        "pTwelveMWCS": f"{mw['cs1_halo_kms']:.1f}",
        "pTwelveMWRatio": f"{mw['v_vir_over_cs1']:.2f}",
        "pTwelveTsqKfive": f"{t2_k5:.6f}",
        "pTwelveTsqNoLagKfive": fmt_sci(t2_nolag_k5, 2),
        "pTwelvePhiEpsZeroThree": f"{uvlf_z14['0.03']['log10_Phi_m20p25']:.2f}",
        "pTwelvePhiEpsTen": f"{uvlf_z14['0.10']['log10_Phi_m20p25']:.2f}",
        "pTwelvePhiEpsFifteen": f"{uvlf_z14['0.15']['log10_Phi_m20p25']:.2f}",
        "pTwelvePhiEpsTwenty": f"{uvlf_z14['0.20']['log10_Phi_m20p25']:.2f}",
        "pTwelvePhiEpsThirty": f"{uvlf_z14['0.30']['log10_Phi_m20p25']:.2f}",
        "pTwelveDonnanObs": f"{OBS_JWST['Donnan24_z14p5_Muv_m20p25_log10Phi']:.2f}",
        "pTwelveEpsMatch": f"{eps_match_donnan:.2f}",
        "pTwelveJadesPhiTen": f"{uvlf_z14['0.10']['log10_Phi_m20p81']:.2f}",
        "pTwelveJadesPhiTwenty": f"{uvlf_z14['0.20']['log10_Phi_m20p81']:.2f}",
        "pTwelveJadesMhTen": fmt_sci(uvlf_z14["0.10"]["M_halo_m20p81_Msun"], 2),
        "pTwelveGNzPhiTen": f"{uvlf_z10['0.10']['log10_Phi_m21p50']:.2f}",
        "pTwelvePhiNoLagTen": f"{uvlf_nolag['log10_Phi_m20p25']:.1f}",
        "pTwelvePhiBaryonTen": f"{uvlf_baryon['log10_Phi_m20p25']:.1f}",
    }
    lines = ["% Auto-generated programmatic macros by verify_p12_jwst_highz_galaxies.py (DO NOT EDIT)"]
    for k, v in macros.items():
        lines.append(f"\\newcommand{{\\{k}}}{{{v}}}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return macros


def make_figure(fig_path: Path, bg: Dict[str, Any], kh_t: np.ndarray, T2_lag: np.ndarray, T2_nolag: np.ndarray,
                uvlf_z14: Dict[str, Any], eps_scan: np.ndarray, phi_eps_z14: np.ndarray,
                phi_eps_z10: np.ndarray, eps_match: float) -> None:
    plt.rcParams.update({
        "font.size": 9.5, "axes.titlesize": 10.5, "axes.labelsize": 9.5,
        "legend.fontsize": 7.8, "xtick.labelsize": 8.5, "ytick.labelsize": 8.5,
        "axes.grid": True, "grid.alpha": 0.25,
    })
    fig, axes = plt.subplots(2, 2, figsize=(11.5, 8.2))
    (ax1, ax2), (ax3, ax4) = axes

    # Panel (a): Causal Halo Relaxation Lag c_s1(dt) vs Virial Speeds
    dt_arr = np.geomspace(0.015, 13.0, 200)
    cs_arr = [cs_virial_kms(dt, 0.0) for dt in dt_arr]
    ax1.loglog(dt_arr, cs_arr, color="#14345c", lw=2.2, label=r"Causal $c_{s1}(\Delta t)$ ($\tau_{\mathrm{rel}} = 7.38\,\mathrm{Gyr}$)")
    ax1.fill_between(dt_arr, cs_arr, 2500.0, color="#167352", alpha=0.09, label=r"Mode 1 Bound ($v_{\mathrm{vir}} > c_{s1}$)")
    ax1.fill_between(dt_arr, 20.0, cs_arr, color="#b84a39", alpha=0.08, label=r"Dispersed $\chi$-MOND ($v_{\mathrm{vir}} < c_{s1}$)")

    offsets = {
        "JADES_GS_z14_0": ("JADES-GS-z14-0", (0.04, 175)),
        "GN_z11": ("GN-z11", (0.20, 240)),
        "HighZ_Disk_z2p2": (r"$z=2.2$ Disk", (0.75, 340)),
        "Bullet_Cluster_z0p3": ("Bullet Cluster", (1.2, 1350)),
        "Rich_Group_z0": ("Rich Group", (2.6, 620)),
        "Milky_Way_z0": ("Milky Way", (2.3, 120)),
    }
    for row in bg["halo_catalog"]:
        col = "#167352" if row["regime"] == "BOUND_MODE1" else ("#c47d1a" if row["regime"] == "TRANSITION" else "#b84a39")
        ax1.loglog(row["dt_Gyr"], row["v_vir_kms"], "o", color=col, ms=6.0, zorder=5)
        lbl, pos = offsets[row["name"]]
        ax1.annotate(lbl, xy=(row["dt_Gyr"], row["v_vir_kms"]), xytext=pos, fontsize=7.6, color="#14345c",
                     arrowprops=dict(arrowstyle="->", lw=0.65, color="#555555"))
    ax1.set_xlim(0.015, 14.0)
    ax1.set_ylim(25.0, 2200.0)
    ax1.set_xlabel(r"Elapsed Halo Age Since Collapse $\Delta t\;[\mathrm{Gyr}]$")
    ax1.set_ylabel(r"Velocity Scale $[\mathrm{km\,s}^{-1}]$")
    ax1.set_title(r"(a) Causal Relaxation Lag vs. Halo Virial Speed")
    ax1.legend(loc="lower right", frameon=True, framealpha=0.92)

    # Panel (b): Two-Fluid Linear Transfer T^2(k, z=14.2)
    ax2.semilogx(kh_t, T2_lag, color="#167352", lw=2.2, label=r"UPD Causal Lag ($c_{s,\mathrm{bg}}=0.172\,\mathrm{km\,s}^{-1}$)")
    ax2.semilogx(kh_t, T2_nolag, color="#b84a39", ls="--", lw=1.9, label=r"No-Lag Control ($c_{s1}=440\,\mathrm{km\,s}^{-1}$)")
    ax2.axvspan(2.0, 15.0, color="#2b5c8f", alpha=0.12, label=r"JWST Halo Scales ($10^{9}$ to $10^{11}\,M_\odot$)")
    ax2.set_xlim(0.1, 40.0)
    ax2.set_ylim(-0.04, 1.14)
    ax2.set_xlabel(r"Comoving Wavenumber $k\;[h\,\mathrm{Mpc}^{-1}]$")
    ax2.set_ylabel(r"Squared Transfer Ratio $T^2(k, z=14.2)$")
    ax2.set_title(r"(b) Two-Fluid Linear Transfer at $z = 14.2$")
    ax2.legend(loc="center right", frameon=True, framealpha=0.94)

    # Panel (c): UV Luminosity Function at z = 14.2
    styles = [("0.03", "#7a8b99", ":"), ("0.10", "#2b5c8f", "-."), ("0.20", "#167352", "-"), ("0.30", "#c47d1a", "--")]
    for eps_k, col, ls in styles:
        d = uvlf_z14[eps_k]
        ax3.plot(d["_M_uv"], d["_log10_Phi"], color=col, ls=ls, lw=1.9, label=rf"$\varepsilon_* = {eps_k}$ (IR $\mathcal{{Q}}_D$ + Lag)")
    ax3.errorbar([-20.25], [OBS_JWST["Donnan24_z14p5_Muv_m20p25_log10Phi"]],
                 yerr=[[OBS_JWST["Donnan24_err_minus"]], [OBS_JWST["Donnan24_err_plus"]]],
                 fmt="s", color="#b84a39", ms=6.5, capsize=4, lw=1.6, zorder=6,
                 label=r"Donnan+ 2024 Table 2 ($z \approx 14.5$)")
    ax3.axvline(OBS_JWST["JADES_GS_z14_0_Muv"], color="#14345c", ls=":", lw=1.2)
    ax3.text(-20.88, -3.5, "JADES-GS-z14-0\n($M_{\\mathrm{UV}}=-20.81$)", fontsize=7.5, ha="right", color="#14345c")
    ax3.set_xlim(-22.2, -18.2)
    ax3.set_ylim(-9.5, -2.5)
    ax3.set_xlabel(r"Rest-Frame UV Magnitude $M_{\mathrm{UV}}$")
    ax3.set_ylabel(r"$\log_{10}\Phi(M_{\mathrm{UV}})\;[\mathrm{Mpc}^{-3}\,\mathrm{mag}^{-1}]$")
    ax3.set_title(r"(c) Sheth-Tormen UVLF at $z = 14.2$ Across $\varepsilon_*$")
    ax3.legend(loc="lower left", frameon=True, framealpha=0.92)

    # Panel (d): log10 Phi(-20.25) and JADES-GS-z14-0 (-20.81) vs eps_*
    ax4.plot(eps_scan, phi_eps_z14, color="#167352", lw=2.2, label=r"$z=14.2$, $M_{\mathrm{UV}}=-20.25$ (Donnan+ bin)")
    ax4.plot(eps_scan, phi_eps_z10, color="#2b5c8f", ls="--", lw=1.9, label=r"$z=14.2$, $M_{\mathrm{UV}}=-20.81$ (JADES-GS-z14-0)")
    obs_y = OBS_JWST["Donnan24_z14p5_Muv_m20p25_log10Phi"]
    ax4.axhspan(obs_y - OBS_JWST["Donnan24_err_minus"], obs_y + OBS_JWST["Donnan24_err_plus"],
                color="#b84a39", alpha=0.14, label=r"Donnan+ 2024 $\pm 1\sigma$ ($-5.52^{+0.40}_{-0.55}$)")
    ax4.axhline(obs_y, color="#b84a39", ls=":", lw=1.3)
    ax4.plot([eps_match], [obs_y], "*", color="#b84a39", ms=10, zorder=6)
    ax4.annotate(rf"Exact match: $\varepsilon_* = {eps_match:.2f}$",
                 xy=(eps_match, obs_y), xytext=(0.15, -7.2), fontsize=8.0, color="#14345c",
                 arrowprops=dict(arrowstyle="->", lw=0.8, color="#14345c"))
    ax4.set_xlim(0.02, 0.31)
    ax4.set_ylim(-9.2, -3.5)
    ax4.set_xlabel(r"Star-Formation Efficiency $\varepsilon_*$ (effective)")
    ax4.set_ylabel(r"$\log_{10}\Phi\;[\mathrm{Mpc}^{-3}\,\mathrm{mag}^{-1}]$")
    ax4.set_title(r"(d) UVLF Sensitivity to $\varepsilon_*$ vs. Donnan+ (2024)")
    ax4.legend(loc="lower right", frameon=True, framealpha=0.92)

    fig.tight_layout(pad=1.5)
    fig.savefig(fig_path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    json_path, tex_path, fig_path = resolve_paths()
    bg = audit_background_and_halo_lag()
    sol_is = bg["_sol_is"]

    # Two-fluid transfer across k in [0.1, 35] h/Mpc at z = 14.2
    kh_t = np.geomspace(0.1, 35.0, 26)
    T2_lag = compute_two_fluid_transfer(sol_is, kh_t, 14.2, no_lag=False)
    T2_nolag = compute_two_fluid_transfer(sol_is, kh_t, 14.2, no_lag=True)
    t2_k5 = float(np.interp(5.0, kh_t, T2_lag))
    t2_nolag_k5 = float(np.interp(5.0, kh_t, T2_nolag))

    # Exact CAMB P(k) at z = 14.2 and z = 10.6 (+ pure baryon control)
    kh, pk_dict = get_camb_pk([14.2, 10.6], pure_baryon=False)
    kh_b, pk_b_dict = get_camb_pk([14.2], pure_baryon=True)
    T2_lag_full = np.interp(kh, kh_t, T2_lag, left=1.0, right=float(T2_lag[-1]))
    T2_nolag_full = np.interp(kh, kh_t, T2_nolag, left=1.0, right=float(T2_nolag[-1]))
    T2_ones = np.ones_like(kh)

    eps_list = [0.03, 0.05, 0.10, 0.15, 0.20, 0.30]
    uvlf_z14 = {f"{e:.2f}": compute_st_uvlf(kh, pk_dict[14.2], T2_lag_full, 14.2, e) for e in eps_list}
    uvlf_z10 = {f"{e:.2f}": compute_st_uvlf(kh, pk_dict[10.6], T2_ones, 10.6, e) for e in eps_list}
    uvlf_nolag = compute_st_uvlf(kh, pk_dict[14.2], T2_nolag_full, 14.2, 0.10)
    uvlf_baryon = compute_st_uvlf(kh_b, pk_b_dict[14.2], np.ones_like(kh_b), 14.2, 0.10, om_m_eff=OM_B, f_bar_eff=1.0)

    # Dense eps_* scan for Panel (d) & exact Donnan+ 2024 match
    eps_scan = np.linspace(0.03, 0.30, 28)
    phi_eps_z14 = np.array([compute_st_uvlf(kh, pk_dict[14.2], T2_lag_full, 14.2, float(e))["log10_Phi_m20p25"] for e in eps_scan])
    phi_eps_z10 = np.array([compute_st_uvlf(kh, pk_dict[14.2], T2_lag_full, 14.2, float(e))["log10_Phi_m20p81"] for e in eps_scan])
    eps_match = float(np.interp(OBS_JWST["Donnan24_z14p5_Muv_m20p25_log10Phi"], phi_eps_z14, eps_scan))

    macros = write_macros(tex_path, bg, t2_k5, t2_nolag_k5, uvlf_z14, uvlf_z10, uvlf_nolag, uvlf_baryon, eps_match)
    make_figure(fig_path, bg, kh_t, T2_lag, T2_nolag, uvlf_z14, eps_scan, phi_eps_z14, phi_eps_z10, eps_match)

    # Clean JSON serialization
    def strip_priv(d: Dict[str, Any]) -> Dict[str, Any]:
        return {k: v for k, v in d.items() if not k.startswith("_")}

    payload = {
        "paper": "p12_jwst_highz_galaxies",
        "concept_doi": "10.5281/zenodo.24311501",
        "author": "H. Pavliuk (ORCID: 0009-0000-0899-3463)",
        "background_and_halo_lag": strip_priv(bg),
        "transfer_z14p2": {
            "T2_causal_lag_k5": t2_k5,
            "T2_no_lag_control_k5": t2_nolag_k5,
        },
        "uvlf_z14p2_scan": {k: strip_priv(v) for k, v in uvlf_z14.items()},
        "uvlf_z10p6_scan": {k: strip_priv(v) for k, v in uvlf_z10.items()},
        "controls_z14p2_eps0p10": {
            "no_lag_cs440": strip_priv(uvlf_nolag),
            "pure_baryon": strip_priv(uvlf_baryon),
        },
        "eps_star_matching_Donnan24": eps_match,
        "observations_reference": OBS_JWST,
        "macros_count": len(macros),
    }
    json_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(f"[OK] P12 wrote {json_path.name}, {tex_path.name} ({len(macros)} macros), {fig_path.name}")
    print(f"     tau_rel={bg['tau_rel_Gyr']:.2f} Gyr, JADES cs1={bg['halo_catalog'][0]['cs1_halo_kms']:.1f} km/s < v_vir=110 km/s")
    print(f"     log10 Phi(M_UV=-20.25): eps=0.03 -> {uvlf_z14['0.03']['log10_Phi_m20p25']:.2f}, "
          f"eps=0.10 -> {uvlf_z14['0.10']['log10_Phi_m20p25']:.2f}, eps=0.30 -> {uvlf_z14['0.30']['log10_Phi_m20p25']:.2f} "
          f"(Donnan+24 = -5.52 -> exact match at eps_*={eps_match:.2f})")


if __name__ == "__main__":
    main()
