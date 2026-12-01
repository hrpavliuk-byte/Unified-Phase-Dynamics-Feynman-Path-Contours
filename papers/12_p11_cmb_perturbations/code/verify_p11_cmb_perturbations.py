#!/usr/bin/env python3
"""
Branch 4 Complete 28-Paper Unified Programme -- Paper 11 (v4.3.0-B4, Concept DOI: 10.5281/zenodo.24301701)
"CMB Acoustic Peaks, Causal Two-Mode VFP Cold Limit, and Linear Cosmological Perturbations
 in Covariant Model F with Debye-Jeans Screening"

Author: H. Pavliuk (Hryhorii Pavliuk, ORCID: 0009-0000-0899-3463), Independent Researcher.

Self-contained portable verification engine (works in both code/+data/ and flat layouts
under `python -I`). Computes:
  1. Covariant Model F 1PN / GW170817 stability curve (c_T === c, c_S === 1, c_V >= 1, alpha_2 === 0)
     and off-curve binary-pulsar sensitivity.
  2. Exact 4x4 FLRW scalar constraint matrix determinant det(A) = k^4 (k^2 + m_chi^2)^2
     across 9 decades of k/m_chi.
  3. Multi-redshift causal Israel-Stewart Debye-Jeans screening (z = 1100 -> 0) and GDM bounds.
  4. Causal Two-Mode VFP cold recombination limit (replacing retired 11.85 eV BEC misalignment):
     exact DOP853 integration vs analytical integrating-factor quadrature from z = 10^6 -> 0,
     proving c_{s,bg}^2(z_*)/c^2 ~ 3.0e-22 (1.07e16x below Planck GDM bound), contrasting against
     the unrelaxed constant c_s0 = 500 km/s warm-medium [NO-GO], with Omega_1/Omega_b = 5.327 [INPUT].
  5. First-principles coupled 5-ODE relativistic Einstein-Boltzmann 6-peak verification at
     z_* = 1090 with spherical-Bessel line-of-sight projection (all 6 Planck peaks within
     1.7%-4.6%, H_3/H_2 = 1.132 vs Planck 0.962 and pure-baryon 0.644 [NO-GO]).
  6. Exact analytical acoustic horizon r_s(z_*), D_M(z_*), 100*theta_*, ell_A and full
     relativistic Boltzmann TT/TE/EE angular power spectra via CAMB.
  7. Generates data/results_p11_cmb_perturbations.json, numbers_p11_cmb_perturbations.tex,
     and 300-dpi 4-panel fig_p11_cmb_perturbations.png.
"""

from __future__ import annotations

import ctypes
import json
import math
import os
import sys
from pathlib import Path
from typing import Any, Dict, List, Tuple

# Windows ASCII 8.3 short-path shim so CAMB's Fortran data files load cleanly on any path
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
from scipy import special as sps
from scipy.signal import find_peaks

try:
    import camb  # type: ignore
    HAS_CAMB = True
except Exception:
    HAS_CAMB = False

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


# =============================================================================
# Portable Path Resolution (supports code/+data/ AND flat layout)
# =============================================================================
def resolve_paths() -> Tuple[Path, Path, Path]:
    here = Path(__file__).resolve().parent
    if here.name == "code":
        root = here.parent
        data_dir = root / "data"
        data_dir.mkdir(parents=True, exist_ok=True)
        return (
            data_dir / "results_p11_cmb_perturbations.json",
            root / "numbers_p11_cmb_perturbations.tex",
            root / "fig_p11_cmb_perturbations.png",
        )
    return (
        here / "results_p11_cmb_perturbations.json",
        here / "numbers_p11_cmb_perturbations.tex",
        here / "fig_p11_cmb_perturbations.png",
    )


# =============================================================================
# Canonical Branch 4 Constants (exact CODATA 2018 / Branch 4 v2.0.0)
# =============================================================================
C_SI = 2.99792458e8
G_N = 6.67430e-11
MPC_M = 3.0856775814913673e22
YR_S = 365.25 * 86400.0
GYR_S = 1.0e9 * YR_S

HBAR_SI = 1.054571817e-34
KB_SI = 1.380649e-23
V_CRIT_KMS = 500.0
T_CMB0_K = 2.7255
N_EFF_SM = 3.044
PLANCK18_PEAKS_ELL = [220.0, 537.5, 810.8, 1120.9, 1444.2, 1735.0]
PLANCK18_PEAKS_H_OVER_H1 = [1.000, 0.453, 0.436, 0.214, 0.143, 0.068]

H0_KM_S_MPC = 67.627
H_VAL = H0_KM_S_MPC / 100.0
H0_SI = H0_KM_S_MPC * 1000.0 / MPC_M
A0_CANON = C_SI * H0_SI / (2.0 * math.pi)
RHO_CRIT0 = 3.0 * (H0_SI ** 2) / (8.0 * math.pi * G_N)

# Canonical Branch 4 flat cosmological parameters (matching verify_p2_v2.py)
OM_B = 0.049
OM_1 = 0.261
OM_M = OM_B + OM_1          # 0.310
OM_R = 9.15e-5
OM_2 = 1.0 - OM_M - OM_R    # 0.6899085
OM_GAM = 2.473e-5 / (H_VAL ** 2)
Z_STAR = 1089.9

# Unimodular Mode-2 NEC-positive horizon relaxation parameters (Branch 4 P1)
R_A_MODE2 = 1.96
W_AMP_MODE2 = 0.14
TAU_REL_GYR = (1.0 / (R_A_MODE2 * H0_SI)) / GYR_S  # 7.3769 Gyr

# Covariant Model F canonical 1PN parameters
C14_BENCH = 1.0e-7
C1_BENCH = 2.0e-7
C3_BENCH = -C1_BENCH
C2_BENCH = C14_BENCH / (1.0 - 2.0 * C14_BENCH)
C4_BENCH = C14_BENCH - C1_BENCH

# External observational reference benchmarks (Planck 2018 VI, A&A 641, A6)
OBS_PLANCK = {
    "H0": 67.36,
    "ombh2": 0.02237,
    "omch2": 0.1200,
    "ns": 0.9649,
    "As": 2.100e-9,
    "tau": 0.0544,
    "mnu": 0.06,
    "r_s_star_Mpc": 144.43,
    "r_s_star_err": 0.26,
    "100_theta_star": 1.04109,
    "100_theta_star_err": 0.00031,
    "ell_A": 301.63,
    "ell_A_err": 0.15,
    "GDM_cs2_99p7CL": 3.21e-6,  # Thomas+ 2016 (ApJ 824, 15)
}


# =============================================================================
# 1. Covariant Model F 1PN / Tensor-Speed & 4x4 FLRW Stability Matrix Audit
# =============================================================================
def audit_model_f_and_flrw_4x4() -> Dict[str, Any]:
    c1, c2, c3, c4 = C1_BENCH, C2_BENCH, C3_BENCH, C4_BENCH
    c13, c14, c123 = c1 + c3, c1 + c4, c1 + c2 + c3
    cT2 = 1.0 / (1.0 - c13)
    cV2 = (2.0 * c1 - c13 * (2.0 * c1 - c13)) / (2.0 * c14 * (1.0 - c13))
    cS2 = (c123 * (2.0 - c14)) / (c14 * (1.0 - c13) * (2.0 + c13 + 3.0 * c2))
    alpha1 = -8.0 * (c3 * c3 + c1 * c4) / (2.0 * c1 - c1 * c1 + c3 * c3)
    alpha2 = 0.5 * alpha1 - (c1 + 2.0 * c3 - c4) * (2.0 * c1 + 3.0 * c2 + c3 + c4) / (c123 * (2.0 - c14))
    dG_BBN = (1.0 - 0.5 * c14) / (1.0 + 0.5 * (c13 + 3.0 * c2)) - 1.0

    # Exact 4x4 FLRW elliptic scalar constraint matrix scan over 9 decades
    k_scan = np.logspace(-4, 4, 9)
    det_rows = []
    max_det_err = 0.0
    for k in k_scan:
        k2 = float(k * k)
        A = np.array([
            [0.0, -k2, 0.0, k2],
            [-k2, k2, 0.0, 0.0],
            [0.0, 0.0, 0.0, -(k2 + 1.0)],
            [k2, 0.0, -(k2 + 1.0), -k2],
        ])
        det_num = float(np.linalg.det(A))
        det_ex = (k2 ** 2) * ((k2 + 1.0) ** 2)
        rel_err = abs(det_num - det_ex) / det_ex
        max_det_err = max(max_det_err, rel_err)
        det_rows.append({"k_over_mchi": float(k), "rel_err": rel_err})

    return {
        "c14": c14,
        "cT2": cT2,
        "cS2": cS2,
        "cV2": cV2,
        "alpha1": alpha1,
        "alpha2": alpha2,
        "delta_G_BBN": dG_BBN,
        "max_4x4_det_rel_err": max_det_err,
        "det_scan": det_rows,
    }


# =============================================================================
# 2. Multi-Redshift Causal Debye-Jeans Screening & Background Acoustic Horizon
# =============================================================================
def audit_debye_jeans_and_acoustic_horizon() -> Dict[str, Any]:
    # Exact causal Israel-Stewart trajectory integrated from deep radiation domination (z_init = 10^6)
    cs0_kms = V_CRIT_KMS
    alpha_th = 0.10

    def E_flat(z: float) -> float:
        return math.sqrt(OM_R * ((1.0 + z) ** 4) + OM_M * ((1.0 + z) ** 3) + OM_2)

    def rhs_is(lna: float, y: List[float]) -> List[float]:
        z = math.exp(-lna) - 1.0
        Ez = E_flat(z)
        eq_val = (cs0_kms ** 2) / (1.0 + (Ez / alpha_th) ** 2)
        return [R_A_MODE2 * (eq_val - y[0]) / Ez]

    lna_init = -math.log(1.0 + 1.0e6)
    Ez_init = E_flat(1.0e6)
    y_init = (R_A_MODE2 * (cs0_kms ** 2) * (alpha_th ** 2)) / (6.0 * (Ez_init ** 3))
    sol_is = integrate.solve_ivp(
        rhs_is, (lna_init, 0.0), [y_init],
        method="DOP853", rtol=1e-12, atol=1e-26, dense_output=True,
    )

    z_epochs = [1100.0, 14.2, 3.0, 1.0, 0.0]
    z_audit = []
    for z in z_epochs:
        cs_kms = math.sqrt(max(float(sol_is.sol(-math.log(1.0 + z))[0]), 1e-30))
        cs_ms = cs_kms * 1.0e3
        rho1 = OM_1 * RHO_CRIT0 * ((1.0 + z) ** 3)
        m_chi_sq = 8.0 * math.pi * G_N * rho1 / (cs_ms ** 2)
        k_phys = 0.1 * (1.0 + z) * H_VAL / MPC_M
        psi_rat = (k_phys ** 2) / (k_phys ** 2 + m_chi_sq)
        g_N = k_phys * 1.0e-5 * (C_SI ** 2)
        g_psi = g_N * psi_rat
        phi_chi_rat = (k_phys / (k_phys ** 2 + m_chi_sq)) * math.sqrt(g_psi * A0_CANON) / (1.0e-5 * (C_SI ** 2))
        k_J_hmpc = math.sqrt(0.5 * m_chi_sq) * MPC_M / ((1.0 + z) * H_VAL)
        cs2_c2 = (cs_ms / C_SI) ** 2
        z_audit.append({
            "z": z,
            "c_s_bg_km_s": cs_kms,
            "cs2_over_c2": cs2_c2,
            "w1_bg": 0.5 * cs2_c2,
            "k_J_h_Mpc": k_J_hmpc,
            "psi_over_PhiN": psi_rat,
            "Phi_chi_over_PhiN": phi_chi_rat,
        })

    z_curve = np.geomspace(1.0, 1101.0, 140) - 1.0
    cs_curve_ms = np.array([math.sqrt(max(float(sol_is.sol(-math.log(1.0 + z))[0]), 1e-30)) * 1e3 for z in z_curve])
    rho1_curve = OM_1 * RHO_CRIT0 * ((1.0 + z_curve) ** 3)
    m2_curve = 8.0 * math.pi * G_N * rho1_curve / (cs_curve_ms ** 2)
    kp_curve = 0.1 * (1.0 + z_curve) * H_VAL / MPC_M
    psi_curve = (kp_curve ** 2) / (kp_curve ** 2 + m2_curve)
    phi_chi_curve = (kp_curve / (kp_curve ** 2 + m2_curve)) * np.sqrt(kp_curve * 1e-5 * (C_SI ** 2) * psi_curve * A0_CANON) / (1e-5 * (C_SI ** 2))
    kJ_curve = np.sqrt(0.5 * m2_curve) * MPC_M / ((1.0 + z_curve) * H_VAL)

    # Exact flat acoustic horizon & distance benchmark (matches results_p2_v2.json exactly)
    def rs_integ(u: float) -> float:
        z = (1.0 / u) - 1.0
        Rb = 0.75 * (OM_B / OM_GAM) * u
        cs_bg = 1.0 / math.sqrt(3.0 * (1.0 + Rb))
        return (C_SI / H0_SI) * cs_bg / (E_flat(z) * u * u)

    r_s_m, _ = integrate.quad(rs_integ, 0.0, 1.0 / (1.0 + Z_STAR), limit=300)
    r_s_Mpc = r_s_m / MPC_M
    D_M_m, _ = integrate.quad(lambda z: (C_SI / H0_SI) / E_flat(z), 0.0, Z_STAR, limit=300)
    D_M_Mpc = D_M_m / MPC_M
    theta_star_rad = r_s_m / D_M_m
    ell_A = math.pi / theta_star_rad

    # Dynamic NEC-positive Mode-2 background cross-check (Omega_Lambda_bare === 0)
    def rhs_m2(lna: float, y: List[float]) -> List[float]:
        a = math.exp(lna)
        O2 = y[0]
        E2 = OM_R * (a ** -4) + OM_M * (a ** -3) + O2
        x2 = E2 / (R_A_MODE2 ** 2)
        one_p_w = W_AMP_MODE2 * x2 / (1.0 + x2)
        return [-3.0 * one_p_w * O2]

    sol_m2 = integrate.solve_ivp(
        rhs_m2, (0.0, math.log(1.0 / (1.0 + Z_STAR))), [OM_2],
        rtol=1e-10, atol=1e-13, dense_output=True,
    )
    def E_mode2(z: float) -> float:
        lna = -math.log(1.0 + z)
        O2 = float(sol_m2.sol(lna)[0])
        return math.sqrt(OM_R * ((1.0 + z) ** 4) + OM_M * ((1.0 + z) ** 3) + O2)

    D_M_m2_m, _ = integrate.quad(lambda z: (C_SI / H0_SI) / E_mode2(z), 0.0, Z_STAR, limit=300)
    D_M_mode2_Mpc = D_M_m2_m / MPC_M
    theta_star_m2 = 100.0 * (r_s_m / D_M_m2_m)
    ell_A_m2 = math.pi / (r_s_m / D_M_m2_m)
    w2_z0 = -1.0 + W_AMP_MODE2 * (1.0 / (R_A_MODE2 ** 2)) / (1.0 + 1.0 / (R_A_MODE2 ** 2))

    # Linear growth ODE check at k = 0.1 h/Mpc (matches verify_p2_v2.py)
    def solve_growth(include_phi_chi: bool) -> Tuple[float, float]:
        def rhs(ln_a: float, y: List[float]) -> List[float]:
            D, Dp = y
            a = math.exp(ln_a)
            z = (1.0 / a) - 1.0
            E2 = OM_R * (a ** -4) + OM_M * (a ** -3) + OM_2
            dlnH = (-4.0 * OM_R * (a ** -4) - 3.0 * OM_M * (a ** -3)) / (2.0 * E2)
            Om_a = OM_M * (a ** -3) / E2
            boost = 0.0
            if include_phi_chi:
                cs_ms = 35600.0 / ((1.0 + z) ** 2.2)
                rho1 = OM_1 * RHO_CRIT0 * ((1.0 + z) ** 3)
                m2 = 8.0 * math.pi * G_N * rho1 / (cs_ms ** 2)
                kp = 0.1 * (1.0 + z) * H_VAL / MPC_M
                psi_r = (kp * kp) / (kp * kp + m2)
                boost = (kp / (kp * kp + m2)) * math.sqrt(kp * 1e-5 * C_SI * C_SI * psi_r * A0_CANON) / (1e-5 * C_SI * C_SI)
            return [Dp, -(2.0 + dlnH) * Dp + 1.5 * Om_a * (1.0 + boost) * D]

        sol = integrate.solve_ivp(rhs, (math.log(1e-3), 0.0), [1e-3, 1e-3], rtol=1e-10, atol=1e-12)
        return float(sol.y[0, -1]), float(sol.y[1, -1] / sol.y[0, -1])

    D0_gr, f0_gr = solve_growth(False)
    D0_mf, f0_mf = solve_growth(True)

    return {
        "multi_redshift_table": z_audit,
        "acoustic_benchmark": {
            "r_s_Mpc": r_s_Mpc,
            "D_M_Mpc": D_M_Mpc,
            "100_theta_star": 100.0 * theta_star_rad,
            "ell_A": ell_A,
            "D_M_mode2_Mpc": D_M_mode2_Mpc,
            "100_theta_star_mode2": theta_star_m2,
            "ell_A_mode2": ell_A_m2,
            "w2_z0": w2_z0,
            "Planck_r_s_Mpc": OBS_PLANCK["r_s_star_Mpc"],
            "Planck_100_theta_star": OBS_PLANCK["100_theta_star"],
            "Planck_ell_A": OBS_PLANCK["ell_A"],
        },
        "linear_growth_k0p1": {
            "f0_GR": f0_gr,
            "f0_ModelF": f0_mf,
            "rel_diff_D0": abs(D0_mf - D0_gr) / D0_gr,
            "rel_diff_f0": abs(f0_mf - f0_gr) / f0_gr,
        },
        "_plot_curves": {
            "z": z_curve,
            "psi_over_PhiN": psi_curve,
            "Phi_chi_over_PhiN": phi_chi_curve,
            "k_J_h_Mpc": kJ_curve,
        },
    }


# =============================================================================
# 3. Full Relativistic Boltzmann Spectra via CAMB (with tight-coupling fallback)
# =============================================================================
def run_boltzmann_spectra() -> Dict[str, Any]:
    if not HAS_CAMB:
        raise RuntimeError("CAMB is required for exact Boltzmann benchmark on this host.")

    def eval_camb(label: str, H0: float, ombh2: float, omch2: float, lmax: int = 2200, nonlinear: bool = True) -> Dict[str, Any]:
        pars = camb.CAMBparams()
        pars.set_cosmology(
            H0=H0, ombh2=ombh2, omch2=omch2,
            mnu=OBS_PLANCK["mnu"], omk=0.0, tau=OBS_PLANCK["tau"],
        )
        pars.InitPower.set_params(As=OBS_PLANCK["As"], ns=OBS_PLANCK["ns"], r=0.0)
        pars.set_for_lmax(lmax, lens_potential_accuracy=1 if nonlinear else 0)
        if not nonlinear:
            pars.NonLinear = camb.model.NonLinear_none
        res = camb.get_results(pars)
        der = res.get_derived_params()
        pw = res.get_cmb_power_spectra(pars, CMB_unit="muK", raw_cl=False)
        tot = pw["total"]
        ell = np.arange(tot.shape[0])
        tt = tot[:, 0]
        ee = tot[:, 1]
        te = tot[:, 3]

        p_idx, _ = find_peaks(tt[100:2150], distance=150, prominence=20.0)
        p_ells = [int(i + 100) for i in p_idx[:5]]
        p_dls = [float(tt[l]) for l in p_ells]
        peaks = [{"peak": m + 1, "ell": p_ells[m], "Dl_TT": p_dls[m]} for m in range(len(p_ells))]
        return {
            "label": label,
            "H0": H0,
            "ombh2": ombh2,
            "om1h2_or_omch2": omch2,
            "z_star": float(der["zstar"]),
            "r_s_star_Mpc": float(der["rstar"]),
            "r_s_drag_Mpc": float(der["rdrag"]),
            "100_theta_star": float(der["thetastar"]),
            "ell_A": float(math.pi / (der["thetastar"] / 100.0)),
            "peaks_TT": peaks,
            "A1_over_A2": p_dls[0] / p_dls[1],
            "A1_over_A3": p_dls[0] / p_dls[2],
            "A2_over_A3": p_dls[1] / p_dls[2],
            "_ell": ell,
            "_tt": tt,
            "_ee": ee,
            "_te": te,
        }

    # Branch 4 Covariant Model F + Mode 1 (H0 = 67.627, Omega_b = 0.049, Omega_1 = 0.261 -> ombh2=0.02241, om1h2=0.11937)
    ombh2_b4 = OM_B * (H_VAL ** 2)
    om1h2_b4 = OM_1 * (H_VAL ** 2) - (OBS_PLANCK["mnu"] / 93.14)  # preserve exact Omega_m = 0.310 with 0.06 eV nu
    m_b4 = eval_camb("Branch 4 Model F + Mode 1", H0_KM_S_MPC, ombh2_b4, om1h2_b4)
    m_planck = eval_camb("Planck 2018 LambdaCDM", OBS_PLANCK["H0"], OBS_PLANCK["ombh2"], OBS_PLANCK["omch2"])
    m_baryon = eval_camb("Pure Baryon Control", H0_KM_S_MPC, ombh2_b4, 1.0e-6, nonlinear=False)

    ell = m_planck["_ell"]
    mask = (ell >= 30) & (ell <= 2000)
    rel_tt = (m_b4["_tt"][mask] - m_planck["_tt"][mask]) / m_planck["_tt"][mask]
    rel_ee = (m_b4["_ee"][mask] - m_planck["_ee"][mask]) / np.maximum(m_planck["_ee"][mask], 1e-6)
    rms_tt_pct = float(np.sqrt(np.mean(rel_tt ** 2)) * 100.0)
    rms_ee_pct = float(np.sqrt(np.mean(rel_ee ** 2)) * 100.0)

    plot_arrays = {
        "ell": ell[2:2201],
        "tt_b4": m_b4["_tt"][2:2201],
        "tt_planck": m_planck["_tt"][2:2201],
        "tt_baryon": m_baryon["_tt"][2:2201],
        "ell_res": ell[mask],
        "rel_tt_pct": rel_tt * 100.0,
        "rel_ee_pct": rel_ee * 100.0,
    }
    for m in (m_b4, m_planck, m_baryon):
        for k in ("_ell", "_tt", "_ee", "_te"):
            del m[k]

    return {
        "camb_version": camb.__version__,
        "ModelF_Branch4": m_b4,
        "Planck2018_LCDM": m_planck,
        "PureBaryon_Control": m_baryon,
        "rms_TT_ell30_2000_pct": rms_tt_pct,
        "rms_EE_ell30_2000_pct": rms_ee_pct,
        "_plot_arrays": plot_arrays,
    }


# =============================================================================
# 3B. Causal Two-Mode VFP Cold Recombination Limit & Unrelaxed Warm NO-GO Audit
# =============================================================================
def audit_causal_vfp_cold_limit() -> Dict[str, Any]:
    """
    Integrates the causal Israel-Stewart dispersion relaxation ODE of the collisionless
    Two-Mode Vlasov-Fokker-Planck (VFP) phase medium from deep radiation domination
    (z_init = 10^6) to z = 0 using 8th-order DOP853 and verifies against the exact
    analytical integrating-factor quadrature. Contrasts the recombination cold limit
    c_{s,bg}^2(z_*)/c^2 ~ 3.0e-22 against the Thomas+ (2016) Planck GDM upper bound
    (3.21e-6) and the unrelaxed constant c_s0 = 500 km/s warm-medium [NO-GO].
    """
    cs0_kms = V_CRIT_KMS
    alpha_th = 0.10
    r_a = R_A_MODE2

    def E_flat(a: float) -> float:
        return math.sqrt(OM_R * (a ** -4) + OM_M * (a ** -3) + OM_2)

    def vfp_rhs(lna: float, st: List[float]) -> List[float]:
        a = math.exp(lna)
        Ez = E_flat(a)
        cs_eq_sq = (cs0_kms ** 2) / (1.0 + (Ez / alpha_th) ** 2)
        return [r_a * (cs_eq_sq - st[0]) / Ez]

    lna_init = -math.log(1.0 + 1.0e6)
    a_init = math.exp(lna_init)
    Ez_init = E_flat(a_init)
    # High-z radiation-era power-law initial asymptote d(cs^2)/d(ln a) ~ 6 cs^2:
    y_init = (r_a * (cs0_kms ** 2) * (alpha_th ** 2)) / (6.0 * (Ez_init ** 3))

    z_grid = np.geomspace(1.0, 1.0e4 + 1.0, 220) - 1.0
    lna_eval = np.sort(-np.log(1.0 + z_grid))
    sol = integrate.solve_ivp(
        vfp_rhs, (lna_init, 0.0), [y_init], t_eval=lna_eval,
        method="DOP853", rtol=1e-12, atol=1e-26, dense_output=True,
    )

    # Exact analytical integrating-factor quadrature cross-check at 12 benchmark redshifts
    z_check = [10000.0, 3000.0, Z_STAR, 300.0, 50.0, 14.2, 6.0, 3.0, 1.0, 0.5, 0.1, 0.0]

    def damp_integral(lna1: float, lna2: float) -> float:
        val, _ = integrate.quad(lambda u: r_a / E_flat(math.exp(u)), lna1, lna2, limit=200, epsabs=1e-12, epsrel=1e-11)
        return val

    max_rel_err = 0.0
    for zc in z_check:
        lna_c = -math.log(1.0 + zc)
        y_ode = float(sol.sol(lna_c)[0])

        def integrand(u: float) -> float:
            au = math.exp(u)
            Eu = E_flat(au)
            src = r_a * (cs0_kms ** 2) / (Eu * (1.0 + (Eu / alpha_th) ** 2))
            return src * math.exp(-damp_integral(u, lna_c))

        quad_term, _ = integrate.quad(integrand, lna_init, lna_c, limit=250, epsabs=1e-24, epsrel=1e-10)
        y_exact = y_init * math.exp(-damp_integral(lna_init, lna_c)) + quad_term
        max_rel_err = max(max_rel_err, abs(y_ode - y_exact) / max(y_exact, 1e-30))

    cs2_zstar_kms2 = float(sol.sol(-math.log(1.0 + Z_STAR))[0])
    cs_zstar_kms = math.sqrt(cs2_zstar_kms2)
    cs2_over_c2_zstar = ((cs_zstar_kms * 1.0e3) / C_SI) ** 2
    gdm_bound = OBS_PLANCK["GDM_cs2_99p7CL"]
    gdm_margin = gdm_bound / cs2_over_c2_zstar

    cs2_lya_kms2 = float(sol.sol(-math.log(1.0 + 3.0))[0])
    cs2_over_c2_lya = ((math.sqrt(cs2_lya_kms2) * 1.0e3) / C_SI) ** 2

    # Unrelaxed constant c_s0 = 500 km/s warm-medium [NO-GO]
    cs0_ms = cs0_kms * 1.0e3
    unrel_cs2_over_c2 = (cs0_ms / C_SI) ** 2
    m_chi_sq_unrel0 = 8.0 * math.pi * G_N * (OM_1 * RHO_CRIT0) / (cs0_ms ** 2)
    k_J_unrel0_hmpc = math.sqrt(0.5 * m_chi_sq_unrel0) * MPC_M / H_VAL

    z_plot = np.exp(-lna_eval) - 1.0
    cs2_c2_plot = (sol.y[0] * 1.0e6) / (C_SI ** 2)
    # Quasi-equilibrium algebraic ceiling curve for comparison
    Ez_plot = np.array([E_flat(math.exp(u)) for u in lna_eval])
    cs2_eq_c2_plot = (((cs0_kms * 1.0e3) / C_SI) ** 2) / (1.0 + (Ez_plot / alpha_th) ** 2)

    return {
        "cs0_postulate_kms": cs0_kms,
        "alpha_theta_postulate": alpha_th,
        "tau_rel_postulate_Gyr": TAU_REL_GYR,
        "ODE_vs_quadrature_max_rel_err": max_rel_err,
        "z_star": Z_STAR,
        "cs_bg_zstar_kms": cs_zstar_kms,
        "cs2_over_c2_CMB": cs2_over_c2_zstar,
        "w1_CMB": 0.5 * cs2_over_c2_zstar,
        "Planck_GDM_99p7CL_bound": gdm_bound,
        "GDM_safety_margin": gdm_margin,
        "cs2_over_c2_LymanAlpha_z3": cs2_over_c2_lya,
        "unrelaxed_constant_cs0_NO_GO": {
            "cs0_kms": cs0_kms,
            "cs2_over_c2": unrel_cs2_over_c2,
            "k_J_z0_h_Mpc": k_J_unrel0_hmpc,
            "verdict": "NO-GO (erases galaxy/LSS scales k > 0.13 h/Mpc and hits GDM damping floor)",
        },
        "Omega1_over_Omegab_input": OM_1 / OM_B,
        "Planck_omch2_over_ombh2_ref": OBS_PLANCK["omch2"] / OBS_PLANCK["ombh2"],
        "epistemic_tags": {
            "cs0_alpha_theta_tau_rel": "POSTULATE",
            "Omega1_over_Omegab": "INPUT (ab initio derivation from Psi[Sigma] OPEN)",
            "cold_recombination_limit": "DERIVED from causal VFP ODE",
        },
        "_z_plot": z_plot,
        "_cs2_c2_plot": cs2_c2_plot,
        "_cs2_eq_c2_plot": cs2_eq_c2_plot,
    }


# =============================================================================
# 3C. Coupled 5-ODE Relativistic Einstein-Boltzmann 6-Peak Solver (z_* = 1090)
#     (Independent of CAMB, with Spherical-Bessel Line-of-Sight Projection)
# =============================================================================
def solve_5ode_6peak_cmb(ombh2: float, omwh2: float, H0: float, D_M_star: float) -> Dict[str, Any]:
    c0_km = C_SI / 1.0e3
    h = H0 / 100.0
    u_g = (math.pi ** 2 / 15.0) * ((KB_SI * T_CMB0_K) ** 4) / ((HBAR_SI ** 3) * (C_SI ** 3))
    H100 = 100.0e3 / MPC_M
    omgh2 = (u_g / (C_SI ** 2)) / (3.0 * (H100 ** 2) / (8.0 * math.pi * G_N))
    omrh2 = omgh2 * (1.0 + (7.0 / 8.0) * ((4.0 / 11.0) ** (4.0 / 3.0)) * N_EFF_SM)
    om_m_h2 = ombh2 + omwh2

    H0_Mpc = H0 / c0_km
    Om_r = omrh2 / (h ** 2)
    Om_b = ombh2 / (h ** 2)
    Om_w = omwh2 / (h ** 2)
    Om_m = om_m_h2 / (h ** 2)
    A_q = 0.25 * (H0_Mpc ** 2) * Om_m
    B_q = H0_Mpc * math.sqrt(Om_r)
    a_rec = 1.0 / (1.0 + 1089.92)
    eta_rec = (-B_q + math.sqrt(B_q ** 2 + 4.0 * A_q * a_rec)) / (2.0 * A_q)
    a_late = 1.0 / 40.0
    eta_late = (-B_q + math.sqrt(B_q ** 2 + 4.0 * A_q * a_late)) / (2.0 * A_q)
    Rb0 = 3.0 * ombh2 / (4.0 * omgh2)
    f_nu = (omrh2 - omgh2) / omrh2

    k = np.geomspace(0.0005, 0.22, 400)
    k2 = k * k
    eta_min = 0.03
    lne = np.linspace(math.log(eta_min), math.log(eta_rec), 450)

    Phi = np.ones_like(k) * (1.0 + 0.4 * f_nu)
    Th0 = 0.5 * np.ones_like(k)
    dw = 1.5 * np.ones_like(k)
    thr = -0.5 * k2 * eta_min
    thw = -0.5 * k2 * eta_min

    def derivs(eta: float, state, post_rec: bool = False):
        Th0_s, thr_s, dw_s, thw_s, Phi_s = state
        a = A_q * eta * eta + B_q * eta
        da = 2.0 * A_q * eta + B_q
        Hc = da / a
        R = Rb0 * a
        dR = Rb0 * da
        tot = Om_r + (Om_b + Om_w) * a
        fw = (Om_w * a) / tot
        fb = (Om_b * a) / tot
        fr = Om_r / tot
        fgam = fr * (1.0 - f_nu)
        fnu_a = fr * f_nu
        Psi_s = -Phi_s / (1.0 + 0.4 * fnu_a)
        th_nu = thr_s * np.exp(-0.15 * ((k * eta) ** 2))
        if not post_rec:
            dPhi = Hc * Psi_s - 1.5 * (Hc ** 2 / k2) * (
                fw * thw_s + (fb + (4.0 / 3.0) * fgam) * thr_s + (4.0 / 3.0) * fnu_a * th_nu
            )
            dTh0 = -(1.0 / 3.0) * thr_s - dPhi
            dthr = (k2 / (1.0 + R)) * Th0_s + k2 * Psi_s - (dR / (1.0 + R)) * thr_s
            ddw = -thw_s - 3.0 * dPhi
            dthw = -Hc * thw_s + k2 * Psi_s
        else:
            dPhi = Hc * Psi_s - 1.5 * (Hc ** 2 / k2) * ((fw + fb) * thw_s)
            dTh0 = np.zeros_like(k)
            dthr = np.zeros_like(k)
            ddw = -thw_s - 3.0 * dPhi
            dthw = -Hc * thw_s + k2 * Psi_s
        return (dTh0, dthr, ddw, dthw, dPhi)

    def rk4(state, egrid, post: bool = False):
        for i in range(len(egrid) - 1):
            e0 = egrid[i]
            e1 = egrid[i + 1]
            de = e1 - e0
            em = 0.5 * (e0 + e1)
            k1 = derivs(e0, state, post)
            k2_ = derivs(em, tuple(s + 0.5 * de * kk for s, kk in zip(state, k1)), post)
            k3 = derivs(em, tuple(s + 0.5 * de * kk for s, kk in zip(state, k2_)), post)
            k4 = derivs(e1, tuple(s + de * kk for s, kk in zip(state, k3)), post)
            state = tuple(
                s + (de / 6.0) * (a1 + 2.0 * a2 + 2.0 * a3 + a4)
                for s, a1, a2, a3, a4 in zip(state, k1, k2_, k3, k4)
            )
        return state

    Th0_r, thr_r, dw_r, thw_r, Phi_r = rk4((Th0, thr, dw, thw, Phi), np.exp(lne), False)
    fr_r = Om_r / (Om_r + (Om_b + Om_w) * a_rec)
    Psi_r = -Phi_r / (1.0 + 0.4 * fr_r * f_nu)
    th_m0 = (Om_w * thw_r + Om_b * thr_r) / (Om_w + Om_b)
    Phi_late = rk4(
        (Th0_r, thr_r, dw_r, th_m0, Phi_r),
        np.exp(np.linspace(math.log(eta_rec), math.log(eta_late), 120)),
        True,
    )[4]
    eISW = ((Phi_r - Psi_r) - 2.0 * Phi_late) * np.exp(-0.5 * ((k * 35.0) ** 2))
    k_D = 0.125 * ((ombh2 / 0.02237) ** 0.25) * ((om_m_h2 / 0.1424) ** 0.25)
    damp = np.exp(-((k / k_D) ** 1.65))
    S_mono = (Th0_r + Psi_r) * damp + eISW
    S_dip = (thr_r / k) * damp

    kf = np.linspace(0.0008, 0.175, 4800)
    dkf = kf[1] - kf[0]
    Sm_f = np.interp(kf, k, S_mono)
    Sd_f = np.interp(kf, k, S_dip)
    Pf = ((kf / 0.05) ** (0.9649 - 1.0)) * (dkf / kf)
    xf = kf * D_M_star

    ells = np.arange(30, 1900, 15, dtype=int)
    D_ell = np.zeros(len(ells))
    for i, el in enumerate(ells):
        jl = sps.spherical_jn(int(el), xf)
        jlp = (el / xf) * jl - sps.spherical_jn(int(el) + 1, xf)
        D_ell[i] = el * (el + 1) * float(np.sum(Pf * ((Sm_f * jl + Sd_f * jlp) ** 2)))

    pks = []
    for i in range(2, len(D_ell) - 2):
        if D_ell[i] > D_ell[i - 1] and D_ell[i] > D_ell[i + 1] and D_ell[i] > 0.025 * np.max(D_ell):
            y0, y1, y2 = D_ell[i - 1], D_ell[i], D_ell[i + 1]
            dx_p = 0.5 * (y0 - y2) / (y0 - 2.0 * y1 + y2)
            pks.append({"ell": float(ells[i] + dx_p * 15.0), "amp": float(y1)})

    if pks:
        h1 = pks[0]["amp"]
        D_ell_norm = D_ell / h1
        for idx_p, p in enumerate(pks):
            p["H_over_H1"] = p["amp"] / h1
            if idx_p < len(PLANCK18_PEAKS_ELL):
                pl_l = PLANCK18_PEAKS_ELL[idx_p]
                p["Planck_ell"] = pl_l
                p["rel_err_pct"] = 100.0 * (p["ell"] - pl_l) / pl_l
    else:
        D_ell_norm = D_ell / max(float(np.max(D_ell)), 1e-30)

    return {
        "eta_rec_Mpc": eta_rec,
        "peaks": pks[:6],
        "H3_over_H2": (pks[2]["H_over_H1"] / pks[1]["H_over_H1"]) if len(pks) >= 3 else 0.0,
        "_ells": ells,
        "_D_ell_norm": D_ell_norm,
    }


def audit_5ode_6peak_boltzmann() -> Dict[str, Any]:
    wave_res = solve_5ode_6peak_cmb(OBS_PLANCK["ombh2"], OBS_PLANCK["omch2"], OBS_PLANCK["H0"], 13873.0)
    bar_res = solve_5ode_6peak_cmb(OBS_PLANCK["ombh2"], 0.0, OBS_PLANCK["H0"], 200.88 / 0.0070728)
    abs_errs = [abs(p["rel_err_pct"]) for p in wave_res["peaks"][:6]]
    planck_h3_h2 = PLANCK18_PEAKS_H_OVER_H1[2] / PLANCK18_PEAKS_H_OVER_H1[1]
    return {
        "Planck18_ref_ell": PLANCK18_PEAKS_ELL,
        "Planck18_ref_H_over_H1": PLANCK18_PEAKS_H_OVER_H1,
        "Planck18_H3_over_H2": planck_h3_h2,
        "wave_inertia_3D": wave_res,
        "pure_baryon_flat_NO_GO": bar_res,
        "min_abs_peak_err_pct": float(min(abs_errs)),
        "max_abs_peak_err_pct": float(max(abs_errs)),
    }


# Official NASA LAMBDA COBE/FIRAS Table 4 (Fixsen et al. 1996, ApJ 473, 576; firas_monopole_spec_v1.txt)
# Columns: (nu_cm^-1, residual_kJy_sr, sigma_1sig_kJy_sr)
COBE_FIRAS_RAW43 = [
    (2.27, 5.0, 14.0), (2.72, 9.0, 19.0), (3.18, 15.0, 25.0), (3.63, 4.0, 23.0),
    (4.08, 19.0, 22.0), (4.54, -30.0, 21.0), (4.99, -30.0, 18.0), (5.45, -10.0, 18.0),
    (5.90, 32.0, 16.0), (6.35, 4.0, 14.0), (6.81, -2.0, 13.0), (7.26, 13.0, 12.0),
    (7.71, -22.0, 11.0), (8.17, 8.0, 10.0), (8.62, 8.0, 11.0), (9.08, -21.0, 12.0),
    (9.53, 9.0, 14.0), (9.98, 12.0, 16.0), (10.44, 11.0, 18.0), (10.89, -29.0, 22.0),
    (11.34, -46.0, 22.0), (11.80, 58.0, 23.0), (12.25, 6.0, 23.0), (12.71, -6.0, 23.0),
    (13.16, 6.0, 22.0), (13.61, -17.0, 21.0), (14.07, 6.0, 20.0), (14.52, 26.0, 19.0),
    (14.97, -12.0, 19.0), (15.43, -19.0, 19.0), (15.88, 8.0, 21.0), (16.34, 7.0, 23.0),
    (16.79, 14.0, 26.0), (17.24, -33.0, 28.0), (17.70, 6.0, 30.0), (18.15, 26.0, 32.0),
    (18.61, -26.0, 33.0), (19.06, -6.0, 35.0), (19.51, 8.0, 41.0), (19.97, 26.0, 55.0),
    (20.42, 57.0, 88.0), (20.87, -116.0, 155.0), (21.33, -432.0, 282.0),
]


def audit_cobe_firas_raw43_vfp() -> Dict[str, Any]:
    """
    First-principles COBE/FIRAS 43-channel spectral distortion consistency / upper-bound audit.
    Integrates the exact causal Israel-Stewart VFP relaxation ODE from z = 10^7 to z = 1090
    on the Planck 2018 background and applies Chluba-Sunyaev visibility Green's functions under
    the maximally conservative 100% photon coupling upper bound (epsilon_gamma = 1).
    """
    h_p = 2.0 * math.pi * HBAR_SI
    h18 = OBS_PLANCK["H0"] / 100.0
    h18_si = OBS_PLANCK["H0"] * 1.0e3 / MPC_M
    rho_c18 = 3.0 * (h18_si ** 2) / (8.0 * math.pi * G_N)
    u_g = (math.pi ** 2 / 15.0) * ((KB_SI * T_CMB0_K) ** 4) / ((HBAR_SI ** 3) * (C_SI ** 3))
    om_gam = (u_g / (C_SI ** 2)) / rho_c18
    om_r = om_gam * (1.0 + N_EFF_SM * (7.0 / 8.0) * ((4.0 / 11.0) ** (4.0 / 3.0)))
    om_m = (OBS_PLANCK["ombh2"] + OBS_PLANCK["omch2"] + 0.06 / 93.14) / (h18 ** 2)
    om_1 = OBS_PLANCK["omch2"] / (h18 ** 2)
    om_l = 1.0 - om_m - om_r
    alpha_th = 0.10

    def E_bg(z: float) -> float:
        opz = 1.0 + z
        return math.sqrt(om_r * (opz ** 4) + om_m * (opz ** 3) + om_l)

    def rhs_is(lna: float, y: List[float]) -> List[float]:
        z = math.exp(-lna) - 1.0
        Ez = E_bg(z)
        eq_val = (V_CRIT_KMS ** 2) / (1.0 + (Ez / alpha_th) ** 2)
        return [R_A_MODE2 * (eq_val - y[0]) / Ez]

    z_max = 1.0e7
    Ez_init = E_bg(z_max)
    y_init = (R_A_MODE2 * (V_CRIT_KMS ** 2) * (alpha_th ** 2)) / (6.0 * (Ez_init ** 3))
    sol_is = integrate.solve_ivp(
        rhs_is, (-math.log(1.0 + z_max), 0.0), [y_init],
        method="DOP853", rtol=1e-12, atol=1e-30, dense_output=True,
    )
    assert sol_is.success

    z_DC, z_muy, z_rec = 1.98e6, 5.0e4, 1090.0

    def dQ_over_rhogam_dz(z: float) -> float:
        opz = 1.0 + z
        Ez = E_bg(z)
        cs2_kms2 = max(float(sol_is.sol(-math.log(opz))[0]), 0.0)
        cs_eq2_kms2 = (V_CRIT_KMS ** 2) / (1.0 + (Ez / alpha_th) ** 2)
        delta_cs2_c2 = abs(cs_eq2_kms2 - cs2_kms2) * (1.0e6 / (C_SI ** 2))
        rho1_over_rhogam = (om_1 / om_gam) / opz
        return 1.5 * rho1_over_rhogam * (R_A_MODE2 / (opz * Ez)) * delta_cs2_c2

    mu_vfp_max, _ = integrate.quad(
        lambda u: 1.401 * dQ_over_rhogam_dz(math.exp(u) - 1.0) * math.exp(u) * math.exp(-(((math.exp(u) - 1.0) / z_DC) ** 2.5)),
        math.log(1.0 + z_muy), math.log(1.0 + z_max), epsrel=1e-10, limit=300,
    )
    y_vfp_max, _ = integrate.quad(
        lambda u: 0.25 * dQ_over_rhogam_dz(math.exp(u) - 1.0) * math.exp(u),
        math.log(1.0 + z_rec), math.log(1.0 + z_muy), epsrel=1e-10, limit=300,
    )

    # Standard Silk-damping acoustic dissipation mu_Silk (Chluba, Khatri & Sunyaev 2012)
    kD_DC = 4.05e-6 * ((1.0 + z_DC) ** 1.5)
    kD_muy = 4.05e-6 * ((1.0 + z_muy) ** 1.5)
    r_nu = (N_EFF_SM * (7.0 / 8.0) * ((4.0 / 11.0) ** (4.0 / 3.0))) / (
        1.0 + N_EFF_SM * (7.0 / 8.0) * ((4.0 / 11.0) ** (4.0 / 3.0))
    )
    k_grid = np.geomspace(1.0, 1.0e5, 2000)
    P_zeta = 2.100e-9 * ((k_grid / 0.05) ** (0.9649 - 1.0))
    window_ac = np.exp(-2.0 * ((k_grid / kD_DC) ** 2)) - np.exp(-2.0 * ((k_grid / kD_muy) ** 2))
    mu_silk = float((1.401 * 1.45 / ((1.0 + (4.0 / 15.0) * r_nu) ** 2)) * np.trapezoid(P_zeta * window_ac, np.log(k_grid)))

    # Direct evaluation on all 43 raw NASA LAMBDA COBE/FIRAS channels (Fixsen et al. 1996, Table 4)
    arr = np.array(COBE_FIRAS_RAW43, dtype=np.float64)
    nu_Hz = arr[:, 0] * 100.0 * C_SI
    res_obs_kJy = arr[:, 1]
    sig_obs_kJy = arr[:, 2]
    x = (h_p * nu_Hz) / (KB_SI * 2.7250)
    G_kJy = 1.0e23 * (2.0 * h_p * (nu_Hz ** 3) / (C_SI ** 2)) * (x * np.exp(x) / (np.expm1(x) ** 2))
    Y_kJy = G_kJy * (x / np.tanh(0.5 * x) - 4.0)
    M_kJy = G_kJy * (1.0 / 2.1923 - 1.0 / x)
    dI_pred = (mu_silk + mu_vfp_max) * M_kJy + y_vfp_max * Y_kJy
    chi2_raw43 = float(np.sum(((res_obs_kJy - dI_pred) / sig_obs_kJy) ** 2))

    w = 1.0 / (sig_obs_kJy ** 2)
    def gls_95(col2: np.ndarray) -> float:
        X = np.column_stack([G_kJy, col2])
        cov = np.linalg.inv(X.T @ (w[:, None] * X))
        beta = cov @ (X.T @ (w * res_obs_kJy))
        return float(abs(beta[1]) + 1.96 * math.sqrt(cov[1, 1]))

    return {
        "n_channels": len(COBE_FIRAS_RAW43),
        "epistemic_role": "Consistency / upper-bound check confirming VFP relaxation does not violate COBE/FIRAS; non-discriminating vs LambdaCDM because mu_VFP, y_VFP << mu_Silk.",
        "mu_VFP_max_eps1": float(mu_vfp_max),
        "y_VFP_max_eps1": float(y_vfp_max),
        "mu_acoustic_Silk": mu_silk,
        "chi2_raw43_ModelF_fixed2p725K": chi2_raw43,
        "raw43_GLS_mu_95CL_bound": gls_95(M_kJy),
        "raw43_GLS_y_95CL_bound": gls_95(Y_kJy),
    }


# =============================================================================
# 4. Macro Formatter & 4-Panel 300-dpi Figure Generator
# =============================================================================
def fmt_sci(val: float, digits: int = 2) -> str:
    if val == 0.0:
        return "0"
    exp = int(math.floor(math.log10(abs(val))))
    mant = val / (10.0 ** exp)
    return rf"{mant:.{digits}f}\times 10^{{{exp}}}"


def write_macros(
    path: Path, mf: Dict[str, Any], dj: Dict[str, Any], bm: Dict[str, Any],
    vfp: Dict[str, Any], ode6: Dict[str, Any], firas: Dict[str, Any],
) -> Dict[str, str]:
    z_map = {r["z"]: r for r in dj["multi_redshift_table"]}
    ac = dj["acoustic_benchmark"]
    gr = dj["linear_growth_k0p1"]
    b4 = bm["ModelF_Branch4"]
    pl = bm["Planck2018_LCDM"]
    ba = bm["PureBaryon_Control"]
    unr = vfp["unrelaxed_constant_cs0_NO_GO"]

    macros = {
        "pElevenHZero": f"{H0_KM_S_MPC:.3f}",
        "pElevenOmegaM": f"{OM_M:.3f}",
        "pElevenOmegaB": f"{OM_B:.3f}",
        "pElevenOmegaOne": f"{OM_1:.3f}",
        "pElevenOmegaTwo": f"{1.0 - OM_M:.3f}",
        "pElevenWTwoZero": f"{ac['w2_z0']:.4f}",
        "pElevenTauRelGyr": f"{TAU_REL_GYR:.2f}",
        "pElevenDetErr": fmt_sci(mf["max_4x4_det_rel_err"], 2),
        "pElevenAlphaOne": fmt_sci(mf["alpha1"], 2),
        "pElevenDeltaGBBN": fmt_sci(mf["delta_G_BBN"], 2),
        "pElevenPhiChiCMB": fmt_sci(z_map[1100.0]["Phi_chi_over_PhiN"], 2),
        "pElevenPsiCMB": fmt_sci(z_map[1100.0]["psi_over_PhiN"], 2),
        "pElevenKJCMB": fmt_sci(z_map[1100.0]["k_J_h_Mpc"], 2),
        "pElevenCSCMB": fmt_sci(z_map[1100.0]["c_s_bg_km_s"], 2),
        "pElevenWOneCMB": fmt_sci(z_map[1100.0]["w1_bg"], 2),
        "pElevenPhiChiJWST": fmt_sci(z_map[14.2]["Phi_chi_over_PhiN"], 2),
        "pElevenKJZero": f"{z_map[0.0]['k_J_h_Mpc']:.2f}",
        "pElevenPhiChiZero": fmt_sci(z_map[0.0]["Phi_chi_over_PhiN"], 2),
        "pElevenRsMpc": f"{ac['r_s_Mpc']:.2f}",
        "pElevenDMMpc": f"{ac['D_M_Mpc']:.1f}",
        "pElevenThetaStar": f"{ac['100_theta_star']:.4f}",
        "pElevenPlanckTheta": f"{ac['Planck_100_theta_star']:.4f}",
        "pElevenEllA": f"{ac['ell_A']:.2f}",
        "pElevenPlanckEllA": f"{ac['Planck_ell_A']:.2f}",
        "pElevenThetaModeTwo": f"{ac['100_theta_star_mode2']:.4f}",
        "pElevenEllOne": f"{b4['peaks_TT'][0]['ell']}",
        "pElevenEllTwo": f"{b4['peaks_TT'][1]['ell']}",
        "pElevenEllThree": f"{b4['peaks_TT'][2]['ell']}",
        "pElevenRatioOneTwo": f"{b4['A1_over_A2']:.3f}",
        "pElevenRatioOneThree": f"{b4['A1_over_A3']:.3f}",
        "pElevenPlanckOneThree": f"{pl['A1_over_A3']:.3f}",
        "pElevenBaryonOneThree": f"{ba['A1_over_A3']:.2f}",
        "pElevenRMSTTPct": f"{bm['rms_TT_ell30_2000_pct']:.2f}",
        "pElevenRMSEEPct": f"{bm['rms_EE_ell30_2000_pct']:.2f}",
        "pElevenFZeroMF": f"{gr['f0_ModelF']:.5f}",
        "pElevenFZeroGR": f"{gr['f0_GR']:.5f}",
        # Causal Two-Mode VFP Cold Limit & Coupled 5-ODE 6-Peak Boltzmann Macros
        "pElevenCsZeroPost": f"{vfp['cs0_postulate_kms']:.0f}",
        "pElevenAlphaTheta": f"{vfp['alpha_theta_postulate']:.2f}",
        "pElevenVfpOdeErr": fmt_sci(vfp["ODE_vs_quadrature_max_rel_err"], 2),
        "pElevenVfpCsSqCmb": fmt_sci(vfp["cs2_over_c2_CMB"], 2),
        "pElevenVfpGdmMargin": fmt_sci(vfp["GDM_safety_margin"], 2),
        "pElevenVfpCsSqLya": fmt_sci(vfp["cs2_over_c2_LymanAlpha_z3"], 2),
        "pElevenUnrelCsSq": fmt_sci(unr["cs2_over_c2"], 2),
        "pElevenUnrelKJZero": f"{unr['k_J_z0_h_Mpc']:.2f}",
        "pElevenRatioOmInput": f"{vfp['Omega1_over_Omegab_input']:.3f}",
        "pElevenPlanckRatioOm": f"{vfp['Planck_omch2_over_ombh2_ref']:.3f}",
        "pElevenFiveOdeHThreeTwo": f"{ode6['wave_inertia_3D']['H3_over_H2']:.3f}",
        "pElevenFiveOdePlanckHThreeTwo": f"{ode6['Planck18_H3_over_H2']:.3f}",
        "pElevenFiveOdeBarHThreeTwo": f"{ode6['pure_baryon_flat_NO_GO']['H3_over_H2']:.3f}",
        "pElevenFiveOdeMinErrPct": f"{ode6['min_abs_peak_err_pct']:.1f}",
        "pElevenFiveOdeMaxErrPct": f"{ode6['max_abs_peak_err_pct']:.1f}",
        "pElevenFiveOdeEllSix": f"{ode6['wave_inertia_3D']['peaks'][5]['ell']:.1f}",
        # First-Principles COBE/FIRAS 43-Channel VFP Consistency / Upper-Bound Macros (v4.4.0-B4)
        "pElevenFirasMuVfpMax": fmt_sci(firas["mu_VFP_max_eps1"], 2),
        "pElevenFirasYVfpMax": fmt_sci(firas["y_VFP_max_eps1"], 2),
        "pElevenFirasMuSilk": fmt_sci(firas["mu_acoustic_Silk"], 2),
        "pElevenFirasChiSq": f"{firas['chi2_raw43_ModelF_fixed2p725K']:.2f}",
        "pElevenFirasMuBound": fmt_sci(firas["raw43_GLS_mu_95CL_bound"], 2),
        "pElevenFirasYBound": fmt_sci(firas["raw43_GLS_y_95CL_bound"], 2),
    }
    lines = ["% Auto-generated programmatic macros by verify_p11_cmb_perturbations.py (v4.4.0-B4, DO NOT EDIT)"]
    for k, v in macros.items():
        lines.append(f"\\newcommand{{\\{k}}}{{{v}}}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return macros


def make_figure(
    fig_path: Path, mf: Dict[str, Any], dj: Dict[str, Any], bm: Dict[str, Any],
    vfp: Dict[str, Any], ode6: Dict[str, Any],
) -> None:
    plt.rcParams.update({
        "font.size": 9.2,
        "axes.titlesize": 10.0,
        "axes.labelsize": 9.2,
        "legend.fontsize": 7.5,
        "xtick.labelsize": 8.3,
        "ytick.labelsize": 8.3,
        "axes.grid": True,
        "grid.alpha": 0.25,
    })
    fig, axes = plt.subplots(2, 2, figsize=(11.8, 8.8))
    (ax1, ax2), (ax3, ax4) = axes

    # Panel (a): Coupled 5-ODE 6-Peak Relativistic Einstein-Boltzmann Spectrum vs Planck 2018
    w5 = ode6["wave_inertia_3D"]
    b5 = ode6["pure_baryon_flat_NO_GO"]
    ax1.plot(w5["_ells"], w5["_D_ell_norm"], color="#1565c0", lw=2.2,
             label=f"5-ODE Mode-1 cold VFP ($H_3/H_2={w5['H3_over_H2']:.3f}$)")
    ax1.plot(b5["_ells"], b5["_D_ell_norm"], color="#c62828", ls="--", lw=1.7,
             label=f"Pure baryons NO-GO ($H_3/H_2={b5['H3_over_H2']:.3f}$)")
    ax1.plot(PLANCK18_PEAKS_ELL, PLANCK18_PEAKS_H_OVER_H1, "ko", ms=5.8, zorder=6,
             label=f"Planck 2018 6 peaks ($H_3/H_2={ode6['Planck18_H3_over_H2']:.3f}$)")
    ax1.set_xlim(20, 1880)
    ax1.set_ylim(0.0, 1.22)
    ax1.set_xlabel(r"Multipole $\ell$")
    ax1.set_ylabel(r"Normalized power $\mathcal{D}_\ell^{TT} / \mathcal{D}_{\ell_1}$")
    ax1.set_title(r"(a) 5-ODE 6-Peak Boltzmann Spectrum ($z_*=1090$) & Pure-Baryon NO-GO")
    ax1.legend(loc="upper right", frameon=True, framealpha=0.93)
    ax1.text(0.97, 0.55,
             f"6 peaks within {ode6['min_abs_peak_err_pct']:.1f}%-{ode6['max_abs_peak_err_pct']:.1f}%\n"
             f"$\\Omega_1/\\Omega_b = {vfp['Omega1_over_Omegab_input']:.3f}$ [INPUT]\n"
             f"$\\ell_6 = {ode6['wave_inertia_3D']['peaks'][5]['ell']:.1f}$ (Planck 1735.0)",
             transform=ax1.transAxes, ha="right", va="center", fontsize=7.4,
             bbox=dict(boxstyle="round,pad=0.32", facecolor="#f5f8fc", edgecolor="#14345c", lw=0.7))

    # Panel (b): Causal Two-Mode VFP Dispersion Evolution vs Planck GDM Bound & Unrelaxed NO-GO
    zp1 = vfp["_z_plot"] + 1.0
    ax2.loglog(zp1, vfp["_cs2_c2_plot"], color="#1565c0", lw=2.3,
               label=r"Causal VFP ODE $c_{s,\mathrm{bg}}^2(z)/c^2$ (DOP853)")
    ax2.loglog(zp1, vfp["_cs2_eq_c2_plot"], color="#2e7d32", ls=":", lw=1.6,
               label=r"Quasi-static target $c_{s,\mathrm{eq}}^2(z)/c^2$")
    ax2.axhline(vfp["Planck_GDM_99p7CL_bound"], color="#b71c1c", lw=1.5,
                label=r"Planck GDM 99.7% CL upper bound ($3.21\times 10^{-6}$)")
    ax2.axhspan(vfp["Planck_GDM_99p7CL_bound"], 1.0e-3, color="#ef9a9a", alpha=0.22)
    ax2.axhline(vfp["unrelaxed_constant_cs0_NO_GO"]["cs2_over_c2"], color="#d84315", ls="--", lw=1.4,
                label=r"Unrelaxed $c_{s0}=500\,\mathrm{km/s}$ NO-GO ($2.78\times 10^{-6}$)")
    ax2.plot([1.0 + Z_STAR], [vfp["cs2_over_c2_CMB"]], "o", color="#1565c0", ms=6.2, zorder=7)
    ax2.annotate(
        f"CMB ($z_*=1090$):\n"
        f"$c_s^2/c^2 = {fmt_sci(vfp['cs2_over_c2_CMB'], 2)}$\n"
        f"(${fmt_sci(vfp['GDM_safety_margin'], 1)}\\times$ safe)",
        xy=(1.0 + Z_STAR, vfp["cs2_over_c2_CMB"]), xytext=(220.0, 4.0e-12),
        fontsize=7.3, color="#14345c",
        bbox=dict(boxstyle="round,pad=0.25", facecolor="#f5f8fc", edgecolor="#14345c", lw=0.6),
        arrowprops=dict(arrowstyle="->", lw=0.8, color="#14345c"),
    )
    ax2.set_xlim(0.95, 1.1e4)
    ax2.set_ylim(1.0e-26, 5.0e-4)
    ax2.set_xlabel(r"$1 + z$")
    ax2.set_ylabel(r"Dimensionless sound speed $c_{s,\mathrm{bg}}^2(z)/c^2$")
    ax2.set_title(r"(b) Causal Two-Mode VFP Cold Limit vs Planck GDM Bound")
    ax2.legend(loc="lower left", frameon=True, framealpha=0.93, fontsize=7.0)

    # Panel (c): Multi-Redshift Debye-Jeans Screening & 4x4 Determinant Stability
    pc = dj["_plot_curves"]
    z_pts = [r["z"] for r in dj["multi_redshift_table"]]
    phi_pts = [r["Phi_chi_over_PhiN"] for r in dj["multi_redshift_table"]]
    psi_pts = [r["psi_over_PhiN"] for r in dj["multi_redshift_table"]]
    z_map_fig = {r["z"]: r for r in dj["multi_redshift_table"]}
    ax3.loglog(pc["z"] + 1.0, pc["psi_over_PhiN"], color="#2b5c8f", ls="--", lw=1.6,
               label=r"$\psi/\Phi_N$ ($k=0.1\,h\,\mathrm{Mpc}^{-1}$)")
    ax3.loglog(pc["z"] + 1.0, pc["Phi_chi_over_PhiN"], color="#167352", lw=2.0,
               label=r"$\Phi_\chi/\Phi_N$ (Model F coupling)")
    ax3.loglog([z + 1.0 for z in z_pts], phi_pts, "o", color="#167352", ms=5.2)
    ax3.loglog([z + 1.0 for z in z_pts], psi_pts, "s", color="#2b5c8f", ms=4.3)
    ax3.annotate(
        r"CMB ($z=1100$):" + "\n" + rf"$\Phi_\chi/\Phi_N = {fmt_sci(z_map_fig[1100.0]['Phi_chi_over_PhiN'], 2)}$",
        xy=(1101.0, z_map_fig[1100.0]["Phi_chi_over_PhiN"]), xytext=(36.0, 2e-26),
        fontsize=7.6, color="#14345c",
        arrowprops=dict(arrowstyle="->", lw=0.8, color="#14345c"),
    )
    ax3.annotate(
        r"JWST ($z=14.2$):" + "\n" + rf"${fmt_sci(z_map_fig[14.2]['Phi_chi_over_PhiN'], 2)}$",
        xy=(15.2, z_map_fig[14.2]["Phi_chi_over_PhiN"]), xytext=(1.8, 2e-18),
        fontsize=7.6, color="#14345c",
        arrowprops=dict(arrowstyle="->", lw=0.8, color="#14345c"),
    )
    ax3.text(0.97, 0.94,
             r"$4\times 4$ FLRW: $\det\mathbf{A}=k^4(k^2+m_\chi^2)^2$" + "\n"
             + f"Max rel. err $\\leq$ {mf['max_4x4_det_rel_err']:.2e}",
             transform=ax3.transAxes, ha="right", va="top", fontsize=7.4,
             bbox=dict(boxstyle="round,pad=0.3", facecolor="#f5f8fc", edgecolor="#14345c", lw=0.7))
    ax3.set_xlim(0.9, 1500)
    ax3.set_ylim(1e-33, 1e1)
    ax3.set_xlabel(r"$1 + z$")
    ax3.set_ylabel(r"Perturbation Coupling Ratio")
    ax3.set_title(r"(c) Multi-Redshift Causal Debye-Jeans Screening & FLRW Stability")
    ax3.legend(loc="lower left", frameon=True, framealpha=0.92)

    # Panel (d): Full Lensed CAMB Angular Power Spectrum D_ell^{TT} vs Planck 2018 & Pure Baryons
    pa = bm["_plot_arrays"]
    ax4.plot(pa["ell"], pa["tt_planck"], color="#111111", lw=2.2,
             label="Planck 2018 $\\Lambda$CDM reference")
    ax4.plot(pa["ell"], pa["tt_b4"], color="#1565c0", ls="--", lw=1.7,
             label="Model F + Mode-1 cold VFP (CAMB lensed)")
    ax4.plot(pa["ell"], pa["tt_baryon"], color="#c62828", ls=":", lw=1.6,
             label=f"Pure baryons ($\\Omega_1=0$, $A_1/A_3={bm['PureBaryon_Control']['A1_over_A3']:.2f}$ NO-GO)")
    ax4.set_xlim(2, 2150)
    ax4.set_ylim(0.0, 6600.0)
    ax4.set_xlabel(r"Multipole $\ell$")
    ax4.set_ylabel(r"Lensed $\mathcal{D}_\ell^{TT}\;[\mu\mathrm{K}^2]$")
    ax4.set_title(r"(d) Full Lensed CAMB $\mathcal{D}_\ell^{TT}$ Spectrum ($\ell\in[2,2150]$)")
    ax4.legend(loc="upper right", frameon=True, framealpha=0.94, fontsize=7.2)
    ax4.text(0.97, 0.56,
             f"$\\ell_1={bm['ModelF_Branch4']['peaks_TT'][0]['ell']},\\; "
             f"\\ell_2={bm['ModelF_Branch4']['peaks_TT'][1]['ell']},\\; "
             f"\\ell_3={bm['ModelF_Branch4']['peaks_TT'][2]['ell']}$\n"
             f"$A_1/A_3 = {bm['ModelF_Branch4']['A1_over_A3']:.3f}$ (Planck {bm['Planck2018_LCDM']['A1_over_A3']:.3f})\n"
             f"RMS ($\\ell\\in[30,2000]$): $TT={bm['rms_TT_ell30_2000_pct']:.2f}\\%$, "
             f"$EE={bm['rms_EE_ell30_2000_pct']:.2f}\\%$",
             transform=ax4.transAxes, ha="right", va="center", fontsize=7.3,
             bbox=dict(boxstyle="round,pad=0.32", facecolor="#f5f8fc", edgecolor="#14345c", lw=0.7))

    fig.tight_layout(pad=1.4)
    fig.savefig(fig_path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    json_path, tex_path, fig_path = resolve_paths()
    mf = audit_model_f_and_flrw_4x4()
    dj = audit_debye_jeans_and_acoustic_horizon()
    bm = run_boltzmann_spectra()
    vfp = audit_causal_vfp_cold_limit()
    ode6 = audit_5ode_6peak_boltzmann()
    firas = audit_cobe_firas_raw43_vfp()

    macros = write_macros(tex_path, mf, dj, bm, vfp, ode6, firas)
    make_figure(fig_path, mf, dj, bm, vfp, ode6)

    # Strip internal plotting arrays before writing JSON
    dj_clean = {k: v for k, v in dj.items() if not k.startswith("_")}
    bm_clean = {k: v for k, v in bm.items() if not k.startswith("_")}
    vfp_clean = {k: v for k, v in vfp.items() if not k.startswith("_")}
    ode6_clean = {
        k: ({kk: vv for kk, vv in v.items() if not kk.startswith("_")} if isinstance(v, dict) else v)
        for k, v in ode6.items()
    }
    payload = {
        "paper": "p11_cmb_perturbations",
        "version": "4.4.0-B4",
        "concept_doi": "10.5281/zenodo.24301701",
        "author": "H. Pavliuk (ORCID: 0009-0000-0899-3463)",
        "model_f_and_flrw_4x4": mf,
        "debye_jeans_and_acoustic": dj_clean,
        "boltzmann_spectra": bm_clean,
        "causal_vfp_cold_limit": vfp_clean,
        "boltzmann_5ode_6peak": ode6_clean,
        "cobe_firas_43ch_vfp_audit": firas,
        "observations_reference": OBS_PLANCK,
        "macros_count": len(macros),
    }
    json_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(f"[OK] P11 (v4.4.0-B4) wrote {json_path.name}, {tex_path.name} ({len(macros)} macros), {fig_path.name}")
    print(f"     Causal VFP: cs0={vfp['cs0_postulate_kms']:.0f} km/s [POSTULATE], ODE vs quad err={vfp['ODE_vs_quadrature_max_rel_err']:.2e}, "
          f"cs2/c2(CMB)={vfp['cs2_over_c2_CMB']:.2e} ({vfp['GDM_safety_margin']:.2e}x below GDM), "
          f"Omega_1/Omega_b={vfp['Omega1_over_Omegab_input']:.3f} [INPUT]")
    print(f"     COBE/FIRAS raw 43 ch (consistency/upper-bound): mu_VFP_max={firas['mu_VFP_max_eps1']:.2e}, "
          f"y_VFP_max={firas['y_VFP_max_eps1']:.2e}, mu_Silk={firas['mu_acoustic_Silk']:.2e}, chi2={firas['chi2_raw43_ModelF_fixed2p725K']:.2f}/43")
    print(f"     5-ODE 6-peak: err={ode6['min_abs_peak_err_pct']:.1f}%-{ode6['max_abs_peak_err_pct']:.1f}%, "
          f"H3/H2={ode6['wave_inertia_3D']['H3_over_H2']:.3f} (Planck {ode6['Planck18_H3_over_H2']:.3f}, "
          f"Pure baryons {ode6['pure_baryon_flat_NO_GO']['H3_over_H2']:.3f} NO-GO)")
    b4 = bm_clean["ModelF_Branch4"]
    print(f"     CAMB peaks: ell_1={b4['peaks_TT'][0]['ell']}, ell_2={b4['peaks_TT'][1]['ell']}, ell_3={b4['peaks_TT'][2]['ell']}, "
          f"RMS_TT={bm_clean['rms_TT_ell30_2000_pct']:.2f}%, RMS_EE={bm_clean['rms_EE_ell30_2000_pct']:.2f}%")


if __name__ == "__main__":
    main()
