#!/usr/bin/env python3
"""
Second Edition Chapter 6 Verification Engine: Precision Cosmology, CMB, S8, JWST & KBC Void.
Pure NumPy + SciPy (zero SymPy; optional CAMB for full side-by-side LambdaCDM vs Model F
JWST UVLF check). Runnable under `python -I` in both full and restricted sandboxes.

Audits:
  1. Master-macro ledger presence for all 162 Chapter 6 macros (P11: 58, P12: 31, P13: 31, P14: 42).
  2. Sec. 6.1: Einstein-Aether viable window & luminal spin-0 curve; 4x4 FLRW constraint matrix
     det(A) = k^4(k^2 + m_chi^2)^2 over 9 decades; causal Israel-Stewart VFP ODE (DOP853) vs
     exact analytical integrating-factor quadrature; Planck GDM 99.7% CL bound margin (Thomas+ 2016);
     multi-redshift Debye-Jeans screening; acoustic horizon r_s, D_M, 100*theta_*, ell_A.
  3. Sec. 6.2: Linear growth ODE preservation at k = 0.1 h/Mpc; halo retention threshold M_thr;
     S_8 pulls against Planck 2018, KiDS-Legacy 2025, DES Y6 3x2pt (2026), DES-Y3, KiDS-1000,
     HSC-Y3; two-fluid Lyman-alpha half-mode k_{1/2}(z=3.0) and Irsic+ 2017 (95% CL) margin.
  4. Sec. 6.3: Causal halo relaxation lag catalog; two-fluid linear transfer T^2(k=5, z=14.2);
     side-by-side LambdaCDM vs Model F + Lag vs No-Lag vs Pure-Baryon UVLF across
     eps_* in {0.03, 0.05, 0.10, 0.15, 0.20, 0.30} (when CAMB is installed).
  5. Sec. 6.4: Global Mode-2 background; exact nonlinear spherical top-hat KBC void ODE across
     delta_void in {-0.15, -0.20, -0.30, -0.38, -0.45} for pure GR and Model F, reporting
     exact Delta H_0 fractions of (SH0ES - global) and (SH0ES - Planck) plus pulls vs SH0ES,
     CCHP TRGB 2021, and CCHP JWST+HST TRGB 2025.
"""

from __future__ import annotations

import ctypes
import json
import math
import os
import re
import sys
from pathlib import Path
from typing import Any, Dict, List, Tuple

# Windows ASCII 8.3 short-path shim for CAMB Fortran DLL when available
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
from scipy.optimize import brentq

try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    HAS_MPL = True
except Exception:
    HAS_MPL = False

try:
    import camb  # type: ignore
    HAS_CAMB = True
except Exception:
    HAS_CAMB = False


# =============================================================================
# Physical & Canonical Background Constants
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
OM_M = OM_B + OM_1          # 0.310
OM_R = 9.15e-5
OM_2 = 1.0 - OM_M - OM_R    # 0.6899085
OM_2_FLAT = 1.0 - OM_M      # 0.690
OM_GAM = 2.473e-5 / (H_VAL ** 2)
F_1 = OM_1 / OM_M
F_B = OM_B / OM_M
Z_STAR = 1089.9

R_A_MODE2 = 1.96
W_AMP_MODE2 = 0.14
TAU_REL_S = 1.0 / (R_A_MODE2 * H0_SI)
TAU_REL_GYR = TAU_REL_S / GYR_S
CS0_KMS = 500.0
ALPHA_THETA = 0.10


def E_flat(z: float) -> float:
    opz = 1.0 + z
    return math.sqrt(OM_R * (opz ** 4) + OM_M * (opz ** 3) + OM_2)


def H_flat(z: float) -> float:
    return H0_SI * E_flat(z)


def cosmic_age_gyr(z: float) -> float:
    val, _ = integrate.quad(
        lambda u: 1.0 / H_flat(math.exp(u) - 1.0),
        math.log(1.0 + z),
        math.log(1.0e8),
        epsrel=1e-10,
        limit=250,
    )
    return val / GYR_S


def nu_tilde_rar(y: float) -> float:
    sy = math.sqrt(max(y, 1.0e-30))
    if sy > 500.0:
        return 0.0
    if sy < 1.0e-6:
        return 1.0 / sy
    return 1.0 / math.expm1(sy)


# =============================================================================
# 1. Master-Macro Audit (162 Chapter 6 Macros)
# =============================================================================
def audit_outputs_macros(root: Path) -> Dict[str, Any]:
    master = (root / "data" / "numbers_book_master.tex").read_text(encoding="utf-8")
    all_defs = dict(re.findall(r"\\newcommand\{\\([A-Za-z]+)\}\{([^}]*)\}", master))
    prefixes = {
        "P11": "pEleven",
        "P12": "pTwelve",
        "P13": "pThirteen",
        "P14": "pFourteen",
    }
    counts: Dict[str, int] = {}
    empty: List[str] = []
    for mod, pref in prefixes.items():
        matched = {k: v for k, v in all_defs.items() if k.startswith(pref)}
        counts[mod] = len(matched)
        for k, v in matched.items():
            if not v.strip():
                empty.append(k)
    expected = {"P11": 58, "P12": 31, "P13": 31, "P14": 42}
    ok = (counts == expected) and (len(empty) == 0)
    return {
        "counts": counts,
        "expected": expected,
        "total": sum(counts.values()),
        "empty": empty,
        "passed": ok,
    }


# =============================================================================
# 2. Sec 6.1: Einstein-Aether, 4x4 FLRW Matrix, Causal VFP ODE & Screening
# =============================================================================
def eval_aether_point(c1: float, c2: float, c3: float, c4: float) -> Dict[str, float]:
    c13 = c1 + c3
    c14 = c1 + c4
    c123 = c1 + c2 + c3
    cT2 = 1.0 / (1.0 - c13)
    cV2 = (2.0 * c1 - c13 * (2.0 * c1 - c13)) / (2.0 * c14 * (1.0 - c13))
    cS2 = (c123 * (2.0 - c14)) / (c14 * (1.0 - c13) * (2.0 + c13 + 3.0 * c2))
    alpha1 = -8.0 * (c3 * c3 + c1 * c4) / (2.0 * c1 - c1 * c1 + c3 * c3)
    alpha2 = 0.5 * alpha1 - (c1 + 2.0 * c3 - c4) * (2.0 * c1 + 3.0 * c2 + c3 + c4) / (c123 * (2.0 - c14))
    dG_BBN = (1.0 - 0.5 * c14) / (1.0 + 0.5 * (c13 + 3.0 * c2)) - 1.0
    beta_pec = 600.0e3 / C_SI
    eta_ae_bar = 2.0 * (beta_pec ** 2) / (3.0 * c2)
    eta_ae_max = 2.0 * (beta_pec ** 2) / c2
    return {
        "c13": c13,
        "c14": c14,
        "c2": c2,
        "cT2": cT2,
        "cV2": cV2,
        "cS2": cS2,
        "alpha1": alpha1,
        "alpha2": alpha2,
        "delta_G_BBN": dG_BBN,
        "eta_ae_bar_600kms": eta_ae_bar,
        "eta_ae_max_600kms": eta_ae_max,
    }


def audit_sec61_cmb() -> Dict[str, Any]:
    # 2a. Einstein-Aether benchmarks
    c14_lum = 1.0e-7
    ae_luminal = eval_aether_point(2.0 * c14_lum, c14_lum / (1.0 - 2.0 * c14_lum), -2.0 * c14_lum, -c14_lum)
    ae_window = eval_aether_point(1.0e-3, 1.0e-3, -1.0e-3, -1.0e-3 + 1.0e-10)
    ae_ok = (
        abs(ae_luminal["cT2"] - 1.0) < 1e-15
        and abs(ae_luminal["cS2"] - 1.0) < 1e-12
        and abs(ae_luminal["alpha2"]) < 1e-22
        and abs(ae_window["cT2"] - 1.0) < 1e-15
        and abs(ae_window["alpha1"]) < 4.0e-5
        and abs(ae_window["alpha2"]) < 1.6e-9
        and abs(ae_window["delta_G_BBN"]) < 0.12
        and ae_window["eta_ae_bar_600kms"] < 0.05
    )

    # 2b. 4x4 FLRW constraint matrix determinant across 9 decades
    x_grid = np.logspace(-4, 4, 9)
    max_det_err = 0.0
    for x in x_grid:
        x2 = float(x * x)
        A = np.array([
            [0.0, -x2, 0.0, x2],
            [-x2, x2, 0.0, 0.0],
            [0.0, 0.0, 0.0, -(x2 + 1.0)],
            [x2, 0.0, -(x2 + 1.0), -x2],
        ])
        det_num = float(np.linalg.det(A))
        det_ex = (x2 ** 2) * ((x2 + 1.0) ** 2)
        max_det_err = max(max_det_err, abs(det_num - det_ex) / det_ex)

    # 2c. Causal Israel-Stewart VFP ODE (DOP853) vs exact analytical integrating-factor quadrature
    def rhs_vfp(lna: float, y: List[float]) -> List[float]:
        z = math.exp(-lna) - 1.0
        Ez = E_flat(z)
        eq_val = (CS0_KMS ** 2) / (1.0 + (Ez / ALPHA_THETA) ** 2)
        return [R_A_MODE2 * (eq_val - y[0]) / Ez]

    lna_init = -math.log(1.0 + 1.0e6)
    Ez_init = E_flat(1.0e6)
    y_init = (R_A_MODE2 * (CS0_KMS ** 2) * (ALPHA_THETA ** 2)) / (6.0 * (Ez_init ** 3))
    sol_vfp = integrate.solve_ivp(
        rhs_vfp, (lna_init, 0.0), [y_init],
        method="DOP853", rtol=1e-12, atol=1e-26, dense_output=True,
    )

    # Analytical integrating-factor quadrature on 12 benchmark redshifts
    z_bench = [1e4, 3000.0, 1100.0, 1089.9, 500.0, 100.0, 14.2, 10.6, 3.0, 1.0, 0.35, 0.0]
    # Precompute I(u) = int_{lna_init}^{u} r_a / E(e^w) dw via high-accuracy cumulative integration
    max_ode_quad_err = 0.0
    I_cache: Dict[float, float] = {}

    def I_from_init(u_hi: float) -> float:
        if u_hi not in I_cache:
            val, _ = integrate.quad(
                lambda w: R_A_MODE2 / E_flat(math.exp(-w) - 1.0),
                lna_init, u_hi, epsabs=1e-14, epsrel=1e-12, limit=300,
            )
            I_cache[u_hi] = val
        return I_cache[u_hi]

    # Use dense ODE for I(u) with rtol=1e-13 to evaluate inner integral accurately
    sol_I = integrate.solve_ivp(
        lambda u, y: [R_A_MODE2 / E_flat(math.exp(-u) - 1.0)],
        (lna_init, 0.0), [0.0],
        method="DOP853", rtol=1e-13, atol=1e-16, dense_output=True,
    )
    for zb in z_bench:
        u_b = -math.log(1.0 + zb)
        y_ode = float(sol_vfp.sol(u_b)[0])
        I_b = float(sol_I.sol(u_b)[0])

        def integrand(u: float) -> float:
            Ez = E_flat(math.exp(-u) - 1.0)
            Iu = float(sol_I.sol(u)[0])
            return (R_A_MODE2 * (CS0_KMS ** 2) * math.exp(-(I_b - Iu))) / (Ez * (1.0 + (Ez / ALPHA_THETA) ** 2))

        q_val, _ = integrate.quad(integrand, lna_init, u_b, epsabs=1e-26, epsrel=1e-11, limit=400)
        y_quad = y_init * math.exp(-I_b) + q_val
        rel = abs(y_ode - y_quad) / max(abs(y_quad), 1e-30)
        max_ode_quad_err = max(max_ode_quad_err, rel)

    # Recombination & Lyman-alpha cs^2/c^2
    cs2_zstar_kms2 = float(sol_vfp.sol(-math.log(1.0 + Z_STAR))[0])
    cs2_c2_zstar = (cs2_zstar_kms2 * 1.0e6) / (C_SI ** 2)
    gdm_bound_thomas16 = 3.21e-6  # Thomas, Kopp & Skordis 2016, ApJ 830, 155 (99.7% CL, Planck 2015 + BAO)
    gdm_margin = gdm_bound_thomas16 / cs2_c2_zstar
    cs2_z3_kms2 = float(sol_vfp.sol(-math.log(4.0))[0])
    cs2_c2_z3 = (cs2_z3_kms2 * 1.0e6) / (C_SI ** 2)

    # Multi-redshift screening audit
    screening_rows = []
    for z in [1100.0, 14.2, 3.0, 1.0, 0.0]:
        cs_kms = math.sqrt(max(float(sol_vfp.sol(-math.log(1.0 + z))[0]), 1e-30))
        cs_ms = cs_kms * 1.0e3
        rho1 = OM_1 * RHO_CRIT0 * ((1.0 + z) ** 3)
        m2 = 8.0 * math.pi * G_N * rho1 / (cs_ms ** 2)
        kp = 0.1 * (1.0 + z) * H_VAL / MPC_M
        psi_rat = (kp ** 2) / (kp ** 2 + m2)
        g_N = kp * 1.0e-5 * (C_SI ** 2)
        phi_chi_rat = (kp / (kp ** 2 + m2)) * math.sqrt(g_N * psi_rat * A0_CANON) / (1.0e-5 * (C_SI ** 2))
        kJ_hmpc = math.sqrt(0.5 * m2) * MPC_M / ((1.0 + z) * H_VAL)
        cs2_c2 = (cs_ms / C_SI) ** 2
        screening_rows.append({
            "z": z,
            "cs_bg_kms": cs_kms,
            "w1": 0.5 * cs2_c2,
            "kJ_hMpc": kJ_hmpc,
            "psi_over_PhiN": psi_rat,
            "Phi_chi_over_PhiN": phi_chi_rat,
        })

    # Acoustic horizon r_s, D_M, 100*theta_*, ell_A
    def rs_integ(a: float) -> float:
        z = (1.0 / a) - 1.0
        Rb = 0.75 * (OM_B / OM_GAM) * a
        cs_bg = 1.0 / math.sqrt(3.0 * (1.0 + Rb))
        return (C_SI / H0_SI) * cs_bg / (E_flat(z) * a * a)

    r_s_m, _ = integrate.quad(rs_integ, 0.0, 1.0 / (1.0 + Z_STAR), epsabs=1e-6, epsrel=1e-11, limit=300)
    D_M_m, _ = integrate.quad(lambda z: (C_SI / H0_SI) / E_flat(z), 0.0, Z_STAR, epsabs=1e-6, epsrel=1e-11, limit=300)
    r_s_Mpc = r_s_m / MPC_M
    D_M_Mpc = D_M_m / MPC_M
    theta_100 = 100.0 * (r_s_m / D_M_m)
    ell_A = math.pi / (r_s_m / D_M_m)

    # Dynamic Mode-2 D_M and 100*theta_*
    sol_m2 = integrate.solve_ivp(
        lambda lna, y: [-3.0 * W_AMP_MODE2 * ((OM_R * (math.exp(lna) ** -4) + OM_M * (math.exp(lna) ** -3) + y[0]) / (R_A_MODE2 ** 2))
                        / (1.0 + (OM_R * (math.exp(lna) ** -4) + OM_M * (math.exp(lna) ** -3) + y[0]) / (R_A_MODE2 ** 2)) * y[0]],
        (0.0, -math.log(1.0 + Z_STAR)), [OM_2],
        rtol=1e-11, atol=1e-14, dense_output=True,
    )
    D_M_m2_m, _ = integrate.quad(
        lambda z: (C_SI / H0_SI) / math.sqrt(OM_R * ((1.0 + z) ** 4) + OM_M * ((1.0 + z) ** 3) + float(sol_m2.sol(-math.log(1.0 + z))[0])),
        0.0, Z_STAR, epsabs=1e-6, epsrel=1e-10, limit=300,
    )
    theta_100_m2 = 100.0 * (r_s_m / D_M_m2_m)

    ok = (
        ae_ok
        and max_det_err < 1e-13
        and max_ode_quad_err < 1e-9
        and abs(cs2_c2_zstar - 9.02e-22) / 9.02e-22 < 0.01
        and abs(gdm_margin - 3.56e15) / 3.56e15 < 0.01
        and abs(r_s_Mpc - 144.56) < 0.02
        and abs(theta_100 - 1.0395) < 0.0002
        and abs(theta_100_m2 - 1.0439) < 0.0002
    )
    return {
        "aether_luminal_curve": ae_luminal,
        "aether_broad_window": ae_window,
        "max_4x4_det_rel_err": max_det_err,
        "max_vfp_ode_vs_quad_rel_err": max_ode_quad_err,
        "cs2_over_c2_zstar": cs2_c2_zstar,
        "gdm_margin_vs_Thomas2016": gdm_margin,
        "cs2_over_c2_z3": cs2_c2_z3,
        "screening_table": screening_rows,
        "r_s_Mpc": r_s_Mpc,
        "D_M_Mpc": D_M_Mpc,
        "100_theta_star": theta_100,
        "ell_A": ell_A,
        "100_theta_star_mode2": theta_100_m2,
        "passed": ok,
        "_sol_vfp": sol_vfp,
    }


# =============================================================================
# 3. Sec 6.2: Linear Growth, M_thr, S_8 Landscape (incl. KiDS-Legacy & DES Y6), Ly-a
# =============================================================================
def audit_sec62_s8_and_lya() -> Dict[str, Any]:
    # Linear growth ODE at k = 0.1 h/Mpc
    lna_grid = np.linspace(math.log(1.0e-3), 0.0, 400)

    def solve_growth(include_phi_chi: bool) -> Tuple[float, float]:
        def rhs(lna: float, y: List[float]) -> List[float]:
            D, Dp = y
            a = math.exp(lna)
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

        sol = integrate.solve_ivp(rhs, (math.log(1e-3), 0.0), [1e-3, 1e-3], t_eval=lna_grid, rtol=1e-10, atol=1e-12)
        return float(sol.y[0, -1]), float(sol.y[1, -1] / sol.y[0, -1])

    D0_gr, f0_gr = solve_growth(False)
    D0_mf, f0_mf = solve_growth(True)
    rel_D = abs(D0_mf - D0_gr) / D0_gr
    rel_f = abs(f0_mf - f0_gr) / f0_gr

    # Halo retention threshold M_thr at z = 0
    t_now = cosmic_age_gyr(0.0)
    logM_grid = np.linspace(10.5, 15.0, 36)
    f_ret_arr = []
    for lM in logM_grid:
        M = 10.0 ** float(lM)
        R200_m = ((3.0 * M * MSUN_KG) / (4.0 * math.pi * 200.0 * RHO_CRIT0)) ** (1.0 / 3.0)
        v_vir = math.sqrt(G_N * M * MSUN_KG / R200_m) / 1.0e3
        z_form = max(0.30, 0.92 * ((M / 1.0e12) ** (-0.11)))
        dt_gyr = max(0.2, t_now - cosmic_age_gyr(z_form))
        cs1 = CS0_KMS * math.sqrt(1.0 - math.exp(-dt_gyr / TAU_REL_GYR))
        f_ret_arr.append(math.exp(-0.5 * ((cs1 / max(v_vir, 1.0)) ** 2)))
    logM_thr = float(np.interp(0.5, np.array(f_ret_arr), logM_grid))

    # S_8 survey confrontation (Canonical = 0.783, Planck-Locked = 0.7944)
    s8_canon = 0.783
    s8_plock = 0.7944
    surveys = {
        "Planck2018_linear": {"val": 0.832, "err_lo": 0.013, "err_hi": 0.013},
        "KiDS_Legacy_2025": {"val": 0.815, "err_lo": 0.021, "err_hi": 0.016, "err_sym_p14": 0.020},
        "DES_Y6_3x2pt_2026": {"val": 0.789, "err_lo": 0.012, "err_hi": 0.012},
        "DES_Y6_shear_NLA_2026": {"val": 0.798, "err_lo": 0.015, "err_hi": 0.014},
        "DES_Y6_shear_TATT_2026": {"val": 0.783, "err_lo": 0.015, "err_hi": 0.019},
        "DES_Y3_3x2pt_2022": {"val": 0.776, "err_lo": 0.017, "err_hi": 0.017},
        "KiDS_1000_2021": {"val": 0.759, "err_lo": 0.024, "err_hi": 0.024},
        "HSC_Y3_2023": {"val": 0.769, "err_lo": 0.034, "err_hi": 0.034},
    }
    pulls: Dict[str, Dict[str, float]] = {}
    for name, s in surveys.items():
        dc = s8_canon - s["val"]
        dp = s8_plock - s["val"]
        sig_c = s["err_hi"] if dc >= 0 else s["err_lo"]
        sig_p = s["err_hi"] if dp >= 0 else s["err_lo"]
        row = {
            "pull_canon_sigma": dc / sig_c,
            "pull_plock_sigma": dp / sig_p,
        }
        if "err_sym_p14" in s:
            row["pull_canon_sym0p020"] = dc / s["err_sym_p14"]
            row["pull_plock_sym0p020"] = dp / s["err_sym_p14"]
        pulls[name] = row

    # Check Planck vs KiDS-Legacy agreement (~0.73 sigma in Wright+ 2025)
    planck_vs_kids_legacy_quad = (0.832 - 0.815) / math.hypot(0.013, 0.016)

    # Lyman-alpha two-fluid half-mode k_{1/2}(z=3.0)
    def eval_lya_T2(k_h: float) -> float:
        k_si = k_h * H_VAL / MPC_M
        lna0, lna1 = math.log(1.0 / 1001.0), math.log(1.0 / 4.0)

        def rhs(lna: float, y: List[float], use_cs: bool) -> List[float]:
            d1, d1p, db, dbp = y
            a = math.exp(lna)
            z = (1.0 / a) - 1.0
            E2 = OM_R * (a ** -4) + OM_M * (a ** -3) + OM_2
            dlnH = 0.5 * (-4.0 * OM_R * (a ** -4) - 3.0 * OM_M * (a ** -3)) / E2
            Om_a = OM_M * (a ** -3) / E2
            dt = F_1 * d1 + F_B * db
            if use_cs:
                cs_ms = 3320.0 * ((4.0 / (1.0 + z)) ** 2.2)
                jeans = ((k_si / a) ** 2) * (cs_ms ** 2) / ((H0_SI ** 2) * E2)
            else:
                jeans = 0.0
            return [d1p, -(2.0 + dlnH) * d1p + 1.5 * Om_a * dt - jeans * d1, dbp, -(2.0 + dlnH) * dbp + 1.5 * Om_a * dt]

        s0 = integrate.solve_ivp(rhs, (lna0, lna1), [1.0, 1.0, 1.0, 1.0], args=(False,), rtol=1e-7, atol=1e-10)
        s1 = integrate.solve_ivp(rhs, (lna0, lna1), [1.0, 1.0, 1.0, 1.0], args=(True,), rtol=1e-7, atol=1e-10)
        return float(((F_1 * s1.y[0, -1] + F_B * s1.y[2, -1]) / (F_1 * s0.y[0, -1] + F_B * s0.y[2, -1])) ** 2)

    k_half_lya = float(brentq(lambda kv: eval_lya_T2(kv) - 0.5, 50.0, 220.0, xtol=1e-2))
    # Viel et al. (2005, PRD 71, 063534) thermal WDM half-mode scale (T^2 = 1/2) for m_WDM = 5.3 keV (Irsic+ 2017, 95% CL)
    m_wdm_kev = 5.3
    mu_viel = 1.12

    def k_half_viel_t2(om_wdm: float, h_val: float) -> float:
        alpha_w = 0.049 * (m_wdm_kev ** -1.11) * ((om_wdm / 0.25) ** 0.11) * ((h_val / 0.7) ** 1.22)
        return (1.0 / alpha_w) * ((2.0 ** (mu_viel / 10.0) - 1.0) ** (1.0 / (2.0 * mu_viel)))

    k_half_viel_canon = k_half_viel_t2(OM_1, H_VAL)
    k_half_viel_grid = [
        k_half_viel_t2(omw, hv)
        for omw in (0.25, 0.261)
        for hv in (0.67, H_VAL, 0.70)
    ]
    k_half_viel_lo = min(k_half_viel_grid)
    k_half_viel_hi = max(k_half_viel_grid)
    irsic_bench = 42.9
    lya_margin = k_half_lya / irsic_bench
    lya_margin_canon = k_half_lya / k_half_viel_canon
    lya_margin_band = [k_half_lya / k_half_viel_hi, k_half_lya / k_half_viel_lo]

    ok = (
        abs(f0_mf - 0.52237) < 2e-5
        and abs(f0_gr - 0.52235) < 2e-5
        and abs(rel_D - 3.35e-6) / 3.35e-6 < 0.02
        and abs(logM_thr - 13.07) < 0.02
        and abs(k_half_lya - 138.2) < 1.5
        and abs(lya_margin - 3.22) < 0.05
    )
    return {
        "f0_ModelF": f0_mf,
        "f0_GR": f0_gr,
        "rel_diff_D0": rel_D,
        "rel_diff_f0": rel_f,
        "log10_M_thr_Msun": logM_thr,
        "S8_pulls": pulls,
        "Planck_vs_KiDS_Legacy_quad_sigma": planck_vs_kids_legacy_quad,
        "LyA_k_half_z3_hMpc": k_half_lya,
        "LyA_Irsic2017_95CL_5p3keV_k_half_bench_hMpc": irsic_bench,
        "LyA_Viel2005_T2_05_canon_hMpc": k_half_viel_canon,
        "LyA_Viel2005_T2_05_range_hMpc": [k_half_viel_lo, k_half_viel_hi],
        "LyA_margin_over_canon_Viel": lya_margin_canon,
        "LyA_margin_band_Viel": lya_margin_band,
        "LyA_margin_over_Irsic2017": lya_margin,
        "passed": ok,
    }


# =============================================================================
# 4. Sec 6.3: JWST Relaxation Lag, Two-Fluid Transfer & Side-by-Side LambdaCDM UVLF
# =============================================================================
def audit_sec63_jwst(sol_vfp: Any) -> Dict[str, Any]:
    age_14 = cosmic_age_gyr(14.2)
    age_10 = cosmic_age_gyr(10.6)

    def cs_vir(dt_gyr: float, cs_init: float) -> float:
        ef = math.exp(-dt_gyr / TAU_REL_GYR)
        return math.sqrt((cs_init ** 2) * ef + (CS0_KMS ** 2) * (1.0 - ef))

    halos_spec = [
        ("JADES-GS-z14-0", 14.2, 0.08, 110.0),
        ("GN-z11", 10.6, 0.14, 135.0),
        ("Massive_z2p2_disk", 2.2, 0.80, 210.0),
        ("Bullet_Cluster", 0.30, 6.00, 1350.0),
        ("Rich_Group", 0.0, 9.50, 480.0),
        ("Milky_Way", 0.0, 11.00, 180.0),
    ]
    halo_rows = []
    for name, z_obs, dt_gyr, v_vir in halos_spec:
        cs_bg = math.sqrt(max(float(sol_vfp.sol(-math.log(1.0 + z_obs))[0]), 0.0))
        cs1 = cs_vir(dt_gyr, cs_bg)
        halo_rows.append({
            "name": name,
            "z": z_obs,
            "dt_Gyr": dt_gyr,
            "v_vir_kms": v_vir,
            "cs_bg_kms": cs_bg,
            "cs1_kms": cs1,
            "v_vir_over_cs1": v_vir / cs1,
        })

    # Exact two-fluid transfer at k = 5 h/Mpc, z = 14.2
    def eval_T2_z14(k_h: float, no_lag: bool) -> float:
        k_si = k_h * H_VAL / MPC_M
        lna0, lna1 = math.log(1.0 / 1001.0), math.log(1.0 / 15.2)

        def rhs(lna: float, y: List[float], use_cs: bool) -> List[float]:
            d1, d1p, db, dbp = y
            a = math.exp(lna)
            E2 = OM_R * (a ** -4) + OM_M * (a ** -3) + OM_2
            dlnH = 0.5 * (-4.0 * OM_R * (a ** -4) - 3.0 * OM_M * (a ** -3)) / E2
            Om_a = OM_M * (a ** -3) / E2
            dt = F_1 * d1 + F_B * db
            if use_cs:
                if no_lag:
                    cs2_m2s2 = (440.0e3) ** 2
                else:
                    cs2_m2s2 = max(0.0, float(sol_vfp.sol(lna)[0])) * 1.0e6
                jeans = ((k_si / a) ** 2) * cs2_m2s2 / ((H0_SI ** 2) * E2)
            else:
                jeans = 0.0
            return [d1p, -(2.0 + dlnH) * d1p + 1.5 * Om_a * dt - jeans * d1, dbp, -(2.0 + dlnH) * dbp + 1.5 * Om_a * dt]

        s0 = integrate.solve_ivp(rhs, (lna0, lna1), [1.0, 1.0, 1.0, 1.0], args=(False,), rtol=1e-8, atol=1e-11)
        s1 = integrate.solve_ivp(rhs, (lna0, lna1), [1.0, 1.0, 1.0, 1.0], args=(True,), rtol=1e-8, atol=1e-11)
        return float(((F_1 * s1.y[0, -1] + F_B * s1.y[2, -1]) / (F_1 * s0.y[0, -1] + F_B * s0.y[2, -1])) ** 2)

    t2_k5_lag = eval_T2_z14(5.0, False)
    t2_k5_nolag = eval_T2_z14(5.0, True)

    # Optional full CAMB side-by-side LambdaCDM vs Model F UVLF across eps_* in [0.03..0.30]
    uvlf_comparison: Dict[str, Any] = {"camb_available": HAS_CAMB}
    if HAS_CAMB:
        def calc_uvlf_for_cosmo(H0_c: float, omb_c: float, omc_c: float, T2_grid_fn, eps_list: List[float]) -> Dict[str, Any]:
            h_c = H0_c / 100.0
            h0_si_c = H0_c * 1000.0 / MPC_M
            rho_c0_c = 3.0 * (h0_si_c ** 2) / (8.0 * math.pi * G_N)
            om_m_c = omb_c + omc_c
            om_l_c = 1.0 - om_m_c - 9.15e-5 * ((H0_KM_S_MPC / H0_c) ** 2)
            f_b_c = omb_c / om_m_c
            pars = camb.CAMBparams()
            pars.set_cosmology(
                H0=H0_c, ombh2=omb_c * (h_c ** 2),
                omch2=omc_c * (h_c ** 2) - 0.06 / 93.14, mnu=0.06, omk=0.0, tau=0.0544,
            )
            pars.InitPower.set_params(As=2.100e-9, ns=0.9649, r=0.0)
            pars.set_matter_power(redshifts=[14.2, 10.6], kmax=40.0)
            res = camb.get_results(pars)
            kh, z_arr, pk_arr = res.get_matter_power_spectrum(minkh=1e-4, maxkh=35.0, npoints=300)
            pk14 = pk_arr[int(np.argmin(np.abs(np.array(z_arr) - 14.2)))]
            pk10 = pk_arr[int(np.argmin(np.abs(np.array(z_arr) - 10.6)))]
            T2_14 = T2_grid_fn(kh, 14.2)
            T2_10 = T2_grid_fn(kh, 10.6)

            def eval_one(pk_z: np.ndarray, T2_z: np.ndarray, z_ev: float, eps_s: float) -> Dict[str, float]:
                pk_eff = pk_z * T2_z
                rho_m0_Msun = (om_m_c * rho_c0_c) * (MPC_M ** 3) / MSUN_KG
                rho_m0_h = rho_m0_Msun / (h_c ** 2)
                M_grid = np.geomspace(1.0e8, 1.0e13, 140)
                sigs = np.zeros_like(M_grid)
                for i, M_msun in enumerate(M_grid):
                    R_h = (3.0 * (M_msun * h_c) / (4.0 * math.pi * rho_m0_h)) ** (1.0 / 3.0)
                    x = kh * R_h
                    W = np.where(x < 1e-4, 1.0 - (x ** 2) / 10.0, 3.0 * (np.sin(x) - x * np.cos(x)) / (x ** 3))
                    var = float(np.trapezoid((kh ** 2) * pk_eff * (W ** 2) / (2.0 * math.pi ** 2), kh))
                    sigs[i] = math.sqrt(max(var, 1e-30))
                dlns = np.gradient(np.log(sigs), np.log(M_grid))
                nu_st = 1.686 / sigs
                f_st = 0.3222 * math.sqrt(2.0 * 0.707 / math.pi) * (1.0 + (0.707 * (nu_st ** 2)) ** (-0.3)) * nu_st * np.exp(-0.5 * 0.707 * (nu_st ** 2))
                dn_dlnM = (rho_m0_Msun / M_grid) * f_st * np.abs(dlns)
                Mdot = 46.1 * ((M_grid / 1.0e12) ** 1.1) * (1.0 + 1.11 * z_ev) * math.sqrt(om_m_c * ((1.0 + z_ev) ** 3) + om_l_c)
                L_uv = (eps_s * f_b_c * Mdot) / 1.15e-28
                M_uv = -2.5 * np.log10(np.maximum(L_uv, 1.0e10)) + 51.63
                dMuv = np.abs(np.gradient(M_uv, np.log(M_grid)))
                log10_Phi = np.log10(np.maximum(dn_dlnM / np.maximum(dMuv, 1e-6), 1e-40))
                return {
                    "m20p25": float(np.interp(-20.25, M_uv[::-1], log10_Phi[::-1])),
                    "m20p81": float(np.interp(-20.81, M_uv[::-1], log10_Phi[::-1])),
                    "m21p50": float(np.interp(-21.50, M_uv[::-1], log10_Phi[::-1])),
                }

            out_rows = {}
            for ep in eps_list:
                r14 = eval_one(pk14, T2_14, 14.2, ep)
                r10 = eval_one(pk10, T2_10, 10.6, ep)
                out_rows[f"{ep:.2f}"] = {
                    "z14p2_m20p25": r14["m20p25"],
                    "z14p2_m20p81": r14["m20p81"],
                    "z10p6_m21p50": r10["m21p50"],
                }
            return out_rows

        kh_sparse = np.geomspace(0.1, 35.0, 14)
        T2_lag_sparse = np.array([eval_T2_z14(float(kv), False) for kv in kh_sparse])
        T2_nolag_sparse = np.array([eval_T2_z14(float(kv), True) for kv in kh_sparse])

        def t2_lag_fn(kh: np.ndarray, z_ev: float) -> np.ndarray:
            return np.interp(kh, kh_sparse, T2_lag_sparse, left=1.0, right=float(T2_lag_sparse[-1]))

        def t2_nolag_fn(kh: np.ndarray, z_ev: float) -> np.ndarray:
            return np.interp(kh, kh_sparse, T2_nolag_sparse, left=1.0, right=float(T2_nolag_sparse[-1]))

        def t2_unity_fn(kh: np.ndarray, z_ev: float) -> np.ndarray:
            return np.ones_like(kh)

        eps_scan = [0.03, 0.05, 0.10, 0.15, 0.20, 0.30]
        mf_rows = calc_uvlf_for_cosmo(H0_KM_S_MPC, OM_B, OM_1, t2_lag_fn, eps_scan)
        lcdm_canon_rows = calc_uvlf_for_cosmo(H0_KM_S_MPC, OM_B, OM_1, t2_unity_fn, eps_scan)
        # Planck 2018 LambdaCDM (H0=67.36, ombh2=0.02237, omch2=0.1200)
        h_p = 0.6736
        lcdm_p18_rows = calc_uvlf_for_cosmo(67.36, 0.02237 / (h_p ** 2), (0.1200 + 0.06 / 93.14) / (h_p ** 2), t2_unity_fn, [0.10])
        nolag_rows = calc_uvlf_for_cosmo(H0_KM_S_MPC, OM_B, OM_1, t2_nolag_fn, [0.10])
        diff_mf_vs_lcdm_eps10 = abs(mf_rows["0.10"]["z14p2_m20p25"] - lcdm_canon_rows["0.10"]["z14p2_m20p25"])
        uvlf_comparison.update({
            "ModelF_plus_Lag": mf_rows,
            "LambdaCDM_same_bg": lcdm_canon_rows,
            "LambdaCDM_Planck2018_eps0p10": lcdm_p18_rows["0.10"],
            "NoLag_eps0p10": nolag_rows["0.10"],
            "abs_diff_ModelF_vs_LambdaCDM_eps0p10_dex": diff_mf_vs_lcdm_eps10,
        })

    ok = (
        abs(age_14 - 0.290) < 0.002
        and abs(halo_rows[0]["cs1_kms"] - 51.9) < 0.3
        and abs(halo_rows[5]["cs1_kms"] - 440.5) < 0.5
        and abs(t2_k5_lag - 0.999999) < 2e-5
        and t2_k5_nolag < 2e-3
    )
    return {
        "tau_rel_Gyr": TAU_REL_GYR,
        "age_z14p2_Gyr": age_14,
        "age_z10p6_Gyr": age_10,
        "halo_catalog": halo_rows,
        "T2_k5_z14p2_causal_lag": t2_k5_lag,
        "T2_k5_z14p2_no_lag": t2_k5_nolag,
        "uvlf_comparison": uvlf_comparison,
        "passed": ok,
    }


# =============================================================================
# 5. Sec 6.4: Mode-2 Background & Nonlinear KBC Top-Hat Void ODE + Fractions
# =============================================================================
def audit_sec64_kbc_void() -> Dict[str, Any]:
    # Global Mode-2 background
    def rhs_m2_z(z: float, y: List[float]) -> List[float]:
        O2 = y[0]
        E2 = OM_M * ((1.0 + z) ** 3) + O2
        x2 = E2 / (R_A_MODE2 ** 2)
        one_p_w = W_AMP_MODE2 * x2 / (1.0 + x2)
        return [3.0 * one_p_w * O2 / (1.0 + z)]

    z_grid = np.linspace(0.0, 2.5, 251)
    sol_z = integrate.solve_ivp(rhs_m2_z, (0.0, 2.5), [OM_2_FLAT], t_eval=z_grid, rtol=1e-11, atol=1e-13)
    O2_z = sol_z.y[0]
    E_m2 = np.sqrt(OM_M * ((1.0 + z_grid) ** 3) + O2_z)
    E_lcdm = np.sqrt(OM_M * ((1.0 + z_grid) ** 3) + OM_2_FLAT)
    w2_z = -1.0 + W_AMP_MODE2 * ((E_m2 ** 2) / (R_A_MODE2 ** 2)) / (1.0 + (E_m2 ** 2) / (R_A_MODE2 ** 2))
    chi_m2 = integrate.cumulative_trapezoid(1.0 / E_m2, z_grid, initial=0.0)
    chi_lcdm = integrate.cumulative_trapezoid(1.0 / E_lcdm, z_grid, initial=0.0)
    dl_diff_z1_pct = abs(100.0 * (chi_m2[100] - chi_lcdm[100]) / chi_lcdm[100])
    dl_diff_z2_pct = abs(100.0 * (chi_m2[200] - chi_lcdm[200]) / chi_lcdm[200])

    # High-z Mode-2 table for void ODE
    lna_tab = np.linspace(math.log(1.0 / 120.0), 0.0, 400)
    sol_full = integrate.solve_ivp(
        lambda lna, y: [-3.0 * W_AMP_MODE2 * ((OM_R * (math.exp(lna) ** -4) + OM_M * (math.exp(lna) ** -3) + y[0]) / (R_A_MODE2 ** 2))
                        / (1.0 + (OM_R * (math.exp(lna) ** -4) + OM_M * (math.exp(lna) ** -3) + y[0]) / (R_A_MODE2 ** 2)) * y[0]],
        (0.0, math.log(1.0 / 120.0)), [OM_2],
        rtol=1e-10, atol=1e-13, dense_output=True,
    )
    O2_tab = np.array([float(sol_full.sol(float(x))[0]) for x in lna_tab])

    R_void_Mpc = 300.0
    r_v_m = R_void_Mpc * MPC_M
    z_edge = (H0_KM_S_MPC * R_void_Mpc) / (C_SI / 1000.0)
    lna_0 = math.log(1.0 / 101.0)
    a_on = 0.50

    shoes_H0, shoes_err = 73.04, 1.04
    planck_H0 = 67.36
    trgb21_H0, trgb21_err = 69.80, 1.70
    trgb25_H0, trgb25_err = 70.39, math.sqrt(1.22**2 + 1.33**2 + 0.70**2)  # Freedman+ 2025, ApJ 985, 203 (incl. sigma_SN=0.70 -> 1.94)
    gap_glob = shoes_H0 - H0_KM_S_MPC     # 5.413 km/s/Mpc
    gap_planck = shoes_H0 - planck_H0     # 5.680 km/s/Mpc

    def solve_void(delta_target: float, mode: str, e_ext: float = 0.05, f_scr: float = 0.10, return_trace: bool = False) -> Dict[str, Any]:
        def integrate_seed(eps_init: float, dense: bool = False) -> Tuple[float, float, Any]:
            def rhs(lna: float, st: np.ndarray) -> np.ndarray:
                a = math.exp(lna)
                y_val, yp = float(st[0]), float(st[1])
                O2 = float(np.interp(lna, lna_tab, O2_tab))
                E2 = OM_R * (a ** -4) + OM_M * (a ** -3) + O2
                x2 = E2 / (R_A_MODE2 ** 2)
                one_p_w = W_AMP_MODE2 * x2 / (1.0 + x2)
                dE2 = -4.0 * OM_R * (a ** -4) - 3.0 * OM_M * (a ** -3) - 3.0 * one_p_w * O2
                dlne = 0.5 * dE2 / E2
                om_a = (OM_M * (a ** -3)) / E2
                if mode == "GR":
                    nu_eff = 1.0
                else:
                    delta_abs = abs(1.0 - (y_val ** -3))
                    g_n = 0.5 * (H0_SI ** 2) * E2 * om_a * (a * y_val * r_v_m) * delta_abs
                    y_tot = math.hypot(g_n / A0_CANON, e_ext)
                    s_deb = f_scr * ((a ** 3) / ((a ** 3) + (a_on ** 3)))
                    nu_eff = 1.0 + s_deb * nu_tilde_rar(y_tot)
                ypp = -(2.0 + dlne) * yp + 0.5 * om_a * nu_eff * y_val * (1.0 - (y_val ** -3))
                return np.array([yp, ypp])

            t_ev = np.linspace(lna_0, 0.0, 160) if dense else None
            sol = integrate.solve_ivp(rhs, (lna_0, 0.0), [1.0 + eps_init, eps_init], method="RK45", t_eval=t_ev, rtol=1e-7, atol=1e-10)
            yf, ypf = float(sol.y[0, -1]), float(sol.y[1, -1])
            return (yf ** -3) - 1.0, ypf / yf, sol

        lo, hi = 1.0e-9, 0.05
        while integrate_seed(hi)[0] > delta_target and hi < 0.8:
            hi *= 1.5
        eps_s = float(brentq(lambda e: integrate_seed(e)[0] - delta_target, lo, hi, xtol=1e-8))
        d_chk, dh_h, sol_tr = integrate_seed(eps_s, dense=return_trace)
        dh0 = H0_KM_S_MPC * dh_h
        h0_loc = H0_KM_S_MPC + dh0
        res_d: Dict[str, Any] = {
            "delta_void": d_chk,
            "Delta_H0_kms_Mpc": dh0,
            "H0_local_kms_Mpc": h0_loc,
            "v_out_300Mpc_kms": dh0 * R_void_Mpc,
            "frac_of_SH0ES_minus_glob_pct": 100.0 * dh0 / gap_glob,
            "frac_of_SH0ES_minus_Planck_pct": 100.0 * dh0 / gap_planck,
            "pull_vs_SH0ES_sigma": (h0_loc - shoes_H0) / shoes_err,
            "pull_vs_TRGB2021_sigma": (h0_loc - trgb21_H0) / trgb21_err,
            "pull_vs_TRGB2025_sigma": (h0_loc - trgb25_H0) / trgb25_err,
        }
        if return_trace:
            res_d["_trace"] = {
                "z": np.exp(-sol_tr.t) - 1.0,
                "H0_eff": H0_KM_S_MPC * (1.0 + sol_tr.y[1] / sol_tr.y[0]),
            }
        return res_d

    scan_deltas = [-0.15, -0.20, -0.27, -0.30, -0.38, -0.45]
    void_rows = {}
    for d in scan_deltas:
        key = f"delta_{d:+.2f}"
        gr_r = solve_void(d, "GR", return_trace=(abs(d + 0.38) < 1e-6))
        mf_r = solve_void(d, "ModelF", e_ext=0.05, return_trace=(abs(d + 0.38) < 1e-6))
        void_rows[key] = {
            "GR_plus_Mode2": {k: v for k, v in gr_r.items() if not k.startswith("_")},
            "ModelF_e0p05": {k: v for k, v in mf_r.items() if not k.startswith("_")},
            "ModelF_extra_over_GR_kms_Mpc": mf_r["Delta_H0_kms_Mpc"] - gr_r["Delta_H0_kms_Mpc"],
            "GR_share_of_ModelF_boost_pct": 100.0 * gr_r["Delta_H0_kms_Mpc"] / mf_r["Delta_H0_kms_Mpc"],
        }
        if abs(d + 0.38) < 1e-6:
            tr_gr38 = gr_r["_trace"]
            tr_mf38 = mf_r["_trace"]
    mf_efe_hi = solve_void(-0.38, "ModelF", e_ext=0.15)

    # Generate clean v7 Figure 6.4 (consistent 5.91e-30 DOP853 value & G6 wording; leaves p13 original untouched)
    fig_dir = Path(__file__).resolve().parent.parent / "outputs" / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    fig_path = fig_dir / "fig_ch6_hubble_tension_kbc.png"
    if HAS_MPL:
        deltas_p = np.linspace(-0.15, -0.46, 16)
        h0_gr_p = np.array([solve_void(float(d), "GR")["H0_local_kms_Mpc"] for d in deltas_p])
        h0_mf_lo_p = np.array([solve_void(float(d), "ModelF", e_ext=0.03)["H0_local_kms_Mpc"] for d in deltas_p])
        h0_mf_mid_p = np.array([solve_void(float(d), "ModelF", e_ext=0.05)["H0_local_kms_Mpc"] for d in deltas_p])
        h0_mf_hi_p = np.array([solve_void(float(d), "ModelF", e_ext=0.10)["H0_local_kms_Mpc"] for d in deltas_p])
        efe_g = np.geomspace(0.015, 0.30, 12)
        h0_efe_p = np.array([solve_void(-0.38, "ModelF", e_ext=float(e))["H0_local_kms_Mpc"] for e in efe_g])

        plt.rcParams.update({
            "font.size": 9.5, "axes.titlesize": 10.5, "axes.labelsize": 9.5,
            "legend.fontsize": 7.6, "xtick.labelsize": 8.5, "ytick.labelsize": 8.5,
            "axes.grid": True, "grid.alpha": 0.25,
        })
        fig, axes = plt.subplots(2, 2, figsize=(11.5, 8.2))
        (ax1, ax2), (ax3, ax4) = axes

        ax1.plot(z_grid, w2_z, color="#14345c", lw=2.2, label=r"Mode-2 $w_2(z)$ (NEC $> 0$)")
        ax1.axhline(-1.0, color="#666666", ls=":", lw=1.2, label=r"$\Lambda$CDM ($w = -1$)")
        ax1.set_xlim(0.0, 2.5); ax1.set_ylim(-1.03, -0.86)
        ax1.set_xlabel(r"Redshift $z$"); ax1.set_ylabel(r"Equation of State $w_2(z)$", color="#14345c")
        ax1.set_title(r"(a) Mode-2 Horizon Relaxation ($w_2(0) = -0.9711$)")
        ax1_r = ax1.twinx(); ax1_r.grid(False)
        rel_dl_arr = np.zeros_like(z_grid)
        rel_dl_arr[1:] = 100.0 * np.abs((chi_m2[1:] - chi_lcdm[1:]) / chi_lcdm[1:])
        ax1_r.plot(z_grid, rel_dl_arr, color="#167352", ls="--", lw=1.8, label=r"$|\Delta D_L/D_L|$ vs. $\Lambda$CDM")
        ax1_r.set_ylabel(r"$|\Delta D_L / D_L|\;[\%]$", color="#167352"); ax1_r.set_ylim(0.0, 1.25)
        h1, l1 = ax1.get_legend_handles_labels(); h2, l2 = ax1_r.get_legend_handles_labels()
        ax1.legend(h1 + h2, l1 + l2, loc="upper left", frameon=True, framealpha=0.92)

        ax2.plot(tr_mf38["z"], tr_mf38["H0_eff"], color="#167352", lw=2.2, label=r"Covariant Model F ($\delta_0=-0.38$, $e_{\mathrm{ext}}=0.05$)")
        ax2.plot(tr_gr38["z"], tr_gr38["H0_eff"], color="#2b5c8f", ls="--", lw=1.9, label=r"Pure GR + Mode 2 ($\delta_0=-0.38$)")
        ax2.axhline(H0_KM_S_MPC, color="#555555", ls=":", lw=1.2, label=r"Global $H_0 = 67.627\;\mathrm{km\,s^{-1}\,Mpc^{-1}}$")
        ax2.axhspan(shoes_H0 - shoes_err, shoes_H0 + shoes_err, color="#b84a39", alpha=0.14, label=r"SH0ES $73.04 \pm 1.04$")
        ax2.set_xlim(0.0, 4.0); ax2.set_ylim(66.5, 75.0)
        ax2.set_xlabel(r"Redshift $z$"); ax2.set_ylabel(r"Effective Local Expansion $H_0^{\mathrm{loc}}(z)\;[\mathrm{km\,s^{-1}\,Mpc^{-1}}]$")
        ax2.set_title(r"(b) Nonlinear Spherical Void Outflow History")
        ax2.legend(loc="upper right", frameon=True, framealpha=0.92)

        ax3.fill_between(np.abs(deltas_p), h0_mf_hi_p, h0_mf_lo_p, color="#167352", alpha=0.18, label=r"Model F ($e_{\mathrm{ext}} \in [0.03, 0.10]$)")
        ax3.plot(np.abs(deltas_p), h0_mf_mid_p, color="#167352", lw=2.2, label=r"Model F fiducial ($e_{\mathrm{ext}} = 0.05$)")
        ax3.plot(np.abs(deltas_p), h0_gr_p, color="#2b5c8f", ls="--", lw=1.9, label=r"Pure GR + Mode 2")
        ax3.axhspan(shoes_H0 - shoes_err, shoes_H0 + shoes_err, color="#b84a39", alpha=0.14, label=r"SH0ES ($73.04 \pm 1.04$)")
        ax3.axhspan(trgb25_H0 - trgb25_err, trgb25_H0 + trgb25_err, color="#c47d1a", alpha=0.12, label=r"CCHP TRGB 2025 ($70.39 \pm 1.94$)")
        ax3.axvline(0.27, color="#8a2be2", ls="-.", lw=1.3, label=r"Kenworthy+ 2019 $5\sigma$ ($|\delta|<0.27$)")
        ax3.axvspan(0.30, 0.45, color="#555555", alpha=0.08, label=r"KBC range ($|\delta|\in[0.30, 0.45]$)")
        ax3.set_xlim(0.14, 0.47); ax3.set_ylim(67.2, 75.5)
        ax3.set_xlabel(r"Top-Hat Void Contrast $|\delta_{\mathrm{void}}|$ ($R_{\mathrm{void}} = 300\,\mathrm{Mpc}$)")
        ax3.set_ylabel(r"Local Expansion $H_0^{\mathrm{loc}}\;[\mathrm{km\,s^{-1}\,Mpc^{-1}}]$")
        ax3.set_title(r"(c) Local $H_0^{\mathrm{loc}}$ vs. Void Contrast $|\delta_{\mathrm{void}}|$")
        ax3.legend(loc="upper left", frameon=True, framealpha=0.90, fontsize=6.9)

        ax4.semilogx(efe_g, h0_efe_p, color="#14345c", lw=2.2, marker="o", ms=4.5, label=r"Model F $H_0^{\mathrm{loc}}$ ($\delta=-0.38$)")
        ax4.axhspan(shoes_H0 - shoes_err, shoes_H0 + shoes_err, color="#b84a39", alpha=0.14, label=r"SH0ES $\pm 1\sigma$")
        ax4.axhline(trgb25_H0, color="#c47d1a", ls="--", lw=1.4, label=r"CCHP TRGB 2025 central")
        ax4.text(0.013, 68.1,
                 r"High-$z$ checks (no conflict found):" + "\n"
                 r"CMB ($z=1100$): $\Phi_\chi/\Phi_N = 5.91\times 10^{-30}$" + "\n"
                 r"JWST ($z=14.2$): $\Phi_\chi/\Phi_N = 2.33\times 10^{-13}$",
                 fontsize=7.6, bbox=dict(boxstyle="round,pad=0.35", facecolor="#f5f8fc", edgecolor="#14345c", lw=0.7))
        ax4.set_xlim(0.01, 0.35); ax4.set_ylim(67.5, 76.2)
        ax4.xaxis.set_minor_formatter(plt.NullFormatter())
        ax4.set_xticks([0.01, 0.02, 0.05, 0.1, 0.2, 0.3])
        ax4.set_xticklabels(["0.01", "0.02", "0.05", "0.10", "0.20", "0.30"])
        ax4.set_xlabel(r"Cosmic-Web External Field $e_{\mathrm{ext}} = g_{\mathrm{ext}}/a_0$ [MODEL]")
        ax4.set_ylabel(r"Local Expansion $H_0^{\mathrm{loc}}\;[\mathrm{km\,s^{-1}\,Mpc^{-1}}]$")
        ax4.set_title(r"(d) EFE Screening Sensitivity & High-$z$ Decoupling")
        ax4.legend(loc="upper right", frameon=True, framealpha=0.92)

        fig.tight_layout(pad=1.5)
        fig.savefig(fig_path, dpi=300, bbox_inches="tight")
        plt.close(fig)

    ok = (
        abs(float(w2_z[0]) - (-0.9711)) < 0.0002
        and abs(dl_diff_z1_pct - 0.70) < 0.02
        and abs(void_rows["delta_-0.38"]["ModelF_e0p05"]["H0_local_kms_Mpc"] - 73.06) < 0.05
        and abs(void_rows["delta_-0.38"]["GR_plus_Mode2"]["H0_local_kms_Mpc"] - 72.47) < 0.05
        and abs(mf_efe_hi["H0_local_kms_Mpc"] - 72.84) < 0.05
    )
    return {
        "w2_z0": float(w2_z[0]),
        "w2_z1": float(w2_z[100]),
        "w2_z2": float(w2_z[200]),
        "min_1_plus_w2": float(np.min(1.0 + w2_z)),
        "rel_DL_diff_z1_pct": dl_diff_z1_pct,
        "rel_DL_diff_z2_pct": dl_diff_z2_pct,
        "z_void_edge": z_edge,
        "gap_SH0ES_minus_glob_kms_Mpc": gap_glob,
        "gap_SH0ES_minus_Planck_kms_Mpc": gap_planck,
        "void_scan": void_rows,
        "ModelF_delta_m0p38_e0p15": mf_efe_hi,
        "passed": ok,
    }


def main() -> int:
    root = Path(__file__).resolve().parent.parent
    out_dir = root / "outputs"
    out_dir.mkdir(parents=True, exist_ok=True)
    out_json = out_dir / "ch06_cosmology_cmb_s8_jwst.json"

    r_macros = audit_outputs_macros(root)
    r_61 = audit_sec61_cmb()
    sol_vfp = r_61.pop("_sol_vfp")
    r_62 = audit_sec62_s8_and_lya()
    r_63 = audit_sec63_jwst(sol_vfp)
    r_64 = audit_sec64_kbc_void()

    all_passed = bool(
        r_macros["passed"]
        and r_61["passed"]
        and r_62["passed"]
        and r_63["passed"]
        and r_64["passed"]
    )
    payload = {
        "stage": "Chapter 6 (Chapter 6: Precision Cosmology)",
        "all_checks_passed": all_passed,
        "macros_audit": r_macros,
        "sec61_cmb_vfp": r_61,
        "sec62_s8_lya": r_62,
        "sec63_jwst": r_63,
        "sec64_kbc_void": r_64,
    }
    out_json.write_text(json.dumps(payload, indent=2), encoding="utf-8")

    print(f"Chapter 6 Macros: {r_macros['total']}/162 passed={r_macros['passed']} ({r_macros['counts']})")
    print(
        f"Sec 6.1: det_err={r_61['max_4x4_det_rel_err']:.2e}, ode_quad_err={r_61['max_vfp_ode_vs_quad_rel_err']:.2e}, "
        f"cs2/c2(z*)={r_61['cs2_over_c2_zstar']:.2e}, GDM_margin={r_61['gdm_margin_vs_Thomas2016']:.2e}x, "
        f"100*theta*={r_61['100_theta_star']:.4f} (Mode2={r_61['100_theta_star_mode2']:.4f}) passed={r_61['passed']}"
    )
    print(
        f"Sec 6.2: f0_MF={r_62['f0_ModelF']:.5f} vs GR={r_62['f0_GR']:.5f}, logM_thr={r_62['log10_M_thr_Msun']:.2f}, "
        f"LyA k_1/2={r_62['LyA_k_half_z3_hMpc']:.1f} h/Mpc ({r_62['LyA_margin_over_Irsic2017']:.2f}x vs 42.9), "
        f"DES-Y6 pull canon={r_62['S8_pulls']['DES_Y6_3x2pt_2026']['pull_canon_sigma']:+.2f}s / "
        f"plock={r_62['S8_pulls']['DES_Y6_3x2pt_2026']['pull_plock_sigma']:+.2f}s, "
        f"KiDS-Legacy pull canon={r_62['S8_pulls']['KiDS_Legacy_2025']['pull_canon_sigma']:+.2f}s / "
        f"plock={r_62['S8_pulls']['KiDS_Legacy_2025']['pull_plock_sigma']:+.2f}s passed={r_62['passed']}"
    )
    if r_63["uvlf_comparison"]["camb_available"]:
        uv = r_63["uvlf_comparison"]
        print(
            f"Sec 6.3: T2(k=5,z=14.2)={r_63['T2_k5_z14p2_causal_lag']:.6f}, "
            f"ModelF(eps=0.10)={uv['ModelF_plus_Lag']['0.10']['z14p2_m20p25']:.4f} vs "
            f"LCDM(same bg)={uv['LambdaCDM_same_bg']['0.10']['z14p2_m20p25']:.4f} "
            f"(|diff|={uv['abs_diff_ModelF_vs_LambdaCDM_eps0p10_dex']:.2e} dex), "
            f"LCDM(Planck18)={uv['LambdaCDM_Planck2018_eps0p10']['z14p2_m20p25']:.4f} passed={r_63['passed']}"
        )
    else:
        print(f"Sec 6.3: T2(k=5,z=14.2)={r_63['T2_k5_z14p2_causal_lag']:.6f} (CAMB skipped) passed={r_63['passed']}")
    v38 = r_64["void_scan"]["delta_-0.38"]
    print(
        f"Sec 6.4: w2(0)={r_64['w2_z0']:.4f}, delta=-0.38 -> GR={v38['GR_plus_Mode2']['H0_local_kms_Mpc']:.2f} "
        f"({v38['GR_plus_Mode2']['frac_of_SH0ES_minus_glob_pct']:.1f}%), "
        f"MF={v38['ModelF_e0p05']['H0_local_kms_Mpc']:.2f} ({v38['ModelF_e0p05']['frac_of_SH0ES_minus_glob_pct']:.1f}%, "
        f"GR share={v38['GR_share_of_ModelF_boost_pct']:.1f}%) passed={r_64['passed']}"
    )
    print(f"ALL_CHECKS_PASSED: {all_passed}")
    return 0 if all_passed else 1


if __name__ == "__main__":
    raise SystemExit(main())
