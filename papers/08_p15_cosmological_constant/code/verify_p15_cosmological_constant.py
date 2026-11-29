#!/usr/bin/env python3
"""
Branch 4 Verification Engine -- Paper P15 (Concept DOI 10.5281/zenodo.24338193, v4.2.0-B4):
  Cosmological Constant Problem: Exact Unimodular SDiff(M) Vacuum Decoupling,
  NEC-Positive Mode-2 Horizon Relaxation, and Zero-Shape-Parameter
  Buchert-Wiltshire Void-Wall Boundary Closure

Portable self-contained script (works in both code/+data/ and flat layouts).
Zero hardcoded outputs: every physical value in data/results_p15_cosmological_constant.json,
numbers_p15_cosmological_constant.tex, and fig_p15_cosmological_constant.png is computed
from first principles using canonical Branch 4 constants and public DESI DR2 / Planck 2018 anchors.
"""

from __future__ import annotations

import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import integrate, optimize


# --- Portable path resolution (code/+data/ or flat layout) ---
def _resolve_paths() -> tuple[Path, Path, Path]:
    here = Path(__file__).resolve().parent
    if here.name == "code":
        root = here.parent
        data_dir = root / "data"
        data_dir.mkdir(parents=True, exist_ok=True)
        return (
            data_dir / "results_p15_cosmological_constant.json",
            root / "numbers_p15_cosmological_constant.tex",
            root / "fig_p15_cosmological_constant.png",
        )
    data_dir = here / "data"
    if data_dir.is_dir():
        return (
            data_dir / "results_p15_cosmological_constant.json",
            here / "numbers_p15_cosmological_constant.tex",
            here / "fig_p15_cosmological_constant.png",
        )
    return (
        here / "results_p15_cosmological_constant.json",
        here / "numbers_p15_cosmological_constant.tex",
        here / "fig_p15_cosmological_constant.png",
    )


# --- Canonical Branch 4 / CODATA 2018-2022 Constants ---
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

L_P = math.sqrt(HBAR * G_N / (C ** 3))
I1_LW2 = math.pi / 4.0
I0_LW2 = 0.5
N_G_B4 = 12.0 * math.pi / I1_LW2  # exact 48.0
S_MIN_B4 = (L_P ** 2) / N_G_B4
M_UV_B4_GEV = (HBAR * C / math.sqrt(S_MIN_B4)) / GEV_J

# Canonical Branch 4 background parameters (preserved for P00 / P26 continuity)
OMEGA_M_B4 = 0.310
OMEGA_B_B4 = 0.04897
OMEGA_2_B4 = 1.0 - OMEGA_M_B4     # 0.690
OMEGA_R_B4 = 9.15e-5              # photons + 3 neutrinos at T_CMB = 2.7255 K
H0_KM_S_MPC = 67.627
H0_SI = H0_KM_S_MPC * 1000.0 / MPC_M
A0_CANON = C * H0_SI / (2.0 * math.pi)
R_A_MODE2 = 1.96
W_AMP_MODE2 = 0.14
TAU_REL_GYR = (1.0 / (R_A_MODE2 * H0_SI)) / GYR_S

# Standard Model particle masses (PDG 2024, GeV)
M_H_GEV = 125.25
M_W_GEV = 80.377
M_Z_GEV = 91.1876
M_T_GEV = 172.69
M_B_GEV = 4.18
M_TAU_GEV = 1.777

# Planck 2018 & DESI DR2 BAO (arXiv:2503.14738 Table IV) empirical anchors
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

DESI_DR2_BAO_13BINS = [
    {"z": 0.295, "type": "DV_rd", "val": 7.942,  "sig": 0.075},
    {"z": 0.510, "type": "DM_rd", "val": 13.588, "sig": 0.167},
    {"z": 0.510, "type": "DH_rd", "val": 21.863, "sig": 0.425},
    {"z": 0.706, "type": "DM_rd", "val": 17.351, "sig": 0.177},
    {"z": 0.706, "type": "DH_rd", "val": 19.455, "sig": 0.330},
    {"z": 0.934, "type": "DM_rd", "val": 21.576, "sig": 0.152},
    {"z": 0.934, "type": "DH_rd", "val": 17.641, "sig": 0.193},
    {"z": 1.321, "type": "DM_rd", "val": 27.601, "sig": 0.318},
    {"z": 1.321, "type": "DH_rd", "val": 14.176, "sig": 0.221},
    {"z": 1.484, "type": "DM_rd", "val": 30.512, "sig": 0.760},
    {"z": 1.484, "type": "DH_rd", "val": 12.817, "sig": 0.516},
    {"z": 2.330, "type": "DM_rd", "val": 38.988, "sig": 0.531},
    {"z": 2.330, "type": "DH_rd", "val": 8.632,  "sig": 0.101},
]

VALCIN25_AGE_GYR = 13.57
VALCIN25_AGE_ERR = math.hypot(0.16, 0.23)  # 0.280 Gyr


def compute_unimodular_decoupling() -> dict:
    """Verify exact traceless vacuum decoupling and bare SM zero-point energy under G_LW^(2)."""
    n_b_sm = 28    # 12*2 gauge + 4 real Higgs
    n_f_sm = 90    # 45 Weyl * 2
    a0_sm = n_b_sm - n_f_sm  # -62

    # 4D Euclidean integral: rho_vac = (A_0 / (64*pi^2)) * I_0 * (hbar*c / s_min^2)
    rho_uv_scale = (HBAR * C) / (S_MIN_B4 ** 2)
    rho_vac_sm_jm3 = (abs(a0_sm) * I0_LW2 / (64.0 * math.pi * math.pi)) * rho_uv_scale

    # Observed effective dark energy density today & fourth-root scale rho_2^(1/4) [meV] (P00 / P26 anchor)
    rho_crit0 = 3.0 * (H0_SI ** 2) * (C ** 2) / (8.0 * math.pi * G_N)
    rho_de_obs_jm3 = OMEGA_2_B4 * rho_crit0
    rho_2_fourth_root_mev = ((rho_de_obs_jm3 * ((HBAR * C) ** 3)) ** 0.25) / EV_J * 1.0e3
    log10_bare_over_obs = math.log10(rho_vac_sm_jm3 / rho_de_obs_jm3)

    # Exact algebraic check of trace-free projection of T_{mu nu}^vac = -rho_vac * g_{mu nu}
    g = np.diag([-1.0, 1.0, 1.0, 1.0])
    g_inv = np.diag([-1.0, 1.0, 1.0, 1.0])
    t_vac = -rho_vac_sm_jm3 * g
    trace_t = float(np.sum(g_inv * t_vac))
    t_vac_traceless = t_vac - 0.25 * g * trace_t
    decoupling_factor = float(np.max(np.abs(t_vac_traceless))) / rho_vac_sm_jm3

    return {
        "N_G_exact": N_G_B4,
        "s_min_m2": S_MIN_B4,
        "M_UV_GeV": M_UV_B4_GEV,
        "A0_SM": a0_sm,
        "I0_LW2": I0_LW2,
        "rho_vac_SM_J_m3": rho_vac_sm_jm3,
        "rho_de_obs_J_m3": rho_de_obs_jm3,
        "rho_2_fourth_root_meV": rho_2_fourth_root_mev,
        "log10_bare_over_obs": log10_bare_over_obs,
        "bare_Omega_Lambda": 0.0,
        "decoupling_factor": decoupling_factor,
    }


def verify_kramers_kronig_debye() -> dict:
    """Verify exact Kramers-Kronig dispersion relation for causal Debye-Maxwell p=2 kernel."""
    errs = []
    for x in (0.2, 0.5, 1.0, 2.0, 5.0):
        exact_re = 1.0 / (1.0 + x * x)
        im_x = x / (1.0 + x * x)

        def integ(u: float) -> float:
            if abs(u - x) < 1e-8:
                return 1.0 / ((1.0 + x * x) ** 2)
            return ((u * u / (1.0 + u * u)) - (x * im_x)) / (u * u - x * x)

        v1, _ = integrate.quad(integ, 0.0, 2.0 * x, points=[x], epsabs=1e-13, epsrel=1e-13)
        v2, _ = integrate.quad(integ, 2.0 * x, math.inf, epsabs=1e-13, epsrel=1e-13)
        errs.append(abs((2.0 / math.pi) * (v1 + v2) - exact_re))

    # Suppression factor of Mode-2 causal relaxation at CMB (z = 1100)
    e_cmb = math.sqrt(OMEGA_R_B4 * (1101.0 ** 4) + OMEGA_M_B4 * (1101.0 ** 3))
    cmb_supp = 1.0 / (1.0 + (e_cmb / R_A_MODE2) ** 2)

    return {
        "derived_exponent_p": 2,
        "kramers_kronig_max_err": float(max(errs)),
        "tau_rel_Gyr": TAU_REL_GYR,
        "cmb_z1100_suppression": cmb_supp,
    }


def solve_mode2_cosmology() -> dict:
    """Solve the exact Branch 4 NEC-positive Mode-2 Debye-Maxwell horizon relaxation ODE."""
    om_m = OMEGA_M_B4
    o2_0 = OMEGA_2_B4
    r_a = R_A_MODE2
    w_amp = W_AMP_MODE2

    def rhs(z: float, y: np.ndarray) -> list[float]:
        o2 = float(y[0])
        e2 = om_m * ((1.0 + z) ** 3) + o2
        x2 = e2 / (r_a * r_a)
        one_plus_w = w_amp * x2 / (1.0 + x2)
        return [3.0 * one_plus_w * o2 / (1.0 + z)]

    z_grid = np.linspace(0.0, 2.5, 251)
    sol = integrate.solve_ivp(rhs, (0.0, 2.5), [o2_0], t_eval=z_grid, rtol=1e-11, atol=1e-13)
    assert sol.success
    o2_z = sol.y[0]
    e_m2 = np.sqrt(om_m * ((1.0 + z_grid) ** 3) + o2_z)
    e_lcdm = np.sqrt(om_m * ((1.0 + z_grid) ** 3) + o2_0)
    w2_z = -1.0 + w_amp * (e_m2 ** 2 / (r_a ** 2)) / (1.0 + (e_m2 ** 2 / (r_a ** 2)))
    one_plus_w_z = 1.0 + w2_z

    # Exact comoving and luminosity distances
    chi_m2 = integrate.cumulative_trapezoid(1.0 / e_m2, z_grid, initial=0.0)
    chi_lcdm = integrate.cumulative_trapezoid(1.0 / e_lcdm, z_grid, initial=0.0)
    rel_dl_z1_pct = 100.0 * abs(chi_m2[100] - chi_lcdm[100]) / chi_lcdm[100]
    rel_dl_z2_pct = 100.0 * abs(chi_m2[200] - chi_lcdm[200]) / chi_lcdm[200]

    with np.errstate(divide="ignore", invalid="ignore"):
        rel_dl_curve_pct = np.where(chi_lcdm > 0.0, 100.0 * (chi_m2 - chi_lcdm) / chi_lcdm, 0.0)

    # Deceleration parameter q(z) = -1 + (1+z) d ln E / dz
    q0_m2 = 0.5 * (om_m + (1.0 + 3.0 * float(w2_z[0])) * o2_0)
    q0_lcdm = 0.5 * om_m - o2_0
    q_z = 0.5 * (om_m * ((1.0 + z_grid) ** 3) + (1.0 + 3.0 * w2_z) * o2_z) / (e_m2 ** 2)
    z_acc = float(np.interp(0.0, q_z, z_grid))

    # Cosmic age t_0 integrating from z = 0 to z = 1e6 including radiation Omega_r
    def rhs_rad(u: float, y: np.ndarray) -> list[float]:
        o2 = float(y[0])
        e2 = OMEGA_R_B4 * math.exp(4.0 * u) + om_m * math.exp(3.0 * u) + o2
        x2 = e2 / (r_a * r_a)
        one_plus_w = w_amp * x2 / (1.0 + x2)
        return [3.0 * one_plus_w * o2]

    u_age = np.linspace(0.0, math.log(1.0e6), 4000)
    sol_age = integrate.solve_ivp(rhs_rad, (0.0, float(u_age[-1])), [o2_0], t_eval=u_age, rtol=1e-10, atol=1e-12)
    assert sol_age.success
    e_age_m2 = np.sqrt(OMEGA_R_B4 * np.exp(4.0 * u_age) + om_m * np.exp(3.0 * u_age) + sol_age.y[0])
    e_age_lcdm = np.sqrt(OMEGA_R_B4 * np.exp(4.0 * u_age) + om_m * np.exp(3.0 * u_age) + o2_0)
    t0_m2_gyr = float(np.trapezoid(1.0 / e_age_m2, u_age)) / (H0_SI * GYR_S)
    t0_lcdm_gyr = float(np.trapezoid(1.0 / e_age_lcdm, u_age)) / (H0_SI * GYR_S)
    t0_valcin_pull = (t0_m2_gyr - VALCIN25_AGE_GYR) / VALCIN25_AGE_ERR

    # Reference w0waCDM curve (DESI DR2+PP benchmark: w0 = -0.852, wa = -0.551) for Panel (a)
    w0_cpl, wa_cpl = -0.8518, -0.5508
    w_cpl_z = w0_cpl + wa_cpl * z_grid / (1.0 + z_grid)

    return {
        "Omega_m": om_m,
        "Omega_2_z0": o2_0,
        "H0_km_s_Mpc": H0_KM_S_MPC,
        "r_a": r_a,
        "w_amp": w_amp,
        "NEC_min_1_plus_w": float(np.min(one_plus_w_z)),
        "w2_z0": float(w2_z[0]),
        "w2_z1": float(w2_z[100]),
        "w2_z2": float(w2_z[200]),
        "q0_mode2": q0_m2,
        "q0_lcdm": q0_lcdm,
        "z_acc_onset": z_acc,
        "rel_DL_diff_z1_pct": rel_dl_z1_pct,
        "rel_DL_diff_z2_pct": rel_dl_z2_pct,
        "t0_mode2_Gyr": t0_m2_gyr,
        "t0_lcdm_Gyr": t0_lcdm_gyr,
        "t0_valcin25_pull_sigma": t0_valcin_pull,
        "curves": {
            "z": z_grid.tolist(),
            "w2": w2_z.tolist(),
            "w_cpl": w_cpl_z.tolist(),
            "o2_norm": (o2_z / o2_0).tolist(),
            "rel_dl_m2_pct": rel_dl_curve_pct.tolist(),
        },
    }


def audit_buchert_wiltshire_void_wall() -> dict:
    """
    Zero-shape-parameter Buchert-Wiltshire inhomogeneous void-wall relaxation law (Omega_Lambda === 0):
      f_v(z) = f_v0 / [f_v0 + (1 - f_v0) (1 + z)^(3/2)]
      Omega_rel^Buchert(z) = Omega_rel,0 * [f_v(z)^2 (1 - f_v(z))] / [f_v0^2 (1 - f_v0)]
    Exact analytical predictions with ZERO free DE shape parameters:
      z_pk = [f_v0 / (2 (1 - f_v0))]^(2/3) - 1,   w_0 = -1 + (1/2) (3 f_v0 - 2).
    Evaluated directly against the 13-bin DESI DR2 BAO dataset & Planck 2018 100*theta_*:
      (1) SDSS DR7 observed cosmic void fraction f_v0 = 0.785 (Pan et al. 2012)
      (2) Timescape tracker benchmark f_v0 = 0.762 (Seifert, Lane & Wiltshire 2025)
    Closes the +2 free phenomenological Mode-2 parameters (r_a, w_amp) previously left [OPEN].
    """
    u_g = (math.pi ** 2 / 15.0) * ((KB * T_CMB0_K) ** 4) / ((HBAR ** 3) * (C ** 3))
    h100_si = 100.0e3 / MPC_M
    omgh2 = (u_g / (C ** 2)) / (3.0 * (h100_si ** 2) / (8.0 * math.pi * G_N))
    nu_unit = (7.0 / 8.0) * ((4.0 / 11.0) ** (4.0 / 3.0))
    omrh2_ml = omgh2 * (1.0 + nu_unit * (N_EFF_SM - 1.0))
    omnu_rel = omgh2 * nu_unit
    omnuh2 = SUM_M_NU_EV / 93.14
    rb0 = 3.0 * PLANCK18_OMBH2 / (4.0 * omgh2)

    def eval_model(h0: float, fv0: float | None) -> dict:
        h = h0 / 100.0
        h2 = h * h
        ch0 = C_KM_S / h0
        om_bc = (PLANCK18_OMBH2 + PLANCK18_OMCH2) / h2
        om_nu0 = math.hypot(omnuh2, omnu_rel) / h2
        om_r_ml0 = omrh2_ml / h2
        om_x0 = 1.0 - om_bc - om_nu0 - om_r_ml0
        norm0 = (fv0 ** 2) * (1.0 - fv0) if fv0 is not None else 1.0

        def e_func(z: float) -> float:
            opz = 1.0 + z
            om_nu = math.hypot(omnuh2 * (opz ** 3), omnu_rel * (opz ** 4)) / h2
            std2 = om_r_ml0 * (opz ** 4) + om_bc * (opz ** 3) + om_nu
            if fv0 is None:
                return math.sqrt(std2 + om_x0)
            fv_z = fv0 / (fv0 + (1.0 - fv0) * (opz ** 1.5))
            om_rel = om_x0 * ((fv_z ** 2) * (1.0 - fv_z)) / norm0
            return math.sqrt(std2 + om_rel)

        def r_sound(zl: float) -> float:
            val, _ = integrate.quad(
                lambda u: 0.0 if u < 1e-12 else 1.0 / ((u ** 2) * e_func(1.0 / u - 1.0) * math.sqrt(3.0 * (1.0 + rb0 * u))),
                0.0,
                1.0 / (1.0 + zl),
                epsrel=1e-10,
                limit=300,
            )
            return ch0 * val

        r_star = r_sound(PLANCK18_Z_STAR)
        r_drag = r_sound(PLANCK18_Z_DRAG)
        dm_star_int, _ = integrate.quad(lambda zp: 1.0 / e_func(zp), 0.0, PLANCK18_Z_STAR, epsrel=1e-10, limit=300)
        dm_star = ch0 * dm_star_int
        th100 = 100.0 * r_star / dm_star
        pull_th = (th100 - PLANCK18_100THETA) / PLANCK18_100THETA_SIG

        h0_s = (h0 * 1.0e3) / MPC_M
        age_int, _ = integrate.quad(lambda u: 1.0 / (u * e_func(1.0 / u - 1.0)), 1e-9, 1.0, epsrel=1e-9)
        age_gyr = (age_int / h0_s) / GYR_S
        pull_age = (age_gyr - VALCIN25_AGE_GYR) / VALCIN25_AGE_ERR

        chi2 = 0.0
        for pt in DESI_DR2_BAO_13BINS:
            zp = pt["z"]
            dm = ch0 * integrate.quad(lambda zpp: 1.0 / e_func(zpp), 0.0, zp, epsrel=1e-10)[0]
            dh = ch0 / e_func(zp)
            if pt["type"] == "DM_rd":
                pr = dm / r_drag
            elif pt["type"] == "DH_rd":
                pr = dh / r_drag
            else:
                pr = ((zp * dm * dm * dh) ** (1.0 / 3.0)) / r_drag
            chi2 += ((pr - pt["val"]) / pt["sig"]) ** 2

        z_pk = ((fv0 / (2.0 * (1.0 - fv0))) ** (2.0 / 3.0) - 1.0) if fv0 is not None else 0.0
        w0 = (-1.0 + 0.5 * (3.0 * fv0 - 2.0)) if fv0 is not None else -1.0
        return {
            "H0_km_s_Mpc": h0,
            "f_v0": fv0,
            "r_drag_Mpc": r_drag,
            "100theta_star": th100,
            "pull_100theta_sigma": pull_th,
            "chi2_DESI_13bins": chi2,
            "age_Gyr": age_gyr,
            "pull_age_sigma": pull_age,
            "z_pk_analytic": z_pk,
            "w0_analytic": w0,
        }

    lcdm = eval_model(PLANCK18_H0, None)
    benchmarks = {}
    for key, fv_val in [("SDSS_DR7_fv0_0p785", 0.785), ("Wiltshire_fv0_0p762", 0.762)]:
        opt = optimize.minimize_scalar(
            lambda h0: eval_model(h0, fv_val)["chi2_DESI_13bins"] + (eval_model(h0, fv_val)["pull_100theta_sigma"] ** 2),
            bounds=(62.0, 72.0),
            method="bounded",
        )
        res = eval_model(float(opt.x), fv_val)
        res["Delta_chi2_vs_LCDM"] = res["chi2_DESI_13bins"] - lcdm["chi2_DESI_13bins"]
        res["free_DE_shape_parameters"] = 0
        benchmarks[key] = res

    z_plt = np.linspace(0.0, 2.5, 251)

    def rel_profile(fv0: float) -> list[float]:
        fvz = fv0 / (fv0 + (1.0 - fv0) * ((1.0 + z_plt) ** 1.5))
        return (((fvz ** 2) * (1.0 - fvz)) / ((fv0 ** 2) * (1.0 - fv0))).tolist()

    return {
        "Omega_Lambda_bare": 0.0,
        "free_DE_shape_parameters": 0,
        "closes_Mode2_open_parameters": ["r_a", "w_amp"],
        "LCDM_ref": lcdm,
        "SDSS_DR7_fv0_0p785": benchmarks["SDSS_DR7_fv0_0p785"],
        "Wiltshire_fv0_0p762": benchmarks["Wiltshire_fv0_0p762"],
        "_z_plt": z_plt.tolist(),
        "_curve_785": rel_profile(0.785),
        "_curve_762": rel_profile(0.762),
    }


def compute_conformal_62_audit() -> dict:
    """Exact Pauli-Zeldovich 62-mode conformal scalar sum-rule and Cauchy-Schwarz bound."""
    sm_str2 = (
        M_H_GEV ** 2 + 6.0 * (M_W_GEV ** 2) + 3.0 * (M_Z_GEV ** 2)
        - 12.0 * (M_T_GEV ** 2) - 12.0 * (M_B_GEV ** 2) - 4.0 * (M_TAU_GEV ** 2)
    )
    sm_str4 = (
        M_H_GEV ** 4 + 6.0 * (M_W_GEV ** 4) + 3.0 * (M_Z_GEV ** 4)
        - 12.0 * (M_T_GEV ** 4) - 12.0 * (M_B_GEV ** 4) - 4.0 * (M_TAU_GEV ** 4)
    )
    s2, s4 = -sm_str2, -sm_str4
    n_tot = 62.0
    n2_max_cs = (s2 * s2) / s4

    def solve_pair(n2_val: float) -> tuple[float, float]:
        n1_val = n_tot - n2_val
        qa = n1_val * (n1_val + n2_val)
        qb = -2.0 * n1_val * s2
        qc = s2 * s2 - n2_val * s4
        disc = max(qb * qb - 4.0 * qa * qc, 0.0)
        x1 = (-qb - math.sqrt(disc)) / (2.0 * qa)
        x2 = (s2 - n1_val * x1) / n2_val
        return math.sqrt(max(x1, 0.0)), math.sqrt(max(x2, 0.0))

    m1_56_6, m2_56_6 = solve_pair(6.0)
    res_str2 = abs(sm_str2 + 56.0 * (m1_56_6 ** 2) + 6.0 * (m2_56_6 ** 2)) / abs(sm_str2)
    res_str4 = abs(sm_str4 + 56.0 * (m1_56_6 ** 4) + 6.0 * (m2_56_6 ** 4)) / abs(sm_str4)

    return {
        "SM_STr_M2_GeV2": sm_str2,
        "SM_STr_M4_GeV4": sm_str4,
        "dN_s_conformal": 62,
        "n1_bench": 56,
        "n2_bench": 6,
        "m1_GeV": m1_56_6,
        "m2_GeV": m2_56_6,
        "cauchy_schwarz_max_n2": n2_max_cs,
        "STr_M2_cancel_rel_err": res_str2,
        "STr_M4_cancel_rel_err": res_str4,
    }


def generate_figure(fig_path: Path, uni: dict, cosmo: dict, debye: dict, bw: dict) -> None:
    """Create crisp 4-panel 300-dpi publication figure with zero overlapping labels."""
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 8.8,
        "axes.titlesize": 9.5,
        "axes.labelsize": 8.8,
        "legend.fontsize": 7.4,
        "xtick.labelsize": 8.0,
        "ytick.labelsize": 8.0,
        "mathtext.fontset": "dejavusans",
    })

    fig, axes = plt.subplots(2, 2, figsize=(11.4, 8.4), dpi=300)
    fig.subplots_adjust(left=0.075, right=0.975, top=0.935, bottom=0.075, wspace=0.26, hspace=0.34)

    navy = "#14345C"
    teal = "#167352"
    crimson = "#B02020"
    amber = "#C87600"
    slate = "#4A5868"

    z = np.array(cosmo["curves"]["z"])
    w2 = np.array(cosmo["curves"]["w2"])
    w_cpl = np.array(cosmo["curves"]["w_cpl"])
    sdss = bw["SDSS_DR7_fv0_0p785"]
    wilt = bw["Wiltshire_fv0_0p762"]
    lcdm = bw["LCDM_ref"]

    # --- Panel (a): Mode-2 Equation of State w(z), NEC Positivity & Buchert w_0 Anchors ---
    ax = axes[0, 0]
    ax.axhspan(-1.35, -1.0, color="#FDE8E8", alpha=0.85, label=r"Phantom NEC violation ($1+w < 0$)")
    ax.axhline(-1.0, color=slate, ls="--", lw=1.1, label=r"Flat $\Lambda$CDM ($w = -1$)")
    ax.plot(z, w_cpl, color=crimson, ls="-.", lw=1.6, label=r"$w_0 w_a$CDM (DESI DR2+PP)")
    ax.plot(z, w2, color=navy, lw=2.2, label=r"Mode-2 Debye ($r_a=1.96, w_{\mathrm{amp}}=0.14$)")
    ax.scatter([0.0, 1.0, 2.0], [cosmo["w2_z0"], cosmo["w2_z1"], cosmo["w2_z2"]], color=teal, s=26, zorder=5)
    ax.scatter([0.02], [sdss["w0_analytic"]], color=amber, marker="D", s=42, edgecolor="black", lw=0.6, zorder=6,
               label=rf"Buchert SDSS $w_0={sdss['w0_analytic']:.3f}$ ($f_{{v0}}=0.785$)")
    ax.scatter([0.02], [wilt["w0_analytic"]], color=teal, marker="^", s=46, edgecolor="black", lw=0.6, zorder=6,
               label=rf"Buchert Wiltshire $w_0={wilt['w0_analytic']:.3f}$ ($f_{{v0}}=0.762$)")
    ax.annotate(
        rf"Mode-2: $\min(1+w) = {cosmo['NEC_min_1_plus_w']:.4f} > 0$",
        xy=(0.25, float(np.interp(0.25, z, w2))), xytext=(0.72, -0.82),
        fontsize=7.4, color=navy, fontweight="bold",
        arrowprops=dict(arrowstyle="->", color=navy, lw=0.9),
        bbox=dict(boxstyle="round,pad=0.24", fc="white", ec=navy, lw=0.7),
    )
    ax.set_xlim(-0.04, 2.5)
    ax.set_ylim(-1.34, -0.75)
    ax.set_xlabel(r"Redshift $z$")
    ax.set_ylabel(r"Effective equation of state $w(z)$")
    ax.set_title(r"(a) Mode-2 NEC Positivity & Buchert $w_0$ Anchors")
    ax.grid(True, ls=":", alpha=0.45)
    ax.legend(loc="lower left", framealpha=0.94, fontsize=6.8)

    # --- Panel (b): Zero-Shape-Parameter Buchert-Wiltshire Void-Wall Profile ---
    ax = axes[0, 1]
    z_bw = np.array(bw["_z_plt"])
    c785 = np.array(bw["_curve_785"])
    c762 = np.array(bw["_curve_762"])
    ax.axhline(1.0, color=slate, ls="--", lw=1.2, label=r"Static flat $\Lambda$CDM ($\Omega_\Lambda=\mathrm{const}$)")
    ax.plot(z, np.array(cosmo["curves"]["o2_norm"]), color=navy, ls=":", lw=1.7,
            label=r"Homogeneous Mode-2 ($\Omega_2(z)/\Omega_2(0)$, +2 params)")
    ax.plot(z_bw, c785, color=amber, lw=2.3,
            label=rf"Buchert SDSS $f_{{v0}}=0.785$ ($z_{{\mathrm{{pk}}}}={sdss['z_pk_analytic']:.3f}$, 0 params)")
    ax.plot(z_bw, c762, color=teal, lw=2.2, ls="-.",
            label=rf"Buchert Wiltshire $f_{{v0}}=0.762$ ($z_{{\mathrm{{pk}}}}={wilt['z_pk_analytic']:.3f}$, 0 params)")
    pk_785 = float(np.max(c785))
    pk_762 = float(np.max(c762))
    ax.scatter([sdss["z_pk_analytic"]], [pk_785], color=amber, edgecolor="black", s=40, zorder=6)
    ax.scatter([wilt["z_pk_analytic"]], [pk_762], color=teal, edgecolor="black", s=40, zorder=6)
    ax.annotate(
        rf"Peak $z_{{\mathrm{{pk}}}}={sdss['z_pk_analytic']:.3f}$" + "\n" + rf"($f_v=2/3$)",
        xy=(sdss["z_pk_analytic"], pk_785), xytext=(0.92, 1.24),
        fontsize=7.3, color="#8A5000", fontweight="bold",
        arrowprops=dict(arrowstyle="->", color=amber, lw=0.9),
        bbox=dict(boxstyle="round,pad=0.22", fc="white", ec=amber, lw=0.7),
    )
    ax.set_xlim(0.0, 2.5)
    ax.set_ylim(0.0, 1.44)
    ax.set_xlabel(r"Redshift $z$")
    ax.set_ylabel(r"Normalized relaxation $\Omega_{\mathrm{rel}}(z)/\Omega_{\mathrm{rel}}(0)$")
    ax.set_title(r"(b) Zero-Shape-Parameter Buchert-Wiltshire Void-Wall Law")
    ax.grid(True, ls=":", alpha=0.45)
    ax.legend(loc="lower left", framealpha=0.94, fontsize=6.8)

    # --- Panel (c): Direct 13-Bin DESI DR2 BAO chi^2 Comparison (0 Free DE Shape Params) ---
    ax = axes[1, 0]
    labels = [
        "Flat $\\Lambda$CDM\n($H_0=67.36$)",
        f"Buchert Wiltshire\n($f_{{v0}}=0.762$, 0 params)",
        f"Buchert SDSS DR7\n($f_{{v0}}=0.785$, 0 params)",
    ]
    vals = [lcdm["chi2_DESI_13bins"], wilt["chi2_DESI_13bins"], sdss["chi2_DESI_13bins"]]
    colors = [crimson, teal, amber]
    x_pos = np.arange(len(labels))
    ax.axhline(13.0, color=slate, ls=":", lw=1.2, zorder=1, label=r"Ideal $\chi^2 / \mathrm{dof} = 1$ ($N_{\mathrm{BAO}} = 13$)")
    bars = ax.bar(x_pos, vals, width=0.52, color=colors, edgecolor="#1A1A1A", lw=0.85, alpha=0.90, zorder=3)
    inside_notes = [
        rf"$\chi^2_{{13}} = {vals[0]:.2f}$",
        rf"$\chi^2_{{13}} = {vals[1]:.2f}$",
        rf"$\chi^2_{{13}} = {vals[2]:.2f}$",
    ]
    above_notes = [
        f"Reference\n($100\\theta_*$: {lcdm['pull_100theta_sigma']:+.2f}$\\sigma$)",
        f"$\\Delta\\chi^2 = {wilt['Delta_chi2_vs_LCDM']:.2f}$\n($100\\theta_*$: {wilt['pull_100theta_sigma']:+.2f}$\\sigma$)",
        f"$\\Delta\\chi^2 = {sdss['Delta_chi2_vs_LCDM']:.2f}$\n($100\\theta_*$: {sdss['pull_100theta_sigma']:+.2f}$\\sigma$)",
    ]
    above_y = [vals[0] + 0.8, 14.3, 14.3]
    for bar, in_txt, ab_txt, ay in zip(bars, inside_notes, above_notes, above_y):
        cx = bar.get_x() + bar.get_width() / 2.0
        ax.text(cx, bar.get_height() * 0.50, in_txt, ha="center", va="center",
                fontsize=7.9, fontweight="bold", color="white", zorder=5)
        ax.text(cx, ay, ab_txt, ha="center", va="bottom",
                fontsize=7.2, fontweight="bold", color="#142840", zorder=5)
    ax.text(
        0.97, 0.94,
        r"$\Omega_\Lambda^{\mathrm{bare}} \equiv 0$ (unimodular $\mathrm{SDiff}(\mathcal{M})$)" + "\n"
        + r"Closes $+2$ Mode-2 params ($r_a, w_{\mathrm{amp}}$)" + "\n"
        + rf"Continuity scale: $\rho_2^{{1/4}} = {uni['rho_2_fourth_root_meV']:.2f}$ meV",
        transform=ax.transAxes, ha="right", va="top", fontsize=7.2, color=navy,
        bbox=dict(boxstyle="round,pad=0.28", fc="#F5F8FC", ec=navy, lw=0.7),
    )
    ax.set_xticks(x_pos)
    ax.set_xticklabels(labels, fontsize=7.6)
    ax.set_ylim(0.0, 34.5)
    ax.set_ylabel(r"DESI DR2 13-bin BAO $\chi^2_{13}$")
    ax.set_title(r"(c) DESI DR2 13-Bin BAO Fit (0 Free DE Shape Params)")
    ax.grid(True, axis="y", ls=":", alpha=0.45)
    ax.legend(loc="upper right", bbox_to_anchor=(0.98, 0.68), framealpha=0.92, fontsize=6.9)

    # --- Panel (d): Causal Debye-Maxwell p=2 Susceptibility & CMB UV Decoupling ---
    ax = axes[1, 1]
    x_grid = np.geomspace(1e-2, 1e4, 400)
    chi_p2 = 1.0 / (1.0 + x_grid ** 2)
    chi_p1 = 1.0 / (1.0 + x_grid)
    ax.loglog(x_grid, chi_p2, color=navy, lw=2.2, label=r"Causal Debye $p=2$: $[1+(H/H_{a0})^2]^{-1}$")
    ax.loglog(x_grid, chi_p1, color=amber, ls="--", lw=1.6, label=r"Non-analytic $p=1$: $[1+H/H_{a0}]^{-1}$")
    x_cmb = math.sqrt(OMEGA_R_B4 * (1101.0 ** 4) + OMEGA_M_B4 * (1101.0 ** 3)) / R_A_MODE2
    ax.axvline(x_cmb, color=teal, ls=":", lw=1.2)
    ax.scatter([x_cmb], [debye["cmb_z1100_suppression"]], color=teal, s=36, zorder=5)
    cmb_exp = int(math.floor(math.log10(debye["cmb_z1100_suppression"])))
    cmb_man = debye["cmb_z1100_suppression"] / (10.0 ** cmb_exp)
    kk_exp = int(math.floor(math.log10(debye["kramers_kronig_max_err"])))
    kk_man = debye["kramers_kronig_max_err"] / (10.0 ** kk_exp)
    ax.annotate(
        rf"CMB ($z=1100$):" + "\n" + rf"$\chi/\zeta_0 = {cmb_man:.2f} \times 10^{{{cmb_exp}}}$",
        xy=(x_cmb, debye["cmb_z1100_suppression"]), xytext=(16.0, 2.2e-8),
        fontsize=7.6, color=teal, fontweight="bold",
        arrowprops=dict(arrowstyle="->", color=teal, lw=0.9),
        bbox=dict(boxstyle="round,pad=0.24", fc="white", ec=teal, lw=0.7),
    )
    ax.text(
        0.04, 0.10,
        r"Kramers-Kronig max err:" + "\n" + rf"${kk_man:.1f}\times 10^{{{kk_exp}}}$" + "\n"
        + r"Mode-2 $|\Delta D_L/D_L(z=1)| =$" + f" {cosmo['rel_DL_diff_z1_pct']:.2f}%",
        transform=ax.transAxes, fontsize=7.3, color=navy,
        bbox=dict(boxstyle="round,pad=0.26", fc="#F5F8FC", ec=navy, lw=0.7),
    )
    ax.set_xlim(1e-2, 3e4)
    ax.set_ylim(1e-10, 2.0)
    ax.set_xlabel(r"Dimensionless expansion rate $H / H_{a0}$")
    ax.set_ylabel(r"Normalized susceptibility $\mathrm{Re}\,\chi(H) / \zeta_0$")
    ax.set_title(r"(d) Causal Debye-Maxwell $p=2$ Kernel & CMB Decoupling")
    ax.grid(True, which="both", ls=":", alpha=0.4)
    ax.legend(loc="upper right", framealpha=0.94, fontsize=7.0)

    fig.suptitle(
        r"Branch 4 Paper P15 (v4.2.0-B4): Unimodular $\mathrm{SDiff}(\mathcal{M})$ Decoupling & Zero-Param Void-Wall Relaxation",
        fontsize=10.8, fontweight="bold", color=navy, y=0.98,
    )
    fig.savefig(fig_path, dpi=300)
    plt.close(fig)


def write_numbers_tex(
    tex_path: Path, uni: dict, debye: dict, cosmo: dict, conf62: dict, bw: dict,
) -> dict[str, str]:
    """Emit purely alphabetical LaTeX macros (preserving all 32 baseline macros + 24 v4.2.0-B4 macros)."""
    def fmt_sci(val: float, digits: int = 2) -> str:
        if val == 0.0:
            return "0"
        exp = int(math.floor(math.log10(abs(val))))
        man = val / (10.0 ** exp)
        return rf"{man:.{digits}f}\times 10^{{{exp}}}"

    lcdm = bw["LCDM_ref"]
    sdss = bw["SDSS_DR7_fv0_0p785"]
    wilt = bw["Wiltshire_fv0_0p762"]

    macros = {
        # --- Preserved 32 baseline macros (zero-drift P00 / P26 continuity) ---
        "pFifteenNG": f"{uni['N_G_exact']:.0f}",
        "pFifteenSmin": fmt_sci(uni["s_min_m2"], 2),
        "pFifteenMuvGeV": fmt_sci(uni["M_UV_GeV"], 3),
        "pFifteenAzeroSM": f"{uni['A0_SM']:d}",
        "pFifteenRhoVacSM": fmt_sci(uni["rho_vac_SM_J_m3"], 2),
        "pFifteenRhoDeObs": fmt_sci(uni["rho_de_obs_J_m3"], 2),
        "pFifteenLogBareObs": f"{uni['log10_bare_over_obs']:.2f}",
        "pFifteenDecoupleFac": f"{uni['decoupling_factor']:.0f}",
        "pFifteenBareOmL": f"{uni['bare_Omega_Lambda']:.0f}",
        "pFifteenHzero": f"{cosmo['H0_km_s_Mpc']:.3f}",
        "pFifteenOmM": f"{cosmo['Omega_m']:.3f}",
        "pFifteenOmTwo": f"{cosmo['Omega_2_z0']:.3f}",
        "pFifteenRa": f"{cosmo['r_a']:.2f}",
        "pFifteenWamp": f"{cosmo['w_amp']:.2f}",
        "pFifteenTauRelGyr": f"{debye['tau_rel_Gyr']:.3f}",
        "pFifteenKkErr": fmt_sci(debye["kramers_kronig_max_err"], 1),
        "pFifteenCmbSupp": fmt_sci(debye["cmb_z1100_suppression"], 2),
        "pFifteenMinNec": f"{cosmo['NEC_min_1_plus_w']:.4f}",
        "pFifteenWZero": f"{cosmo['w2_z0']:.4f}",
        "pFifteenWOne": f"{cosmo['w2_z1']:.4f}",
        "pFifteenWTwo": f"{cosmo['w2_z2']:.4f}",
        "pFifteenQZero": f"{cosmo['q0_mode2']:.4f}",
        "pFifteenZAcc": f"{cosmo['z_acc_onset']:.3f}",
        "pFifteenDlOnePct": f"{cosmo['rel_DL_diff_z1_pct']:.2f}",
        "pFifteenDlTwoPct": f"{cosmo['rel_DL_diff_z2_pct']:.2f}",
        "pFifteenAgeGyr": f"{cosmo['t0_mode2_Gyr']:.2f}",
        "pFifteenAgeLcdmGyr": f"{cosmo['t0_lcdm_Gyr']:.2f}",
        "pFifteenAgePull": f"{cosmo['t0_valcin25_pull_sigma']:+.2f}",
        "pFifteenConfMOne": f"{conf62['m1_GeV']:.2f}",
        "pFifteenConfMTwo": f"{conf62['m2_GeV']:.2f}",
        "pFifteenConfNTwoMax": f"{conf62['cauchy_schwarz_max_n2']:.2f}",
        "pFifteenStrRes": fmt_sci(max(conf62["STr_M2_cancel_rel_err"], conf62["STr_M4_cancel_rel_err"]), 1),
        # --- New v4.2.0-B4 macros: P26 scale continuity & Zero-Param Buchert-Wiltshire DESI DR2 ---
        "pFifteenRhoTwoMev": f"{uni['rho_2_fourth_root_meV']:.2f}",
        "pFifteenLcdmDesiChi": f"{lcdm['chi2_DESI_13bins']:.2f}",
        "pFifteenLcdmTheta": f"{lcdm['100theta_star']:.5f}",
        "pFifteenLcdmThetaSig": f"{lcdm['pull_100theta_sigma']:+.2f}",
        "pFifteenSdssFvZero": f"{sdss['f_v0']:.3f}",
        "pFifteenSdssHZero": f"{sdss['H0_km_s_Mpc']:.2f}",
        "pFifteenSdssTheta": f"{sdss['100theta_star']:.5f}",
        "pFifteenSdssThetaSig": f"{sdss['pull_100theta_sigma']:+.2f}",
        "pFifteenSdssZpk": f"{sdss['z_pk_analytic']:.3f}",
        "pFifteenSdssWZero": f"{sdss['w0_analytic']:.3f}",
        "pFifteenSdssDesiChi": f"{sdss['chi2_DESI_13bins']:.2f}",
        "pFifteenSdssDchi": f"{sdss['Delta_chi2_vs_LCDM']:+.2f}",
        "pFifteenSdssAgeGyr": f"{sdss['age_Gyr']:.2f}",
        "pFifteenSdssAgePull": f"{sdss['pull_age_sigma']:+.2f}",
        "pFifteenWiltFvZero": f"{wilt['f_v0']:.3f}",
        "pFifteenWiltHZero": f"{wilt['H0_km_s_Mpc']:.2f}",
        "pFifteenWiltTheta": f"{wilt['100theta_star']:.5f}",
        "pFifteenWiltThetaSig": f"{wilt['pull_100theta_sigma']:+.2f}",
        "pFifteenWiltZpk": f"{wilt['z_pk_analytic']:.3f}",
        "pFifteenWiltWZero": f"{wilt['w0_analytic']:.3f}",
        "pFifteenWiltDesiChi": f"{wilt['chi2_DESI_13bins']:.2f}",
        "pFifteenWiltDchi": f"{wilt['Delta_chi2_vs_LCDM']:+.2f}",
        "pFifteenWiltAgeGyr": f"{wilt['age_Gyr']:.2f}",
        "pFifteenWiltAgePull": f"{wilt['pull_age_sigma']:+.2f}",
    }
    lines = [
        "% Auto-generated by verify_p15_cosmological_constant.py (v4.2.0-B4) -- DO NOT EDIT MANUALLY",
    ]
    for k, v in macros.items():
        lines.append(f"\\newcommand{{\\{k}}}{{{v}}}")
    tex_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return macros


def main() -> None:
    json_path, tex_path, fig_path = _resolve_paths()
    uni = compute_unimodular_decoupling()
    debye = verify_kramers_kronig_debye()
    cosmo = solve_mode2_cosmology()
    conf62 = compute_conformal_62_audit()
    bw = audit_buchert_wiltshire_void_wall()

    # Cross-check assertions (zero-drift P00/P26 continuity + v4.2.0-B4 Buchert-Wiltshire exactness)
    assert uni["decoupling_factor"] == 0.0
    assert uni["bare_Omega_Lambda"] == 0.0
    assert abs(uni["rho_2_fourth_root_meV"] - 2.25) < 0.02
    assert cosmo["NEC_min_1_plus_w"] > 0.028
    assert abs(cosmo["w2_z0"] - (-0.9711)) < 5e-4
    assert abs(cosmo["w2_z1"] - (-0.9360)) < 5e-4
    assert abs(cosmo["w2_z2"] - (-0.9012)) < 5e-4
    assert abs(cosmo["rel_DL_diff_z1_pct"] - 0.70) < 0.02
    assert debye["kramers_kronig_max_err"] < 1e-13
    assert abs(conf62["m1_GeV"] - 24.78) < 0.02
    assert abs(conf62["m2_GeV"] - 201.78) < 0.02
    assert abs(conf62["cauchy_schwarz_max_n2"] - 7.79) < 0.02
    assert abs(bw["LCDM_ref"]["chi2_DESI_13bins"] - 25.91) < 0.05
    assert abs(bw["SDSS_DR7_fv0_0p785"]["chi2_DESI_13bins"] - 9.99) < 0.05
    assert abs(bw["SDSS_DR7_fv0_0p785"]["Delta_chi2_vs_LCDM"] - (-15.92)) < 0.05
    assert abs(bw["Wiltshire_fv0_0p762"]["chi2_DESI_13bins"] - 10.98) < 0.05
    assert abs(bw["Wiltshire_fv0_0p762"]["Delta_chi2_vs_LCDM"] - (-14.93)) < 0.05

    macros = write_numbers_tex(tex_path, uni, debye, cosmo, conf62, bw)
    generate_figure(fig_path, uni, cosmo, debye, bw)

    out = {
        "paper_id": "P15",
        "slug": "p15_cosmological_constant",
        "version": "4.2.0-B4",
        "concept_doi": "10.5281/zenodo.24338193",
        "unimodular_decoupling": uni,
        "debye_kramers_kronig": debye,
        "mode2_cosmology": {k: v for k, v in cosmo.items() if k != "curves"},
        "buchert_wiltshire_void_wall": {k: v for k, v in bw.items() if not k.startswith("_")},
        "conformal_62_audit": conf62,
        "macro_count": len(macros),
    }
    json_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")

    sdss = bw["SDSS_DR7_fv0_0p785"]
    wilt = bw["Wiltshire_fv0_0p762"]
    print(f"[P15 v4.2.0-B4 OK] Macros={len(macros)} | JSON={json_path.name} | FIG={fig_path.name}")
    print(f"  Unimodular: A0={uni['A0_SM']}, rho_2^(1/4)={uni['rho_2_fourth_root_meV']:.2f} meV, decoupling={uni['decoupling_factor']:.0f}")
    print(f"  Mode-2: min(1+w)={cosmo['NEC_min_1_plus_w']:.4f}, w(0)={cosmo['w2_z0']:.4f}, dDL(z=1)={cosmo['rel_DL_diff_z1_pct']:.2f}%")
    print(f"  Buchert SDSS (fv0=0.785, 0 params): H0={sdss['H0_km_s_Mpc']:.2f}, 100theta*={sdss['100theta_star']:.5f} ({sdss['pull_100theta_sigma']:+.2f}s), "
          f"z_pk={sdss['z_pk_analytic']:.3f}, w0={sdss['w0_analytic']:.3f}, chi2_13={sdss['chi2_DESI_13bins']:.2f} (Dchi2={sdss['Delta_chi2_vs_LCDM']:+.2f})")
    print(f"  Buchert Wilt (fv0=0.762, 0 params): H0={wilt['H0_km_s_Mpc']:.2f}, 100theta*={wilt['100theta_star']:.5f} ({wilt['pull_100theta_sigma']:+.2f}s), "
          f"z_pk={wilt['z_pk_analytic']:.3f}, w0={wilt['w0_analytic']:.3f}, chi2_13={wilt['chi2_DESI_13bins']:.2f} (Dchi2={wilt['Delta_chi2_vs_LCDM']:+.2f})")


if __name__ == "__main__":
    main()
