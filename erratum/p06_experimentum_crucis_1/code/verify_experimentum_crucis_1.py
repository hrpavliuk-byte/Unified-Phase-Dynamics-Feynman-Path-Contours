#!/usr/bin/env python3
"""
Experimentum Crucis 1 (Version 6.1.0) -- Permanent Concept DOI: 10.5281/zenodo.24339964
Unified Phase Dynamics of Feynman Path Contours (Core Treatise v2.4.0 DOI: 10.5281/zenodo.24747001)

Self-contained, strictly portable numerical verification engine (works in both
structured code/+data/ and flat single-directory layouts).

Computes and reproduces:
  Part A: Four cryogenic Meissner-trap solid-state noise models
          (Anderson-Kim vortex flux creep, 1/f flux-driven heating,
           surface unpaired-spin 1/f dephasing under B_op < (2/3) B_c vs.
           exact zero-field Hahn-echo ln(2) variance, single-turn SQUID scaling).
  Part B: Zero-field (B_ff = 0) free-fall QGEM architectures, two electromagnetic
          no-go constraints (uniform bias field exclusion, collinear Faraday plate
          exclusion), 2D (R, D/R) sweep, and the unshielded R = 8.0 um 208Pb regime.
  Part C: Seven-bound empirical safety audit of the optional colored non-Markovian
          gravitational-collapse extension (Gran Sasso HPGe, XENONnT keV X-rays,
          Earth geothermal heat, dissipative friction, Vinante cantilever,
          Bild/Fadel sapphire cat, LISA Pathfinder), plus quantitative exclusion audit
          of sub-micron optical 28Si spheres and static 192Os/208Pb magnetic traps.

Outputs:
  - data/results_experimentum_crucis_1.json (or sibling JSON in flat mode)
  - numbers_experimentum_crucis_1.tex
  - fig_meissner_flux_dynamics.png
  - fig_meissner_qgem_sweetspot.png
"""

from __future__ import annotations

import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


# --- Exact CODATA Physical Constants ---
C = 299792458.0                      # m/s (exact)
HBAR = 1.054571817e-34               # J s
G_N = 6.67430e-11                    # m^3 kg^-1 s^-2
K_B = 1.380649e-23                   # J/K (exact)
E_CHARGE = 1.602176634e-19           # C (exact)
MU_0 = 4.0 * math.pi * 1.0e-7        # N A^-2
MU_B = 9.2740100783e-24              # J T^-1
PHI_0 = 2.067833848e-15              # Wb
U_AMU = 1.66053906660e-27            # kg
M_HE4 = 6.6464764e-27                # kg (4He atomic mass)
M_SI28_ATOM = 27.976926535 * U_AMU   # kg (28Si atomic mass)
L_P = math.sqrt(HBAR * G_N / (C ** 3))
S_MIN = (L_P ** 2) / 48.0            # Double-quartic UV scale s_min = l_P^2 / 48
ZETA_9 = 1.0020083928260822

# Exact single-turn circular pickup loop max |dPhi/dz| coefficient at z = a/2
C_SQUID_1TURN = 1.5 * 16.0 / (25.0 * math.sqrt(5.0))  # 0.42932505...

# Optional colored non-Markovian collapse extension parameters
R_LOC_M = 2.05e-13                   # 205 fm
OMEGA_C_RAD_S = 1.0e6                # 10^6 rad/s
T_NOISE_K = 2.7255                   # 2.7255 K

# Material densities and cryogenic benchmark conditions
RHO_OS192 = 22590.0                  # kg/m^3 (192Os, Type-I Bc = 7.0 mT)
RHO_PB208 = 11340.0                  # kg/m^3 (208Pb, Type-I Bc = 80.3 mT)
RHO_SI28 = 2329.0                    # kg/m^3 (28Si, dielectric)
T_CRYO_K = 0.010                     # 10 mK
P_XHV_MBAR = 1.0e-16                 # 10^-16 mbar
P_OPTICAL_MBAR = 1.0e-14             # 10^-14 mbar optical benchmark vacuum
TAU_TARGET_S = 0.010                 # 10.0 ms millisecond collapse benchmark
ARNDT_INTERF_RECORD_AMU = 1.7e5      # Current matter-wave interferometry mass record


def resolve_paths() -> tuple[Path, Path]:
    """Support both structured (code/ + data/) and flat single-directory layouts."""
    here = Path(__file__).resolve().parent
    if here.name == "code":
        data_dir = here.parent / "data"
        data_dir.mkdir(parents=True, exist_ok=True)
        return data_dir, here.parent
    return here, here


def sci_tex(val: float, digits: int = 2) -> str:
    """Format positive float into clean LaTeX scientific notation."""
    if val == 0.0 or not math.isfinite(val):
        return "0"
    exp = int(math.floor(math.log10(abs(val))))
    man = val / (10.0 ** exp)
    if round(man, digits) >= 10.0:
        man /= 10.0
        exp += 1
    return f"{man:.{digits}f}\\times 10^{{{exp}}}"


def delta_E_G_3d(M: float, R: float, d: float) -> float:
    """Exact closed-form 3D uniform-sphere gravitational self-energy difference."""
    xi = d / (2.0 * R)
    if xi <= 1.0:
        f_xi = 2.0 * (xi ** 2) - 1.5 * (xi ** 3) + 0.2 * (xi ** 5)
    else:
        f_xi = 1.2 - 0.5 / xi
    return G_N * (M ** 2) * f_xi / R


def radius_for_tau_dp(rho: float, tau_target: float = TAU_TARGET_S, f_geom: float = 0.7) -> float:
    """Invert Delta E_G = f_geom * (16 pi^2 / 9) G rho^2 R^5 = hbar / tau_target."""
    return (9.0 * HBAR / (16.0 * (math.pi ** 2) * f_geom * G_N * (rho ** 2) * tau_target)) ** 0.2


def eval_qgem_config(
    name: str,
    rho: float,
    R_m: float,
    d_m: float,
    D_m: float,
    B_op: float,
    P_mbar: float = 1e-16,
    T_K: float = 0.010,
    f0_hz: float = 100.0,
    G_stray: float = 1.0e-6,
) -> dict:
    """
    Zero-field (B_ff = 0) free-fall QGEM evaluation using:
      - Exact collinear 4-branch gravitational entangling phase;
      - Exact quantum hard-sphere 2*pi*R^2 gas diffraction;
      - Exact Sendelbach 1/f surface-spin Hahn-echo integral = ln(2);
      - Exact retarded Feinberg-Sucher / Boyer 143/(16*pi) differential Casimir-Polder ratio;
      - Diamagnetic induced-dipole bias exclusion and collinear sphere-plate sensitivity.
    """
    M = (4.0 / 3.0) * math.pi * (R_m ** 3) * rho
    M_amu = M / U_AMU
    delta_C = G_N * M / (R_m * (C ** 2))
    uv_corr_lp4 = (L_P / R_m) ** 4
    uv_corr_dq = (S_MIN / (R_m ** 2)) ** 2
    gap = D_m - d_m - 2.0 * R_m

    # Exact collinear 4-branch QGEM gravitational entangling phase rate
    dU_grav = G_N * (M ** 2) * (1.0 / (D_m - d_m) + 1.0 / (D_m + d_m) - 2.0 / D_m)
    omega_qgem = dU_grav / HBAR
    t_pi = math.pi / omega_qgem if omega_qgem > 0 else float("inf")
    drop_m = 0.5 * 9.81 * (t_pi ** 2) if math.isfinite(t_pi) else float("inf")

    # Parallel geometry t_pi for reference
    dU_grav_par = 2.0 * G_N * (M ** 2) * (1.0 / D_m - 1.0 / math.sqrt(D_m ** 2 + d_m ** 2))
    t_pi_par = (math.pi * HBAR / dU_grav_par) if dU_grav_par > 0 else float("inf")

    # Exact retarded Casimir-Polder differential entangling phase ratio (143 / (16*pi))
    dU_cp = (143.0 / (16.0 * math.pi)) * HBAR * C * (R_m ** 6) * (
        1.0 / ((D_m - d_m) ** 7) + 1.0 / ((D_m + d_m) ** 7) - 2.0 / (D_m ** 7)
    )
    cp_phase_ratio = dU_cp / dU_grav if dU_grav > 0 else float("inf")

    # Induced diamagnetic dipole-dipole coupling at B_0 = 50 mT (axial: |1 - 3 cos^2(0)| = 2)
    m_50mT = (2.0 * math.pi * (R_m ** 3) * 0.050) / MU_0
    dU_mag_50mT_axial = (MU_0 * (m_50mT ** 2) / (4.0 * math.pi)) * 2.0 * (
        1.0 / ((D_m - d_m) ** 3) + 1.0 / ((D_m + d_m) ** 3) - 2.0 / (D_m ** 3)
    )
    mag_to_grav_50mT = dU_mag_50mT_axial / dU_grav if dU_grav > 0 else float("inf")
    B_res_1pct_T = (
        0.050 * math.sqrt(0.01 / mag_to_grav_50mT)
        if (math.isfinite(mag_to_grav_50mT) and mag_to_grav_50mT > 0)
        else 0.0
    )

    # Sphere-plate retarded Casimir-Polder E1 lower bound for a midpoint plate at D/2
    z1 = 0.5 * (D_m - d_m)
    z2 = 0.5 * (D_m + d_m)
    if z1 > R_m and math.isfinite(t_pi):
        plate_dphi_E1 = (3.0 / (8.0 * math.pi)) * C * (R_m ** 3) * (1.0 / (z1 ** 4) - 1.0 / (z2 ** 4)) * t_pi
        plate_sens_rad_per_m = (3.0 / (8.0 * math.pi)) * C * (R_m ** 3) * (4.0 / (z1 ** 5) - 4.0 / (z2 ** 5)) * t_pi
        plate_pos_tol_pm = (0.1 / plate_sens_rad_per_m) * 1e12 if plate_sens_rad_per_m > 0 else float("inf")
    else:
        plate_dphi_E1 = float("nan")
        plate_sens_rad_per_m = float("nan")
        plate_pos_tol_pm = float("nan")

    # Quantum hard-sphere gas decoherence (2*pi*R^2 total cross section for k_th*R >> 1)
    P_Pa = P_mbar * 100.0
    v_th = math.sqrt(2.0 * K_B * T_K / M_HE4)
    lam_gas = HBAR / (M_HE4 * v_th)
    f_gas = 1.0 - math.exp(-0.5 * ((d_m / lam_gas) ** 2)) if (d_m / lam_gas) < 20.0 else 1.0
    g_gas_1 = 2.0 * ((4.0 * math.pi * (R_m ** 2) * P_Pa) / math.sqrt(2.0 * math.pi * M_HE4 * K_B * T_K)) * f_gas

    # Surface unpaired-spin 1/f dephasing (sigma_s = 1e17 m^-2, Sendelbach 10-decade norm)
    N_s = 4.0 * math.pi * (R_m ** 2) * 1.0e17
    x_stat = (MU_B * B_op) / (K_B * T_K)
    sech2_stat = 1.0 / (math.cosh(min(x_stat, 300.0)) ** 2)
    A_mu2_stat = (N_s * (MU_B ** 2) / 23.0) * sech2_stat
    G_B_stat = (2.0 / 3.0) * MU_0 * rho * 9.81 / B_op
    g_spin_stat_1 = (G_B_stat ** 2) * (A_mu2_stat / f0_hz) * (d_m ** 2) / (2.0 * (HBAR ** 2))

    # Exact zero-field (B_ff = 0, sech^2 = 1) Hahn-echo 1/f phase variance (ln 2 integral)
    A_mu2_ff0 = N_s * (MU_B ** 2) / 23.0
    coeff_spin_ff_1 = ((G_stray * d_m / HBAR) ** 2) * A_mu2_ff0 * math.log(2.0)
    dphi2_spin_ff_1 = coeff_spin_ff_1 * (t_pi ** 2) if math.isfinite(t_pi) else float("inf")
    g_spin_ff_eff_1 = (dphi2_spin_ff_1 / (2.0 * t_pi)) if (math.isfinite(t_pi) and t_pi > 0) else 0.0

    g_markov_2 = 2.0 * (g_gas_1 + 1.0e-4)
    if math.isfinite(t_pi) and t_pi < 1e6:
        vis_qgem = math.exp(-g_markov_2 * t_pi - dphi2_spin_ff_1)
        vis_1 = math.sqrt(vis_qgem)
    else:
        vis_qgem = 0.0
        vis_1 = 0.0

    # Exact single-turn circular SQUID sensitivity (C_SQUID_1TURN = 0.429325 at z = a/2)
    S_phi_rt = 1.0e-6 * PHI_0
    sx_100um = S_phi_rt / (C_SQUID_1TURN * 2.0 * math.pi * (R_m ** 3) * B_op / ((100e-6) ** 2))
    sx_10um = S_phi_rt / (C_SQUID_1TURN * 2.0 * math.pi * (R_m ** 3) * B_op / ((10e-6) ** 2))

    # Optional gravitational-collapse extension single-sphere rate
    gamma_coll = delta_E_G_3d(M, R_m, d_m) / HBAR
    tau_coll = 1.0 / gamma_coll if gamma_coll > 0 else float("inf")
    fork_ratio = gamma_coll * t_pi if math.isfinite(t_pi) else float("inf")

    # Bang-bang coherent splitting kinematics over t_split = t_pi / 4
    if math.isfinite(t_pi) and t_pi > 0:
        t_split = 0.25 * t_pi
        a_split = 2.0 * d_m / (t_split ** 2)
        F_split = M * a_split
        grad_equiv_muB = F_split / MU_B
    else:
        t_split = float("inf")
        a_split = 0.0
        F_split = 0.0
        grad_equiv_muB = 0.0

    return {
        "name": name,
        "rho": rho,
        "R_um": R_m * 1e6,
        "M_kg": M,
        "M_amu": M_amu,
        "d_um": d_m * 1e6,
        "D_um": D_m * 1e6,
        "gap_um": gap * 1e6,
        "B_op_mT": B_op * 1e3,
        "G_B_stat_Tm": G_B_stat,
        "G_stray_Tm": G_stray,
        "delta_C": delta_C,
        "uv_corr_lp4": uv_corr_lp4,
        "uv_corr_double_quartic": uv_corr_dq,
        "omega_qgem_rad_s": omega_qgem,
        "t_pi_ms": t_pi * 1e3,
        "t_pi_par_ms": t_pi_par * 1e3,
        "drop_um": drop_m * 1e6,
        "cp_phase_ratio": cp_phase_ratio,
        "mag_to_grav_50mT": mag_to_grav_50mT,
        "B_res_1pct_nT": B_res_1pct_T * 1e9,
        "plate_dphi_E1": plate_dphi_E1,
        "plate_sens_rad_per_nm": plate_sens_rad_per_m * 1e-9,
        "plate_pos_tol_pm": plate_pos_tol_pm,
        "g_gas_1_s_inv": g_gas_1,
        "g_spin_stat_s_inv": g_spin_stat_1,
        "dphi2_spin_ff_1": dphi2_spin_ff_1,
        "coeff_spin_ff_1": coeff_spin_ff_1,
        "g_spin_ff_eff_1": g_spin_ff_eff_1,
        "g_markov_2_s_inv": g_markov_2,
        "vis_qgem": vis_qgem,
        "vis_1": vis_1,
        "sx_100um_nm_rtHz": sx_100um * 1e9,
        "sx_10um_nm_rtHz": sx_10um * 1e9,
        "gamma_coll_s_inv": gamma_coll,
        "tau_coll_us": tau_coll * 1e6,
        "fork_ratio": fork_ratio,
        "t_split_us": t_split * 1e6,
        "a_split_ms2": a_split,
        "F_split_N": F_split,
        "grad_equiv_muB_Tm": grad_equiv_muB,
    }


def audit_seven_empirical_bounds() -> dict:
    """
    Evaluate all seven primary-source empirical bounds for the optional colored,
    dissipative 3D local-density gravitational-collapse extension at
    (r_loc = 205 fm, Omega_c = 10^6 rad/s, T_n = 2.7255 K).
    """
    r_loc = R_LOC_M
    omega_c = OMEGA_C_RAD_S
    T_n = T_NOISE_K

    # 1. Gran Sasso HPGe X-rays (Donadi et al. 2021: E_gamma ~ 1 MeV, R_0 > 5.4e-11 m)
    r0_donadi = 5.4e-11
    omega_mev = 1.0e6 * E_CHARGE / HBAR
    donadi_markov_excess = (r0_donadi / r_loc) ** 3
    donadi_margin_lorentz = ((omega_mev / omega_c) ** 2) / donadi_markov_excess

    # 2. XENONnT keV X-ray bound (Aprile et al. 2022: E_gamma ~ 1 keV, R_0 > 4.5e-10 m)
    r0_xenonnt = 4.5e-10
    omega_kev = 1.0e3 * E_CHARGE / HBAR
    xenonnt_markov_excess = (r0_xenonnt / r_loc) ** 3
    xenonnt_margin_lorentz = ((omega_kev / omega_c) ** 2) / xenonnt_markov_excess

    # 3. Earth geothermal heat flow (Davies & Davies 2010: 7.87e-12 W/kg)
    p_earth_markov = HBAR * G_N / (4.0 * math.sqrt(math.pi) * (r_loc ** 3))
    earth_limit = 7.87e-12
    earth_markov_excess = p_earth_markov / earth_limit
    omega_debye_si = 8.4e13  # rad/s (Theta_D = 645 K)
    earth_margin_colored = 1.0 / (earth_markov_excess * ((omega_c / omega_debye_si) ** 2))

    # 4. Sapphire mechanical cat state (Bild et al. 2023: R_0 >= 6.2e-17 m)
    fadel_margin = r_loc / 6.2e-17

    # 5. LISA Pathfinder (Armano et al. 2018; Helou et al. 2017)
    m_lpf = 1.928
    m_nuc_aupt = 196.5 * U_AMU
    s_aa_lpf_3d = (1.0 / 3.0) * (G_N * HBAR / (math.sqrt(math.pi) * (r_loc ** 3))) * (m_nuc_aupt / m_lpf)
    s_aa_lpf_lim = (1.74e-15) ** 2
    lpf_margin = s_aa_lpf_lim / s_aa_lpf_3d

    # 6. Cryogenic cantilever (Vinante et al. 2020: S_FF <= 1e-35 N^2/Hz)
    m_cant = 2.4e-11
    m_nuc_ndfeb = 56.0 * U_AMU
    s_ff_cant_3d = (1.0 / 3.0) * (G_N * HBAR / (math.sqrt(math.pi) * (r_loc ** 3))) * m_nuc_ndfeb * m_cant
    vinante_margin = 1.0e-35 / s_ff_cant_3d

    # 7. Dissipative collapse linear-friction bound (T_n > 6e-12 K for R_0 < 1e-8 m)
    ddp_margin = T_n / 6.0e-12

    omega_c_max_earth_lorentz = omega_debye_si / math.sqrt(earth_markov_excess)
    omega_c_max_xenonnt_lorentz = omega_kev / math.sqrt(xenonnt_markov_excess)

    margins = {
        "Donadi2021_HPGe_Lorentzian_margin": donadi_margin_lorentz,
        "XENONnT_keV_Lorentzian_margin": xenonnt_margin_lorentz,
        "EarthHeat_Davies2010_colored_margin": earth_margin_colored,
        "Fadel2023_sapphire_cat_margin": fadel_margin,
        "LISAPathfinder_Armano2018_margin": lpf_margin,
        "Vinante2020_cantilever_margin": vinante_margin,
        "dDP_friction_margin": ddp_margin,
    }
    return {
        "parameters": {"r_loc_m": r_loc, "Omega_c_rad_s": omega_c, "T_n_K": T_n},
        "bounds": margins,
        "markovian_diagnostics": {
            "r0_donadi_m": r0_donadi,
            "omega_mev_rad_s": omega_mev,
            "donadi_markov_excess": donadi_markov_excess,
            "r0_xenonnt_m": r0_xenonnt,
            "omega_kev_rad_s": omega_kev,
            "xenonnt_markov_excess": xenonnt_markov_excess,
            "earth_markov_W_per_kg": p_earth_markov,
            "earth_markov_excess": earth_markov_excess,
            "s_aa_lpf_3d_m2_s4_Hz": s_aa_lpf_3d,
            "s_aa_lpf_lim_m2_s4_Hz": s_aa_lpf_lim,
            "omega_c_max_earth_lorentz_rad_s": omega_c_max_earth_lorentz,
            "omega_c_max_xenonnt_lorentz_rad_s": omega_c_max_xenonnt_lorentz,
        },
        "ALL_7_BOUNDS_PASSED": all(v > 10.0 for v in margins.values()),
    }


def audit_excluded_trap_benchmarks() -> dict:
    """
    Quantitative exclusion audit of sub-micron optical 28Si nanospheres
    (R = 81.1 nm, M = 5.204e-18 kg = 3.134e9 amu) and static sub-micron
    192Os/208Pb superconducting magnetic-levitation targets.
    """
    M_si81 = 5.204e-18
    M_si81_amu = M_si81 / U_AMU
    R_si81 = (3.0 * M_si81 / (4.0 * math.pi * RHO_SI28)) ** (1.0 / 3.0)
    N_si81 = M_si81 / M_SI28_ATOM

    dE_sphere_si81 = 1.2 * G_N * (M_si81 ** 2) / R_si81
    tau_sphere_si81_s = HBAR / dE_sphere_si81

    dE_nuc_si81 = N_si81 * 1.2 * G_N * (M_SI28_ATOM ** 2) / R_LOC_M
    tau_nuc_si81_s = HBAR / dE_nuc_si81

    delta_C_unitary = G_N * M_si81 / (R_si81 * (C ** 2))

    # 28Si microsphere required for tau_coll = 10.0 ms
    R_si_asym = radius_for_tau_dp(RHO_SI28, TAU_TARGET_S, f_geom=1.2)
    M_si_asym_kg = (4.0 / 3.0) * math.pi * (R_si_asym ** 3) * RHO_SI28
    M_si_asym_amu = M_si_asym_kg / U_AMU

    R_si_touch = radius_for_tau_dp(RHO_SI28, TAU_TARGET_S, f_geom=0.7)
    M_si_touch_kg = (4.0 / 3.0) * math.pi * (R_si_touch ** 3) * RHO_SI28
    M_si_touch_amu = M_si_touch_kg / U_AMU

    # Idealized gas-only collision rate at 1e-14 mbar for touching 28Si microsphere
    P_Pa_opt = P_OPTICAL_MBAR * 100.0
    g_gas_si14 = (4.0 * math.pi * (R_si_touch ** 2) * P_Pa_opt) / math.sqrt(2.0 * math.pi * M_HE4 * K_B * T_CRYO_K)
    g_env_si14 = g_gas_si14 + 1.0e-2 + 1.0e-6 + 100.0 * math.pi * (R_si_touch ** 2) + 1.0e-3
    snr_si14 = (1.0 / TAU_TARGET_S) / g_env_si14

    # Idealized gas-only static 192Os reference (omitting surface spins)
    R_os_stat = radius_for_tau_dp(RHO_OS192, TAU_TARGET_S, f_geom=0.7)
    M_os_stat_amu = ((4.0 / 3.0) * math.pi * (R_os_stat ** 3) * RHO_OS192) / U_AMU
    g_gas_os_stat = (4.0 * math.pi * (R_os_stat ** 2) * (P_XHV_MBAR * 100.0)) / math.sqrt(
        2.0 * math.pi * M_HE4 * K_B * T_CRYO_K
    )

    return {
        "Si28_81nm_M_kg": M_si81,
        "Si28_81nm_M_amu": M_si81_amu,
        "Si28_81nm_R_nm": R_si81 * 1e9,
        "Si28_81nm_N_Si_atoms": N_si81,
        "Si28_81nm_tau_uniform_sphere_s": tau_sphere_si81_s,
        "Si28_81nm_tau_incoherent_nuclear_s": tau_nuc_si81_s,
        "unitary_core_DeltaC_81nm": delta_C_unitary,
        "Si28_asymptotic_R_um": R_si_asym * 1e6,
        "Si28_asymptotic_M_kg": M_si_asym_kg,
        "Si28_asymptotic_M_amu": M_si_asym_amu,
        "Si28_touching_R_um": R_si_touch * 1e6,
        "Si28_touching_M_kg": M_si_touch_kg,
        "Si28_touching_M_amu": M_si_touch_amu,
        "Si28_optical_1e14_SNR": snr_si14,
        "excluded_static_Os192_R_nm": R_os_stat * 1e9,
        "excluded_static_Os192_M_amu": M_os_stat_amu,
        "excluded_static_Os192_gas_s_inv": g_gas_os_stat,
    }


def main() -> None:
    data_dir, root_dir = resolve_paths()

    # =========================================================================
    # PART A: MILLIKELVIN SOLID-STATE MEISSNER-TRAP NOISE BENCHMARKS
    # =========================================================================
    t_hr = np.geomspace(0.01, 100.0, 400)
    t_s = t_hr * 3600.0
    f0_ref = 100.0
    rng = np.random.default_rng(2026)
    df_hi = -0.5 * 0.15 * 0.008 * np.log(1.0 + t_s / 10.0)
    for jt in [0.4, 2.5, 14.0, 48.0]:
        df_hi[t_hr >= jt] -= rng.uniform(1.5e-4, 4.0e-4)
    df_mod = -0.5 * 0.03 * 0.004 * np.log(1.0 + t_s / 10.0)
    df_zfc = -1.0 * 1.0e-4 * 0.002 * np.log(1.0 + t_s / 10.0)
    idx24 = int(np.argmin(np.abs(t_hr - 24.0)))

    M_mm = 0.43e-6
    T_env = 0.015
    chi_F = 1.2e3
    Q_grid = np.geomspace(1e3, 1e7, 200)

    def teff_fn(f0: float, A_uPhi0: float) -> np.ndarray:
        S_phi = ((A_uPhi0 * 1e-6 * PHI_0) ** 2) / f0
        S_ff = (chi_F ** 2) * S_phi
        return T_env + (Q_grid / (4.0 * K_B * M_mm * 2.0 * math.pi * f0)) * S_ff

    Teff_27_80 = teff_fn(27.0, 80.0)
    Teff_100_80 = teff_fn(100.0, 80.0)
    Teff_100_300 = teff_fn(100.0, 300.0)
    Teff_100_zfc = teff_fn(100.0, 3.0)
    s_ff_coll = (1.0 / 3.0) * (G_N * HBAR / (math.sqrt(math.pi) * (R_LOC_M ** 3))) * (144.0 * U_AMU) * M_mm
    dT_coll_100 = (Q_grid / (4.0 * K_B * M_mm * 2.0 * math.pi * 100.0)) * s_ff_coll
    iq6 = int(np.argmin(np.abs(Q_grid - 1e6)))

    # =========================================================================
    # PART B: SELF-CONSISTENT ZERO-FIELD (B_ff = 0) FREE-FALL QGEM REGIMES
    # =========================================================================
    R_mm = (3.0 * M_mm / (4.0 * math.pi * RHO_PB208)) ** (1.0 / 3.0)
    xzpf_mm = math.sqrt(HBAR / (2.0 * M_mm * 2.0 * math.pi * 100.0))

    configs = [
        eval_qgem_config("0.43 mg magnet (100 Hz, d=10 x_zpf)", RHO_PB208, R_mm, 10.0 * xzpf_mm, 1.0e-3, 0.050),
        eval_qgem_config("0.43 mg magnet (d=10 nm, 1e-18 mbar)", RHO_PB208, R_mm, 10.0e-9, 1.0e-3, 0.050, P_mbar=1e-18),
        eval_qgem_config("Sub-micron 192Os (excluded, R=479 nm, B_op=4 mT)", RHO_OS192, 479e-9, 958e-9, 10.96e-6, 0.004),
        eval_qgem_config("Sub-micron 208Pb (excluded, R=631 nm, B_op=50 mT)", RHO_PB208, 631e-9, 1262e-9, 12.0e-6, 0.050),
        eval_qgem_config("Excluded plate case: 208Pb R=5 um, D=80 um", RHO_PB208, 5.0e-6, 10.0e-6, 80.0e-6, 0.050),
        eval_qgem_config("Optimal unshielded 208Pb: R=8 um, D=200 um", RHO_PB208, 8.0e-6, 16.0e-6, 200.0e-6, 0.050),
        eval_qgem_config("Larger unshielded 208Pb: R=10 um, D=240 um", RHO_PB208, 10.0e-6, 20.0e-6, 240.0e-6, 0.050),
    ]
    flag_histr = eval_qgem_config(
        "Optimal 208Pb stress test (G_stray=3e-6 T/m)", RHO_PB208, 8.0e-6, 16.0e-6, 200.0e-6, 0.050, G_stray=3.0e-6
    )
    flag_1e7 = eval_qgem_config(
        "Optimal 208Pb GP-B shield (G_stray=1e-7 T/m)", RHO_PB208, 8.0e-6, 16.0e-6, 200.0e-6, 0.050, G_stray=1.0e-7
    )

    # 2D parameter sweep for zero-field free-fall QGEM with exact ln(2) Hahn echo
    R_sw = np.geomspace(0.5e-6, 25.0e-6, 120)
    DR_sw = np.linspace(12.0, 36.0, 80)
    VIS_MAP = np.zeros((len(DR_sw), len(R_sw)))
    TPI_MAP = np.zeros_like(VIS_MAP)
    CP_MAP = np.zeros_like(VIS_MAP)
    for ir, r_val in enumerate(R_sw):
        for idr, dr_val in enumerate(DR_sw):
            c = eval_qgem_config("", RHO_PB208, float(r_val), 2.0 * float(r_val), float(dr_val * r_val), 0.050, G_stray=1.0e-6)
            VIS_MAP[idr, ir] = c["vis_qgem"]
            TPI_MAP[idr, ir] = c["t_pi_ms"]
            CP_MAP[idr, ir] = c["cp_phase_ratio"]

    legOs = configs[2]
    legPb = configs[3]
    caseA = configs[4]
    flagB = configs[5]
    var10 = configs[6]
    lei10 = configs[1]

    spin_pb_over_os = legOs["g_spin_stat_s_inv"] / legPb["g_spin_stat_s_inv"]
    squid_pb_over_os = legOs["sx_100um_nm_rtHz"] / legPb["sx_100um_nm_rtHz"]
    squid_pb8_over_os = legOs["sx_100um_nm_rtHz"] / flagB["sx_100um_nm_rtHz"]

    # Entanglement-witness shot-count metrics at optimal unshielded 8 um 208Pb regime
    v_opt = round(flagB["vis_qgem"], 3)
    w_exp = 2.0 * v_opt
    dw_sep = w_exp - 1.0
    n_shots_ideal = int(math.ceil(25.0 * 4.0 * (1.0 - v_opt ** 2) / (dw_sep ** 2)))
    n_shots_cons = int(math.ceil(25.0 * 4.0 / (dw_sep ** 2)))
    trl_gap_decades_pb8 = math.log10(flagB["M_amu"] / ARNDT_INTERF_RECORD_AMU)

    # =========================================================================
    # PART C: SEVEN-BOUND SAFETY AUDIT & PHYSICAL EXCLUSION OF CANDIDATE TRAPS
    # =========================================================================
    b7 = audit_seven_empirical_bounds()
    excl = audit_excluded_trap_benchmarks()

    # =========================================================================
    # WRITE COMPLETE JSON RECORD
    # =========================================================================
    res_json = {
        "paper": "Pavliuk_2026_Experimentum_Crucis_1",
        "version": "6.1.0",
        "concept_doi": "10.5281/zenodo.24339964",
        "treatise_concept_doi": "10.5281/zenodo.24747001",
        "solid_state_flux_noise": {
            "drift_24h_hi_mHz": round(float(abs(df_hi[idx24]) * f0_ref * 1e3), 1),
            "drift_24h_mod_mHz": round(float(abs(df_mod[idx24]) * f0_ref * 1e3), 1),
            "drift_24h_zfc_uHz": round(float(abs(df_zfc[idx24]) * f0_ref * 1e6), 1),
            "Teff_27Hz_80_mK": round(float(Teff_27_80[iq6] * 1e3), 1),
            "Teff_100Hz_300_mK": round(float(Teff_100_300[iq6] * 1e3), 1),
            "dT_optional_collapse_uK": round(float(dT_coll_100[iq6] * 1e6), 2),
            "spin_Pb_over_Os_factor": round(spin_pb_over_os, 0),
            "squid_Pb_over_Os_factor": round(squid_pb_over_os, 1),
            "squid_Pb8_over_Os_factor": round(squid_pb8_over_os, 0),
        },
        "configs": configs,
        "optimal_shield_sensitivity": [flag_1e7, flagB, flag_histr],
        "witness_readout_shots": {
            "V_qgem_baseline": v_opt,
            "W_expected": round(w_exp, 3),
            "delta_W_above_separable": round(dw_sep, 3),
            "N_tot_5sigma_ideal": n_shots_ideal,
            "N_tot_5sigma_conservative": n_shots_cons,
            "mass_gap_decades_Pb8_vs_Arndt": round(trl_gap_decades_pb8, 1),
        },
        "seven_empirical_bounds": b7,
        "excluded_trap_benchmarks": excl,
    }
    json_path = data_dir / "results_experimentum_crucis_1.json"
    json_path.write_text(json.dumps(res_json, indent=2) + "\n", encoding="utf-8")

    # =========================================================================
    # WRITE UNIFIED LATEX MACRO FILE (STRICTLY ALPHABETICAL MACRO NAMES)
    # =========================================================================
    b7m = b7["bounds"]
    diag = b7["markovian_diagnostics"]
    macro_pairs = [
        # Part A: Solid-state cryogenic Meissner-trap noise
        ("ecDriftHi", f"{abs(df_hi[idx24] * f0_ref * 1e3):.1f}"),
        ("ecDriftMod", f"{abs(df_mod[idx24] * f0_ref * 1e3):.1f}"),
        ("ecDriftZfc", f"{abs(df_zfc[idx24] * f0_ref * 1e6):.1f}"),
        ("ecTeffHi", f"{Teff_100_300[iq6] * 1e3:.1f}"),
        ("ecTeffLowF", f"{Teff_27_80[iq6] * 1e3:.1f}"),
        ("ecDtCollUk", f"{dT_coll_100[iq6] * 1e6:.2f}"),
        ("ecLeiXzpf", sci_tex(xzpf_mm, 2)),
        ("ecLeiTenXzpfUm", sci_tex(10.0 * xzpf_mm * 1e6, 2)),
        ("ecSpinOsStat", sci_tex(legOs["g_spin_stat_s_inv"], 2)),
        ("ecSpinPbStat", sci_tex(legPb["g_spin_stat_s_inv"], 2)),
        ("ecSpinRatio", f"{int(round(spin_pb_over_os)):,}"),
        ("ecSquidRatioPb", f"{squid_pb_over_os:.1f}"),
        ("ecSquidRatioPbEight", f"{int(round(squid_pb8_over_os)):,}"),
        ("ecLegOsGstat", f"{legOs['G_B_stat_Tm']:.1f}"),
        ("ecLegPbGstat", f"{legPb['G_B_stat_Tm']:.2f}"),
        ("ecLegOsTpi", f"{legOs['t_pi_ms'] * 1e-3:.1f}"),
        ("ecLegPbTpi", f"{legPb['t_pi_ms'] * 1e-3:.1f}"),
        ("ecLegOsSxHun", f"{legOs['sx_100um_nm_rtHz']:.2f}"),
        ("ecLegPbSxHun", f"{legPb['sx_100um_nm_rtHz']:.2f}"),
        # Part B: Zero-field free-fall QGEM regimes
        ("ecLeiTpi", f"{lei10['t_pi_ms']:.3f}"),
        ("ecLeiVis", f"{lei10['vis_qgem'] * 100:.1f}"),
        ("ecLeiCpPhase", sci_tex(lei10["cp_phase_ratio"], 2)),
        ("ecCaseATpi", f"{caseA['t_pi_ms']:.3f}"),
        ("ecCaseATpiPar", f"{caseA['t_pi_par_ms']:.3f}"),
        ("ecCaseADrop", f"{caseA['drop_um']:.2f}"),
        ("ecCaseAVis", f"{caseA['vis_qgem'] * 100:.1f}"),
        ("ecCaseACpPhase", f"{caseA['cp_phase_ratio']:.1f}"),
        ("ecCaseAMagRatio", sci_tex(caseA["mag_to_grav_50mT"], 1)),
        ("ecCaseABres", f"{caseA['B_res_1pct_nT']:.2f}"),
        ("ecCaseAPlateDphi", sci_tex(caseA["plate_dphi_E1"], 1)),
        ("ecCaseAPlateSens", f"{caseA['plate_sens_rad_per_nm']:.0f}"),
        ("ecCaseAPlateTolPm", f"{caseA['plate_pos_tol_pm']:.1f}"),
        ("ecCaseASpinEff", f"{caseA['g_spin_ff_eff_1']:.0f}"),
        ("ecCaseASxHun", f"{caseA['sx_100um_nm_rtHz']:.4f}"),
        ("ecFlagMkg", sci_tex(flagB["M_kg"], 2)),
        ("ecFlagMamu", sci_tex(flagB["M_amu"], 2)),
        ("ecFlagDeltaC", sci_tex(flagB["delta_C"], 2)),
        ("ecFlagUvCorr", sci_tex(flagB["uv_corr_lp4"], 2)),
        ("ecFlagUvCorrDq", sci_tex(flagB["uv_corr_double_quartic"], 2)),
        ("ecFlagTpi", f"{flagB['t_pi_ms']:.3f}"),
        ("ecFlagDrop", f"{flagB['drop_um']:.3f}"),
        ("ecFlagVis", f"{flagB['vis_qgem'] * 100:.1f}"),
        ("ecFlagVisOne", f"{flagB['vis_1'] * 100:.1f}"),
        ("ecFlagVisHiStray", f"{flag_histr['vis_qgem'] * 100:.1f}"),
        ("ecFlagVisGPB", f"{flag_1e7['vis_qgem'] * 100:.1f}"),
        ("ecFlagCpPhase", f"{flagB['cp_phase_ratio']:.2f}"),
        ("ecFlagMagRatio", sci_tex(flagB["mag_to_grav_50mT"], 2)),
        ("ecFlagBres", f"{flagB['B_res_1pct_nT']:.2f}"),
        ("ecFlagSpinEff", f"{flagB['g_spin_ff_eff_1']:.0f}"),
        ("ecFlagSpinEffGPB", f"{flag_1e7['g_spin_ff_eff_1']:.1f}"),
        ("ecFlagGasOne", f"{flagB['g_gas_1_s_inv']:.1f}"),
        ("ecFlagSxHun", f"{flagB['sx_100um_nm_rtHz']:.4f}"),
        ("ecFlagSxTen", f"{flagB['sx_10um_nm_rtHz']:.6f}"),
        ("ecFlagGammaColl", sci_tex(flagB["gamma_coll_s_inv"], 2)),
        ("ecFlagTauCollUs", f"{flagB['tau_coll_us']:.3f}"),
        ("ecFlagFork", f"{int(round(flagB['fork_ratio'])):,}"),
        ("ecFlagTsplitUs", f"{flagB['t_split_us']:.1f}"),
        ("ecFlagAsplit", sci_tex(flagB["a_split_ms2"], 1)),
        ("ecFlagFsplit", sci_tex(flagB["F_split_N"], 1)),
        ("ecFlagGradMuB", sci_tex(flagB["grad_equiv_muB_Tm"], 1)),
        ("ecFlagWExp", f"{w_exp:.3f}"),
        ("ecFlagDeltaW", f"{dw_sep:.3f}"),
        ("ecFlagNShotsIdeal", f"{n_shots_ideal}"),
        ("ecFlagNShotsCons", f"{n_shots_cons}"),
        ("ecVarTenTpi", f"{var10['t_pi_ms']:.3f}"),
        ("ecVarTenDrop", f"{var10['drop_um']:.3f}"),
        ("ecVarTenVis", f"{var10['vis_qgem'] * 100:.1f}"),
        ("ecVarTenCpPhase", f"{var10['cp_phase_ratio']:.2f}"),
        ("ecVarTenBres", f"{var10['B_res_1pct_nT']:.2f}"),
        ("ecVarTenSxHun", f"{var10['sx_100um_nm_rtHz']:.4f}"),
        # Part C: Seven-bound empirical safety audit & excluded trap benchmarks
        ("ecRLocFm", f"{R_LOC_M * 1e15:.0f}"),
        ("ecOmegaC", "10^{6}"),
        ("ecTN", f"{T_NOISE_K:.4f}"),
        ("ecMarginDonadi", sci_tex(b7m["Donadi2021_HPGe_Lorentzian_margin"], 2)),
        ("ecMarginXenon", sci_tex(b7m["XENONnT_keV_Lorentzian_margin"], 2)),
        ("ecMarginEarth", sci_tex(b7m["EarthHeat_Davies2010_colored_margin"], 2)),
        ("ecMarginFriction", sci_tex(b7m["dDP_friction_margin"], 2)),
        ("ecMarginVinante", sci_tex(b7m["Vinante2020_cantilever_margin"], 2)),
        ("ecMarginFadel", sci_tex(b7m["Fadel2023_sapphire_cat_margin"], 2)),
        ("ecMarginLISA", f"{b7m['LISAPathfinder_Armano2018_margin']:.1f}"),
        ("ecXenonRZeroNm", f"{diag['r0_xenonnt_m'] * 1e9:.2f}"),
        ("ecXenonOmegaKeV", sci_tex(diag["omega_kev_rad_s"], 2)),
        ("ecXenonMarkovEx", sci_tex(diag["xenonnt_markov_excess"], 2)),
        ("ecDonadiMarkovEx", sci_tex(diag["donadi_markov_excess"], 2)),
        ("ecEarthMarkovWkg", sci_tex(diag["earth_markov_W_per_kg"], 2)),
        ("ecEarthMarkovEx", sci_tex(diag["earth_markov_excess"], 2)),
        ("ecOmegaCMaxEarth", sci_tex(diag["omega_c_max_earth_lorentz_rad_s"], 2)),
        ("ecOmegaCMaxXenon", sci_tex(diag["omega_c_max_xenonnt_lorentz_rad_s"], 2)),
        ("ecLegRnm", f"{excl['Si28_81nm_R_nm']:.1f}"),
        ("ecLegMamu", sci_tex(excl["Si28_81nm_M_amu"], 3)),
        ("ecLegNSi", sci_tex(excl["Si28_81nm_N_Si_atoms"], 2)),
        ("ecLegTauSphere", f"{excl['Si28_81nm_tau_uniform_sphere_s']:.0f}"),
        ("ecLegTauNuc", sci_tex(excl["Si28_81nm_tau_incoherent_nuclear_s"], 2)),
        ("ecLegDeltaC", sci_tex(excl["unitary_core_DeltaC_81nm"], 2)),
        ("ecSiAsymRUm", f"{excl['Si28_asymptotic_R_um']:.3f}"),
        ("ecSiAsymMamu", sci_tex(excl["Si28_asymptotic_M_amu"], 2)),
        ("ecSiTouchRUm", f"{excl['Si28_touching_R_um']:.3f}"),
        ("ecSiTouchMamu", sci_tex(excl["Si28_touching_M_amu"], 2)),
        ("ecSiSNRLegacy", f"{excl['Si28_optical_1e14_SNR']:.2f}"),
        ("ecRetOsR", f"{excl['excluded_static_Os192_R_nm']:.1f}"),
        ("ecRetOsMamu", sci_tex(excl["excluded_static_Os192_M_amu"], 2)),
        ("ecRetOsGas", f"{excl['excluded_static_Os192_gas_s_inv']:.2f}"),
        ("ecTrlArndtAmu", sci_tex(ARNDT_INTERF_RECORD_AMU, 1)),
        ("ecTrlGapPbEight", f"{trl_gap_decades_pb8:.1f}"),
    ]

    tex_lines = ["% Auto-generated by code/verify_experimentum_crucis_1.py -- DO NOT EDIT BY HAND"]
    for m_name, m_val in macro_pairs:
        assert m_name.isalpha(), f"Macro name must be strictly alphabetical: {m_name}"
        tex_lines.append(f"\\newcommand{{\\{m_name}}}{{{m_val}}}")
    tex_path = root_dir / "numbers_experimentum_crucis_1.tex"
    tex_path.write_text("\n".join(tex_lines) + "\n", encoding="utf-8")

    # =========================================================================
    # FIGURE 1: 4-Panel Millikelvin Solid-State Meissner-Trap Noise Budget
    # =========================================================================
    B_surf = np.geomspace(5e-4, 0.15, 300)

    def spin_static_curve(R_m: float, G_B: float, T_int_K: float) -> np.ndarray:
        N_s = 4.0 * math.pi * (R_m ** 2) * 1.0e17
        x = (MU_B * B_surf) / (K_B * T_int_K)
        sech2 = 1.0 / (np.cosh(np.minimum(x, 300.0)) ** 2)
        A_mu2 = (N_s * (MU_B ** 2) / 23.0) * sech2
        return (G_B ** 2) * (A_mu2 / 100.0) * ((2.0 * R_m) ** 2) / (2.0 * (HBAR ** 2))

    a_loop = np.geomspace(1e-6, 1e-3, 250)
    sx_os = (1e-6 * PHI_0) / (C_SQUID_1TURN * 2.0 * math.pi * (479e-9) ** 3 * 0.004 / a_loop ** 2)
    sx_pb = (1e-6 * PHI_0) / (C_SQUID_1TURN * 2.0 * math.pi * (631e-9) ** 3 * 0.050 / a_loop ** 2)
    sx_pb8 = (1e-6 * PHI_0) / (C_SQUID_1TURN * 2.0 * math.pi * (8.0e-6) ** 3 * 0.050 / a_loop ** 2)

    fig1, axes = plt.subplots(2, 2, figsize=(14.0, 9.4), dpi=200)
    fig1.patch.set_facecolor("#FFFFFF")

    ax = axes[0, 0]
    ax.plot(t_hr, df_hi * f0_ref * 1e3, color="#D62728", lw=2.0, label="Trapped vortices + jumps ($\\kappa=1/2, \\eta_v=0.15, S=0.008$)")
    ax.plot(t_hr, df_mod * f0_ref * 1e3, color="#E76F51", ls="--", lw=1.9, label="Moderate flux creep ($\\kappa=1/2, \\eta_v=0.03, S=0.004$)")
    ax.plot(t_hr, df_zfc * f0_ref * 1e3, color="#0077B6", lw=2.3, label="ZFC Type-I Meissner sphere ($\\kappa=1, \\eta_v=10^{-4}$)")
    ax.set_xscale("log")
    ax.set_xlabel("Time after cooldown $t$ [hours]", fontsize=10.5)
    ax.set_ylabel("Trap frequency shift $\\delta f_0(t)$ [mHz] ($f_0=100$ Hz)", fontsize=10.0)
    ax.set_title("(a) Anderson-Kim Flux Creep & Trap Frequency Drift", fontsize=11, fontweight="bold")
    ax.grid(True, which="both", ls=":", alpha=0.45)
    ax.legend(fontsize=8.0, loc="lower left")

    ax = axes[0, 1]
    ax.axhline(T_env * 1e3, color="#222222", ls="--", lw=1.5, label="Cryostat bath $T_{\\mathrm{env}} = 15$ mK")
    ax.loglog(Q_grid, Teff_100_300 * 1e3, color="#D62728", lw=2.1, label="Heavy flux noise ($300\\,\\mu\\Phi_0/\\sqrt{\\mathrm{Hz}}$, 100 Hz)")
    ax.loglog(Q_grid, Teff_27_80 * 1e3, color="#E76F51", ls="-.", lw=2.0, label="Moderate flux ($80\\,\\mu\\Phi_0/\\sqrt{\\mathrm{Hz}}$, 27 Hz)")
    ax.loglog(Q_grid, Teff_100_80 * 1e3, color="#F4A261", lw=2.0, label="Moderate flux ($80\\,\\mu\\Phi_0/\\sqrt{\\mathrm{Hz}}$, 100 Hz)")
    ax.loglog(Q_grid, Teff_100_zfc * 1e3, color="#0077B6", lw=2.3, label="Clean ZFC ($3\\,\\mu\\Phi_0/\\sqrt{\\mathrm{Hz}}$, 100 Hz)")
    ax.loglog(Q_grid, dT_coll_100 * 1e3, color="#2A9D8F", ls=":", lw=2.2, label="Optional collapse $\\Delta T$ (Unitary core $= 0$)")
    ax.set_xlim(1e3, 1e7)
    ax.set_ylim(1e-5, 5e3)
    ax.set_xlabel("Mechanical quality factor $Q$", fontsize=10.5)
    ax.set_ylabel("Effective motion temp $T_{\\mathrm{eff}}$ [mK]", fontsize=10.5)
    ax.set_title("(b) Super-Thermal Motion from $1/f$ Flux Noise (0.43 mg)", fontsize=11, fontweight="bold")
    ax.grid(True, which="both", ls=":", alpha=0.45)
    ax.legend(fontsize=7.6, loc="lower right")

    ax = axes[1, 0]
    ax.loglog(
        B_surf * 1e3,
        spin_static_curve(479e-9, legOs["G_B_stat_Tm"], 0.010),
        color="#D62728",
        lw=2.1,
        label=f"Static $^{{192}}$Os ($G_B={legOs['G_B_stat_Tm']:.1f}$ T/m, $B_{{op}}=4$ mT)",
    )
    ax.loglog(
        B_surf * 1e3,
        spin_static_curve(631e-9, legPb["G_B_stat_Tm"], 0.010),
        color="#0077B6",
        lw=2.3,
        label=f"Static $^{{208}}$Pb ($G_B={legPb['G_B_stat_Tm']:.2f}$ T/m, {int(round(spin_pb_over_os)):,}x lower)",
    )
    ax.axhline(
        flagB["g_spin_ff_eff_1"],
        color="#F4A261",
        ls="-.",
        lw=2.2,
        label=f"Free-fall $B_{{ff}}=0$ echo ($R=8\\,\\mu$m, $G=10^{{-6}}$ T/m: {flagB['g_spin_ff_eff_1']:.0f} s$^{{-1}}$)",
    )
    ax.axhline(
        flag_1e7["g_spin_ff_eff_1"],
        color="#2A9D8F",
        lw=2.5,
        label=f"Free-fall $B_{{ff}}=0$ echo (GP-B shield $G=10^{{-7}}$ T/m: {flag_1e7['g_spin_ff_eff_1']:.1f} s$^{{-1}}$)",
    )
    ax.axvline((2.0 / 3.0) * 7.0, color="#D62728", ls=":", lw=1.5, label="$\\frac{2}{3}B_c(^{192}\\mathrm{Os})=4.67$ mT")
    ax.axvline((2.0 / 3.0) * 80.3, color="#0077B6", ls=":", lw=1.5, label="$\\frac{2}{3}B_c(^{208}\\mathrm{Pb})=53.5$ mT")
    ax.set_xlim(0.5, 150.0)
    ax.set_ylim(1e-1, 1e17)
    ax.set_xlabel("Static trap field $B_{\\mathrm{op}}$ [mT] (pure Meissner $B_{\\mathrm{op}} < \\frac{2}{3}B_c$)", fontsize=10.3)
    ax.set_ylabel("Effective surface-spin rate $\\Gamma_{\\mathrm{spin}}$ [$\\mathrm{s}^{-1}$]", fontsize=10.5)
    ax.set_title("(c) Surface Unpaired Spins: Static Trap vs. Zero-Field Hahn Echo ($\\ln 2$)", fontsize=10.1, fontweight="bold")
    ax.grid(True, which="both", ls=":", alpha=0.45)
    ax.legend(fontsize=7.2, loc="lower left")

    ax = axes[1, 1]
    ax.loglog(a_loop * 1e6, sx_os * 1e9, color="#D62728", lw=2.0, label="$^{192}$Os ($R=479$ nm, $B=4$ mT)")
    ax.loglog(a_loop * 1e6, sx_pb * 1e9, color="#0077B6", lw=2.2, label=f"$^{{208}}$Pb ($R=631$ nm, $B=50$ mT) -- {squid_pb_over_os:.1f}x better")
    ax.loglog(
        a_loop * 1e6,
        sx_pb8 * 1e9,
        color="#2A9D8F",
        lw=2.6,
        label=f"Unshielded $^{{208}}$Pb ($R=8\\,\\mu$m, $B=50$ mT) -- {int(round(squid_pb8_over_os)):,}x better",
    )
    ax.axhline(1000.0, color="#222222", ls="--", lw=1.4, label="1 $\\mu$m scale")
    ax.axvspan(1.0, 10.0, color="#E8F4FA", alpha=0.75, label="On-chip nano-SQUID ($a \\leq 10\\,\\mu$m)")
    ax.set_xlim(1.0, 1000.0)
    ax.set_ylim(1e-6, 1e4)
    ax.set_xlabel("Single-turn SQUID pickup loop radius $a_{\\mathrm{loop}}$ [$\\mu$m]", fontsize=10.5)
    ax.set_ylabel("Position sensitivity $S_{xx}^{1/2}$ [nm / $\\sqrt{\\mathrm{Hz}}$]", fontsize=10.5)
    ax.set_title("(d) Single-Turn SQUID Readout Scaling ($S_{xx}^{1/2} \\propto a_{\\mathrm{loop}}^2 / R^3 B$)", fontsize=10.3, fontweight="bold")
    ax.grid(True, which="both", ls=":", alpha=0.45)
    ax.legend(fontsize=7.5, loc="upper left")

    plt.tight_layout()
    fig1_path = root_dir / "fig_meissner_flux_dynamics.png"
    fig1.savefig(str(fig1_path), dpi=200)
    plt.close(fig1)

    # =========================================================================
    # FIGURE 2: Zero-Field Free-Fall QGEM Parameter Map & Concurrence Fork
    # =========================================================================
    fig2, axes = plt.subplots(1, 2, figsize=(13.8, 5.6), dpi=200)
    fig2.patch.set_facecolor("#FFFFFF")

    ax = axes[0]
    im = ax.pcolormesh(R_sw * 1e6, DR_sw, VIS_MAP * 100.0, shading="auto", cmap="viridis", vmin=0, vmax=100)
    fig2.colorbar(im, ax=ax, label="QGEM Visibility ($B_{\\mathrm{ff}}=0$, $\\ln 2$ echo, $2\\pi R^2$ gas) [%]")
    cs_cp = ax.contour(R_sw * 1e6, DR_sw, np.log10(CP_MAP), levels=[0.0], colors=["#FFDD00"], linewidths=2.3, linestyles=["--"])
    ax.clabel(cs_cp, fmt={0.0: "$\\Delta\\phi_{\\mathrm{CP}} = \\Delta\\phi_{\\mathrm{grav}}$"}, fontsize=8.3, colors="#FFDD00")
    cs_t = ax.contour(R_sw * 1e6, DR_sw, np.log10(TPI_MAP), levels=[-1.0, 0.0, 1.0], colors=["#FFFFFF"], linewidths=1.2, linestyles=[":"])
    ax.clabel(cs_t, fmt={-1.0: "0.1 ms", 0.0: "1 ms", 1.0: "10 ms"}, fontsize=7.8, colors="#FFFFFF")
    ax.plot(
        8.0,
        25.0,
        "*",
        color="#FFCA3A",
        ms=15,
        mec="#111111",
        label=f"Optimal unshielded ($R=8\\,\\mu$m, $D=200\\,\\mu$m, no plate, $V={flagB['vis_qgem']*100:.1f}\\%$, $\\Delta\\phi_{{\\mathrm{{CP}}}}/\\Delta\\phi_g={flagB['cp_phase_ratio']:.2f}$)",
    )
    ax.plot(
        10.0,
        24.0,
        "D",
        color="#48CAE4",
        ms=8,
        mec="#111111",
        label=f"Larger unshielded ($R=10\\,\\mu$m, $D=240\\,\\mu$m, no plate, $V={var10['vis_qgem']*100:.1f}\\%$, $\\Delta\\phi_{{\\mathrm{{CP}}}}/\\Delta\\phi_g={var10['cp_phase_ratio']:.2f}$)",
    )
    ax.plot(5.0, 16.0, "x", color="#FF595E", ms=10, mew=2.5, label="Excluded plate case ($R=5\\,\\mu$m, $D=80\\,\\mu$m: sphere-plate phase)")
    ax.plot(
        0.631,
        19.0,
        "o",
        color="#FFFFFF",
        ms=7,
        mec="#111111",
        label=f"Excluded sub-micron $^{{208}}$Pb ($R=631$ nm, collinear $t_\\pi={legPb['t_pi_ms']*1e-3:.1f}$ s)",
    )
    ax.set_xscale("log")
    ax.set_xlim(0.5, 25.0)
    ax.set_ylim(12.0, 36.0)
    ax.set_xlabel("Type-I $^{208}$Pb microsphere radius $R$ [$\\mu$m] ($d=2R$)", fontsize=10.5)
    ax.set_ylabel("Center-to-center spacing ratio $D / R$", fontsize=10.5)
    ax.set_title("(a) Zero-Field ($B_{\\mathrm{ff}}=0$, $G_{\\mathrm{stray}}=10^{-6}$ T/m) Free-Fall QGEM Map", fontsize=10.0, fontweight="bold")
    ax.legend(fontsize=6.7, loc="lower left")

    ax = axes[1]
    t_ms = np.linspace(0.0, 0.30, 400)
    t_sec = t_ms * 1e-3
    phi_t = flagB["omega_qgem_rad_s"] * t_sec
    W_std = np.abs(np.sin(0.5 * phi_t)) * np.exp(-flagB["g_markov_2_s_inv"] * t_sec - flagB["coeff_spin_ff_1"] * (t_sec ** 2))
    W_gpb = np.abs(np.sin(0.5 * phi_t)) * np.exp(-flag_1e7["g_markov_2_s_inv"] * t_sec - flag_1e7["coeff_spin_ff_1"] * (t_sec ** 2))
    W_hi = np.abs(np.sin(0.5 * phi_t)) * np.exp(-flag_histr["g_markov_2_s_inv"] * t_sec - flag_histr["coeff_spin_ff_1"] * (t_sec ** 2))
    W_coll = np.abs(np.sin(0.5 * phi_t)) * np.exp(-t_sec * (2.0 * flagB["gamma_coll_s_inv"]))
    W_semi = np.zeros_like(t_ms)
    ax.plot(
        t_ms,
        W_gpb,
        color="#2A9D8F",
        ls="-.",
        lw=2.0,
        label=f"Core $\\mathbf{{\\Psi}}[\\Sigma]$ (GP-B shield $G=10^{{-7}}$ T/m, $V={flag_1e7['vis_qgem']*100:.1f}\\%$)",
    )
    ax.plot(
        t_ms,
        W_std,
        color="#0077B6",
        lw=2.8,
        label=f"Core $\\mathbf{{\\Psi}}[\\Sigma]$ (baseline $G=10^{{-6}}$ T/m, $B_{{ff}}=0$, $V={flagB['vis_qgem']*100:.1f}\\%$)",
    )
    ax.plot(
        t_ms,
        W_hi,
        color="#F4A261",
        ls="--",
        lw=1.9,
        label=f"Core $\\mathbf{{\\Psi}}[\\Sigma]$ (stress $G=3\\times 10^{{-6}}$ T/m, $V={flag_histr['vis_qgem']*100:.1f}\\%$)",
    )
    ax.plot(
        t_ms,
        W_coll,
        color="#D62728",
        ls="--",
        lw=2.2,
        label=f"Optional collapse extension ($\\tau={flagB['tau_coll_us']:.3f}\\,\\mu$s $\\Rightarrow 0$)",
    )
    ax.plot(t_ms, W_semi, color="#555555", ls=":", lw=2.0, label="Semiclassical / Classical Gravity ($\\Delta\\phi \\equiv 0$)")
    ax.axvline(
        flagB["t_pi_ms"],
        color="#333333",
        ls=":",
        lw=1.4,
        label=f"Maximal entanglement $t_\\pi = {flagB['t_pi_ms']:.3f}$ ms (drop $= {flagB['drop_um']:.3f}\\,\\mu$m)",
    )
    ax.set_xlim(0.0, 0.30)
    ax.set_ylim(-0.04, 1.08)
    ax.set_xlabel("Free-fall interferometry drift time $t$ [ms]", fontsize=10.5)
    ax.set_ylabel("Gravitational entanglement concurrence $\\mathcal{C}(t)$", fontsize=10.5)
    ax.set_title(f"(b) Unshielded $R=8\\,\\mu$m $^{{208}}$Pb Zero-Field QGEM ({int(round(flagB['fork_ratio'])):,}x Contrast)", fontsize=10.3, fontweight="bold")
    ax.grid(True, ls=":", alpha=0.45)
    ax.legend(fontsize=7.2, loc="upper right")

    plt.tight_layout()
    fig2_path = root_dir / "fig_meissner_qgem_sweetspot.png"
    fig2.savefig(str(fig2_path), dpi=200)
    plt.close(fig2)

    print("=== EXPERIMENTUM CRUCIS 1 (v6.1.0) VERIFICATION COMPLETE ===")
    print(f"7-bound empirical safety audit: ALL_7_PASSED={b7['ALL_7_BOUNDS_PASSED']} (min LISA={b7m['LISAPathfinder_Armano2018_margin']:.1f}x, XENONnT={b7m['XENONnT_keV_Lorentzian_margin']:.2e}x)")
    print(f"Excluded 81.1 nm 28Si optical benchmark: M={excl['Si28_81nm_M_amu']:.3e} amu, tau_sphere={excl['Si28_81nm_tau_uniform_sphere_s']:.0f} s, tau_nuc={excl['Si28_81nm_tau_incoherent_nuclear_s']:.2e} s")
    print(f"Optimal unshielded 8 um 208Pb: t_pi={flagB['t_pi_ms']:.3f} ms, drop={flagB['drop_um']:.3f} um, V={flagB['vis_qgem']*100:.1f}% (GP-B: {flag_1e7['vis_qgem']*100:.1f}%), dPhiCP/dPhiG={flagB['cp_phase_ratio']:.2f}, B_res<={flagB['B_res_1pct_nT']:.2f} nT, contrast={int(round(flagB['fork_ratio'])):,}x")
    print(f"Wrote {len(macro_pairs)} macros to {tex_path.name}, data to {json_path.name}, and 2 figures.")


if __name__ == "__main__":
    main()
