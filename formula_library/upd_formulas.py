#!/usr/bin/env python3
"""
Unified Phase Dynamics of Feynman Path Contours (Second Edition) — Formula Library
==================================================================================

Self-contained NumPy/SciPy reference implementation of the core fundamental constants
and analytical equations across Parts I-V (Chapters 1-10 and Appendix A) of the Second
Edition monograph by H. Pavliuk.

Author: H. Pavliuk (Hryhorii Pavliuk), ORCID 0009-0000-0899-3463
License: CC-BY-4.0
"""

from __future__ import annotations

import math
from typing import Tuple

from scipy.integrate import quad

# ==============================================================================
# 1. Fundamental SI Physical Constants & Core Monograph Scales
# ==============================================================================
C_LIGHT: float = 299792458.0                  # Speed of light in vacuum [m/s]
HBAR: float = 1.054571817e-34                 # Reduced Planck constant [J*s]
G_NEWTON: float = 6.67430e-11                 # Newtonian gravitational constant [m^3 kg^-1 s^-2]
K_B: float = 1.380649e-23                     # Boltzmann constant [J/K]
E_CHARGE: float = 1.602176634e-19             # Elementary charge [C]
GEV_J: float = 1.602176634e-10                # 1 GeV in Joules [J]
MEV_J: float = 1.602176634e-13                # 1 MeV in Joules [J]
HBAR_C_MEV_FM: float = 197.3269804            # hbar * c [MeV * fm]
MPC_M: float = 3.0856775814913673e22          # 1 Megaparsec in meters [m]
AU_M: float = 1.495978707e11                  # 1 Astronomical Unit in meters [m]

# Planck scales (CODATA-anchored)
L_PLANCK: float = math.sqrt(HBAR * G_NEWTON / (C_LIGHT ** 3))
M_PLANCK_KG: float = math.sqrt(HBAR * C_LIGHT / G_NEWTON)
M_PLANCK_GEV: float = M_PLANCK_KG * (C_LIGHT ** 2) / GEV_J
M_PLANCK_RED_GEV: float = M_PLANCK_GEV / math.sqrt(8.0 * math.pi)
T_PLANCK_K: float = M_PLANCK_KG * (C_LIGHT ** 2) / K_B

# Unified Phase Dynamics UV Regulator Hierarchy (Chapters 1, 2, 8, 9, Appendix A)
# Minimal SM field balance: A_1 = N_s(1-6*xi) + N_Weyl - 4*N_v = 4 + 45 - 48 = +1
A1_MINIMAL_SM: float = 1.0
I1_LW2_MOMENT: float = math.pi / 4.0          # int_0^infty dx / (1 + x^2)^2
N_G_EXACT: float = 12.0 * math.pi / I1_LW2_MOMENT  # = 48.0
S_MIN: float = (L_PLANCK ** 2) / N_G_EXACT    # Single dimensional [INPUT], ~5.4423e-72 m^2
L0_LENGTH: float = math.sqrt(S_MIN)           # ~2.3329e-36 m
M_UV_GEV: float = (HBAR * C_LIGHT / L0_LENGTH) / GEV_J  # ~8.4586e19 GeV
R0_FLOOR: float = 2.0 * L_PLANCK              # Vacuum-depletion / de Sitter core radius, ~3.2325e-35 m
MU_FLOOR_GEV: float = (HBAR * C_LIGHT / R0_FLOOR) / GEV_J  # ~6.1045e18 GeV
SHIELD_MARGIN: float = M_UV_GEV / MU_FLOOR_GEV  # Exact 8*sqrt(3) ~ 13.8564

# Cosmological & Acceleration Anchors (Chapters 5, 6, 7)
H0_CANON_KMS_MPC: float = 67.627              # [MODEL] canonical background H0 [km s^-1 Mpc^-1]
H0_CANON_SI: float = H0_CANON_KMS_MPC * 1000.0 / MPC_M
PLANCK18_H0_KMS_MPC: float = 67.36            # [INPUT] Planck 2018 H0 [km s^-1 Mpc^-1]
A0_CANON: float = C_LIGHT * H0_CANON_SI / (2.0 * math.pi)  # ~1.0457e-10 m/s^2


# ==============================================================================
# 2. Part I (Chapters 1-2 & Appendix A): Functional, UV Regulator & Emergent Gravity
# ==============================================================================
def schwinger_regulator(k_sq_m2: float, s_min: float = S_MIN) -> float:
    """[AXIOM] Entire-order quartic Euclidean UV form factor E(k^2) = exp(-s_min^2 * k^4)."""
    return math.exp(-(s_min ** 2) * (k_sq_m2 ** 2))


def gaussian_quartic_moment(n: int) -> float:
    """[DERIVED] Exact Euclidean regulator moment I_n = int_0^infty u^n exp(-u^2) du = (1/2) Gamma((n+1)/2)."""
    if n < 0:
        raise ValueError("Moment order n must be non-negative.")
    return 0.5 * math.gamma(0.5 * (n + 1))


def fakeon_propagator_factor(k_over_muv: float) -> float:
    """[MODEL] Dimensionless Lee-Wick / fakeon denominator modifier 1 / (1 + (k / M_UV)^4)."""
    return 1.0 / (1.0 + (k_over_muv ** 4))


def induced_newton_G(s_min: float = S_MIN, n_g: float = N_G_EXACT, a_1: float = A1_MINIMAL_SM) -> float:
    """[DERIVED] One-loop induced Newton constant G = N_G * c^3 * s_min / (hbar * A_1)."""
    return (n_g * (C_LIGHT ** 3) * s_min) / (HBAR * a_1)


def shielding_margin() -> float:
    """[DERIVED] Exact fakeon-to-floor mass ratio M_UV / mu_floor = sqrt(48) * M_Pl / (M_Pl / 2) = 8*sqrt(3)."""
    return 8.0 * math.sqrt(3.0)


def clock_rate(phi_si: float, v_si: float) -> float:
    """[CONSISTENCY] Weak-field relational clock rate dtau/dt = (1 + Phi/c^2) * sqrt(1 - v^2/c^2)."""
    beta_sq = (v_si / C_LIGHT) ** 2
    if beta_sq >= 1.0:
        raise ValueError("Speed must satisfy |v| < c.")
    return (1.0 + phi_si / (C_LIGHT ** 2)) * math.sqrt(1.0 - beta_sq)


def regularized_newton_potential(
    r_m: float, m1_kg: float, m2_kg: float, m_uv_gev: float = M_UV_GEV, g_n: float = G_NEWTON
) -> float:
    """
    [DERIVED] Double-quartic Lee-Wick regularized static gravitational potential V_LW^(2)(r) [J]:
      V(r) = -(G m1 m2 / r) * [1 - exp(-x) * (cos(x) + (x/4) * (cos(x) + sin(x)))],
      where x = M_UV_inv_m * r / sqrt(2) and M_UV_inv_m = (M_UV * GeV) / (hbar * c).
    """
    muv_inv_m = (m_uv_gev * GEV_J) / (HBAR * C_LIGHT)
    if r_m == 0.0:
        return regularized_newton_core_limit(m1_kg, m2_kg, m_uv_gev=m_uv_gev, g_n=g_n)
    x = muv_inv_m * r_m / math.sqrt(2.0)
    if x < 1e-4:
        # Exact Taylor expansion around r=0 avoids 0/0 cancellation: [1 - ...] = (3/4)*x - (7/12)*x^3 + ...
        bracket_over_r = (muv_inv_m / math.sqrt(2.0)) * (0.75 - (7.0 / 12.0) * (x ** 2) + 0.5 * (x ** 3))
        return -g_n * m1_kg * m2_kg * bracket_over_r
    factor = 1.0 - math.exp(-x) * (math.cos(x) + 0.25 * x * (math.cos(x) + math.sin(x)))
    return -g_n * m1_kg * m2_kg * factor / r_m


def regularized_newton_core_limit(
    m1_kg: float, m2_kg: float, m_uv_gev: float = M_UV_GEV, g_n: float = G_NEWTON
) -> float:
    """[DERIVED] Exact finite r -> 0 core potential V_LW^(2)(0) = -(3 / (4*sqrt(2))) G m1 m2 (M_UV*c/hbar) [J]."""
    muv_inv_m = (m_uv_gev * GEV_J) / (HBAR * C_LIGHT)
    return -(3.0 / (4.0 * math.sqrt(2.0))) * g_n * m1_kg * m2_kg * muv_inv_m


# ==============================================================================
# 3. Part II (Chapters 3-4): 4D SU(3) Gauge Crossover & Hadronic Structure
# ==============================================================================
def glueball_flux_loop_mass(sqrt_sigma_gev: float = 0.4756) -> float:
    """[MODEL] Nambu-Goto flux-loop ground-state estimate m_{0++} = 2 * sqrt(pi) * sqrt(sigma) [GeV]."""
    return 2.0 * math.sqrt(math.pi) * sqrt_sigma_gev


def strong_coupling_plaquette_2nd(beta: float) -> float:
    """[INPUT] Standard 4D SU(3) second-order strong-coupling plaquette expansion beta/18 + beta^2/216."""
    return beta / 18.0 + (beta ** 2) / 216.0


def jacobi_y_junction_cm_coeff() -> float:
    """[DERIVED] Exact 3-body Jacobi Gaussian coefficient c_CM = sqrt(24 / pi) ~ 2.7640."""
    return math.sqrt(24.0 / math.pi)


def foldy_neutron_radius_sq(mu_n_muN: float = -1.91304273, m_n_mev: float = 939.56542052) -> float:
    """[DERIVED] Foldy electromagnetic contribution <r_E^2>_n = (3/2) * mu_n * (hbar*c / m_n)^2 [fm^2]."""
    return 1.5 * mu_n_muN * ((HBAR_C_MEV_FM / m_n_mev) ** 2)


# ==============================================================================
# 4. Part III (Chapters 5-7): Covariant Model F, Galaxies, CMB & Early Universe
# ==============================================================================
def horizon_loop_temperature(h0_kms_mpc: float = H0_CANON_KMS_MPC) -> float:
    """[POSTULATE] Cyclic horizon-traversal temperature T_loop = hbar * H0 / (4 * pi^2 * k_B) [K]."""
    h0_si = h0_kms_mpc * 1000.0 / MPC_M
    return (HBAR * h0_si) / (4.0 * (math.pi ** 2) * K_B)


def unruh_temperature(a_si: float) -> float:
    """[INPUT] Standard Unruh radiation temperature T_U(a) = hbar * a / (2 * pi * c * k_B) [K]."""
    return (HBAR * abs(a_si)) / (2.0 * math.pi * C_LIGHT * K_B)


def a0_critical(h0_kms_mpc: float = H0_CANON_KMS_MPC) -> float:
    """[DERIVED] MOND acceleration scale a_0 = c * H_0 / (2 * pi) [m/s^2] from T_U(a_0) = T_loop."""
    h0_si = h0_kms_mpc * 1000.0 / MPC_M
    return (C_LIGHT * h0_si) / (2.0 * math.pi)


def rar_nu(y: float) -> float:
    """[POSTULATE] Covariant Model F / RAR total interpolating function nu(y) = 1 / (1 - exp(-sqrt(y)))."""
    if y <= 0.0:
        raise ValueError("Dimensionless acceleration ratio y = g_N / a_0 must be strictly positive.")
    return -1.0 / math.expm1(-math.sqrt(y))


def rar_nu_tilde(y: float) -> float:
    """[POSTULATE] Phantom QUMOND Bose-Einstein enhancement nu_tilde(y) = nu(y) - 1 = 1 / (exp(sqrt(y)) - 1)."""
    if y <= 0.0:
        raise ValueError("Dimensionless acceleration ratio y = g_N / a_0 must be strictly positive.")
    return 1.0 / math.expm1(math.sqrt(y))


def _polylog_series(n: int, z: float, tol: float = 1e-16) -> float:
    total = 0.0
    zk = z
    for k in range(1, 200000):
        term = zk / (k ** n)
        total += term
        if term < tol * max(1.0, abs(total)):
            break
        zk *= z
    return total


def qumond_phantom_Q(s: float) -> float:
    """
    [DERIVED] Exact closed-form phantom QUMOND potential Q(s) with s = y^2 (u = s^{1/4} = sqrt(y)):
      Q(s) = int_0^s nu_tilde(sqrt(s')) ds' = int_0^u 4 t^3 / (exp(t) - 1) dt
           = 4*pi^4/15 + 4*u^3*ln(1 - e^-u) - 12*u^2*Li_2(e^-u) - 24*u*Li_3(e^-u) - 24*Li_4(e^-u).
    """
    if s < 0.0:
        raise ValueError("Argument s = y^2 must be non-negative.")
    if s == 0.0:
        return 0.0
    u = s ** 0.25
    if u < 0.05:
        val, _ = quad(lambda t: 4.0 * (t ** 3) / math.expm1(t), 0.0, u, epsabs=1e-15, epsrel=1e-14)
        return float(val)
    eu = math.exp(-u)
    return (
        4.0 * (math.pi ** 4) / 15.0
        + 4.0 * (u ** 3) * math.log(-math.expm1(-u))
        - 12.0 * (u ** 2) * _polylog_series(2, eu)
        - 24.0 * u * _polylog_series(3, eu)
        - 24.0 * _polylog_series(4, eu)
    )


def btfr_velocity(mass_kg: float, a0: float = A0_CANON, g_n: float = G_NEWTON) -> float:
    """[DERIVED] Asymptotic Baryonic Tully-Fisher flat rotation velocity V_f = (G * M_b * a_0)^(1/4) [m/s]."""
    return (g_n * mass_kg * a0) ** 0.25


def linear_y_nogo_ratio(y: float) -> float:
    """[NO-GO] Linear-y thermal ratio g_tot/a_0 = y * (1 + 1/(exp(y)-1)) -> 1 as y -> 0^+ (ruled out by BTFR)."""
    if y <= 0.0:
        raise ValueError("y must be > 0.")
    return y * (1.0 + 1.0 / math.expm1(y))


def solar_screening_radius_kau(mass_msun: float = 1.0, r_scr_sun_kau: float = 16.28) -> float:
    """[MODEL] Galactic external-field tidal screening radius R_scr = 16.28 kAU * (M / M_sun)^(1/3) [kAU]."""
    return r_scr_sun_kau * (mass_msun ** (1.0 / 3.0))


def starobinsky_potential(phi_mpl: float) -> float:
    """[DERIVED] Dimensionless Einstein-frame critical-boundary xi R chi^2 potential (1 - exp(-sqrt(2/3)*phi))^2."""
    return (1.0 - math.exp(-math.sqrt(2.0 / 3.0) * phi_mpl)) ** 2


def starobinsky_slow_roll_approx(n_efolds: float) -> Tuple[float, float]:
    """[DERIVED] Leading analytic scalar spectral index n_s = 1 - 2/N and tensor-to-scalar ratio r = 12/N^2."""
    return 1.0 - 2.0 / n_efolds, 12.0 / (n_efolds ** 2)


def tsallis_q_upd_from_hou(q_hou: float) -> float:
    """[NO-GO] Exact Tsallis non-extensive convention map q_UPD = 2 - q_Hou between power-tail and cutoff forms."""
    return 2.0 - q_hou


def mode2_relaxation_pressure(h_val: float, zeta0: float, h_a0: float) -> float:
    """[NO-GO] Homogeneous horizon relaxation bulk pressure Pi(H) = -3 * zeta0 * H / (1 + (H / H_a0)^2)."""
    return -3.0 * zeta0 * h_val / (1.0 + (h_val / h_a0) ** 2)


# ==============================================================================
# 5. Part IV (Chapters 8-9): Regular Black Holes & Standard Model Sector
# ==============================================================================
def desitter_core_density(r0_m: float = R0_FLOOR, g_n: float = G_NEWTON) -> float:
    """[MODEL] Regular de Sitter core energy density rho_0 = 3 c^2 / (8 pi G r_0^2) [kg/m^3]."""
    return (3.0 * (C_LIGHT ** 2)) / (8.0 * math.pi * g_n * (r0_m ** 2))


def desitter_core_kretschmann(r0_m: float = R0_FLOOR) -> float:
    """[MODEL] Bounded de Sitter core Kretschmann scalar K_0 = 24 / r_0^4 [m^-4]."""
    return 24.0 / (r0_m ** 4)


def wkb_first_order_omega_sq(v0: float, v0_pp: float, overtone_n: int = 0) -> complex:
    """[DERIVED] First-order WKB quasinormal frequency squared omega^2 = V_0 - i (n + 1/2) sqrt(-2 V_0'')."""
    if v0_pp >= 0.0:
        raise ValueError("Peak second derivative V_0'' must be strictly negative.")
    return complex(v0, -(overtone_n + 0.5) * math.sqrt(-2.0 * v0_pp))


def sm_anomaly_residuals(
    y_q: float, y_u: float, y_d: float, y_l: float, y_e: float, y_nu: float = 0.0
) -> Tuple[float, float, float, float]:
    """
    [DERIVED] Four hypercharge-dependent Standard Model anomaly residuals:
      ([SU(3)]^2 U(1), [SU(2)]^2 U(1), [Grav]^2 U(1), [U(1)]^3).
    """
    a1 = 2.0 * y_q + y_u + y_d
    a2 = 3.0 * y_q + y_l
    a3 = 6.0 * y_q + 3.0 * y_u + 3.0 * y_d + 2.0 * y_l + y_e + y_nu
    a4 = 6.0 * (y_q ** 3) + 3.0 * (y_u ** 3) + 3.0 * (y_d ** 3) + 2.0 * (y_l ** 3) + (y_e ** 3) + (y_nu ** 3)
    return a1, a2, a3, a4


def slater_3d_overlap(s: float) -> float:
    """[DERIVED] Exact normalized 3D hydrogenic/Slater vortex overlap S(s) = (1 + s + s^2/3) exp(-s)."""
    return (1.0 + s + (s ** 2) / 3.0) * math.exp(-s)


def muon_g2_uv_shift_estimate(m_mu_gev: float = 0.1056583755, m_uv_gev: float = M_UV_GEV) -> float:
    """[DERIVED] UV contour-cutoff suppression scale delta a_mu ~ (m_mu / M_UV)^4 (null SM outcome vs WP25)."""
    return (m_mu_gev / m_uv_gev) ** 4


# ==============================================================================
# 6. Part V (Chapter 10): Experimentum Crucis 1 & Local Two-Boundary Bell
# ==============================================================================
def ec1_3d_self_energy_joules(mass_kg: float, radius_m: float, sep_m: float, g_n: float = G_NEWTON) -> float:
    """[INPUT] Exact 3D uniform-sphere Penrose-Diosi gravitational self-energy difference Delta E_G(M, R, d) [J]."""
    xi = sep_m / (2.0 * radius_m)
    if xi <= 1.0:
        f_xi = 2.0 * (xi ** 2) - 1.5 * (xi ** 3) + 0.2 * (xi ** 5)
    else:
        f_xi = 1.2 - 0.5 / xi
    return g_n * (mass_kg ** 2) * f_xi / radius_m


def chsh_correlator(a_rad: float, b_rad: float) -> float:
    """[DERIVED] Two-boundary timeless singlet correlator E(a, b) = -cos(a - b)."""
    return -math.cos(a_rad - b_rad)


def chsh_parameter(a_rad: float, a_prime_rad: float, b_rad: float, b_prime_rad: float) -> float:
    """[DERIVED] CHSH Bell parameter S = |E(a,b) - E(a,b') + E(a',b) + E(a',b')|."""
    return abs(
        chsh_correlator(a_rad, b_rad)
        - chsh_correlator(a_rad, b_prime_rad)
        + chsh_correlator(a_prime_rad, b_rad)
        + chsh_correlator(a_prime_rad, b_prime_rad)
    )


def hall_measurement_dependence_bound() -> Tuple[float, float]:
    """[DERIVED] Exact Hall (2010) measurement-dependence saturation M_Hall = (2*sqrt(2)-2)/3 and V = M_Hall/2."""
    m_hall = (2.0 * math.sqrt(2.0) - 2.0) / 3.0
    return m_hall, 0.5 * m_hall
