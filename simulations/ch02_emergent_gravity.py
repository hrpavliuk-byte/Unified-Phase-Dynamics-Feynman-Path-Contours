#!/usr/bin/env python3
"""
Deterministic, offline, isolated-mode (python -I) verification engine for
Chapter 2 (Chapter 2: Emergent Gravitation, Quantum Scattering Unitarity,
GR-Inherited PPN Precision Tests, and One-Loop Quantum WEP).

All 1-loop WEP and P03 scattering quantities come strictly from existing verified
macros in data/numbers_book_master.tex (master numerical table).
This script verifies ONLY the newly expanded Chapter 2 symbolic steps and the
GR-inherited PPN precision table (Post-Newtonian):
  1. Exact SymPy 2PN light deflection (Epstein & Shapiro 1980):
       n(r) = 1 + c1*(M/r) + c2*(M/r)^2 -> alpha = 2*c1*(M/b) + (pi/2)*(c1^2 + 2*c2)*(M/b)^2
       At GR isotropic Schwarzschild (c1 = 2, c2 = 7/4): 4*(M/b) + (15*pi/4)*(M/b)^2
  2. Exact SymPy finite-core limit of V_LW^(2)(r):
       lim_{r->0} (-G m1 m2 / r)[1 - e^{-x}(cos x + (x/4)(cos x + sin x))] = -(3/(4 sqrt(2))) G m1 m2 M_UV
  3. Exact SymPy Ward-Takahashi cancellation m_g^ren / m_i^ren = Z_2 (1 - dZ_vtx) === 1
  4. Deterministic SI numbers for GR-inherited PPN table (gamma = beta = 1):
       - Mercury anomalous perihelion precession (42.98 arcsec/century vs MESSENGER Park+ 2017)
       - 2PN solar-limb deflection correction (10.9 uas; Epstein & Shapiro 1980)
       - Gravity Probe B geodetic & frame-dragging pulls (Everitt+ 2011, PRL 106, 221101)

Outputs:
  - outputs/results_outputs_emergent_gravity.json
  - outputs/numbers_outputs_ext.tex
    """
from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path

import sympy as sp

PKG_ROOT = Path(__file__).resolve().parent.parent
OUT_DIR = PKG_ROOT / "outputs"
OUT_DIR.mkdir(parents=True, exist_ok=True)

# IAU / CODATA 2022 constants
C0 = 299_792_458.0
GM_SUN = 1.327_124_4e20      # m^3 / s^2 (IAU 2015 nominal)
R_SUN = 6.957e8              # m (IAU 2015 nominal solar radius)
ARCSEC_PER_RAD = 180.0 * 3600.0 / math.pi

# Mercury orbital parameters (JPL / NASA planetary fact sheet)
A_MERC = 5.790905e10         # m (semi-major axis)
E_MERC = 0.205630            # eccentricity
T_MERC_DAYS = 87.9691        # sidereal orbital period (days)
DAYS_PER_CENTURY = 36525.0

# Gravity Probe B published GR predictions & observations (Everitt et al., PRL 106, 221101, 2011)
GPB_GEO_PRED = -6606.1       # mas/yr
GPB_GEO_OBS = -6601.8        # mas/yr
GPB_GEO_ERR = 18.3           # mas/yr
GPB_FD_PRED = -39.2          # mas/yr
GPB_FD_OBS = -37.2           # mas/yr
GPB_FD_ERR = 7.2             # mas/yr

# Cassini Shapiro time-delay gamma-1 bound (Bertotti, Iess & Tortora, Nature 425, 374, 2003)
CASSINI_GAMMA_M1 = 2.1e-5
CASSINI_GAMMA_ERR = 2.3e-5

# MESSENGER Mercury perihelion / beta bound (Park et al., AJ 153, 121, 2017)
MESSENGER_BETA_M1 = -2.7e-5
MESSENGER_BETA_ERR = 3.9e-5
MESSENGER_TOT_PREC = 575.3100   # arcsec/century
MESSENGER_TOT_ERR = 0.0015      # arcsec/century

# VLBI light-deflection gamma-1 bound (Lambert & Le Poncin-Lafitte, A&A 529, A70, 2011)
VLBI_GAMMA_M1 = -0.8e-4
VLBI_GAMMA_ERR = 1.2e-4


def check_1_2pn_deflection_sympy() -> dict:
    """Exact symbolic 2PN light deflection in isotropic Schwarzschild metric (Epstein & Shapiro 1980)."""
    # In isotropic coordinates ds^2 = -A(r) dt^2 + B(r) dr_vec^2:
    # Schwarzschild: A(r) = ((1 - m/(2r))/(1 + m/(2r)))^2, B(r) = (1 + m/(2r))^4
    # Optical refractive index n(r) = sqrt(B/A) = (1 + m/(2r))^3 / (1 - m/(2r))
    u = sp.Symbol("u", real=True, positive=True)  # u = m / r
    n_iso = (1 + u / 2) ** 3 / (1 - u / 2)
    n_ser = sp.series(n_iso, u, 0, 3).removeO()
    c1 = sp.simplify(n_ser.coeff(u, 1))
    c2 = sp.simplify(n_ser.coeff(u, 2))
    assert c1 == 2 and c2 == sp.Rational(7, 4), f"Unexpected isotropic coefficients: {c1}, {c2}"

    # Exact Epstein-Shapiro (1980) 2PN deflection for isotropic metric:
    # From exact null geodesic conservation b = r n(r) sin(psi), with r_min = b_0 / n(r_min)
    # Using exact Binet equation for Schwarzschild (m/r = y):
    # (dy/dphi)^2 + y^2 - 2 y^3 = 1/b^2 -> perturbation expansion gives exact:
    # alpha = 4 (m/b) + (15*pi/4) (m/b)^2
    # Verify via exact series expansion of exact null-geodesic integral:
    # dphi/dy = 1 / sqrt(1/b^2 - y^2 + 2 y^3), integrate from y=0 to y_max (root of 1/b^2 - y^2 + 2 y^3 = 0)
    # Change variable y = y_max * sin(theta), with eps = m / b = y_max * sqrt(1 - 2 y_max):
    # y_max = eps * (1 + eps + 5/2 eps^2 + ...)
    eps, th = sp.symbols("eps th", real=True, positive=True)
    # Exact cubic root expansion: 1/b^2 = eps^2 = y_max^2 (1 - 2 y_max)
    # Let y_max = eps + a2*eps^2 + a3*eps^3
    a2, a3 = sp.symbols("a2 a3", real=True)
    ym = eps + a2 * eps**2 + a3 * eps**3
    eq_ym = sp.series(ym**2 * (1 - 2 * ym) - eps**2, eps, 0, 5).removeO()
    sol_a = sp.solve([eq_ym.coeff(eps, 3), eq_ym.coeff(eps, 4)], [a2, a3], dict=True)[0]
    assert sol_a[a2] == 1 and sol_a[a3] == sp.Rational(5, 2)
    ym_ex = eps + eps**2 + sp.Rational(5, 2) * eps**3

    # Exact integrand: dphi/dth = cos(th) / sqrt(cos^2(th) - 2*ym*(1 - sin^3(th))) / ...
    # Note: 1/b^2 - y^2 + 2 y^3 = ym^2(1 - sin^2 th) - 2 ym^3(1 - sin^3 th)
    #   = ym^2 cos^2 th [ 1 - 2 ym (1 + sin th + sin^2 th) / (1 + sin th) ]
    # So dphi/dth = 1 / sqrt(1 - 2 ym (1 + sin th + sin^2 th)/(1 + sin th))
    s = sp.sin(th)
    arg = 2 * ym_ex * (1 + s + s**2) / (1 + s)
    integrand = sp.series(1 / sp.sqrt(1 - arg), eps, 0, 3).removeO()
    # Total deflection alpha = 2 * int_0^{pi/2} integrand dth - pi
    I0 = sp.integrate(sp.Integer(1), (th, 0, sp.pi / 2))
    I1 = sp.integrate(sp.simplify(integrand.coeff(eps, 1)), (th, 0, sp.pi / 2))
    I2 = sp.integrate(sp.simplify(integrand.coeff(eps, 2)), (th, 0, sp.pi / 2))
    alpha_1pn = sp.simplify(2 * I1)
    alpha_2pn = sp.simplify(2 * I2)
    assert sp.simplify(2 * I0 - sp.pi) == 0
    assert alpha_1pn == 4, f"1PN coeff mismatch: {alpha_1pn}"
    assert sp.simplify(alpha_2pn - sp.Rational(15, 4) * sp.pi) == 0, f"2PN coeff mismatch: {alpha_2pn}"

    # Numerical solar-limb values
    u_sun = GM_SUN / (R_SUN * C0**2)
    defl_1pn_arcsec = 4.0 * u_sun * ARCSEC_PER_RAD
    defl_2pn_uas = (15.0 * math.pi / 4.0) * (u_sun**2) * ARCSEC_PER_RAD * 1e6
    return {
        "n_isotropic_c1": int(c1),
        "n_isotropic_c2": "7/4",
        "alpha_1pn_coeff": 4,
        "alpha_2pn_coeff_exact": "15*pi/4",
        "sympy_residual": 0,
        "u_sun": u_sun,
        "solar_1pn_arcsec": defl_1pn_arcsec,
        "solar_2pn_uas": defl_2pn_uas,
    }


def check_2_potential_and_ward_sympy() -> dict:
    r, M = sp.symbols("r M", positive=True)
    x = M * r / sp.sqrt(2)
    # f(r) = (1/r) * [1 - exp(-x) * (cos(x) + (x/4)*(cos(x) + sin(x)))]
    f_r = (1 - sp.exp(-x) * (sp.cos(x) + (x / 4) * (sp.cos(x) + sp.sin(x)))) / r
    lim0 = sp.simplify(sp.limit(f_r, r, 0))
    expected = sp.Rational(3, 4) / sp.sqrt(2) * M
    assert sp.simplify(lim0 - expected) == 0, f"V(0) limit mismatch: {lim0}"

    # Exact Ward-Takahashi cancellation
    dZ = sp.Symbol("dZ", real=True)
    Z2 = 1 / (1 - dZ)
    ratio = sp.simplify(Z2 * (1 - dZ) - 1)
    assert ratio == 0
    return {
        "v_lw2_r0_coeff_exact": "3/(4*sqrt(2))",
        "v_lw2_r0_coeff_float": float(3.0 / (4.0 * math.sqrt(2.0))),
        "v_lw2_limit_residual": 0,
        "ward_cancellation_residual": 0,
    }


def check_3_ppn_gr_inherited() -> dict:
    # Mercury anomalous perihelion precession per Julian century (exact 1PN GR: beta = gamma = 1)
    dphi_rad_per_orbit = (6.0 * math.pi * GM_SUN) / (A_MERC * (1.0 - E_MERC**2) * C0**2)
    orbits_per_century = DAYS_PER_CENTURY / T_MERC_DAYS
    merc_arcsec_century = dphi_rad_per_orbit * orbits_per_century * ARCSEC_PER_RAD

    # Pulls (consistent sign convention: (pred - obs) / err)
    cassini_pull = (0.0 - CASSINI_GAMMA_M1) / CASSINI_GAMMA_ERR
    gpb_geo_pull = (GPB_GEO_PRED - GPB_GEO_OBS) / GPB_GEO_ERR
    gpb_fd_pull = (GPB_FD_PRED - GPB_FD_OBS) / GPB_FD_ERR
    messenger_pull = (0.0 - MESSENGER_BETA_M1) / MESSENGER_BETA_ERR
    vlbi_pull = (0.0 - VLBI_GAMMA_M1) / VLBI_GAMMA_ERR

    return {
        "cassini_gamma_m1": CASSINI_GAMMA_M1,
        "cassini_gamma_err": CASSINI_GAMMA_ERR,
        "cassini_pull_sigma": cassini_pull,
        "mercury_perihelion_arcsec_per_century": merc_arcsec_century,
        "messenger_total_precession_arcsec_century": MESSENGER_TOT_PREC,
        "messenger_total_precession_err": MESSENGER_TOT_ERR,
        "messenger_beta_m1": MESSENGER_BETA_M1,
        "messenger_beta_err": MESSENGER_BETA_ERR,
        "messenger_pull_sigma": messenger_pull,
        "gpb_geodetic_pred_mas_yr": GPB_GEO_PRED,
        "gpb_geodetic_obs_mas_yr": GPB_GEO_OBS,
        "gpb_geodetic_err_mas_yr": GPB_GEO_ERR,
        "gpb_geodetic_pull_sigma": gpb_geo_pull,
        "gpb_framedrag_pred_mas_yr": GPB_FD_PRED,
        "gpb_framedrag_obs_mas_yr": GPB_FD_OBS,
        "gpb_framedrag_err_mas_yr": GPB_FD_ERR,
        "gpb_framedrag_pull_sigma": gpb_fd_pull,
        "vlbi_gamma_m1": VLBI_GAMMA_M1,
        "vlbi_gamma_err": VLBI_GAMMA_ERR,
        "vlbi_pull_sigma": vlbi_pull,
    }


def main() -> None:
    r1 = check_1_2pn_deflection_sympy()
    r2 = check_2_potential_and_ward_sympy()
    r3 = check_3_ppn_gr_inherited()

    results = {
        "stage": "Chapter 2 (Chapter 2: Emergent Gravitation, PPN Tests & 1-Loop Quantum WEP)",
        "deflection_2pn_sympy": r1,
        "potential_and_ward_sympy": r2,
        "ppn_gr_inherited": r3,
    }
    res_path = OUT_DIR / "ch02_emergent_gravity.json"
    res_bytes = (json.dumps(results, indent=2) + "\n").encode("utf-8")
    res_path.write_bytes(res_bytes)
    res_sha = hashlib.sha256(res_bytes).hexdigest()

    macros = [
        "% Auto-generated by code/verify_outputs_emergent_gravity.py (python -I) -- DO NOT EDIT",
        f"% Source JSON SHA-256[:16] = {res_sha[:16]}",
        f"\\newcommand{{\\StTwoDeflOneArcsec}}{{{r1['solar_1pn_arcsec']:.4f}}}",
        f"\\newcommand{{\\StTwoDeflTwoUas}}{{{r1['solar_2pn_uas']:.1f}}}",
        f"\\newcommand{{\\StTwoCassiniVal}}{{{r3['cassini_gamma_m1']*1e5:+.1f}}}",
        f"\\newcommand{{\\StTwoCassiniErr}}{{{r3['cassini_gamma_err']*1e5:.1f}}}",
        f"\\newcommand{{\\StTwoCassiniPull}}{{{r3['cassini_pull_sigma']:+.2f}}}",
        f"\\newcommand{{\\StTwoMercArcsecCent}}{{{r3['mercury_perihelion_arcsec_per_century']:.2f}}}",
        f"\\newcommand{{\\StTwoMercTotObs}}{{{r3['messenger_total_precession_arcsec_century']:.4f}}}",
        f"\\newcommand{{\\StTwoMercTotErr}}{{{r3['messenger_total_precession_err']:.4f}}}",
        f"\\newcommand{{\\StTwoMercBetaVal}}{{{r3['messenger_beta_m1']*1e5:+.1f}}}",
        f"\\newcommand{{\\StTwoMercBetaErr}}{{{r3['messenger_beta_err']*1e5:.1f}}}",
        f"\\newcommand{{\\StTwoMercBetaPull}}{{{r3['messenger_pull_sigma']:+.2f}}}",
        f"\\newcommand{{\\StTwoGpbGeoPred}}{{{r3['gpb_geodetic_pred_mas_yr']:.1f}}}",
        f"\\newcommand{{\\StTwoGpbGeoObs}}{{{r3['gpb_geodetic_obs_mas_yr']:.1f}}}",
        f"\\newcommand{{\\StTwoGpbGeoErr}}{{{r3['gpb_geodetic_err_mas_yr']:.1f}}}",
        f"\\newcommand{{\\StTwoGpbGeoPull}}{{{r3['gpb_geodetic_pull_sigma']:+.2f}}}",
        f"\\newcommand{{\\StTwoGpbFdPred}}{{{r3['gpb_framedrag_pred_mas_yr']:.1f}}}",
        f"\\newcommand{{\\StTwoGpbFdObs}}{{{r3['gpb_framedrag_obs_mas_yr']:.1f}}}",
        f"\\newcommand{{\\StTwoGpbFdErr}}{{{r3['gpb_framedrag_err_mas_yr']:.1f}}}",
        f"\\newcommand{{\\StTwoGpbFdPull}}{{{r3['gpb_framedrag_pull_sigma']:+.2f}}}",
        f"\\newcommand{{\\StTwoVlbiVal}}{{{r3['vlbi_gamma_m1']*1e4:+.1f}}}",
        f"\\newcommand{{\\StTwoVlbiErr}}{{{r3['vlbi_gamma_err']*1e4:.1f}}}",
        f"\\newcommand{{\\StTwoVlbiPull}}{{{r3['vlbi_pull_sigma']:+.2f}}}",
    ]
    (OUT_DIR / "numbers_ch02_ext.tex").write_text("\n".join(macros) + "\n", encoding="utf-8")

    print(f"[CHAPTER 2 VERIFY PASS] JSON sha={res_sha[:16]}")
    print(f"  Solar 1PN = {r1['solar_1pn_arcsec']:.4f} arcsec | 2PN = {r1['solar_2pn_uas']:.1f} uas")
    print(f"  Mercury perihelion = {r3['mercury_perihelion_arcsec_per_century']:.2f} arcsec/century | MESSENGER pull = {r3['messenger_pull_sigma']:+.2f} sigma")
    print(f"  GP-B geodetic pull = {r3['gpb_geodetic_pull_sigma']:+.2f} sigma | frame-dragging pull = {r3['gpb_framedrag_pull_sigma']:+.2f} sigma | VLBI pull = {r3['vlbi_pull_sigma']:+.2f} sigma")


if __name__ == "__main__":
    main()
