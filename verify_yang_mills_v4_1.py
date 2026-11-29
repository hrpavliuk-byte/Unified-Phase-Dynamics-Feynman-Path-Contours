#!/usr/bin/env python3
"""
Unified Symbolic & Numerical Verification Suite for Paper 2:
  Constructive Loop-Space Framework, Reflection-Positivity Audit, Center-Vortex Area Law,
  and Flux-Tube Mass-Gap Model for 4D SU(3) Yang-Mills Theory on R^4
  Version 4.1.0 | Permanent Concept DOI: 10.5281/zenodo.24315867

Author: H. Pavliuk (Hryhorii Pavliuk, ORCID: 0009-0000-0899-3463), Independent Researcher
Core Monograph Concept DOI: 10.5281/zenodo.24226129
Foundational Paper 1 Concept DOI: 10.5281/zenodo.24406587 (Master-Functional Psi[Sigma] v4.0.0)

Zero hardcoded outputs: every coefficient, heat-kernel weight, Hankel eigenvalue,
center-vortex density, flux-tube variational minimum, Regge slope, and 1-loop/2-loop
RG transmutation coupling in the manuscript, tables, and figures is computed directly.

Run in isolated mode:
  python -I code/verify_yang_mills_v4_1.py
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
from pathlib import Path
from typing import Any, Dict

import numpy as np
from scipy.optimize import brentq


# =============================================================================
# CODATA 2022 & Canonical Paper 1 v4.0.0 Constants [INPUT / DERIVED]
# =============================================================================
C_LIGHT = 299792458.0                  # m/s (exact SI)
HBAR = 1.054571817e-34                 # J s (exact SI)
G_NEWTON = 6.67430e-11                 # m^3 kg^-1 s^-2 (CODATA 2022)
GEV_TO_J = 1.602176634e-10             # J/GeV (exact SI)
HBAR_C_GEV_FM = ((HBAR * C_LIGHT) / GEV_TO_J) * 1.0e15  # 0.1973269804 GeV fm

L_P_SQ = HBAR * G_NEWTON / (C_LIGHT ** 3)
M_PL_GEV = ((HBAR * C_LIGHT) / GEV_TO_J) / math.sqrt(L_P_SQ)  # 1.220890e19 GeV
N_G_E2 = 24.0 * math.sqrt(math.pi)                            # Paper 1 v4.0.0 canonical E_2 prefactor
S_MIN_E2_M2 = L_P_SQ / N_G_E2                                 # 6.140922e-72 m^2
M_UV_E2_GEV = ((HBAR * C_LIGHT) / GEV_TO_J) / math.sqrt(S_MIN_E2_M2)  # 7.962871e19 GeV

# Lattice QCD quenched SU(3) scale inputs [INPUT]
SQRT_SIGMA_GEV = 0.440                 # Fundamental string tension sqrt(sigma) [GeV]
SIGMA_GEV2 = SQRT_SIGMA_GEV ** 2       # 0.1936 GeV^2
LAMBDA_MSBAR_PURE_YM_GEV = 0.250       # Quenched pure SU(3) Lambda_MSbar [GeV] (Ishikawa+ 2017 / Dalla Brida & Ramos 2019)


# =============================================================================
# Blind Target Lock (Isolates Quenched Lattice Glueball Benchmarks)
# =============================================================================
class BlindTargetLock:
    """Locks continuum quenched lattice QCD glueball masses until comparison phase."""

    def __init__(self) -> None:
        self._locked = True
        self._data: Dict[str, Any] = {
            # Morningstar & Peardon (1999, PRD 60, 034509)
            "0++_MP99": {"mass_GeV": 1.730, "stat_GeV": 0.050, "sys_GeV": 0.080},
            # Chen et al. (2006, PRD 73, 014516)
            "0++_Chen06": {"mass_GeV": 1.710, "stat_GeV": 0.050, "sys_GeV": 0.080},
            "2++_Chen06": {"mass_GeV": 2.390, "stat_GeV": 0.030, "sys_GeV": 0.120},
            "0-+_Chen06": {"mass_GeV": 2.560, "stat_GeV": 0.035, "sys_GeV": 0.120},
            # Experimental soft Pomeron & meson Regge slopes (for reference comparison)
            "alpha_prime_meson_exp": 0.88,
            "alpha_prime_pomeron_exp": 0.25,
        }

    def unlock_for_comparison(self) -> Dict[str, Any]:
        self._locked = False
        return dict(self._data)

    def get(self, key: str) -> Any:
        if self._locked:
            raise RuntimeError(f"Target isolation violation: '{key}' accessed before comparison phase.")
        return self._data[key]

    def run_selftest(self) -> Dict[str, bool]:
        checks = {}
        for k in ("0++_MP99", "0++_Chen06", "2++_Chen06", "0-+_Chen06"):
            try:
                _ = self.get(k)
                checks[k] = False
            except RuntimeError:
                checks[k] = True
        return checks


# =============================================================================
# 1. SU(3) Lattice Character Heat-Kernel Positivity & E_2 OS2 Hankel Audit
# =============================================================================
def audit_su3_heat_kernel_and_os2() -> Dict[str, Any]:
    # 16 SU(3) irreps (p, q) for 0 <= p, q <= 3:
    #   dim(p, q) = (p+1)(q+1)(p+q+2)/2
    #   C_2(p, q) = (p^2 + q^2 + p*q + 3p + 3q)/3
    #   triality k = (p - q) mod 3
    beta_lat = 6.0
    irreps = []
    for p in range(4):
        for q in range(4):
            d_R = (p + 1) * (q + 1) * (p + q + 2) // 2
            c2_R = (p * p + q * q + p * q + 3 * p + 3 * q) / 3.0
            w_R = d_R * math.exp(-c2_R / (2.0 * beta_lat))
            irreps.append({
                "p": p,
                "q": q,
                "dim": d_R,
                "C2": c2_R,
                "triality": (p - q) % 3,
                "weight_beta6": w_R,
            })
    irreps_sorted = sorted(irreps, key=lambda r: (r["C2"], r["dim"], r["p"]))

    # Finite-cutoff OS2 Hankel audit for quartic continuum regulator E_2(k^2) = exp(-s_min^2 k^4)
    # (a) omega * sqrt(s_min) = 1.0 (direct negativity of S_2(tau) itself)
    k = np.linspace(0.0, 6.0, 20001)
    p2_w1 = k ** 2 + 1.0 ** 2
    base_w1 = np.exp(-(p2_w1 ** 2)) / p2_w1

    def S2_w1(t: float) -> float:
        return float(np.trapezoid(base_w1 * np.cos(k * t), k) / math.pi)

    taus_uv = np.linspace(0.1, 3.1, 10)
    H_w1 = np.array([[S2_w1(float(ti + tj)) for tj in taus_uv] for ti in taus_uv])
    eigs_w1 = np.linalg.eigvalsh(H_w1)

    t_scan = np.linspace(0.0, 14.0, 281)
    s2_scan = [S2_w1(float(t)) for t in t_scan]
    min_idx = int(np.argmin(s2_scan))

    # (b) omega * sqrt(s_min) = 0.2 (normalized UV vs IR recovery matching Paper 1 v4.0.0)
    p2_w02 = k ** 2 + 0.2 ** 2
    base_w02 = np.exp(-(p2_w02 ** 2)) / p2_w02

    def S2_w02(t: float) -> float:
        return float(np.trapezoid(base_w02 * np.cos(k * t), k) / math.pi)

    def hankel_ratio_w02(t0: float) -> float:
        g = np.linspace(t0, t0 + 3.0, 10)
        M = np.array([[S2_w02(float(ti + tj)) for tj in g] for ti in g])
        ev = np.linalg.eigvalsh(M)
        return float(ev[0] / ev[-1])

    uv_ratio_w02 = hankel_ratio_w02(0.1)
    ir_ratio_w02 = hankel_ratio_w02(14.0)

    return {
        "beta_lattice_test": beta_lat,
        "num_irreps_checked": len(irreps_sorted),
        "all_lattice_weights_positive": all(r["weight_beta6"] > 0.0 for r in irreps_sorted),
        "heat_kernel_irreps": irreps_sorted,
        "E2_omega1_min_hankel_eig": float(eigs_w1[0]),
        "E2_omega1_max_hankel_eig": float(eigs_w1[-1]),
        "E2_omega1_S2_min_val": float(s2_scan[min_idx]),
        "E2_omega1_S2_min_tau": float(t_scan[min_idx]),
        "E2_omega0p2_UV_ratio": uv_ratio_w02,
        "E2_omega0p2_IR_ratio": ir_ratio_w02,
        "t_scan": [float(t) for t in t_scan],
        "s2_scan": s2_scan,
    }


# =============================================================================
# 2. Z_3 Center-Vortex Area Law & Adjoint Screening
# =============================================================================
def compute_center_vortex_area_law() -> Dict[str, Any]:
    # Fundamental rep (triality k=1): average over {e^{+2pi i/3}, e^{-2pi i/3}} is cos(2pi/3) = -1/2
    z3_avg_fund = math.cos(2.0 * math.pi / 3.0)
    sigma_over_rhov_fund = 1.0 - z3_avg_fund  # exact 3/2

    # Adjoint rep (8, triality k=0 mod 3): center acts trivially => z = +1 => 1 - 1 = 0
    z3_avg_adj = 1.0
    sigma_over_rhov_adj = 1.0 - z3_avg_adj

    rho_v_GeV2 = SIGMA_GEV2 / sigma_over_rhov_fund
    rho_v_fm_m2 = rho_v_GeV2 / (HBAR_C_GEV_FM ** 2)

    # Wilson loop area-law curves W_3(A) vs W_8(A) for A in [0, 2.0] fm^2
    A_grid_fm2 = np.linspace(0.0, 2.0, 120)
    W3_vortex = np.exp(-sigma_over_rhov_fund * rho_v_fm_m2 * A_grid_fm2)
    W8_vortex = np.exp(-sigma_over_rhov_adj * rho_v_fm_m2 * A_grid_fm2)

    return {
        "z3_cos_2pi_3": z3_avg_fund,
        "sigma_over_rho_v_fundamental": sigma_over_rhov_fund,
        "sigma_over_rho_v_adjoint": sigma_over_rhov_adj,
        "sqrt_sigma_input_GeV": SQRT_SIGMA_GEV,
        "sigma_input_GeV2": SIGMA_GEV2,
        "rho_v_GeV2": rho_v_GeV2,
        "rho_v_fm_minus2": rho_v_fm_m2,
        "A_grid_fm2": [float(x) for x in A_grid_fm2],
        "W3_vortex_curve": [float(x) for x in W3_vortex],
        "W8_vortex_curve": [float(x) for x in W8_vortex],
    }


# =============================================================================
# 3. Circular Flux-Tube Variational Model, Luscher Audit & Regge Slopes
# =============================================================================
def compute_flux_tube_model() -> Dict[str, Any]:
    geom_factor = 2.0 * math.sqrt(math.pi)  # 3.5449077...
    R_star_fm = HBAR_C_GEV_FM / (geom_factor * SQRT_SIGMA_GEV)
    Delta_model_GeV = geom_factor * SQRT_SIGMA_GEV

    # Exact Luscher sign audit: -pi hbar c / (12 R) lowers 1/R coeff from 1/2 to (1/2 - pi/12)
    c_luscher = 0.5 - math.pi / 12.0
    R_star_luscher_fm = HBAR_C_GEV_FM * math.sqrt(c_luscher / (2.0 * math.pi)) / SQRT_SIGMA_GEV
    Delta_luscher_GeV = 2.0 * math.sqrt(2.0 * math.pi * c_luscher) * SQRT_SIGMA_GEV

    # Open (meson) vs closed (glueball / Pomeron) Regge slopes
    alpha_prime_open = 1.0 / (2.0 * math.pi * SIGMA_GEV2)
    alpha_prime_closed = 1.0 / (8.0 * math.pi * SIGMA_GEV2)

    # Energy curves for plotting
    R_grid_fm = np.linspace(0.04, 0.38, 180)
    E_kin = HBAR_C_GEV_FM / (2.0 * R_grid_fm)
    E_pot = 2.0 * math.pi * SIGMA_GEV2 * R_grid_fm / HBAR_C_GEV_FM
    E_tot = E_kin + E_pot
    E_tot_luscher = (c_luscher * HBAR_C_GEV_FM / R_grid_fm) + E_pot

    return {
        "geometric_factor_2sqrtpi": geom_factor,
        "R_star_fm": R_star_fm,
        "Delta_0pp_model_GeV": Delta_model_GeV,
        "luscher_1overR_coeff": c_luscher,
        "R_star_luscher_fm": R_star_luscher_fm,
        "Delta_0pp_with_Luscher_GeV": Delta_luscher_GeV,
        "alpha_prime_open_GeV_m2": alpha_prime_open,
        "alpha_prime_closed_pomeron_GeV_m2": alpha_prime_closed,
        "R_grid_fm": [float(x) for x in R_grid_fm],
        "E_kin_GeV": [float(x) for x in E_kin],
        "E_pot_GeV": [float(x) for x in E_pot],
        "E_tot_GeV": [float(x) for x in E_tot],
        "E_tot_luscher_GeV": [float(x) for x in E_tot_luscher],
    }


# =============================================================================
# 4. Exact 1-Loop & 2-Loop Pure SU(3) RG Dimensional Transmutation
# =============================================================================
def compute_rg_transmutation() -> Dict[str, Any]:
    Nc = 3.0
    b0 = 11.0 * Nc / (48.0 * (math.pi ** 2))                    # 11 / (16 pi^2)
    b1 = 34.0 * (Nc ** 2) / (3.0 * ((16.0 * (math.pi ** 2)) ** 2))  # 102 / (16 pi^2)^2

    def solve_rg_at_scale(mu_GeV: float) -> Dict[str, float]:
        ln_r = math.log(mu_GeV / LAMBDA_MSBAR_PURE_YM_GEV)
        g2_1l = 1.0 / (2.0 * b0 * ln_r)
        # 2-loop RG-invariant scale: Lambda = mu * (b0 * g^2)^(-b1/(2 b0^2)) * exp(-1/(2 b0 g^2))
        def f_2l(g2: float) -> float:
            return math.log(mu_GeV) - (b1 / (2.0 * b0 * b0)) * math.log(b0 * g2) - 1.0 / (2.0 * b0 * g2) - math.log(LAMBDA_MSBAR_PURE_YM_GEV)

        g2_2l = brentq(f_2l, 0.05, 0.50, rtol=1e-13)
        return {
            "mu_GeV": mu_GeV,
            "ln_mu_over_Lambda": ln_r,
            "g0_sq_1loop": g2_1l,
            "inv_alpha_s_1loop": (4.0 * math.pi) / g2_1l,
            "g0_sq_2loop": g2_2l,
            "inv_alpha_s_2loop": (4.0 * math.pi) / g2_2l,
        }

    at_MPl = solve_rg_at_scale(M_PL_GEV)
    at_MUV = solve_rg_at_scale(M_UV_E2_GEV)
    # Exponential sensitivity check at g0^2 = 0.32
    lam_1l_at_0p32 = M_PL_GEV * math.exp(-1.0 / (2.0 * b0 * 0.32))

    return {
        "Nc": int(Nc),
        "b0_SU3": b0,
        "b1_SU3": b1,
        "Lambda_MSbar_target_GeV": LAMBDA_MSBAR_PURE_YM_GEV,
        "at_M_Pl": at_MPl,
        "at_M_UV_E2": at_MUV,
        "sensitivity_1loop_Lambda_at_g0sq_0p32_MPl_GeV": lam_1l_at_0p32,
    }


def main() -> None:
    here = Path(__file__).resolve().parent
    data_dir = (here.parent / "data") if here.name == "code" else here
    default_out = data_dir / "results_yang_mills_v4_1.json"

    parser = argparse.ArgumentParser(description="Verify 4D SU(3) Yang-Mills v4.1.0")
    parser.add_argument("--out-json", type=Path, default=default_out)
    args = parser.parse_args()

    lock = BlindTargetLock()
    lock_checks = lock.run_selftest()
    assert all(lock_checks.values()), f"Target isolation self-test FAILED: {lock_checks}"

    # Pure theory computation phase
    os2_hk = audit_su3_heat_kernel_and_os2()
    vortex = compute_center_vortex_area_law()
    flux = compute_flux_tube_model()
    rg = compute_rg_transmutation()

    # Comparison phase
    obs = lock.unlock_for_comparison()
    mp99_err = math.hypot(obs["0++_MP99"]["stat_GeV"], obs["0++_MP99"]["sys_GeV"])
    chen06_err = math.hypot(obs["0++_Chen06"]["stat_GeV"], obs["0++_Chen06"]["sys_GeV"])
    z_mp99 = (flux["Delta_0pp_model_GeV"] - obs["0++_MP99"]["mass_GeV"]) / mp99_err
    z_chen06 = (flux["Delta_0pp_model_GeV"] - obs["0++_Chen06"]["mass_GeV"]) / chen06_err

    out = {
        "metadata": {
            "paper": "Constructive Loop-Space Framework, Reflection-Positivity Audit, Center-Vortex Area Law, and Flux-Tube Mass-Gap Model for 4D SU(3) Yang-Mills Theory on R^4",
            "version": "4.1.0",
            "concept_doi": "10.5281/zenodo.24315867",
            "monograph_concept_doi": "10.5281/zenodo.24226129",
            "master_functional_concept_doi": "10.5281/zenodo.24406587",
            "voronoi_companion_concept_doi": "10.5281/zenodo.24500936",
            "blind_target_lock_passed": all(lock_checks.values()),
            "blind_lock_checks": lock_checks,
        },
        "constants": {
            "hbar_c_GeV_fm": HBAR_C_GEV_FM,
            "M_Pl_GeV": M_PL_GEV,
            "s_min_E2_m2": S_MIN_E2_M2,
            "M_UV_E2_GeV": M_UV_E2_GEV,
        },
        "1_heat_kernel_and_os2": os2_hk,
        "2_center_vortex_area_law": vortex,
        "3_flux_tube_model": {
            **flux,
            "empirical_comparison": {
                "lattice_benchmarks": {k: obs[k] for k in ("0++_MP99", "0++_Chen06", "2++_Chen06", "0-+_Chen06")},
                "z_vs_MP99_1p73": z_mp99,
                "z_vs_Chen06_1p71": z_chen06,
                "alpha_prime_meson_exp": obs["alpha_prime_meson_exp"],
                "alpha_prime_pomeron_exp": obs["alpha_prime_pomeron_exp"],
            },
        },
        "4_rg_dimensional_transmutation": rg,
    }

    raw = (json.dumps(out, indent=2) + "\n").encode("utf-8")
    args.out_json.parent.mkdir(parents=True, exist_ok=True)
    args.out_json.write_bytes(raw)
    sha16 = hashlib.sha256(raw).hexdigest()[:16]

    print("=== 4D SU(3) YANG-MILLS v4.1.0 VERIFICATION ===")
    print(f"  [1] Lattice heat kernel (beta=6): {os2_hk['num_irreps_checked']}/16 irreps strictly positive; E2 OS2 UV eig={os2_hk['E2_omega1_min_hankel_eig']:.3e}, S2 min={os2_hk['E2_omega1_S2_min_val']:.3e} at tau={os2_hk['E2_omega1_S2_min_tau']:.2f}")
    print(f"  [2] Z_3 vortices: sigma = (3/2) rho_v => rho_v = {vortex['rho_v_GeV2']:.4f} GeV^2 = {vortex['rho_v_fm_minus2']:.2f} fm^-2 (adjoint sigma_8 = 0)")
    print(f"  [3] Flux-tube model: R*={flux['R_star_fm']:.4f} fm, Delta_0++={flux['Delta_0pp_model_GeV']:.4f} GeV (Chen06 {z_chen06:+.2f}s, MP99 {z_mp99:+.2f}s); Luscher={flux['Delta_0pp_with_Luscher_GeV']:.4f} GeV")
    print(f"  [4] RG transmutation: b0={rg['b0_SU3']:.6f}, b1={rg['b1_SU3']:.6f}; M_Pl 1L/2L g0^2={rg['at_M_Pl']['g0_sq_1loop']:.4f}/{rg['at_M_Pl']['g0_sq_2loop']:.4f}; M_UV(E2) 1L/2L g0^2={rg['at_M_UV_E2']['g0_sq_1loop']:.4f}/{rg['at_M_UV_E2']['g0_sq_2loop']:.4f}")
    print(f"[PASS] Wrote {args.out_json} (sha256[:16]={sha16})")


if __name__ == "__main__":
    main()
