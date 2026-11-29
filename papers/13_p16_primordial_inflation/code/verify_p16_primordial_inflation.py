#!/usr/bin/env python3
"""
Branch 4 Verification Engine -- Paper P16 (Concept DOI 10.5281/zenodo.24338709):
  Primordial Inflation from Conformal Phase Curvature: Spectral Observables (n_s, r),
  One-Loop Scale Audit, and Critical Phase-Boundary Resolution (v4.1.0-B4)

Portable self-contained script (works in both code/+data/ and flat layouts).
1. Integrates the exact Einstein-frame Klein-Gordon + Friedmann system without slow-roll
   approximation, computes UV suppression under the Branch 4 double quartic Lee-Wick /
   fakeon regulator G_LW^(2), and performs a transparent 1-loop vs COBE/Planck audit.
2. Performs the three-mechanism boundary-state audit on the 10.73-decade alpha_R2 gap:
   - Mechanism 16A: Horizon-boundary entropy N_edge(H) ~ 1/R algebraic no-go and
     frozen boundary-tower Dvali species scale Lambda_sp = M_Pl_red / sqrt(N_sp).
   - Mechanism 16B (Breakthrough): Critical phase-boundary non-minimal coupling
     xi * R * chi^2 near the P23 metastability boundary lambda_eff in [1e-6, 1e-4],
     matching Starobinsky identically with moderate xi = 47.3--473.4 and strict
     vacuum unitarity Lambda_U / H_inf = 351x--3,508x.
   - Mechanism 16C: Fakeon UV pole decoupling (H_inf / M_UV)^4 = 9.03e-28 (UV stability
     guaranteed; no-go for alpha enhancement).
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
from scipy.integrate import solve_ivp


def _resolve_paths() -> tuple[Path, Path, Path]:
    here = Path(__file__).resolve().parent
    if here.name == "code":
        root = here.parent
        data_dir = root / "data"
        data_dir.mkdir(parents=True, exist_ok=True)
        return (
            data_dir / "results_p16_primordial_inflation.json",
            root / "numbers_p16_primordial_inflation.tex",
            root / "fig_p16_primordial_inflation.png",
        )
    data_dir = here / "data"
    if data_dir.is_dir():
        return (
            data_dir / "results_p16_primordial_inflation.json",
            here / "numbers_p16_primordial_inflation.tex",
            here / "fig_p16_primordial_inflation.png",
        )
    return (
        here / "results_p16_primordial_inflation.json",
        here / "numbers_p16_primordial_inflation.tex",
        here / "fig_p16_primordial_inflation.png",
    )


# --- Canonical Branch 4 / CODATA Constants ---
C = 2.99792458e8
HBAR = 1.054571817e-34
G_N = 6.67430e-11
GEV_J = 1.602176634e-10

L_P = math.sqrt(HBAR * G_N / (C ** 3))
M_P_KG = math.sqrt(HBAR * C / G_N)
M_P_GEV = (M_P_KG * C * C) / GEV_J
M_PL_RED_GEV = M_P_GEV / math.sqrt(8.0 * math.pi)  # 2.43532e18 GeV

N_G_B4 = 48.0
S_MIN_B4 = (L_P ** 2) / N_G_B4
M_UV_B4_GEV = (HBAR * C / math.sqrt(S_MIN_B4)) / GEV_J  # 8.45857e19 GeV

# Standard Model + Branch 4 particle multiplicities (elementary Higgs)
N_S_SM = 4
N_WEYL_SM = 45
N_V_SM = 12

# Observational benchmarks (post-computation comparison only)
OBS = {
    "Planck2018_As": 2.100e-9,
    "Planck2018_As_err": 0.030e-9,
    "Planck2018_ns": 0.9649,
    "Planck2018_ns_err": 0.0042,
    "Planck2018_alpha_s": -0.0045,
    "Planck2018_alpha_s_err": 0.0067,
    "BK18_r_upper_95CL": 0.036,
    "ACTDR6_2025_ns": 0.9743,
    "ACTDR6_2025_ns_err": 0.0034,
}


def solve_exact_starobinsky_ode() -> dict:
    """Exact Einstein-frame Klein-Gordon + Friedmann solver (M_Pl_red = 1, M = 1)."""
    s23 = math.sqrt(2.0 / 3.0)

    def V(phi: float) -> float:
        x = 1.0 - math.exp(-s23 * phi)
        return 0.75 * x * x

    def dV(phi: float) -> float:
        e = math.exp(-s23 * phi)
        return 1.5 * s23 * e * (1.0 - e)

    phi0 = 5.65
    h0 = math.sqrt(V(phi0) / 3.0)
    phid0 = -dV(phi0) / (3.0 * h0)

    def rhs(t: float, y: np.ndarray) -> np.ndarray:
        phi, phid, _ = y
        h = math.sqrt((0.5 * phid * phid + V(phi)) / 3.0)
        phidd = -3.0 * h * phid - dV(phi)
        return np.array([phid, phidd, h])

    def end_infl(t: float, y: np.ndarray) -> float:
        phi, phid, _ = y
        h2 = (0.5 * phid * phid + V(phi)) / 3.0
        return 1.0 - 0.5 * phid * phid / h2

    end_infl.terminal = True
    end_infl.direction = -1

    sol = solve_ivp(
        rhs,
        (0.0, 400.0),
        [phi0, phid0, 0.0],
        method="RK45",
        events=end_infl,
        rtol=1e-10,
        atol=1e-12,
        max_step=0.15,
    )
    assert sol.success and len(sol.t_events[0]) == 1

    n_end = float(sol.y[2, -1])
    n_inc = sol.y[2]
    n_rem = n_end - n_inc
    phi_arr = sol.y[0]
    phid_arr = sol.y[1]
    v_arr = np.array([V(float(p)) for p in phi_arr])
    h2_arr = (0.5 * phid_arr ** 2 + v_arr) / 3.0
    eps_h_arr = 0.5 * phid_arr ** 2 / h2_arr

    ln_eps = np.log(eps_h_arr)
    eps2_arr = np.gradient(ln_eps, n_inc)
    ns_arr = 1.0 - 2.0 * eps_h_arr - eps2_arr
    r_arr = 16.0 * eps_h_arr
    alpha_s_arr = np.gradient(ns_arr, n_inc)
    as_over_m2_arr = h2_arr / (8.0 * math.pi * math.pi * eps_h_arr)

    n_r = n_rem[::-1]
    rows = []
    for n_star in (50.0, 55.0, 57.0, 60.0):
        ns_v = float(np.interp(n_star, n_r, ns_arr[::-1]))
        r_v = float(np.interp(n_star, n_r, r_arr[::-1]))
        als_v = float(np.interp(n_star, n_r, alpha_s_arr[::-1]))
        as_v = float(np.interp(n_star, n_r, as_over_m2_arr[::-1]))
        phi_v = float(np.interp(n_star, n_r, phi_arr[::-1]))
        h_over_m = math.sqrt(float(np.interp(n_star, n_r, h2_arr[::-1])))
        as_ana = (n_star ** 2) / (24.0 * math.pi * math.pi)
        rows.append({
            "N_star": n_star,
            "phi_star_MPlred": phi_v,
            "H_over_M": h_over_m,
            "n_s": ns_v,
            "r": r_v,
            "alpha_s": als_v,
            "As_over_M2": as_v,
            "As_over_M2_24pi2": as_ana,
            "rel_diff_24pi2_pct": 100.0 * abs(as_v - as_ana) / as_v,
        })

    # Smooth curve for N_* in [40, 70]
    n_plot = np.linspace(40.0, 70.0, 121)
    ns_plot = np.interp(n_plot, n_r, ns_arr[::-1])
    r_plot = np.interp(n_plot, n_r, r_arr[::-1])

    # 1-loop trace anomaly dimensionless coefficient alpha_1L
    # S_eff = int sqrt(-g) [ (M_Pl_red^2 / 2) R + (alpha / 12) R^2 ], alpha = (M_Pl_red / M)^2
    alpha_1l = (N_S_SM + 3.0 * N_WEYL_SM + 12.0 * N_V_SM) / (240.0 * math.pi * math.pi)
    as_at_1l_n55 = (1.0 / alpha_1l) * rows[1]["As_over_M2"]

    return {
        "total_efolds": n_end,
        "phi_end_MPlred": float(phi_arr[-1]),
        "alpha_1L": alpha_1l,
        "As_at_1L_N55": as_at_1l_n55,
        "rows": rows,
        "by_N": {f"N_{int(r['N_star'])}": r for r in rows},
        "curves": {
            "phi": phi_arr.tolist(),
            "V_norm": (v_arr / 0.75).tolist(),
            "N_rem": n_rem.tolist(),
            "eps_H": eps_h_arr.tolist(),
            "n_plot": n_plot.tolist(),
            "ns_plot": ns_plot.tolist(),
            "r_plot": r_plot.tolist(),
        },
    }


def compute_scale_and_obs_audit(staro: dict) -> dict:
    """Compare exact ODE outputs against Planck 2018, BK18, ACT DR6, and G_LW^(2) UV scale."""
    r55 = staro["by_N"]["N_55"]
    r57 = staro["by_N"]["N_57"]
    r60 = staro["by_N"]["N_60"]

    # COBE/Planck amplitude normalization at N_* = 55
    m_over_mpl_req = math.sqrt(OBS["Planck2018_As"] / r55["As_over_M2"])
    m_req_gev = m_over_mpl_req * M_PL_RED_GEV
    alpha_req_n55 = 1.0 / (m_over_mpl_req ** 2)
    shortfall = alpha_req_n55 / staro["alpha_1L"]
    log10_shortfall = math.log10(shortfall)

    # Also compute alpha_req at N_* = 60
    m_over_mpl_60 = math.sqrt(OBS["Planck2018_As"] / r60["As_over_M2"])
    alpha_req_n60 = 1.0 / (m_over_mpl_60 ** 2)

    # Inflationary Hubble scale H_inf and G_LW^(2) quartic UV correction (H_inf / M_UV)^4
    h_inf_gev = r55["H_over_M"] * m_req_gev
    uv_quartic_supp = (h_inf_gev / M_UV_B4_GEV) ** 4
    reheat_t_max_gev = (m_req_gev ** 1.5) / math.sqrt(M_PL_RED_GEV)

    # Observational pulls
    pull_ns55_planck = (r55["n_s"] - OBS["Planck2018_ns"]) / OBS["Planck2018_ns_err"]
    pull_ns57_planck = (r57["n_s"] - OBS["Planck2018_ns"]) / OBS["Planck2018_ns_err"]
    pull_ns60_planck = (r60["n_s"] - OBS["Planck2018_ns"]) / OBS["Planck2018_ns_err"]
    pull_ns55_act = (r55["n_s"] - OBS["ACTDR6_2025_ns"]) / OBS["ACTDR6_2025_ns_err"]
    pull_ns60_act = (r60["n_s"] - OBS["ACTDR6_2025_ns"]) / OBS["ACTDR6_2025_ns_err"]
    bk18_margin_n55 = OBS["BK18_r_upper_95CL"] / r55["r"]

    return {
        "M_Pl_red_GeV": M_PL_RED_GEV,
        "M_UV_B4_GeV": M_UV_B4_GEV,
        "M_scalaron_req_N55_GeV": m_req_gev,
        "H_inf_N55_GeV": h_inf_gev,
        "UV_quartic_correction": uv_quartic_supp,
        "T_reheat_grav_GeV": reheat_t_max_gev,
        "alpha_req_N55": alpha_req_n55,
        "alpha_req_N60": alpha_req_n60,
        "alpha_shortfall_factor": shortfall,
        "log10_alpha_shortfall": log10_shortfall,
        "pull_ns55_Planck": pull_ns55_planck,
        "pull_ns57_Planck": pull_ns57_planck,
        "pull_ns60_Planck": pull_ns60_planck,
        "pull_ns55_ACT": pull_ns55_act,
        "pull_ns60_ACT": pull_ns60_act,
        "BK18_margin_N55": bk18_margin_n55,
    }


def compute_boundary_state_audit(alpha_1l: float, n_star: float = 55.0) -> dict:
    """
    Three-mechanism boundary-state audit (Mechanisms 16A, 16B, 16C) evaluated on the
    exact potential-slow-roll Starobinsky benchmark at N_* = 55 (eps_V = 1 end point):
      16A: Dynamic horizon entropy N_edge(H) ~ 1/R no-go & Dvali species scale Lambda_sp.
      16B: Critical phase-boundary non-minimal coupling xi * R * chi^2 near P23 criticality.
      16C: Fakeon UV pole decoupling (H_inf / M_UV)^4 = 9.03e-28 (no-go for alpha boost).
    """
    c = math.sqrt(2.0 / 3.0)

    def eps_v(x: float) -> float:
        ex = math.exp(-c * x)
        return (4.0 / 3.0) * (ex / (1.0 - ex)) ** 2

    def eta_v(x: float) -> float:
        ex = math.exp(-c * x)
        return -(4.0 / 3.0) * (ex * (1.0 - 2.0 * ex)) / ((1.0 - ex) ** 2)

    x_end = float(optimize.brentq(lambda x: eps_v(x) - 1.0, 0.2, 2.0))

    def n_of_x(x: float) -> float:
        val, _ = integrate.quad(lambda u: 1.0 / math.sqrt(2.0 * eps_v(u)), x_end, x, epsrel=1e-12)
        return float(val)

    x_star = float(optimize.brentq(lambda x: n_of_x(x) - n_star, x_end + 1.0, 12.0))
    eps_s = eps_v(x_star)
    eta_s = eta_v(x_star)
    n_s = 1.0 - 6.0 * eps_s + 2.0 * eta_s
    r_sr = 16.0 * eps_s
    f_star = (1.0 - math.exp(-c * x_star)) ** 2
    m_over_mpl = math.sqrt(OBS["Planck2018_As"] * 24.0 * (math.pi ** 2) * eps_s / (0.75 * f_star))
    m_req = m_over_mpl * M_PL_RED_GEV
    alpha_r2_req = (M_PL_RED_GEV / m_req) ** 2 / 12.0
    alpha_p16_req = (M_PL_RED_GEV / m_req) ** 2
    h_inf = math.sqrt(0.75 * (m_req ** 2) * f_star / 3.0)
    r_inf = 12.0 * (h_inf ** 2)

    sr_bench = {
        "N_star": n_star,
        "x_end": x_end,
        "x_star": x_star,
        "eps_star": eps_s,
        "eta_star": eta_s,
        "n_s": n_s,
        "r": r_sr,
        "M_req_GeV": m_req,
        "H_inf_GeV": h_inf,
        "R_inf_GeV2": r_inf,
        "alpha_R2_Lagrangian_req": alpha_r2_req,
        "alpha_P16_Mpl_over_M_sq": alpha_p16_req,
    }

    # Mechanism 16A: Horizon boundary entropy & Dvali species scale
    s_gh = 8.0 * (math.pi ** 2) * ((M_PL_RED_GEV / h_inf) ** 2)
    n_contour_edge = N_G_B4 * s_gh
    n_sp_needed = alpha_p16_req / alpha_1l
    lambda_sp_gev = M_PL_RED_GEV / math.sqrt(n_sp_needed)
    ratio_lambda_sp_h = lambda_sp_gev / h_inf
    ratio_lambda_sp_m = lambda_sp_gev / m_req
    alpha_r2_heavy_tower = (n_sp_needed / (576.0 * (math.pi ** 2))) * math.log(M_UV_B4_GEV / lambda_sp_gev)

    mech_16a = {
        "S_GH_horizon_entropy_at_H_inf": s_gh,
        "N_contour_edge_cells_at_H_inf": n_contour_edge,
        "dynamic_N_edge_R2_no_go": "alpha(R) ~ 1/R collapses alpha(R)*R^2 -> R (Einstein-Hilbert, not R^2)",
        "N_species_needed_for_alpha_req": n_sp_needed,
        "Dvali_species_scale_GeV": lambda_sp_gev,
        "Lambda_species_over_H_inf": ratio_lambda_sp_h,
        "Lambda_species_over_M_scalaron": ratio_lambda_sp_m,
        "alpha_R2_from_heavy_boundary_tower_at_Lambda_sp": alpha_r2_heavy_tower,
        "alpha_R2_req": alpha_r2_req,
        "status": "NO-GO (dynamic) / POSTULATE (frozen tower)",
    }

    # Mechanism 16B: Critical phase-boundary non-minimal coupling xi * R * chi^2
    xi_over_sqrt_lam = 1.0 / (math.sqrt(3.0) * m_over_mpl)
    scan_16b = []
    for lam in (0.1293, 1.0e-2, 1.0e-4, 1.0e-6, 1.0e-8, 1.0e-10):
        xi = xi_over_sqrt_lam * math.sqrt(lam)
        lam_u_vac = M_PL_RED_GEV / max(xi, 1.0)
        lam_u_inf = M_PL_RED_GEV / math.sqrt(max(xi, 1.0))
        scan_16b.append({
            "lambda_eff": lam,
            "xi_required": xi,
            "Lambda_U_vacuum_GeV": lam_u_vac,
            "Lambda_U_inf_GeV": lam_u_inf,
            "Lambda_U_vac_over_H_inf": lam_u_vac / h_inf,
            "Lambda_U_inf_over_H_inf": lam_u_inf / h_inf,
            "strictly_unitary_in_vacuum": bool(lam_u_vac > h_inf),
            "unitary_during_inflation": bool(lam_u_inf > h_inf),
        })

    lam_for_xi_1 = (1.0 / xi_over_sqrt_lam) ** 2
    xi_max_vac = M_PL_RED_GEV / (10.0 * h_inf)
    lam_max_vac = (xi_max_vac / xi_over_sqrt_lam) ** 2

    mech_16b = {
        "required_xi_over_sqrt_lambda": xi_over_sqrt_lam,
        "lambda_for_O1_xi_eq_1": lam_for_xi_1,
        "xi_max_strict_vac_unitarity_10H": xi_max_vac,
        "lambda_at_strict_vac_unitarity": lam_max_vac,
        "scan": scan_16b,
        "by_lambda": {f"{row['lambda_eff']:.0e}" if row["lambda_eff"] < 1e-2 else f"{row['lambda_eff']:.4f}": row for row in scan_16b},
        "status": "BREAKTHROUGH [DERIVED]/[POSTULATE] on near-critical lambda_eff",
    }

    # Mechanism 16C: Fakeon UV pole decoupling at H_inf
    ratio_4 = (h_inf / M_UV_B4_GEV) ** 4
    mech_16c = {
        "H_inf_over_M_UV": h_inf / M_UV_B4_GEV,
        "quartic_fakeon_correction_at_H_inf": ratio_4,
        "status": "NO-GO for alpha boost / PASS for UV stability",
    }

    return {
        "starobinsky_sr_N55": sr_bench,
        "mechanism_16A_horizon_species": mech_16a,
        "mechanism_16B_critical_boundary_xi": mech_16b,
        "mechanism_16C_fakeon_UV_pole": mech_16c,
    }


def generate_figure(fig_path: Path, staro: dict, audit: dict, bnd: dict) -> None:
    """Create crisp 4-panel 300-dpi figure with zero overlapping labels."""
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 8.6,
        "axes.titlesize": 9.3,
        "axes.labelsize": 8.6,
        "legend.fontsize": 7.3,
        "xtick.labelsize": 7.9,
        "ytick.labelsize": 7.9,
        "mathtext.fontset": "dejavusans",
    })

    fig, axes = plt.subplots(2, 2, figsize=(11.5, 8.4), dpi=300)
    fig.subplots_adjust(left=0.075, right=0.975, top=0.930, bottom=0.075, wspace=0.25, hspace=0.35)

    navy = "#14345C"
    teal = "#167352"
    crimson = "#B02020"
    amber = "#C87600"
    slate = "#4A5868"
    purple = "#6C3483"

    sr = bnd["starobinsky_sr_N55"]
    m16a = bnd["mechanism_16A_horizon_species"]
    m16b = bnd["mechanism_16B_critical_boundary_xi"]
    m16c = bnd["mechanism_16C_fakeon_UV_pole"]

    def _msci(val: float, digits: int = 2) -> str:
        exp = int(math.floor(math.log10(abs(val))))
        man = val / (10.0 ** exp)
        return rf"{man:.{digits}f}\times 10^{{{exp}}}"

    # --- Panel (a): Einstein-frame Starobinsky / Critical-Boundary Plateau Potential ---
    ax = axes[0, 0]
    phi_g = np.linspace(0.0, 6.2, 400)
    v_g = (1.0 - np.exp(-math.sqrt(2.0 / 3.0) * phi_g)) ** 2
    ax.plot(phi_g, v_g, color=navy, lw=2.3, label=r"$V(\phi)/V_0 = (1 - e^{-\sqrt{2/3}\,\phi/M_{\mathrm{Pl}}})^2$")
    r55 = staro["by_N"]["N_55"]
    phi_end = staro["phi_end_MPlred"]
    v55 = (1.0 - math.exp(-math.sqrt(2.0 / 3.0) * r55["phi_star_MPlred"])) ** 2
    v_end = (1.0 - math.exp(-math.sqrt(2.0 / 3.0) * phi_end)) ** 2
    ax.scatter([r55["phi_star_MPlred"]], [v55], color=teal, s=46, zorder=5, label=rf"$N_*=55$ ($\phi_*={r55['phi_star_MPlred']:.2f}\,M_{{\mathrm{{Pl,red}}}}$)")
    ax.scatter([phi_end], [v_end], color=crimson, s=46, zorder=5, label=rf"End of inflation ($\epsilon_H=1$, $\phi_{{\mathrm{{end}}}}={phi_end:.2f}$)")
    ax.annotate(
        "Identical Starobinsky / 16B " + r"$\xi R\chi^2$ plateau" + "\n"
        + r"16C UV pole: $(H_{\mathrm{inf}}/M_{\mathrm{UV}})^4 = " + _msci(m16c["quartic_fakeon_correction_at_H_inf"], 2) + r"$",
        xy=(r55["phi_star_MPlred"], v55), xytext=(2.25, 0.44),
        fontsize=7.3, color=navy, fontweight="bold",
        arrowprops=dict(arrowstyle="->", color=teal, lw=0.9),
        bbox=dict(boxstyle="round,pad=0.25", fc="#F5F8FC", ec=navy, lw=0.7),
    )
    ax.set_xlim(0.0, 6.2)
    ax.set_ylim(-0.04, 1.15)
    ax.set_xlabel(r"Canonical Einstein-frame field $\phi / M_{\mathrm{Pl,red}}$")
    ax.set_ylabel(r"Normalized potential $V(\phi) / V_0$")
    ax.set_title(r"(a) Starobinsky / 16B Plateau & 16C UV Decoupling")
    ax.grid(True, ls=":", alpha=0.45)
    ax.legend(loc="lower right", framealpha=0.94)

    # --- Panel (b): (n_s, r) observable plane vs Planck 2018, BK18, ACT DR6 ---
    ax = axes[0, 1]
    ns_pl, ens_pl = OBS["Planck2018_ns"], OBS["Planck2018_ns_err"]
    ax.axvspan(ns_pl - 2 * ens_pl, ns_pl + 2 * ens_pl, color="#DCE8F5", alpha=0.55, label=r"Planck 2018 $n_s$ ($1\sigma / 2\sigma$)")
    ax.axvspan(ns_pl - ens_pl, ns_pl + ens_pl, color="#A8C6E8", alpha=0.65)
    ns_act, ens_act = OBS["ACTDR6_2025_ns"], OBS["ACTDR6_2025_ns_err"]
    ax.axvspan(ns_act - ens_act, ns_act + ens_act, color="#FDE3C8", alpha=0.65, label=r"ACT DR6 2025 $n_s$ ($1\sigma$)")
    ax.axhline(OBS["BK18_r_upper_95CL"], color=crimson, ls="--", lw=1.5, label=r"BICEP/Keck BK18 $r < 0.036$ (95% CL)")
    ax.axhspan(OBS["BK18_r_upper_95CL"], 0.052, color="#FDE8E8", alpha=0.7)

    ns_p = np.array(staro["curves"]["ns_plot"])
    r_p = np.array(staro["curves"]["r_plot"])
    ax.plot(ns_p, r_p, color=navy, lw=2.3, label=r"Exact ODE & 16B plateau ($N_* \in [40, 70]$)")
    for n_val, col, dx, dy in [(50, slate, -0.0082, 0.009), (55, teal, -0.0038, 0.013), (60, amber, 0.0032, 0.0085)]:
        rr = staro["by_N"][f"N_{n_val}"]
        ax.scatter([rr["n_s"]], [rr["r"]], color=col, edgecolor="black", s=45, zorder=6)
        ax.annotate(
            rf"$N_*={n_val}$",
            xy=(rr["n_s"], rr["r"]), xytext=(rr["n_s"] + dx, rr["r"] + dy),
            fontsize=7.5, color=col, fontweight="bold",
            arrowprops=dict(arrowstyle="->", color=col, lw=0.8),
        )
    ax.scatter([sr["n_s"]], [sr["r"]], marker="D", color=purple, edgecolor="black", s=40, zorder=7,
               label=rf"16B SR ($N_*=55$): $n_s={sr['n_s']:.5f},\,r={sr['r']:.5f}$")
    ax.set_xlim(0.948, 0.982)
    ax.set_ylim(0.0, 0.045)
    ax.set_xlabel(r"Scalar spectral index $n_s$")
    ax.set_ylabel(r"Tensor-to-scalar ratio $r$")
    ax.set_title(r"(b) Spectral Observables $(n_s, r)$ vs. Planck / BK18 / ACT")
    ax.grid(True, ls=":", alpha=0.45)
    ax.legend(loc="upper left", framealpha=0.94, fontsize=6.9)

    # --- Panel (c): Mechanism 16B Critical Phase-Boundary Unitarity Window ---
    ax = axes[1, 0]
    lam_grid = np.geomspace(1e-10, 0.25, 300)
    xi_grid = m16b["required_xi_over_sqrt_lambda"] * np.sqrt(lam_grid)
    lam_u_vac_grid = M_PL_RED_GEV / np.maximum(xi_grid, 1.0)
    lam_u_inf_grid = M_PL_RED_GEV / np.sqrt(np.maximum(xi_grid, 1.0))

    ax.axvspan(1e-6, 1e-4, color="#D8F3E6", alpha=0.72, label=r"P23 critical boundary $\lambda_{\mathrm{eff}} \in [10^{-6}, 10^{-4}]$")
    ax.loglog(lam_grid, lam_u_inf_grid, color=navy, lw=2.1, ls="--", label=r"Inflationary cutoff $\Lambda_{U,\mathrm{inf}} = M_{\mathrm{Pl,red}}/\sqrt{\xi}$")
    ax.loglog(lam_grid, lam_u_vac_grid, color=teal, lw=2.4, label=r"Vacuum unitarity $\Lambda_{U,\mathrm{vac}} = M_{\mathrm{Pl,red}}/\xi$")
    ax.axhline(sr["H_inf_GeV"], color=crimson, lw=1.6, ls="-.", label=r"$H_{\mathrm{inf}} = " + _msci(sr["H_inf_GeV"], 2) + r"$ GeV")
    ax.axhline(m16a["Dvali_species_scale_GeV"], color=amber, lw=1.5, ls=":", label=r"16A Dvali $\Lambda_{\mathrm{sp}} = " + _msci(m16a["Dvali_species_scale_GeV"], 2) + r"$ GeV")

    # Highlight the two P23 window endpoints
    p_low = m16b["by_lambda"]["1e-06"]
    p_hi = m16b["by_lambda"]["1e-04"]
    ax.scatter(
        [1e-6, 1e-4],
        [p_low["Lambda_U_vacuum_GeV"], p_hi["Lambda_U_vacuum_GeV"]],
        color=teal, edgecolor="black", s=50, zorder=6,
    )
    ax.annotate(
        rf"$\xi = {p_low['xi_required']:.1f}$ to ${p_hi['xi_required']:.1f}$" + "\n"
        + rf"$\Lambda_{{U,\mathrm{{vac}}}}/H_{{\mathrm{{inf}}}} = {p_hi['Lambda_U_vac_over_H_inf']:.0f}\times$ to ${p_low['Lambda_U_vac_over_H_inf']:,.0f}\times$",
        xy=(1e-5, math.sqrt(p_low["Lambda_U_vacuum_GeV"] * p_hi["Lambda_U_vacuum_GeV"])),
        xytext=(5.5e-10, 4.5e14),
        fontsize=7.3, color=teal, fontweight="bold",
        arrowprops=dict(arrowstyle="->", color=teal, lw=0.9),
        bbox=dict(boxstyle="round,pad=0.23", fc="white", ec=teal, lw=0.7),
    )
    ax.set_xlim(1e-10, 0.25)
    ax.set_ylim(2e12, 8e18)
    ax.set_xlabel(r"Effective boundary quartic coupling $\lambda_{\mathrm{eff}}$")
    ax.set_ylabel(r"Energy / unitarity scale (GeV)")
    ax.set_title(r"(c) Mechanism 16B: Critical-Boundary $\xi R \chi^2$ Unitarity")
    ax.grid(True, which="both", ls=":", alpha=0.4)
    ax.legend(loc="lower left", framealpha=0.94, fontsize=6.7)

    # --- Panel (d): One-Loop Scale Audit & Boundary-State Resolution ---
    ax = axes[1, 1]
    alpha_grid = np.geomspace(1e-2, 1e11, 300)
    as_n55_curve = staro["by_N"]["N_55"]["As_over_M2"] / alpha_grid
    ax.loglog(alpha_grid, as_n55_curve, color=navy, lw=2.2, label=r"Exact ODE $A_s(\alpha)$ at $N_* = 55$")
    ax.axhline(OBS["Planck2018_As"], color=teal, ls="--", lw=1.4, label=r"COBE/Planck $A_s = 2.10\times 10^{-9}$")
    ax.axhline(1.0, color=crimson, ls=":", lw=1.2, label=r"Perturbative unitarity bound ($A_s = 1$)")
    ax.scatter([staro["alpha_1L"]], [staro["As_at_1L_N55"]], color=crimson, edgecolor="black", s=55, zorder=6)
    ax.scatter([audit["alpha_req_N55"]], [OBS["Planck2018_As"]], color=teal, edgecolor="black", s=58, zorder=6)
    ax.scatter([sr["alpha_P16_Mpl_over_M_sq"]], [OBS["Planck2018_As"]], marker="D", color=purple, edgecolor="black", s=46, zorder=7,
               label=r"16B $\alpha_{\mathrm{eff}} = 3\xi^2/\lambda_{\mathrm{eff}}$ (closes gap)")

    ax.annotate(
        rf"1-loop SM $\alpha_{{\mathrm{{1L}}}}={staro['alpha_1L']:.4f}$" + "\n"
        + rf"$A_s={staro['As_at_1L_N55']:.1f}$ (gap $10^{{{audit['log10_alpha_shortfall']:.2f}}}$)",
        xy=(staro["alpha_1L"], staro["As_at_1L_N55"]), xytext=(2.8, 3.0e1),
        fontsize=7.2, color=crimson, fontweight="bold",
        arrowprops=dict(arrowstyle="->", color=crimson, lw=0.9),
        bbox=dict(boxstyle="round,pad=0.22", fc="white", ec=crimson, lw=0.7),
    )
    ax.annotate(
        "16B closes gap cleanly:\n"
        + r"$\alpha_{\mathrm{eff}}=3\xi^2/\lambda_{\mathrm{eff}}=" + _msci(sr["alpha_P16_Mpl_over_M_sq"], 2) + r"$" + "\n"
        + r"(16A needs $N_{\mathrm{sp}}=" + _msci(m16a["N_species_needed_for_alpha_req"], 2) + r"$)",
        xy=(sr["alpha_P16_Mpl_over_M_sq"], OBS["Planck2018_As"]), xytext=(8.0e3, 2.5e-4),
        fontsize=7.2, color=purple, fontweight="bold",
        arrowprops=dict(arrowstyle="->", color=purple, lw=0.9),
        bbox=dict(boxstyle="round,pad=0.22", fc="#FAF5FF", ec=purple, lw=0.7),
    )
    ax.set_xlim(2e-2, 5e10)
    ax.set_ylim(1e-10, 1e3)
    ax.set_xlabel(r"Effective stiffness $\alpha_{\mathrm{eff}} = (M_{\mathrm{Pl,red}}/M)^2$ or $3\xi^2/\lambda_{\mathrm{eff}}$")
    ax.set_ylabel(r"Primordial scalar amplitude $A_s$")
    ax.set_title(r"(d) One-Loop $R^2$ Gap vs. 16B Boundary-State Closure")
    ax.grid(True, which="both", ls=":", alpha=0.4)
    ax.legend(loc="lower left", framealpha=0.94, fontsize=6.8)

    fig.suptitle(
        r"Branch 4 Paper P16 (v4.1.0-B4): Conformal Phase Inflation, $(n_s, r)$ Audit, and Critical-Boundary $\xi R\chi^2$ Closure",
        fontsize=10.6, fontweight="bold", color=navy, y=0.978,
    )
    fig.savefig(fig_path, dpi=300)
    plt.close(fig)


def write_numbers_tex(tex_path: Path, staro: dict, audit: dict, bnd: dict) -> dict[str, str]:
    def fmt_sci(val: float, digits: int = 2) -> str:
        if val == 0.0:
            return "0"
        exp = int(math.floor(math.log10(abs(val))))
        man = val / (10.0 ** exp)
        return rf"{man:.{digits}f}\times 10^{{{exp}}}"

    def fmt_int_comma(val: float) -> str:
        return f"{int(round(val)):,}".replace(",", "{,}")

    r50 = staro["by_N"]["N_50"]
    r55 = staro["by_N"]["N_55"]
    r57 = staro["by_N"]["N_57"]
    r60 = staro["by_N"]["N_60"]

    sr = bnd["starobinsky_sr_N55"]
    m16a = bnd["mechanism_16A_horizon_species"]
    m16b = bnd["mechanism_16B_critical_boundary_xi"]
    m16c = bnd["mechanism_16C_fakeon_UV_pole"]
    p_sm = m16b["by_lambda"]["0.1293"]
    p_hi = m16b["by_lambda"]["1e-04"]
    p_lo = m16b["by_lambda"]["1e-06"]

    macros = {
        # Existing 31 macros (preserved verbatim)
        "pSixteenMplRed": fmt_sci(audit["M_Pl_red_GeV"], 3),
        "pSixteenMuvGeV": fmt_sci(audit["M_UV_B4_GeV"], 3),
        "pSixteenPhiEnd": f"{staro['phi_end_MPlred']:.3f}",
        "pSixteenNsFifty": f"{r50['n_s']:.5f}",
        "pSixteenRFifty": f"{r50['r']:.5f}",
        "pSixteenNsFiftyFive": f"{r55['n_s']:.5f}",
        "pSixteenRFiftyFive": f"{r55['r']:.5f}",
        "pSixteenAlpsFiftyFive": fmt_sci(r55["alpha_s"], 2),
        "pSixteenPhiFiftyFive": f"{r55['phi_star_MPlred']:.3f}",
        "pSixteenAsOverMFiftyFive": f"{r55['As_over_M2']:.2f}",
        "pSixteenDiffAnaPct": f"{r55['rel_diff_24pi2_pct']:.2f}",
        "pSixteenNsFiftySeven": f"{r57['n_s']:.5f}",
        "pSixteenRFiftySeven": f"{r57['r']:.5f}",
        "pSixteenNsSixty": f"{r60['n_s']:.5f}",
        "pSixteenRSixty": f"{r60['r']:.5f}",
        "pSixteenAlpsSixty": fmt_sci(r60["alpha_s"], 2),
        "pSixteenAlphaOneL": f"{staro['alpha_1L']:.4f}",
        "pSixteenAsOneL": f"{staro['As_at_1L_N55']:.1f}",
        "pSixteenAlphaReq": fmt_sci(audit["alpha_req_N55"], 2),
        "pSixteenAlphaReqSixty": fmt_sci(audit["alpha_req_N60"], 2),
        "pSixteenMReqGeV": fmt_sci(audit["M_scalaron_req_N55_GeV"], 2),
        "pSixteenHInfGeV": fmt_sci(audit["H_inf_N55_GeV"], 2),
        "pSixteenUvSupp": fmt_sci(audit["UV_quartic_correction"], 2),
        "pSixteenGapFac": fmt_sci(audit["alpha_shortfall_factor"], 2),
        "pSixteenGapDex": f"{audit['log10_alpha_shortfall']:.2f}",
        "pSixteenPullPlanckFF": f"{audit['pull_ns55_Planck']:+.2f}",
        "pSixteenPullPlanckFS": f"{audit['pull_ns57_Planck']:+.2f}",
        "pSixteenPullPlanckSixty": f"{audit['pull_ns60_Planck']:+.2f}",
        "pSixteenPullActFF": f"{audit['pull_ns55_ACT']:+.2f}",
        "pSixteenPullActSixty": f"{audit['pull_ns60_ACT']:+.2f}",
        "pSixteenBkMargin": f"{audit['BK18_margin_N55']:.1f}",
        # New v4.1.0-B4 boundary-state macros (23 strictly alphabetical macros)
        "pSixteenSrNs": f"{sr['n_s']:.5f}",
        "pSixteenSrR": f"{sr['r']:.5f}",
        "pSixteenSrMReqGeV": fmt_sci(sr["M_req_GeV"], 2),
        "pSixteenSrHInfGeV": fmt_sci(sr["H_inf_GeV"], 2),
        "pSixteenSrAlphaReq": fmt_sci(sr["alpha_P16_Mpl_over_M_sq"], 2),
        "pSixteenSrAlphaRtwo": fmt_sci(sr["alpha_R2_Lagrangian_req"], 2),
        "pSixteenSghEntropy": fmt_sci(m16a["S_GH_horizon_entropy_at_H_inf"], 2),
        "pSixteenNEdgeCells": fmt_sci(m16a["N_contour_edge_cells_at_H_inf"], 2),
        "pSixteenNspReq": fmt_sci(m16a["N_species_needed_for_alpha_req"], 2),
        "pSixteenLambdaSpGeV": fmt_sci(m16a["Dvali_species_scale_GeV"], 2),
        "pSixteenLambdaSpOverH": f"{m16a['Lambda_species_over_H_inf']:.2f}",
        "pSixteenXiOverSqrtLam": fmt_sci(m16b["required_xi_over_sqrt_lambda"], 2),
        "pSixteenXiLow": f"{p_lo['xi_required']:.1f}",
        "pSixteenXiHigh": f"{p_hi['xi_required']:.1f}",
        "pSixteenXiSmTree": fmt_sci(p_sm["xi_required"], 2),
        "pSixteenLamUvacHigh": fmt_sci(p_lo["Lambda_U_vacuum_GeV"], 2),
        "pSixteenLamUvacLow": fmt_sci(p_hi["Lambda_U_vacuum_GeV"], 2),
        "pSixteenLamUvacRatioLow": fmt_int_comma(p_hi["Lambda_U_vac_over_H_inf"]),
        "pSixteenLamUvacRatioHigh": fmt_int_comma(p_lo["Lambda_U_vac_over_H_inf"]),
        "pSixteenLamUinfRatioLow": fmt_int_comma(p_hi["Lambda_U_inf_over_H_inf"]),
        "pSixteenLamUinfRatioHigh": fmt_int_comma(p_lo["Lambda_U_inf_over_H_inf"]),
        "pSixteenLamXiOne": fmt_sci(m16b["lambda_for_O1_xi_eq_1"], 2),
        "pSixteenSrUvPole": fmt_sci(m16c["quartic_fakeon_correction_at_H_inf"], 2),
    }
    lines = ["% Auto-generated by verify_p16_primordial_inflation.py (v4.1.0-B4) -- DO NOT EDIT MANUALLY"]
    for k, v in macros.items():
        lines.append(f"\\newcommand{{\\{k}}}{{{v}}}")
    tex_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return macros


def main() -> None:
    json_path, tex_path, fig_path = _resolve_paths()
    staro = solve_exact_starobinsky_ode()
    audit = compute_scale_and_obs_audit(staro)
    bnd = compute_boundary_state_audit(staro["alpha_1L"], n_star=55.0)

    # Exact ODE regression checks
    assert abs(staro["by_N"]["N_55"]["n_s"] - 0.96444) < 2e-4
    assert abs(staro["by_N"]["N_55"]["r"] - 0.00364) < 1e-4
    assert abs(audit["alpha_req_N55"] - 6.45e9) / 6.45e9 < 0.01
    assert audit["alpha_shortfall_factor"] > 1e10
    assert audit["UV_quartic_correction"] < 1e-25

    # Boundary-state audit regression checks
    sr = bnd["starobinsky_sr_N55"]
    m16a = bnd["mechanism_16A_horizon_species"]
    m16b = bnd["mechanism_16B_critical_boundary_xi"]
    m16c = bnd["mechanism_16C_fakeon_UV_pole"]
    assert abs(sr["n_s"] - 0.96498) < 1e-4
    assert abs(sr["r"] - 0.00350) < 1e-4
    assert abs(sr["H_inf_GeV"] - 1.466e13) / 1.466e13 < 0.005
    assert abs(m16a["Dvali_species_scale_GeV"] - 1.027e13) / 1.027e13 < 0.01
    assert abs(m16a["N_species_needed_for_alpha_req"] - 5.626e10) / 5.626e10 < 0.01
    assert abs(m16b["by_lambda"]["1e-06"]["xi_required"] - 47.34) < 0.1
    assert abs(m16b["by_lambda"]["1e-04"]["xi_required"] - 473.38) < 0.5
    assert abs(m16b["by_lambda"]["1e-04"]["Lambda_U_vac_over_H_inf"] - 350.85) < 1.0
    assert abs(m16b["by_lambda"]["1e-06"]["Lambda_U_vac_over_H_inf"] - 3508.46) < 5.0
    assert abs(m16c["quartic_fakeon_correction_at_H_inf"] - 9.03e-28) / 9.03e-28 < 0.01

    macros = write_numbers_tex(tex_path, staro, audit, bnd)
    generate_figure(fig_path, staro, audit, bnd)

    out = {
        "paper_id": "P16",
        "version": "4.1.0-B4",
        "slug": "p16_primordial_inflation",
        "concept_doi": "10.5281/zenodo.24338709",
        "starobinsky_ode": {k: v for k, v in staro.items() if k != "curves"},
        "scale_and_obs_audit": audit,
        "boundary_state_audit": bnd,
        "macro_count": len(macros),
    }
    json_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")

    print(f"[P16 v4.1.0-B4 OK] Macros={len(macros)} | JSON={json_path.name} | FIG={fig_path.name}")
    print(f"  Exact ODE N*=55: n_s={staro['by_N']['N_55']['n_s']:.5f}, r={staro['by_N']['N_55']['r']:.5f}, alpha_req={audit['alpha_req_N55']:.3e} (gap 10^{audit['log10_alpha_shortfall']:.2f})")
    print(f"  16A Horizon/Species: N_sp={m16a['N_species_needed_for_alpha_req']:.2e}, Lambda_sp={m16a['Dvali_species_scale_GeV']:.2e} GeV")
    print(
        f"  16B Critical-Boundary xi*R*chi^2: n_s={sr['n_s']:.5f}, r={sr['r']:.5f}, "
        f"xi={m16b['by_lambda']['1e-06']['xi_required']:.1f}--{m16b['by_lambda']['1e-04']['xi_required']:.1f}, "
        f"Lambda_U_vac/H_inf={m16b['by_lambda']['1e-04']['Lambda_U_vac_over_H_inf']:.0f}x--{m16b['by_lambda']['1e-06']['Lambda_U_vac_over_H_inf']:.0f}x"
    )
    print(f"  16C Fakeon UV Pole: (H_inf/M_UV)^4 = {m16c['quartic_fakeon_correction_at_H_inf']:.2e}")


if __name__ == "__main__":
    main()
