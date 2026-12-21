#!/usr/bin/env python3
"""
Branch 4 Paper 09 Verification Engine (Concept DOI: 10.5281/zenodo.24496118)
Gaia DR3 Wide Binaries, Galactic External Field Effect, and Local Tidal Screening
in Covariant Model F.

Self-contained, portable under `python -I` in both `code/`+`data/` and flat layouts.
Computes from first principles:
  1. Exact QUMOND & AQUAL Galactic EFE inversion e_N * nu_RAR(e_N) = g_MW / a_0
     across Solar-neighborhood g_MW benchmarks (2.00, 2.092, 2.14 e-10 m/s^2)
  2. Exact 3D Gauss-flux separation profiles s in [200, 40000] AU, quadrupole
     angular anisotropy alpha(theta), and linearized QUMOND PDE finite-difference proof
  3. Exact 2D QUMOND Solar-System Cassini quadrupole Q_2 (Hees+ 2014 convention)
     both unscreened (+5.8 sigma tension) and under local gauge-invariant tidal-frequency
     screening S_tidal = exp(-(omega_tidal / omega_*)^2) (<= 1 sigma concordance)
  4. Transparent dual audit of Chae (2023/2024/2025/2026) and Banik+ (2024) datasets,
     CDM enclosed-mass deficit at 20 kAU, and Gaia DR4 M_*^(1/3) vs M_*^(1/2) prediction
Outputs:
  - data/results_p09_gaia_wide_binaries.json
  - numbers_p09_gaia_wide_binaries.tex
  - fig_p09_gaia_wide_binaries.png (300 dpi, 4-panel)
"""

from __future__ import annotations

import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import brentq

# ==============================================================================
# PORTABLE PATH RESOLUTION
# ==============================================================================
ROOT_EN = Path(__file__).resolve().parent / 'tmp'
DATA_DIR = Path(__file__).resolve().parent / 'tmp'
ROOT_EN.mkdir(parents=True, exist_ok=True)

# ==============================================================================
# CANONICAL BRANCH 4 CONSTANTS
# ==============================================================================
C_SI = 299792458.0
G_SI = 6.67430e-11
MSUN_KG = 1.98847e30
G_MSUN = 1.3271244e20
AU_M = 1.495978707e11
PC_M = 3.0856775814913673e16
KPC_M = 1.0e3 * PC_M
MPC_M = 1.0e6 * PC_M

H0_CANON = 67.627
H0_SI = H0_CANON * 1.0e3 / MPC_M
A0_CANON = C_SI * H0_SI / (2.0 * math.pi)  # 1.04571e-10 m/s^2
OMEGA_STAR = 1.5e-13                        # s^-1 tidal screening frequency [POSTULATE]

R0_GRAVITY18_KPC = 8.122
V0_EILERS19_KMS = 229.0
G_MW_CANON = ((V0_EILERS19_KMS * 1.0e3) ** 2) / (R0_GRAVITY18_KPC * KPC_M)  # 2.09246e-10 m/s^2

G_MW_BENCHMARKS = [
    ("gMW_2p00", "2.00e-10 m/s^2 (Hees+ 2014)", 2.00e-10),
    ("gMW_2p092", "2.092e-10 m/s^2 (GRAVITY 18 + Eilers+ 19)", G_MW_CANON),
    ("gMW_2p14", "2.14e-10 m/s^2 (McMillan 17 / Chae 23)", 2.14e-10),
]

M_BIN_SOLAR = 1.5
M_BIN_KG = M_BIN_SOLAR * MSUN_KG
Q2_CASSINI = 3.0e-27
Q2_CASSINI_ERR = 3.0e-27
RHO_DM_MSUN_PC3 = 0.010


def nu_rar(y):
    arr = np.asarray(y, dtype=float)
    sy = np.sqrt(np.maximum(arr, 1.0e-30))
    safe = np.minimum(sy, 700.0)
    out = np.where(sy > 700.0, 1.0, 1.0 + 1.0 / np.expm1(safe))
    return float(out) if np.ndim(y) == 0 else out


def dnu_rar_dy(y: float) -> float:
    sy = math.sqrt(max(y, 1.0e-30))
    if sy > 500.0:
        return 0.0
    em = math.exp(-sy)
    return -em / (2.0 * sy * ((1.0 - em) ** 2))


def invert_etot_to_eN(e_tot: float) -> float:
    return float(brentq(lambda z: z * float(nu_rar(z)) - e_tot, 1e-12, max(50.0, 2.0 * e_tot)))


def mu_rar_and_L(e_tot: float) -> tuple[float, float]:
    y = invert_etot_to_eN(e_tot)
    nu_y = float(nu_rar(y))
    dnu_y = dnu_rar_dy(y)
    mu_e = y / e_tot
    dy_dx = 1.0 / (nu_y + y * dnu_y)
    dmu_dx = (e_tot * dy_dx - y) / (e_tot * e_tot)
    L_e = e_tot * dmu_dx / mu_e
    return mu_e, L_e


def compute_qumond_profile(s_au_arr: np.ndarray, g_N_ext: float, a0: float, m_kg: float = M_BIN_KG):
    s_m = np.asarray(s_au_arr, dtype=float) * AU_M
    g_N = (G_SI * m_kg) / (s_m ** 2)
    e_N = g_N_ext / a0
    nu_ext = float(nu_rar(e_N))
    u_nodes, weights = np.polynomial.legendre.leggauss(64)
    g_eff = np.zeros_like(g_N)
    for i, gn in enumerate(g_N):
        g_comb = np.sqrt(gn * gn + g_N_ext * g_N_ext + 2.0 * gn * g_N_ext * u_nodes)
        nu_comb = nu_rar(g_comb / a0)
        g_rad = nu_comb * (gn + g_N_ext * u_nodes) - nu_ext * g_N_ext * u_nodes
        g_eff[i] = 0.5 * float(np.sum(weights * g_rad))
    alpha = g_eff / g_N
    return g_N, alpha, np.sqrt(alpha)


def compute_cassini_Q2_pair(a0: float, g_mw: float, omega_star: float = OMEGA_STAR) -> dict:
    """Exact 2D QUMOND Galactic EFE quadrupole Q2 (Hees+ 2014 convention), unscreened vs tidal-screened."""
    r_M = math.sqrt(G_MSUN / a0)
    e_tot = g_mw / a0
    e_N = invert_etot_to_eN(e_tot)
    u = np.logspace(-3, 3, 2000)
    du = np.gradient(u)
    mu, w_mu = np.polynomial.legendre.leggauss(64)
    sin_th = np.sqrt(1.0 - mu ** 2)
    P2 = 0.5 * (3.0 * mu ** 2 - 1.0)
    dP2_dth = -3.0 * mu * sin_th
    U = u[:, None]
    MU = mu[None, :]
    ST = sin_th[None, :]
    Yr = -1.0 / (U ** 2) + e_N * MU
    Yth = -e_N * ST
    Ymag = np.hypot(Yr, Yth)

    # (1) Unscreened QUMOND
    fac_un = nu_rar(Ymag) - 1.0
    integ_un = (3.0 * P2[None, :] * fac_un * Yr - dP2_dth[None, :] * fac_un * Yth) / (U ** 2)
    q_un = float(np.sum(np.sum(integ_un * w_mu[None, :], axis=1) * du))
    Q2_un_hees = -(a0 / r_M) * q_un
    z_un = (Q2_un_hees - Q2_CASSINI) / Q2_CASSINI_ERR

    # (2) Local gauge-invariant tidal-frequency screened: omega_tidal = (sqrt(6) G M_sun / r^3)^(1/2)
    w_sun = np.sqrt(math.sqrt(6.0) * (a0 / r_M) / (U ** 3))
    S_tid = np.exp(-np.minimum((w_sun / omega_star) ** 2, 100.0))
    fac_sc = fac_un * S_tid
    integ_sc = (3.0 * P2[None, :] * fac_sc * Yr - dP2_dth[None, :] * fac_sc * Yth) / (U ** 2)
    q_sc = float(np.sum(np.sum(integ_sc * w_mu[None, :], axis=1) * du))
    Q2_sc_hees = -(a0 / r_M) * q_sc
    z_sc = (Q2_sc_hees - Q2_CASSINI) / Q2_CASSINI_ERR

    return {
        "r_M_sun_AU": r_M / AU_M,
        "e_tot": e_tot,
        "e_N": e_N,
        "q_unscreened": q_un,
        "Q2_unscreened_s_m2": Q2_un_hees,
        "z_unscreened_sigma": z_un,
        "q_tidal_screened": q_sc,
        "Q2_tidal_screened_s_m2": Q2_sc_hees,
        "z_tidal_screened_sigma": z_sc,
    }


def verify_linearized_qumond_pde() -> dict:
    h = 1.0e-5
    pts = [(1.2, 0.5, 0.8), (0.3, 1.7, 0.4), (0.9, 0.2, 2.1), (1.5, 1.1, 0.6)]

    def f_aniso(x, y, z):
        r = math.sqrt(x * x + y * y + z * z)
        return (x * x + y * y) / (2.0 * (r ** 3))

    def d2z_invr(x, y, z):
        r = math.sqrt(x * x + y * y + z * z)
        return (3.0 * z * z - r * r) / (r ** 5)

    max_rel = 0.0
    for x, y, z in pts:
        lap = (
            f_aniso(x + h, y, z) + f_aniso(x - h, y, z)
            + f_aniso(x, y + h, z) + f_aniso(x, y - h, z)
            + f_aniso(x, y, z + h) + f_aniso(x, y, z - h)
            - 6.0 * f_aniso(x, y, z)
        ) / (h * h)
        rhs = d2z_invr(x, y, z)
        max_rel = max(max_rel, abs(lap - rhs) / max(abs(rhs), 1e-12))
    return {"h": h, "max_rel_err": max_rel}


def make_figure(data: dict, curves: dict, out_png: Path) -> None:
    plt.rcParams.update({
        "font.size": 9.0,
        "axes.titlesize": 10.0,
        "axes.labelsize": 9.2,
        "legend.fontsize": 7.7,
        "xtick.labelsize": 8.3,
        "ytick.labelsize": 8.3,
    })
    fig, axes = plt.subplots(2, 2, figsize=(11.6, 8.8), dpi=300)

    # Panel A: Separation profile s in [200, 40000] AU (isolated vs QUMOND vs tidal-screened)
    ax = axes[0, 0]
    s_kau = np.array(curves["s_AU"]) / 1.0e3
    ax.plot(s_kau, curves["alpha_iso"], color="#757575", ls=":", lw=1.5, label=r"Isolated $\nu_{\mathrm{RAR}}$ (no EFE)")
    ax.plot(s_kau, curves["alpha_qumond"], color="#1565c0", lw=2.2,
            label=rf"Unscreened QUMOND+EFE ($\alpha_\infty={data['canonical']['alpha_qumond']:.3f}$)")
    ax.plot(s_kau, curves["alpha_tidal"], color="#c62828", lw=2.3,
            label=r"Tidal-screened IR $\mathcal{Q}_D$ ($\omega_*=1.5\times10^{-13}\,\mathrm{s}^{-1}$)")
    ax.axhline(1.0, color="#222222", ls="--", lw=1.0, label="Newtonian baseline ($\\alpha=1$)")
    # Empirical markers (Chae 2023, Chae 2024b, Banik+ 2024 rescaled)
    ax.errorbar([15.0], [1.43], yerr=[[0.06], [0.06]], fmt="s", ms=5.5, color="#2e7d32", capsize=3,
                label=r"Chae (2023): $1.43\pm 0.06$")
    ax.errorbar([20.0], [1.37], yerr=[[0.13], [0.19]], fmt="D", ms=5.5, color="#00695c", capsize=3,
                label=r"Chae (2024b): $1.37^{+0.19}_{-0.13}$")
    ban_a = data["empirical_audit"]["Banik2024_rescaled_alpha"]
    ax.errorbar([11.0], [ban_a["val"]], yerr=[[ban_a["err_lo"]], [ban_a["err_hi"]]], fmt="^", ms=6.0,
                color="#6a1b9a", capsize=3, label=r"Banik+ (2024): $\alpha_{\mathrm{grav}}=-0.021$")
    ax.set_xscale("log")
    ax.set_xlim(0.3, 40.0)
    ax.set_ylim(0.92, 1.72)
    ax.set_xlabel(r"Binary separation $s\;[\mathrm{kAU}]$ ($M_{\mathrm{tot}}=1.5\,M_\odot$)")
    ax.set_ylabel(r"Effective gravity boost $\alpha(s) = g_{\mathrm{eff}} / g_N$")
    ax.set_title("(a) Wide-Binary Boost vs Separation & Gaia DR3 Audits")
    ax.grid(True, which="both", ls=":", alpha=0.35)
    ax.legend(loc="upper left", frameon=True, framealpha=0.92)

    # Panel B: Angular Quadrupole Anisotropy alpha(theta)
    ax = axes[0, 1]
    th = np.array(curves["theta_deg"])
    ax.plot(th, curves["alpha_th_qumond"], color="#1565c0", lw=2.2, label="Exact QUMOND linearized EFE")
    ax.plot(th, curves["alpha_th_aqual"], color="#2e7d32", ls="--", lw=1.9, label="Exact AQUAL linearized EFE")
    ax.axhline(data["canonical"]["alpha_qumond"], color="#1565c0", ls=":", lw=1.2,
               label=rf"QUMOND spherical avg ({data['canonical']['alpha_qumond']:.3f})")
    ax.axhline(data["canonical"]["alpha_aqual"], color="#2e7d32", ls=":", lw=1.2,
               label=rf"AQUAL spherical avg ({data['canonical']['alpha_aqual']:.3f})")
    ax.set_xlim(0.0, 180.0)
    ax.set_ylim(1.20, 1.50)
    ax.set_xticks([0, 45, 90, 135, 180])
    ax.set_xlabel(r"Angle $\theta$ from Galactic center direction [deg]")
    ax.set_ylabel(r"Asymptotic directional boost $\alpha(\theta)$")
    ax.set_title(r"(b) Deep-EFE Quadrupole Anisotropy ($g_{\mathrm{MW}}=2.092\times10^{-10}$)")
    ax.grid(True, ls=":", alpha=0.35)
    ax.legend(loc="upper center", frameon=True, framealpha=0.92)
    ax.text(0.50, 0.06, f"PDE check $\\nabla^2[\\sin^2\\theta/(2r)]=\\partial_z^2(1/r)$:\nmax rel err = {data['pde_check']['max_rel_err']:.2e}",
            transform=ax.transAxes, ha="center", va="bottom", fontsize=7.8,
            bbox=dict(boxstyle="round,pad=0.3", facecolor="#fffdf5", edgecolor="#999999", alpha=0.92))

    # Panel C: Local Tidal-Frequency Screening & Cassini Q2 Resolution
    ax = axes[1, 0]
    r_au = np.geomspace(5.0, 2.0e5, 350)
    r_scr_1 = data["gaia_dr4_scaling"]["R_scr_1p0Msun_AU"]
    S_1 = np.exp(-((r_scr_1 / r_au) ** 3))
    S_05 = np.exp(-(((r_scr_1 * (0.5 ** (1.0 / 3.0))) / r_au) ** 3))
    S_2 = np.exp(-(((r_scr_1 * (2.0 ** (1.0 / 3.0))) / r_au) ** 3))
    ax.plot(r_au, S_1, color="#1565c0", lw=2.3, label=rf"$1.0\,M_\odot$ ($R_{{\mathrm{{scr}}}}={r_scr_1/1e3:.2f}\,\mathrm{{kAU}}$)")
    ax.plot(r_au, S_2, color="#2e7d32", ls="--", lw=1.8, label=rf"$2.0\,M_\odot$ ($R_{{\mathrm{{scr}}}}={r_scr_1*(2**(1/3))/1e3:.2f}\,\mathrm{{kAU}}$)")
    ax.plot(r_au, S_05, color="#ef6c00", ls="-.", lw=1.8, label=rf"$0.5\,M_\odot$ ($R_{{\mathrm{{scr}}}}={r_scr_1*(0.5**(1/3))/1e3:.2f}\,\mathrm{{kAU}}$)")
    ax.axvline(9.54, color="#c62828", ls=":", lw=1.5, label="Saturn (9.54 AU)")
    ax.axvspan(2000.0, 30000.0, color="#e3f2fd", alpha=0.45, label="Gaia DR3/DR4 window (2-30 kAU)")
    ax.set_xscale("log")
    ax.set_xlim(5.0, 2.0e5)
    ax.set_ylim(-0.04, 1.08)
    ax.set_xlabel(r"Radius $r\;[\mathrm{AU}]$")
    ax.set_ylabel(r"Tidal coherence factor $\mathcal{S}_{\mathrm{tidal}}(\omega_{\mathrm{tidal}})$")
    ax.set_title("(c) Local Tidal Screening & Cassini $Q_2$ Resolution")
    ax.grid(True, which="both", ls=":", alpha=0.35)
    ax.legend(loc="center left", bbox_to_anchor=(0.02, 0.42), frameon=True, framealpha=0.92)
    q_un = data["canonical"]["cassini_Q2"]["Q2_unscreened_s_m2"]
    z_un = data["canonical"]["cassini_Q2"]["z_unscreened_sigma"]
    q_sc = data["canonical"]["cassini_Q2"]["Q2_tidal_screened_s_m2"]
    z_sc = data["canonical"]["cassini_Q2"]["z_tidal_screened_sigma"]
    m_un, e_un = f"{q_un:.2e}".split("e")
    m_sc, e_sc = f"{q_sc:.1e}".split("e")
    ax.text(0.04, 0.94,
            f"Unscreened $Q_2={m_un}\\times 10^{{{int(e_un)}}}\\,\\mathrm{{s}}^{{-2}}$ ({z_un:+.2f}$\\sigma$)\n"
            f"Screened $Q_2={m_sc}\\times 10^{{{int(e_sc)}}}\\,\\mathrm{{s}}^{{-2}}$ ({z_sc:+.2f}$\\sigma$)",
            transform=ax.transAxes, ha="left", va="top", fontsize=7.6,
            bbox=dict(boxstyle="round,pad=0.3", facecolor="#fffdf5", edgecolor="#999999", alpha=0.92))

    # Panel D: Decisive Gaia DR4 Mass-Scaling Test M_*^(1/3) vs M_*^(1/2)
    ax = axes[1, 1]
    m_grid = np.linspace(0.3, 3.0, 200)
    r_tid_kau = (r_scr_1 / 1.0e3) * (m_grid ** (1.0 / 3.0))
    r_m_1_kau = data["canonical"]["cassini_Q2"]["r_M_sun_AU"] / 1.0e3
    r_mond_kau = r_m_1_kau * (m_grid ** 0.5)
    # Normalize an acceleration-threshold curve matched at 1 Msun to highlight slope difference
    r_acc_matched = (r_scr_1 / 1.0e3) * (m_grid ** 0.5)
    ax.plot(m_grid, r_tid_kau, color="#c62828", lw=2.4,
            label=r"Tidal screening $R_{\mathrm{scr}} \propto M_*^{1/3}$ (ratio $4^{1/3}=1.587$)")
    ax.plot(m_grid, r_acc_matched, color="#1565c0", ls="--", lw=1.9,
            label=r"Acceleration scale $\propto M_*^{1/2}$ (matched at $1\,M_\odot$, ratio $2.000$)")
    ax.plot(m_grid, r_mond_kau, color="#2e7d32", ls="-.", lw=1.7,
            label=rf"Unscreened MOND radius $r_M = {r_m_1_kau:.2f}\,M_*^{{1/2}}\,\mathrm{{kAU}}$")
    ax.scatter([0.5, 1.0, 2.0],
               [(r_scr_1 / 1e3) * (m ** (1.0 / 3.0)) for m in (0.5, 1.0, 2.0)],
               s=42, color="#c62828", zorder=5)
    ax.set_xlim(0.3, 3.0)
    ax.set_ylim(4.0, 30.0)
    ax.set_xlabel(r"Total binary mass $M_{\mathrm{tot}}\;[M_\odot]$")
    ax.set_ylabel(r"Transition / screening radius $[\mathrm{kAU}]$")
    ax.set_title(r"(d) Decisive Gaia DR4 Discriminator: $M_*^{1/3}$ vs $M_*^{1/2}$")
    ax.grid(True, ls=":", alpha=0.35)
    ax.legend(loc="upper left", frameon=True, framealpha=0.92)
    ax.text(0.97, 0.06,
            f"At $2M_\\odot/0.5M_\\odot$:\nTidal $4^{{1/3}}={data['gaia_dr4_scaling']['ratio_2Msun_over_0p5Msun']:.4f}$ vs Accel $2.0000$",
            transform=ax.transAxes, ha="right", va="bottom", fontsize=7.8,
            bbox=dict(boxstyle="round,pad=0.3", facecolor="#fffdf5", edgecolor="#999999", alpha=0.92))

    plt.tight_layout(pad=1.2)
    fig.savefig(out_png, dpi=300)
    plt.close(fig)


def main() -> None:
    u_q, w_q = np.polynomial.legendre.leggauss(64)
    benchmarks = {}
    for g_key, g_lbl, g_mw in G_MW_BENCHMARKS:
        e_tot = g_mw / A0_CANON
        e_N = invert_etot_to_eN(e_tot)
        g_N_ext = e_N * A0_CANON
        nu_eN = float(nu_rar(e_N))
        dnu_eN = dnu_rar_dy(e_N)
        nu_hat = e_N * dnu_eN / nu_eN
        alpha_q = nu_eN * (1.0 + nu_hat / 3.0)
        gamma_q = math.sqrt(alpha_q)
        mu_e, L_e = mu_rar_and_L(e_tot)
        alpha_a = (1.0 / mu_e) * (math.asin(math.sqrt(L_e / (1.0 + L_e))) / math.sqrt(L_e))
        alpha_a_quad = float(0.5 * np.sum(w_q / (mu_e * np.sqrt(1.0 + L_e * (1.0 - u_q ** 2)))))
        gamma_a = math.sqrt(alpha_a)
        q2 = compute_cassini_Q2_pair(A0_CANON, g_mw, OMEGA_STAR)
        benchmarks[g_key] = {
            "label": g_lbl,
            "g_MW_m_s2": g_mw,
            "e_tot": e_tot,
            "e_N": e_N,
            "g_N_ext_m_s2": g_N_ext,
            "nu_eN": nu_eN,
            "nu_hat": nu_hat,
            "alpha_qumond": alpha_q,
            "gamma_qumond": gamma_q,
            "alpha_aqual": alpha_a,
            "alpha_aqual_quad_err": abs(alpha_a - alpha_a_quad),
            "gamma_aqual": gamma_a,
            "alpha_qumond_polar": nu_eN,
            "alpha_qumond_equatorial": nu_eN * (1.0 + 0.5 * nu_hat),
            "mu_etot": mu_e,
            "L_etot": L_e,
            "r_M_1p5Msun_AU": math.sqrt(G_SI * M_BIN_KG / A0_CANON) / AU_M,
            "cassini_Q2": q2,
        }

    canon = benchmarks["gMW_2p092"]
    s_grid = np.geomspace(200.0, 40000.0, 220)
    gN_grid, alpha_q_curve, _ = compute_qumond_profile(s_grid, canon["g_N_ext_m_s2"], A0_CANON, M_BIN_KG)
    alpha_iso_curve = nu_rar(gN_grid / A0_CANON)
    w_grid = np.sqrt(math.sqrt(6.0) * G_SI * M_BIN_KG / ((s_grid * AU_M) ** 3))
    S_grid = np.exp(-np.minimum((w_grid / OMEGA_STAR) ** 2, 100.0))
    alpha_tidal_curve = 1.0 + (alpha_q_curve - 1.0) * S_grid

    # Reference separation table
    ref_s = np.array([1000.0, 2000.0, 5000.0, 10000.0, 20000.0, 30000.0])
    _, a_ref_q, _ = compute_qumond_profile(ref_s, canon["g_N_ext_m_s2"], A0_CANON, M_BIN_KG)
    w_ref = np.sqrt(math.sqrt(6.0) * G_SI * M_BIN_KG / ((ref_s * AU_M) ** 3))
    S_ref = np.exp(-np.minimum((w_ref / OMEGA_STAR) ** 2, 100.0))
    a_ref_t = 1.0 + (a_ref_q - 1.0) * S_ref
    sep_table = []
    for i, sv in enumerate(ref_s):
        sep_table.append({
            "s_AU": float(sv),
            "alpha_qumond_unscr": float(a_ref_q[i]),
            "gamma_qumond_unscr": float(math.sqrt(a_ref_q[i])),
            "S_tidal": float(S_ref[i]),
            "alpha_tidal_scr": float(a_ref_t[i]),
            "gamma_tidal_scr": float(math.sqrt(a_ref_t[i])),
        })

    # Sample-weighted Gaia DR3 comparison for Banik+ (2024) [2-30 kAU, s^-1.6] and Chae (2023) [5-30 kAU, s^-1]
    s_samp = np.geomspace(2000.0, 30000.0, 300)
    _, a_samp_q, _ = compute_qumond_profile(s_samp, canon["g_N_ext_m_s2"], A0_CANON, M_BIN_KG)
    w_samp = np.sqrt(math.sqrt(6.0) * G_SI * M_BIN_KG / ((s_samp * AU_M) ** 3))
    a_samp_t = 1.0 + (a_samp_q - 1.0) * np.exp(-np.minimum((w_samp / OMEGA_STAR) ** 2, 100.0))
    w_banik = (s_samp / 1e3) ** (-1.6)
    d_asymp = canon["alpha_qumond"] - 1.0
    banik_alpha_unscr = float(np.trapezoid(((a_samp_q - 1.0) / d_asymp) * w_banik, s_samp) / np.trapezoid(w_banik, s_samp))
    banik_alpha_tidal = float(np.trapezoid(((a_samp_t - 1.0) / d_asymp) * w_banik, s_samp) / np.trapezoid(w_banik, s_samp))
    m_ch = s_samp >= 5000.0
    w_ch = 1.0 / s_samp[m_ch]
    chae_gamma_unscr = float(np.trapezoid(a_samp_q[m_ch] * w_ch, s_samp[m_ch]) / np.trapezoid(w_ch, s_samp[m_ch]))
    chae_gamma_tidal = float(np.trapezoid(a_samp_t[m_ch] * w_ch, s_samp[m_ch]) / np.trapezoid(w_ch, s_samp[m_ch]))

    # Empirical tensions (transparent dual audit)
    def z_asym(pred: float, obs: float, err_hi: float, err_lo: float) -> float:
        return (pred - obs) / (err_hi if pred >= obs else err_lo)

    empirical_audit = {
        "Chae2023_val": 1.43, "Chae2023_err": 0.06,
        "z_unscr_asymp_vs_Chae2023": z_asym(canon["alpha_qumond"], 1.43, 0.06, 0.06),
        "z_tidal_samp_vs_Chae2023": z_asym(chae_gamma_tidal, 1.43, 0.06, 0.06),
        "Chae2024b_val": 1.37, "Chae2024b_err_hi": math.hypot(0.10, 0.16), "Chae2024b_err_lo": math.hypot(0.09, 0.09),
        "z_unscr_asymp_vs_Chae2024b": z_asym(canon["alpha_qumond"], 1.37, math.hypot(0.10, 0.16), math.hypot(0.09, 0.09)),
        "Chae2025_trans_val": 1.34, "Chae2025_trans_err_hi": 0.10, "Chae2025_trans_err_lo": 0.08,
        "z_unscr_asymp_vs_Chae2025": z_asym(canon["alpha_qumond"], 1.34, 0.10, 0.08),
        "Banik2024_alpha_grav": -0.021, "Banik2024_err_hi": 0.065, "Banik2024_err_lo": 0.045,
        "Banik2024_sample_alpha_unscr": banik_alpha_unscr,
        "Banik2024_sample_alpha_tidal": banik_alpha_tidal,
        "z_unscr_samp_vs_Banik2024": z_asym(banik_alpha_unscr, -0.021, 0.065, 0.045),
        "z_tidal_samp_vs_Banik2024": z_asym(banik_alpha_tidal, -0.021, 0.065, 0.045),
        "Chae_sample_gamma_unscr": chae_gamma_unscr,
        "Chae_sample_gamma_tidal": chae_gamma_tidal,
        "Banik2024_rescaled_alpha": {
            "val": 1.0 + (-0.021) * d_asymp,
            "err_hi": 0.065 * d_asymp,
            "err_lo": 0.045 * d_asymp,
        },
    }

    # Gaia DR4 mass-scaling prediction
    R_scr_1 = ((math.sqrt(6.0) * G_SI * MSUN_KG / (OMEGA_STAR ** 2)) ** (1.0 / 3.0)) / AU_M
    R_scr_0p5 = R_scr_1 * (0.5 ** (1.0 / 3.0))
    R_scr_1p5 = R_scr_1 * (1.5 ** (1.0 / 3.0))
    R_scr_2p0 = R_scr_1 * (2.0 ** (1.0 / 3.0))
    gaia_dr4 = {
        "omega_star_s_m1": OMEGA_STAR,
        "R_scr_0p5Msun_AU": R_scr_0p5,
        "R_scr_1p0Msun_AU": R_scr_1,
        "R_scr_1p5Msun_AU": R_scr_1p5,
        "R_scr_2p0Msun_AU": R_scr_2p0,
        "ratio_2Msun_over_0p5Msun": R_scr_2p0 / R_scr_0p5,  # 4^(1/3) = 1.5874
        "ratio_acceleration_scaling": 2.0,                  # 4^(1/2) = 2.0000
    }

    # CDM enclosed mass bound at 20 kAU
    rho_dm_si = RHO_DM_MSUN_PC3 * MSUN_KG / (PC_M ** 3)
    m_dm_20k = ((4.0 / 3.0) * math.pi * ((20000.0 * AU_M) ** 3) * rho_dm_si) / MSUN_KG
    ratio_dm_20k = m_dm_20k / M_BIN_SOLAR
    cdm_bound = {
        "M_dm_20kAU_Msun": m_dm_20k,
        "M_dm_over_Mtot_20kAU": ratio_dm_20k,
        "deficit_factor_QUMOND": (canon["alpha_qumond"] - 1.0) / ratio_dm_20k,
    }

    # Galactic preservation check (e.g. R=2 kpc, v=150 km/s -> omega_tidal)
    g_gal_2kpc = ((150.0e3) ** 2) / (2.0 * KPC_M)
    w_gal_2kpc = math.sqrt(math.sqrt(2.0) * g_gal_2kpc / (2.0 * KPC_M))
    S_gal_2kpc = math.exp(-((w_gal_2kpc / OMEGA_STAR) ** 2))

    # Angular anisotropy curves
    th_deg = np.linspace(0.0, 180.0, 181)
    th_rad = np.radians(th_deg)
    a_th_q = canon["nu_eN"] * (1.0 + 0.5 * canon["nu_hat"] * (np.sin(th_rad) ** 2))
    a_th_a = 1.0 / (canon["mu_etot"] * np.sqrt(1.0 + canon["L_etot"] * (np.sin(th_rad) ** 2)))
    pde_check = verify_linearized_qumond_pde()

    out_data = {
        "meta": {
            "paper": "Branch 4 Paper 09: Gaia DR3 Wide Binaries, Galactic EFE, and Local Tidal Screening",
            "concept_doi": "10.5281/zenodo.24496118",
            "H0_canon_kms_Mpc": H0_CANON,
            "a0_canon_m_s2": A0_CANON,
            "omega_star_s_m1": OMEGA_STAR,
        },
        "canonical": canon,
        "g_mw_benchmarks": benchmarks,
        "separation_table": sep_table,
        "pde_check": pde_check,
        "empirical_audit": empirical_audit,
        "gaia_dr4_scaling": gaia_dr4,
        "cdm_bound": cdm_bound,
        "galactic_preservation_2kpc": {"omega_tidal_s_m1": w_gal_2kpc, "S_tidal": S_gal_2kpc},
    }
    curves = {
        "s_AU": s_grid.tolist(),
        "alpha_iso": alpha_iso_curve.tolist(),
        "alpha_qumond": alpha_q_curve.tolist(),
        "alpha_tidal": alpha_tidal_curve.tolist(),
        "theta_deg": th_deg.tolist(),
        "alpha_th_qumond": a_th_q.tolist(),
        "alpha_th_aqual": a_th_a.tolist(),
    }

    fig_path = Path(__file__).resolve().parents[1] / 'figures' / 'fig_p09_gaia_wide_binaries.png'
    make_figure(out_data, curves, fig_path)

    DATA_DIR.mkdir(parents=True, exist_ok=True)
    json_path = DATA_DIR / "results_p09_gaia_wide_binaries.json"
    json_path.write_text(json.dumps(out_data, indent=2), encoding="utf-8")

    # Helper to format scientific notation for LaTeX
    def sci_tex(val: float, digits: int = 2) -> str:
        s = f"{val:.{digits}e}"
        m, e = s.split("e")
        return f"{m}\\times 10^{{{int(e)}}}"

    macros = {
        "pNineAZero": f"{A0_CANON * 1e10:.5f}",
        "pNineGmwCanon": f"{G_MW_CANON * 1e10:.3f}",
        "pNineEtot": f"{canon['e_tot']:.3f}",
        "pNineENewt": f"{canon['e_N']:.4f}",
        "pNineNuEn": f"{canon['nu_eN']:.4f}",
        "pNineNuHat": f"{canon['nu_hat']:.4f}",
        "pNineAlphaQumond": f"{canon['alpha_qumond']:.4f}",
        "pNineGammaQumond": f"{canon['gamma_qumond']:.4f}",
        "pNineAlphaAqual": f"{canon['alpha_aqual']:.4f}",
        "pNineGammaAqual": f"{canon['gamma_aqual']:.4f}",
        "pNineAlphaQumLo": f"{benchmarks['gMW_2p00']['alpha_qumond']:.4f}",
        "pNineAlphaQumHi": f"{benchmarks['gMW_2p14']['alpha_qumond']:.4f}",
        "pNineRMOneFive": f"{canon['r_M_1p5Msun_AU'] / 1e3:.2f}",
        "pNinePdeErr": sci_tex(pde_check["max_rel_err"], 2),
        "pNineQTwoUnscr": sci_tex(canon["cassini_Q2"]["Q2_unscreened_s_m2"], 2),
        "pNineQTwoUnscrSig": f"{canon['cassini_Q2']['z_unscreened_sigma']:+.2f}",
        "pNineQTwoTidal": sci_tex(canon["cassini_Q2"]["Q2_tidal_screened_s_m2"], 1),
        "pNineQTwoTidalSig": f"{canon['cassini_Q2']['z_tidal_screened_sigma']:+.2f}",
        "pNineOmegaStar": sci_tex(OMEGA_STAR, 1),
        "pNineRScrOne": f"{R_scr_1 / 1e3:.2f}",
        "pNineRScrHalf": f"{R_scr_0p5 / 1e3:.2f}",
        "pNineRScrTwo": f"{R_scr_2p0 / 1e3:.2f}",
        "pNineRScrRatio": f"{gaia_dr4['ratio_2Msun_over_0p5Msun']:.4f}",
        "pNineZUnscrChae": f"{empirical_audit['z_unscr_asymp_vs_Chae2023']:+.2f}",
        "pNineZUnscrChaeTwoFour": f"{empirical_audit['z_unscr_asymp_vs_Chae2024b']:+.2f}",
        "pNineBanikAlphaTidal": f"{banik_alpha_tidal:.3f}",
        "pNineZTidalBanik": f"{empirical_audit['z_tidal_samp_vs_Banik2024']:+.2f}",
        "pNineChaeGammaTidal": f"{chae_gamma_tidal:.3f}",
        "pNineZTidalChae": f"{empirical_audit['z_tidal_samp_vs_Chae2023']:+.2f}",
        "pNineCdmRatio": sci_tex(ratio_dm_20k, 2),
        "pNineCdmDeficit": f"{cdm_bound['deficit_factor_QUMOND']:.0f}",
        "pNineGalSTidal": f"{S_gal_2kpc:.5f}",
    }

    tex_lines = ["% Auto-generated by verify_p09_gaia_wide_binaries.py -- DO NOT EDIT BY HAND"]
    for k, v in macros.items():
        tex_lines.append(f"\\newcommand{{\\{k}}}{{\\ensuremath{{{v}}}}}")
    num_path = ROOT_EN / "numbers_p09_gaia_wide_binaries.tex"
    num_path.write_text("\n".join(tex_lines) + "\n", encoding="utf-8")

    print(f"Wrote {json_path}")
    print(f"Wrote {num_path} ({len(macros)} macros)")
    print(f"Wrote {fig_path}")
    print(f"Canonical: e_tot={canon['e_tot']:.3f}, e_N={canon['e_N']:.4f}, alpha_QUMOND={canon['alpha_qumond']:.4f}, "
          f"Q2_unscr={canon['cassini_Q2']['z_unscreened_sigma']:+.2f}s -> Q2_tidal={canon['cassini_Q2']['z_tidal_screened_sigma']:+.2f}s, "
          f"R_scr(1Msun)={R_scr_1/1e3:.2f} kAU, Banik_tidal={banik_alpha_tidal:.3f} ({empirical_audit['z_tidal_samp_vs_Banik2024']:+.2f}s)")


if __name__ == "__main__":
    main()
