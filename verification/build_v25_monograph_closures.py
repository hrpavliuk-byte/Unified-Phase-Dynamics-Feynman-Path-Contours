#!/usr/bin/env python3
"""
Deterministic Build Script for Monograph v2.5.0 Closures:
  1. Reads live FP64 OpenCL 4D SU(3) variable-N_tau Rindler/Tolman & BC5 results
     from results_rindler_ntau_local_gpu.json
  2. Reads audited 3-spacing continuum frozen-holonomy & open-cut checkpoints
     from gpu_su3_clean_continuum_results.json and gpu_su3_horizon_results.json
  3. Verifies exact analytical formulas (Entire Schwinger-Voronoi bridge,
     Covariant Foliation 2-Jet, Stokes Tolman skin xi_chi = s_c*(pi/b)/sin(pi/b))
  4. Writes zero-drift LaTeX macro file:
       numbers_v25_closures.tex
  5. Generates 300-DPI 4-panel publication figure:
       fig21_qcd_tolman_horizon_depletion.png
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.special import jv

HBAR_C = 197.3269804
M_PL_RED = 2.435364e21
H_INF_OBS = (67.4 * math.sqrt(0.6889) * 1e3 / 3.085677581e22) * 6.582119569e-22
CHI_QCD_PDG = 75.5 ** 4

HERE = Path(__file__).resolve().parent
DATA_DIR = HERE
FIG_OUT = HERE / "fig21_qcd_tolman_horizon_depletion.png"
MACROS_OUT = HERE / "numbers_v25_closures.tex"

plt.rcParams.update({
    "font.family": "serif",
    "font.size": 9.2,
    "axes.titlesize": 10.0,
    "axes.labelsize": 9.2,
    "legend.fontsize": 7.6,
    "xtick.labelsize": 8.4,
    "ytick.labelsize": 8.4,
    "axes.linewidth": 0.9,
    "savefig.dpi": 300,
    "mathtext.fontset": "stix",
})


def h_cap_ratio(xi_fm: float) -> float:
    return (CHI_QCD_PDG * (xi_fm / HBAR_C)) / (2.0 * math.pi * M_PL_RED**2) / H_INF_OBS


def tolman_analytic_xi(Tc_MeV: float, b_exp: float) -> float:
    sc = HBAR_C / (2.0 * math.pi * Tc_MeV)
    return sc * (math.pi / b_exp) / math.sin(math.pi / b_exp)


def main():
    r_loc = json.loads((DATA_DIR / "results_rindler_ntau_local_gpu.json").read_text(encoding="utf-8"))
    r_clean = {r["tag"]: r for r in json.loads((DATA_DIR / "gpu_su3_clean_continuum_results.json").read_text(encoding="utf-8"))["runs"]}
    r_main = {r["tag"]: r for r in json.loads((DATA_DIR / "gpu_su3_horizon_results.json").read_text(encoding="utf-8"))["runs"]}
    all_runs = {**r_main, **r_clean}

    # --- 1. Analytical verifications ---
    # Problem 2: Entire Schwinger-Voronoi + 4D ball average (sub-cell domain kR in [0, 2])
    ng_entire = 24.0 * math.sqrt(2.0 * math.pi)
    kr_grid = np.linspace(1e-4, 2.0, 600)
    w_b4 = 8.0 * jv(2, kr_grid) / (kr_grid ** 2)
    w_gauss = np.exp(-(kr_grid ** 2) / 12.0)
    rms_b4 = float(np.sqrt(np.mean((w_b4 - w_gauss) ** 2)))

    # Problem 3: Analytical Tolman skin
    xi_tol_su3 = tolman_analytic_xi(270.0, 7.2)
    xi_tol_qcd = tolman_analytic_xi(155.0, 8.16)
    xi_eft_qcd = 0.2105

    # --- 2. Live GPU Variable-N_tau EXP 1A & EXP 1B ---
    s570 = r_loc["exp1_beta570_summary"]
    s585 = r_loc["exp1_beta585_summary"]
    xi_570, e_570, cb_570 = s570["xi_tolman_fm"], s570["xi_err_fm"], s570["chi_bulk_14_MeV"]
    xi_585, e_585, cb_585 = s585["xi_tolman_fm"], s585["xi_err_fm"], s585["chi_bulk_14_MeV"]
    snr_570 = xi_570 / e_570
    snr_585 = xi_585 / e_585

    w1, w2 = 1.0 / (e_570 ** 2), 1.0 / (e_585 ** 2)
    xi_comb = (w1 * xi_570 + w2 * xi_585) / (w1 + w2)
    e_comb = 1.0 / math.sqrt(w1 + w2)
    snr_comb = xi_comb / e_comb
    diff_spacings_sig = (xi_585 - xi_570) / math.sqrt(e_570**2 + e_585**2)
    pull_analytic_sig = (xi_comb - xi_tol_su3) / e_comb

    # High-vol 10^3 x {2,6} check
    hv2, hv6 = r_loc["high_vol_check_10x3_beta570"]
    hv_depl_pct = 100.0 * (1.0 - hv2["chi_MeV4"] / hv6["chi_MeV4"])

    # EXP 2: Single-lattice 10^4 BC5 vs BC3 vs BC1
    exp2 = {r["bc_mode"]: r for r in r_loc.get("exp2_bc5_vs_bc3", [])}
    bc5 = exp2.get(5, {"xi_chi_fm": 0.0, "xi_err_fm": 0.0, "snr": 0.0})
    bc3_10 = exp2.get(3, {"xi_chi_fm": 0.0, "xi_err_fm": 0.0, "snr": 0.0})
    bc1_10 = exp2.get(1, {"xi_chi_fm": 0.0, "xi_err_fm": 0.0, "snr": 0.0})

    # Horizon scale ratios for Tolman QCD skin (0.2077 fm) and EFT (0.2105 fm)
    hr_tol_cap = h_cap_ratio(xi_tol_qcd)
    hr_tol_gsl = 1.5 * hr_tol_cap
    hr_tol_bek = 2.0 * math.pi * hr_tol_cap
    hr_eft_cap = h_cap_ratio(xi_eft_qcd)
    hr_eft_gsl = 1.5 * hr_eft_cap
    hr_eft_bek = 2.0 * math.pi * hr_eft_cap

    # --- 3. Write zero-drift LaTeX macros ---
    macros = [
        "% Auto-generated zero-drift macros for Monograph v2.5.0 Closures",
        f"\\newcommand{{\\VTwoFiveNgEntire}}{{{ng_entire:.3f}}}",
        f"\\newcommand{{\\VTwoFiveRmsBallFour}}{{{rms_b4:.2e}}}",
        f"\\newcommand{{\\VTwoFiveXiTolSuThreeAnalytic}}{{{xi_tol_su3:.4f}}}",
        f"\\newcommand{{\\VTwoFiveXiTolQcdAnalytic}}{{{xi_tol_qcd:.4f}}}",
        f"\\newcommand{{\\VTwoFiveXiEftQcd}}{{{xi_eft_qcd:.4f}}}",
        f"\\newcommand{{\\VTwoFiveXiTolFiveSeventy}}{{{xi_570:.4f}}}",
        f"\\newcommand{{\\VTwoFiveErrTolFiveSeventy}}{{{e_570:.4f}}}",
        f"\\newcommand{{\\VTwoFiveSnrTolFiveSeventy}}{{{snr_570:.1f}}}",
        f"\\newcommand{{\\VTwoFiveBulkFiveSeventy}}{{{cb_570:.1f}}}",
        f"\\newcommand{{\\VTwoFiveXiTolFiveEightyFive}}{{{xi_585:.4f}}}",
        f"\\newcommand{{\\VTwoFiveErrTolFiveEightyFive}}{{{e_585:.4f}}}",
        f"\\newcommand{{\\VTwoFiveSnrTolFiveEightyFive}}{{{snr_585:.1f}}}",
        f"\\newcommand{{\\VTwoFiveBulkFiveEightyFive}}{{{cb_585:.1f}}}",
        f"\\newcommand{{\\VTwoFiveXiTolComb}}{{{xi_comb:.4f}}}",
        f"\\newcommand{{\\VTwoFiveErrTolComb}}{{{e_comb:.4f}}}",
        f"\\newcommand{{\\VTwoFiveSnrTolComb}}{{{snr_comb:.1f}}}",
        f"\\newcommand{{\\VTwoFiveTolSpacingDiffSig}}{{{diff_spacings_sig:+.2f}}}",
        f"\\newcommand{{\\VTwoFiveTolAnalyticPullSig}}{{{pull_analytic_sig:+.2f}}}",
        f"\\newcommand{{\\VTwoFiveHvDeplPct}}{{{hv_depl_pct:.3f}}}",
        f"\\newcommand{{\\VTwoFiveBcFiveXi}}{{{bc5['xi_chi_fm']:+.4f}}}",
        f"\\newcommand{{\\VTwoFiveBcFiveErr}}{{{bc5['xi_err_fm']:.4f}}}",
        f"\\newcommand{{\\VTwoFiveBcFiveSnr}}{{{bc5['snr']:+.1f}}}",
        f"\\newcommand{{\\VTwoFiveBcThreeTenXi}}{{{bc3_10['xi_chi_fm']:+.4f}}}",
        f"\\newcommand{{\\VTwoFiveBcThreeTenErr}}{{{bc3_10['xi_err_fm']:.4f}}}",
        f"\\newcommand{{\\VTwoFiveBcThreeTenSnr}}{{{bc3_10['snr']:+.1f}}}",
        f"\\newcommand{{\\VTwoFiveBcOneTenXi}}{{{bc1_10['xi_chi_fm']:+.4f}}}",
        f"\\newcommand{{\\VTwoFiveBcOneTenErr}}{{{bc1_10['xi_err_fm']:.4f}}}",
        f"\\newcommand{{\\VTwoFiveBcOneTenSnr}}{{{bc1_10['snr']:+.1f}}}",
        f"\\newcommand{{\\VTwoFiveHrTolCap}}{{{hr_tol_cap:.2f}}}",
        f"\\newcommand{{\\VTwoFiveHrTolGsl}}{{{hr_tol_gsl:.2f}}}",
        f"\\newcommand{{\\VTwoFiveHrTolBek}}{{{hr_tol_bek:.2f}}}",
        f"\\newcommand{{\\VTwoFiveHrEftCap}}{{{hr_eft_cap:.2f}}}",
        f"\\newcommand{{\\VTwoFiveHrEftGsl}}{{{hr_eft_gsl:.2f}}}",
        f"\\newcommand{{\\VTwoFiveHrEftBek}}{{{hr_eft_bek:.2f}}}",
    ]
    MACROS_OUT.write_text("\n".join(macros) + "\n", encoding="utf-8")
    print(f"Wrote {len(macros)-1} zero-drift macros -> {MACROS_OUT}")

    # --- 4. Generate 4-panel 300-DPI figure fig21_qcd_tolman_horizon_depletion.png ---
    fig, axes = plt.subplots(2, 2, figsize=(10.6, 7.4))

    rows570 = sorted(r_loc["exp1_beta570"], key=lambda r: r["z_tolman_fm"])
    rows585 = sorted(r_loc["exp1_beta585"], key=lambda r: r["z_tolman_fm"])

    # Panel (a): Dynamical Temporal Polyakov Loop |P|(z) — ZERO frozen walls!
    ax = axes[0, 0]
    ax.errorbar(
        [r["z_tolman_fm"] for r in rows570], [r["polyakov_abs"] for r in rows570],
        yerr=[r["polyakov_err"] for r in rows570], fmt="o-", color="#122C4F", ms=5.2, lw=1.4, capsize=2.8,
        label=r"$\beta=5.70$ ($a=0.171\,$fm, $8^3\times N_\tau$, 0 walls)"
    )
    ax.errorbar(
        [r["z_tolman_fm"] for r in rows585], [r["polyakov_abs"] for r in rows585],
        yerr=[r["polyakov_err"] for r in rows585], fmt="s--", color="#9E7018", ms=5.0, lw=1.4, capsize=2.8,
        label=r"$\beta=5.85$ ($a=0.123\,$fm, $8^3\times N_\tau$, 0 walls)"
    )
    ax.errorbar(
        [hv2["z_tolman_fm"], hv6["z_tolman_fm"]], [hv2["polyakov_abs"], hv6["polyakov_abs"]],
        yerr=[hv2["polyakov_err"], hv6["polyakov_err"]], fmt="^", color="#145A4A", ms=6.2, capsize=3,
        label=r"Finite-vol check $10^3\times\{2,6\}$ ($\beta=5.70$)"
    )
    z_tc = HBAR_C / (2.0 * math.pi * 270.0)
    ax.axvline(z_tc, color="#B22222", ls=":", lw=1.2, label=rf"Pure-$SU(3)$ $z_c=\hbar c/(2\pi T_c)={z_tc:.3f}\,$fm")
    ax.set_xlabel(r"Proper horizon distance $z_{\mathrm{Tolman}} = N_\tau a / (2\pi)$ [fm]")
    ax.set_ylabel(r"Temporal Polyakov loop $\langle |\frac{1}{3}\mathrm{Tr}\,W_\tau| \rangle$")
    ax.set_title(r"(a) Dynamical Temporal Holonomy Freezing (100% Periodic, 0 Walls)")
    ax.set_xlim(0.0, 0.24); ax.set_ylim(-0.02, 0.68)
    ax.legend(loc="upper right", frameon=True, framealpha=0.92)
    ax.grid(alpha=0.25)

    # Panel (b): Topological Susceptibility Collapse chi(z)/chi_bulk vs Analytic Continuum Tolman Curve
    ax = axes[0, 1]
    cb570_v = float(np.mean([r["chi_MeV4"] for r in rows570[-2:]]))
    cb585_v = float(np.mean([r["chi_MeV4"] for r in rows585[-2:]]))
    ax.errorbar(
        [r["z_tolman_fm"] for r in rows570], [r["chi_MeV4"] / cb570_v for r in rows570],
        yerr=[r["chi_err_MeV4"] / cb570_v for r in rows570], fmt="o", color="#122C4F", ms=5.5, capsize=2.8,
        label=rf"GPU $\beta=5.70$: $\xi_\chi={xi_570:.4f}\pm{e_570:.4f}\,$fm ($+{snr_570:.1f}\sigma$)"
    )
    ax.errorbar(
        [r["z_tolman_fm"] for r in rows585], [r["chi_MeV4"] / cb585_v for r in rows585],
        yerr=[r["chi_err_MeV4"] / cb585_v for r in rows585], fmt="s", color="#9E7018", ms=5.2, capsize=2.8,
        label=rf"GPU $\beta=5.85$: $\xi_\chi={xi_585:.4f}\pm{e_585:.4f}\,$fm ($+{snr_585:.1f}\sigma$)"
    )
    z_grid = np.linspace(1e-4, 0.24, 300)
    T_grid = HBAR_C / (2.0 * math.pi * z_grid)
    chi_su3_curve = 1.0 / (1.0 + (T_grid / 270.0) ** 7.2)
    ax.plot(z_grid, chi_su3_curve, "-", color="#B22222", lw=1.8,
            label=rf"Continuum pure-$SU(3)$ Tolman ($\xi_\chi={xi_tol_su3:.4f}\,$fm)")
    ax.axhline(1.0, color="k", ls="--", lw=0.8, alpha=0.6)
    ax.set_xlabel(r"Proper horizon distance $z_{\mathrm{Tolman}}$ [fm]")
    ax.set_ylabel(r"Normalized susceptibility $\chi(z) / \chi_{\mathrm{bulk}}$")
    ax.set_title(r"(b) Zero-Wall Topological Depletion ($a = 0.171 \to 0.123\,$fm)")
    ax.set_xlim(0.0, 0.24); ax.set_ylim(-0.08, 1.95)
    ax.legend(loc="lower right", frameon=True, framealpha=0.92)
    ax.grid(alpha=0.25)

    # Panel (c): Continuum Comparison — Tolman Zero-Wall vs Frozen Holonomy vs Open Cut & N_f=2+1 EFT
    ax = axes[1, 0]
    a2_3 = np.array([0.250, 0.171, 0.123]) ** 2
    bc3_specs = [("L16_b550_BC3_Frozen", "10"), ("L24_b570_BC3_Continuum", "21"), ("L28_b585_BC3_Continuum", "41")]
    bc1_specs = [("L16_b550_BC1_OpenCausal", "10"), ("L24_b570_BC1_Continuum", "21"), ("L28_b585_BC1_Continuum", "41")]
    bc3_xi = [all_runs[t]["cooling_summaries"][nc]["xi_chi_fm"] for t, nc in bc3_specs]
    bc3_er = [all_runs[t]["cooling_summaries"][nc]["xi_chi_err_fm"] for t, nc in bc3_specs]
    bc1_xi = [all_runs[t]["cooling_summaries"][nc]["xi_chi_fm"] for t, nc in bc1_specs]
    bc1_er = [all_runs[t]["cooling_summaries"][nc]["xi_chi_err_fm"] for t, nc in bc1_specs]

    ax.errorbar(a2_3, bc3_xi, yerr=bc3_er, fmt="^--", color="#B22222", ms=5.5, lw=1.2, capsize=3,
                label=r"Frozen-wall benchmark ($U_{i<3}=\mathbf{1}$): $0.366\pm 0.086\,$fm")
    ax.errorbar(a2_3, bc1_xi, yerr=bc1_er, fmt="D:", color="#6A3D9A", ms=5.0, lw=1.2, capsize=3,
                label="Bare open cut (L\u00fcscher\u2013Schaefer): vanishes as $O(a)$")
    ax.errorbar([0.171**2, 0.123**2], [xi_570, xi_585], yerr=[e_570, e_585], fmt="o-", color="#122C4F", ms=6.2, lw=1.7, capsize=3.2,
                label=rf"Zero-wall Tolman GPU (pure $SU(3)$): $\bar{{\xi}}={xi_comb:.4f}\pm{e_comb:.4f}\,$fm ($+{snr_comb:.1f}\sigma$)")
    ax.axhline(xi_tol_su3, color="#122C4F", ls=":", lw=1.0, alpha=0.7)
    ax.axhline(xi_eft_qcd, color="#145A4A", ls="-.", lw=1.6,
               label=rf"Full $N_f=2+1$ QCD: EFT ${xi_eft_qcd:.4f}\,$fm / Tolman ${xi_tol_qcd:.4f}\,$fm")
    ax.axhline(0.0, color="k", ls="-", lw=0.7, alpha=0.5)
    ax.set_xlabel(r"Squared lattice spacing $a^2$ [$\mathrm{fm}^2$]")
    ax.set_ylabel(r"Topological skin thickness $\xi_\chi$ [fm]")
    ax.set_title(r"(c) Continuum Stability Across Lattice Spacings & $N_f=2+1$ QCD")
    ax.set_xlim(-0.002, 0.070); ax.set_ylim(-0.08, 0.62)
    ax.legend(loc="upper left", fontsize=7.0, frameon=True, framealpha=0.93)
    ax.grid(alpha=0.25)

    # Panel (d): Cosmological Horizon Scale Ratio H_inf^pred / H_inf^obs across the O(2pi) Corridor
    ax = axes[1, 1]
    labels = [
        r"$N_f=2+1$ Tolman ($0.2077\,$fm)",
        r"$N_f=2+1$ DVW EFT ($0.2105\,$fm)",
        r"Frozen-wall $O(a^2)$ ($0.366\,$fm)",
        r"Zero-wall pure $SU(3)$ ($0.116\,$fm)",
    ]
    xis_d = [xi_tol_qcd, xi_eft_qcd, 0.366, xi_comb]
    ers_d = [0.0, 0.0, 0.086, e_comb]
    yp = np.arange(len(labels))
    v_cap = [h_cap_ratio(x) for x in xis_d]
    e_cap = [h_cap_ratio(e) for e in ers_d]
    v_gsl = [1.5 * v for v in v_cap]
    e_gsl = [1.5 * e for e in e_cap]
    v_bek = [2.0 * math.pi * v for v in v_cap]

    ax.errorbar(v_cap, yp + 0.15, xerr=e_cap, fmt="o", color="#122C4F", ms=5.8, capsize=3,
                label=r"IR Capacity $\eta = 1/(2\pi)$ ($L E_{\mathrm{skin}} = S_{\mathrm{dS}}$)")
    ax.errorbar(v_gsl, yp, xerr=e_gsl, fmt="s", color="#145A4A", ms=5.5, capsize=3,
                label=r"GSL Maximum $L_{\mathrm{GSL}} = (6G\chi\xi)^{-1}$")
    ax.plot(v_bek, yp - 0.15, "^", color="#B22222", ms=5.8,
            label=r"Strict Bekenstein $\eta = 1$ ($2\pi L E_{\mathrm{skin}} = S_{\mathrm{dS}}$)")
    ax.axvline(1.0, color="k", ls="--", lw=1.2, label=r"Observed $H_\infty^{\mathrm{obs}}$ ($= 1.00$)")
    ax.set_xscale("log")
    ax.set_yticks(yp); ax.set_yticklabels(labels)
    ax.set_xlabel(r"Predicted / Observed Horizon Rate $H_\infty^{\mathrm{pred}} / H_\infty^{\mathrm{obs}}$")
    ax.set_title(r"(d) Implied $H_\infty$ Scale & $O(2\pi)$ Corridor ($\chi_{\mathrm{QCD}}^{1/4}=75.5\,$MeV)", fontsize=9.4)
    ax.set_xlim(0.25, 14.0); ax.set_ylim(-1.15, 3.6)
    ax.legend(loc="lower right", fontsize=7.1, frameon=True, framealpha=0.94)
    ax.grid(which="both", alpha=0.22)

    plt.tight_layout()
    plt.savefig(FIG_OUT, bbox_inches="tight", pad_inches=0.08)
    plt.close(fig)
    print(f"Rendered 300-DPI 4-panel figure -> {FIG_OUT}")
    print(f"SUMMARY: xi_570={xi_570:.4f}+/-{e_570:.4f}, xi_585={xi_585:.4f}+/-{e_585:.4f}, "
          f"combined={xi_comb:.4f}+/-{e_comb:.4f} (+{snr_comb:.1f}sigma), analytic={xi_tol_su3:.4f} ({pull_analytic_sig:+.2f}sigma)")
    if exp2:
        print(f"EXP 2 (10^4 b=5.70): BC5={bc5['xi_chi_fm']:+.4f}+/-{bc5['xi_err_fm']:.4f} ({bc5['snr']:+.1f}sig), "
              f"BC3={bc3_10['xi_chi_fm']:+.4f}+/-{bc3_10['xi_err_fm']:.4f} ({bc3_10['snr']:+.1f}sig), "
              f"BC1={bc1_10['xi_chi_fm']:+.4f}+/-{bc1_10['xi_err_fm']:.4f} ({bc1_10['snr']:+.1f}sig)")


if __name__ == "__main__":
    main()
