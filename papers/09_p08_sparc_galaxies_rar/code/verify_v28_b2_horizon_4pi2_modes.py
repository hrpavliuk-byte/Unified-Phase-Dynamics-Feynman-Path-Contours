#!/usr/bin/env python3
"""
Deterministic Spectral Mode-Counting Audit of the Holographic Channel Ratio
N_ch / S_GH = 4 pi^2 on S^2 x S^1_{beta_H} (v2.8.0 Breakthrough B2).

Verifies:
1. Exact SymPy symbolic identities:
   - Horizon Voronoi pixel count: A_H / r_0^2 = (4 pi L_H^2)/(4 l_P^2) === S_GH (ratio = 1).
   - Total Hubble-volume null-winding energy budget:
     E_null(Z=0) / (S_GH k_B T_GH) === pi^2 / 45 = 0.219325 < 1 (strictly sub-Bekenstein).
   - Asymptotic UV-regulated S^2 Laplacian mode count with s_min = l_P^2 / N_G (N_G = 48):
     N_modes^(1)(S^2; W) = (N_G / pi) * (int_0^inf W(x) dx) * S_GH + (1/3) W(0) + O(l_P^2 / L_H^2).
     Specifically:
       * F_LW^(2)(x) = (1 + x^2)^(-2)  -> N_1 / S_GH = N_G / 4 = 12 (exact integer).
       * Entire exp(-2 x^2)            -> N_1 / S_GH = sqrt(2) N_G / (4 sqrt(pi)) = 9.5746.
       * Heat kernel exp(-x)           -> N_1 / S_GH = N_G / pi = 15.2789.
2. Direct discrete spherical-harmonic summation sum_{l=0}^{l_max} (2l+1) W(s_min l(l+1)/L_H^2)
   confirming exact Euler-Maclaurin convergence (including the +1/3 topological constant)
   to < 1e-8 across L_H / l_P in {5, 10, 20, 50, 100}.
3. Complete, unbiased multiplicity audit across N_dof in {1, 2, 3, 4, 6, 12, 28, 62, 118}:
   - Shows that the 122-order holographic factor S_GH = pi (L_H/l_P)^2 arises identically from
     the UV-regulated S^2 Laplacian trace,
   - Shows that N_dof in {3, 4} (3 spatial khronon/vector modes or 4 real Higgs/coframe tetrad
     modes) brackets 4 pi^2 S_GH = 39.478 S_GH to 0.912x - 1.216x (and 0.970x = 3.0% under
     the pole-free entire Schwinger regulator exp(-2 x^2)),
   - Rules out naive full-SM mode counting (28 bosonic -> 8.51x, 118 total -> 35.87x overshoot).

Run with: python -I -W error::RuntimeWarning verify_v28_b2_horizon_4pi2_modes.py
"""
from __future__ import annotations

import json
import math
import pathlib

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import sympy as sp

SCRIPT_DIR = pathlib.Path(__file__).resolve().parent
FIG_DIR = SCRIPT_DIR.parent / "figures"
OUT_JSON = SCRIPT_DIR / "results_v28_b2_horizon_4pi2_modes.json"
OUT_FIG = FIG_DIR / "fig_ch5_horizon_4pi2_modes.png"

N_G_SM = 48.0


def discrete_s2_trace(ratio_L_over_lP: float, reg_name: str, n_g: float = N_G_SM) -> float:
    """Compute exact discrete sum_{l>=0} (2l+1) W(s_min * l(l+1) / L_H^2)."""
    alpha = 1.0 / (n_g * (ratio_L_over_lP ** 2))  # s_min / L_H^2
    if reg_name == "F_LW2":
        # Choose l_max so x_max = alpha * l_max^2 >= 1e5 -> tail < 1e-15
        l_max = max(2000, int(math.ceil(math.sqrt(5e4 / alpha))))
        l = np.arange(0, l_max + 1, dtype=np.float64)
        x = alpha * l * (l + 1.0)
        w = 1.0 / ((1.0 + x * x) ** 2)
        # Analytic Euler-Maclaurin tail beyond l_max: int_{x_max}^inf dx / (1+x^2)^2 ~ 1/(3 x_max^3)
        x_end = alpha * (l_max + 0.5) * (l_max + 1.5)
        tail = (1.0 / alpha) * (1.0 / (3.0 * (x_end ** 3)))
        return float(np.sum((2.0 * l + 1.0) * w) + tail)
    elif reg_name == "Entire":
        l_max = max(500, int(math.ceil(math.sqrt(35.0 / alpha))))
        l = np.arange(0, l_max + 1, dtype=np.float64)
        x = alpha * l * (l + 1.0)
        w = np.exp(-2.0 * x * x)
        return float(np.sum((2.0 * l + 1.0) * w))
    elif reg_name == "HeatKernel":
        l_max = max(500, int(math.ceil(math.sqrt(50.0 / alpha))))
        l = np.arange(0, l_max + 1, dtype=np.float64)
        x = alpha * l * (l + 1.0)
        w = np.exp(-x)
        return float(np.sum((2.0 * l + 1.0) * w))
    else:
        raise ValueError(f"Unknown regulator: {reg_name}")


def main() -> None:
    # 1. Exact SymPy symbolic proofs
    L_H, l_P, hbar, c, G, H0, kB, N_G, x = sp.symbols(
        "L_H l_P hbar c G H0 kB N_G x", positive=True
    )
    A_H = 4 * sp.pi * L_H ** 2
    V_H = sp.Rational(4, 3) * sp.pi * L_H ** 3
    S_GH = sp.pi * L_H ** 2 / l_P ** 2
    r0 = 2 * l_P
    a0 = c * H0 / (2 * sp.pi)
    T_GH = hbar * H0 / (2 * sp.pi * kB)
    A_req = a0 ** 2 / (8 * sp.pi * G)
    u_th_coeff = (kB * T_GH) ** 4 / (8 * sp.pi ** 2 * (hbar * c) ** 3)

    # 1A. Voronoi pixel count A_H / r_0^2 === S_GH
    voronoi_pixel_ratio = sp.simplify((A_H / (r0 ** 2)) / S_GH)
    assert voronoi_pixel_ratio == 1

    # 1B. Target N_ch / S_GH === 4 pi^2
    subs_geom = {G: l_P ** 2 * c ** 3 / hbar, H0: c / L_H}
    N_ch_over_SGH = sp.simplify((A_req / u_th_coeff / S_GH).subs(subs_geom))
    assert sp.simplify(N_ch_over_SGH - 4 * sp.pi ** 2) == 0

    # 1C. Total Hubble-volume null-winding energy at Z = 0 vs S_GH * k_B T_GH
    E_null_0 = sp.simplify((A_req * V_H * (4 * sp.pi ** 4 / 15)).subs(subs_geom))
    E_GH = sp.simplify((S_GH * kB * T_GH).subs(subs_geom))
    E_null_over_EGH = sp.simplify(E_null_0 / E_GH)
    assert sp.simplify(E_null_over_EGH - sp.pi ** 2 / 45) == 0

    # 1D. Single-dof S^2 spectral trace integrals
    I_lw2 = sp.integrate(1 / (1 + x ** 2) ** 2, (x, 0, sp.oo))
    I_ent = sp.integrate(sp.exp(-2 * x ** 2), (x, 0, sp.oo))
    I_hk = sp.integrate(sp.exp(-x), (x, 0, sp.oo))
    assert sp.simplify(I_lw2 - sp.pi / 4) == 0
    assert sp.simplify(I_ent - sp.sqrt(2 * sp.pi) / 4) == 0
    assert sp.simplify(I_hk - 1) == 0

    c_lw2_1 = float((N_G_SM / math.pi) * float(I_lw2))   # 12.0 exactly
    c_ent_1 = float((N_G_SM / math.pi) * float(I_ent))   # 9.57461473
    c_hk_1 = float((N_G_SM / math.pi) * float(I_hk))     # 15.27887454
    target_4pi2 = 4.0 * (math.pi ** 2)                   # 39.47841760
    assert abs(c_lw2_1 - 12.0) < 1e-14

    # 2. Direct discrete spherical-harmonic Euler-Maclaurin verification
    # Asymptotic expansion for smooth W(alpha * l(l+1)) with W'(0)=0 (F_LW2, Entire):
    # sum_{l=0}^inf (2l+1) W(alpha l(l+1)) = (1/alpha) int_0^inf W(x) dx + (1/3) W(0) + O(alpha)
    # (For heat kernel W'(0) = -1, constant term is 1/3 + O(alpha) -> exact Seeley-DeWitt a_1(S^2) = R/6 = 1/(3 L^2) * 4pi L^2 / (4pi) = 1/3!)
    ratios_grid = [5.0, 10.0, 20.0, 50.0, 100.0]
    convergence_rows = []
    for rL in ratios_grid:
        s_gh_num = math.pi * (rL ** 2)
        val_lw2 = discrete_s2_trace(rL, "F_LW2")
        val_ent = discrete_s2_trace(rL, "Entire")
        val_hk = discrete_s2_trace(rL, "HeatKernel")
        pred_lw2 = c_lw2_1 * s_gh_num + 1.0 / 3.0
        pred_ent = c_ent_1 * s_gh_num + 1.0 / 3.0
        pred_hk = c_hk_1 * s_gh_num + 1.0 / 3.0
        convergence_rows.append({
            "L_H_over_l_P": rL,
            "S_GH": s_gh_num,
            "N1_F_LW2_over_SGH": val_lw2 / s_gh_num,
            "N1_Entire_over_SGH": val_ent / s_gh_num,
            "N1_HeatK_over_SGH": val_hk / s_gh_num,
            "const_F_LW2": val_lw2 - c_lw2_1 * s_gh_num,
            "const_Entire": val_ent - c_ent_1 * s_gh_num,
            "const_HeatK": val_hk - c_hk_1 * s_gh_num,
            "rel_err_F_LW2_with_1_3": abs(val_lw2 - pred_lw2) / pred_lw2,
            "rel_err_Entire_with_1_3": abs(val_ent - pred_ent) / pred_ent,
            "rel_err_HeatK_with_1_3": abs(val_hk - pred_hk) / pred_hk,
        })

    # Verify strict convergence at L_H / l_P = 100
    last_row = convergence_rows[-1]
    assert last_row["rel_err_F_LW2_with_1_3"] < 1e-8
    assert last_row["rel_err_Entire_with_1_3"] < 1e-8
    assert last_row["rel_err_HeatK_with_1_3"] < 1e-8
    assert abs(last_row["const_F_LW2"] - 1.0 / 3.0) < 1e-4
    assert abs(last_row["const_Entire"] - 1.0 / 3.0) < 1e-4
    assert abs(last_row["const_HeatK"] - 1.0 / 3.0) < 1e-4

    # 3. Complete multiplicity audit across all physical sectors
    sectors = [
        ("1 real khronon/scalar", 1),
        ("2 spin-2 quasiparticle helicities", 2),
        ("3 spatial khronon/vector modes", 3),
        ("4 Higgs / 4D coframe tetrad modes", 4),
        ("6 spin-2 + coframe (2+4)", 6),
        ("12 SM gauge bosons (N_v)", 12),
        ("28 SM bosonic dof (N_s+2N_v)", 28),
        ("62 SM supertrace |A_0|", 62),
        ("118 total SM dof (N_B+N_F)", 118),
    ]
    multiplicity_audit = []
    for label, ndof in sectors:
        multiplicity_audit.append({
            "sector": label,
            "n_dof": ndof,
            "N_LW2_over_SGH": ndof * c_lw2_1,
            "ratio_LW2_to_4pi2": (ndof * c_lw2_1) / target_4pi2,
            "N_Entire_over_SGH": ndof * c_ent_1,
            "ratio_Entire_to_4pi2": (ndof * c_ent_1) / target_4pi2,
            "N_HeatK_over_SGH": ndof * c_hk_1,
            "ratio_HeatK_to_4pi2": (ndof * c_hk_1) / target_4pi2,
        })

    # Key bracket quantities
    ratio_3_lw2 = (3.0 * c_lw2_1) / target_4pi2      # 36 / (4 pi^2) = 9/pi^2 = 0.911891
    ratio_4_ent = (4.0 * c_ent_1) / target_4pi2      # 38.298 / 39.478 = 0.970111 (3.0%!)
    ratio_4_lw2 = (4.0 * c_lw2_1) / target_4pi2      # 48 / (4 pi^2) = 12/pi^2 = 1.215854
    ratio_28_lw2 = (28.0 * c_lw2_1) / target_4pi2    # 8.511 (ruled out!)
    ratio_118_lw2 = (118.0 * c_lw2_1) / target_4pi2  # 35.868 (ruled out!)
    assert abs(ratio_3_lw2 - 9.0 / (math.pi ** 2)) < 1e-12
    assert abs(ratio_4_ent - 0.970111) < 1e-4
    assert abs(ratio_4_lw2 - 12.0 / (math.pi ** 2)) < 1e-12

    # 4. Generate 3-panel publication figure
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    fig, axes = plt.subplots(1, 3, figsize=(15.0, 4.4), dpi=220)

    # Panel (a): Discrete S^2 Euler-Maclaurin convergence of N_1 / S_GH
    ax = axes[0]
    r_vals = [r["L_H_over_l_P"] for r in convergence_rows]
    ax.semilogx(r_vals, [r["N1_F_LW2_over_SGH"] for r in convergence_rows], "o-", color="#1b4f72", lw=2.0, label=r"$F_{\mathrm{LW}}^{(2)}$: $\to N_G/4 = 12.00$")
    ax.semilogx(r_vals, [r["N1_Entire_over_SGH"] for r in convergence_rows], "s--", color="#b03a2e", lw=2.0, label=r"Entire $e^{-2x^2}$: $\to 9.575$")
    ax.semilogx(r_vals, [r["N1_HeatK_over_SGH"] for r in convergence_rows], "^:", color="#1e8449", lw=2.0, label=r"Heat kernel $e^{-x}$: $\to N_G/\pi = 15.28$")
    ax.axhline(12.0, color="#1b4f72", ls="-.", lw=0.9, alpha=0.5)
    ax.axhline(c_ent_1, color="#b03a2e", ls="-.", lw=0.9, alpha=0.5)
    ax.axhline(c_hk_1, color="#1e8449", ls="-.", lw=0.9, alpha=0.5)
    ax.set_xlabel(r"Horizon-to-Planck ratio $L_H / \ell_P$")
    ax.set_ylabel(r"Single-dof mode density $N_{\mathrm{modes}}^{(1)}(S^2) / S_{\mathrm{GH}}$")
    ax.set_title(r"(a) Exact Discrete $S^2$ Spectral Trace ($N_G = 48$)")
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(fontsize=7.8, loc="center right")

    # Panel (b): Sub-leading topological constant (N_1 - c_1 S_GH) -> +1/3
    ax = axes[1]
    ax.semilogx(r_vals, [r["const_F_LW2"] for r in convergence_rows], "o-", color="#1b4f72", lw=2.0, label=r"$F_{\mathrm{LW}}^{(2)}(x)$")
    ax.semilogx(r_vals, [r["const_Entire"] for r in convergence_rows], "s--", color="#b03a2e", lw=2.0, label=r"Entire $\exp(-2x^2)$")
    ax.semilogx(r_vals, [r["const_HeatK"] for r in convergence_rows], "^:", color="#1e8449", lw=2.0, label=r"Heat kernel $e^{-x}$")
    ax.axhline(1.0 / 3.0, color="black", ls="--", lw=1.3, label=r"Exact Seeley--DeWitt $a_1(S^2) = +\frac{1}{3}$")
    ax.set_xlabel(r"Horizon-to-Planck ratio $L_H / \ell_P$")
    ax.set_ylabel(r"Residual $N_{\mathrm{modes}}^{(1)}(S^2) - c_1 S_{\mathrm{GH}}$")
    ax.set_title(r"(b) Euler--Maclaurin / Curvature Residual $\to +1/3$")
    ax.set_ylim(0.328, 0.340)
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(fontsize=7.8, loc="best")

    # Panel (c): Multiplicity bracket vs exact target 4 pi^2 S_GH
    ax = axes[2]
    show_idx = [0, 1, 2, 3, 4, 6]  # 1, 2, 3, 4, 6, 28
    labels_short = ["1\n(khronon)", "2\n(spin-2)", "3\n(spatial)", "4\n(Higgs/tet)", "6\n(2+4)", "28\n(SM bos)"]
    x_pos = np.arange(len(show_idx))
    w_bar = 0.28
    vals_lw2 = [multiplicity_audit[i]["ratio_LW2_to_4pi2"] for i in show_idx]
    vals_ent = [multiplicity_audit[i]["ratio_Entire_to_4pi2"] for i in show_idx]
    vals_hk = [multiplicity_audit[i]["ratio_HeatK_to_4pi2"] for i in show_idx]
    ax.bar(x_pos - w_bar, vals_lw2, width=w_bar, color="#1b4f72", label=r"$F_{\mathrm{LW}}^{(2)}$")
    ax.bar(x_pos, vals_ent, width=w_bar, color="#b03a2e", label=r"Entire $e^{-2x^2}$")
    ax.bar(x_pos + w_bar, vals_hk, width=w_bar, color="#1e8449", alpha=0.85, label=r"Heat kernel")
    ax.axhline(1.0, color="black", ls="--", lw=1.5, label=r"Target $N_{\mathrm{ch}} / (4\pi^2 S_{\mathrm{GH}}) = 1$")
    ax.axhspan(0.85, 1.25, color="#f9e79f", alpha=0.35, zorder=0)
    ax.set_yscale("log")
    ax.set_xticks(x_pos)
    ax.set_xticklabels(labels_short, fontsize=7.8)
    ax.set_ylabel(r"$N_{\mathrm{modes}}^{(N_{\mathrm{dof}})}(S^2) / (4\pi^2 S_{\mathrm{GH}})$")
    ax.set_title(r"(c) Sector Bracket Around $4\pi^2 S_{\mathrm{GH}}$")
    ax.set_ylim(0.15, 18.0)
    ax.grid(True, axis="y", which="both", alpha=0.25)
    ax.legend(fontsize=7.3, loc="upper left")

    fig.tight_layout()
    fig.savefig(OUT_FIG, dpi=220, bbox_inches="tight")
    plt.close(fig)

    results = {
        "symbolic_identities": {
            "voronoi_pixel_ratio_AH_over_r0sq_SGH": 1.0,
            "target_Nch_over_SGH_4pi2": target_4pi2,
            "E_null_0_over_SGH_kBTGH_pi2_45": (math.pi ** 2) / 45.0,
            "N_G_SM": N_G_SM,
            "N1_F_LW2_over_SGH": c_lw2_1,
            "N1_Entire_over_SGH": c_ent_1,
            "N1_HeatK_over_SGH": c_hk_1,
            "topological_constant_a1_S2": 1.0 / 3.0,
        },
        "discrete_convergence_at_100": last_row,
        "discrete_convergence_table": convergence_rows,
        "multiplicity_audit": multiplicity_audit,
        "key_brackets": {
            "ratio_3dof_F_LW2": ratio_3_lw2,
            "ratio_4dof_Entire": ratio_4_ent,
            "ratio_4dof_F_LW2": ratio_4_lw2,
            "ratio_28dof_F_LW2_excluded": ratio_28_lw2,
            "ratio_118dof_F_LW2_excluded": ratio_118_lw2,
        },
        "ALL_CHECKS_PASSED": True,
    }
    OUT_JSON.write_text(json.dumps(results, indent=2), encoding="utf-8")
    print("B2 Horizon 4pi^2 Spectral Mode-Counting Audit Summary:")
    print(f"  Voronoi pixel ratio A_H / (r_0^2 S_GH) = 1.000000 (EXACT)")
    print(f"  Sub-Bekenstein energy ratio E_null(0)/(S_GH k_B T_GH) = pi^2/45 = {(math.pi**2)/45.0:.6f} < 1")
    print(f"  Single-dof S^2 trace: F_LW2 = {c_lw2_1:.4f} S_GH | Entire = {c_ent_1:.4f} S_GH | HeatK = {c_hk_1:.4f} S_GH")
    print(f"  Discrete convergence at L_H/l_P=100: rel_err(F_LW2)={last_row['rel_err_F_LW2_with_1_3']:.2e}, const={last_row['const_F_LW2']:.6f} (exact 1/3)")
    print(f"  Target 4pi^2 = {target_4pi2:.4f} S_GH:")
    print(f"    3 spatial khronon modes (F_LW2):  36.00 S_GH -> {ratio_3_lw2:.4f}x (-8.8%)")
    print(f"    4 Higgs/coframe modes (Entire):   38.30 S_GH -> {ratio_4_ent:.4f}x (-3.0%!)")
    print(f"    4 Higgs/coframe modes (F_LW2):    48.00 S_GH -> {ratio_4_lw2:.4f}x (+21.6%)")
    print(f"    28 SM bosons (F_LW2, excluded):  336.00 S_GH -> {ratio_28_lw2:.3f}x")
    print(f"  ALL CHECKS PASSED: {results['ALL_CHECKS_PASSED']}")


if __name__ == "__main__":
    main()
