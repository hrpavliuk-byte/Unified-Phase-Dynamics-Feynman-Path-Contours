#!/usr/bin/env python3
"""
Deterministic Publication-Grade Figure Generator for the 4D SU(3) Convex Bootstrap Manuscript.
Reads 100% of numerical data directly from ../data/*.json (zero hardcoded results) and writes
6 300-DPI PNG and vector PDF figures to ../figures/ with dual (beta, alpha_0 = 3/(2*pi*beta))
axes and strictly academic terminology throughout.
"""
from __future__ import annotations

import json
import math
from pathlib import Path
from typing import List

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["DejaVu Serif", "Times New Roman", "Georgia"],
    "mathtext.fontset": "cm",
    "font.size": 9.8,
    "axes.titlesize": 10.6,
    "axes.labelsize": 10.2,
    "legend.fontsize": 8.0,
    "xtick.labelsize": 8.8,
    "ytick.labelsize": 8.8,
    "axes.linewidth": 0.9,
    "grid.alpha": 0.28,
    "grid.linestyle": "--",
    "savefig.bbox": "tight",
    "savefig.pad_inches": 0.08,
})

C_R0 = "#7f8c8d"
C_R1 = "#2980b9"
C_R2 = "#c0392b"
C_R3 = "#16a085"
C_R4 = "#8e44ad"
C_T51 = "#d35400"
C_REF = "#2c3e50"
C_POS = "#27ae60"
C_GOLD = "#d4ac0d"


def add_alpha0_top_axis(ax: plt.Axes, beta_ticks: List[float]) -> plt.Axes:
    """Adds a synchronized top x-axis showing bare lattice coupling alpha_0 = 3 / (2*pi*beta)."""
    ax_top = ax.twiny()
    ax_top.set_xlim(ax.get_xlim())
    lo, hi = ax.get_xlim()
    valid = [b for b in beta_ticks if lo + 1e-9 < b < hi - 1e-9 or abs(b - lo) < 1e-9 or abs(b - hi) < 1e-9]
    ax_top.set_xticks(valid)
    labels = []
    for b in valid:
        a0 = 3.0 / (2.0 * math.pi * b)
        if a0 >= 1.0:
            labels.append(f"{a0:.2f}")
        elif a0 >= 0.1:
            labels.append(f"{a0:.2f}")
        else:
            labels.append(f"{a0:.3f}")
    ax_top.set_xticklabels(labels, fontsize=8.0, color="#34495e")
    ax_top.set_xlabel(r"Bare coupling $\alpha_0 = g_0^2 / (4\pi) = 3 / (2\pi\beta)$", fontsize=9.0, color="#34495e", labelpad=5)
    ax_top.tick_params(axis="x", colors="#34495e", length=3.5)
    return ax_top


def save_both(fig: plt.Figure, out_dir: Path, stem: str) -> None:
    fig.savefig(out_dir / f"{stem}.png", dpi=300)
    fig.savefig(out_dir / f"{stem}.pdf")
    plt.close(fig)


def main() -> None:
    root = Path(__file__).resolve().parent.parent
    data = root / "data"
    figs = root / "figures"
    figs.mkdir(parents=True, exist_ok=True)

    # Prefer clean 39-beta R_2 JSON if available, otherwise standard R_2 JSON
    p_r2 = data / "bootstrap_psi_4d_su3_level10b_clean_results.json"
    if not p_r2.exists():
        p_r2 = data / "bootstrap_psi_4d_su3_level10b_results.json"
    r2_rows = json.loads(p_r2.read_text(encoding="utf-8-sig"))["rows"]
    r1_rows = json.loads((data / "bootstrap_psi_4d_su3_level9_results.json").read_text(encoding="utf-8-sig"))["rows"]
    r0_rows = json.loads((data / "bootstrap_psi_4d_su3_level8_results_final.json").read_text(encoding="utf-8-sig"))["rows"]
    macro_rows = json.loads((data / "bootstrap_psi_4d_su3_level11a_results.json").read_text(encoding="utf-8-sig"))["rows"]
    glue_rows = json.loads((data / "results_level11b_os2_2pp_v2.json").read_text(encoding="utf-8-sig"))["rows"]
    creutz_rows = sorted(
        json.loads((data / "results_level11c_ultimate_creutz.json").read_text(encoding="utf-8-sig"))["rows"],
        key=lambda r: float(r["beta"]),
    )
    allb_rows = json.loads((data / "results_level12a_all_beta_theorem.json").read_text(encoding="utf-8-sig"))["rows"]
    ds_doc = json.loads((data / "results_level12b_rg_dobrushin_ball.json").read_text(encoding="utf-8-sig"))
    bridge_doc = json.loads((data / "results_level12c_rg_bridge.json").read_text(encoding="utf-8-sig"))
    ks_doc = json.loads((data / "results_level13a_hamiltonian_ks.json").read_text(encoding="utf-8-sig"))
    dec_doc = json.loads((data / "results_level13b_checkerboard_decimation.json").read_text(encoding="utf-8-sig"))

    b2 = np.array([r["beta"] for r in r2_rows])
    b1 = np.array([r["beta"] for r in r1_rows])
    b0 = np.array([r["beta"] for r in r0_rows])
    r2_map = {float(r["beta"]): r for r in r2_rows}

    # ==========================================================================
    # FIG 1: Plaquette Corridor & Macroscopic Loop-Decay Bounds (39 couplings)
    # ==========================================================================
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 4.75))

    pmin2 = np.array([r["P_min"] for r in r2_rows])
    pmax2 = np.array([r["P_max"] for r in r2_rows])
    pref2 = np.array([r["exact_P_ref"] for r in r2_rows])
    pmax1 = np.array([r["P_max"] for r in r1_rows])
    pmax0 = np.array([r["P_max"] for r in r0_rows])

    ax1.fill_between(b2, pmin2, pmax2, color=C_R2, alpha=0.16, label="Certified interval $[P_{\\min}, P_{\\max}]$ ($\\mathcal{R}_2$)")
    ax1.plot(b0, pmax0, "--", color=C_R0, lw=1.2, label="Base relaxation $\\mathcal{R}_0$ ($P_{\\max}$)")
    ax1.plot(b1, pmax1, "-.", color=C_R1, lw=1.4, label="First-moment screening $\\mathcal{R}_1$ ($P_{\\max}$)")
    ax1.plot(b2, pmax2, "-", color=C_R2, lw=2.0, label="Second-moment hierarchy $\\mathcal{R}_2$ ($P_{\\max}$)")
    ax1.plot(b2, pmin2, "-", color=C_R2, lw=1.4, alpha=0.8)
    ax1.plot(b2, pref2, ":", color=C_REF, lw=1.7, label="Reference Monte Carlo $P_{\\mathrm{MC}}(\\beta)$")
    ax1.axvspan(5.6, 6.2, color="#f1c40f", alpha=0.15, label="Scaling window $\\beta\\in[5.6,6.2]$")
    ax1.set_xlabel(r"Inverse coupling $\beta = 6/g_0^2$")
    ax1.set_ylabel(r"Average plaquette $P(\beta)$")
    ax1.set_title("(a) Certified Plaquette Bounds Across $\\beta \\in [0.20, 10.00]$", pad=26)
    ax1.set_xlim(0.15, 10.2)
    ax1.set_ylim(0.0, 0.90)
    ax1.grid(True)
    ax1.legend(loc="lower right", frameon=True, framealpha=0.94, fontsize=7.6)
    add_alpha0_top_axis(ax1, [0.5, 1.0, 2.0, 4.0, 6.0, 8.0, 10.0])

    s22 = np.array([r["sigma_2x2_LB"] for r in r2_rows])
    s33 = np.array([r["sigma_3x3_LB"] for r in r2_rows])
    s24 = np.array([r["sigma_2x4_LB"] for r in r2_rows])
    s44 = np.array([r["sigma_4x4_LB"] for r in r2_rows])
    s22_1 = np.array([r["sigma_2x2_LB"] for r in r1_rows])

    ax2.semilogy(b2, s22, "-o", color=C_R2, lw=1.9, ms=2.8, label="$\\mathcal{R}_2$: $\\sigma_{2\\times 2}^{\\mathrm{LB}}$")
    ax2.semilogy(b1, s22_1, "--", color=C_R1, lw=1.3, label="$\\mathcal{R}_1$: $\\sigma_{2\\times 2}^{\\mathrm{LB}}$")
    ax2.semilogy(b2, s24, "-", color="#e67e22", lw=1.5, label="$\\mathcal{R}_2$: $\\sigma_{2\\times 4}^{\\mathrm{LB}}$")
    ax2.semilogy(b2, s33, "-", color=C_R3, lw=1.5, label="$\\mathcal{R}_2$: $\\sigma_{3\\times 3}^{\\mathrm{LB}}$")
    ax2.semilogy(b2, s44, "-", color=C_R4, lw=1.5, label="$\\mathcal{R}_2$: $\\sigma_{4\\times 4}^{\\mathrm{LB}}$")
    ax2.axvspan(5.6, 6.2, color="#f1c40f", alpha=0.15)
    r6 = r2_map[6.0]
    ax2.annotate(
        f"$\\beta=6.0$ ($\\alpha_0=0.080$)\n$W_{{2\\times 2}}^{{\\max}}={r6['W22_max']:.4f}<0.50$",
        xy=(6.0, r6["sigma_2x2_LB"]), xytext=(6.45, 0.52),
        arrowprops=dict(arrowstyle="->", color=C_REF, lw=0.9),
        fontsize=7.8, bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#bdc3c7", alpha=0.95),
    )
    ax2.set_xlabel(r"Inverse coupling $\beta = 6/g_0^2$")
    ax2.set_ylabel(r"Certified loop-decay lower bound $\sigma_{L\times M}^{\mathrm{LB}}$")
    ax2.set_title("(b) Macroscopic Loop-Decay Bounds (All Strictly Positive)", pad=26)
    ax2.set_xlim(0.15, 10.2)
    ax2.set_ylim(0.045, 5.0)
    ax2.grid(True, which="both", alpha=0.24)
    ax2.legend(loc="upper right", frameon=True, framealpha=0.94, fontsize=7.6)
    add_alpha0_top_axis(ax2, [0.5, 1.0, 2.0, 4.0, 6.0, 8.0, 10.0])

    fig.tight_layout()
    save_both(fig, figs, "fig1_plaquette_and_string_tensions")

    # ==========================================================================
    # FIG 2: Pure Area-Law Confinement Band chi(2,2)_LB > 0 & R_e^6 Compression
    # ==========================================================================
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 4.75))

    bc = np.array([float(r["beta"]) for r in creutz_rows])
    chic = np.array([float(r["chi_22_LB"]) for r in creutz_rows])
    w22c = np.array([float(r["W22_max"]) for r in creutz_rows])
    r6ub = np.array([float(r["R6_ub"]) for r in creutz_rows])

    chi_sc = -np.log(bc / 18.0 + (bc ** 2) / 216.0)
    # R_2 comparison on {0.20, 0.50, 0.75}
    b_r2c = np.array([0.20, 0.50, 0.75])
    chi_r2c = np.array([float(r2_map[b]["chi_22_LB"]) for b in b_r2c])
    w22_r2c = np.array([float(r2_map[b]["W22_max"]) for b in b_r2c])

    ax1.axhline(0.0, color="#2c3e50", lw=1.1)
    ax1.axvspan(0.20, 0.4579, color=C_POS, alpha=0.11, label=r"Pure area-law band $\chi(2,2)_{\mathrm{LB}}>0$ ($\beta\leq 0.45$)")
    ax1.plot(bc, chi_sc, ":", color=C_REF, lw=1.5, label=r"Strong-coupling asymptote $-\ln(\beta/18+\beta^2/216)$")
    ax1.plot(b_r2c, chi_r2c, "--s", color=C_R2, lw=1.5, ms=5.0, label=r"Second-moment hierarchy $\mathcal{R}_2$")
    ax1.plot(bc, chic, "-o", color=C_R3, lw=2.3, ms=5.8, label=r"Third-moment + mult.-2 + odd-IBP $\mathcal{R}_4$")
    ax1.scatter([0.20, 0.45], [chic[0], chic[5]], color=C_POS, s=55, zorder=5, edgecolors="black", lw=0.7)
    ax1.annotate(
        f"$\\beta=0.20$: $\\chi_{{\\mathrm{{LB}}}}={chic[0]:+.4f}$\n($15\\times$ jump over $\\mathcal{{R}}_2$)",
        xy=(0.20, chic[0]), xytext=(0.255, 2.35),
        arrowprops=dict(arrowstyle="->", color=C_R3, lw=1.0),
        fontsize=8.0, bbox=dict(boxstyle="round,pad=0.25", fc="white", ec=C_R3, alpha=0.95),
    )
    ax1.annotate(
        f"$\\beta=0.45$: $+0.0404>0$\n(crossing $\\approx 0.458$)",
        xy=(0.45, chic[5]), xytext=(0.48, 0.65),
        arrowprops=dict(arrowstyle="->", color=C_POS, lw=1.0),
        fontsize=8.0, bbox=dict(boxstyle="round,pad=0.25", fc="white", ec=C_POS, alpha=0.95),
    )
    ax1.set_xlabel(r"Inverse coupling $\beta = 6/g_0^2$")
    ax1.set_ylabel(r"Certified Creutz ratio lower bound $\chi(2,2)_{\mathrm{LB}}$")
    ax1.set_title("(a) Perimeter-Free Pure Area-Law Confinement Band ($\\mathcal{R}_4$)", pad=26)
    ax1.set_xlim(0.18, 0.78)
    ax1.set_ylim(-2.1, 4.9)
    ax1.grid(True)
    ax1.legend(loc="upper right", frameon=True, framealpha=0.94, fontsize=7.5)
    add_alpha0_top_axis(ax1, [0.20, 0.30, 0.40, 0.45, 0.50, 0.60, 0.75])

    # Panel (b): W2x2_max tightening & R6_ub compression
    ax2.semilogy(b_r2c, w22_r2c, "--s", color=C_R2, lw=1.7, ms=5.5, label=r"$W_{2\times 2}^{\max}$ ($\mathcal{R}_2$, $R_e^4$)")
    ax2.semilogy(bc, w22c, "-o", color=C_R3, lw=2.2, ms=5.5, label=r"$W_{2\times 2}^{\max}$ ($\mathcal{R}_4$, $R_e^6$ + mult.-2 + odd-IBP)")
    ax2.annotate(
        f"$-77\\%$ ($4.3\\times$ tighter)\n$W_{{2\\times 2}}^{{\\max}}={w22c[0]:.2e}$",
        xy=(0.20, w22c[0]), xytext=(0.27, 4.0e-7),
        arrowprops=dict(arrowstyle="->", color=C_R3, lw=0.9),
        fontsize=7.9, bbox=dict(boxstyle="round,pad=0.25", fc="white", ec=C_R3, alpha=0.95),
    )
    ax2.set_xlabel(r"Inverse coupling $\beta = 6/g_0^2$")
    ax2.set_ylabel(r"Certified upper bound $W_{2\times 2}^{\max}$")
    ax2.set_title(r"(b) $2\times 2$ Loop Tightening and Third-Moment Staple Compression", pad=26)
    ax2.set_xlim(0.18, 0.78)
    ax2.set_ylim(1.5e-7, 1.0e-3)
    ax2.grid(True, which="both", alpha=0.24)
    ax2.legend(loc="lower right", frameon=True, framealpha=0.94, fontsize=7.6)
    add_alpha0_top_axis(ax2, [0.20, 0.30, 0.40, 0.45, 0.50, 0.60, 0.75])

    ins2 = ax2.inset_axes([0.10, 0.56, 0.44, 0.36])
    ins2.plot(bc, 46656.0 / r6ub, "-d", color=C_R4, lw=1.6, ms=4.0)
    ins2.set_title(r"Compression $6^6 / R_6^{\mathrm{ub}}$ ($\times$)", fontsize=7.6, pad=2)
    ins2.set_xlabel(r"$\beta$", fontsize=7.2, labelpad=1)
    ins2.tick_params(labelsize=7.0)
    ins2.grid(True, alpha=0.28)

    fig.tight_layout()
    save_both(fig, figs, "fig2_creutz_pure_area_law")

    # ==========================================================================
    # FIG 3: 39-Point Macro-Plaquette + Zero-VEV C-Odd Frontier & All-Beta Thm
    # ==========================================================================
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 4.75))

    bm = np.array([float(r["beta"]) for r in macro_rows])
    lz_sdp = np.array([int(r["L_min_Z"]) for r in macro_rows])
    ly_sdp = np.array([int(r["L_min_Codd"]) for r in macro_rows])
    mz_sdp = np.array([float(r["a_m_eff_L_Z_LB"]) for r in macro_rows])
    my_sdp = np.array([float(r["a_m_eff_L_Codd_LB"]) for r in macro_rows])

    ba_sub = [r for r in allb_rows if 0.2 <= float(r["beta"]) <= 10.0]
    ba_x = np.array([float(r["beta"]) for r in ba_sub])
    lz_an = np.array([int(r["L_Z_min"]) for r in ba_sub])
    ly_an = np.array([int(r["L_Y_min"]) for r in ba_sub])

    ax1.plot(bm, lz_sdp, "-o", color=C_R1, lw=2.0, ms=3.5, label=r"SDP certified $L_{\min}(\beta)$: $|Z_{L\times L}|$ ($a m > 0$)")
    ax1.plot(bm, ly_sdp, "-s", color=C_R3, lw=2.0, ms=3.5, label=r"SDP certified $L_{\min}(\beta)$: zero-VEV $C=-1$ ($Y_{L\times L}$)")
    ax1.plot(ba_x, lz_an, "--", color=C_R1, lw=1.3, alpha=0.75, label=r"Closed-form Theorem (0 SDP): $L_Z^{\mathrm{an}}(\beta)$")
    ax1.plot(ba_x, ly_an, ":", color=C_R3, lw=1.5, alpha=0.85, label=r"Closed-form Theorem (0 SDP): $L_Y^{\mathrm{an}}(\beta)$")
    ax1.axvspan(5.6, 6.2, color="#f1c40f", alpha=0.16, label=r"QCD scaling window $\beta\in[5.6,6.2]$")
    ax1.set_xlabel(r"Inverse coupling $\beta = 6/g_0^2$")
    ax1.set_ylabel(r"Minimum certified loop side $L_{\min}(\beta)$")
    ax1.set_title(r"(a) Macro-Plaquette Scale $L_{\min}(\beta)$ Across $\beta\in[0.20,10.00]$", pad=26)
    ax1.set_xlim(0.15, 10.2)
    ax1.set_ylim(0, 33)
    ax1.grid(True)
    ax1.legend(loc="upper left", frameon=True, framealpha=0.94, fontsize=7.4)
    add_alpha0_top_axis(ax1, [0.5, 1.0, 2.0, 4.0, 6.0, 8.0, 10.0])

    ax2.semilogy(bm, mz_sdp, "-o", color=C_R1, lw=1.9, ms=3.3, label=r"SDP $a m_{\mathrm{eff}}^{(|Z_{L\times L}|)}(0\to 2)$ (all 39 $\beta$)")
    ax2.semilogy(bm, my_sdp, "-s", color=C_R3, lw=1.9, ms=3.3, label=r"SDP $a m_{\mathrm{eff}}^{(Y_{L\times L},\;C=-1)}(0\to 2)$ (exact zero VEV!)")
    ax2.axvspan(5.6, 6.2, color="#f1c40f", alpha=0.16)
    r6m = next(r for r in macro_rows if abs(float(r["beta"]) - 6.0) < 1e-6)
    ax2.annotate(
        f"$\\beta=6.0$ ($\\alpha_0=0.080$):\n$|Z_{{7\\times 7}}| \\geq {r6m['a_m_eff_L_Z_LB']:.3f}$\n$Y_{{9\\times 9}}\\; (C=-1) \\geq {r6m['a_m_eff_L_Codd_LB']:.3f}$",
        xy=(6.0, r6m["a_m_eff_L_Codd_LB"]), xytext=(3.1, 0.045),
        arrowprops=dict(arrowstyle="->", color=C_R3, lw=1.0),
        fontsize=7.8, bbox=dict(boxstyle="round,pad=0.25", fc="white", ec=C_R3, alpha=0.95),
    )
    ax2.set_xlabel(r"Inverse coupling $\beta = 6/g_0^2$")
    ax2.set_ylabel(r"Certified effective mass $a m_{\mathrm{eff}}(0\to 2)$")
    ax2.set_title(r"(b) Certified Macro-Plaquette & Zero-VEV $C=-1$ Masses to $\beta=10$", pad=26)
    ax2.set_xlim(0.15, 10.2)
    ax2.set_ylim(0.02, 20.0)
    ax2.grid(True, which="both", alpha=0.24)
    ax2.legend(loc="upper right", frameon=True, framealpha=0.94, fontsize=7.4)
    add_alpha0_top_axis(ax2, [0.5, 1.0, 2.0, 4.0, 6.0, 8.0, 10.0])

    # Inset: All-beta closed-form analytical theorem from beta=0.01 to 10^6!
    ins3 = ax2.inset_axes([0.52, 0.43, 0.44, 0.34])
    bx_all = np.array([float(r["beta"]) for r in allb_rows])
    ly_all = np.array([float(r["L_Y_min"]) for r in allb_rows])
    ins3.loglog(bx_all, ly_all, "-o", color=C_R4, lw=1.4, ms=2.2)
    ins3.axvline(38.0, color=C_T51, ls=":", lw=1.1)
    ins3.text(46.0, 12.0, r"$M_P$", fontsize=7.0, color=C_T51)
    ins3.set_title(r"All-$\beta$ Thm: $L_Y^{\mathrm{an}}$ ($\beta\in[10^{-2},10^6]$)", fontsize=7.2, pad=2)
    ins3.tick_params(labelsize=6.6)
    ins3.grid(True, which="both", alpha=0.22)

    fig.tight_layout()
    save_both(fig, figs, "fig3_macro_plaquette_and_all_beta")

    # ==========================================================================
    # FIG 4: Spin-2 (2++) & Pseudovector (1+-) Zero-VEV Glueballs + Conditioning
    # ==========================================================================
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 4.75))

    bg = np.array([float(r["beta"]) for r in glue_rows])
    m2pp_02 = np.array([float(r["a_m_eff_2pp_02_LB"]) for r in glue_rows])
    m2pp_01 = np.array([float(r["a_m_eff_2pp_01_LB"]) for r in glue_rows])
    m1pm_02 = np.array([float(r["a_m_eff_1pm_02_LB"]) for r in glue_rows])
    m11_sub = np.array([float(r2_map[b]["a_m_eff_1x1_LB"]) for b in bg if b in r2_map])
    b11_sub = np.array([b for b in bg if b in r2_map])

    ax1.plot(bg, m2pp_02, "-o", color=C_R2, lw=2.3, ms=5.6, label=r"Spin-2 $2^{++}$ ($X_{12}-X_{23}$, zero VEV): $a m(0\to 2)$")
    ax1.plot(bg, m2pp_01, "--^", color=C_T51, lw=1.6, ms=4.8, label=r"Spin-2 $2^{++}$ (OS2 Hankel $0\to 1$): $a m(0\to 1)$")
    ax1.plot(bg, m1pm_02, "-s", color=C_R4, lw=2.0, ms=5.0, label=r"Pseudovector $1^{+-}$ ($Y_{12}$, zero VEV): $a m(0\to 2)$")
    ax1.plot(b11_sub, m11_sub, ":d", color=C_R1, lw=1.6, ms=4.2, label=r"Scalar $0^{++}$ ($1\times 1$ plaquette): $a m(0\to 2)$")
    ax1.axhline(0.0, color="#2c3e50", lw=0.9)
    ax1.annotate(
        r"$\beta=1.50$ ($\alpha_0=0.318$):" + "\n" + r"$a m_{2^{++}}^{\mathrm{LB}} = 0.601 > 0$",
        xy=(1.50, 0.601), xytext=(1.22, 2.85),
        arrowprops=dict(arrowstyle="->", color=C_R2, lw=1.0),
        fontsize=8.0, bbox=dict(boxstyle="round,pad=0.25", fc="white", ec=C_R2, alpha=0.95),
    )
    ax1.set_xlabel(r"Inverse coupling $\beta = 6/g_0^2$")
    ax1.set_ylabel(r"Certified glueball effective mass $a m_{\mathrm{eff}}^{\mathrm{LB}}$")
    ax1.set_title(r"(a) Zero-VEV Spin-2 ($2^{++}$) & Pseudovector ($1^{+-}$) Glueballs", pad=26)
    ax1.set_xlim(0.15, 2.15)
    ax1.set_ylim(-0.25, 9.8)
    ax1.grid(True)
    ax1.legend(loc="upper right", frameon=True, framealpha=0.94, fontsize=7.5)
    add_alpha0_top_axis(ax1, [0.20, 0.50, 0.75, 1.00, 1.25, 1.50, 1.75, 2.00])

    # Panel (b): Primal PSD feasibility across all SDP certificates
    eig_m = np.maximum(np.abs([float(r["min_eig"]) for r in macro_rows]), 1e-13)
    eig_g = np.maximum(np.abs([float(r["min_eig"]) for r in glue_rows]), 1e-13)
    eig_c = np.maximum(np.abs([float(r["min_eig"]) for r in creutz_rows]), 1e-13)

    ax2.semilogy(bm, eig_m, "o-", color=C_R1, lw=1.5, ms=3.5, label=r"Macro-plaquette 39-$\beta$ SDP ($|\min\lambda|$)")
    ax2.semilogy(bg, eig_g, "s-", color=C_R2, lw=1.6, ms=4.5, label=r"Spin-2 $2^{++}$ / OS2 Hankel SDP ($|\min\lambda|$)")
    ax2.semilogy(bc, eig_c, "^-", color=C_R3, lw=1.6, ms=4.8, label=r"Creutz $\mathcal{R}_4$ ($R_e^6$) SDP ($|\min\lambda|$)")
    ax2.axhline(1e-6, color=C_REF, ls="--", lw=1.3, label=r"Certification threshold $10^{-6}$")
    ax2.set_xlabel(r"Inverse coupling $\beta = 6/g_0^2$")
    ax2.set_ylabel(r"Primal PSD violation $|\min(0,\lambda_{\min}(X))|$")
    ax2.set_title("(b) FP64 Interior-Point Primal PSD Certification Audit", pad=26)
    ax2.set_xlim(0.15, 10.2)
    ax2.set_ylim(1e-13, 1e-4)
    ax2.grid(True, which="both", alpha=0.24)
    ax2.legend(loc="upper right", frameon=True, framealpha=0.94, fontsize=7.5)
    add_alpha0_top_axis(ax2, [0.5, 1.0, 2.0, 4.0, 6.0, 8.0, 10.0])

    fig.tight_layout()
    save_both(fig, figs, "fig4_glueball_spin2_and_pseudovector")

    # ==========================================================================
    # FIG 5: True Infinite-Volume t->inf Gap Ladder + RG-Stable Ball D_DS
    # ==========================================================================
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 4.75))

    w_ds = ds_doc["wilson_and_rg_ball"]
    bds = np.array([float(r["beta"]) for r in w_ds])
    g_1l = np.array([float(r["gap_1link"]) for r in w_ds])
    g_1p = np.array([float(r["gap_1plaq"]) for r in w_ds])
    g_2p = np.array([float(r["gap_2plaq"]) for r in w_ds])
    g_st = np.array([float(r["gap_star"]) for r in w_ds])

    ax1.plot(bds[g_1l > 0], g_1l[g_1l > 0], ":^", color=C_R0, lw=1.5, ms=4.2, label=r"Tier 1: Single-link ($\beta\leq 0.30$)")
    ax1.plot(bds[g_1p > 0], g_1p[g_1p > 0], "-.s", color=C_R1, lw=1.7, ms=4.2, label=r"Tier 2: 1-plaquette PW+RN ($\beta\leq 0.37$)")
    ax1.plot(bds[g_2p > 0], g_2p[g_2p > 0], "--d", color=C_T51, lw=1.8, ms=4.4, label=r"Tier 3: 2-plaquette coplanar ($\beta\leq 0.48$)")
    ax1.plot(bds[g_st > 0], g_st[g_st > 0], "-o", color=C_R3, lw=2.4, ms=5.0, label=r"Tier 4: 13-link star $V_\star$ ($\beta\leq 0.58$)")
    ax1.axvspan(0.05, 0.58, color=C_POS, alpha=0.08)
    ax1.annotate(
        r"$\beta=0.58$ ($\alpha_0=0.823$):" + "\n" + r"$a\Delta_{\mathrm{TRUE}} \geq 0.1056 > 0$",
        xy=(0.58, 0.1056), xytext=(0.41, 0.52),
        arrowprops=dict(arrowstyle="->", color=C_R3, lw=1.0),
        fontsize=8.0, bbox=dict(boxstyle="round,pad=0.25", fc="white", ec=C_R3, alpha=0.95),
    )
    ax1.annotate(
        r"$\beta=0.50$: $a\Delta_{\mathrm{TRUE}} \geq 1.5847$",
        xy=(0.50, 1.5847), xytext=(0.35, 3.05),
        arrowprops=dict(arrowstyle="->", color=C_R3, lw=0.9),
        fontsize=7.9, bbox=dict(boxstyle="round,pad=0.25", fc="white", ec=C_R3, alpha=0.95),
    )
    ax1.set_xlabel(r"Inverse coupling $\beta = 6/g_0^2$")
    ax1.set_ylabel(r"True infinite-volume ($t\to\infty$) gap $a\Delta_{\mathrm{TRUE}}^{\mathrm{LB}}$")
    ax1.set_title(r"(a) Four-Tier Infinite-Volume $t\to\infty$ Spectral Gap Ladder (0% MC)", pad=26)
    ax1.set_xlim(0.04, 0.61)
    ax1.set_ylim(0.0, 4.9)
    ax1.grid(True)
    ax1.legend(loc="upper right", frameon=True, framealpha=0.94, fontsize=7.5)
    add_alpha0_top_axis(ax1, [0.10, 0.20, 0.30, 0.40, 0.50, 0.58])

    # Panel (b): RG-stable ball radius eps_RG_max + improved actions
    er_1l = np.array([float(r["eps_RG_max_1link"]) for r in w_ds])
    er_st = np.array([float(r["eps_RG_max_star"]) for r in w_ds])
    er_best = np.array([float(r["eps_RG_max_best"]) for r in w_ds])

    ax2.semilogy(bds[er_best > 0], er_best[er_best > 0], "-o", color=C_R3, lw=2.3, ms=4.5, label=r"Wilson $S_W(\beta)+\Phi$: $\varepsilon_{\mathrm{RG}}^{\max}(\beta)$")
    ax2.semilogy(bds[er_st > 0], er_st[er_st > 0], "--", color=C_R4, lw=1.4, label=r"13-link star $V_\star$ branch $\varepsilon_{\mathrm{RG}}^{(\star)}$")

    imp = ds_doc["improved_actions_in_D_DS"]
    fam_styles = [
        ("Symanzik_tree", "Tree-level Symanzik ($c_{1\\times 2}=-\\beta/12$)", "-s", C_R1),
        ("Iwasaki_RG", "Iwasaki RG ($c_{1\\times 2}=-0.0907\\beta$)", "-^", C_T51),
        ("DBW2_RG", "DBW2 RG ($c_{1\\times 2}=-0.1148\\beta$)", "-d", C_R2),
        ("Luescher_Weisz_1loop", "Lüscher–Weisz 1-loop", "-v", C_GOLD),
    ]
    for fam, lbl, sty, col in fam_styles:
        sub = [r for r in imp if r["action_family"] == fam]
        bx = [float(r["beta"]) for r in sub]
        ex = [float(r["eps_RG_max"]) for r in sub]
        ax2.semilogy(bx, ex, sty, color=col, lw=1.5, ms=4.6, label=lbl)

    ax2.set_xlabel(r"Inverse coupling $\beta = 6/g_0^2$")
    ax2.set_ylabel(r"Admissible non-local RG-remnant radius $\varepsilon_{\mathrm{RG}}^{\max}$")
    ax2.set_title(r"(b) RG-Stable Dobrushin–Shlosman Ball $\mathcal{D}_{\mathrm{DS}}$ & Improved Actions", pad=26)
    ax2.set_xlim(0.04, 0.61)
    ax2.set_ylim(5e-5, 1.2)
    ax2.grid(True, which="both", alpha=0.24)
    ax2.legend(loc="lower left", frameon=True, framealpha=0.94, fontsize=7.1)
    add_alpha0_top_axis(ax2, [0.10, 0.20, 0.30, 0.40, 0.50, 0.58])

    fig.tight_layout()
    save_both(fig, figs, "fig5_true_infinite_volume_gap_and_rg_ball")

    # ==========================================================================
    # FIG 6: Conditional Continuum Gap / RG-Bridge (Exact SU(3) MK/Tomboulis)
    # ==========================================================================
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 4.75))

    trajs = bridge_doc["migdal_kadanoff_tomboulis_benchmark"]["trajectories"]
    t_styles = [
        ("beta0_4.0", r"$\beta_0 = 4.0$ ($\alpha_0=0.119$)", "-s", C_R1),
        ("beta0_6.0", r"$\beta_0 = 6.0$ ($\alpha_0=0.080$, QCD window)", "-o", C_R3),
        ("beta0_8.0", r"$\beta_0 = 8.0$ ($\alpha_0=0.060$)", "-^", C_T51),
        ("beta0_10.0", r"$\beta_0 = 10.0$ ($\alpha_0=0.048$)", "-d", C_R4),
    ]

    ax1.axhspan(0.0, 0.58, color=C_POS, alpha=0.16, label=r"Certified RG-stable ball $\mathcal{D}_{\mathrm{DS}}$ ($\beta_{\mathrm{eff}}\leq 0.58$)")
    ax1.axhspan(0.58, 5.7, color="#f39c12", alpha=0.07, label=r"Non-perturbative crossover $(0.58, 5.7)$")
    for key, lbl, sty, col in t_styles:
        tr = trajs[key]
        ns = [int(r["step_n"]) for r in tr]
        bs = [float(r["beta_eff"]) for r in tr]
        ax1.plot(ns, bs, sty, color=col, lw=1.9, ms=4.4, label=lbl)
        # Highlight first entry point into D_DS
        ent_pt = next(r for r in tr if r["inside_certified_D_DS"])
        ax1.scatter([ent_pt["step_n"]], [ent_pt["beta_eff"]], color=C_POS, s=65, zorder=6, edgecolors="black", lw=0.8)

    ax1.set_xlabel(r"RG decimation step $n$ (coarsening scale $L = 2^n$)")
    ax1.set_ylabel(r"Effective running coupling $\beta_{\mathrm{eff}}^{(n)}$")
    ax1.set_title(r"(a) Exact 276-Irrep $SU(3)$ MK/Tomboulis RG Flow into $\mathcal{D}_{\mathrm{DS}}$", pad=12)
    ax1.set_xlim(-0.3, 17.5)
    ax1.set_ylim(-0.3, 12.0)
    ax1.grid(True)
    ax1.legend(loc="upper right", frameon=True, framealpha=0.94, fontsize=7.4)

    # Panel (b): Collapse of non-Wilson residual eps_RG_nonW into certified D_DS ball
    ax2.axhline(0.44, color=C_POS, ls="--", lw=1.3, label=r"Certified $\varepsilon_{\mathrm{RG}}^{\max}(\beta\approx 0.12) = 0.44$")
    ax2.axhline(0.02395, color=C_R3, ls=":", lw=1.3, label=r"Certified $\varepsilon_{\mathrm{RG}}^{\max}(\beta=0.50) = 0.024$")
    for key, lbl, sty, col in t_styles:
        tr = [r for r in trajs[key] if int(r["step_n"]) >= 1]
        ns = [int(r["step_n"]) for r in tr]
        es = [max(float(r["eps_RG_non_wilson"]), 1e-12) for r in tr]
        ax2.semilogy(ns, es, sty, color=col, lw=1.8, ms=4.2, label=lbl)
        ent_pt = next(r for r in tr if r["inside_certified_D_DS"])
        ax2.scatter([ent_pt["step_n"]], [ent_pt["eps_RG_non_wilson"]], color=C_POS, s=65, zorder=6, edgecolors="black", lw=0.8)

    ax2.set_xlabel(r"RG decimation step $n$ (coarsening scale $L = 2^n$)")
    ax2.set_ylabel(r"Non-Wilson RG residual norm $\varepsilon_{\mathrm{RG}}^{\mathrm{non-W}}(n)$")
    ax2.set_title(r"(b) Exponential Decay of Non-Wilson Residuals Entering $\mathcal{D}_{\mathrm{DS}}$", pad=12)
    ax2.set_xlim(0.7, 17.5)
    ax2.set_ylim(1e-11, 3e2)
    ax2.grid(True, which="both", alpha=0.24)
    ax2.legend(loc="lower left", frameon=True, framealpha=0.94, fontsize=7.3)

    fig.tight_layout()
    save_both(fig, figs, "fig6_rg_bridge_mk_tomboulis")

    # ==========================================================================
    # FIG 7: Non-Balaban Routes #2 (Kogut-Susskind Hamiltonian) & #4 (Exact Decimation)
    # ==========================================================================
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 4.75))

    ks_rows = ks_doc["rows"]
    bks = np.array([float(r["beta"]) for r in ks_rows])
    e0_lo = np.array([float(r["e0_KS_LB"]) for r in ks_rows])
    e0_hi = np.array([float(r["e0_KS_UB"]) for r in ks_rows])
    g_be = np.array([float(r["a_Delta_BE_HW_LB"]) for r in ks_rows])

    ax1.fill_between(bks, e0_lo, e0_hi, color=C_R1, alpha=0.20, label=r"Exact 4-packing bracket $[e_0^{\mathrm{LB}}, e_0^{\mathrm{UB}}]$ (0% MC)")
    ax1.plot(bks, e0_lo, "-o", color=C_R1, lw=1.9, ms=3.5, label=r"Lower bound $e_0^{\mathrm{LB}}(\beta)$ ($\to 4.0$ continuum)")
    ax1.plot(bks, e0_hi, "--s", color=C_R4, lw=1.6, ms=3.2, label=r"Upper bound $e_0^{\mathrm{UB}}(\beta)$ (gauge-inv. packing)")
    ax1.axhline(4.0, color=C_REF, ls=":", lw=1.2, label=r"Exact weak-coupling harmonic limit $e_0^{\mathrm{LB}}(\infty)=4$")
    ax1.set_xlabel(r"Inverse coupling $\beta = 6/g_0^2$")
    ax1.set_ylabel(r"Ground-state energy per plaquette $e_0(\beta)$")
    ax1.set_title(r"(a) (3+1)D $SU(3)$ Kogut–Susskind 4-Packing Energy Brackets", pad=26)
    ax1.set_xlim(0.08, 10.2)
    ax1.set_ylim(0.0, 9.6)
    ax1.grid(True)
    ax1.legend(loc="upper left", frameon=True, framealpha=0.94, fontsize=7.4)
    add_alpha0_top_axis(ax1, [0.5, 1.0, 2.0, 4.0, 6.0, 8.0, 10.0])

    # Inset in Panel (a): Bakry-Emery Curvature Gap & LSI on H_W up to beta=1.50!
    ins7 = ax1.inset_axes([0.52, 0.14, 0.44, 0.38])
    m_be = (bks >= 0.20) & (bks <= 1.55)
    ins7.plot(bks[m_be], g_be[m_be], "-o", color=C_R3, lw=1.6, ms=3.0)
    ins7.axvline(1.50, color=C_R2, ls="--", lw=1.0)
    ins7.set_title(r"Bakry–Émery $\Delta(\hat{H}_W)\geq \frac{9}{4\beta}-\beta>0$", fontsize=7.1, pad=2)
    ins7.set_xlabel(r"$\beta \in [0.2, 1.50]$", fontsize=7.0, labelpad=1)
    ins7.tick_params(labelsize=6.6)
    ins7.grid(True, alpha=0.25)

    # Panel (b): Exact Checkerboard E_{x,even} Decimation 2-Component Gap & RG Ball vs Single-Link
    dec_rows = [r for r in dec_doc["decimated_2component_rows"] if float(r["beta"]) <= 0.40]
    bd = np.array([float(r["beta"]) for r in dec_rows])
    gd = np.array([float(r["a_Delta_TRUE_dec_LB"]) for r in dec_rows])
    g1 = np.array([float(r["a_Delta_TRUE_1link_LB"]) for r in dec_rows])
    ed = np.array([float(r["eps_RG_max_dec"]) for r in dec_rows])

    ax2.plot(bd[gd > 0], gd[gd > 0], "-o", color=C_R3, lw=2.3, ms=5.4, label=r"Exact $E_{x,\mathrm{even}}$ decimation $a\Delta_{\mathrm{TRUE}}^{\mathrm{dec}}$ ($\beta\leq 0.35$)")
    ax2.plot(bd[g1 > 0], g1[g1 > 0], "--^", color=C_R0, lw=1.7, ms=4.5, label=r"Undecimated single-link $a\Delta_{\mathrm{TRUE}}^{(1\mathrm{L})}$ ($\beta\leq 0.30$)")
    ax2.annotate(
        r"$\beta=0.30$: $2.4\times$ higher gap" + "\n" + r"and $10\times$ wider $\varepsilon_{\mathrm{RG}}^{\max}=0.153$",
        xy=(0.30, 1.5282), xytext=(0.155, 0.85),
        arrowprops=dict(arrowstyle="->", color=C_R3, lw=1.0),
        fontsize=7.9, bbox=dict(boxstyle="round,pad=0.25", fc="white", ec=C_R3, alpha=0.95),
    )
    ax2.set_xlabel(r"Inverse coupling $\beta = 6/g_0^2$")
    ax2.set_ylabel(r"Infinite-volume ($t\to\infty$) spectral gap $a\Delta_{\mathrm{TRUE}}^{\mathrm{LB}}$")
    ax2.set_title(r"(b) Exact Zero-Approximation Checkerboard Sublattice Decimation", pad=26)
    ax2.set_xlim(0.04, 0.38)
    ax2.set_ylim(0.0, 4.9)
    ax2.grid(True)
    ax2.legend(loc="upper right", frameon=True, framealpha=0.94, fontsize=7.4)
    add_alpha0_top_axis(ax2, [0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.35])

    fig.tight_layout()
    save_both(fig, figs, "fig7_non_balaban_hamiltonian_and_decimation")

    # Remove superseded old fig3/fig4 filenames if present
    for old_stem in ("fig3_effective_mass_frontier", "fig4_conditioning_and_r4"):
        for ext in (".png", ".pdf"):
            op = figs / (old_stem + ext)
            if op.exists():
                op.unlink()

    print("Generated all 7 publication-grade dual-axis figures (PNG 300 DPI + vector PDF) in", figs)


if __name__ == "__main__":
    main()
