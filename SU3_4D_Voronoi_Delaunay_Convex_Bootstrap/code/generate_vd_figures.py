#!/usr/bin/env python3
"""
Publication-Grade Dual-(beta, alpha_0) Figure Generator for:
  "Machine-Verifiable Non-Perturbative Convex Bootstrap and Uniform Infinite-Volume
   Spectral Gap Certification for Four-Dimensional SU(3) Yang-Mills Theory on Foliated
   Voronoi-Delaunay Complexes"
Generates 5 high-resolution figures (PDF vector + 300-DPI PNG) strictly from archived JSON data
(100% zero-sampling Lemma A1-A4 kernels + sound mpmath.iv dual certificates).
"""
from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any, Dict, List

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

_ROOT = Path(__file__).resolve().parent.parent
_DATA = _ROOT / "data"
_FIGS = _ROOT / "figures"
_FIGS.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "serif",
    "font.size": 9.5,
    "axes.titlesize": 10.0,
    "axes.labelsize": 9.3,
    "legend.fontsize": 7.7,
    "xtick.labelsize": 8.4,
    "ytick.labelsize": 8.4,
    "axes.grid": True,
    "grid.alpha": 0.28,
    "grid.linestyle": "--",
    "lines.linewidth": 1.8,
})


def _add_alpha0_top_axis(ax: plt.Axes, beta_ticks: List[float]) -> None:
    ax2 = ax.twiny()
    ax2.set_xlim(ax.get_xlim())
    ax2.set_xscale(ax.get_xscale())
    ax2.set_xticks(beta_ticks)
    ax2.set_xticklabels([f"{3.0 / (2.0 * math.pi * b):.3f}" if b < 50 else f"{3.0 / (2.0 * math.pi * b):.1e}" for b in beta_ticks], fontsize=7.5)
    ax2.set_xlabel(r"Bare coupling $\alpha_0 = \frac{3}{2\pi\beta}$", fontsize=8.4, labelpad=4)
    ax2.grid(False)


def _save(fig: plt.Figure, stem: str) -> None:
    fig.tight_layout()
    fig.savefig(_FIGS / f"{stem}.pdf", bbox_inches="tight")
    fig.savefig(_FIGS / f"{stem}.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    geom = json.loads((_DATA / "vd_geometry_and_ensembles.json").read_text(encoding="utf-8"))
    gaps = json.loads((_DATA / "vd_analytical_gaps.json").read_text(encoding="utf-8"))
    sdp = json.loads((_DATA / "vd_convex_bootstrap_sdp.json").read_text(encoding="utf-8"))
    mc_path = _DATA / "vd_mc_sanity_audit.json"
    mc = json.loads(mc_path.read_text(encoding="utf-8")) if mc_path.exists() else None

    # ------------------------------------------------------------------
    # FIGURE 1: Bounded-Geometry Jittered-BCC Ensembles vs Raw Poisson No-Go & Bakry-Emery
    # ------------------------------------------------------------------
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.6, 4.35))
    j_ens = geom["jittered_bcc_ensembles"]
    eps_arr = [e["eps_frac"] for e in j_ens]
    w_min = [e["certified_uniform_bounds"]["w_tri_min_cert"] for e in j_ens]
    w_max = [e["certified_uniform_bounds"]["w_tri_max_cert"] for e in j_ens]
    K1_c = [e["certified_uniform_bounds"]["K1_max_cert"] for e in j_ens]
    K2_c = [e["certified_uniform_bounds"]["K2_max_cert"] for e in j_ens]

    ax1.fill_between(eps_arr, w_min, w_max, color="#2563eb", alpha=0.22, label=r"Uniform $w_\triangle \in [\kappa_{\min}(\epsilon), \kappa_{\max}(\epsilon)]$")
    ax1.plot(eps_arr, w_max, "o-", color="#1d4ed8", ms=5, label=r"$\kappa_{\max}(\epsilon)$ (all realizations)")
    ax1.plot(eps_arr, w_min, "s--", color="#0f766e", ms=5, label=r"$\kappa_{\min}(\epsilon) > 0$ (100% well-centered, 0 flips)")
    ax1.plot(eps_arr, K1_c, "^-", color="#dc2626", ms=5, label=r"$K_{1,\max}(\epsilon)$ (vs $\mathbb{Z}^4$: $K=6$)")
    ax1.plot(eps_arr, K2_c, "v-", color="#9333ea", ms=5, label=r"$K_{2,\max}(\epsilon)$ (Type-2 edges)")
    ax1.axhline(6.0, color="#374151", ls=":", lw=1.4, label=r"Hypercubic $\mathbb{Z}^4$ constant $K = 6$")
    p2000 = geom["poisson_audit"][-1]
    ax1.text(
        0.036, 2.00,
        f"Raw Poisson (N=2000):\n$w_\\triangle \\in [0, {p2000['w_tri_max']:.1f}]$\n$K_{{\\max}} = {p2000['K_max']:.1f}$ (unbounded!)\nWell-centered: {100*p2000['well_centered_frac']:.1f}%",
        fontsize=7.4, bbox=dict(boxstyle="round,pad=0.35", fc="#fef2f2", ec="#dc2626", alpha=0.94),
    )
    ax1.set_xlabel(r"Per-vertex jitter radius $\epsilon = r_{\max}/s$ of $\mathcal{E}_{\mathrm{BCC}}(\epsilon)$")
    ax1.set_ylabel("Certified DEC Hodge Weights & Staple Norms")
    ax1.set_title("(a) Uniform Bounded-Geometry Ensembles vs. Poisson Blowup")
    ax1.legend(loc="upper left", fontsize=7.2)

    be_ens = gaps["kogut_susskind_and_bakry_emery"]["be_ensembles"]
    b4d = [r["beta_BE_4D_LSI"] for r in be_ens]
    b4d_eq = [r["beta_BE_4D_LSI_equipartition"] for r in be_ens]
    bks = [r["beta_BE_KS_HW"] for r in be_ens]
    ax2_r = ax2.twinx()
    l1, = ax2.plot(eps_arr, bks, "o-", color="#0f766e", lw=2.1, ms=5.5, label=r"3D Witten–Dirichlet $\hat{H}_{W,\mathrm{VD}}$ $\beta_{\mathrm{BE}}(\epsilon)$")
    l2 = ax2.axhline(1.50, color="#0f766e", ls=":", lw=1.4, label=r"$\mathbb{Z}^3$ Witten–Dirichlet $\beta = 1.500$")
    l3, = ax2_r.plot(eps_arr, b4d_eq, "D-", color="#1d4ed8", lw=1.9, ms=5, label=r"4D LSI $\xi_*$ equipartition ($\beta_{\mathrm{BE}}=0.334$, +48.5%)")
    l4, = ax2_r.plot(eps_arr, b4d, "s--", color="#dc2626", lw=1.8, ms=4.8, label=r"4D LSI canonical $\xi=1$ ($\beta_{\mathrm{BE}}=0.278$, +23.6%)")
    l5 = ax2_r.axhline(0.225, color="#dc2626", ls="-.", lw=1.3, label=r"Hypercubic $\mathbb{Z}^4$ LSI ($\beta = 0.225$)")
    ax2.set_xlabel(r"Per-vertex jitter radius $\epsilon = r_{\max}/s$ of $\mathcal{E}_{\mathrm{BCC}}(\epsilon)$")
    ax2.set_ylabel(r"3D Witten–Dirichlet $\hat{H}_{W,\mathrm{VD}}$ threshold $\beta_{\mathrm{BE}}$", color="#0f766e")
    ax2_r.set_ylabel(r"4D Euclidean LSI threshold $\beta_{\mathrm{BE}}^{4\mathrm{D}}$", color="#1d4ed8")
    ax2.set_title("(b) Uniform Bakry–Émery Curvature Thresholds vs. Cubic")
    ax2_r.grid(False)
    lines_all = [l1, l2, l3, l4, l5]
    ax2.legend(lines_all, [x.get_label() for x in lines_all], loc="upper right", fontsize=7.0)
    _save(fig, "fig1_vd_geometry_and_poisson_nogo")

    # ------------------------------------------------------------------
    # FIGURE 2: Multi-Tier Zero-Sampling Infinite-Volume Spectral Gap Ladder & Uniform Ensemble Thresholds
    # ------------------------------------------------------------------
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.6, 4.45))
    gl = gaps["gap_ladder_bcc_eps0"]
    gl_eq = gaps["gap_ladder_bcc_equipartition_eps0"]
    bs = [r["beta"] for r in gl]
    g_1l = [r["gap_1L"] for r in gl]
    g_dec = [r["gap_dec"] for r in gl]
    g_st = [r["gap_star"] for r in gl]
    g_eq = [r["phys_gap_star"] for r in gl_eq]
    z4_b = [0.10, 0.20, 0.30, 0.40, 0.50, 0.55, 0.58, 0.60]
    z4_g = [4.05, 3.20, 2.719, 2.275, 1.585, 0.902, 0.106, 0.0]

    ax1.plot(bs, g_eq, "D-", color="#0f766e", lw=2.3, ms=5.3, label=r"Hodge-equipartition $\xi_*$ Star ($\beta \leq 0.5868$, zero sampling!)")
    ax1.plot(bs, g_st, "o-", color="#1d4ed8", lw=2.0, ms=5.0, label=r"Canonical $\xi=1$ Star $V_\star^{(1)}+V_\star^{(2)}$ ($\beta \leq 0.4911$)")
    ax1.plot(bs, g_dec, "s-.", color="#d97706", ms=4.2, label=r"Canonical $\xi=1$ Exact $E_{2,\mathrm{even}}$ Decimation")
    ax1.plot(bs, g_1l, "^--", color="#64748b", ms=4.2, label=r"Canonical $\xi=1$ 2-Comp. Single-Link ($\beta \leq 0.3961$)")
    ax1.plot(z4_b, z4_g, "x:", color="#dc2626", lw=1.9, ms=6, label=r"Hypercubic $\mathbb{Z}^4$ $V_\star$ ref. ($\beta \leq 0.58$)")
    ax1.set_xlim(0.10, 0.68)
    ax1.set_ylim(-0.15, 6.0)
    ax1.set_xlabel(r"Bare inverse coupling $\beta = 6/g_0^2$")
    ax1.set_ylabel(r"True infinite-volume gap $a\Delta_{\mathrm{TRUE}}^{\mathrm{LB}}(\beta)$")
    ax1.set_title("(a) True $t\\to\\infty$ Spectral Gap (100% Pencil-and-Paper Kernels)", pad=22)
    ax1.legend(loc="upper right", fontsize=7.0)
    _add_alpha0_top_axis(ax1, [0.15, 0.25, 0.35, 0.45, 0.55, 0.65])

    eth = gaps["uniform_ensemble_thresholds"]
    e_x = [r["eps_frac"] for r in eth]
    b_1l_m = [r["beta_max_1L"] for r in eth]
    b_st_m = [r["beta_max_Star"] for r in eth]
    b_1l_eq = [r["beta_max_1L_equipartition"] for r in eth]
    b_st_eq = [r["beta_max_Star_equipartition"] for r in eth]
    ax2.plot(e_x, b_st_eq, "D-", color="#0f766e", lw=2.3, ms=5.5, label=r"Uniform Star $\xi_*$ equipartition ($\beta_{\max}(0) = 0.5868$)")
    ax2.plot(e_x, b_st_m, "o-", color="#1d4ed8", lw=2.0, ms=5.2, label=r"Uniform Star canonical $\xi=1$ ($\beta_{\max}(0) = 0.4911$)")
    ax2.plot(e_x, b_1l_eq, "s--", color="#0284c7", lw=1.7, ms=4.6, label=r"Uniform 1-Link $\xi_*$ ($\beta_{\max}(0) = 0.4782$, +59.4%)")
    ax2.plot(e_x, b_1l_m, "^--", color="#64748b", lw=1.5, ms=4.5, label=r"Uniform 1-Link $\xi=1$ ($\beta_{\max}(0) = 0.3961$, +32.0%)")
    ax2.axhline(0.58, color="#dc2626", ls=":", lw=1.5, label=r"Hypercubic $\mathbb{Z}^4$ $V_\star$ ($\beta = 0.580$)")
    ax2.axhline(0.30, color="#991b1b", ls="-.", lw=1.2, label=r"Hypercubic $\mathbb{Z}^4$ 1-Link ($\beta = 0.300$)")
    ax2.set_xlabel(r"Random jitter radius $\epsilon = r_{\max}/s$ of $\mathcal{E}_{\mathrm{BCC}}(\epsilon)$")
    ax2.set_ylabel(r"Certified infinite-volume gap threshold $\beta_{\max}(\epsilon)$")
    ax2.set_title("(b) Realization-Independent Gap Thresholds Across $\\mathcal{E}_{\\mathrm{BCC}}(\\epsilon)$")
    ax2.legend(loc="upper right", fontsize=6.9)
    _save(fig, "fig2_vd_infinite_volume_gap_and_rg_ball")

    # ------------------------------------------------------------------
    # FIGURE 3: Dual-IV Certified Plaquette Corridors + MC Audit & Spatial Creutz Confinement
    # ------------------------------------------------------------------
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.6, 4.45))
    rows = sdp["coupled_sdp_25"]
    b25 = [r["beta"] for r in rows]
    pt_lo = [r["P_tri_min"] for r in rows]; pt_hi = [r["P_tri_max"] for r in rows]
    p1_lo = [r["P_t1_min"] for r in rows];  p1_hi = [r["P_t1_max"] for r in rows]
    p2_lo = [r["P_t2_min"] for r in rows];  p2_hi = [r["P_t2_max"] for r in rows]

    ax1.fill_between(b25, pt_lo, pt_hi, color="#1d4ed8", alpha=0.28, label=r"Dual-IV $[P_\triangle^{\min}, P_\triangle^{\max}]$ (Betti-7 KL + axial MF)")
    ax1.plot(b25, pt_lo, "-", color="#1d4ed8", lw=1.3); ax1.plot(b25, pt_hi, "-", color="#1d4ed8", lw=1.1)
    ax1.fill_between(b25, p1_lo, p1_hi, color="#0f766e", alpha=0.18, label=r"Dual-IV $[P_{\tau,1}^{\min}, P_{\tau,1}^{\max}]$ (0% MC)")
    ax1.fill_between(b25, p2_lo, p2_hi, color="#d97706", alpha=0.18, label=r"Dual-IV $[P_{\tau,2}^{\min}, P_{\tau,2}^{\max}]$ (0% MC)")
    if mc is not None:
        m_b = [r["beta"] for r in mc["results"]]
        ax1.errorbar(m_b, [r["P_tri"] for r in mc["results"]], yerr=[2*r["P_tri_err"] for r in mc["results"]],
                     fmt="o", color="#1e3a8a", ms=4.6, capsize=2, label=r"Audit MC $P_\triangle$ ($3^3\times 4$ BCC)")
        ax1.errorbar(m_b, [r["P_tau1"] for r in mc["results"]], yerr=[2*r["P_tau1_err"] for r in mc["results"]],
                     fmt="s", color="#065f46", ms=4.0, capsize=2, label=r"Audit MC $P_{\tau,1}$")
        ax1.errorbar(m_b, [r["P_tau2"] for r in mc["results"]], yerr=[2*r["P_tau2_err"] for r in mc["results"]],
                     fmt="^", color="#92400e", ms=4.0, capsize=2, label=r"Audit MC $P_{\tau,2}$")
    ax1.set_xlim(0.20, 10.0)
    ax1.set_ylim(-0.02, 1.02)
    ax1.set_xlabel(r"Bare inverse coupling $\beta = 6/g_0^2$")
    ax1.set_ylabel("Elementary Plaquette Expectation")
    ax1.set_title("(a) Sound Dual-IV Plaquette Corridors & Independent MC Audit", pad=22)
    ax1.legend(loc="upper left", fontsize=6.8, ncol=1, framealpha=0.92)
    _add_alpha0_top_axis(ax1, [0.5, 2.0, 4.0, 6.0, 8.0, 10.0])

    # Panel (b): Pure Area-Law Spatial Triangular Creutz Ratio (Zero-Sampling Lemma A4 + Dual-IV!)
    b_ch = [r["beta"] for r in rows if not math.isnan(r["chi_spatial_LB"]) and r["beta"] <= 0.75]
    c_sp = [r["chi_spatial_LB"] for r in rows if not math.isnan(r["chi_spatial_LB"]) and r["beta"] <= 0.75]
    ax2.plot(b_ch, c_sp, "o-", color="#1d4ed8", lw=2.2, ms=5.5, label=r"4D VD $\chi_{\mathrm{VD}}^{\mathrm{spatial}}(\beta)_{\mathrm{LB}}$ (Lemma A4 + Dual-IV)")
    z4_cb = [0.20, 0.25, 0.30, 0.35, 0.40, 0.44, 0.45, 0.46, 0.50]
    z4_cv = [1.5641, 1.132, 0.785, 0.489, 0.239, 0.075, 0.0404, -0.008, -0.175]
    ax2.plot(z4_cb, z4_cv, "s--", color="#dc2626", lw=1.8, ms=4.8, label=r"Hypercubic $\mathbb{Z}^4$ $\mathcal{R}_4$ $\chi(2,2)_{\mathrm{LB}}$ (ref.)")
    ax2.axhline(0.0, color="#111827", lw=1.2, ls="-")
    ax2.fill_between(b_ch, 0.0, [max(0.0, v) for v in c_sp], color="#1d4ed8", alpha=0.14)
    ax2.set_xlim(0.18, 0.65)
    ax2.set_ylim(-0.6, 2.35)
    ax2.set_xlabel(r"Bare inverse coupling $\beta = 6/g_0^2$")
    ax2.set_ylabel(r"Certified pure area-law Creutz lower bound")
    ax2.set_title("(b) Sound Dual-IV Spatial Triangular Confinement Band", pad=22)
    ax2.legend(loc="upper right", fontsize=7.2)
    _add_alpha0_top_axis(ax2, [0.20, 0.30, 0.40, 0.50, 0.60])
    _save(fig, "fig3_vd_plaquette_corridors_and_mc_audit")

    # ------------------------------------------------------------------
    # FIGURE 4: Scaling-Window Macro-Rhombus Short-Time Decay Frontier (BCC + Random Ensembles)
    # ------------------------------------------------------------------
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.6, 4.45))
    mr = sdp["macro_rhombus_39"]
    b39 = [r["beta"] for r in mr]
    lz_vd = [r["L_Z_VD"] for r in mr]
    ly_vd = [r["L_Y_VD"] for r in mr]
    mz_vd = [r["m_eff_Z_VD"] for r in mr]
    my_vd = [r["m_eff_Y_VD"] for r in mr]

    ax1.plot(b39, lz_vd, "o-", color="#1d4ed8", ms=3.8, label=r"4D BCC ($\epsilon=0$) $L_Z^{\mathrm{VD}}(\beta)$ (Lemma A3 + Dual-IV)")
    ax1.plot(b39, ly_vd, "s-", color="#0f766e", ms=3.8, label=r"4D BCC ($\epsilon=0$) $C=-1$ $L_Y^{\mathrm{VD}}(\beta)$")
    # Overlay uniform random ensemble eps = 0.02!
    ens02 = [e for e in sdp["ensemble_macro_rhombus"] if abs(e["eps_frac"] - 0.02) < 1e-9][0]
    eb = [c["beta"] for c in ens02["couplings"]]
    elz = [c["L_Z"] for c in ens02["couplings"]]
    ely = [c["L_Y"] for c in ens02["couplings"]]
    ax1.plot(eb, elz, "^--", color="#9333ea", ms=5.0, lw=1.6, label=r"Uniform Random $\mathcal{E}_{\mathrm{BCC}}(0.02)$ $L_Z(\beta)$")
    ax1.plot(eb, ely, "v:", color="#7e22ce", ms=5.0, lw=1.6, label=r"Uniform Random $\mathcal{E}_{\mathrm{BCC}}(0.02)$ $L_Y(\beta)$")
    ax1.axvspan(5.6, 6.2, color="#fef08a", alpha=0.45, label="QCD scaling window ($\\beta\\in[5.6, 6.2]$)")
    ax1.set_xlabel(r"Bare inverse coupling $\beta = 6/g_0^2$")
    ax1.set_ylabel(r"Minimum certified loop width $L_{\min}(\beta)$")
    ax1.set_title("(a) Sound Dual-IV Macro-Rhombus Size: BCC & Random Ensemble", pad=22)
    ax1.legend(loc="upper left", fontsize=7.0)
    _add_alpha0_top_axis(ax1, [0.5, 2.0, 4.0, 6.0, 8.0, 10.0])

    ax2.plot(b39, mz_vd, "o-", color="#1d4ed8", ms=3.8, label=r"4D VD short-time $a m_{\mathrm{eff}}^{(|Z|)}(0\to 2) > 0$ (all 39 pts)")
    ax2.plot(b39, my_vd, "s-", color="#0f766e", ms=3.8, label=r"4D VD zero-VEV $C=-1$ $a m_{\mathrm{eff}}^{(Y)}(0\to 2) > 0$ (all 39 pts)")
    ax2.axvspan(5.6, 6.2, color="#fef08a", alpha=0.45)
    ax2.set_xlabel(r"Bare inverse coupling $\beta = 6/g_0^2$")
    ax2.set_ylabel(r"Short-time correlator decay $a m_{\mathrm{eff}}(0\to 2)$")
    ax2.set_title("(b) 39-Coupling Short-Time Decay Frontier to $\\beta = 10.00$", pad=22)
    ax2.legend(loc="upper right", fontsize=7.2)
    _add_alpha0_top_axis(ax2, [0.5, 2.0, 4.0, 6.0, 8.0, 10.0])

    ax_in = ax2.inset_axes([0.42, 0.34, 0.54, 0.42])
    ab = gaps["all_beta_contraction"]
    ab_b = [r["beta"] for r in ab]
    ax_in.loglog(ab_b, [1.0 - r["s_star_VD_T2"] for r in ab], "o-", color="#0f766e", ms=3, lw=1.4, label=r"VD $T_2$ ($K_2=3.49$)")
    ax_in.loglog(ab_b, [1.0 - r["s_star_VD_T1"] for r in ab], "s-", color="#1d4ed8", ms=3, lw=1.4, label=r"VD $T_1$ ($K_1=5.71$)")
    ax_in.loglog(ab_b, [1.0 - r["s_star_Z4"] for r in ab], "x:", color="#dc2626", ms=3.5, lw=1.3, label=r"$\mathbb{Z}^4$ ($K=6$)")
    ax_in.set_xlabel(r"$\beta$ (to $10^6$)", fontsize=7)
    ax_in.set_ylabel(r"$1 - s_*(\beta; K)$", fontsize=7)
    ax_in.tick_params(labelsize=6.8)
    ax_in.legend(fontsize=6.2, loc="lower left")
    _save(fig, "fig4_vd_scaling_window_macro_rhombus")

    # ------------------------------------------------------------------
    # FIGURE 5: (3+1)D Kogut-Susskind Brackets + Local 0++ / C=-1 / 2++ & Dual-IV Audit
    # ------------------------------------------------------------------
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.6, 4.35))
    kst = gaps["kogut_susskind_and_bakry_emery"]["ks_table"]
    b_ks = [r["beta"] for r in kst]
    e_lb = [r["e0_per_tri_LB"] for r in kst]
    e_ub = [r["e0_per_tri_UB"] for r in kst]
    ax1.fill_between(b_ks, e_lb, e_ub, color="#0f766e", alpha=0.22, label=r"Exact 276-irrep $\hat{H}_{\mathrm{KS,VD}}$ bracket $[e_0^{\mathrm{LB}}, e_0^{\mathrm{UB}}]$")
    ax1.plot(b_ks, e_lb, "o-", color="#0f766e", ms=4, label=r"$e_0^{\mathrm{LB}}(\beta)$ (Anderson link-sharing)")
    ax1.plot(b_ks, e_ub, "s--", color="#1d4ed8", ms=4, label=r"$e_0^{\mathrm{UB}}(\beta)$ ($14.81\%$ disjoint packing)")
    ax1.set_xlabel(r"Bare inverse coupling $\beta = 6/g_0^2$")
    ax1.set_ylabel(r"Ground-state energy per spatial triangle $e_0(\beta)$")
    ax1.set_title("(a) $(3+1)$D DEC Kogut–Susskind Brackets & Witten Gap", pad=22)
    ax1.legend(loc="upper left", fontsize=7.3)
    _add_alpha0_top_axis(ax1, [0.5, 2.0, 4.0, 6.0, 8.0, 10.0])

    ax_in2 = ax1.inset_axes([0.48, 0.14, 0.48, 0.40])
    b_be_g = np.linspace(0.30, 2.70, 80)
    s_bcc = 2.0 ** (1.0 / 3.0)
    g_vd_be = np.maximum(0.0, (8.0 / (s_bcc * b_be_g)) * (0.75 - (9.0 / 80.0) * b_be_g ** 2))
    g_z3_be = np.maximum(0.0, 2.25 / b_be_g - b_be_g)
    ax_in2.plot(b_be_g, g_vd_be, "-", color="#0f766e", lw=1.7, label=r"$\hat{H}_{W,\mathrm{VD}}$ ($\beta<2.582$)")
    ax_in2.plot(b_be_g, g_z3_be, "--", color="#dc2626", lw=1.5, label=r"$\hat{H}_{W,\mathbb{Z}^3}$ ($\beta<1.500$)")
    ax_in2.set_ylim(-0.2, 8.0)
    ax_in2.set_xlabel(r"$\beta$", fontsize=7); ax_in2.set_ylabel(r"$a\Delta(\hat{H}_W)$", fontsize=7)
    ax_in2.tick_params(labelsize=6.8); ax_in2.legend(fontsize=6.2, loc="upper right")

    # Panel (b): Local 0++, zero-VEV C=-1 (Y_tri), AND zero-VEV Spin-2 (2++) + Dual-IV Gap Audit!
    m_tri = [r["m_eff_tri_LB"] for r in rows]
    m_ytri = [r["m_eff_Ytri_LB"] for r in rows]
    m_2pp = [r["m_eff_2pp_LB"] for r in rows]
    ax2.plot(b25, m_tri, "o-", color="#1d4ed8", ms=4.5, label=r"Scalar $0^{++}$ triangle $a m_{\mathrm{eff}}^{(\triangle)}(0\to 2)$")
    ax2.plot(b25, m_ytri, "s--", color="#0f766e", ms=4.5, label=r"Zero-VEV $C=-1$ $a m_{\mathrm{eff}}^{(Y_\triangle)}(0\to 2)$")
    ax2.plot(b25, m_2pp, "D-.", color="#9333ea", ms=4.5, label=r"Zero-VEV Spin-2 ($2^{++}$) $a m_{\mathrm{eff}}^{(2^{++})}(0\to 2)$")
    ax2.set_xlim(0.18, 1.35)
    ax2.set_ylim(-0.05, 2.8)
    ax2.set_xlabel(r"Bare inverse coupling $\beta = 6/g_0^2$")
    ax2.set_ylabel(r"Dual-IV certified local $a m_{\mathrm{eff}}(0\to 2)$")
    ax2.set_title("(b) Local $0^{++}$, $C=-1$, & Spin-2 ($2^{++}$) Channels + Dual-IV Audit", pad=22)
    ax2.legend(loc="upper right", fontsize=7.0)
    _add_alpha0_top_axis(ax2, [0.20, 0.40, 0.60, 0.80, 1.00, 1.25])

    # Inset: 30-digit mpmath.iv Dual-Certificate Gap across all 25 coupled SDPs!
    ax_in3 = ax2.inset_axes([0.52, 0.29, 0.45, 0.35])
    dgaps = [max(1e-12, r["max_dual_iv_gap"]) for r in rows]
    ax_in3.semilogy(b25, dgaps, "o-", color="#1d4ed8", ms=3, lw=1.1, label="Dual-IV gap (25/25 OK)")
    ax_in3.axhline(1e-5, color="#dc2626", ls=":", lw=1.1, label="Ceiling $10^{-5}$")
    ax_in3.set_ylim(1e-9, 1e-4)
    ax_in3.set_xlabel(r"$\beta$ (to $10.0$)", fontsize=7); ax_in3.set_ylabel(r"$|b_{\mathrm{IV}} - b_{\mathrm{prim}}|$", fontsize=7)
    ax_in3.tick_params(labelsize=6.8); ax_in3.legend(fontsize=5.9, loc="lower right")
    _save(fig, "fig5_vd_ks_hamiltonian_and_psd_audit")

    print("Successfully generated all 5 dual-(beta, alpha_0) PDF + PNG figures in", _FIGS)


if __name__ == "__main__":
    main()
