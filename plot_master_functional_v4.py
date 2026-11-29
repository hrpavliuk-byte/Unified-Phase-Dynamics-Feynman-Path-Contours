#!/usr/bin/env python3
"""
Generate both 4-panel publication-grade verification figures for Paper 1:
Master-Functional Psi[Sigma] v4.0.0 (Concept DOI: 10.5281/zenodo.24406587)
strictly from ../data/results_master_functional_v4_unified.json.

Run in isolated mode:
  python -I code/plot_master_functional_v4.py
"""

from __future__ import annotations

import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def main() -> None:
    here = Path(__file__).resolve().parent
    root = here.parent if here.name == "code" else here
    in_path = (root / "data" / "results_master_functional_v4_unified.json") if (root / "data").is_dir() else (root / "results_master_functional_v4_unified.json")
    data = json.loads(in_path.read_text(encoding="utf-8"))

    plt.rcParams.update({
        "font.size": 9.3,
        "axes.titlesize": 10.2,
        "axes.labelsize": 9.3,
        "legend.fontsize": 7.7,
        "xtick.labelsize": 8.4,
        "ytick.labelsize": 8.4,
        "axes.grid": True,
        "grid.alpha": 0.28,
    })

    # =========================================================================
    # FIGURE 1: SU(3) Non-Abelian Stokes, OS2 Audit, Complex k_0 Map, 2-Loop UV
    # =========================================================================
    fig, axes = plt.subplots(2, 2, figsize=(13.0, 9.2), dpi=200)
    fig.subplots_adjust(left=0.07, right=0.97, top=0.90, bottom=0.08, wspace=0.26, hspace=0.33)

    # (a) SU(3) Non-Abelian Stokes Scaling
    ax = axes[0, 0]
    scan = data["2_nonabelian_stokes_spin_bundles"]["mesh_scaling_scan"]
    hs = np.array([r["h"] for r in scan])
    ax.loglog(hs, [r["err_naive_undressed_exp"] for r in scan], "o-", color="#c0392b", lw=1.9, label=r"Naive undressed $\exp(i\int \mathcal{F})$")
    ax.loglog(hs, [r["err_naive_undressed_prod"] for r in scan], "s--", color="#e67e22", lw=1.6, label="Naive undressed plaquette product")
    ax.loglog(hs, [r["err_dressed_midpoint_exp"] for r in scan], "^-", color="#1f77b4", lw=1.9, label=r"Dressed midpoint $\mathcal{P}_\sigma\exp(i\int U^\dagger \mathcal{F} U)$")
    ax.loglog(hs, [max(r["err_exact_dressed_lasso"], 1e-16) for r in scan], "D:", color="#2ca02c", lw=1.7, label="Exact dressed lasso identity")
    ax.set_xlabel("Plaquette side length $h$")
    ax.set_ylabel(r"Frobenius norm error $\|W_{\mathrm{approx}} - W_{\mathrm{exact}}\|_F$")
    ax.set_title("(a) SU(3) Non-Abelian Stokes: Parallel-Transport Dressing", fontweight="bold")
    ax.legend(loc="lower right", framealpha=0.93)

    # (b) OS2 Hankel-Matrix Reflection Positivity Audit
    ax = axes[0, 1]
    s3 = data["3_os2_and_uv_audit"]
    t_starts = np.array(s3["sliding_window_tau_starts"])
    r1 = np.array([abs(min(w["ratio_min_over_max"], 0.0)) for w in s3["E1_exp_minus_s_k2"]["sliding_window_OS2"]])
    r2 = np.array([abs(min(w["ratio_min_over_max"], 0.0)) for w in s3["E2_exp_minus_s2_k4"]["sliding_window_OS2"]])
    ctrl = abs(s3["control_free_UV_min_eig"] / s3["control_free_UV_max_eig"])
    ax.semilogy(t_starts, np.maximum(r2, 1e-16), "o-", color="#8e44ad", lw=2.0, label=r"Canonical quartic $\mathcal{E}_2 = e^{-s_{\min}^2 k^4}$")
    ax.semilogy(t_starts, np.maximum(r1, 1e-16), "s--", color="#1f77b4", lw=1.8, label=r"Gaussian $\mathcal{E}_1 = e^{-s_{\min} k^2}$")
    ax.axhline(max(ctrl, 1e-17), color="#2ca02c", ls=":", lw=1.7, label=f"Free local propagator control ({ctrl:.1e})")
    ax.set_xlabel(r"Minimum Euclidean separation $\tau_{\min} / \sqrt{s_{\min}}$")
    ax.set_ylabel(r"OS2 violation $|\min(\lambda_{\min}, 0)| / \lambda_{\max}$")
    ax.set_title("(b) OS2 Reflection Positivity: UV Violation & IR Recovery", fontweight="bold")
    ax.set_ylim(5e-17, 1.5e-1)
    ax.legend(loc="upper right", framealpha=0.93)

    # (c) Complex k_0-Plane Map of Re(-s_min^2 k_0^4)
    ax = axes[1, 0]
    xr = np.linspace(-2.2, 2.2, 240)
    KR, KI = np.meshgrid(xr, xr)
    re_exp = np.real(-((KR + 1j * KI) ** 4))
    im = ax.contourf(KR, KI, np.clip(re_exp, -12.0, 12.0), levels=np.linspace(-12, 12, 25), cmap="RdBu_r", extend="both")
    ax.contour(KR, KI, re_exp, levels=[0.0], colors="black", linewidths=1.1, linestyles="--")
    ax.axhline(0, color="navy", lw=1.5, ls="-", label=r"Euclidean axis ($\theta=0$, damped)")
    ax.axvline(0, color="teal", lw=1.5, ls="-.", label=r"Lorentzian axis ($\theta=\pi/2$, damped)")
    ax.text(1.38, 1.38, "Divergent\nwedge\n($45^\\circ$)", color="white", fontweight="bold", ha="center", va="center", fontsize=8.2,
            bbox=dict(boxstyle="round,pad=0.25", fc="#922b21", alpha=0.80, ec="none"))
    ax.set_xlabel(r"$\mathrm{Re}(k_0 \sqrt{s_{\min}})$")
    ax.set_ylabel(r"$\mathrm{Im}(k_0 \sqrt{s_{\min}})$")
    ax.set_title(r"(c) Complex $k_0$-Plane Map of $\mathrm{Re}(-s_{\min}^2 k_0^4)$", fontweight="bold")
    ax.grid(False)
    cbar = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
    cbar.set_label(r"$\mathrm{Re}(-s_{\min}^2 k_0^4)$")
    ax.legend(loc="lower left", fontsize=7.4, framealpha=0.92)

    # (d) 2-Loop Euclidean Goroff-Sagnotti Scaling & Sakharov A_1 Sensitivity
    ax = axes[1, 1]
    gs = s3["goroff_sagnotti_2loop_euclidean_prototype"]
    s_vals = np.array([r["s_min"] for r in gs])
    i_vals = np.array([r["I_GS"] for r in gs])
    c_gs = float(gs[0]["I_GS_times_s3"])
    ax.loglog(s_vals, i_vals, "o", ms=7, color="#d35400", label=r"3D Gauss–Legendre 2-loop $I_{\mathrm{GS}}(s_{\min})$")
    s_line = np.logspace(np.log10(s_vals.min()), np.log10(s_vals.max()), 100)
    ax.loglog(s_line, c_gs / (s_line ** 3), "--", color="#2c3e50", lw=1.6,
              label=r"Exact $C_{\mathrm{GS}}/s_{\min}^3$ ($C_{\mathrm{GS}}=" + f"{c_gs:.3e}$)")
    m = data["5_consistent_e2_regulator"]["field_content_sensitivity"]
    inset_txt = (
        r"Canonical $\mathcal{E}_2$ Induced $G = 24\sqrt{\pi}\,c^3 s_{\min}/(\hbar A_1)$:" + "\n"
        f"• 1 min. scalar: $A_1={m['single_minimal_real_scalar']['A1']:+.0f}$, $A_0={m['single_minimal_real_scalar']['A0']:+.0f}$\n"
        f"• Minimal SM ($\\xi=0$, 45 Weyl): $A_1={m['SM_minimal_Higgs_45_Weyl']['A1']:+.0f}$, $A_0={m['SM_minimal_Higgs_45_Weyl']['A0']:+.0f}$\n"
        f"• SM + $3\\nu_R$ ($\\xi=0$, 48 Weyl): $A_1={m['SM_minimal_Higgs_48_Weyl_3nuR']['A1']:+.0f}$\n"
        f"• Conformal SM ($\\xi=1/6$, 45 Weyl): $A_1={m['SM_conformal_Higgs_45_Weyl']['A1']:+.0f}$ ($G<0$)"
    )
    ax.text(0.04, 0.05, inset_txt, transform=ax.transAxes, fontsize=7.4, va="bottom", ha="left",
            bbox=dict(boxstyle="round,pad=0.35", fc="#f8f9f9", ec="#7f8c8d", alpha=0.94))
    ax.set_xlabel(r"UV area cutoff $s_{\min}$ (dimensionless test units)")
    ax.set_ylabel(r"Euclidean 2-loop integral $I_{\mathrm{GS}}(s_{\min})$")
    ax.set_title(r"(d) 2-Loop Euclidean Goroff–Sagnotti Prototype ($D=6$)", fontweight="bold")
    ax.legend(loc="upper right", framealpha=0.93)

    fig.suptitle(r"Master-Functional $\mathbf{\Psi}[\Sigma]$ v4.0.0: Algebra, Non-Abelian Stokes, OS2, and UV Convergence", fontsize=12.4, fontweight="bold")
    fig.savefig(root / "fig1_algebra_stokes_os2_uv.png", dpi=200)
    plt.close(fig)

    # =========================================================================
    # FIGURE 2: Consistent E_2 Regulator, Internal Time, Collapse 6-Bound Audit
    # =========================================================================
    fig, axes = plt.subplots(2, 2, figsize=(13.6, 9.5), dpi=200)
    fig.subplots_adjust(left=0.075, right=0.925, top=0.90, bottom=0.085, wspace=0.28, hspace=0.35)

    # (a) Mellin Spectral Integrands for I_1 (G) and I_0 (rho_vac)
    ax = axes[0, 0]
    x = np.linspace(0.0, 4.0, 300)
    ax.plot(x, np.exp(-x * x), "b-", lw=2.2, label=r"Canonical $\mathcal{E}_2$: $g(x)=e^{-x^2}$ ($I_1 s_{\min}=\sqrt{\pi}/2$)")
    ax.plot(x, np.exp(-x), "r--", lw=1.7, label=r"Sharp cutoff: $g(x)=e^{-x}$ ($I_1 s_{\min}=1$)")
    ax.plot(x, 0.5 * x * np.exp(-x * x), "c-.", lw=2.0, label=r"Canonical $\mathcal{E}_2$ vac.: $\frac{1}{2}x e^{-x^2}$ ($I_0 s_{\min}^2=1/4$)")
    ax.plot(x, 0.5 * x * np.exp(-x), "m:", lw=1.8, label=r"Sharp cutoff vac.: $\frac{1}{2}x e^{-x}$ ($I_0 s_{\min}^2=1/2$)")
    ax.fill_between(x, 0, np.exp(-x * x), color="#1f77b4", alpha=0.08)
    ax.set_xlim(0, 4.0); ax.set_ylim(0, 1.12)
    ax.set_xlabel(r"Dimensionless spectral eigenvalue $x = s_{\min}\lambda$")
    ax.set_ylabel("Spectral Mellin Integrand")
    ax.set_title(r"(a) Consistent $\mathcal{E}_2$ Regulator ($N_G = 24\sqrt{\pi} = 42.54$)", fontweight="bold")
    ax.legend(loc="upper right", fontsize=7.4, framealpha=0.93)

    # (b) Internal Compton-Phase Clock Universality (m-Cancellation)
    ax = axes[0, 1]
    s6 = data["6_internal_time_and_horizon_scales"]
    sp = s6["m_independence_check"]["species_rates"]
    names_sp = [r"$e^-$", r"$p$", r"$^{28}\mathrm{Si}$", r"$^{133}\mathrm{Cs}$"]
    keys_sp = ["electron", "proton", "Si28_atom", "Cs133_atom"]
    omegas = [sp[k]["omega_C_rad_s"] for k in keys_sp]
    deltas_ppb = [(sp[k]["rate_ratio_dtau_dt"] - 1.0) * 1e9 for k in keys_sp]
    xb = np.arange(len(names_sp))
    ax.bar(xb, omegas, width=0.45, color="#1f77b4", alpha=0.82, label=r"Compton frequency $\omega_C = mc^2/\hbar$ [rad s$^{-1}$]")
    ax.set_yscale("log"); ax.set_ylim(1e20, 5e27)
    ax.set_xticks(xb); ax.set_xticklabels(names_sp, fontsize=9.0)
    ax.set_ylabel(r"Own-Path Compton Frequency $\omega_C$ [rad s$^{-1}$]", color="#124e7a")
    ax2 = ax.twinx()
    ax2.plot(xb, deltas_ppb, "ro-", lw=2.0, ms=7, label=r"Clock shift $(d\tau/dt - 1)$ [ppb] (mass-independent!)")
    ax2.set_ylabel(r"Weak-Field Clock Shift $(d\tau/dt - 1)$ [ppb]", color="#b02a2a")
    ax2.set_ylim(-0.90, -0.55); ax2.grid(False)
    ax.set_title(r"(b) Internal Time: $m$ Cancels to $4.4\times 10^{-16}$ (CERN $+0.20\sigma$)", fontweight="bold")
    ax.legend(loc="upper left", fontsize=7.4, framealpha=0.93)
    ax2.legend(loc="lower right", fontsize=7.4, framealpha=0.93)

    # (c) Six-Bound Collapse Audit: Unregulated/Coherent FAIL vs. Channel III PASS
    ax = axes[1, 0]
    b6 = data["7_collapse_and_six_bound_audit"]["six_empirical_bounds"]
    cats = ["Donadi+21\nX-ray", "Earth\nHeat", "IGM\nProtons", "LISA\nPathfinder", "Fadel+23\n(DP/ph)", "Vinante+20\nCantilever"]
    # Ratio Predicted / Empirical Bound (<1 = PASS, >1 = FAIL)
    fail_ratios = [
        b6["bound_1_Donadi2021"]["excess_markov"],
        b6["bound_2_Earth_heat"]["excess_markov"],
        b6["bound_3_IGM_heating"]["excess_markov"],
        b6["bound_4_LISA_Pathfinder"]["excess_coherent_COM"],
        np.nan,
        b6["bound_6_Vinante2020"]["excess_coherent_COM"],
    ]
    pass_ratios = [
        1.0 / b6["bound_1_Donadi2021"]["margin_dDP"],
        1.0 / b6["bound_2_Earth_heat"]["margin_dDP_proton"],
        1.0 / b6["bound_3_IGM_heating"]["margin_dDP"],
        1.0 / b6["bound_4_LISA_Pathfinder"]["margin_local_3D_DP"],
        1.0 / b6["bound_5_Fadel_and_Optomech"]["margin_Fadel_phonon"],
        1.0 / b6["bound_6_Vinante2020"]["margin_local_3D_DP"],
    ]
    xc = np.arange(len(cats)); w = 0.36
    ax.bar(xc - w / 2, fail_ratios, width=w, color="#d62728", alpha=0.85, label="Unregulated Markov / Coherent COM (FAIL)")
    ax.bar(xc + w / 2, pass_ratios, width=w, color="#2ca02c", alpha=0.88, label="Channel III Colored+Dissipative 3D DP (PASS)")
    ax.axhline(1.0, color="k", ls="--", lw=1.4, label="Experimental 95% CL Limit (Ratio = 1)")
    ax.set_yscale("log"); ax.set_ylim(1e-13, 5e25)
    ax.set_xticks(xc); ax.set_xticklabels(cats, fontsize=7.8)
    ax.set_ylabel("Predicted / Experimental Bound (log)")
    ax.set_title("(c) Six-Bound Collapse Audit (All 6/6 Pass in Channel III)", fontweight="bold")
    ax.legend(loc="upper left", fontsize=7.2, framealpha=0.93)

    # (d) Exact 3D Granular Design Space for tau_crit = 9.97 ms (28Si vs 197Au)
    ax = axes[1, 1]
    des = data["7_collapse_and_six_bound_audit"]["ec1_3d_designs_tau_9p97ms"]
    pts_d = [
        (r"$^{28}\mathrm{Si}$ ($d\gg 2R_0$)", des["Si28_d_gg_2R"]["R0_um"], des["Si28_d_gg_2R"]["M_crit_amu"], "#1f77b4", "o", (8, -14)),
        (r"$^{28}\mathrm{Si}$ ($d=2R_0$)", des["Si28_d_eq_2R"]["R0_um"], des["Si28_d_eq_2R"]["M_crit_amu"], "#17becf", "s", (8, 8)),
        (r"$^{28}\mathrm{Si}$ ($\Delta x=8.5\,$nm)", des["Si28_dx_8p5nm"]["R0_um"], des["Si28_dx_8p5nm"]["M_crit_amu"], "#003f7f", "^", (-95, -16)),
        (r"$^{197}\mathrm{Au}$ ($d\gg 2R_0$)", des["Au197_d_gg_2R"]["R0_um"], des["Au197_d_gg_2R"]["M_crit_amu"], "#d95f02", "o", (-10, -18)),
        (r"$^{197}\mathrm{Au}$ ($d=2R_0$)", des["Au197_d_eq_2R"]["R0_um"], des["Au197_d_eq_2R"]["M_crit_amu"], "#e6ab02", "s", (-16, 14)),
        (r"$^{197}\mathrm{Au}$ ($\Delta x=8.5\,$nm)", des["Au197_dx_8p5nm"]["R0_um"], des["Au197_dx_8p5nm"]["M_crit_amu"], "#a63603", "^", (-98, 6)),
    ]
    for lbl, rv, mv, col, mk, off in pts_d:
        ax.scatter([rv], [mv], s=78, color=col, marker=mk, edgecolor="k", zorder=5)
        ax.annotate(lbl, (rv, mv), xytext=off, textcoords="offset points", fontsize=7.6, fontweight="bold", color=col,
                    arrowprops=dict(arrowstyle="-", color=col, lw=0.8, alpha=0.7))
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlim(0.25, 65.0); ax.set_ylim(8.0e11, 8e17)
    ax.set_xlabel(r"Critical Sphere Radius $R_0$ [$\mu\mathrm{m}$]")
    ax.set_ylabel(r"Critical Mass $M_{\mathrm{crit}}$ [amu] ($\tau_{\mathrm{crit}} = 9.97\,$ms)")
    ax.set_title(r"(d) Exact 3D Granular Collapse Design Points ($r_{\mathrm{loc}} = 0.205\,$pm)", fontweight="bold")

    fig.suptitle(r"Master-Functional $\mathbf{\Psi}[\Sigma]$ v4.0.0: $\mathcal{E}_2$ Spectral Unification, Internal Time, and Collapse Audit", fontsize=12.3, fontweight="bold")
    fig.savefig(root / "fig2_e2_regulator_internal_time_collapse.png", dpi=200)
    plt.close(fig)
    print("[PASS] Generated fig1_algebra_stokes_os2_uv.png and fig2_e2_regulator_internal_time_collapse.png")


if __name__ == "__main__":
    main()
