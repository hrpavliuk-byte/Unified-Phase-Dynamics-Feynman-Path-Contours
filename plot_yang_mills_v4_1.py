#!/usr/bin/env python3
"""
Generate both clean publication figures for Paper 2: 4D SU(3) Yang-Mills v4.1.0
(Concept DOI: 10.5281/zenodo.24315867) strictly from results_yang_mills_v4_1.json.

Run in isolated mode:
  python -I code/plot_yang_mills_v4_1.py
"""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def main() -> None:
    here = Path(__file__).resolve().parent
    root = here.parent if here.name == "code" else here
    in_path = (root / "data" / "results_yang_mills_v4_1.json") if (root / "data").is_dir() else (root / "results_yang_mills_v4_1.json")
    d = json.loads(in_path.read_text(encoding="utf-8"))

    plt.rcParams.update({
        "font.size": 9.4,
        "axes.titlesize": 10.3,
        "axes.labelsize": 9.4,
        "legend.fontsize": 7.8,
        "xtick.labelsize": 8.5,
        "ytick.labelsize": 8.5,
        "axes.grid": True,
        "grid.alpha": 0.26,
    })

    s1 = d["1_heat_kernel_and_os2"]
    s2 = d["2_center_vortex_area_law"]
    s3 = d["3_flux_tube_model"]
    s4 = d["4_rg_dimensional_transmutation"]
    emp = s3["empirical_comparison"]

    # =========================================================================
    # FIGURE 1: Lattice Heat-Kernel Positivity & Z_3 Center-Vortex Area Law
    # =========================================================================
    fig, axes = plt.subplots(1, 2, figsize=(13.0, 4.9), dpi=200)
    fig.subplots_adjust(left=0.07, right=0.97, top=0.84, bottom=0.14, wspace=0.26)

    # (a) Strictly positive SU(3) heat-kernel character weights at beta=6.0
    ax = axes[0]
    irreps = s1["heat_kernel_irreps"]
    c2s = np.array([r["C2"] for r in irreps])
    ws = np.array([r["weight_beta6"] for r in irreps])
    tr_cols = ["#1f77b4" if r["triality"] == 0 else "#d95f02" for r in irreps]
    ax.scatter(c2s, ws, s=68, c=tr_cols, edgecolor="k", zorder=5)
    # Annotate first 5 low-lying irreps cleanly
    ann_map = {
        (0, 0): ("(0,0) dim 1", (8, -2)),
        (1, 0): ("(1,0),(0,1) dim 3", (8, -6)),
        (1, 1): ("(1,1) adj dim 8", (-54, 12)),
        (2, 0): ("(2,0),(0,2) dim 6", (8, -10)),
        (3, 0): ("(3,0),(0,3) dim 10", (10, -4)),
    }
    for r in irreps:
        key = (r["p"], r["q"])
        if key in ann_map:
            lbl, off = ann_map[key]
            ax.annotate(lbl, (r["C2"], r["weight_beta6"]), xytext=off, textcoords="offset points", fontsize=7.5, fontweight="bold", color="#222222")
    ax.scatter([], [], s=55, c="#1f77b4", edgecolor="k", label=r"Triality $k=0$ ($\mathbb{Z}_3$-neutral)")
    ax.scatter([], [], s=55, c="#d95f02", edgecolor="k", label=r"Triality $k=1,2$ ($\mathbb{Z}_3$-charged)")
    ax.set_xlabel(r"Quadratic Casimir $C_2(p, q)$")
    ax.set_ylabel(r"Character Weight $d_R\,e^{-C_2(R)/(2\beta)}$ ($\beta = 6.0$)")
    ax.set_yscale("log"); ax.set_ylim(0.6, 55.0); ax.set_xlim(-0.8, 16.5)
    ax.set_title("(a) Strict Positivity of Lattice $SU(3)$ Heat-Kernel Weights", fontweight="bold")
    ax.legend(loc="upper left", framealpha=0.93)

    # (b) Z_3 Center-Vortex Area Law vs Adjoint Screening
    ax = axes[1]
    A_fm2 = np.array(s2["A_grid_fm2"])
    ax.semilogy(A_fm2, s2["W3_vortex_curve"], "b-", lw=2.3,
                label=rf"Fundamental $\mathbf{{3}}$: $\exp(-\frac{{3}}{{2}}\rho_v A)$, $\rho_v={s2['rho_v_fm_minus2']:.2f}\,\mathrm{{fm}}^{{-2}}$")
    ax.semilogy(A_fm2, s2["W8_vortex_curve"], "r--", lw=2.0,
                label=r"Adjoint $\mathbf{8}$ (triality $0$): $\sigma_8^{\mathrm{vortex}} \equiv 0$ (screened)")
    ax.set_xlim(0.0, 2.0); ax.set_ylim(1e-5, 2.0)
    ax.set_xlabel(r"Minimal Spanning Loop Area $A$ [$\mathrm{fm}^2$]")
    ax.set_ylabel(r"Center-Vortex Wilson Expectation $\langle W_R(\partial\Sigma) \rangle$")
    ax.set_title(r"(b) $\mathbb{Z}_3$ Center-Vortex Area Law ($\sigma = \frac{3}{2}\rho_v$) & Screening", fontweight="bold")
    ax.legend(loc="lower left", framealpha=0.93)

    fig.suptitle(r"4D $SU(3)$ Yang–Mills ($G \to 0$): Lattice Heat-Kernel Positivity and $\mathbb{Z}_3$ Center-Vortex Confinement", fontsize=12.0, fontweight="bold")
    fig.savefig(root / "fig1_heatkernel_and_vortices.png", dpi=200)
    plt.close(fig)

    # =========================================================================
    # FIGURE 2: 4-Panel Dashboard (Flux-Tube Model, OS2 Audit, RG, Lattice 0++)
    # =========================================================================
    fig, axes = plt.subplots(2, 2, figsize=(13.2, 9.3), dpi=200)
    fig.subplots_adjust(left=0.07, right=0.97, top=0.90, bottom=0.08, wspace=0.26, hspace=0.34)

    # (a) Circular Flux-Tube Variational Model E(R)
    ax = axes[0, 0]
    R = np.array(s3["R_grid_fm"])
    ax.plot(R, s3["E_tot_GeV"], color="#1f618d", lw=2.3, label=r"Thin flux-tube $E(R)=\hbar c/(2R) + 2\pi\sigma R$")
    ax.plot(R, s3["E_tot_luscher_GeV"], color="#c0392b", ls=":", lw=1.9, label=r"With Lüscher $-\pi\hbar c/(12R)$ (lowers min)")
    ax.plot(R, s3["E_kin_GeV"], color="#27ae60", ls="--", lw=1.5, label=r"Kinetic $\hbar c/(2R)$")
    ax.plot(R, s3["E_pot_GeV"], color="#d35400", ls="-.", lw=1.5, label=r"Closed string $2\pi\sigma R$")
    ax.axhspan(1.71 - 0.094, 1.73 + 0.094, color="#8e44ad", alpha=0.14, label="Quenched lattice $0^{++}$ (1.71–1.73 GeV)")
    ax.scatter([s3["R_star_fm"]], [s3["Delta_0pp_model_GeV"]], s=72, color="#1f618d", edgecolor="k", zorder=6)
    ax.annotate(rf"$R_*={s3['R_star_fm']:.4f}\,$fm" + "\n" + rf"$\Delta={s3['Delta_0pp_model_GeV']:.3f}\,$GeV",
                (s3["R_star_fm"], s3["Delta_0pp_model_GeV"]), xytext=(20, 42), textcoords="offset points",
                fontsize=7.8, fontweight="bold", color="#1f618d",
                bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#1f618d", alpha=0.92),
                arrowprops=dict(arrowstyle="->", color="#1f618d", lw=0.9))
    ax.set_xlim(0.04, 0.36); ax.set_ylim(0.0, 4.1)
    ax.set_xlabel(r"Circular Flux-Tube Radius $R$ [fm]")
    ax.set_ylabel(r"Variational Energy $E(R)$ [GeV]")
    ax.set_title("(a) Circular Flux-Tube Variational Model (Lattice Input $\\sqrt{\\sigma}=440\\,$MeV)", fontweight="bold")
    ax.legend(loc="upper right", fontsize=7.4, framealpha=0.93)

    # (b) Finite-Cutoff OS2 Violation for E_2
    ax = axes[0, 1]
    t_s = np.array(s1["t_scan"])
    ax.axhline(0.0, color="#444444", ls="--", lw=1.2)
    ax.plot(t_s, s1["s2_scan"], color="#c0392b", lw=2.1, label=r"$S_2(\tau)$ for $\mathcal{E}_2(k^2)=e^{-s_{\min}^2 k^4}$ ($\omega\sqrt{s_{\min}}=1$)")
    ax.scatter([s1["E2_omega1_S2_min_tau"]], [s1["E2_omega1_S2_min_val"]], s=65, color="#222222", zorder=6,
               label=rf"Negative min: $S_2={s1['E2_omega1_S2_min_val']:.3e}$ at $\tau={s1['E2_omega1_S2_min_tau']:.2f}\sqrt{{s_{{\min}}}}$")
    ax.set_xlim(0, 14); ax.set_ylim(-0.00045, 0.0024)
    ax.set_xlabel(r"Euclidean Time Separation $\tau / \sqrt{s_{\min}}$")
    ax.set_ylabel(r"Regulated Propagator $S_2(\tau)$")
    ax.set_title(rf"(b) Finite-Cutoff OS2 Audit ($\lambda_{{\min}}(H)={s1['E2_omega1_min_hankel_eig']:.2e}<0$)", fontweight="bold")
    ax.legend(loc="upper right", fontsize=7.6, framealpha=0.93)

    # (c) Exact 1-Loop & 2-Loop SU(3) Dimensional Transmutation
    ax = axes[1, 0]
    g2_grid = np.linspace(0.12, 0.34, 220)
    b0, b1 = s4["b0_SU3"], s4["b1_SU3"]
    M_pl = d["constants"]["M_Pl_GeV"]
    M_uv = d["constants"]["M_UV_E2_GeV"]
    lam_1l_pl = M_pl * np.exp(-1.0 / (2.0 * b0 * g2_grid))
    lam_2l_uv = M_uv * ((b0 * g2_grid) ** (-b1 / (2.0 * b0 * b0))) * np.exp(-1.0 / (2.0 * b0 * g2_grid))
    ax.semilogy(g2_grid, lam_1l_pl, color="#1f618d", lw=2.1, label=r"1-loop from $M_{\mathrm{Pl}} = 1.22\times 10^{19}\,$GeV")
    ax.semilogy(g2_grid, lam_2l_uv, color="#8e44ad", ls="-.", lw=2.0, label=r"2-loop from $M_{\mathrm{UV}}(\mathcal{E}_2) = 7.96\times 10^{19}\,$GeV")
    ax.axhline(s4["Lambda_MSbar_target_GeV"], color="#27ae60", ls="--", lw=1.3, label=r"Quenched $\Lambda_{\overline{\mathrm{MS}}} = 0.250\,$GeV")
    ax.scatter([s4["at_M_Pl"]["g0_sq_1loop"]], [s4["Lambda_MSbar_target_GeV"]], s=68, color="#1f618d", edgecolor="k", zorder=6)
    ax.scatter([s4["at_M_UV_E2"]["g0_sq_2loop"]], [s4["Lambda_MSbar_target_GeV"]], s=68, color="#8e44ad", edgecolor="k", zorder=6)
    ax.scatter([0.32], [s4["sensitivity_1loop_Lambda_at_g0sq_0p32_MPl_GeV"]], s=72, marker="X", color="#c0392b", zorder=6,
               label=rf"Sensitivity ($g_0^2=0.32 \Rightarrow {s4['sensitivity_1loop_Lambda_at_g0sq_0p32_MPl_GeV']:.2e}\,$GeV)")
    ax.set_xlim(0.12, 0.34); ax.set_ylim(1e-4, 1e14)
    ax.set_xlabel(r"Bare UV Coupling Squared $g_0^2(\mu_{\mathrm{UV}})$")
    ax.set_ylabel(r"Transmuted Scale $\Lambda_{\mathrm{YM}}$ [GeV]")
    ax.set_title("(c) 1-Loop & 2-Loop Pure $SU(3)$ Dimensional Transmutation", fontweight="bold")
    ax.legend(loc="lower right", fontsize=7.4, framealpha=0.93)

    # (d) Scalar 0++ Model vs. Quenched Lattice QCD Benchmarks
    ax = axes[1, 1]
    lb = emp["lattice_benchmarks"]
    names = ["Flux-Tube Model\n($2\\sqrt{\\pi}\\sqrt{\\sigma}$)", "With Lüscher\n$-\\pi/(12R)$ (audit)", "Chen+ (2006)\nLattice $0^{++}$", "Morningstar &\nPeardon (1999) $0^{++}$"]
    vals = [s3["Delta_0pp_model_GeV"], s3["Delta_0pp_with_Luscher_GeV"], lb["0++_Chen06"]["mass_GeV"], lb["0++_MP99"]["mass_GeV"]]
    errs = [0.0, 0.0, np.hypot(lb["0++_Chen06"]["stat_GeV"], lb["0++_Chen06"]["sys_GeV"]),
            np.hypot(lb["0++_MP99"]["stat_GeV"], lb["0++_MP99"]["sys_GeV"])]
    cols = ["#1f618d", "#c0392b", "#27ae60", "#16a085"]
    x_i = np.arange(len(names))
    bars = ax.bar(x_i, vals, yerr=errs, capsize=5, color=cols, width=0.52, edgecolor="k", alpha=0.90)
    for bar, v, e in zip(bars, vals, errs):
        ax.text(bar.get_x() + bar.get_width() / 2, v + e + 0.06, f"{v:.3f}", ha="center", va="bottom", fontsize=8.6, fontweight="bold")
    ax.set_xticks(x_i); ax.set_xticklabels(names, fontsize=8.1)
    ax.set_ylim(0, 2.25)
    ax.set_ylabel(r"Lightest Scalar Glueball $0^{++}$ Mass [GeV]")
    ax.set_title(rf"(d) Model vs. Quenched Continuum Lattice QCD ({emp['z_vs_Chen06_1p71']:+.2f}$\sigma$ / {emp['z_vs_MP99_1p73']:+.2f}$\sigma$)", fontweight="bold")
    ax.grid(True, axis="y", alpha=0.26)

    fig.suptitle(r"4D $SU(3)$ Yang–Mills v4.1.0: Flux-Tube Gap, Finite-Cutoff OS2, RG Transmutation, and Lattice QCD", fontsize=12.2, fontweight="bold")
    fig.savefig(root / "fig2_flux_os2_rg_lattice.png", dpi=200)
    plt.close(fig)
    print("[PASS] Generated fig1_heatkernel_and_vortices.png and fig2_flux_os2_rg_lattice.png")


if __name__ == "__main__":
    main()
