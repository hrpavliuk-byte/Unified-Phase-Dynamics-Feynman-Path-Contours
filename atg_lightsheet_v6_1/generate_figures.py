"""
Generate 3 publication-quality 300-DPI scientific figures for:
  UPD v6.1 Companion Paper — Arithmetic Tensor Geometry & Light-Sheet Channels
"""

from __future__ import annotations

import math
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Circle

FIG_DIR = Path(__file__).resolve().parent / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "serif",
    "font.size": 10,
    "axes.titlesize": 11,
    "axes.labelsize": 10,
    "legend.fontsize": 8.8,
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "axes.linewidth": 0.9,
    "grid.alpha": 0.28,
    "grid.linestyle": "--",
})

NAVY = "#1b365d"
CRIMSON = "#b22222"
TEAL = "#0f766e"
AMBER = "#c26d0a"
SLATE = "#475569"


def make_fig1() -> None:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.3), dpi=300)

    # Panel (a): Perimeter law vs Additive Local-Wire Area Law on B_2(R)
    rho = np.linspace(1.0, 50.0, 400)  # R / sqrt(a_perp)
    ln3 = math.log(3.0)
    w_global = math.pi * rho * ln3
    w_local = math.pi * (rho ** 2) * ln3

    ax1.plot(rho, w_local, color=NAVY, lw=2.3, label=r"Additive local wires $w_{\mathrm{local}} = \pi (R/\ell_{\mathrm{ch}})^2 \ln 3$ (Area $\propto R^2$)")
    ax1.plot(rho, w_global, color=CRIMSON, lw=2.1, ls="--", label=r"Single global index $w_{\mathrm{global}} = \pi (R/\ell_{\mathrm{ch}}) \ln 3$ (Perim. $\propto R$)")
    ax1.fill_between(rho, w_global, w_local, color=NAVY, alpha=0.07)
    ax1.set_yscale("log")
    ax1.set_ylim(2.0, 4.5e4)
    ax1.set_xlabel(r"Dimensionless light-sheet radius $R / \sqrt{a_{\perp,\mathrm{bare}}}$")
    ax1.set_ylabel(r"Spectral channel cost $w / \sqrt{a_{\perp,\mathrm{bare}}}$ [nats]")
    ax1.set_title(r"(a) Perimeter vs. Area Law on a 2D Light-Sheet ($q=3$)")
    ax1.grid(True, which="both")
    ax1.legend(loc="upper left", frameon=True, framealpha=0.95)
    ax1.annotate(
        r"Exact ratio $= R / \sqrt{a_{\perp,\mathrm{bare}}}$" + "\n" + r"($50\times$ at $R = 50\ell_{\mathrm{ch}}$)",
        xy=(38, math.pi * 38**2 * ln3),
        xytext=(14, 240),
        arrowprops=dict(arrowstyle="->", color=NAVY, lw=1.1),
        fontsize=8.8,
        bbox=dict(boxstyle="round,pad=0.3", fc="white", ec=NAVY, lw=0.8),
    )

    # Panel (b): Multipartite GHZ Y vs Coppersmith-Winograd U upper bound
    ds = np.arange(3, 129)
    p_Y = 1.5 * np.log2(ds)
    p_U_ub = np.log2(ds - 1) + 1.5 * math.log2(3.0)
    p_cut = np.log2(ds)  # naive single bipartite cut rank bound

    ax2.plot(ds, p_Y, color=NAVY, lw=2.3, label=r"Genuine 3-party channel $P(Y) = \frac{3}{2}\log_2 d$")
    ax2.plot(ds, p_U_ub, color=CRIMSON, lw=2.0, ls="--", label=r"Pairwise-wire sum bound $P(U) \leq \log_2(d-1) + \frac{3}{2}\log_2 3$")
    ax2.plot(ds, p_cut, color=SLATE, lw=1.5, ls=":", label=r"Bipartite cut rank $\log_2 d$ (blind to $Y$ vs. $U$)")

    mask = ds >= 25
    ax2.fill_between(ds[mask], p_U_ub[mask], p_Y[mask], color=TEAL, alpha=0.18, label=r"Multipartite excess gap ($d \geq 25$)")
    ax2.axvline(25, color=TEAL, lw=1.1, ls="-.")
    ax2.scatter([25], [1.5 * math.log2(25)], color=TEAL, s=36, zorder=5)
    ax2.annotate(
        r"Exact crossover $d = 25$" + "\n" + r"$25^3 = 15625 > 27\cdot 24^2 = 15552$",
        xy=(25, 1.5 * math.log2(25)),
        xytext=(42, 4.3),
        arrowprops=dict(arrowstyle="->", color=TEAL, lw=1.1),
        fontsize=8.5,
        bbox=dict(boxstyle="round,pad=0.3", fc="white", ec=TEAL, lw=0.8),
    )

    ax2.set_xlabel(r"Local channel dimension $d$ (identical bipartite cut rank $[d, d, d]$)")
    ax2.set_ylabel(r"Planar spectral price $P$ [bits]")
    ax2.set_title(r"(b) Multipartite Gap Invisible to Bipartite Cuts")
    ax2.set_xlim(2, 128)
    ax2.set_ylim(1.2, 14.2)
    ax2.grid(True)
    ax2.legend(loc="upper left", frameon=True, framealpha=0.95)

    plt.tight_layout(pad=1.5)
    fig.savefig(FIG_DIR / "fig1_atg_lightsheet_scaling_and_multipartite.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def make_fig2() -> None:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.3), dpi=300)

    # Panel (a): Exact CAT(0) midpoint deficit on S^2 (K=+1) vs H^3 (K=-1)
    t_s2 = np.linspace(0.01, math.pi / 2.0, 400)
    dxy_s2 = 2.0 * np.arcsin(np.sin(t_s2) / math.sqrt(2.0))
    dzm_s2 = np.arcsin(np.sin(t_s2) / np.sqrt(1.0 + np.cos(t_s2) ** 2))
    def_s2 = dzm_s2 ** 2 - (t_s2 ** 2 - 0.25 * dxy_s2 ** 2)

    t_h3 = np.linspace(0.01, math.pi / 2.0, 400)
    dxy_h3 = 2.0 * np.arcsinh(np.sinh(t_h3) / math.sqrt(2.0))
    dzm_h3 = np.arcsinh(np.sinh(t_h3) / np.sqrt(1.0 + np.cosh(t_h3) ** 2))
    def_h3 = dzm_h3 ** 2 - (t_h3 ** 2 - 0.25 * dxy_h3 ** 2)

    ax1.axhline(0.0, color="black", lw=1.0)
    ax1.axhspan(0.0, 0.72, color=CRIMSON, alpha=0.06)
    ax1.axhspan(-0.42, 0.0, color=TEAL, alpha=0.06)
    ax1.plot(t_s2, def_s2, color=CRIMSON, lw=2.4, label=r"BH Horizon $S^2(R_H)$ ($K=+1$): $\Delta_{\mathrm{CAT}(0)} > 0$ (No-Go)")
    ax1.plot(t_h3, def_h3, color=NAVY, lw=2.4, label=r"Velocity space $H^3$ ($K=-1$): $\Delta_{\mathrm{CAT}(0)} < 0$ (Valid)")
    ax1.plot(t_s2, (t_s2 ** 4) / 12.0, color=CRIMSON, lw=1.2, ls=":", label=r"Leading asymptotics $\pm \frac{1}{12}\theta^4$")
    ax1.plot(t_h3, -(t_h3 ** 4) / 12.0, color=NAVY, lw=1.2, ls=":")

    ax1.scatter([math.pi / 2], [math.pi**2 / 16], color=CRIMSON, s=42, zorder=5)
    ax1.annotate(
        r"Octant violation" + "\n" + r"$+\pi^2/16 \approx +0.6169$",
        xy=(math.pi / 2, math.pi**2 / 16),
        xytext=(1.02, 0.23),
        arrowprops=dict(arrowstyle="->", color=CRIMSON, lw=1.2),
        fontsize=8.5,
        bbox=dict(boxstyle="round,pad=0.3", fc="white", ec=CRIMSON, lw=0.85),
    )
    ax1.text(0.05, 0.27, "FORBIDDEN BY ATG THM. 3.4\n(Positive curvature $K > 0$)", color=CRIMSON, fontsize=8.2, fontweight="bold")
    ax1.text(0.05, -0.35, "ALLOWED BY ATG THM. 3.4\n(CAT(0) space, $K \\leq 0$)", color=TEAL, fontsize=8.2, fontweight="bold")
    ax1.set_xlabel(r"Geodesic triangle leg scale $\theta = \ell / R_H$ (or rapidity $\chi$)")
    ax1.set_ylabel(r"Normalized $\mathrm{CAT}(0)$ deficit $\Delta_{\mathrm{CAT}(0)} / R_H^2$")
    ax1.set_title(r"(a) Exact $\mathrm{CAT}(0)$ Midpoint Deficit: $S^2(R_H)$ vs. $H^3$")
    ax1.set_xlim(0.0, 1.64)
    ax1.set_ylim(-0.42, 0.76)
    ax1.grid(True)
    ax1.legend(loc="upper left", frameon=True, framealpha=0.96, fontsize=7.9)

    # Panel (b): Log-log local Rindler patch validity (theta^4 scaling)
    t_log = np.logspace(-3, math.log10(math.pi / 2), 400)
    dxy_l = 2.0 * np.arcsin(np.sin(t_log) / math.sqrt(2.0))
    dzm_l = np.arcsin(np.sin(t_log) / np.sqrt(1.0 + np.cos(t_log) ** 2))
    def_l = dzm_l ** 2 - (t_log ** 2 - 0.25 * dxy_l ** 2)
    asymp_l = (t_log ** 4) / 12.0

    ax2.loglog(t_log, def_l, color=CRIMSON, lw=2.3, label=r"Exact $S^2(R_H)$ violation $\Delta_{\mathrm{CAT}(0)}^{S^2}(\theta)/R_H^2$")
    ax2.loglog(t_log, asymp_l, color=NAVY, lw=1.6, ls="--", label=r"Quartic law $\frac{1}{12}\theta^4 = \frac{1}{12} K \ell^4 / R_H^2$")
    ax2.axvspan(1e-3, 1e-1, color=TEAL, alpha=0.10, label=r"Local Rindler light-sheet regime ($\ell \ll R_H$)")
    ax2.set_xlabel(r"Patch-to-horizon ratio $\theta = \ell / R_H$")
    ax2.set_ylabel(r"Relative $\mathrm{CAT}(0)$ violation $\Delta_{\mathrm{CAT}(0)}^{S^2} / R_H^2$")
    ax2.set_title(r"(b) Local $\mathcal{O}(\ell^4/R_H^2)$ Suppression vs. Global Breakdown")
    ax2.grid(True, which="both")
    ax2.legend(loc="lower right", frameon=True, framealpha=0.95, fontsize=8.2)
    ax2.annotate(
        r"Local patch $\theta = 10^{-2}$:" + "\n" + r"$\Delta / R_H^2 \approx 8.3\times 10^{-10}$" + "\n(flat tangent valid)",
        xy=(1e-2, (1e-2) ** 4 / 12.0),
        xytext=(3e-3, 1e-5),
        arrowprops=dict(arrowstyle="->", color=TEAL, lw=1.1),
        fontsize=8.4,
        bbox=dict(boxstyle="round,pad=0.3", fc="white", ec=TEAL, lw=0.8),
    )

    plt.tight_layout(pad=1.5)
    fig.savefig(FIG_DIR / "fig2_cat0_horizon_nogo_vs_hyperboloid.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def make_fig3() -> None:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.3), dpi=300)

    # Panel (a): Equilateral quark triangle — Steiner Y-junction vs ATG half-perimeter
    R_c = 1.0 / math.sqrt(3.0)
    angles = [math.pi / 2, math.pi / 2 + 2 * math.pi / 3, math.pi / 2 + 4 * math.pi / 3]
    pts = np.array([[R_c * math.cos(a), R_c * math.sin(a)] for a in angles])
    center = np.array([0.0, 0.0])

    # Convex hull / ATG half-perimeter edges
    poly = Polygon(pts, closed=True, facecolor="#eff6ff", edgecolor=NAVY, lw=2.3, ls="--", zorder=2,
                   label=r"ATG convex hull half-perimeter: $\frac{3}{2}L = 1.500\,L$")
    ax1.add_patch(poly)

    # Classical Steiner Y-junction (120 deg Fermat-Torricelli junction)
    for idx, p in enumerate(pts):
        ax1.plot([center[0], p[0]], [center[1], p[1]], color=CRIMSON, lw=2.6, zorder=3,
                 label=r"Steiner Y-junction ($120^\circ$): $\sqrt{3}\,L = 1.732\,L$" if idx == 0 else None)

    ax1.scatter([0.0], [0.0], color=CRIMSON, s=55, zorder=5)
    ax1.scatter(pts[:, 0], pts[:, 1], color=NAVY, s=90, zorder=6)
    labels = [r"$q_1$ (Red)", r"$q_2$ (Green)", r"$q_3$ (Blue)"]
    offsets = [(0.0, 0.09), (-0.18, -0.10), (0.18, -0.10)]
    for p, lab, off in zip(pts, labels, offsets):
        ax1.text(p[0] + off[0], p[1] + off[1], lab, ha="center", va="center", fontsize=9.2, fontweight="bold", color=NAVY)
    ax1.text(0.06, -0.05, r"$120^\circ$", fontsize=8.5, color=CRIMSON, fontweight="bold")
    ax1.text(0.0, -0.49, r"Exact ratio $\frac{\Delta(\triangle_L)}{L_{\mathrm{Steiner}}} = \frac{\sqrt{3}}{2} \approx 0.8660$ ($-13.40\%$ below Steiner)",
             ha="center", va="center", fontsize=8.7, bbox=dict(boxstyle="round,pad=0.3", fc="white", ec=SLATE, lw=0.8))

    ax1.set_aspect("equal")
    ax1.set_xlim(-0.88, 0.88)
    ax1.set_ylim(-0.60, 1.02)
    ax1.axis("off")
    ax1.set_title(r"(a) Three-Quark $\mathbb{Z}_3$ Singlet $|\epsilon_3\rangle$: Steiner vs. ATG")
    ax1.legend(loc="upper center", bbox_to_anchor=(0.5, 1.00), frameon=True, framealpha=0.96, fontsize=8.1)

    # Panel (b): ATG Theorem B.1 logistic exterior-power tail + rank-5 summary
    u = np.linspace(-6.0, 6.0, 400)
    tail = 1.0 / (1.0 + np.exp(u))
    u_pos = u[u >= 0]
    tail_pos = 1.0 / (1.0 + np.exp(u_pos))

    ax2.plot(u, tail, color=NAVY, lw=2.4, label=r"ATG Thm. B.1 logistic tail $\Pr(Z\cdot v > u) = (1 + e^u)^{-1}$")
    ax2.fill_between(u_pos, 0.0, tail_pos, color=TEAL, alpha=0.22, label=r"Positive half-integral $\int_0^\infty (1+e^u)^{-1}\,du = \ln 2 \approx 0.6931$")
    ax2.axvline(0.0, color=SLATE, lw=1.0, ls="--")
    ax2.set_xlabel(r"Projection threshold $u$")
    ax2.set_ylabel(r"Exceedance probability $\Pr(Z \cdot v > u)$")
    ax2.set_title(r"(b) Scored Exterior-Power Distribution (ATG Theorem B.1)")
    ax2.set_xlim(-6.0, 6.0)
    ax2.set_ylim(-0.03, 1.08)
    ax2.grid(True)
    ax2.legend(loc="upper right", frameon=True, framealpha=0.95, fontsize=8.0)

    info_box = (
        r"$\mathbb{Z}_3$ Singlet $\epsilon_{ijk}$ Audit:" + "\n"
        r"$\bullet$ Cut ranks: $[3, 3, 3]$" + "\n"
        r"$\bullet$ Cut entropy: $\log_2 3 = 1.585$ bits" + "\n"
        r"$\bullet$ Real tensor rank: $R_{\mathbb{R}} = 5 < 6$" + "\n"
        r"  (residual $5.69 \times 10^{-16}$)"
    )
    ax2.text(
        -5.6, 0.08, info_box, fontsize=8.4,
        bbox=dict(boxstyle="round,pad=0.35", fc="#f8fafc", ec=NAVY, lw=0.8),
    )

    plt.tight_layout(pad=1.5)
    fig.savefig(FIG_DIR / "fig3_z3_singlet_vs_steiner_geometry.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    make_fig1()
    make_fig2()
    make_fig3()
    print("Generated 3 figures in:", FIG_DIR)
    for p in sorted(FIG_DIR.glob("*.png")):
        print(f"  {p.name}: {p.stat().st_size:,} bytes")
