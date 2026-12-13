#!/usr/bin/env python3
"""
v2.6.0 Upgrade Figure Generator B5:
Generates the 2-panel 300-dpi publication figure for Chapter 2, Subsection 2.9.6,
Theorem 2.11 (Gauge-Dominated UV de Sitter Core Stability & Ghost-Free SO(10) -> SM Corridor):
  - Panel (a): Stability phase diagram in (R / R_core, alpha_R) showing the tensor ghost wall
    f'(R) = 0, Dolgov-Kawasaki tachyon wall f''(R) = 0, and the open ghost- & tachyon-free
    window at the r_0 = 2 l_P regular BH core (R_core = 75.40 M_Pl,red^2, alpha_R > 0.652)
    with explicit curves for both cubic a1+a2+a3 and 1-loop trace-anomaly log cores.
  - Panel (b): Pre-inflationary SO(10) -> SM ghost-free exit corridor in the (|A_1|, H / H_inf)
    plane showing H_min = sqrt(|A_1|) * H_plateau, the three Table 2.8 SO(10) models
    (10_C+126_C+54: 3.62 H_inf, 10_C+126_C: 5.68 H_inf, minimal 10_C: 10.50 H_inf),
    the forbidden ghost-wall region, and the allowed pre-inflationary breaking corridor
    (which simultaneously dilutes GUT monopoles and protects all CMB acoustic peaks!).
"""

from __future__ import annotations

import math
from pathlib import Path
import numpy as np

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

SCRIPT_DIR = Path(__file__).resolve().parent
FIG_DIR = SCRIPT_DIR.parent / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)
OUT_FIG = FIG_DIR / "fig_ch2_gauge_ds_so10_corridor.png"

R_CORE = 24.0 * math.pi        # 75.3982 M_Pl,red^2
C1_SO10 = -16.39               # A_1 = -32.78 -> c_1 = -16.39
GAMMA3 = C1_SO10 / (R_CORE**2) # -2.883e-3
BETA_R = C1_SO10 / R_CORE      # -0.2174
ALPHA_CRIT = 3.0 * abs(C1_SO10) / R_CORE  # 0.65214

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.labelsize": 9.5,
    "legend.fontsize": 8.0,
})

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 4.9), dpi=300)

# ==============================================================================
# Panel (a): Stability Window at the r_0 = 2 l_P Gauge-Dominated de Sitter Core
# ==============================================================================
r_ratio = np.linspace(0.05, 1.85, 600)
R_vals = r_ratio * R_CORE

# Cubic a1+a2+a3 model at alpha_R = 1.0 (1.53x above critical 0.652) and alpha_R = 2.0
for aR, col, ls, lbl in [
    (1.0, "#C0392B", "-",  r"Cubic $a_1+a_2+a_3$ ($\alpha_R = 1.0$, $1.53\times$ margin)"),
    (2.0, "#1F618D", "-",  r"Cubic $a_1+a_2+a_3$ ($\alpha_R = 2.0$, $3.07\times$ margin)"),
]:
    fp_c = C1_SO10 + 2.0 * aR * R_vals + 3.0 * GAMMA3 * (R_vals ** 2)
    fpp_c = 2.0 * aR + 6.0 * GAMMA3 * R_vals
    ax1.plot(r_ratio, fp_c, color=col, ls=ls, lw=2.0, label=lbl + r" [$f'(R)$]")
    ax1.plot(r_ratio, 40.0 * fpp_c, color=col, ls="--", lw=1.4, alpha=0.85,
             label=rf"$\quad 40\,f''(R)$ ($\alpha_R={aR:.1f}$)")

# 1-loop log model at alpha_eff(R_core) = 1.5
aR_log = 1.5
fp_l = C1_SO10 + (2.0 * aR_log + BETA_R) * R_vals + 2.0 * BETA_R * R_vals * np.log(R_vals / R_CORE)
ax1.plot(r_ratio, fp_l, color="#1E8449", ls="-.", lw=1.9, label=r"1-loop log ($\alpha_{\mathrm{eff}}=1.5$) [$f'(R)$]")

ax1.axhline(0.0, color="#111111", lw=1.2)
ax1.axhspan(-40.0, 0.0, color="#FADBD8", alpha=0.50, zorder=0)
ax1.axvline(1.0, color="#2C3E50", ls=":", lw=1.4)
# Highlight exact dS fixed point on alpha_R = 1.0 and 2.0
for aR, col in [(1.0, "#C0392B"), (2.0, "#1F618D")]:
    fp_at_core = C1_SO10 + 2.0 * aR * R_CORE + 3.0 * GAMMA3 * (R_CORE ** 2)
    ax1.scatter([1.0], [fp_at_core], color=col, s=48, zorder=6, edgecolor="white", linewidth=0.9)
ax1.scatter([1.0], [C1_SO10 + (2.0 * aR_log + BETA_R) * R_CORE], color="#1E8449", s=48, zorder=6, edgecolor="white", linewidth=0.9)

ax1.text(0.95, -23.0, r"Forbidden ghost / tachyon zone ($f'<0$ or $f''<0$)", color="#922B21", fontsize=8.0, fontweight="bold", ha="center")
ax1.annotate(
    r"$R = R_{\mathrm{core}} = 75.40\,M_{\mathrm{Pl,red}}^2$" + "\n" + r"($m_{\mathrm{eff}}^2 = \frac{2|c_1|}{3f''} > 0$, $\alpha_R > 0.652$)",
    xy=(1.0, 193.0), xytext=(1.12, 132.0), fontsize=7.6, color="#2C3E50",
    bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#2C3E50", alpha=0.92),
    arrowprops=dict(arrowstyle="->", color="#2C3E50", lw=0.9),
)

ax1.set_xlim(0.05, 1.80)
ax1.set_ylim(-38.0, 275.0)
ax1.set_xlabel(r"Normalized curvature $R / R_{\mathrm{core}}$ ($r_0 = 2\ell_P$)")
ax1.set_ylabel(r"Stability weights $f'(R)\;[M_{\mathrm{Pl,red}}^2]$ and $40\,f''(R)$")
ax1.set_title(r"(a) Gauge-Dominated UV de Sitter Core ($A_1 = -32.78$)")
ax1.grid(True, alpha=0.25)
ax1.legend(loc="upper left", fontsize=6.9, frameon=True, framealpha=0.94)

# ==============================================================================
# Panel (b): Ghost-Free Pre-Inflationary SO(10) -> SM Corridor
# ==============================================================================
absA1 = np.linspace(0.5, 130.0, 500)
# H_min / H_inf(N=55): note H_plateau / H_inf(N=55) = 1.485 / 1.50 * sqrt(1) -> exact ratio from Table 2.8:
# H_plateau = 1.485e13 GeV, H_inf(N=55) = 1.497e13 GeV -> H_min/H_inf = 0.992 * sqrt(|A_1|)
Hmin_over_Hinf = (1.485 / 1.497) * np.sqrt(absA1)

ax2.fill_between(absA1, 0.0, Hmin_over_Hinf, color="#FADBD8", alpha=0.60, label=r"Forbidden ghost wall $f'(R) \leq 0$ ($H \leq H_{\min}$)")
ax2.fill_between(absA1, Hmin_over_Hinf, 16.0, color="#D4EFDF", alpha=0.45, label=r"Ghost-free $SO(10)\to\mathrm{SM}$ corridor ($H_{\mathrm{SB}} > H_{\min}$)")
ax2.plot(absA1, Hmin_over_Hinf, color="#922B21", lw=2.2, label=r"Ghost boundary $H_{\min} = \sqrt{|A_1|}\,H_{\mathrm{plateau}}$")
ax2.axhline(1.0, color="#1F618D", ls="--", lw=1.6, label=r"SM Starobinsky plateau $H_{\mathrm{inf}}(N_*=55) = 1.50\times 10^{13}\,\mathrm{GeV}$")

# Three Table 2.8 SO(10) models
pts = [
    (13.32, 3.62,  r"$10_{\mathbb{C}}+126_{\mathbb{C}}+54$" + "\n" + r"($H_{\min}=3.62\,H_{\mathrm{inf}}$)", (-10, 34)),
    (32.78, 5.68,  r"$10_{\mathbb{C}}+126_{\mathbb{C}}$" + "\n" + r"($H_{\min}=5.68\,H_{\mathrm{inf}}$)", (8, 42)),
    (112.0, 10.50, r"Minimal $10_{\mathbb{C}}$" + "\n" + r"($H_{\min}=10.50\,H_{\mathrm{inf}}$)", (-66, 16)),
]
for x0, y0, txt, off in pts:
    ax2.scatter([x0], [y0], s=62, color="#1B4F72", edgecolor="white", linewidth=1.0, zorder=6)
    ax2.annotate(txt, (x0, y0), xytext=off, textcoords="offset points", fontsize=7.6,
                 color="#1B4F72", fontweight="bold",
                 arrowprops=dict(arrowstyle="->", color="#1B4F72", lw=0.9))

# Show the LiteBIRD low-ell test window H_SB / H_min in [1.5, 2.0] for 10_C + 126_C
ax2.plot([32.78, 32.78], [1.5 * 5.68, 2.0 * 5.68], color="#D35400", lw=4.0, solid_capstyle="round", zorder=5,
         label=r"LiteBIRD low-$\ell$ window ($H_{\mathrm{SB}} \in [1.5, 2.0]\,H_{\min}$)")
ax2.annotate("Dilutes GUT monopoles\n& protects CMB peaks", xy=(65, 13.3), fontsize=8.0,
             color="#145A32", fontweight="bold", ha="center",
             bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#1E8449", alpha=0.85))

ax2.set_xlim(0.0, 130.0)
ax2.set_ylim(0.0, 15.5)
ax2.set_xlabel(r"Gauge-dominated supertrace magnitude $|A_1^{\mathrm{eff}}|$ ($A_1^{\mathrm{eff}} < 0$)")
ax2.set_ylabel(r"Hubble scale $H / H_{\mathrm{inf}}(N_*=55)$")
ax2.set_title(r"(b) Pre-Inflationary Ghost-Free $SO(10) \to \mathrm{SM}$ Corridor")
ax2.grid(True, alpha=0.25)
ax2.legend(loc="lower right", fontsize=7.0, frameon=True, framealpha=0.92)

fig.suptitle(
    r"Theorem 2.11: Gauge-Dominated UV de Sitter Core Stability & Pre-Inflationary $SO(10)\to\mathrm{SM}$ Corridor",
    fontsize=11.4, fontweight="bold", y=0.985,
)
plt.tight_layout(rect=[0.0, 0.0, 1.0, 0.94])
fig.savefig(OUT_FIG, dpi=300)
plt.close(fig)
print(f"Saved 300-dpi figure -> {OUT_FIG}")
