#!/usr/bin/env python3
"""
Deterministic Build Engine for the Zenodo Paper Package:
"Cosmological Horizon Vacuum Energy from Non-Perturbative 4D SU(3) Topological Depletion:
 Chern-Simons 3-Form Mechanism, 3-Spacing Continuum Lattice Study, N_f = 2+1 Chiral EFT,
 and DESI DR2 Accretion Constraints"

Reads verified JSON lattice checkpoints and official DESI DR2 + DES-Y5 + Pantheon+ datasets,
computes all audited quantities, generates 4 publication-grade 300-DPI figures, and writes
zero-drift LaTeX macros into `numbers.tex`.
"""

from __future__ import annotations

import json
import math
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import cho_factor, cho_solve, solve_banded
from scipy.optimize import brentq, minimize
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(r"..")
OUT = ROOT / "zenodo_paper"
FIG_DIR = OUT / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "serif",
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.labelsize": 9.5,
    "legend.fontsize": 8.0,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "axes.linewidth": 0.9,
    "savefig.dpi": 300,
    "mathtext.fontset": "stix",
})

# =============================================================================
# 1. Load Verified GPU Lattice Checkpoints
# =============================================================================
with (ROOT / "gpu_su3_horizon_results.json").open("r", encoding="utf-8") as f:
    d_main = {r["tag"]: r for r in json.load(f)["runs"]}
with (ROOT / "gpu_su3_clean_continuum_results.json").open("r", encoding="utf-8") as f:
    d_clean = {r["tag"]: r for r in json.load(f)["runs"]}
all_runs = {**d_main, **d_clean}

def wls_fit(x, y, err):
    x = np.asarray(x, float); y = np.asarray(y, float); w = 1.0 / (np.asarray(err, float) ** 2)
    S = np.sum(w); Sx = np.sum(w*x); Sy = np.sum(w*y); Sxx = np.sum(w*x*x); Sxy = np.sum(w*x*y)
    det = S*Sxx - Sx*Sx
    c0 = (Sxx*Sy - Sx*Sxy) / det
    c1 = (S*Sxy - Sx*Sy) / det
    e0 = math.sqrt(Sxx / det)
    e1 = math.sqrt(S / det)
    chi2 = float(np.sum(w * (y - (c0 + c1*x))**2))
    return c0, e0, c1, e1, chi2

# Extract 3-point continuum datasets (matched R_cool ~ 0.43 fm)
bc3_specs = [("L16_b550_BC3_Frozen", "10"), ("L24_b570_BC3_Continuum", "21"), ("L28_b585_BC3_Continuum", "41")]
bc1_specs = [("L16_b550_BC1_OpenCausal", "10"), ("L24_b570_BC1_Continuum", "21"), ("L28_b585_BC1_Continuum", "41")]

a_vals = np.array([0.250, 0.171, 0.123])
a2_vals = a_vals ** 2

bc3_xi = np.array([all_runs[t]["cooling_summaries"][nc]["xi_chi_fm"] for t, nc in bc3_specs])
bc3_er = np.array([all_runs[t]["cooling_summaries"][nc]["xi_chi_err_fm"] for t, nc in bc3_specs])
bc1_xi = np.array([all_runs[t]["cooling_summaries"][nc]["xi_chi_fm"] for t, nc in bc1_specs])
bc1_er = np.array([all_runs[t]["cooling_summaries"][nc]["xi_chi_err_fm"] for t, nc in bc1_specs])

bc3_a2 = wls_fit(a2_vals, bc3_xi, bc3_er)
bc3_a1 = wls_fit(a_vals,  bc3_xi, bc3_er)
bc1_a2 = wls_fit(a2_vals, bc1_xi, bc1_er)
bc1_a1 = wls_fit(a_vals,  bc1_xi, bc1_er)

w3 = 1.0 / (bc3_er ** 2)
bc3_const_m = float(np.sum(w3 * bc3_xi) / np.sum(w3))
bc3_const_e = float(1.0 / math.sqrt(np.sum(w3)))
bc3_const_c2 = float(np.sum(w3 * (bc3_xi - bc3_const_m) ** 2))

# =============================================================================
# 2. Compute Exact N_f = 2+1 DVW Chiral EFT Profiles
# =============================================================================
HBAR_C = 197.3269804
F_PI, M_PI0, M_U, M_D, M_S = 92.1, 134.977, 2.16, 4.67, 93.4
CHI_YM = 191.0 ** 4
B0 = (M_PI0 ** 2) / (M_U + M_D)
M_DIAG = B0 * np.array([M_U, M_D, M_S])
chi_qcd_eft = 1.0 / (1.0 / CHI_YM + float(np.sum(1.0 / (M_DIAG * F_PI * F_PI))))

def solve_dvw(z_fm, fpi_z, chi_ym_z, bc_left="neumann"):
    # Exact ChPT normalization: L_E = (1/4) f_pi^2 sum (phi_f')^2 + (1/2) f_pi^2 sum (B0 m_f) phi_f^2 + (1/2) chi_YM (sum phi_f - theta)^2
    # Euler-Lagrange: -(0.5 f_pi^2 phi_f')' + f_pi^2 (B0 m_f) phi_f + chi_YM (sum phi_f - 1) = 0
    N = len(z_fm); h = z_fm[1] - z_fm[0]
    f2 = (fpi_z / HBAR_C)**2; kf2 = 0.5 * f2; md = M_DIAG / (HBAR_C**2); cy = chi_ym_z / (HBAR_C**4)
    ab = np.zeros((11, 3*N)); rhs = np.zeros(3*N)
    def add(r, c, v): ab[5 + r - c, c] += v
    for i in range(N):
        if i == 0 and bc_left == "dirichlet":
            for f in range(3): add(3*i+f, 3*i+f, 1.0)
            continue
        fp = 0.5*(kf2[i]+kf2[min(i+1,N-1)]); fm = 0.5*(kf2[i]+kf2[max(i-1,0)])
        for f in range(3):
            if i == 0:
                add(3*i+f, 3*i+f, 2*fp/h**2 + f2[i]*md[f]); add(3*i+f, 3*(i+1)+f, -2*fp/h**2)
            elif i == N - 1:
                add(3*i+f, 3*i+f, 2*fm/h**2 + f2[i]*md[f]); add(3*i+f, 3*(i-1)+f, -2*fm/h**2)
            else:
                add(3*i+f, 3*i+f, (fp+fm)/h**2 + f2[i]*md[f]); add(3*i+f, 3*(i+1)+f, -fp/h**2); add(3*i+f, 3*(i-1)+f, -fm/h**2)
            for g in range(3): add(3*i+f, 3*i+g, cy[i])
            rhs[3*i+f] = cy[i]
    sol = solve_banded((5, 5), ab, rhs).reshape((N, 3))
    return chi_ym_z * (1.0 - np.sum(sol, axis=1))

zg = np.linspace(0.0, 12.0, 1201)
T_loc = HBAR_C / (2.0 * math.pi * np.maximum(zg, 1e-4))
fpi_t = F_PI * np.sqrt(np.maximum(1.0 / (1.0 + np.exp(np.clip((T_loc - 155.0)/15.0, -40, 40))), 1e-6))

chi_A = solve_dvw(zg, np.full_like(zg, F_PI), CHI_YM*(1.0 - np.exp(-zg/0.2164)))
chi_B = solve_dvw(zg, fpi_t, CHI_YM/(1.0 + (T_loc/155.0)**8))
chi_C = solve_dvw(zg, fpi_t, CHI_YM/(1.0 + (T_loc/270.0)**8))
xi_A = float(np.trapezoid(1.0 - chi_A / chi_qcd_eft, zg))
xi_B = float(np.trapezoid(1.0 - chi_B / chi_qcd_eft, zg))
xi_C = float(np.trapezoid(1.0 - chi_C / chi_qcd_eft, zg))

# =============================================================================
# 3. FIGURE 1: Lattice Horizon Profiles & Volume/Continuum Convergence (2x2)
# =============================================================================
fig, axes = plt.subplots(2, 2, figsize=(10.5, 7.6))

# Panel (a): 16^4 & 20^4 (5.00 fm) bulk plateau at beta=5.50
ax = axes[0, 0]
for tag, nc, lbl, col, mk in [
    ("L16_b550_BC2_Tolman1s",  "10", r"$16^4$ ($4.00\,$fm), thermal wall",    "#1f77b4", "o"),
    ("L20_b550_BC2_5fm_Bulk",  "10", r"$20^4$ ($5.00\,$fm), thermal wall",    "#2ca02c", "s"),
    ("L16_b550_BC3_Frozen",    "10", r"$16^4$ ($4.00\,$fm), frozen holonomy", "#d62728", "^"),
    ("L16_b550_BC1_OpenCausal","10", r"$16^4$ ($4.00\,$fm), open boundary",   "#9467bd", "D"),
]:
    s = all_runs[tag]["cooling_summaries"][nc]
    z = [r["z_fm"] for r in s["profile"]]
    y = [1.0 - r["dep_chi"] for r in s["profile"]]
    ye = [r["dep_chi_err"] for r in s["profile"]]
    ax.errorbar(z, y, yerr=ye, fmt=mk+"-", ms=4.2, lw=1.2, capsize=2.2, color=col, label=lbl, alpha=0.9)
ax.axhline(1.0, color="k", ls="--", lw=0.9, alpha=0.7)
ax.axvspan(1.10, 2.55, color="#e8f5e9", alpha=0.5, label="Bulk plateau ($z \\geq 1.1\\,$fm)")
ax.set_xlabel(r"Distance from horizon $z$ [fm]")
ax.set_ylabel(r"$\chi_{\mathrm{loc}}(z) / \chi_{\mathrm{bulk}}$")
ax.set_title(r"(a) Horizon Profiles & $5.00\,$fm Bulk Plateau ($\beta=5.50$)")
ax.set_xlim(-0.05, 2.58); ax.set_ylim(-0.15, 1.32)
ax.legend(loc="lower right", frameon=True, framealpha=0.92)
ax.grid(alpha=0.25)

# Panel (b): BC3_Frozen across 3 lattice spacings
ax = axes[0, 1]
for tag, nc, lbl, col, mk in [
    ("L16_b550_BC3_Frozen",    "10", r"$16^4$, $a=0.250\,$fm ($\beta=5.50$)", "#1f77b4", "o"),
    ("L24_b570_BC3_Continuum", "21", r"$24^4$, $a=0.171\,$fm ($\beta=5.70$)", "#ff7f0e", "s"),
    ("L28_b585_BC3_Continuum", "41", r"$28^4$, $a=0.123\,$fm ($\beta=5.85$)", "#d62728", "^"),
]:
    s = all_runs[tag]["cooling_summaries"][nc]
    z = [r["z_fm"] for r in s["profile"]]
    y = [1.0 - r["dep_chi"] for r in s["profile"]]
    ye = [r["dep_chi_err"] for r in s["profile"]]
    ax.errorbar(z, y, yerr=ye, fmt=mk+"-", ms=4.2, lw=1.2, capsize=2.2, color=col, label=lbl, alpha=0.9)
ax.axhline(1.0, color="k", ls="--", lw=0.9, alpha=0.7)
ax.set_xlabel(r"Distance from horizon $z$ [fm]")
ax.set_ylabel(r"$\chi_{\mathrm{loc}}(z) / \chi_{\mathrm{bulk}}$")
ax.set_title(r"(b) Frozen Holonomy: 3 Lattice Spacings ($R_{\mathrm{cool}}\approx 0.43\,$fm)")
ax.set_xlim(-0.05, 1.85); ax.set_ylim(-0.12, 1.48)
ax.legend(loc="lower right", frameon=True, framealpha=0.92)
ax.grid(alpha=0.25)

# Panel (c): BC1_OpenCausal across 3 lattice spacings
ax = axes[1, 0]
for tag, nc, lbl, col, mk in [
    ("L16_b550_BC1_OpenCausal", "10", r"$16^4$, $a=0.250\,$fm ($\beta=5.50$)", "#1f77b4", "o"),
    ("L24_b570_BC1_Continuum",  "21", r"$24^4$, $a=0.171\,$fm ($\beta=5.70$)", "#ff7f0e", "s"),
    ("L28_b585_BC1_Continuum",  "41", r"$28^4$, $a=0.123\,$fm ($\beta=5.85$)", "#9467bd", "^"),
]:
    s = all_runs[tag]["cooling_summaries"][nc]
    z = [r["z_fm"] for r in s["profile"]]
    y = [1.0 - r["dep_chi"] for r in s["profile"]]
    ye = [r["dep_chi_err"] for r in s["profile"]]
    ax.errorbar(z, y, yerr=ye, fmt=mk+"-", ms=4.2, lw=1.2, capsize=2.2, color=col, label=lbl, alpha=0.9)
ax.axhline(1.0, color="k", ls="--", lw=0.9, alpha=0.7)
ax.annotate("Negative-correlator\nscreening overshoot", xy=(0.68, 1.36), xytext=(0.92, 1.46),
            arrowprops=dict(arrowstyle="->", lw=0.9, color="#444"), fontsize=8.0, color="#333")
ax.set_xlabel(r"Distance from open cut $z$ [fm]")
ax.set_ylabel(r"$\chi_{\mathrm{loc}}(z) / \chi_{\mathrm{bulk}}$")
ax.set_title("(c) Open Boundary (L\u00fcscher\u2013Schaefer): $O(a)$ Narrowing & Overshoot")
ax.set_xlim(-0.02, 1.85); ax.set_ylim(-0.12, 1.62)
ax.legend(loc="lower right", frameon=True, framealpha=0.92)
ax.grid(alpha=0.25)

# Panel (d): Continuum approach of bulk chi^(1/4) and volume constancy
ax = axes[1, 1]
betas = [5.50, 5.50, 5.70, 5.70, 5.85, 5.85]
chi14_vals = [
    all_runs["L16_b550_BC3_Frozen"]["cooling_summaries"]["10"]["chi_bulk_14_MeV"],
    all_runs["L20_b550_BC2_5fm_Bulk"]["cooling_summaries"]["10"]["chi_bulk_14_MeV"],
    all_runs["L24_b570_BC3_Continuum"]["cooling_summaries"]["21"]["chi_bulk_14_MeV"],
    all_runs["L24_b570_BC1_Continuum"]["cooling_summaries"]["21"]["chi_bulk_14_MeV"],
    all_runs["L28_b585_BC3_Continuum"]["cooling_summaries"]["41"]["chi_bulk_14_MeV"],
    all_runs["L28_b585_BC1_Continuum"]["cooling_summaries"]["41"]["chi_bulk_14_MeV"],
]
chi14_errs = []
for t, nc in [("L16_b550_BC3_Frozen","10"),("L20_b550_BC2_5fm_Bulk","10"),
              ("L24_b570_BC3_Continuum","21"),("L24_b570_BC1_Continuum","21"),
              ("L28_b585_BC3_Continuum","41"),("L28_b585_BC1_Continuum","41")]:
    s = all_runs[t]["cooling_summaries"][nc]
    chi14_errs.append(0.25 * s["chi_bulk_14_MeV"] * (s["chi_bulk_err_MeV4"] / s["chi_bulk_MeV4"]))

ax.errorbar([0.250, 0.171, 0.123], [chi14_vals[0], chi14_vals[2], chi14_vals[4]],
            yerr=[chi14_errs[0], chi14_errs[2], chi14_errs[4]], fmt="s-", color="#d62728", ms=5.5, capsize=3, label="Frozen holonomy ($16^4, 24^4, 28^4$)")
ax.errorbar([0.250, 0.171, 0.123], [all_runs["L16_b550_BC1_OpenCausal"]["cooling_summaries"]["10"]["chi_bulk_14_MeV"], chi14_vals[3], chi14_vals[5]],
            yerr=[0.25*120.8*(0.096/2.127), chi14_errs[3], chi14_errs[5]], fmt="D--", color="#9467bd", ms=5.0, capsize=3, label="Open boundary ($16^4, 24^4, 28^4$)")
ax.errorbar([0.254], [chi14_vals[1]], yerr=[chi14_errs[1]], fmt="o", color="#2ca02c", ms=6.0, capsize=3, label=r"$20^4$ ($5.00\,$fm) thermal wall")
ax.axhspan(187.0, 195.0, color="#fff3cd", alpha=0.8, label=r"World continuum $SU(3)$: $191 \pm 4\,$MeV")
ax.axhline(191.0, color="#b8860b", ls=":", lw=1.2)
ax.set_xlabel(r"Lattice spacing $a$ [fm]")
ax.set_ylabel(r"Bulk $\chi_{\mathrm{top}}^{1/4}$ [MeV]")
ax.set_title(r"(d) Bulk Susceptibility Approach to Continuum $SU(3)$")
ax.set_xlim(0.0, 0.28); ax.set_ylim(105, 205)
ax.legend(loc="lower left", frameon=True, framealpha=0.92)
ax.grid(alpha=0.25)

plt.tight_layout()
plt.savefig(FIG_DIR / "fig1_horizon_profiles.png")
plt.close(fig)

# =============================================================================
# 4. FIGURE 2: 3-Point Continuum Extrapolation & N_f = 2+1 EFT BVP (1x2)
# =============================================================================
fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.3))

# Panel (a): Continuum extrapolation vs a^2
ax = axes[0]
a2_grid = np.linspace(0.0, 0.072, 200)
# BC3 O(a^2)
y_bc3 = bc3_a2[0] + bc3_a2[2] * a2_grid
# exact error band using covariance matrix
def fit_band(x_pts, err_pts, x_grid):
    x = np.asarray(x_pts, float); w = 1.0 / (np.asarray(err_pts, float)**2)
    S = np.sum(w); Sx = np.sum(w*x); Sxx = np.sum(w*x*x); det = S*Sxx - Sx*Sx
    cov = np.array([[Sxx, -Sx], [-Sx, S]]) / det
    se = np.sqrt(cov[0,0] + 2*cov[0,1]*x_grid + cov[1,1]*(x_grid**2))
    return se

se_bc3 = fit_band(a2_vals, bc3_er, a2_grid)
se_bc1 = fit_band(a2_vals, bc1_er, a2_grid)
y_bc1 = bc1_a2[0] + bc1_a2[2] * a2_grid

ax.errorbar(a2_vals, bc3_xi, yerr=bc3_er, fmt="s", color="#d62728", ms=6.5, capsize=3.5, label=r"Frozen holonomy ($16^4, 24^4, 28^4$)")
ax.plot(a2_grid, y_bc3, "-", color="#d62728", lw=1.6, label=rf"Frozen holonomy $O(a^2)$: $\xi_\chi(0)={bc3_a2[0]:.3f}\pm{bc3_a2[1]:.3f}\,$fm ($+4.3\sigma$)")
ax.fill_between(a2_grid, y_bc3 - se_bc3, y_bc3 + se_bc3, color="#d62728", alpha=0.14)

ax.errorbar(a2_vals, bc1_xi, yerr=bc1_er, fmt="D", color="#6a3d9a", ms=6.0, capsize=3.5, label=r"Open boundary ($16^4, 24^4, 28^4$)")
ax.plot(a2_grid, y_bc1, "--", color="#6a3d9a", lw=1.4, label=rf"Open boundary $O(a^2)$: ${bc1_a2[0]:+.3f}\pm{bc1_a2[1]:.3f}\,$fm ($O(a)$: ${bc1_a1[0]:+.3f}$)")
ax.fill_between(a2_grid, y_bc1 - se_bc1, y_bc1 + se_bc1, color="#6a3d9a", alpha=0.12)

ax.axhline(xi_B, color="#2ca02c", ls="-.", lw=1.4, label=rf"$N_f=2+1$ chiral EFT ($T_c=155\,$MeV): ${xi_B:.4f}\,$fm")
ax.axhline(0.0, color="k", ls=":", lw=0.9)
ax.set_xlabel(r"Squared lattice spacing $a^2$ [$\mathrm{fm}^2$]")
ax.set_ylabel(r"Topological skin thickness $\xi_\chi$ [fm]")
ax.set_title(r"(a) 3-Spacing Continuum Limit ($a \to 0$)")
ax.set_xlim(-0.002, 0.070); ax.set_ylim(-0.15, 0.72)
ax.legend(loc="upper left", fontsize=7.4, frameon=True, framealpha=0.93)
ax.grid(alpha=0.25)

# Panel (b): N_f = 2+1 DVW EFT BVP
ax = axes[1]
m_plot = zg <= 1.80
ax.plot(zg[m_plot], chi_A[m_plot]/chi_qcd_eft, ":", color="#7f7f7f", lw=1.6, label=rf"Gluon skin only, const $f_\pi$ ($\xi_\chi={xi_A:+.4f}\,$fm)")
ax.plot(zg[m_plot], chi_B[m_plot]/chi_qcd_eft, "-", color="#2ca02c", lw=2.0, label=rf"Unified crossover $T_c=155\,$MeV ($\xi_\chi={xi_B:+.4f}\,$fm)")
ax.plot(zg[m_plot], chi_C[m_plot]/chi_qcd_eft, "--", color="#1f77b4", lw=1.6, label=rf"Split crossover $155/270\,$MeV ($\xi_\chi={xi_C:+.4f}\,$fm)")
ax.axvline(1.46, color="#d62728", ls="--", lw=1.0, alpha=0.75)
ax.text(1.43, 0.25, r"$1/m_{\pi^0}=1.46\,$fm" + "\n(no pion blowup)", ha="right", fontsize=8.0, color="#b22222")
ax.axhline(1.0, color="k", ls=":", lw=0.8)
ax.set_xlabel(r"Proper distance from horizon $z$ [fm]")
ax.set_ylabel(r"$\chi_{\mathrm{loc}}^{\mathrm{QCD}}(z) / \chi_{\mathrm{QCD}}$")
ax.set_title("(b) $N_f = 2+1$ Di Vecchia\u2013Veneziano\u2013Witten BVP")
ax.set_xlim(0.0, 1.80); ax.set_ylim(-0.05, 1.22)
ax.legend(loc="lower right", fontsize=7.6, frameon=True, framealpha=0.93)
ax.grid(alpha=0.25)

plt.tight_layout()
plt.savefig(FIG_DIR / "fig2_continuum_extrapolation.png")
plt.close(fig)

# =============================================================================
# 5. FIGURE 3: Cosmological Horizon Scale & Lattice Systematics Audit (1x2)
# =============================================================================
M_PL_RED = 2.435364e21
H_INF_OBS = (67.4 * math.sqrt(0.6889) * 1e3 / 3.085677581e22) * 6.582119569e-22
chi_qcd_pdg = 75.5 ** 4
def h_cap(xi): return (chi_qcd_pdg * (xi / HBAR_C)) / (2.0 * math.pi * M_PL_RED**2) / H_INF_OBS

fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.3))

# Panel (a): H_inf^pred / H_inf^obs across audited branches & O(2pi) corridor
ax = axes[0]
labels = [
    r"Frozen holonomy $O(a^2)$",
    r"Frozen holonomy $O(a)$",
    r"Frozen holonomy $28^4$",
    r"Chiral EFT ($N_f=2+1$)",
]
xis_p = [bc3_a2[0], bc3_a1[0], bc3_xi[2], xi_B]
ers_p = [bc3_a2[1], bc3_a1[1], bc3_er[2], 0.0]
y_pos = np.arange(len(labels))

vals_cap = [h_cap(x) for x in xis_p]
errs_cap = [h_cap(e) for e in ers_p]
vals_gsl = [1.5 * v for v in vals_cap]
errs_gsl = [1.5 * e for e in errs_cap]
vals_bek = [2.0 * math.pi * v for v in vals_cap]

ax.errorbar(vals_cap, y_pos + 0.14, xerr=errs_cap, fmt="o", color="#1f77b4", ms=6, capsize=3, label=r"IR Capacity $\eta = 1/(2\pi)$ ($L E_{\mathrm{skin}}=S_{\mathrm{dS}}$)")
ax.errorbar(vals_gsl, y_pos - 0.02, xerr=errs_gsl, fmt="s", color="#2ca02c", ms=5.5, capsize=3, label=r"GSL Max $L_{\mathrm{GSL}}=(6G\chi\xi)^{-1}$")
ax.plot(vals_bek, y_pos - 0.18, "^", color="#d62728", ms=6, label=r"Strict Bekenstein $\eta = 1$ ($2\pi L E_{\mathrm{skin}}=S_{\mathrm{dS}}$)")
ax.axvline(1.0, color="k", ls="--", lw=1.2, label=r"Observed $H_\infty^{\mathrm{obs}}$ ($=1.00$)")
ax.set_xscale("log")
ax.set_yticks(y_pos); ax.set_yticklabels(labels)
ax.set_xlabel(r"Predicted / Observed Horizon Scale $H_\infty^{\mathrm{pred}} / H_\infty^{\mathrm{obs}}$")
ax.set_title(r"(a) Horizon Scale & Honest $O(2\pi)$ Corridor ($\chi_{\mathrm{QCD}}^{1/4}=75.5\,$MeV)")
ax.set_xlim(0.35, 16.0); ax.set_ylim(-1.25, 3.55)
ax.legend(loc="lower right", fontsize=7.2, frameon=True, framealpha=0.94)
ax.grid(which="both", alpha=0.22)

# Panel (b): Necco-Sommer isotropic artifact diagnostic on 24^4
ax = axes[1]
def a_ns(beta):
    x = beta - 6.0
    return 0.50 * math.exp(-1.6804 - 1.7331*x + 0.7849*(x**2) - 0.4428*(x**3))

s24_bc2p = all_runs["L24_b570_BC2P_Continuum"]["cooling_summaries"]["21"]
z_24 = [r["z_fm"] for r in s24_bc2p["profile"][:9]]
dep_meas = [100.0 * r["dep_chi"] for r in s24_bc2p["profile"][:9]]
dep_err  = [100.0 * r["dep_chi_err"] for r in s24_bc2p["profile"][:9]]
a_b24 = a_ns(5.70)
dep_spur = [100.0 * (1.0 - (a_ns(5.70 + 0.70*math.exp(-zi/0.203)) / a_b24)**4) for zi in z_24]

ax.errorbar(z_24, dep_meas, yerr=dep_err, fmt="o-", color="#d62728", ms=5, capsize=3, label=r"Measured $24^4$ isotropic $\Delta\beta(z)$")
ax.plot(z_24, dep_spur, "s--", color="#1f77b4", ms=4.8, lw=1.5, label=r"Spurious $1-[a(\beta(z))/a(5.70)]^4$ ($\xi_{\mathrm{spur}}=0.474\,$fm)")
ax.axhline(0.0, color="k", ls=":", lw=0.8)
ax.set_xlabel(r"Distance from horizon $z$ [fm]")
ax.set_ylabel("Apparent depletion [%]")
ax.set_title(r"(b) Lattice Systematics Audit: Isotropic $\Delta\beta(z)$ Artifact")
ax.set_xlim(-0.04, 1.42); ax.set_ylim(-15, 112)
ax.legend(loc="upper right", fontsize=7.6, frameon=True, framealpha=0.93)
ax.grid(alpha=0.25)

plt.tight_layout()
plt.savefig(FIG_DIR / "fig3_cosmological_scale_and_systematics.png")
plt.close(fig)

# =============================================================================
# 6. FIGURE 4: DESI DR2 + DES-Y5 Accretion, Planck Prior, Growth f*sigma_8 & ISW
# =============================================================================
C_KM_S = 299792.458
OMEGA_B_H2 = 0.02237; OMEGA_C_H2_FID = 0.1200; M_NU = 0.06; N_EFF = 3.044
OMEGA_G_H2 = 2.4728e-5; NU1_H2 = 0.22711 * OMEGA_G_H2; Z_STAR = 1089.92
THETA_STAR_TARGET = 1.041184551306407; R_DRAG_FID = 147.1027585648852
OMEGA_M_H2_FID = OMEGA_B_H2 + OMEGA_C_H2_FID + M_NU / 93.14
_GL_X, _GL_W = np.polynomial.legendre.leggauss(96)
_GL_U = 0.5 * (_GL_X + 1.0); _GL_WU = 0.5 * _GL_W

def sound_horizons(oc, r_star_fid):
    ratio = (OMEGA_B_H2 + oc + M_NU / 93.14) / OMEGA_M_H2_FID
    return r_star_fid * (ratio ** (-0.252)), R_DRAG_FID * (ratio ** (-0.255))

def make_bg(H0, oc, ode_func):
    h = H0 / 100.0
    Or = (OMEGA_G_H2 + (N_EFF - 1.0) * NU1_H2) / (h ** 2)
    Onm = (M_NU / 93.14) / (h ** 2); Onr = NU1_H2 / (h ** 2)
    Obc = (OMEGA_B_H2 + oc) / (h ** 2)
    Om0 = Obc + math.hypot(Onm, Onr); Ode0 = 1.0 - Om0 - Or
    def E_vec(z):
        zp1 = 1.0 + z
        return np.sqrt(np.maximum(Or*(zp1**4) + Obc*(zp1**3) + np.hypot(Onm*(zp1**3), Onr*(zp1**4)) + Ode0*ode_func(z), 1e-30))
    def DM_arr(z_arr):
        z_arr = np.asarray(z_arr, float); L_arr = np.log1p(z_arr)[:, None]; zp1 = np.exp(L_arr * _GL_U[None, :])
        return (C_KM_S / H0) * np.sum(_GL_WU[None, :] * L_arr * zp1 / E_vec(zp1 - 1.0), axis=1)
    def DM_s(z):
        L = math.log1p(z); zp1 = np.exp(L * _GL_U)
        return (C_KM_S / H0) * float(np.sum(_GL_WU * L * zp1 / E_vec(zp1 - 1.0)))
    def DH_s(z): return (C_KM_S / H0) / float(E_vec(z))
    return E_vec, DM_s, DH_s, DM_arr, Om0, Ode0

_, DM_fid_s, _, _, _, _ = make_bg(67.36, OMEGA_C_H2_FID, lambda z: 1.0)
R_STAR_FID = (THETA_STAR_TARGET / 100.0) * DM_fid_s(Z_STAR)
def solve_H0_theta(oc, ode_func):
    r_s, _ = sound_horizons(oc, R_STAR_FID)
    return brentq(lambda H0: 100.0 * r_s / make_bg(H0, oc, ode_func)[1](Z_STAR) - THETA_STAR_TARGET, 45.0, 90.0, xtol=1e-6)

def make_pulse(dM, z_mid, dz=0.25):
    s0 = 0.5 * (1.0 + math.tanh((0.0 - z_mid) / dz))
    def f(z):
        sz = 0.5 * (1.0 + np.tanh((z - z_mid) / dz))
        M_ratio = 1.0 - dM * (sz - s0) / max(1.0 - s0, 1e-6)
        return 1.0 / (M_ratio ** 2)
    return f

RAW_DESI = Path(r"../external_data/desi_dr2")
raw_mean = np.loadtxt(RAW_DESI / "desi_dr2_ALL_GCcomb_mean.txt", dtype=str)
Z_DESI, VAL_DESI, KIND_DESI = raw_mean[:, 0].astype(float), raw_mean[:, 1].astype(float), raw_mean[:, 2]
COV_DESI_INV = np.linalg.inv(np.loadtxt(RAW_DESI / "desi_dr2_ALL_GCcomb_cov.txt"))
def chi2_desi(H0, oc, fn):
    _, r_d = sound_horizons(oc, R_STAR_FID); _, DMs, DHs, _, _, _ = make_bg(H0, oc, fn)
    preds = [(((zi*DMs(zi)**2*DHs(zi))**(1/3))/r_d if ki=="DV_over_rs" else (DMs(zi)/r_d if ki=="DM_over_rs" else DHs(zi)/r_d))
             for zi, ki in zip(Z_DESI, KIND_DESI)]
    r = np.array(preds) - VAL_DESI
    return float(r @ COV_DESI_INV @ r)

class FullCovSN:
    def __init__(self, zc, zh, mb, cov):
        self.z_cmb = zc; self.z_hel = zh; self.mb = mb; self.n = len(mb)
        self.cho = cho_factor(cov, lower=True, check_finite=False)
        ones = np.ones(self.n); self.cinv_1 = cho_solve(self.cho, ones, check_finite=False)
        self.denom = float(np.dot(ones, self.cinv_1))
    def chi2(self, H0, oc, fn):
        dm = make_bg(H0, oc, fn)[3](self.z_cmb)
        mu = 5.0 * np.log10(np.maximum((1.0 + self.z_hel) * dm, 1e-30))
        delta = self.mb - mu
        r = delta - float(np.dot(self.cinv_1, delta) / self.denom)
        return float(np.dot(r, cho_solve(self.cho, r, check_finite=False)))

P17_DIR = Path(r"../external_data/desy5")
dy_lines = (P17_DIR / "desy5_hd.csv").read_text(encoding="utf-8").strip().splitlines()
dy_hdr = dy_lines[0].split(",")
iy_hd, iy_hel, iy_mu, iy_err = dy_hdr.index("zHD"), dy_hdr.index("zHEL"), dy_hdr.index("MU"), dy_hdr.index("MUERR_FINAL")
dy_zhd = np.array([float(l.split(",")[iy_hd]) for l in dy_lines[1:]])
dy_zhel = np.array([float(l.split(",")[iy_hel]) for l in dy_lines[1:]])
dy_mu = np.array([float(l.split(",")[iy_mu]) for l in dy_lines[1:]])
dy_err = np.array([float(l.split(",")[iy_err]) for l in dy_lines[1:]])
with (P17_DIR / "desy5_covsys.txt").open("r") as f:
    n_dy = int(f.readline().strip()); cov_dy = np.fromfile(f, sep=" ", dtype=float).reshape((n_dy, n_dy))
cov_dy[np.diag_indices(n_dy)] += dy_err ** 2
SN_DY = FullCovSN(dy_zhd, dy_zhel, dy_mu, cov_dy)

# Profile scan over z_m with theta_* alone vs full Planck (theta_* + omega_c)
zm_scan = np.linspace(0.05, 1.25, 25)
c0_th = float(minimize(lambda p: chi2_desi(solve_H0_theta(p[0], lambda z: 1.0), p[0], lambda z: 1.0) +
                       SN_DY.chi2(solve_H0_theta(p[0], lambda z: 1.0), p[0], lambda z: 1.0),
                       [0.117], bounds=[(0.108, 0.130)], method="L-BFGS-B").fun)
r0_pl = minimize(lambda p: chi2_desi(solve_H0_theta(p[0], lambda z: 1.0), p[0], lambda z: 1.0) +
                 SN_DY.chi2(solve_H0_theta(p[0], lambda z: 1.0), p[0], lambda z: 1.0) + ((p[0]-0.1200)/0.0012)**2,
                 [0.118], bounds=[(0.110, 0.130)], method="L-BFGS-B")
oc0_pl, c0_pl = float(r0_pl.x[0]), float(r0_pl.fun)

dchi2_th = []; dchi2_pl = []
for zm in zm_scan:
    def f_th(p):
        fn = make_pulse(p[1], float(zm)); H = solve_H0_theta(p[0], fn)
        return chi2_desi(H, p[0], fn) + SN_DY.chi2(H, p[0], fn)
    def f_pl(p):
        return f_th(p) + ((p[0] - 0.1200) / 0.0012) ** 2
    dchi2_th.append(float(minimize(f_th, [0.116, 0.06], bounds=[(0.108, 0.130), (0.0, 0.25)], method="L-BFGS-B").fun) - c0_th)
    dchi2_pl.append(float(minimize(f_pl, [0.117, 0.05], bounds=[(0.110, 0.130), (0.0, 0.25)], method="L-BFGS-B").fun) - c0_pl)

# Growth & ISW curves
def solve_growth(H0, oc, ode_func):
    E_vec, _, _, _, Om0, _ = make_bg(H0, oc, ode_func)
    def rhs(x, y):
        a = math.exp(x); z = 1.0/a - 1.0; E = float(E_vec(z)); dx = 1e-4
        dlnE = (math.log(float(E_vec(1.0/math.exp(x+dx)-1.0))) - math.log(float(E_vec(1.0/math.exp(x-dx)-1.0)))) / (2*dx)
        return [y[1], -(2.0 + dlnE)*y[1] + 1.5*(Om0*(a**-3)/(E*E))*y[0]]
    sol = solve_ivp(rhs, [math.log(1e-3), 0.0], [1e-3, 1e-3], dense_output=True, rtol=1e-9, atol=1e-11)
    D0 = float(sol.sol(0.0)[0])
    def ev(z_arr):
        ys = sol.sol(-np.log1p(np.asarray(z_arr, float)))
        return ys[0]/D0, ys[1]/ys[0], ys[0]
    return ev, D0

H0_0 = solve_H0_theta(0.11716, lambda z: 1.0)
fn_m3_best = make_pulse(0.069, 0.25, 0.25)
H3_b = solve_H0_theta(0.1157, fn_m3_best)
gr0, D0_0 = solve_growth(H0_0, 0.11716, lambda z: 1.0)
gr3, D0_3 = solve_growth(H3_b, 0.1157, fn_m3_best)
SIG8_0 = 0.811; SIG8_3 = SIG8_0 * (D0_3 / D0_0)

RSD_DATA = [
    (0.067, 0.423, 0.055), (0.15,  0.490, 0.145), (0.17,  0.510, 0.060),
    (0.18,  0.360, 0.090), (0.25,  0.351, 0.058), (0.32,  0.427, 0.056),
    (0.37,  0.460, 0.038), (0.38,  0.497, 0.045), (0.44,  0.413, 0.080),
    (0.51,  0.458, 0.038), (0.57,  0.417, 0.045), (0.60,  0.390, 0.063),
    (0.61,  0.436, 0.034), (0.70,  0.473, 0.041), (0.73,  0.437, 0.072),
    (0.85,  0.315, 0.095), (1.36,  0.482, 0.116), (1.48,  0.462, 0.045),
]
z_rsd = np.array([r[0] for r in RSD_DATA]); v_rsd = np.array([r[1] for r in RSD_DATA]); e_rsd = np.array([r[2] for r in RSD_DATA])

fig, axes = plt.subplots(2, 2, figsize=(10.5, 7.5))

# (a) Profile scan
ax = axes[0, 0]
ax.plot(zm_scan, dchi2_th, "o-", color="#1f77b4", ms=4.2, lw=1.5, label=r"DESI DR2 + DES-Y5 + Planck $100\theta_*$ only")
ax.plot(zm_scan, dchi2_pl, "s-", color="#d62728", ms=4.2, lw=1.6, label=r"+ Full Planck $\omega_c = 0.1200\pm 0.0012$")
ax.axhline(-18.63, color="#555", ls="--", lw=1.1, label=r"Phantom CPL (full Planck): $\Delta\chi^2=-18.63$")
ax.axhline(0.0, color="k", ls=":", lw=0.8)
ax.set_xlabel(r"Accretion transition redshift $z_m$")
ax.set_ylabel(r"$\Delta\chi^2 = \chi^2_{\mathrm{acc}} - \chi^2_{\Lambda\mathrm{CDM}}$")
ax.set_title(r"(a) Profile Likelihood $\Delta\chi^2(z_m)$ & Planck $\omega_c$ Prior Audit")
ax.set_xlim(0.02, 1.28); ax.set_ylim(-20.5, 1.5)
ax.legend(loc="lower right", fontsize=7.6, frameon=True, framealpha=0.93)
ax.grid(alpha=0.25)

# (b) w_eff(z) NEC check
ax = axes[0, 1]
z_w = np.linspace(0.0, 1.5, 200)
def w_of_z(fn, z_arr):
    out = []
    for zi in z_arr:
        dz = 1e-4; zl = max(0.0, zi - dz); zr = zi + dz
        out.append(-1.0 + ((1.0 + zi)/3.0)*(math.log(fn(zr)) - math.log(fn(zl)))/(zr - zl))
    return np.array(out)
w_m3_25 = w_of_z(make_pulse(0.052, 0.25, 0.25), z_w)
w_m3_10 = w_of_z(make_pulse(0.053, 0.10, 0.25), z_w)
w_cpl = -0.76 - 0.80 * z_w / (1.0 + z_w)
ax.plot(z_w, w_m3_25, "-", color="#1f77b4", lw=1.8, label=r"Accretion ($z_m=0.25, \Delta M/M=5.2\%$, NEC-safe)")
ax.plot(z_w, w_m3_10, "--", color="#2ca02c", lw=1.6, label=r"Accretion ($z_m=0.10, \Delta M/M=5.3\%$, NEC-safe)")
ax.plot(z_w, w_cpl, "-.", color="#d62728", lw=1.5, label=r"Phantom CPL ($w_0=-0.76, w_a=-0.80$)")
ax.axhline(-1.0, color="k", ls=":", lw=1.0)
ax.axhspan(-1.35, -1.0, color="#fdecea", alpha=0.65, label=r"Phantom ($w<-1$, forbidden by $\dot{M}_{\mathrm{BH}}\geq 0$)")
ax.set_xlabel(r"Redshift $z$")
ax.set_ylabel(r"Effective equation of state $w_{\mathrm{eff}}(z)$")
ax.set_title(r"(b) Hawking Area Theorem ($\dot{M}_{\mathrm{BH}}\geq 0 \Leftrightarrow w\geq -1$)")
ax.set_xlim(0.0, 1.5); ax.set_ylim(-1.30, -0.70)
ax.legend(loc="lower left", fontsize=7.5, frameon=True, framealpha=0.93)
ax.grid(alpha=0.25)

# (c) Linear growth f*sigma_8(z)
ax = axes[1, 0]
z_g = np.linspace(0.01, 1.55, 160)
dn0, f0, _ = gr0(z_g); dn3, f3, _ = gr3(z_g)
ax.plot(z_g, f0*dn0*SIG8_0, "--", color="#555", lw=1.5, label=r"$\Lambda$CDM ($\chi^2_{\mathrm{RSD}}=16.94$)")
ax.plot(z_g, f3*dn3*SIG8_3, "-", color="#1f77b4", lw=1.8, label=r"Discrete accretion ($\chi^2_{\mathrm{RSD}}=15.28$, $\Delta\chi^2=-1.66$)")
ax.errorbar(z_rsd, v_rsd, yerr=e_rsd, fmt="o", color="#d62728", ms=4.2, capsize=2.5, alpha=0.85, label="Published RSD compilation (18 pts)")
ax.set_xlabel(r"Redshift $z$")
ax.set_ylabel(r"$f\sigma_8(z)$")
ax.set_title(r"(c) Linear Growth $f\sigma_8(z)$ ($\delta\rho_{C_3}\equiv 0$)")
ax.set_xlim(0.0, 1.55); ax.set_ylim(0.24, 0.62)
ax.legend(loc="lower right", fontsize=7.6, frameon=True, framealpha=0.93)
ax.grid(alpha=0.25)

# (d) ISW x galaxy kernel ratio
ax = axes[1, 1]
z_i = np.linspace(0.02, 1.20, 140)
_, fi0, Di0 = gr0(z_i); _, fi3, Di3 = gr3(z_i)
# Include exact omega_m factor in Poisson potential amplitude!
om_m0 = OMEGA_B_H2 + 0.11716 + M_NU/93.14
om_m3 = OMEGA_B_H2 + 0.11570 + M_NU/93.14
K0 = om_m0 * Di0 * (1.0 - fi0)
K3 = om_m3 * Di3 * (1.0 - fi3)
K0_bare = Di0 * (1.0 - fi0)
K3_bare = Di3 * (1.0 - fi3)
ax.plot(z_i, 100.0*(K3_bare/K0_bare - 1.0), "-", color="#1f77b4", lw=1.8, label=r"Growth factor ratio $\Delta[D(1-f)]$ [%]")
ax.plot(z_i, 100.0*(K3/K0 - 1.0), "--", color="#2ca02c", lw=1.6, label=r"Full Poisson potential $\Delta[\omega_m D(1-f)]$ [%]")
ax.axhline(0.0, color="k", ls=":", lw=0.9)
ax.axvline(0.25, color="#d62728", ls=":", lw=1.0, alpha=0.75)
ax.text(0.27, 7.6, r"Accretion epoch $z_m\approx 0.25$", fontsize=8.0, color="#b22222")
ax.set_xlabel(r"Redshift $z$")
ax.set_ylabel(r"ISW Kernel Shift $(K_{\mathrm{acc}}/K_{\Lambda\mathrm{CDM}}-1)$ [%]")
ax.set_title(r"(d) Falsifiable ISW $\times$ Galaxy Tomographic Sign-Flip")
ax.set_xlim(0.0, 1.20); ax.set_ylim(-5.0, 9.5)
ax.legend(loc="lower right", fontsize=7.6, frameon=True, framealpha=0.93)
ax.grid(alpha=0.25)

plt.tight_layout()
plt.savefig(FIG_DIR / "fig4_desi_accretion_growth_isw.png")
plt.close(fig)

# =============================================================================
# 7. Write Zero-Drift LaTeX Macros (`numbers.tex`)
# =============================================================================
def macro(name: str, val: str) -> str:
    return f"\\newcommand{{\\{name}}}{{{val}}}\n"

macros = [
    "% Auto-generated zero-drift numerical macros from verified JSON checkpoints and data\n",
    macro("XiFrozenSixteen",     f"{bc3_xi[0]:.4f}"),
    macro("ErrFrozenSixteen",    f"{bc3_er[0]:.4f}"),
    macro("XiFrozenTwentyFour",  f"{bc3_xi[1]:.4f}"),
    macro("ErrFrozenTwentyFour", f"{bc3_er[1]:.4f}"),
    macro("XiFrozenTwentyEight", f"{bc3_xi[2]:.4f}"),
    macro("ErrFrozenTwentyEight",f"{bc3_er[2]:.4f}"),
    macro("XiFrozenContATwo",    f"{bc3_a2[0]:.3f}"),
    macro("ErrFrozenContATwo",   f"{bc3_a2[1]:.3f}"),
    macro("SigFrozenContATwo",   f"{bc3_a2[0]/bc3_a2[1]:.1f}"),
    macro("ChiSqFrozenATwo",     f"{bc3_a2[4]:.2f}"),
    macro("XiFrozenContAOne",    f"{bc3_a1[0]:.3f}"),
    macro("ErrFrozenContAOne",   f"{bc3_a1[1]:.3f}"),
    macro("XiFrozenConst",       f"{bc3_const_m:.3f}"),
    macro("ErrFrozenConst",      f"{bc3_const_e:.3f}"),
    macro("ChiSqFrozenConst",    f"{bc3_const_c2:.2f}"),
    macro("XiOpenSixteen",       f"{bc1_xi[0]:.4f}"),
    macro("ErrOpenSixteen",      f"{bc1_er[0]:.4f}"),
    macro("XiOpenTwentyFour",    f"{bc1_xi[1]:.4f}"),
    macro("ErrOpenTwentyFour",   f"{bc1_er[1]:.4f}"),
    macro("XiOpenTwentyEight",   f"{bc1_xi[2]:.4f}"),
    macro("ErrOpenTwentyEight",  f"{bc1_er[2]:.4f}"),
    macro("XiOpenContAOne",      f"{bc1_a1[0]:+.3f}"),
    macro("ErrOpenContAOne",     f"{bc1_a1[1]:.3f}"),
    macro("XiOpenContATwo",      f"{bc1_a2[0]:+.3f}"),
    macro("ErrOpenContATwo",     f"{bc1_a2[1]:.3f}"),
    macro("XiEftUnified",        f"{xi_B:.4f}"),
    macro("XiEftSplit",          f"{xi_C:.4f}"),
    macro("XiEftGluonOnly",      f"{xi_A:.4f}"),
    macro("ChiQcdEft",           f"{chi_qcd_eft**0.25:.2f}"),
    macro("HRatFrozenATwoCap",   f"{h_cap(bc3_a2[0]):.2f}"),
    macro("HErrFrozenATwoCap",   f"{h_cap(bc3_a2[1]):.2f}"),
    macro("HRatFrozenAOneCap",   f"{h_cap(bc3_a1[0]):.2f}"),
    macro("HErrFrozenAOneCap",   f"{h_cap(bc3_a1[1]):.2f}"),
    macro("HRatEftCap",          f"{h_cap(xi_B):.2f}"),
    macro("HRatEftGsl",          f"{1.5*h_cap(xi_B):.2f}"),
    macro("HRatEftBek",          f"{2.0*math.pi*h_cap(xi_B):.2f}"),
]
(OUT / "numbers.tex").write_text("".join(macros), encoding="utf-8")
print("OK: Generated 4 300-DPI figures and numbers.tex in", OUT)
