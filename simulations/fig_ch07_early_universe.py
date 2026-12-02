#!/usr/bin/env python3
"""
Generate all four Chapter 7 diagnostic figures (Early Universe & DESI DR2):
  1. figures/fig_ch7_inflation.png
  2. figures/fig_ch7_pbh_nanograv.png
  3. figures/fig_ch7_bbn_lithium.png
  4. figures/fig_ch7_unimodular_desi.png
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

PKG_ROOT = Path(__file__).resolve().parent.parent
_OUT_JSON = PKG_ROOT / "outputs" / "ch07_early_universe_desi.json"
DATA_JSON = _OUT_JSON if _OUT_JSON.exists() else (PKG_ROOT / "data" / "reference_outputs" / "ch07_early_universe_desi.json")
FIG_DIR = PKG_ROOT / "outputs" / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

NAVY = "#1B365D"
TEAL = "#1F6F78"
CRIMSON = "#9E2A2B"
AMBER = "#C87D20"
PURPLE = "#5B3A70"
SLATE = "#5C6B73"
GREEN = "#2E7D32"

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.labelsize": 9.5,
    "legend.fontsize": 8.0,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "axes.grid": True,
    "grid.linestyle": ":",
    "grid.alpha": 0.45,
})


def make_fig71_inflation(d: dict) -> None:
    s71 = d["sec71_inflation"]
    fig, axes = plt.subplots(2, 2, figsize=(12.2, 8.8), dpi=220)
    fig.suptitle("Chapter 7: Conformal Curvature Inflation, Multi-Survey $n_s$ Audit, and Critical-Boundary $\\xi R\\chi^2$",
                 fontsize=12.5, fontweight="bold", color=NAVY, y=0.98)

    # (a) Plateau potential
    ax = axes[0, 0]
    phi = np.linspace(0.0, 6.2, 400)
    v_norm = (1.0 - np.exp(-math.sqrt(2.0 / 3.0) * phi)) ** 2
    ax.plot(phi, v_norm, color=NAVY, lw=2.3, label=r"$V(\phi)/V_0 = (1 - e^{-\sqrt{2/3}\,\phi/M_{\mathrm{Pl,red}}})^2$")
    p55 = s71["rows"]["N55"]["phi_star_ODE"]
    pend = s71["phi_end_ODE"]
    ax.scatter([p55], [(1.0 - math.exp(-math.sqrt(2.0 / 3.0) * p55)) ** 2], color=TEAL, s=60, zorder=5,
               label=rf"$N_* = 55$ ($\phi_* = {p55:.2f}\,M_{{\mathrm{{Pl,red}}}}$)")
    ax.scatter([pend], [(1.0 - math.exp(-math.sqrt(2.0 / 3.0) * pend)) ** 2], color=CRIMSON, s=60, zorder=5,
               label=rf"Inflation end ($\epsilon_H = 1$, $\phi_{{\mathrm{{end}}}} = {pend:.2f}$)")
    ax.annotate("Identical Starobinsky / critical $\\xi R\\chi^2$ plateau\nFakeon UV pole: $(H_{\\mathrm{inf}}/M_{\\mathrm{UV}})^4 = 9.79 \\times 10^{-28}$",
                xy=(p55, 0.97), xytext=(1.55, 0.45), fontsize=8.3,
                bbox=dict(boxstyle="round,pad=0.35", fc="#F4F7FA", ec=NAVY, lw=0.9),
                arrowprops=dict(arrowstyle="->", color=TEAL, lw=1.2))
    ax.set_title("(a) Einstein-Frame Plateau & UV Fakeon Decoupling")
    ax.set_xlabel(r"Canonical field $\phi / M_{\mathrm{Pl,red}}$")
    ax.set_ylabel(r"Normalized potential $V(\phi)/V_0$")
    ax.set_ylim(-0.02, 1.12)
    ax.legend(loc="lower right")

    # (b) (n_s, r) plane with ALL datasets (H1) + leading analytic curve (H2)
    ax = axes[0, 1]
    ax.axvspan(0.9649 - 0.0042, 0.9649 + 0.0042, color="#6EA4D8", alpha=0.22, label=r"Planck 2018 ($0.9649 \pm 0.0042$)")
    ax.axvspan(0.9679 - 0.0033, 0.9679 + 0.0033, color="#67B26F", alpha=0.20, label=r"CMB-SPA primary ($0.9679 \pm 0.0033$)")
    ax.axvspan(0.9743 - 0.0034, 0.9743 + 0.0034, color="#E8A26A", alpha=0.24, label=r"P-ACT-LB ($0.9743 \pm 0.0034$)")
    ax.axvline(0.9666, color=PURPLE, ls=":", lw=1.3, label=r"ACT DR6 alone ($0.9666 \pm 0.0077$)")
    ax.axhline(0.036, color=CRIMSON, ls="--", lw=1.6, label=r"BICEP/Keck BK18 $r < 0.036$ (95% CL)")

    ns_grid = np.array([s71["rows"][f"N{n}"]["ns_ODE"] for n in (50, 55, 57, 60)])
    r_grid = np.array([s71["rows"][f"N{n}"]["r_ODE"] for n in (50, 55, 57, 60)])
    n_lo = np.linspace(45, 65, 80)
    ax.plot(1.0 - 2.0 / n_lo, 12.0 / (n_lo ** 2), color=SLATE, ls="--", lw=1.5, label=r"Analytic LO ($1-2/N, 12/N^2$)")
    ax.plot(ns_grid, r_grid, color=NAVY, lw=2.3, label=r"Exact RK45 ODE (Higgs/Starobinsky class)")
    for n, col, dx, dy in ((50, SLATE, -0.0042, 0.0085), (55, TEAL, -0.0020, 0.0095), (60, AMBER, 0.0012, 0.0085)):
        rn = s71["rows"][f"N{n}"]
        ax.scatter([rn["ns_ODE"]], [rn["r_ODE"]], color=col, edgecolor="k", s=55, zorder=6)
        ax.annotate(f"$N_*={n}$", xy=(rn["ns_ODE"], rn["r_ODE"]),
                    xytext=(rn["ns_ODE"] + dx, rn["r_ODE"] + dy),
                    fontsize=8.0, color=col, fontweight="bold",
                    arrowprops=dict(arrowstyle="->", color=col, lw=0.9))
    ax.set_title("(b) $(n_s, r)$ Plane vs. Planck, ACT DR6, CMB-SPA & P-ACT-LB")
    ax.set_xlabel(r"Scalar spectral index $n_s$")
    ax.set_ylabel(r"Tensor-to-scalar ratio $r$")
    ax.set_xlim(0.948, 0.982)
    ax.set_ylim(0.0, 0.043)
    ax.legend(loc="upper left", fontsize=7.4, ncol=1)

    # (c) Mechanism 16B unitarity scales
    ax = axes[1, 0]
    lam_arr = np.geomspace(1e-10, 0.3, 250)
    ratio_xi = s71["mech_16B"]["xi_over_sqrt_lambda"]
    xi_arr = ratio_xi * np.sqrt(lam_arr)
    Mpl = 2.435323e18
    Hinf = s71["SR_N55"]["H_inf_GeV"]
    lam_uvac = np.minimum(Mpl / xi_arr, Mpl)
    lam_uinf = np.minimum(Mpl / np.sqrt(xi_arr), Mpl)
    ax.axvspan(1e-6, 1e-4, color="#A8DEC6", alpha=0.32, label=r"Critical window $\lambda_{\mathrm{eff}} \in [10^{-6}, 10^{-4}]$ [POSTULATE]")
    ax.loglog(lam_arr, lam_uinf, color=NAVY, ls="--", lw=2.0, label=r"Inflationary cutoff $\Lambda_{U,\mathrm{inf}} = M_{\mathrm{Pl,red}}/\sqrt{\xi}$")
    ax.loglog(lam_arr, lam_uvac, color=TEAL, lw=2.4, label=r"Vacuum unitarity $\Lambda_{U,\mathrm{vac}} = M_{\mathrm{Pl,red}}/\xi$")
    ax.axhline(Hinf, color=CRIMSON, ls="-.", lw=1.6, label=r"$H_{\mathrm{inf}} = 1.47\times 10^{13}\,\mathrm{GeV}$")
    ax.axhline(s71["mech_16A"]["Lambda_sp_GeV"], color=AMBER, ls=":", lw=1.8,
               label=r"16A Dvali $\Lambda_{\mathrm{sp}} = 1.03\times 10^{13}\,\mathrm{GeV}$")
    for lv in (1e-6, 1e-4):
        ax.scatter([lv], [Mpl / (ratio_xi * math.sqrt(lv))], color=TEAL, edgecolor="k", s=50, zorder=6)
    ax.annotate(r"$\xi = 47.3$ to $473.4$" + "\n" + r"$\Lambda_{U,\mathrm{vac}}/H_{\mathrm{inf}} = 351\times$ to $3{,}508\times$",
                xy=(1e-5, Mpl / (ratio_xi * math.sqrt(1e-5))), xytext=(3e-10, 4e14), fontsize=8.3,
                bbox=dict(boxstyle="round,pad=0.32", fc="#F4FBF7", ec=TEAL, lw=0.9),
                arrowprops=dict(arrowstyle="->", color=TEAL, lw=1.2))
    ax.set_title("(c) Critical Higgs / $\\xi R\\chi^2$ Unitarity Window [MODEL]")
    ax.set_xlabel(r"Effective boundary quartic coupling $\lambda_{\mathrm{eff}}$")
    ax.set_ylabel(r"Energy / unitarity scale [GeV]")
    ax.set_xlim(1e-10, 0.3)
    ax.set_ylim(2e12, 6e18)
    ax.legend(loc="lower left", fontsize=7.5)

    # (d) 10.73-order one-loop shortfall vs 16B
    ax = axes[1, 1]
    a_arr = np.geomspace(1e-2, 5e10, 200)
    As_arr = s71["rows"]["N55"]["As_over_M2_ODE"] / a_arr
    ax.loglog(a_arr, As_arr, color=NAVY, lw=2.3, label=r"Exact ODE $A_s(\alpha)$ at $N_* = 55$")
    ax.axhline(2.10e-9, color=TEAL, ls="--", lw=1.5, label=r"Planck 2018 $A_s = 2.10 \times 10^{-9}$")
    ax.axhline(1.0, color=CRIMSON, ls=":", lw=1.5, label=r"Perturbativity limit ($A_s = 1$)")
    a1l = s71["alpha_1L"]
    areq = s71["SR_N55"]["alpha_req"]
    ax.scatter([a1l], [s71["As_at_1L_N55"]], color=CRIMSON, edgecolor="k", s=65, zorder=6)
    ax.scatter([areq], [2.10e-9], color=PURPLE, marker="D", edgecolor="k", s=65, zorder=6,
               label=r"16B $\alpha_{\mathrm{eff}} = 3\xi^2/\lambda_{\mathrm{eff}}$ [MODEL/POSTULATE]")
    ax.annotate(rf"1-loop SM $\alpha_{{\mathrm{{1L}}}} = {a1l:.4f}$" + "\n" + rf"$A_s = {s71['As_at_1L_N55']:.1f}$ (gap $10^{{{s71['log10_gap']:.2f}}}$, [OPEN])",
                xy=(a1l, s71["As_at_1L_N55"]), xytext=(2.5, 40.0), fontsize=8.1,
                bbox=dict(boxstyle="round,pad=0.3", fc="#FDF3F3", ec=CRIMSON, lw=0.9),
                arrowprops=dict(arrowstyle="->", color=CRIMSON, lw=1.1))
    ax.annotate(r"16B critical boundary [MODEL/POSTULATE]:" + "\n" + r"$\alpha_{\mathrm{eff}} = 3\xi^2/\lambda_{\mathrm{eff}} = 6.72 \times 10^9$" + "\n" + r"(16A tower needs $N_{\mathrm{sp}} = 5.63 \times 10^{10}$)",
                xy=(areq, 2.10e-9), xytext=(4e3, 1e-4), fontsize=8.0,
                bbox=dict(boxstyle="round,pad=0.3", fc="#F7F2FA", ec=PURPLE, lw=0.9),
                arrowprops=dict(arrowstyle="->", color=PURPLE, lw=1.1))
    ax.set_title("(d) One-Loop $R^2$ Amplitude Shortfall vs. 16B Boundary")
    ax.set_xlabel(r"Effective stiffness $\alpha_{\mathrm{eff}} = (M_{\mathrm{Pl,red}}/M)^2$ or $3\xi^2/\lambda_{\mathrm{eff}}$")
    ax.set_ylabel(r"Primordial scalar amplitude $A_s$")
    ax.set_xlim(1e-2, 5e10)
    ax.set_ylim(1e-10, 1e3)
    ax.legend(loc="lower left", fontsize=7.6)

    plt.tight_layout(rect=[0, 0, 1, 0.955])
    fig.savefig(FIG_DIR / "fig_ch7_inflation.png")
    plt.close(fig)


def make_fig72_pbh_nanograv(d: dict) -> None:
    s72 = d["sec72_pbh_nanograv"]
    fig, axes = plt.subplots(2, 2, figsize=(12.2, 8.8), dpi=220)
    fig.suptitle("Chapter 7: Primordial Black Holes, NANOGrav 15-Year Phase-Boundary Audit, and Regular Fakeon Cores",
                 fontsize=12.5, fontweight="bold", color=NAVY, y=0.98)

    # (a) GW spectra
    ax = axes[0, 0]
    f = np.geomspace(3e-10, 3e-7, 160)
    f_ng = np.geomspace(2e-9, 3e-8, 50)
    om_ng = s72["NG15_Omega_fyr"] * ((f_ng / (1.0 / (365.25 * 86400.0))) ** (2.0 / 3.0))
    ax.axvspan(1e-9, 3e-8, color="#D8F0E8", alpha=0.40, label="NANOGrav 15-yr band (1--30 nHz)")
    ax.fill_between(f_ng, om_ng * 0.5, om_ng * 1.6, color=TEAL, alpha=0.22)
    ax.loglog(f_ng, om_ng, color=TEAL, ls="--", lw=2.0, label=r"NANOGrav 15-yr SMBHB ($A_{\mathrm{GWB}} = 2.4\times 10^{-15}$)")
    # Converged Kohri-Terada shape anchored to 1.39e-9 at 10 nHz & peak 2.94e-9 at 18 nHz
    f_pk = 1.8e-8
    om_sigw_curve = 2.94e-9 * np.exp(-0.5 * ((np.log(f / f_pk) / 0.52) ** 2))
    ax.loglog(f, om_sigw_curve, color=NAVY, lw=2.2, label=r"Kohri--Terada SIGW [MODEL] ($1.39\times 10^{-9}$ at 10 nHz)")
    f_dw = 1.87e-8
    om_dw = 1.68e-9 * np.where(f < f_dw, (f / f_dw) ** 3, (f / f_dw) ** -1)
    ax.loglog(f, om_dw, color=PURPLE, lw=2.0, label="17A PeV-tension DW (155 MeV, 18.7 nHz, [OPEN])")
    f_sw = 7.42e-8
    om_sw = 1.94e-9 * ((f / f_sw) ** 3) * ((7.0 / (4.0 + 3.0 * ((f / f_sw) ** 2))) ** 3.5)
    ax.loglog(f, om_sw, color=AMBER, ls="-.", lw=2.0, label=r"17B 1st-order PT [MODEL/OPEN] ($\alpha_{\mathrm{PT}} = 1.0$)")
    ax.axhline(1.1e-6, color=SLATE, ls=":", lw=1.4, label=r"BBN $\Delta N_{\mathrm{eff}} < 0.2$ ceiling ($1.1\times 10^{-6}$)")
    ax.axhline(s72["Omega_tens_10nHz"], color=CRIMSON, ls="--", lw=1.4,
               label=r"Unmodified baseline tensors/SIGW ($\leq 5.2\times 10^{-18}$)")
    ax.set_title("(a) Nanohertz GW Spectra vs. Standard SMBHB Signal")
    ax.set_xlabel("Gravitational wave frequency $f$ [Hz]")
    ax.set_ylabel(r"Spectral density $\Omega_{\mathrm{GW}}(f) h^2$")
    ax.set_xlim(3e-10, 3e-7)
    ax.set_ylim(1e-20, 1e-5)
    ax.legend(loc="lower left", fontsize=7.2)

    # (b) 17A Domain-Wall Tension Audit vs Bare QCD Z3
    ax = axes[0, 1]
    T_arr = np.linspace(80.0, 310.0, 120)
    sig_cbrt = 173.86e3 * ((T_arr / 155.0) ** (2.0 / 3.0))
    M_hor_arr = 4.925 * ((155.0 / T_arr) ** 2)
    ax.axvspan(100.0, 155.0, color="#D8F0E8", alpha=0.40, label="NANOGrav frequency window (100--155 MeV)")
    l1, = ax.semilogy(T_arr, sig_cbrt, color=PURPLE, lw=2.3, label=r"17A required $\sigma_{\mathrm{DW}}^{1/3}(T_{\mathrm{ann}})$ [GeV]")
    l2 = ax.axhline(0.4756, color=CRIMSON, ls="--", lw=1.8, label=r"Bare QCD $\mathbb{Z}_3$ wall $\sigma_{\mathrm{QCD}}^{1/3} = 0.476\,\mathrm{GeV}$")
    ax.scatter([100.0, 155.0], [116.86e3, 173.86e3], color=PURPLE, edgecolor="k", s=50, zorder=6)
    ax.annotate("17A tension no-go (155 MeV):\n" + r"$\sigma_{\mathrm{DW}}^{1/3} = 1.74 \times 10^5\,\mathrm{GeV}$" + "\n" + r"Bare QCD $\mathbb{Z}_3$ wall falls $4.88\times 10^{16}\times$ short",
                xy=(155.0, 173.86e3), xytext=(168.0, 2.5e3), fontsize=8.0,
                bbox=dict(boxstyle="round,pad=0.32", fc="#FDF3F3", ec=CRIMSON, lw=0.9),
                arrowprops=dict(arrowstyle="->", color=CRIMSON, lw=1.1))
    ax2 = ax.twinx()
    l3, = ax2.semilogy(T_arr, M_hor_arr, color=TEAL, ls="-.", lw=1.8, label=r"Horizon mass $M_H(T_{\mathrm{ann}})$ [$M_\odot$]")
    ax2.set_ylabel(r"Horizon mass $M_H$ [$M_\odot$] (teal)", color=TEAL)
    ax2.grid(False)
    ax.set_title(r"(b) 17A Domain-Wall Tension Deficit vs. Bare QCD $\mathbb{Z}_3$")
    ax.set_xlabel(r"Annihilation temperature $T_{\mathrm{ann}}$ [MeV]")
    ax.set_ylabel(r"Wall tension scale $\sigma_{\mathrm{DW}}^{1/3}$ [GeV] (purple)", color=PURPLE)
    ax.set_ylim(0.1, 1e6)
    lines = [l1, l2, l3]
    ax.legend(lines, [ln.get_label() for ln in lines], loc="center right", bbox_to_anchor=(0.99, 0.30), fontsize=7.3, framealpha=0.92)

    # (c) SIGW Amplitude vs PBH ceiling
    ax = axes[1, 0]
    p_scan = np.geomspace(1e-3, 6e-2, 160)
    om_si = 0.822 * 0.39 * 4.184e-5 * (p_scan ** 2)
    from math import erfc
    f_pbh = np.array([1.0e9 * (0.023716 ** -0.5) * erfc(0.45 / math.sqrt(2.0 * (16.0 / 81.0) * p)) for p in p_scan])
    l1, = ax.loglog(p_scan, om_si, color=NAVY, lw=2.3, label=r"Scale-invariant SIGW $\Omega_{\mathrm{GW}}^{\mathrm{SI}} h^2(10\,\mathrm{nHz})$")
    l2 = ax.axhline(1.1e-9, color=TEAL, ls="--", lw=1.6, label=r"NANOGrav 15-yr ref. ($1.10\times 10^{-9}$)")
    l3 = ax.axvline(0.030, color=CRIMSON, ls="-.", lw=1.6, label=r"Gaussian PBH ceiling ($P_\zeta \approx 0.030$)")
    ax.axvspan(0.030, 6e-2, color=CRIMSON, alpha=0.10)
    ax.scatter([s72["P_req_SI"]], [1.1e-9], color=TEAL, edgecolor="k", s=55, zorder=6)
    ax2 = ax.twinx()
    l4, = ax2.loglog(p_scan, np.maximum(f_pbh, 1e-18), color=AMBER, lw=2.2, label=r"PBH fraction $f_{\mathrm{PBH}}$ ($M_H = 0.024\,M_\odot$)")
    ax2.axhline(1.0, color=AMBER, ls=":", lw=1.3)
    ax2.set_ylim(1e-16, 1e6)
    ax2.set_ylabel(r"PBH abundance $f_{\mathrm{PBH}}$ (amber)", color=AMBER)
    ax2.grid(False)
    ax.set_title("(c) Exploratory SIGW Amplitude vs. PBH Overproduction Ceiling")
    ax.set_xlabel(r"Small-scale curvature power $P_\zeta(k_{\mathrm{PTA}})$ [MODEL]")
    ax.set_ylabel(r"$\Omega_{\mathrm{GW}}^{\mathrm{SI}} h^2$ (navy)", color=NAVY)
    ax.set_xlim(1e-3, 6e-2)
    ax.set_ylim(1e-11, 1e-6)
    ax.xaxis.set_minor_formatter(plt.NullFormatter())
    lines = [l1, l2, l3, l4]
    ax.legend(lines, [ln.get_label() for ln in lines], loc="upper left", fontsize=7.3)

    # (d) Hayward Fakeon-Saturated Core Hawking Quenching + K_max inset
    ax = axes[1, 1]
    M_arr = np.geomspace(0.1876, 10.0, 260)
    T_schw = 1.0 / (8.0 * math.pi * M_arr)
    T_hay = []
    for mv in M_arr:
        mu = mv * math.sqrt(48.0)
        roots = np.roots([1.0, -2.0 * mu, 0.0, 2.0 * mu])
        xp = float(np.max(roots[np.abs(roots.imag) < 1e-9].real))
        dfdx = 2.0 * mu * xp * (xp ** 3 - 4.0 * mu) / ((xp ** 3 + 2.0 * mu) ** 2)
        T_hay.append(max((1.0 / (4.0 * math.pi)) * math.sqrt(48.0) * dfdx, 1e-6))
    ax.loglog(M_arr, T_schw, color=CRIMSON, ls="--", lw=1.8, label=r"Singular Schwarzschild $T_H = (8\pi M/M_P)^{-1} T_P$")
    ax.loglog(M_arr, T_hay, color=NAVY, lw=2.3, label=r"Hayward fakeon core ($\ell_0 = \ell_P/\sqrt{48}$)")
    ax.axvline(0.1875, color=TEAL, ls=":", lw=1.6)
    ax.scatter([0.2449], [s72["hayward_core"]["T_H_max_over_TP"]], color=AMBER, edgecolor="k", s=55, zorder=6)
    ax.annotate(r"$T_{H,\max} = 0.123\,T_P$", xy=(0.2449, 0.1225), xytext=(0.16, 0.44), fontsize=8.0,
                bbox=dict(boxstyle="round,pad=0.25", fc="#F4F7FA", ec=NAVY), arrowprops=dict(arrowstyle="->", color=NAVY))
    ax.annotate(r"Zero-$T_H$ remnant: $M_{\mathrm{rem}} = \frac{3}{16} M_P = 0.1875\,M_P$" + "\n(DEC & Cauchy caveats upgraded in Ch. 8)",
                xy=(0.1875, 2e-3), xytext=(0.42, 1.3e-3), fontsize=7.9,
                bbox=dict(boxstyle="round,pad=0.3", fc="#F2FAF6", ec=TEAL), arrowprops=dict(arrowstyle="->", color=TEAL))
    ax.set_title("(d) Regular Hayward Core: Hawking Quenching & Remnant")
    ax.set_xlabel(r"PBH mass $M / M_P$")
    ax.set_ylabel(r"Hawking temperature $T_H / T_P$")
    ax.set_xlim(0.14, 10.0)
    ax.set_ylim(1e-4, 1.0)
    ax.legend(loc="lower right", fontsize=7.4)

    # K/Kmax inset
    ax_in = ax.inset_axes([0.53, 0.49, 0.44, 0.42])
    xr = np.geomspace(0.05, 30.0, 200)
    mu_demo = 10.0
    f_r = 1.0 - 2.0 * mu_demo * xr ** 2 / (xr ** 3 + 2.0 * mu_demo)
    fp_r = 2.0 * mu_demo * xr * (xr ** 3 - 4.0 * mu_demo) / ((xr ** 3 + 2.0 * mu_demo) ** 2)
    fpp_r = -4.0 * mu_demo * (xr ** 6 - 14.0 * mu_demo * xr ** 3 + 4.0 * mu_demo ** 2) / ((xr ** 3 + 2.0 * mu_demo) ** 3)
    K_hay = fpp_r ** 2 + 4.0 * (fp_r / xr) ** 2 + 4.0 * ((1.0 - f_r) / (xr ** 2)) ** 2
    K_schw = 48.0 * (mu_demo ** 2) / (xr ** 6)
    ax_in.loglog(xr, K_schw / 24.0, color=CRIMSON, ls="--", lw=1.3)
    ax_in.loglog(xr, K_hay / 24.0, color=NAVY, lw=1.7)
    ax_in.axhline(1.0, color=TEAL, ls=":", lw=1.0)
    ax_in.set_title(r"$K_{\max} = 24/\ell_0^4$", fontsize=7.8)
    ax_in.set_xlabel(r"$r/\ell_0$", fontsize=7.5)
    ax_in.set_ylabel(r"$K/K_{\max}$", fontsize=7.5)
    ax_in.set_ylim(1e-6, 1e6)
    ax_in.tick_params(labelsize=6.8)

    plt.tight_layout(rect=[0, 0, 1, 0.955])
    fig.savefig(FIG_DIR / "fig_ch7_pbh_nanograv.png")
    plt.close(fig)


def make_fig73_bbn_lithium(d: dict) -> None:
    s73 = d["sec73_bbn_lithium"]
    fig, axes = plt.subplots(2, 2, figsize=(12.2, 8.8), dpi=220)
    fig.suptitle(r"Chapter 7: Model F Big Bang Nucleosynthesis ($N_{\mathrm{eff}} = 3.044$) and Unified $^7\mathrm{Li}$ Boundary Audit",
                 fontsize=12.5, fontweight="bold", color=NAVY, y=0.98)

    # (a) BBN response Delta Yp vs |Delta G/G| comparing high-precision network vs N_eff scaling (H5)
    ax = axes[0, 0]
    dg_arr = np.geomspace(1e-8, 0.1, 120)
    dyp_neff = 0.0135 * (10.75 / 1.75) * dg_arr
    dyp_net_line = abs(s73["dYp_dlnG_network"]) * dg_arr
    ax.loglog(dg_arr, dyp_neff, color=SLATE, ls="--", lw=1.8, label=r"Analytical $N_{\mathrm{eff}}$-scaling ($|\Delta Y_p| \approx 0.083\,|\Delta G/G|$)")
    ax.loglog(dg_arr, dyp_net_line, color=NAVY, lw=2.3, label=r"8-species Radau network ($\mathrm{rtol}=10^{-12}$, $|\Delta Y_p| = 0.088\,|\Delta G/G|$)")
    ax.axhline(0.0034, color=CRIMSON, ls=":", lw=1.6, label=r"Observational $^4\mathrm{He}$ $1\sigma$ error ($\pm 0.0034$, Aver+ 2021)")
    bw = s73["broad_window_canon"]
    lum = s73["luminal_drag_excluded"]
    ax.scatter([abs(bw["delta_G_over_G"])], [abs(bw["Delta_Yp_network"])], color=TEAL, edgecolor="k", s=75, zorder=6,
               label=r"Canonical broad window ($c_2=10^{-3}$): $|\Delta Y_p| = 1.31\times 10^{-4}$")
    ax.scatter([abs(lum["delta_G_over_G"])], [abs(lum["Delta_Yp_network"])], color=AMBER, marker="s", edgecolor="k", s=65, zorder=6,
               label=r"Luminal curve (Ch. 6 drag-excluded): $|\Delta Y_p| = 1.75\times 10^{-8}$")
    ax.annotate("Canonical broad window:\n" + r"$|\Delta G/G| = 1.50\times 10^{-3}$ ($67\times$ safe)" + "\n" + r"$\Delta Y_p = -1.31\times 10^{-4}$ ($26\times$ below $\sigma_{\mathrm{obs}}$)",
                xy=(abs(bw["delta_G_over_G"]), abs(bw["Delta_Yp_network"])), xytext=(1.2e-7, 2.5e-4), fontsize=7.9,
                bbox=dict(boxstyle="round,pad=0.3", fc="#F2FAF6", ec=TEAL), arrowprops=dict(arrowstyle="->", color=TEAL))
    ax.set_title(r"(a) BBN $|\Delta Y_p|$ Response vs. $|\Delta G/G|$ (Calibrated Network)")
    ax.set_xlabel(r"Fractional BBN gravitational shift $|\Delta G / G|_{\mathrm{BBN}}$")
    ax.set_ylabel(r"Absolute helium shift $|\Delta Y_p|$ (negative for $\Delta G < 0$)")
    ax.set_xlim(1e-8, 0.1)
    ax.set_ylim(1e-9, 2e-2)
    ax.legend(loc="lower right", fontsize=7.2)

    # (b) Mechanism 18B Tsallis scan in Hou et al. (2017) convention q_Hou = 2 - q_ours (Hou et al. (2017) sign convention) & Korn+ 2006
    ax = axes[0, 1]
    qs = np.array([r["q_Hou"] for r in s73["mech_18B_tsallis_quad"]])
    li_q = np.array([r["Li7_pred"] * 1e10 for r in s73["mech_18B_tsallis_quad"]])
    dh_q = np.array([r["DH_pred"] * 1e5 for r in s73["mech_18B_tsallis_quad"]])
    korn = s73["mech_18C_Korn2006_published"]
    k_lo = (korn["Li7H_Korn2006"] - korn["Li7H_Korn2006_minus"]) * 1e10
    k_hi = (korn["Li7H_Korn2006"] + korn["Li7H_Korn2006_plus"]) * 1e10
    ax.axvspan(1.069, 1.082, color="#D6EAF8", alpha=0.65, label=r"Hou+ 2017 cutoff band ($q_{\mathrm{Hou}} \in [1.069, 1.082]$)")
    ax.axhspan(1.58 - 0.31, 1.58 + 0.31, color="#F6D5D5", alpha=0.60, label=r"Raw Spite plateau $1.58 \pm 0.31$ ($1\sigma$)")
    ax.axhspan(k_lo, k_hi, color="#D8F3E6", alpha=0.60, label=r"Korn+ 06 published $A(\mathrm{Li}) = 2.54 \pm 0.10$ ($3.47^{+0.90}_{-0.71}$)")
    l1, = ax.plot(qs, li_q, color=CRIMSON, lw=2.4, marker="o", ms=4.5, label=r"18B Tsallis $10^{10}\,^7\mathrm{Li/H}(q_{\mathrm{Hou}})$")
    ax.axvline(1.0, color=SLATE, ls=":", lw=1.4)
    p_tail = s73["mech_18B_tsallis_quad"][0]["Li7_pull_quad"]
    p_hou_hi = s73["mech_18B_tsallis_quad"][-1]["Li7_pull_quad"]
    ax.annotate(rf"$q_{{\mathrm{{Hou}}}}=0.93$ ($q_{{\mathrm{{ours}}}}=1.07$):" + "\n" + rf"${li_q[0]:.2f}$ (${p_tail:+.1f}\sigma$, tail)",
                xy=(qs[0], li_q[0]), xytext=(0.936, 8.6),
                fontsize=7.1, bbox=dict(boxstyle="round,pad=0.22", fc="#FDF3F3", ec=CRIMSON),
                arrowprops=dict(arrowstyle="->", color=CRIMSON))
    ax.annotate(rf"Hou band ($q_{{\mathrm{{Hou}}}}=1.082$): ${li_q[-1]:.2f}$ (${p_hou_hi:+.2f}\sigma$)" + "\n" + r"D/H $+0.51\sigma$, BUT $\Gamma_{\mathrm{coll}}/H \sim 10^{15}$ [NO-GO]",
                xy=(qs[-1], li_q[-1]), xytext=(0.985, 5.8),
                fontsize=7.0, bbox=dict(boxstyle="round,pad=0.22", fc="#F4F7FA", ec=NAVY),
                arrowprops=dict(arrowstyle="->", color=NAVY))
    ax2 = ax.twinx()
    l2, = ax2.plot(qs, dh_q, color=NAVY, ls="--", lw=2.0, label=r"18B $10^5\,\mathrm{D/H}(q_{\mathrm{Hou}})$ (right axis)")
    ax2.set_ylabel(r"$10^5\,\mathrm{D/H}$ (navy)", color=NAVY)
    ax2.set_ylim(2.1, 2.8)
    ax2.grid(False)
    ax.set_title(r"(b) 18B Tsallis Audit ($q_{\mathrm{Hou}} = 2 - q_{\mathrm{ours}}$) & Thermalization Barrier")
    ax.set_xlabel(r"Hou+ (2017) parameter $q_{\mathrm{Hou}} = 2 - q_{\mathrm{ours}}$ ($q_{\mathrm{Hou}} > 1$: cutoff)")
    ax.set_ylabel(r"$10^{10}\,^7\mathrm{Li/H}$ (crimson)", color=CRIMSON)
    ax.set_xlim(0.922, 1.092)
    ax.set_ylim(0.5, 17.5)
    handles, labels = ax.get_legend_handles_labels()
    ax.legend(handles + [l2], labels + [l2.get_label()], loc="upper right", fontsize=6.2, framealpha=0.93)

    # (c) Model F Einstein-Aether |Delta G/G|_BBN across broad window vs luminal curve (H6)
    ax = axes[1, 0]
    c2_arr = np.geomspace(1e-7, 1e-1, 160)
    dg_c2 = 1.5 * c2_arr / (1.0 + 1.5 * c2_arr)
    ax.loglog(c2_arr, dg_c2, color=NAVY, lw=2.3, label=r"Broad window ($c_{13}=0, c_{14}\ll c_2$): $|\Delta G/G|_{\mathrm{BBN}} \simeq \frac{3}{2}c_2/(1+\frac{3}{2}c_2)$")
    ax.axhspan(0.10, 0.30, color=CRIMSON, alpha=0.14)
    ax.axhline(0.10, color=CRIMSON, ls="--", lw=1.6, label=r"BBN expansion bound $|\Delta G/G|_{\mathrm{BBN}} < 0.10$")
    ax.axvspan(1e-7, 5.3e-5, color=AMBER, alpha=0.14, label=r"Ch. 6 moving-galaxy drag excluded ($c_2 < 5.3\times 10^{-5}$ [MODEL])")
    ax.scatter([1e-3], [abs(bw["delta_G_over_G"])], color=TEAL, edgecolor="k", s=75, zorder=6)
    ax.scatter([1e-7], [abs(lum["delta_G_over_G"])], color=AMBER, marker="s", edgecolor="k", s=65, zorder=6)
    ax.annotate("Canonical broad-window point:\n" + r"$c_2 = 10^{-3}, c_{14} = 10^{-10}$" + "\n" + r"$|\Delta G/G|_{\mathrm{BBN}} = 1.50\times 10^{-3}$ ($67\times$ safe)",
                xy=(1e-3, abs(bw["delta_G_over_G"])), xytext=(2.5e-5, 2e-5), fontsize=7.9,
                bbox=dict(boxstyle="round,pad=0.3", fc="#F2FAF6", ec=TEAL), arrowprops=dict(arrowstyle="->", color=TEAL))
    ax.annotate("Luminal curve ($c_{14}=10^{-7}$):\nExcluded by Ch. 6 drag\n" + r"($\bar{\eta}_{\mathrm{ae}} \approx 26.7$)",
                xy=(1e-7, abs(lum["delta_G_over_G"])), xytext=(4e-7, 1.5e-6), fontsize=7.6,
                bbox=dict(boxstyle="round,pad=0.25", fc="#FFF8EB", ec=AMBER), arrowprops=dict(arrowstyle="->", color=AMBER))
    ax.set_title(r"(c) Model F $|\Delta G/G|_{\mathrm{BBN}}$: Canonical Broad Window vs. Luminal Curve")
    ax.set_xlabel(r"Einstein--Aether parameter $c_2$")
    ax.set_ylabel(r"Cosmological coupling shift $|\Delta G/G|_{\mathrm{BBN}}$")
    ax.set_xlim(1e-7, 1e-1)
    ax.set_ylim(1e-7, 0.25)
    ax.legend(loc="lower right", fontsize=7.0)

    # (d) PRIMAT Standardized Pull Scorecard (H5, H6)
    ax = axes[1, 1]
    p = s73["PRIMAT_pulls_quad"]
    labels_bar = [
        r"$Y_p$ (Aver+ 21)",
        r"D/H (Cooke+ 18)",
        r"D/H (PDG 2024)",
        r"$^3\mathrm{He/H}$ (Bania+ 02)",
        r"$^7\mathrm{Li/H}$ Raw Spite" + "\n(18A/18B NO-GO)",
        r"$A(\mathrm{Li})$ Korn+ 06" + "\n(NGC 6397, [OPEN])",
    ]
    vals_bar = [p["Yp"], p["DH_Cooke18"], p["DH_PDG24"], p["He3H"], p["Li7H_raw_Spite"], korn["pull_A_Li_sigma"]]
    cols_bar = [TEAL, TEAL, AMBER, TEAL, CRIMSON, PURPLE]
    y_pos = np.arange(len(labels_bar))
    ax.axvspan(-2.0, 2.0, color="#D8F0E8", alpha=0.45, label=r"$\pm 2\sigma$ consistency band")
    ax.axvline(0.0, color="k", lw=0.9)
    bars = ax.barh(y_pos, vals_bar, color=cols_bar, edgecolor="k", height=0.56, alpha=0.88)
    for yp_i, v in zip(y_pos, vals_bar):
        off = 0.22 if v >= 0 else -0.22
        ha = "left" if v >= 0 else "right"
        ax.text(v + off, yp_i, f"{v:+.2f}$\\sigma$", va="center", ha=ha, fontsize=8.3, fontweight="bold")
    ax.set_yticks(y_pos)
    ax.set_yticklabels(labels_bar, fontsize=8.0)
    ax.invert_yaxis()
    ax.set_xlim(-4.2, 12.6)
    ax.set_title(r"(d) Authoritative PRIMAT Scorecard (Unified Quadrature Pulls)")
    ax.set_xlabel(r"Standardized pull $(\mathrm{PRIMAT} - \mathrm{Obs})/\sigma_{\mathrm{quad}}$ [$\sigma$]")
    ax.legend(loc="lower right", fontsize=7.8)

    plt.tight_layout(rect=[0, 0, 1, 0.955])
    fig.savefig(FIG_DIR / "fig_ch7_bbn_lithium.png")
    plt.close(fig)


def make_fig74_unimodular_desi(d: dict) -> None:
    s74 = d["sec74_unimodular_desi"]
    fig, axes = plt.subplots(2, 2, figsize=(12.2, 8.8), dpi=220)
    fig.suptitle(r"Chapter 7: Unimodular $\mathrm{SDiff}(\mathcal{M})$ Decoupling, Mode-2 Failure, and Fair DESI DR2 Audit",
                 fontsize=12.5, fontweight="bold", color=NAVY, y=0.98)

    # (a) Mode-2 w(z) vs LCDM & DESI CPL
    ax = axes[0, 0]
    z = np.linspace(0.0, 2.5, 200)
    e2_approx = 0.31 * ((1.0 + z) ** 3) + 0.69
    w2 = -1.0 + 0.14 * (e2_approx / (1.96 ** 2)) / (1.0 + e2_approx / (1.96 ** 2))
    w_cpl = -0.8518 - 0.5508 * z / (1.0 + z)
    ax.axhspan(-1.35, -1.0, color=CRIMSON, alpha=0.10, label=r"Phantom NEC violation ($1 + w < 0$)")
    ax.axhline(-1.0, color=SLATE, ls="--", lw=1.4, label=r"Flat $\Lambda$CDM ($w = -1$)")
    ax.plot(z, w_cpl, color=CRIMSON, ls="-.", lw=1.8, label=r"CPL $w_0 w_a$CDM reference")
    ax.plot(z, w2, color=NAVY, lw=2.4, label=r"UPD Mode-2 Debye ($r_a = 1.96, w_{\mathrm{amp}} = 0.14$)")
    ax.scatter([0.0, 1.0, 2.0], [-0.9711, -0.9360, -0.9012], color=NAVY, s=36, zorder=6)
    ax.annotate(r"Mode-2 NEC-positive: $\min(1+w) = 0.0289 > 0$" + "\n(fails joint Planck $\\theta_*$ + DESI DR2, [OPEN])",
                xy=(0.75, -0.945), xytext=(0.65, -0.82), fontsize=8.0,
                bbox=dict(boxstyle="round,pad=0.3", fc="#F4F7FA", ec=NAVY), arrowprops=dict(arrowstyle="->", color=NAVY))
    ax.set_title("(a) Mode-2 Equation of State & NEC Positivity")
    ax.set_xlabel("Redshift $z$")
    ax.set_ylabel("Effective equation of state $w(z)$")
    ax.set_ylim(-1.35, -0.75)
    ax.legend(loc="lower left", fontsize=7.5)

    # (b) External 1-param Buchert-Wiltshire f_v0 scan vs fair 1-param theta*-locked LCDM (H7, H8)
    ax = axes[0, 1]
    sc = s74["external_BW_scan11"]
    fvs = [r["f_v0"] for r in sc]
    c_desi = [r["chi2_DESI_13"] for r in sc]
    c_fs8 = [r["chi2_SDSS_fs8_4pts"] for r in sc]
    ax.plot(fvs, c_desi, color=NAVY, marker="o", lw=2.2, ms=5.0, label=r"External BW $w(z)$: DESI DR2 $13\times 13$ $\chi^2_{13}$")
    ax.axhline(s74["LCDM_fixed_Planck18"]["chi2_DESI_13"], color=CRIMSON, ls=":", lw=1.7,
               label=rf"Fixed Planck $\Lambda$CDM ($k=0$): $\chi^2_{{13}} = {s74['LCDM_fixed_Planck18']['chi2_DESI_13']:.2f}$")
    ax.axhline(s74["LCDM_1param_theta_locked"]["chi2_DESI_13"], color=TEAL, ls="--", lw=1.9,
               label=rf"$\theta_*$-locked 1-p $\Lambda$CDM ($\omega_c$ free, $k=1$): $\chi^2_{{13}} = {s74['LCDM_1param_theta_locked']['chi2_DESI_13']:.2f}$")
    ax.axvline(0.620, color=PURPLE, ls="-.", lw=1.1, alpha=0.75)
    ax.axvline(0.737, color=TEAL, ls="-.", lw=1.1, alpha=0.75)
    ax.axvline(0.785, color=AMBER, ls="-.", lw=1.1, alpha=0.85)
    ax.text(0.624, 67.0, "Pan+ 12\n(0.620: 67.2)", fontsize=7.6, color=PURPLE, fontweight="bold")
    ax.text(0.692, 41.0, "Seifert+ 25\n(0.737: 14.9)", fontsize=7.6, color=TEAL, fontweight="bold")
    ax.annotate("DESI 1-p fit (0.785: 9.97)\nvs 1-p $\\Lambda$CDM (10.31):\n$\\Delta\\mathrm{BIC} = -0.34$ (indistinguishable)",
                xy=(0.785, 9.97), xytext=(0.685, 53.0), fontsize=7.6,
                bbox=dict(boxstyle="round,pad=0.28", fc="#FFF8EB", ec=AMBER), arrowprops=dict(arrowstyle="->", color=AMBER))
    ax.plot(fvs, c_fs8, color=GREEN, marker="s", ls="--", lw=1.6, ms=4.2,
            label=r"Separate SDSS DR16 $f\sigma_8$ (4 pts, no BAO sum)")
    ax.set_title("(b) External BW $w(z)$ Aside vs. Fair 1-Param $\\Lambda$CDM (H7/H8)")
    ax.set_xlabel(r"External void fraction $f_{v0}$ ($H_0$ from Planck $100\theta_*$)")
    ax.set_ylabel(r"$\chi^2$ (DESI $13\times 13$ BAO; SDSS $f\sigma_8$ separate)")
    ax.set_ylim(0, 84)
    ax.legend(loc="upper right", fontsize=7.0)

    # (c) Fair DESI DR2 BIC Comparison Bar Chart (H7)
    ax = axes[1, 0]
    bw = s74["external_BW_models"]
    names = [
        "Fixed Planck\n$\\Lambda$CDM\n($k=0$)",
        "1-p $\\Lambda$CDM\n($\\omega_c$ free,\n$k=1$)",
        "1-p $w$CDM\n($w$ free,\n$k=1$)",
        "UPD Mode-2\n($\\theta_*$-lock,\n$k=0$)",
        "Ext. BW\nPan+12\n(0.620)",
        "Ext. BW\nSeif.+25\n(0.737)",
        "Ext. BW\nfit\n(0.785, $k=1$)",
    ]
    chi2s = [
        s74["LCDM_fixed_Planck18"]["chi2_DESI_13"],
        s74["LCDM_1param_theta_locked"]["chi2_DESI_13"],
        s74["wCDM_1param_theta_locked"]["chi2_DESI_13"],
        s74["Mode2_theta_locked"]["chi2_DESI_13"],
        bw["Pan2012_SDSS_DR7"]["chi2_DESI_13"],
        bw["Seifert2025_SN_only"]["chi2_DESI_13"],
        bw["DESI_1param_fit_NOT_test"]["chi2_DESI_13"],
    ]
    bics = [
        s74["LCDM_fixed_Planck18"]["BIC_DESI"],
        s74["LCDM_1param_theta_locked"]["BIC_DESI"],
        s74["wCDM_1param_theta_locked"]["BIC_DESI"],
        s74["Mode2_theta_locked"]["BIC_DESI"],
        bw["Pan2012_SDSS_DR7"]["BIC_DESI"],
        bw["Seifert2025_SN_only"]["BIC_DESI"],
        bw["DESI_1param_fit_NOT_test"]["BIC_DESI"],
    ]
    cols = [SLATE, TEAL, NAVY, CRIMSON, PURPLE, GREEN, AMBER]
    x = np.arange(len(names))
    ax.bar(x, chi2s, width=0.56, color=cols, edgecolor="k", alpha=0.88)
    ax.axhline(13.0, color="k", ls=":", lw=1.1, label=r"$\chi^2/\mathrm{dof} = 1$ ($N = 13$)")
    for xi, c2, bc in zip(x, chi2s, bics):
        y_txt = max(c2 + 1.8, 14.2) if c2 < 12.5 else c2 + 1.5
        ax.text(xi, y_txt, f"{c2:.1f}\n(BIC {bc:.1f})", ha="center", va="bottom", fontsize=6.9, fontweight="bold")
    ax.set_xticks(x)
    ax.set_xticklabels(names, fontsize=7.0)
    ax.set_ylim(0, 78)
    ax.set_title(r"(c) DESI DR2 $13\times 13$ Fair Comparison ($\chi^2_{13}$ & BIC, Planck $\theta_*$ Lock)")
    ax.set_ylabel(r"DESI DR2 Full $13\times 13$ $\chi^2_{13}$")
    ax.legend(loc="upper right", fontsize=7.6)

    # (d) Causal Debye-Maxwell p=2 kernel & CMB decoupling
    ax = axes[1, 1]
    x_h = np.geomspace(1e-2, 3e4, 250)
    ax.loglog(x_h, 1.0 / (1.0 + x_h ** 2), color=NAVY, lw=2.4, label=r"Causal Debye $p = 2$: $[1 + (H/H_{a_0})^2]^{-1}$")
    ax.loglog(x_h, 1.0 / (1.0 + x_h), color=AMBER, ls="--", lw=1.8, label=r"Non-analytic $p = 1$: $[1 + H/H_{a_0}]^{-1}$")
    e_cmb = math.sqrt(9.15e-5 * (1101.0 ** 4) + 0.310 * (1101.0 ** 3))
    x_cmb = e_cmb / 1.96
    y_cmb = 1.0 / (1.0 + x_cmb ** 2)
    ax.axvline(x_cmb, color=TEAL, ls=":", lw=1.4)
    ax.scatter([x_cmb], [y_cmb], color=TEAL, edgecolor="k", s=55, zorder=6)
    ax.annotate(r"CMB ($z = 1100$):" + "\n" + rf"$\chi/\zeta_0 = {y_cmb:.2e}$",
                xy=(x_cmb, y_cmb), xytext=(45.0, 2e-8), fontsize=8.2,
                bbox=dict(boxstyle="round,pad=0.3", fc="#F2FAF6", ec=TEAL), arrowprops=dict(arrowstyle="->", color=TEAL))
    ax.text(0.02, 1.5e-9, "Unimodular decoupling: $\\Omega_\\Lambda^{\\mathrm{bare}} \\equiv 0$\n($124.99$ orders removed; $\\Lambda_{\\mathrm{int}}=0$ [OPEN])\nKramers--Kronig max err: $3.3\\times 10^{-16}$",
            fontsize=7.8, bbox=dict(boxstyle="round,pad=0.32", fc="#F4F7FA", ec=NAVY))
    ax.set_title("(d) Causal Debye--Maxwell $p = 2$ Kernel & Unimodular Audit")
    ax.set_xlabel(r"Dimensionless expansion rate $H / H_{a_0}$")
    ax.set_ylabel(r"Normalized susceptibility $\mathrm{Re}\,\chi(H)/\zeta_0$")
    ax.set_xlim(1e-2, 3e4)
    ax.set_ylim(1e-10, 2.0)
    ax.legend(loc="upper right", fontsize=7.6)

    plt.tight_layout(rect=[0, 0, 1, 0.955])
    fig.savefig(FIG_DIR / "fig_ch7_unimodular_desi.png")
    plt.close(fig)


def main() -> None:
    d = json.loads(DATA_JSON.read_text(encoding="utf-8"))
    assert d["all_checks_passed"], "Run simulations/ch07_early_universe_desi.py first!"
    make_fig71_inflation(d)
    make_fig72_pbh_nanograv(d)
    make_fig73_bbn_lithium(d)
    make_fig74_unimodular_desi(d)
    for fn in ("fig_ch7_inflation.png", "fig_ch7_pbh_nanograv.png",
               "fig_ch7_bbn_lithium.png", "fig_ch7_unimodular_desi.png"):
        p = FIG_DIR / fn
        print(f"Generated {p.name}: {p.stat().st_size:,} bytes")


if __name__ == "__main__":
    main()
