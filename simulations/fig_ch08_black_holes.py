#!/usr/bin/env python3
"""
Generate both Chapter 8 diagnostic figures (Regular Black Holes & QNM Echoes):
  1. figures/fig_ch8_regular_bh.png
  2. figures/fig_ch8_qnm_echoes.png
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import cumulative_trapezoid, solve_ivp
from scipy.optimize import brentq

PKG_ROOT = Path(__file__).resolve().parent.parent
_OUT_JSON = PKG_ROOT / "outputs" / "ch08_regular_black_holes.json"
DATA_JSON = _OUT_JSON if _OUT_JSON.exists() else (PKG_ROOT / "data" / "reference_outputs" / "ch08_regular_black_holes.json")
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
    "font.size": 9.3,
    "axes.titlesize": 10.2,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.2,
    "legend.fontsize": 7.6,
    "xtick.labelsize": 8.3,
    "ytick.labelsize": 8.3,
    "axes.grid": True,
    "grid.linestyle": ":",
    "grid.alpha": 0.40,
    "axes.spines.top": False,
    "axes.spines.right": False,
})


def _closure_iiise_arrays(t_out: float = 2.5, w_out: float = 1.0, s_in: float = 0.25):
    ts = np.linspace(-14.0, 20.0, 60001)
    idx0 = int(np.argmin(np.abs(ts)))
    ts = ts - ts[idx0]
    Rs = np.exp(ts)

    def eval_t_in(t_in: float):
        B = 2.0 * math.tanh(t_out / w_out) / math.exp(-(t_in ** 2) / (2.0 * s_in ** 2))
        ps = -2.0 * np.tanh((ts - t_out) / w_out) - B * np.exp(-((ts + t_in) ** 2) / (2.0 * s_in ** 2))
        u = cumulative_trapezoid(ps, ts, initial=0.0)
        u = u - u[idx0]
        hs = np.exp(u)
        gs = hs[0] * Rs[0] / 3.0 + cumulative_trapezoid(hs * Rs, ts, initial=0.0)
        return ps, hs, gs

    t_in_star = float(brentq(lambda x: float(eval_t_in(x)[2][idx0]) - 1.0, 0.02, 0.40, xtol=1e-12))
    ps, hs, gs = eval_t_in(t_in_star)
    fs = 1.0 - gs / Rs
    ss = 2.0 - ps
    fps = gs / (Rs ** 2) - hs / Rs
    fpps = -2.0 * gs / (Rs ** 3) + (2.0 - ps) * hs / (Rs ** 2)
    Ks = fpps ** 2 + 4.0 * ((fps / Rs) ** 2) + 4.0 * (((1.0 - fs) / (Rs ** 2)) ** 2)
    r0 = math.sqrt(3.0 * (Rs[10] ** 2) / hs[10])
    K0 = 24.0 / (r0 ** 4)
    eps_vac = 1.0 - (r0 ** 2 / 3.0) * hs / (Rs ** 2)
    cross = np.where((fs[idx0:-1] < 0.0) & (fs[idx0 + 1:] >= 0.0))[0]
    i_p = idx0 + int(cross[0])
    w = -fs[i_p] / (fs[i_p + 1] - fs[i_p])
    Rp = float(Rs[i_p] + w * (Rs[i_p + 1] - Rs[i_p]))
    M_over_r0 = 0.5 * float(gs[-1]) / r0
    return Rs, fs, ss, eps_vac, Ks / K0, Rp, M_over_r0


def _solve_hayward_xp(mu: float) -> tuple[float, float]:
    mu_crit = 1.5 * math.sqrt(3.0)
    if mu <= mu_crit + 1e-12:
        return math.sqrt(3.0), 0.0
    x_min = (2.0 / 3.0) * mu
    xp = float(brentq(lambda x: x ** 3 - mu * x * x + mu, x_min, mu, xtol=1e-14))
    df_p = mu * xp * (xp ** 3 - 2.0 * mu) / ((xp ** 3 + mu) ** 2)
    return xp, 0.5 * abs(df_p)


def make_fig81_regular_bh(d: dict) -> None:
    Rs, fs, ss, eps_vac, K_norm, Rp, M_over_r0 = _closure_iiise_arrays(t_out=2.5)
    mask = (Rs >= 0.05) & (Rs <= Rp * 4.0)

    fig, axes = plt.subplots(2, 2, figsize=(12.6, 8.8), dpi=240)
    fig.suptitle(
        r"Chapter 8: Closure III-SE Triple-Root Core ($\kappa_-\equiv 0$), WEC/NEC/DEC Audit, Mass Inflation & Page Curve",
        fontsize=11.6, fontweight="bold", color=NAVY, y=0.985,
    )

    # (a) Closure III-SE Triple-Root Core & Vacuum Floor
    ax = axes[0, 0]
    ax.semilogx(Rs[mask], eps_vac[mask], lw=2.2, color=GREEN, label=r"Free vacuum $\varepsilon_{\mathrm{vac}}/\varepsilon_0 \in [0, 1]$")
    ax.semilogx(Rs[mask], np.clip(fs[mask], -2.6, 1.2), lw=2.3, color=NAVY, label=r"Metric $f(R)$ (triple root at $R_-=1$)")
    ax.axhline(0.0, color="#111827", lw=0.85)
    ax.axvline(1.0, color=CRIMSON, ls=":", lw=1.5, label=r"$R_-=1$ ($f=f'=f''=0,\,\kappa_-\equiv 0$)")
    ax.axvline(Rp, color=PURPLE, ls="--", lw=1.4, label=rf"Outer horizon $R_+ = {Rp:.1f}\,R_-$")
    ax.set_xlim(0.05, Rp * 4.0)
    ax.set_ylim(-2.55, 1.32)
    ax.set_xlabel(rf"Radius $R / R_-$ (log scale, $M/r_0 = {M_over_r0:.1f}$)")
    ax.set_ylabel(r"$f(R)$ and $\varepsilon_{\mathrm{vac}}/\varepsilon_0$")
    ax.set_title(r"(a) Constructive $C^\infty$ Closure III-SE Geometry [MODEL]")
    ax.legend(loc="lower left", framealpha=0.94)

    # (b) WEC+NEC+DEC Proof & Bounded Curvature
    ax = axes[0, 1]
    ax.axhspan(0.0, 4.0, color=GREEN, alpha=0.07)
    ax.semilogx(Rs[mask], ss[mask], lw=2.3, color=NAVY, label=r"Closure III-SE slope $s(R)\in[0,4]$ (DEC PASS)")
    ax.semilogx(Rs[mask], K_norm[mask], lw=2.0, ls="--", color=AMBER, label=r"Normalized $K(R)/K(0)\leq 1.00001$")
    u_ref = Rs[mask] / 12.0
    ax.semilogx(Rs[mask], 6.0 * (u_ref ** 3) / (1.0 + u_ref ** 3), lw=1.8, ls=":", color=CRIMSON,
                label=r"Hayward $s(R)\to 6 > 4$ (DEC violation)")
    ax.axhline(4.0, color=CRIMSON, ls="-.", lw=1.1, alpha=0.8)
    ax.text(0.065, 4.22, "DEC causal ceiling: $s = 4$", fontsize=8.0, color=CRIMSON, fontweight="bold")
    ax.set_xlim(0.05, Rp * 4.0)
    ax.set_ylim(-0.3, 6.45)
    ax.set_xlabel(r"Radius $R / R_-$ (log scale)")
    ax.set_ylabel(r"Slope $s(R) = -R\rho'/\rho$ and $K(R)/K(0)$")
    ax.set_title(r"(b) Exact WEC + NEC + DEC Bounds & Curvature Ceiling")
    ax.legend(loc="lower right", framealpha=0.95)

    # (c) Metric-Level Mass-Inflation Suppression
    ax = axes[1, 0]
    v = np.linspace(0.0, 25.0, 1200)
    rho0, km = 1.0e-6, 0.9415
    r_unb = rho0 * np.exp(2.0 * km * v)
    r_sat = 1.0 / (1.0 + ((1.0 - rho0) / rho0) * np.exp(-2.0 * km * v))
    r_cse = rho0 * (1.0 + 0.1 * (1.0 - (1.0 + v) ** (-11)))
    ax.semilogy(v, np.minimum(r_unb, 1e16), lw=2.1, ls="--", color=CRIMSON,
                label=r"Linear Poisson--Israel ($\kappa_->0$: $2.78\times 10^{14}$ at $v=25$)")
    ax.semilogy(v, r_sat, lw=2.2, color=AMBER, label=r"Vacuum-ceiling logistic bound ($\rho/\varepsilon_0 \leq 1.00$)")
    ax.semilogy(v, r_cse, lw=2.4, color=GREEN, label=r"Closure III-SE ($\kappa_-\equiv 0$: exp. factor $= 1.00$)")
    ax.axhline(1.0, color="#111827", ls=":", lw=1.0)
    ax.set_xlim(0.0, 25.0)
    ax.set_ylim(2e-7, 2e16)
    ax.set_xlabel(r"Advanced Eddington time $v\,c / r_0$")
    ax.set_ylabel(r"Perturbation energy density $\rho_{\mathrm{pert}} / \varepsilon_0$")
    ax.set_title(r"(c) Metric-Level Exponential Mass-Inflation Suppression [MODEL]")
    ax.legend(loc="upper left", framealpha=0.94)
    ax.text(
        12.4, 4e-5,
        "Closure III-SE ($M/r_0 = 3715.3$):\n"
        "$\\kappa_- = 2.66\\times 10^{-15}$, $T_H/T_{\\mathrm{Schw}} = 0.99997$\n"
        "Illustrative Price bound: $1.10\\times 10^{-6}$\n"
        "(full nonlinear PDE stability [OPEN])",
        fontsize=7.5,
        bbox=dict(boxstyle="round,pad=0.32", facecolor="#F2FAF6", edgecolor=TEAL, lw=0.85),
    )

    # (d) Page Curve Benchmarks & Micro-BH Evaporation Stall
    ax = axes[1, 1]
    beta_grey = 1.4847
    tau = np.linspace(0.0, 1.0, 201)
    s_bh = (1.0 - tau) ** (2.0 / 3.0)
    s_ideal = np.minimum(1.0 - s_bh, s_bh)
    s_grey = np.minimum(beta_grey * (1.0 - s_bh), s_bh)

    mu_0, mu_crit = 20.0, 1.5 * math.sqrt(3.0)
    t_schw = mu_0 ** 3
    def dmu(_t, y):
        m = float(y[0])
        if m <= mu_crit + 1e-9:
            return [0.0]
        xp, kp = _solve_hayward_xp(m)
        tr = (2.0 * kp) * m
        return [-(1.0 / 3.0) * ((xp / m) ** 2) * (tr ** 4) / (m * m)]
    sol = solve_ivp(dmu, (0.0, 1.25 * t_schw), [mu_0], t_eval=np.linspace(0.0, 1.25 * t_schw, 250), method="RK45", rtol=1e-9, atol=1e-11)
    xp0, _ = _solve_hayward_xp(mu_0)
    s_hay = np.array([(_solve_hayward_xp(float(m))[0] ** 2) / (xp0 ** 2) for m in sol.y[0]])
    s_hay_pg = np.minimum(beta_grey * (1.0 - s_hay), s_hay)

    ax.plot(tau, 1.0 - s_bh, color=SLATE, lw=1.5, ls=":", label=r"Hawking thermal ($\beta=1$, non-unitary)")
    ax.plot(tau, s_ideal, color=NAVY, lw=1.9, ls="--", label=r"Ideal Page ($\beta=1$, $\tau_P=0.646$)")
    ax.plot(tau, s_grey, color=GREEN, lw=2.2, label=r"Page 2013 greybody ($\beta=1.485$, $\tau_P=0.538$)")
    ax.plot(sol.t / t_schw, s_hay_pg, color=AMBER, lw=1.9, ls="-.", label=r"Hayward RK45 ($M_0=20\,M_P$, stalls)")
    ax.set_xlim(0.0, 1.25)
    ax.set_ylim(0.0, 1.38)
    ax.set_xlabel(r"Normalized evaporation time $t / t_{\mathrm{evap}}$")
    ax.set_ylabel(r"Radiation entropy $S_{\mathrm{rad}}(t) / S_0$")
    ax.set_title(r"(d) Page Curve Benchmarks & Vacuum-Floor $T_{\max}$")
    ax.legend(loc="upper left", framealpha=0.95)
    hv = d["hayward_and_vacuum_floor"]
    ax.text(
        0.52, 0.72,
        "Constitutive floor ($r_0 = 2\\ell_P$):\n"
        f"$\\varepsilon_0 = \\frac{{3}}{{32\\pi}}\\varepsilon_P = {hv['eps0_over_epsP']:.5f}\\,\\varepsilon_P$\n"
        "Closure III-S peak:\n"
        "$k_B T_{\\max} = 4.872\\times 10^{16}$ GeV\n"
        "(microscopic islands [OPEN])",
        transform=ax.transAxes, fontsize=7.4,
        bbox=dict(boxstyle="round,pad=0.30", facecolor="#F4F7FA", edgecolor=NAVY, lw=0.85),
    )

    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.955])
    fig.savefig(FIG_DIR / "fig_ch8_regular_bh.png")
    plt.close(fig)


def make_fig82_qnm_echoes(d: dict) -> None:
    q = d["qnm_and_echoes"]
    sw0, sw1 = q["sweep_n0"], q["sweep_n1"]
    exp_ng = q["exp_nogo"]
    dt_l0 = q["echo"]["gw15_l0"]["dt_prop_kerr_det_s"]
    f_qnm = q["gw15"]["f_det_Hz"]
    tau_qnm = q["gw15"]["tau_det_s"]

    # Reconstruct echo waveform for clean panel (c) & (d)
    fs = 4096.0
    N = int(2 ** math.ceil(math.log2(7.5 * dt_l0 * fs)))
    t = np.arange(N) / fs
    def pulse(t_arr, t0, tau, amp, phase):
        dt = t_arr - t0
        dtp = np.maximum(dt, 0.0)
        env = np.where(dt > 0.0, np.exp(-dtp / tau) * (1.0 - np.exp(-dtp / (0.15 * tau))), 0.0)
        return amp * env * np.cos(2.0 * math.pi * f_qnm * dtp + phase)
    h_gr = pulse(t, 0.020, tau_qnm, 1.0, 0.0)
    pk = float(np.max(np.abs(h_gr)))
    h_gr /= pk
    h_eco = h_gr.copy()
    for k in range(1, 7):
        h_eco += pulse(t, 0.020 + k * dt_l0, tau_qnm * (1.0 + 0.15 * k), 0.25 ** k, k * math.pi) / pk
    N_fft = 8 * N
    freqs = np.fft.rfftfreq(N_fft, d=1.0 / fs)
    H_gr = np.abs(np.fft.rfft(h_gr, n=N_fft)) / fs
    H_eco = np.abs(np.fft.rfft(h_eco, n=N_fft)) / fs

    fig, axes = plt.subplots(2, 2, figsize=(12.6, 8.8), dpi=240)
    fig.suptitle(
        "Chapter 8: Quasinormal Modes, Exponential-Throat NEC [NO-GO], Closure III-SE Stability & Echo Comb",
        fontsize=11.5, fontweight="bold", color=NAVY, y=0.985,
    )

    # (a) Prompt QNM Shifts
    ax = axes[0, 0]
    xis = [r["xi"] for r in sw0]
    ax.plot(xis, [r["dRe_pct"] for r in sw0], "o-", color=NAVY, lw=2.0, ms=4.5, label=r"Hayward $n=0$: $\delta\omega_R/\omega_R$ [%]")
    ax.plot(xis, [r["dIm_pct"] for r in sw0], "s--", color=TEAL, lw=2.0, ms=4.5, label=r"Hayward $n=0$: $\delta|\omega_I|/|\omega_I|$ [%]")
    ax.plot(xis, [r["dRe_pct"] for r in sw1], "^-", color=PURPLE, lw=1.8, ms=4.5, label=r"Hayward $n=1$: $\delta\omega_R/\omega_R$ [%]")
    ax.plot(xis, [r["dIm_pct"] for r in sw1], "d--", color=AMBER, lw=1.8, ms=4.5, label=r"Hayward $n=1$: $\delta|\omega_I|/|\omega_I|$ [%]")
    ax.axhline(exp_ng["scalar_Re_shift_pct"], color=CRIMSON, ls=":", lw=1.6,
               label=rf"Exp.-throat [NO-GO] Re ({exp_ng['scalar_Re_shift_pct']:+.2f}%)")
    ax.axhline(0.0, color="#111827", lw=0.8)
    ax.set_xlim(0.0, 0.36)
    ax.set_ylim(-15.2, 6.2)
    ax.set_xlabel(r"Core-to-horizon ratio $\xi = \ell_c / r_g$")
    ax.set_ylabel("Fractional shift vs. GR [%]")
    ax.set_title(r"(a) Frozen-Background QNM Shifts ($n=0,1$) [MODEL]")
    ax.legend(loc="lower left", framealpha=0.94)

    # (b) Exponential-Throat NEC [NO-GO] vs Closure III-SE Stability
    ax = axes[0, 1]
    x_exp = np.linspace(0.55, 3.5, 300)
    nec_exp = -2.0 * np.exp(-2.0 / x_exp) / (x_exp ** 4)
    ax.fill_between(x_exp, nec_exp, 0.0, color=CRIMSON, alpha=0.14)
    ax.plot(x_exp, nec_exp, color=CRIMSON, lw=2.3, label=r"Exp.-throat NEC: $G_{00}+G_{11}=-2r_M^2 e^{-2r_M/r}/r^4 < 0$")
    ax.axvline(1.0, color=CRIMSON, ls=":", lw=1.4, label=r"Wormhole throat $r=r_M$ ($G_{00}+G_{11}=-0.271$)")
    ax.axhline(0.0, color=GREEN, lw=2.0, ls="--", label=r"NEC/WEC boundary ($G_{00}+G_{11} \geq 0$)")
    ax.scatter([1.0], [exp_ng["nec_throat"]], color=CRIMSON, s=50, zorder=6)
    ax.set_xlim(0.55, 3.5)
    ax.set_ylim(-0.36, 0.17)
    ax.set_xlabel(r"Isotropic radius $r / r_M$ ($r_M = GM/c^2$)")
    ax.set_ylabel(r"Orthonormal NEC sum $(G_{00} + G_{11})\,r_M^2$")
    ax.set_title("(b) Exponential-Throat NEC [NO-GO] vs. Closure III-SE")
    ax.legend(loc="lower right", framealpha=0.94)
    ax.text(
        1.42, 0.032,
        "Closure III-SE ($M/r_0 = 3715.3$):\n"
        "WEC+NEC+DEC PASS ($s\\in[0,4]$), $\\kappa_- < 10^{-14}$\n"
        "Cavity exp. factor over 100 echoes $= 1.00$\n"
        "EHT Sgr A* shadow $\\delta b/b = -1.19\\times 10^{-30}$",
        fontsize=7.4,
        bbox=dict(boxstyle="round,pad=0.30", facecolor="#F2FAF6", edgecolor=TEAL, lw=0.85),
    )

    # (c) GW150914 Exploratory Echo Train
    ax = axes[1, 0]
    t_end = 0.020 + 4.3 * dt_l0
    mask_t = t <= t_end
    t_ms = t[mask_t] * 1e3
    dt_l0_ms = dt_l0 * 1e3
    ax.plot(t_ms, h_eco[mask_t], color=TEAL, lw=1.1, label=r"Exploratory ECO train ($\mathcal{R}=0.25$ [MODEL], $\ell_0=\sqrt{s_{\min}}$)")
    ax.plot(t_ms, h_gr[mask_t], color=NAVY, lw=1.2, alpha=0.88, label=rf"GR prompt ringdown ($f_{{\mathrm{{det}}}}={f_qnm:.1f}$ Hz)")
    ax.axvline(20.0 + exp_ng["dt_gw15_ms"], color=CRIMSON, ls=":", lw=1.4,
               label=rf"Exp.-throat echo ({exp_ng['dt_gw15_ms']:.2f} ms, overlaps ringdown)")
    ax.set_xlim(0.0, t_end * 1e3)
    ax.set_ylim(-1.12, 1.35)
    ax.set_xlabel(r"Detector time $t$ [ms]")
    ax.set_ylabel(r"Normalized strain $h(t) / h_{\max}$")
    ax.set_title(rf"(c) GW150914 Exploratory Echo Train ($\Delta t_{{\mathrm{{det}}}} = {dt_l0_ms:.1f}$ ms)")
    ax.legend(loc="upper right", framealpha=0.94, fontsize=7.2)
    ax.annotate("Echo 1", xy=(20.0 + dt_l0_ms, 0.28), xytext=(20.0 + dt_l0_ms + 55, 0.56),
                arrowprops=dict(arrowstyle="->", color=TEAL, lw=0.9), fontsize=8.0, color=TEAL, fontweight="bold")
    ax.annotate("Echo 2", xy=(20.0 + 2 * dt_l0_ms, 0.08), xytext=(20.0 + 2 * dt_l0_ms + 45, 0.36),
                arrowprops=dict(arrowstyle="->", color=TEAL, lw=0.9), fontsize=8.0, color=TEAL, fontweight="bold")

    # (d) FFT Spectral Comb & Perturbative UV Reflection Suppression
    ax = axes[1, 1]
    f_mask = (freqs >= 200.0) & (freqs <= 300.0)
    f_b = freqs[f_mask]
    ax.plot(f_b, H_gr[f_mask] * 1e3, color=NAVY, lw=1.9, ls="--", label="GR Lorentzian envelope")
    ax.plot(f_b, H_eco[f_mask] * 1e3, color=TEAL, lw=1.4, label=r"Exploratory cavity comb ($\Delta f = 1/\Delta t$)")
    ax.set_xlim(200.0, 300.0)
    ax.set_ylim(0.0, float(np.max(H_eco[f_mask]) * 1e3) * 1.44)
    ax.set_xlabel(r"Detector frequency $f$ [Hz]")
    ax.set_ylabel(r"Fourier amplitude $|\tilde{h}(f)|$ [$\times 10^{-3}$ s]")
    ax.set_title(r"(d) FFT Spectral Comb & Perturbative UV Suppression")
    ax.legend(loc="upper right", framealpha=0.94)
    ax.text(
        0.03, 0.61,
        f"Expected $\\Delta f$: {q['fft']['df_exp_Hz']:.3f} Hz\n"
        f"FFT comb $\\Delta f$: {q['fft']['df_meas_Hz']:.3f} Hz (err {q['fft']['rel_err_pct']:.2f}%)\n"
        "LVK prompt shift: $5.21\\times 10^{-83}$\n"
        "Perturbative UV refl.: $3.15\\times 10^{-164}$\n"
        "(non-perturbative $\\mathcal{R}$ [OPEN])",
        transform=ax.transAxes, fontsize=7.4,
        bbox=dict(boxstyle="round,pad=0.30", facecolor="#F4F7FA", edgecolor=NAVY, lw=0.85),
    )

    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.955])
    fig.savefig(FIG_DIR / "fig_ch8_qnm_echoes.png")
    plt.close(fig)


def main() -> None:
    d = json.loads(DATA_JSON.read_text(encoding="utf-8"))
    assert d["all_checks_passed"], "Run simulations/ch08_regular_black_holes.py first!"
    make_fig81_regular_bh(d)
    make_fig82_qnm_echoes(d)
    for fn in ("fig_ch8_regular_bh.png", "fig_ch8_qnm_echoes.png"):
        p = FIG_DIR / fn
        print(f"Generated {p.name}: {p.stat().st_size:,} bytes")


if __name__ == "__main__":
    main()
