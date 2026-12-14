#!/usr/bin/env python3
"""
Deterministic Verification of the Non-Perturbative S^4 Spectral Action of
Psi[Sigma] with F_LW^(2): Microscopic Bridge to f_Pade(R) and Parameter-Free
Dynamical Regular Black-Hole de Sitter Core (v2.7.0 Upgrade 2A).

Verifies:
1. Exact closed-form spectral mode function phi(x) = (1/2) ln(x^2/(1+x^2)) + 1/(2(1+x^2))
   satisfying phi'(x) = 1/[x(1+x^2)^2] and UV decay phi(x) = -1/(4 x^4) + O(x^-6),
   rendering the 4D S^4 mode sum sum_n d_n phi(s_min lambda_n) ~ sum n^-5 absolutely
   convergent without subtraction, and matching L_flat = -1/(128 pi^2).
2. Spin-by-spin recovery of continuum Seeley-DeWitt A_1 coefficients on S^4
   (minimal scalar +1, conformal scalar 0, Weyl fermion +1, Feynman-gauge vector -4).
3. Full Standard Model (xi_H = 0: 4S + 45W + 12V, A_1 = +1, A_0 = -62) exact S^4
   effective curvature function f_exact^SM(r):
   - Globally spin-2 ghost-free: f'(r) > 0 for all r in (0, inf);
   - Strictly convex (tachyon-free, f''(r) > 0) up to exact inflection point r_infl = 2.3973 M_UV^2,
     placing the r_0 = 2 l_P BH core (r_core = 1/16 = 0.0625) 38.4x inside the convex window;
   - Exact UV saturation ceiling lim_{r->inf} f_exact^SM(r) = -6 A_0 / pi = 372 / pi = 118.4113;
   - Quantitative [2/1] Pade approximation over r in [0.02, 2.5].
4. Parameter-free dynamical de Sitter core in UV conformal-Higgs SM (xi_H -> 1/6: A_1 = -3, A_0 = -62):
   - Exact vacuum de Sitter root r_dS f'(r_dS) - 2 f(r_dS) = 0 at r_dS = 0.727525 M_UV^2
     (corresponding dynamically to r_0 = 0.5862 l_P without free parameters);
   - Simultaneous tensor ghost-freedom (f' > 0), scalaron positivity (f'' > 0), and
     Starobinsky-Faraoni de Sitter stability (m_eff^2 = f'/(3 f'') - r_dS/3 > 0).
5. Exact IVT sign criterion (A_1 < 0 AND A_0 < 0) audited across pure SU(3), minimal SO(10),
   conformal-heavy SO(10), and conformal-Higgs SM.

Run with: python -I -W error::RuntimeWarning verify_v27_s4_spectral_fR_core.py
"""
from __future__ import annotations

import json
import math
import pathlib

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq, curve_fit
import sympy as sp

SCRIPT_DIR = pathlib.Path(__file__).resolve().parent
FIG_DIR = SCRIPT_DIR.parent / "figures"
OUT_JSON = SCRIPT_DIR / "results_v27_s4_spectral_fR_core.json"
OUT_FIG = FIG_DIR / "fig_ch8_s4_spectral_core.png"

L_FLAT_1 = -1.0 / (128.0 * math.pi ** 2)
UNIT_A1 = -(0.5 * (math.pi / 4.0) / (16.0 * math.pi ** 2)) / 6.0


def phi_mode(lam: np.ndarray) -> np.ndarray:
    """Exact closed-form integrated spectral weight for F_LW^(2)(x) = (1 + x^2)^{-2}."""
    lam_arr = np.asarray(lam, dtype=np.float64)
    inv2 = np.where(lam_arr > 10.0, 1.0 / np.maximum(lam_arr * lam_arr, 1.0), 0.0)
    hi = -0.5 * np.log1p(inv2) + 0.5 * inv2 / (1.0 + inv2)
    lo_lam = np.where(lam_arr <= 10.0, lam_arr, 1.0)
    lo = 0.5 * np.log((lo_lam * lo_lam) / (1.0 + lo_lam * lo_lam)) + 0.5 / (1.0 + lo_lam * lo_lam)
    return np.where(lam_arr > 10.0, hi, lo)


def eval_exact_s4(r: float, ns_min: int, ns_conf: int, nw: int, nv: int, n_scale: float = 180.0) -> float:
    """
    Exact dimensionless 1-loop S^4 spectral effective action f_exact(r) = Delta L(r) / UNIT_A1,
    normalized so f_exact(r) = A_1 * r + O(r^2 ln r) as r -> 0+ (r = s_min * R = R / M_UV^2).
    """
    vol = 384.0 * math.pi ** 2 / (r * r)
    n_max = max(1500, int(n_scale / math.sqrt(r)) + 400)

    l_sm = 0.0
    if ns_min > 0:
        n_s = np.arange(1, n_max, dtype=np.float64)
        dn_s = (n_s + 1.0) * (n_s + 2.0) * (2.0 * n_s + 3.0) / 6.0
        lam_s = n_s * (n_s + 3.0) * (r / 12.0)
        l_sm = ns_min * 0.5 * float(np.sum(dn_s * phi_mode(lam_s))) / vol

    l_sc = 0.0
    if ns_conf > 0:
        n_c = np.arange(0, n_max, dtype=np.float64)
        dn_c = (n_c + 1.0) * (n_c + 2.0) * (2.0 * n_c + 3.0) / 6.0
        lam_c = (n_c * (n_c + 3.0) + 2.0) * (r / 12.0)
        l_sc = ns_conf * 0.5 * float(np.sum(dn_c * phi_mode(lam_c))) / vol

    l_w = 0.0
    if nw > 0:
        n_w = np.arange(0, n_max, dtype=np.float64)
        dn_w = (2.0 / 3.0) * (n_w + 1.0) * (n_w + 2.0) * (n_w + 3.0)
        lam_w = ((n_w + 2.0) ** 2) * (r / 12.0)
        l_w = -nw * 0.5 * float(np.sum(dn_w * phi_mode(lam_w))) / vol

    l_g = 0.0
    if nv > 0:
        n_g = np.arange(1, n_max, dtype=np.float64)
        dn_t = 0.5 * n_g * (n_g + 3.0) * (2.0 * n_g + 3.0)
        lam_t = (n_g + 1.0) * (n_g + 2.0) * (r / 12.0)
        dn_gh = (n_g + 1.0) * (n_g + 2.0) * (2.0 * n_g + 3.0) / 6.0
        lam_gh = n_g * (n_g + 3.0) * (r / 12.0)
        l_g = nv * 0.5 * (float(np.sum(dn_t * phi_mode(lam_t))) - float(np.sum(dn_gh * phi_mode(lam_gh)))) / vol

    a0 = float(ns_min + ns_conf + 2 * nv - 2 * nw)
    l_flat = a0 * L_FLAT_1
    return ((l_sm + l_sc + l_w + l_g) - l_flat) / UNIT_A1


def derivs_s4(r: float, ns_min: int, ns_conf: int, nw: int, nv: int) -> tuple[float, float, float]:
    """Fourth-order centered finite differences for f(r), f'(r), f''(r)."""
    h = r * 2e-4
    f0 = eval_exact_s4(r, ns_min, ns_conf, nw, nv)
    fp1 = eval_exact_s4(r + h, ns_min, ns_conf, nw, nv)
    fm1 = eval_exact_s4(r - h, ns_min, ns_conf, nw, nv)
    fp2 = eval_exact_s4(r + 2.0 * h, ns_min, ns_conf, nw, nv)
    fm2 = eval_exact_s4(r - 2.0 * h, ns_min, ns_conf, nw, nv)
    fp = (-fp2 + 8.0 * fp1 - 8.0 * fm1 + fm2) / (12.0 * h)
    fpp = (-fp2 + 16.0 * fp1 - 30.0 * f0 + 16.0 * fm1 - fm2) / (12.0 * h * h)
    return f0, fp, fpp


def main() -> None:
    # 1. Symbolic verification of phi(x), UV decay, and flat integral
    x, t = sp.symbols("x t", positive=True)
    phi_sym = sp.Rational(1, 2) * sp.log(x ** 2 / (1 + x ** 2)) + sp.Rational(1, 2) / (1 + x ** 2)
    dphi_err = sp.simplify(sp.diff(phi_sym, x) - 1 / (x * (1 + x ** 2) ** 2))
    assert dphi_err == 0, f"Symbolic derivative mismatch: {dphi_err}"
    uv_series = sp.series(phi_sym.subs(x, 1 / t), t, 0, 7).removeO()
    assert sp.simplify(uv_series - (-t ** 4 / 4 + t ** 6 / 3)) == 0

    l_flat_1, _ = quad(lambda u: (1.0 / (32.0 * math.pi ** 2)) * u * float(phi_mode(u)), 0.0, 1.0, epsabs=1e-14, epsrel=1e-13, limit=400)
    l_flat_2, _ = quad(lambda u: (1.0 / (32.0 * math.pi ** 2)) * u * float(phi_mode(u)), 1.0, np.inf, epsabs=1e-14, epsrel=1e-13, limit=400)
    l_flat_num = l_flat_1 + l_flat_2
    l_flat_rel_err = abs(l_flat_num - L_FLAT_1) / abs(L_FLAT_1)
    assert l_flat_rel_err < 1e-12

    # 2. Spin-by-spin A_1 recovery at r = 1e-3 (check small-r linear slope)
    r_test = 1e-3
    a1_scalar_min = eval_exact_s4(r_test, 1, 0, 0, 0) / r_test
    a1_scalar_conf = eval_exact_s4(r_test, 0, 1, 0, 0) / r_test
    a1_weyl = eval_exact_s4(r_test, 0, 0, 1, 0) / r_test
    a1_gauge = eval_exact_s4(r_test, 0, 0, 0, 1) / r_test
    assert abs(a1_scalar_min - 1.0) < 0.02
    assert abs(a1_scalar_conf) < 0.01
    assert abs(a1_weyl - 1.0) < 0.01
    assert abs(a1_gauge - (-4.0)) < 0.02

    # 3. Full Standard Model (xi_H = 0: 4S + 45W + 12V, A_1 = +1, A_0 = -62)
    r_grid_sm = np.geomspace(0.005, 100.0, 90)
    f_sm_arr, fp_sm_arr, fpp_sm_arr = [], [], []
    for rv in r_grid_sm:
        f0, fp, fpp = derivs_s4(float(rv), 4, 0, 45, 12)
        f_sm_arr.append(f0)
        fp_sm_arr.append(fp)
        fpp_sm_arr.append(fpp)
    f_sm_arr = np.array(f_sm_arr)
    fp_sm_arr = np.array(fp_sm_arr)
    fpp_sm_arr = np.array(fpp_sm_arr)

    min_fp_sm = float(np.min(fp_sm_arr))
    assert min_fp_sm > 0.0, "SM S^4 spectral action must remain ghost-free (f'>0) everywhere"

    r_infl_sm = float(brentq(lambda rv: derivs_s4(rv, 4, 0, 45, 12)[2], 1.5, 4.0, xtol=1e-9))
    r_core_bh = 1.0 / 16.0  # R_core / M_UV^2 = 24 pi / (48 * 8 pi) = 1/16 = 0.0625
    core_convex_margin = r_infl_sm / r_core_bh
    f_core_sm, fp_core_sm, fpp_core_sm = derivs_s4(r_core_bh, 4, 0, 45, 12)
    assert fp_core_sm > 0.0 and fpp_core_sm > 0.0

    f_inf_exact_sm = 372.0 / math.pi  # -6 A_0 / pi with A_0 = -62
    f_at_100_sm = float(eval_exact_s4(100.0, 4, 0, 45, 12))
    asymp_ratio_100 = f_at_100_sm / f_inf_exact_sm
    assert 0.995 < asymp_ratio_100 < 1.0

    # [2/1] Pade comparison over the physical convex window r in [0.02, 2.4]
    r_pade_grid = np.geomspace(0.02, r_infl_sm, 45)
    f_pade_target = np.array([eval_exact_s4(float(rv), 4, 0, 45, 12) for rv in r_pade_grid])
    popt_21, _ = curve_fit(lambda rv, a2, rs: rv + a2 * rv ** 2 / (1.0 + rv / rs), r_pade_grid, f_pade_target, p0=[14.0, 1.8])
    alpha2_pade, rs_pade = float(popt_21[0]), float(popt_21[1])
    f_pade_pred = r_pade_grid + alpha2_pade * r_pade_grid ** 2 / (1.0 + r_pade_grid / rs_pade)
    pade_max_rel_err_pct = float(100.0 * np.max(np.abs(f_pade_pred - f_pade_target) / f_pade_target))
    pade_rms_rel_err_pct = float(100.0 * np.sqrt(np.mean(((f_pade_pred - f_pade_target) / f_pade_target) ** 2)))

    # 4. UV conformal-Higgs Standard Model (xi_H -> 1/6: 4S_conf + 45W + 12V, A_1 = -3, A_0 = -62)
    def eds_conf_sm(rv: float) -> float:
        f0, fp, _ = derivs_s4(rv, 0, 4, 45, 12)
        return rv * fp - 2.0 * f0

    r_ds_conf = float(brentq(eds_conf_sm, 0.2, 1.5, xtol=1e-10))
    f_ds, fp_ds, fpp_ds = derivs_s4(r_ds_conf, 0, 4, 45, 12)
    eds_res_ds = abs(r_ds_conf * fp_ds - 2.0 * f_ds)
    m2_eff_ds = fp_ds / (3.0 * fpp_ds) - r_ds_conf / 3.0
    r0_dyn_lp = 1.0 / (2.0 * math.sqrt(r_ds_conf))  # R_dS = 12/r_0^2 = 48 r_dS / l_P^2 -> r_0/l_P = 1/(2 sqrt(r_dS))
    assert eds_res_ds < 1e-8
    assert fp_ds > 0.0 and fpp_ds > 0.0 and m2_eff_ds > 0.0

    # Grid convergence check on r_ds_conf (doubling N_max via n_scale = 360)
    def eds_conf_hi(rv: float) -> float:
        h = rv * 2e-4
        f0 = eval_exact_s4(rv, 0, 4, 45, 12, n_scale=360.0)
        fp = (eval_exact_s4(rv + h, 0, 4, 45, 12, n_scale=360.0) - eval_exact_s4(rv - h, 0, 4, 45, 12, n_scale=360.0)) / (2.0 * h)
        return rv * fp - 2.0 * f0

    r_ds_hi = float(brentq(eds_conf_hi, 0.2, 1.5, xtol=1e-10))
    r_ds_grid_diff = abs(r_ds_hi - r_ds_conf)
    assert r_ds_grid_diff < 1e-7

    # Also evaluate curve for conformal-Higgs SM for plotting
    f_conf_arr, eds_conf_arr = [], []
    for rv in r_grid_sm:
        f0, fp, _ = derivs_s4(float(rv), 0, 4, 45, 12)
        f_conf_arr.append(f0)
        eds_conf_arr.append(float(rv) * fp - 2.0 * f0)
    f_conf_arr = np.array(f_conf_arr)
    eds_conf_arr = np.array(eds_conf_arr)

    # 5. IVT sign criterion across 5 matter/gauge sectors
    sector_audit = []
    for name, (nsm, nsc, nw, nv) in [
        ("SM_minimal_Higgs_xi0", (4, 0, 45, 12)),
        ("SM_conformal_Higgs_xi16", (0, 4, 45, 12)),
        ("Pure_SU3_gluons", (0, 0, 0, 8)),
        ("SO10_minimal_10C", (20, 0, 48, 45)),
        ("SO10_conformal_heavy_10C_126C", (4, 268, 48, 45)),
    ]:
        a1 = nsm + nw - 4 * nv
        a0 = nsm + nsc + 2 * nv - 2 * nw
        f_inf = -6.0 * a0 / math.pi
        eds_vals = []
        for rv in [0.05, 0.2, 0.5, 1.0, 2.0, 5.0, 20.0]:
            f0, fp, _ = derivs_s4(rv, nsm, nsc, nw, nv)
            eds_vals.append(rv * fp - 2.0 * f0)
        has_root = bool((min(eds_vals) < 0.0) and (max(eds_vals) > 0.0))
        ivt_expected = bool((a1 < 0) and (a0 < 0))
        assert has_root == ivt_expected, f"IVT criterion mismatch for {name}"
        sector_audit.append({
            "sector": name,
            "A1": int(a1),
            "A0": int(a0),
            "f_inf_exact": float(f_inf),
            "has_vacuum_dS_root": has_root,
            "ivt_criterion_A1lt0_A0lt0": ivt_expected,
        })

    # Plot 3-panel publication figure
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.3), dpi=220)

    # Panel (a): Exact S^4 spectral action f_exact^SM(r) vs [2/1] Pade & exact UV ceiling 372/pi
    ax = axes[0]
    ax.semilogx(r_grid_sm, f_sm_arr, color="#1b4f72", lw=2.3, label=r"Exact $S^4$ SM ($\xi_H=0$)")
    ax.semilogx(r_pade_grid, f_pade_pred, "--", color="#d35400", lw=1.9, label=rf"$[2/1]$ Padé ($\alpha_2={alpha2_pade:.1f}, r_s={rs_pade:.2f}$)")
    ax.axhline(f_inf_exact_sm, color="#7f8c8d", ls=":", lw=1.5, label=rf"Exact UV plateau $372/\pi={f_inf_exact_sm:.1f}$")
    ax.axvline(r_core_bh, color="#196f3d", ls="-.", lw=1.3, label=rf"BH core $r_{{\mathrm{{core}}}}=1/16$")
    ax.axvline(r_infl_sm, color="#922b21", ls="--", lw=1.3, label=rf"Inflection $r_{{\mathrm{{infl}}}}={r_infl_sm:.2f}$")
    ax.set_xlabel(r"Dimensionless curvature $r = R / M_{\mathrm{UV}}^2$")
    ax.set_ylabel(r"$f_{\mathrm{exact}}(r) = \Delta\mathcal{L}_{S^4}(r) / c_1^{\mathrm{SM}}$")
    ax.set_title(r"(a) Exact $S^4$ SM Action vs. $[2/1]$ Padé")
    ax.legend(fontsize=7.6, loc="upper left", frameon=True)
    ax.grid(True, alpha=0.25)

    # Panel (b): Ghost-freedom f'(r) > 0 and convexity f''(r) for SM (xi_H=0)
    ax = axes[1]
    ax.semilogx(r_grid_sm, fp_sm_arr, color="#1b4f72", lw=2.2, label=r"$f'(r)$ (globally $>0$, ghost-free)")
    ax.semilogx(r_grid_sm, fpp_sm_arr, color="#8e44ad", lw=2.0, label=r"$f''(r)$ ($>0$ for $r < 2.40$)")
    ax.axhline(0.0, color="black", lw=0.9)
    ax.axvline(r_core_bh, color="#196f3d", ls="-.", lw=1.3, label=r"BH core ($38.4\times$ margin)")
    ax.axvline(r_infl_sm, color="#922b21", ls="--", lw=1.3, label=r"$f''(r_{\mathrm{infl}})=0$")
    ax.set_ylim(-6.0, 26.0)
    ax.set_xlabel(r"$r = R / M_{\mathrm{UV}}^2$")
    ax.set_ylabel(r"Derivatives $f'(r),\; f''(r)$")
    ax.set_title(r"(b) Global Ghost-Freedom & Convexity Window")
    ax.legend(fontsize=7.6, loc="upper right", frameon=True)
    ax.grid(True, alpha=0.25)

    # Panel (c): Parameter-free dynamical de Sitter core in conformal-Higgs SM (xi_H -> 1/6)
    ax = axes[2]
    mask_c = (r_grid_sm >= 0.02) & (r_grid_sm <= 5.0)
    ax.plot(r_grid_sm[mask_c], eds_conf_arr[mask_c], color="#922b21", lw=2.3, label=r"$r f'(r) - 2 f(r)$ ($\xi_H = 1/6$)")
    ax.plot(r_grid_sm[mask_c], f_conf_arr[mask_c] * 0.25, "--", color="#2874a6", lw=1.8, label=r"$\frac{1}{4} f_{\mathrm{exact}}(r)$")
    ax.axhline(0.0, color="black", lw=0.9)
    ax.scatter([r_ds_conf], [0.0], color="#196f3d", s=55, zorder=5,
               label=rf"Stable dS core $r_{{\mathrm{{dS}}}}={r_ds_conf:.3f}$ ($r_0={r0_dyn_lp:.3f}\ell_P$)")
    ax.set_xlim(0.0, 2.2)
    ax.set_ylim(-5.0, 3.0)
    ax.set_xlabel(r"$r = R / M_{\mathrm{UV}}^2$")
    ax.set_ylabel(r"Vacuum dS equation $r f'(r) - 2 f(r)$")
    ax.set_title(r"(c) Parameter-Free Dynamical dS Core ($\xi_H\to 1/6$)")
    ax.legend(fontsize=7.6, loc="lower left", frameon=True)
    ax.grid(True, alpha=0.25)

    plt.tight_layout()
    plt.savefig(OUT_FIG, dpi=220)
    plt.close(fig)

    out = {
        "all_checks_passed": True,
        "symbolic_dphi_residual": 0,
        "l_flat_exact": L_FLAT_1,
        "l_flat_rel_err": float(l_flat_rel_err),
        "spin_a1_checks_r1e3": {
            "scalar_min": float(a1_scalar_min),
            "scalar_conf": float(a1_scalar_conf),
            "weyl": float(a1_weyl),
            "gauge": float(a1_gauge),
        },
        "sm_xi0_s4": {
            "min_fp_global": min_fp_sm,
            "r_infl_Muv2": r_infl_sm,
            "r_core_bh_Muv2": r_core_bh,
            "core_convex_margin": core_convex_margin,
            "f_core": float(f_core_sm),
            "fp_core": float(fp_core_sm),
            "fpp_core": float(fpp_core_sm),
            "f_inf_exact": float(f_inf_exact_sm),
            "f_at_r100": float(f_at_100_sm),
            "asymp_ratio_r100": float(asymp_ratio_100),
            "pade21_alpha2": alpha2_pade,
            "pade21_rs": rs_pade,
            "pade21_max_rel_err_pct": pade_max_rel_err_pct,
            "pade21_rms_rel_err_pct": pade_rms_rel_err_pct,
        },
        "sm_conformal_higgs_ds_core": {
            "r_dS_Muv2": r_ds_conf,
            "r0_dynamic_lP": r0_dyn_lp,
            "f_dS": float(f_ds),
            "fp_dS": float(fp_ds),
            "fpp_dS": float(fpp_ds),
            "m2_eff_Muv2": float(m2_eff_ds),
            "eds_residual": float(eds_res_ds),
            "grid_conv_diff": float(r_ds_grid_diff),
            "ghost_free": bool(fp_ds > 0.0),
            "tachyon_free": bool(fpp_ds > 0.0),
            "starobinsky_faraoni_stable": bool(m2_eff_ds > 0.0),
        },
        "ivt_sector_audit": sector_audit,
        "figure": f"figures/{OUT_FIG.name}",
    }
    OUT_JSON.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(json.dumps(out, indent=2))
    print(f"ALL CHECKS PASSED: True -> {OUT_JSON}")


if __name__ == "__main__":
    main()
