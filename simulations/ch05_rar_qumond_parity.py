#!/usr/bin/env python3
"""
Chapter 5 Pure NumPy/SciPy Verification & Master-Macro Parity Audit (QUMOND-Model F parity)
=================================================================================
Zero SymPy dependency (runs directly in any minimal NumPy/SciPy sandbox):
  1. Verifies exact closed-form phantom QUMOND potential Q(s) in s = y^2 (u = sqrt(y)):
       Q(s) = 4*pi^4/15 + 4*u^3*ln(1 - e^{-u}) - 12*u^2*Li_2(e^{-u})
              - 24*u*Li_3(e^{-u}) - 24*Li_4(e^{-u}),
     checking dQ/ds = nu_tilde(sqrt(s)), direct quadrature Q(1) = 0.89922075210 (<1e-12),
     deep-MOND Q(y^2) -> (4/3)*y^{3/2}, and large-y plateau 4*pi^4/15 = 25.9757576.
  2. Verifies linear-y No-Go limit y*(1 + 1/(exp(y)-1)) -> 1 as y -> 0^+
     and V5 = sqrt(1 + 2/y) - 1 deep ratio (1.4142) & Saturn value (1.59e-6).
  3. Verifies 2,700-point SPARC RAR directly from bundled data/sparc_175_dataset.json
     at Planck H_0 = 67.36 (0.1338 dex), canonical H_0 = 67.627 (0.1337 dex),
     and pure Newton (0.5145 dex).
  4. Verifies 100% parity between data/numbers_book_master.tex and the source
     macro tables of P08, P09, P10 (all 131 Chapter 5 macros) plus key JSON values.
"""
from __future__ import annotations

import json
import math
import re
from pathlib import Path

import numpy as np
from scipy.integrate import quad

PKG_ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = PKG_ROOT / "data"
OUT_DIR = PKG_ROOT / "outputs"
OUT_DIR.mkdir(parents=True, exist_ok=True)
MASTER_MACROS = DATA_DIR / "numbers_book_master.tex"


def parse_macros(path: Path) -> dict[str, str]:
    txt = path.read_text(encoding="utf-8")
    return dict(re.findall(r"\\newcommand\{\\([A-Za-z0-9]+)\}\{(.+)\}", txt))


def polylog_series(n: int, z: float, tol: float = 1e-16) -> float:
    """Convergent polylogarithm Li_n(z) for 0 < z < 1 (for small u = -ln z use quadrature)."""
    total = 0.0
    zk = z
    for k in range(1, 200000):
        term = zk / (k**n)
        total += term
        if term < tol * max(1.0, abs(total)):
            break
        zk *= z
    return total


def Q_phantom_closed(s: float) -> float:
    u = s**0.25
    eu = math.exp(-u)
    if u < 0.05:
        # For tiny u, direct Gauss-Kronrod quadrature of int_0^u 4 t^3 / (e^t - 1) dt avoids catastrophic cancellation
        val, _ = quad(lambda t: 4.0 * (t**3) / math.expm1(t), 0.0, u, epsabs=1e-15, epsrel=1e-14)
        return float(val)
    return (
        4.0 * (math.pi**4) / 15.0
        + 4.0 * (u**3) * math.log(-math.expm1(-u))
        - 12.0 * (u**2) * polylog_series(2, eu)
        - 24.0 * u * polylog_series(3, eu)
        - 24.0 * polylog_series(4, eu)
    )


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    report: dict = {"audit": "Chapter 5 Pure NumPy/SciPy Verification & Macro Parity (QUMOND-Model F parity)", "checks": {}}

    # 1. Exact Q(s) closed-form vs quadrature (<1e-12) AND finite-difference derivative dQ/ds = nu_tilde(sqrt(s))
    deriv_checks = {}
    max_rel_err = 0.0
    max_quad_err = 0.0
    for y_val in [1e-3, 0.01, 0.1, 1.0, 5.0, 10.0, 50.0]:
        s_val = y_val**2
        q_cl = Q_phantom_closed(s_val)
        q_qd, _ = quad(lambda t: 4.0 * (t**3) / math.expm1(t), 0.0, math.sqrt(y_val), epsabs=1e-14, epsrel=1e-12)
        q_err = abs(q_cl - q_qd) / max(1e-15, abs(q_qd))
        max_quad_err = max(max_quad_err, q_err)
        h = s_val * 1e-5
        dQ_num = (Q_phantom_closed(s_val + h) - Q_phantom_closed(s_val - h)) / (2.0 * h)
        dQ_exact = 1.0 / math.expm1(math.sqrt(y_val))
        rel = abs(dQ_num - dQ_exact) / dQ_exact
        max_rel_err = max(max_rel_err, rel)
        deriv_checks[str(y_val)] = {"Q_closed": q_cl, "Q_quad_rel_err": q_err, "dQ_ds_num": dQ_num, "nu_tilde_exact": dQ_exact, "rel_err": rel}
    assert max_quad_err < 1e-11, f"max_quad_err={max_quad_err}"
    assert max_rel_err < 1e-5, f"max_rel_err={max_rel_err}"

    q_s1_closed = Q_phantom_closed(1.0)
    q_s1_quad, _ = quad(lambda t: 4.0 * (t**3) / math.expm1(t), 0.0, 1.0, epsabs=1e-14, epsrel=1e-12)
    assert abs(q_s1_closed - q_s1_quad) < 1e-12

    y_deep = 1e-4
    q_deep_ratio = Q_phantom_closed(y_deep**2) / ((4.0 / 3.0) * (y_deep**1.5))
    assert abs(q_deep_ratio - 0.99625) < 5e-4

    q_large = Q_phantom_closed(1e8)  # y = 1e4, u = 100
    plateau = 4.0 * (math.pi**4) / 15.0
    assert abs(q_large - plateau) < 1e-12

    report["checks"]["qumond_Q_of_s_numeric"] = {
        "status": "PASS",
        "max_deriv_rel_err": max_rel_err,
        "Q_at_s1_closed": q_s1_closed,
        "Q_at_s1_quad": q_s1_quad,
        "Q_at_s1_abs_diff": abs(q_s1_closed - q_s1_quad),
        "Q_deep_y1e-4_over_4over3_y32": q_deep_ratio,
        "Q_large_y1e4": q_large,
        "exact_4pi4_over_15": plateau,
        "samples": deriv_checks,
    }

    # 2. Linear-y No-Go & V5 = sqrt(1 + 2/y) - 1 check
    y_small = 1e-8
    lin_lim = y_small * (1.0 + 1.0 / math.expm1(y_small))
    assert abs(lin_lim - 1.0) < 1e-7
    y_sat = 628371.2706049738
    v5_deep = (1e-4 * math.sqrt(1.0 + 2.0 / 1e-4)) / math.sqrt(1e-4)
    v5_sat = math.sqrt(1.0 + 2.0 / y_sat) - 1.0
    assert abs(v5_deep - 1.4142489) < 1e-5
    assert abs(v5_sat - 1.5914146e-6) < 1e-11
    report["checks"]["linear_y_nogo_and_V5"] = {
        "status": "PASS",
        "linear_y_val_at_1e-8": lin_lim,
        "V5_deep_ratio": v5_deep,
        "V5_saturn_dg_over_g": v5_sat,
    }

    # 3. Direct 2,700-point SPARC check
    sparc_path = DATA_DIR / "sparc_175_dataset.json"
    raw = json.loads(sparc_path.read_text(encoding="utf-8"))
    g_bar_list, g_obs_list = [], []
    for gname, rows in raw["rotmods"].items():
        meta = raw["galaxies"].get(gname, {})
        if meta.get("Q", 1) > 2 or meta.get("Inc", 90.0) < 30.0:
            continue
        for r_kpc, v_obs, e_v, v_gas, v_disk, v_bul in rows:
            if r_kpc <= 0 or v_obs <= 0 or (e_v / v_obs > 0.10):
                continue
            v_bar2 = v_gas * abs(v_gas) + 0.5 * v_disk * abs(v_disk) + 0.7 * v_bul * abs(v_bul)
            if v_bar2 <= 0:
                continue
            conv = 1e6 / 3.085677581491367e19
            g_bar_list.append(v_bar2 * conv / r_kpc)
            g_obs_list.append((v_obs**2) * conv / r_kpc)
    g_bar = np.array(g_bar_list)
    g_obs = np.array(g_obs_list)
    assert len(g_bar) == 2700

    c_SI = 299792458.0
    a0_planck = c_SI * (67.36e3 / 3.085677581491367e22) / (2.0 * math.pi)
    a0_canon = c_SI * (67.627e3 / 3.085677581491367e22) / (2.0 * math.pi)
    rms_planck = float(np.sqrt(np.mean(np.log10(g_obs / (g_bar / (1.0 - np.exp(-np.sqrt(g_bar / a0_planck))))) ** 2)))
    bias_planck = float(np.mean(np.log10(g_obs / (g_bar / (1.0 - np.exp(-np.sqrt(g_bar / a0_planck)))))))
    rms_canon = float(np.sqrt(np.mean(np.log10(g_obs / (g_bar / (1.0 - np.exp(-np.sqrt(g_bar / a0_canon))))) ** 2)))
    bias_canon = float(np.mean(np.log10(g_obs / (g_bar / (1.0 - np.exp(-np.sqrt(g_bar / a0_canon)))))))
    rms_newton = float(np.sqrt(np.mean(np.log10(g_obs / g_bar) ** 2)))

    assert abs(rms_planck - 0.1338) < 1e-4
    assert abs(rms_canon - 0.1337) < 1e-4
    assert abs(rms_newton - 0.5145) < 1e-4

    report["checks"]["sparc_2700_direct"] = {
        "status": "PASS",
        "n_points": int(len(g_bar)),
        "rms_planck_dex": rms_planck,
        "bias_planck_dex": bias_planck,
        "rms_canon_dex": rms_canon,
        "bias_canon_dex": bias_canon,
        "rms_newton_dex": rms_newton,
    }

    # 4. Macro parity audit across P08, P09, P10 vs numbers_book_master.tex
    master = parse_macros(MASTER_MACROS)
    src_files = [
        DATA_DIR / "numbers_p08_sparc_galaxies_rar.tex",
        DATA_DIR / "numbers_p09_gaia_wide_binaries.tex",
        DATA_DIR / "numbers_p10_relativistic_lensing.tex",
    ]
    mismatches = {}
    checked = 0
    for sf in src_files:
        sm = parse_macros(sf)
        for k, v in sm.items():
            checked += 1
            if master.get(k) != v:
                mismatches[k] = {"source": v, "master": master.get(k)}
    assert not mismatches, f"Macro mismatches: {mismatches}"

    p9 = json.loads((DATA_DIR / "results_p09_gaia_wide_binaries.json").read_text(encoding="utf-8"))
    p10 = json.loads((DATA_DIR / "results_p10_relativistic_lensing.json").read_text(encoding="utf-8"))
    e_N = p9["canonical"]["e_N"]
    nu_eN = 1.0 / (1.0 - math.exp(-math.sqrt(e_N)))
    assert abs(nu_eN - p9["canonical"]["nu_eN"]) < 1e-10
    assert abs(p10["solar_lensing"]["alpha_sun_arcsec"] - 1.75124328) < 1e-6

    report["checks"]["master_macro_parity"] = {
        "status": "PASS",
        "macros_checked": checked,
        "mismatches": 0,
        "p09_nu_eN_verified": nu_eN,
        "p10_alpha_sun_arcsec_verified": p10["solar_lensing"]["alpha_sun_arcsec"],
    }
    report["ALL_CHECKS_PASSED"] = True

    out_path = OUT_DIR / "ch05_rar_qumond_parity.json"
    out_path.write_text(json.dumps(report, indent=2), encoding="utf-8")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
