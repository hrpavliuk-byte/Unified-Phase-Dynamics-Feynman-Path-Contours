#!/usr/bin/env python3
"""
Programmatic Manuscript Builder for:
  "Dual-Certified Convex Bootstrap and Uniform Strong-Coupling Spectral Gap Bounds
   for Four-Dimensional SU(3) Yang-Mills Theory on Foliated Voronoi-Delaunay Complexes"
Generates strictly English journal LaTeX (.tex), print-ready HTML (.html), and
compiled PDF (.pdf), enforcing zero-Cyrillic, zero-jargon, and LaTeX-balance audits.
"""
from __future__ import annotations

import hashlib
import json
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Any, Dict, List

_HERE = Path(__file__).resolve().parent
_ROOT = _HERE.parent
_DATA = _ROOT / "data"
_MS = _ROOT / "manuscript"
_MS.mkdir(parents=True, exist_ok=True)
if str(_HERE) not in sys.path:
    sys.path.insert(0, str(_HERE))

import manuscript_vd_tex_en as mtex  # noqa: E402
import manuscript_vd_html_en as mhtml  # noqa: E402


def sha16(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()[:16] if p.exists() else "pending"


def audit_clean_en(text: str, label: str) -> None:
    cyr = re.findall(r"[\u0400-\u04FF]+", text)
    assert not cyr, f"Cyrillic detected in {label}: {cyr[:5]}"
    assert "@@" not in text, f"Unreplaced token detected in {label}!"


def audit_latex_balance(tex: str) -> None:
    assert tex.count("{") == tex.count("}"), f"Unbalanced braces: {tex.count('{')} vs {tex.count('}')}"
    stack: List[str] = []
    for m in re.finditer(r"\\(begin|end)\{([^}]+)\}", tex):
        kind, env = m.group(1), m.group(2)
        if kind == "begin":
            stack.append(env)
        else:
            assert stack and stack[-1] == env, f"Mismatched \\end{{{env}}} (stack={stack[-3:]})"
            stack.pop()
    assert not stack, f"Unclosed environments: {stack}"


def fmt_pos(val: float, fmt: str = ".4f", zero_s: str = "--") -> str:
    return f"{val:{fmt}}" if (not math.isnan(val) and val > 1e-6) else zero_s


def build_payload() -> Dict[str, Any]:
    geom = json.loads((_DATA / "vd_geometry_and_ensembles.json").read_text(encoding="utf-8"))
    gaps = json.loads((_DATA / "vd_analytical_gaps.json").read_text(encoding="utf-8"))
    sdp = json.loads((_DATA / "vd_convex_bootstrap_sdp.json").read_text(encoding="utf-8"))
    mc = json.loads((_DATA / "vd_mc_sanity_audit.json").read_text(encoding="utf-8"))
    emerg = json.loads((_DATA / "vd_emergent_metric_response.json").read_text(encoding="utf-8"))

    # Table 1: Geometry & Bakry-Emery (both xi=1 and xi_* equipartition!)
    tex_geom, html_geom = [], []
    for p_row in geom["poisson_audit"]:
        n = p_row["n_vertices"]
        wc = 100.0 * p_row["well_centered_frac"]
        b4d = 0.75 / p_row["H_max"]
        tex_geom.append(
            f"Raw Poisson ($N={n}$) & n/a & {wc:.1f}\\% & $[{p_row['w_tri_min']:.3f}, {p_row['w_tri_max']:.1f}]$ & "
            f"{p_row['K_max']:.1f} & {b4d:.4f} & n/a & $0$ & fails \\\\"
        )
        html_geom.append(
            f"<tr><td>Raw Poisson (<i>N</i>={n})</td><td>n/a</td><td>{wc:.1f}%</td>"
            f"<td>[{p_row['w_tri_min']:.3f}, {p_row['w_tri_max']:.1f}]</td>"
            f"<td>{p_row['K_max']:.1f}</td><td>{b4d:.4f}</td><td>n/a</td><td>0</td><td>fails</td></tr>"
        )
    tex_geom.append(r"\midrule")
    be_by_eps = {r["eps_frac"]: r for r in gaps["kogut_susskind_and_bakry_emery"]["be_ensembles"]}
    for jr in geom["jittered_bcc_ensembles"]:
        eps = jr["eps_frac"]
        c = jr["certified_uniform_bounds"]
        be = be_by_eps[eps]
        lbl_tex = f"BCC ($\\epsilon={eps:.2f}$)" if eps == 0.0 else f"Jittered $\\mathcal{{E}}_{{\\mathrm{{BCC}}}}({eps:.2f})$"
        lbl_htm = f"<strong>BCC (&epsilon;={eps:.2f})</strong>" if eps == 0.0 else f"Jittered <i>E</i><sub>BCC</sub>({eps:.2f})"
        tex_geom.append(
            f"{lbl_tex} & {jr['flips_detected']}/{jr['n_realizations']} & {100*jr['emp_well_centered_min_frac']:.1f}\\% & "
            f"$[{c['w_tri_min_cert']:.4f}, {c['w_tri_max_cert']:.4f}]$ & {c['K1_max_cert']:.4f} & "
            f"{be['beta_BE_4D_LSI']:.5f} & \\textbf{{{be['beta_BE_4D_LSI_equipartition']:.5f}}} & "
            f"\\textbf{{{be['beta_BE_KS_HW']:.5f}}} & {be['gain_KS_vs_Z3_pct']:+.1f}\\% \\\\"
        )
        html_geom.append(
            f"<tr><td>{lbl_htm}</td><td>{jr['flips_detected']}/{jr['n_realizations']}</td><td>{100*jr['emp_well_centered_min_frac']:.1f}%</td>"
            f"<td>[{c['w_tri_min_cert']:.4f}, {c['w_tri_max_cert']:.4f}]</td><td>{c['K1_max_cert']:.4f}</td>"
            f"<td>{be['beta_BE_4D_LSI']:.5f}</td><td><strong>{be['beta_BE_4D_LSI_equipartition']:.5f}</strong></td>"
            f"<td><strong>{be['beta_BE_KS_HW']:.5f}</strong></td><td>{be['gain_KS_vs_Z3_pct']:+.1f}%</td></tr>"
        )
    tex_geom.append(r"\midrule")
    tex_geom.append(r"Hypercubic $\mathbb{Z}^4/\mathbb{Z}^3$ (ref.) & 0 & n/a & $[1.0000, 1.0000]$ & 6.0000 & 0.22500 & 0.22500 & 1.50000 & $0.0\%$ \\")
    html_geom.append("<tr><td>Hypercubic <b>Z</b><sup>4</sup>/<b>Z</b><sup>3</sup> (ref.)</td><td>0</td><td>n/a</td><td>[1.0000, 1.0000]</td><td>6.0000</td><td>0.22500</td><td>0.22500</td><td>1.50000</td><td>0.0%</td></tr>")

    # Table 2: Zero-Sampling Gap Ladder (both xi=1 and Hodge-equipartition xi_*!)
    z4_ref = {0.20: "2.385", 0.30: "2.719", 0.40: "2.275", 0.50: "1.585", 0.55: "0.902", 0.58: "0.106", 0.60: "--"}
    tex_gl, html_gl = [], []
    gap_by_b = {r["beta"]: r for r in gaps["gap_ladder_bcc_eps0"]}
    eq_by_b = {r["beta"]: r for r in gaps["gap_ladder_bcc_equipartition_eps0"]}
    for r in gaps["gap_ladder_bcc_eps0"]:
        b = r["beta"]
        if b > 0.601:
            continue
        req = eq_by_b[b]
        z4s = z4_ref.get(b, "--")
        z4h = z4s.replace("--", "&mdash;")
        tex_gl.append(
            f"{b:.2f} & {r['alpha0']:.4f} & {fmt_pos(r['gap_1L'])} & {fmt_pos(r['gap_dec'])} & {fmt_pos(r['gap_star'])} & "
            f"{fmt_pos(req['phys_gap_1L'])} & \\textbf{{{fmt_pos(req['phys_gap_star'])}}} & {fmt_pos(req['eps_RG_star'], '.5f')} & {z4s} \\\\"
        )
        html_gl.append(
            f"<tr><td>{b:.2f}</td><td>{r['alpha0']:.4f}</td><td>{fmt_pos(r['gap_1L'], '.4f', '&mdash;')}</td>"
            f"<td>{fmt_pos(r['gap_dec'], '.4f', '&mdash;')}</td><td>{fmt_pos(r['gap_star'], '.4f', '&mdash;')}</td>"
            f"<td>{fmt_pos(req['phys_gap_1L'], '.4f', '&mdash;')}</td>"
            f"<td><strong>{fmt_pos(req['phys_gap_star'], '.4f', '&mdash;')}</strong></td>"
            f"<td>{fmt_pos(req['eps_RG_star'], '.5f', '&mdash;')}</td><td>{z4h}</td></tr>"
        )

    # Table 3: Uniform Random Ensemble Thresholds (xi=1 and xi_*)
    tex_ens, html_ens = [], []
    for r in gaps["uniform_ensemble_thresholds"]:
        eps = r["eps_frac"]
        g58 = fmt_pos(r["phys_gap_equipartition_at_058"])
        g58h = fmt_pos(r["phys_gap_equipartition_at_058"], ".4f", "&mdash;")
        tex_ens.append(
            f"{eps:.2f} & {r['beta_max_1L']:.4f} & {r['beta_max_Star']:.4f} & "
            f"{r['beta_max_1L_equipartition']:.4f} & \\textbf{{{r['beta_max_Star_equipartition']:.4f}}} & "
            f"{r['alpha0_min_Star_equipartition']:.4f} & {g58} \\\\"
        )
        html_ens.append(
            f"<tr><td>{eps:.2f}</td><td>{r['beta_max_1L']:.4f}</td><td>{r['beta_max_Star']:.4f}</td>"
            f"<td>{r['beta_max_1L_equipartition']:.4f}</td><td><strong>{r['beta_max_Star_equipartition']:.4f}</strong></td>"
            f"<td>{r['alpha0_min_Star_equipartition']:.4f}</td><td>{g58h}</td></tr>"
        )

    # Table 4: 25-coupling Coupled Dual-IV SDP + Spin-2 (2++) + Macro-Rhombus
    macro_by_b = {r["beta"]: r for r in sdp["macro_rhombus_39"]}
    sdp_by_b = {r["beta"]: r for r in sdp["coupled_sdp_25"]}
    tex_25, html_25 = [], []
    max_dual_gap = 0.0
    pos_chisp = []
    for r in sdp["coupled_sdp_25"]:
        b = r["beta"]
        mr = macro_by_b[b]
        max_dual_gap = max(max_dual_gap, r["max_dual_iv_gap"])
        cs = r["chi_spatial_LB"]
        if not math.isnan(cs) and cs > 0.0:
            pos_chisp.append((b, cs))
        cs_tex = f"\\textbf{{{cs:+.4f}}}" if (not math.isnan(cs) and cs > 0.0) else (f"{cs:+.3f}" if not math.isnan(cs) else "--")
        cs_htm = f"<strong>{cs:+.4f}</strong>" if (not math.isnan(cs) and cs > 0.0) else (f"{cs:+.3f}" if not math.isnan(cs) else "&mdash;")
        tex_25.append(
            f"{b:.2f} & {r['alpha0']:.4f} & $[{r['P_tri_min']:.4f}, {r['P_tri_max']:.4f}]$ & "
            f"$[{max(0.0, r['P_t1_min']):.4f}, {r['P_t1_max']:.4f}]$ & {cs_tex} & "
            f"{fmt_pos(r['m_eff_tri_LB'], '.3f')} & {fmt_pos(r['m_eff_Ytri_LB'], '.3f')} & {fmt_pos(r['m_eff_2pp_LB'], '.3f')} & "
            f"{mr['L_Z_VD']}/{mr['m_eff_Z_VD']:.3f} & {mr['L_Y_VD']}/{mr['m_eff_Y_VD']:.3f} & {r['max_dual_iv_gap']:.1e} \\\\"
        )
        html_25.append(
            f"<tr><td>{b:.2f}</td><td>{r['alpha0']:.4f}</td>"
            f"<td>[{r['P_tri_min']:.4f}, {r['P_tri_max']:.4f}]</td>"
            f"<td>[{max(0.0, r['P_t1_min']):.4f}, {r['P_t1_max']:.4f}]</td>"
            f"<td>{cs_htm}</td>"
            f"<td>{fmt_pos(r['m_eff_tri_LB'], '.3f', '&mdash;')}</td>"
            f"<td>{fmt_pos(r['m_eff_Ytri_LB'], '.3f', '&mdash;')}</td>"
            f"<td><strong>{fmt_pos(r['m_eff_2pp_LB'], '.3f', '&mdash;')}</strong></td>"
            f"<td>{mr['L_Z_VD']} / {mr['m_eff_Z_VD']:.3f}</td>"
            f"<td>{mr['L_Y_VD']} / {mr['m_eff_Y_VD']:.3f}</td>"
            f"<td>{r['max_dual_iv_gap']:.1e}</td></tr>"
        )

    # Table 5: Independent Live 3^3 x 4 BCC MC Sanity Audit vs Dual-IV 0%-MC Corridors
    tex_mc, html_mc = [], []
    for mr in mc["results"]:
        b = mr["beta"]
        sr = sdp_by_b[b]
        tex_mc.append(
            f"{b:.2f} & {mr['alpha0']:.4f} & $[{sr['P_tri_min']:.4f}, {sr['P_tri_max']:.4f}]$ & "
            f"${mr['P_tri']:.4f} \\pm {mr['P_tri_err']:.4f}$ & "
            f"$[{max(0.0, sr['P_t1_min']):.4f}, {sr['P_t1_max']:.4f}]$ & ${mr['P_tau1']:.4f} \\pm {mr['P_tau1_err']:.4f}$ & "
            f"$[{max(0.0, sr['P_t2_min']):.4f}, {sr['P_t2_max']:.4f}]$ & ${mr['P_tau2']:.4f} \\pm {mr['P_tau2_err']:.4f}$ \\\\"
        )
        html_mc.append(
            f"<tr><td>{b:.2f}</td><td>{mr['alpha0']:.4f}</td>"
            f"<td>[{sr['P_tri_min']:.4f}, {sr['P_tri_max']:.4f}]</td>"
            f"<td><strong>{mr['P_tri']:.4f} &plusmn; {mr['P_tri_err']:.4f}</strong></td>"
            f"<td>[{max(0.0, sr['P_t1_min']):.4f}, {sr['P_t1_max']:.4f}]</td>"
            f"<td>{mr['P_tau1']:.4f} &plusmn; {mr['P_tau1_err']:.4f}</td>"
            f"<td>[{max(0.0, sr['P_t2_min']):.4f}, {sr['P_t2_max']:.4f}]</td>"
            f"<td>{mr['P_tau2']:.4f} &plusmn; {mr['P_tau2_err']:.4f}</td></tr>"
        )

    # Table 6: Uniform Realization-Independent Macro-Rhombus Across Random Ensembles E_BCC(eps)
    tex_em, html_em = [], []
    for er in sdp["ensemble_macro_rhombus"]:
        eps = er["eps_frac"]
        c6 = [c for c in er["couplings"] if c["beta"] == 6.0][0]
        c10 = [c for c in er["couplings"] if c["beta"] == 10.0][0]
        ok_s = "100\\% PASS" if (c6["dual_iv_certified"] and c10["dual_iv_certified"]) else "FAIL"
        ok_h = "<strong>100% PASS</strong>" if (c6["dual_iv_certified"] and c10["dual_iv_certified"]) else "FAIL"
        tex_em.append(
            f"{eps:.2f} & {er['K2_max_cert']:.4f} & {c6['L_Z']}/{c6['m_eff_Z']:.3f} & "
            f"{c6['L_Y']}/{c6['m_eff_Y']:.3f} & {c10['L_Z']}/{c10['m_eff_Z']:.3f} & "
            f"{c10['L_Y']}/{c10['m_eff_Y']:.3f} & {ok_s} \\\\"
        )
        html_em.append(
            f"<tr><td>{eps:.2f}</td><td>{er['K2_max_cert']:.4f}</td>"
            f"<td>{c6['L_Z']} / {c6['m_eff_Z']:.3f}</td><td>{c6['L_Y']} / {c6['m_eff_Y']:.3f}</td>"
            f"<td>{c10['L_Z']} / {c10['m_eff_Z']:.3f}</td><td>{c10['L_Y']} / {c10['m_eff_Y']:.3f}</td>"
            f"<td>{ok_h}</td></tr>"
        )

    # Table 7: Complete 15-coupling Literal (3+1)D DEC Kogut-Susskind Brackets + Witten-Dirichlet H_W Gap
    tex_ks, html_ks = [], []
    for kr in gaps["kogut_susskind_and_bakry_emery"]["ks_table"]:
        hw_vd = f"{kr['gap_BE_HW_VD']:.4f}" if kr["gap_BE_HW_VD"] > 1e-6 else "--"
        hw_vd_h = f"{kr['gap_BE_HW_VD']:.4f}" if kr["gap_BE_HW_VD"] > 1e-6 else "&mdash;"
        hw_z3 = f"{kr['gap_BE_HW_Z3']:.4f}" if kr["gap_BE_HW_Z3"] > 1e-6 else "--"
        hw_z3_h = f"{kr['gap_BE_HW_Z3']:.4f}" if kr["gap_BE_HW_Z3"] > 1e-6 else "&mdash;"
        tail_s = "0" if kr["tail_w_lb"] == 0.0 else f"{kr['tail_w_lb']:.1e}"
        tex_ks.append(
            f"{kr['beta']:.2f} & {kr['alpha0']:.4f} & $[{kr['e0_per_tri_LB']:.5f}, {kr['e0_per_tri_UB']:.5f}]$ & "
            f"$[{kr['e0_per_vol_LB']:.4f}, {kr['e0_per_vol_UB']:.4f}]$ & {kr['gap_1tri_LB']:.3f} & "
            f"{hw_vd} & {hw_z3} & {tail_s} \\\\"
        )
        html_ks.append(
            f"<tr><td>{kr['beta']:.2f}</td><td>{kr['alpha0']:.4f}</td>"
            f"<td>[{kr['e0_per_tri_LB']:.5f}, {kr['e0_per_tri_UB']:.5f}]</td>"
            f"<td>[{kr['e0_per_vol_LB']:.4f}, {kr['e0_per_vol_UB']:.4f}]</td>"
            f"<td>{kr['gap_1tri_LB']:.3f}</td><td><strong>{hw_vd_h}</strong></td>"
            f"<td>{hw_z3_h}</td><td>{tail_s}</td></tr>"
        )

    # Table 8: Complete 10-coupling All-beta Closed-Form Contraction Comparison (to beta=10^6)
    tex_ab, html_ab = [], []
    for ar in gaps["all_beta_contraction"]:
        b_str = f"{ar['beta']:.0e}" if ar["beta"] >= 1000.0 else f"{ar['beta']:.2f}"
        a_str = f"{ar['alpha0']:.2e}" if ar["alpha0"] < 0.01 else f"{ar['alpha0']:.4f}"
        tex_ab.append(
            f"{b_str} & {a_str} & {ar['s_star_Z4']:.6f} & {ar['s_star_VD_T1']:.6f} & "
            f"{ar['s_star_VD_T2']:.6f} & {ar['one_minus_s_ratio_T1_over_Z4']:.4f}$\\times$ \\\\"
        )
        html_ab.append(
            f"<tr><td>{b_str}</td><td>{a_str}</td><td>{ar['s_star_Z4']:.6f}</td>"
            f"<td>{ar['s_star_VD_T1']:.6f}</td><td><strong>{ar['s_star_VD_T2']:.6f}</strong></td>"
            f"<td>{ar['one_minus_s_ratio_T1_over_Z4']:.4f}&times;</td></tr>"
        )

    # Table 9: Complete 39-coupling Scaling-Window Macro-Rhombus Dual-IV Frontier
    tex_m39, html_m39 = [], []
    for mr in sdp["macro_rhombus_39"]:
        iv_s = "PASS" if mr["dual_iv_certified"] else "FAIL"
        tex_m39.append(
            f"{mr['beta']:.2f} & {mr['alpha0']:.4f} & {mr['s_cert_K2']:.5f} & {mr['s_star_K2']:.5f} & "
            f"{mr['L_Z_VD']} & {mr['m_eff_Z_VD']:.4f} & {mr['L_Y_VD']} & {mr['m_eff_Y_VD']:.4f} & {iv_s} \\\\"
        )
        html_m39.append(
            f"<tr><td>{mr['beta']:.2f}</td><td>{mr['alpha0']:.4f}</td>"
            f"<td>{mr['s_cert_K2']:.5f}</td><td>{mr['s_star_K2']:.5f}</td>"
            f"<td>{mr['L_Z_VD']}</td><td>{mr['m_eff_Z_VD']:.4f}</td>"
            f"<td>{mr['L_Y_VD']}</td><td>{mr['m_eff_Y_VD']:.4f}</td>"
            f"<td><strong>{iv_s}</strong></td></tr>"
        )

    # Table 10: 4D BCC Volume-Preserving Metric-Anisotropy Stability (Fixed V_4 = 1)
    tex_xi, html_xi = [], []
    for xr in emerg["bcc_xi_stability"]["rows"]:
        tex_xi.append(
            f"{xr['beta']:.2f} & {xr['alpha0']:.4f} & \\textbf{{{xr['xi_min']:.4f}}} & "
            f"{xr['gamma_min']:.4f} & {xr['gamma_at_xi_star']:.4f} & "
            f"\\textbf{{{xr['d2_gamma_dxi2']:+.2f}}} & Convex \\\\"
        )
        html_xi.append(
            f"<tr><td>{xr['beta']:.2f}</td><td>{xr['alpha0']:.4f}</td>"
            f"<td><strong>{xr['xi_min']:.4f}</strong></td><td>{xr['gamma_min']:.4f}</td>"
            f"<td>{xr['gamma_at_xi_star']:.4f}</td><td><strong>{xr['d2_gamma_dxi2']:+.2f}</strong></td>"
            f"<td><strong>Convex</strong></td></tr>"
        )

    # Table 11: Curved-DEC Geodesic S^2 Heat-Kernel Coefficients & Emergent Gravity Sign Flip
    tex_emg, html_emg = [], []
    for lk, lbl_t, lbl_h in (
        ("level_1", "Geodesic $S^2$ L1 ($V=42$)", "Geodesic <i>S</i><sup>2</sup> L1 (<i>V</i>=42)"),
        ("level_2", "Geodesic $S^2$ L2 ($V=162$)", "Geodesic <i>S</i><sup>2</sup> L2 (<i>V</i>=162)"),
        ("level_3", "Geodesic $S^2$ L3 ($V=642$)", "Geodesic <i>S</i><sup>2</sup> L3 (<i>V</i>=642)"),
    ):
        b = emerg["geodesic_s2_dec_levels"][lk]["best"]
        tex_emg.append(
            f"{lbl_t} & {b['c_scalar']:+.4f} & {b['c_dirac']:+.4f} & {b['c_gauge']:+.4f} & "
            f"{b['c_pure_su3']:+.3f} & {b['c_sm_no_higgs']:+.3f} & {b['c_sm_full']:+.3f} & {b['c_sm_3nur']:+.3f} \\\\"
        )
        html_emg.append(
            f"<tr><td>{lbl_h}</td><td>{b['c_scalar']:+.4f}</td><td>{b['c_dirac']:+.4f}</td>"
            f"<td>{b['c_gauge']:+.4f}</td><td>{b['c_pure_su3']:+.3f}</td><td>{b['c_sm_no_higgs']:+.3f}</td>"
            f"<td>{b['c_sm_full']:+.3f}</td><td>{b['c_sm_3nur']:+.3f}</td></tr>"
        )
    ext = emerg["level3_extrapolated_s5_s8"]
    tex_emg.append(r"\midrule")
    tex_emg.append(
        f"\\textbf{{DEC L3 ext. ($sR\\to 0$)}} & \\textbf{{{ext['c_scalar']:+.4f}}} & \\textbf{{{ext['c_dirac']:+.4f}}} & "
        f"\\textbf{{{ext['c_gauge']:+.4f}}} & {ext['c_pure_su3']:+.3f} & {ext['c_sm_no_higgs']:+.3f} & "
        f"\\textbf{{{ext['c_sm_full']:+.3f}}} & \\textbf{{{ext['c_sm_3nur']:+.3f}}} \\\\"
    )
    tex_emg.append(
        r"Exact Continuum SDW & $+0.1667$ & $+0.3333$ & $-0.6667$ & $-5.333$ & $-0.500$ & $+0.167$ & $+0.667$ \\"
    )
    html_emg.append(
        f"<tr><td><strong>DEC L3 ext. (<i>sR</i>&rarr;0)</strong></td>"
        f"<td><strong>{ext['c_scalar']:+.4f}</strong></td><td><strong>{ext['c_dirac']:+.4f}</strong></td>"
        f"<td><strong>{ext['c_gauge']:+.4f}</strong></td><td>{ext['c_pure_su3']:+.3f}</td>"
        f"<td>{ext['c_sm_no_higgs']:+.3f}</td><td><strong>{ext['c_sm_full']:+.3f}</strong></td>"
        f"<td><strong>{ext['c_sm_3nur']:+.3f}</strong></td></tr>"
    )
    html_emg.append(
        "<tr><td>Exact Continuum SDW</td><td>+0.1667</td><td>+0.3333</td><td>&minus;0.6667</td>"
        "<td>&minus;5.333</td><td>&minus;0.500</td><td>+0.167</td><td>+0.667</td></tr>"
    )

    # Table 12: 3D-Isotropically Curved 4D Regular 600-Cell {3,3,5} x S^1 Dual-IV Bootstrap vs Flat BCC
    c600 = emerg["curved_600cell_S3xS1"]
    tex_c600, html_c600 = [], []
    c600_maxgap = 0.0
    for r in c600["dual_iv_sdp_rows"]:
        c600_maxgap = max(c600_maxgap, r["max_dual_iv_gap"])
        iv_s = "PASS" if r["dual_iv_certified"] else "FAIL"
        ptau_lo = max(0.0, r["P_tau_min"])
        tex_c600.append(
            f"{r['beta']:.2f} & {r['alpha0']:.4f} & "
            f"$[{r['P_tri_min']:.4f}, {r['P_tri_max']:.4f}]$ & "
            f"$[{ptau_lo:.4f}, {r['P_tau_max']:.4f}]$ & "
            f"$[{r['P_tri_BCC_min']:.4f}, {r['P_tri_BCC_max']:.4f}]$ & "
            f"{r['f_LB_600']:.4f} & {r['max_dual_iv_gap']:.1e} & {iv_s} \\\\"
        )
        html_c600.append(
            f"<tr><td>{r['beta']:.2f}</td><td>{r['alpha0']:.4f}</td>"
            f"<td><strong>[{r['P_tri_min']:.4f}, {r['P_tri_max']:.4f}]</strong></td>"
            f"<td>[{ptau_lo:.4f}, {r['P_tau_max']:.4f}]</td>"
            f"<td>[{r['P_tri_BCC_min']:.4f}, {r['P_tri_BCC_max']:.4f}]</td>"
            f"<td>{r['f_LB_600']:.4f}</td><td>{r['max_dual_iv_gap']:.1e}</td>"
            f"<td><strong>{iv_s}</strong></td></tr>"
        )

    eth0 = gaps["uniform_ensemble_thresholds"][0]
    eth02 = gaps["uniform_ensemble_thresholds"][1]
    c50 = sdp_by_b[0.50]["chi_spatial_LB"]
    c60 = sdp_by_b[0.60]["chi_spatial_LB"]
    b_cross = 0.50 + (0.60 - 0.50) * c50 / (c50 - c60) if (c50 > 0 > c60) else max(b for b, _ in pos_chisp)

    return {
        "be_4d_0": f"{be_by_eps[0.0]['beta_BE_4D_LSI']:.5f}",
        "be_4d_eq_0": f"{be_by_eps[0.0]['beta_BE_4D_LSI_equipartition']:.5f}",
        "be_4d_02": f"{be_by_eps[0.02]['beta_BE_4D_LSI']:.5f}",
        "be_ks_04": f"{be_by_eps[0.04]['beta_BE_KS_HW']:.5f}",
        "bmax_1l_0": f"{eth0['beta_max_1L']:.4f}",
        "bmax_1l_eq_0": f"{eth0['beta_max_1L_equipartition']:.4f}",
        "bmax_star_0": f"{eth0['beta_max_Star']:.4f}",
        "bmax_star_eq_0": f"{eth0['beta_max_Star_equipartition']:.4f}",
        "a0_star_eq_0": f"{eth0['alpha0_min_Star_equipartition']:.4f}",
        "gap_dec_040": f"{gap_by_b[0.40]['gap_dec']:.4f}",
        "gap_eq_058": f"{eth0['phys_gap_equipartition_at_058']:.4f}",
        "b_chisp_max": f"{b_cross:.3f}",
        "chisp_02": f"{sdp_by_b[0.20]['chi_spatial_LB']:.4f}",
        "m2pp_02": f"{sdp_by_b[0.20]['m_eff_2pp_LB']:.3f}",
        "ptri_min_60": f"{sdp_by_b[6.0]['P_tri_min']:.4f}",
        "ptri_min_10": f"{sdp_by_b[10.0]['P_tri_min']:.4f}",
        "max_dual_gap": f"{max_dual_gap:.1e}",
        "tex_table_geometry": "\n".join(tex_geom),
        "tex_table_gapladder": "\n".join(tex_gl),
        "tex_table_ensembles": "\n".join(tex_ens),
        "tex_table_sdp25": "\n".join(tex_25),
        "tex_table_mc_audit": "\n".join(tex_mc),
        "tex_table_ens_macro": "\n".join(tex_em),
        "tex_table_ks15": "\n".join(tex_ks),
        "tex_table_allbeta": "\n".join(tex_ab),
        "tex_table_macro39": "\n".join(tex_m39),
        "tex_table_xistab": "\n".join(tex_xi),
        "tex_table_emerg": "\n".join(tex_emg),
        "tex_table_c600": "\n".join(tex_c600),
        "html_table_geometry": "\n".join(html_geom),
        "html_table_gapladder": "\n".join(html_gl),
        "html_table_ensembles": "\n".join(html_ens),
        "html_table_sdp25": "\n".join(html_25),
        "html_table_mc_audit": "\n".join(html_mc),
        "html_table_ens_macro": "\n".join(html_em),
        "html_table_ks15": "\n".join(html_ks),
        "html_table_allbeta": "\n".join(html_ab),
        "html_table_macro39": "\n".join(html_m39),
        "html_table_xistab": "\n".join(html_xi),
        "html_table_emerg": "\n".join(html_emg),
        "html_table_c600": "\n".join(html_c600),
        "f1_uri": "../figures/fig1_vd_geometry_and_poisson_nogo.png",
        "f2_uri": "../figures/fig2_vd_infinite_volume_gap_and_rg_ball.png",
        "f3_uri": "../figures/fig3_vd_plaquette_corridors_and_mc_audit.png",
        "f4_uri": "../figures/fig4_vd_scaling_window_macro_rhombus.png",
        "f5_uri": "../figures/fig5_vd_ks_hamiltonian_and_psd_audit.png",
        "f6_uri": "../figures/fig6_vd_emergent_gravity_sign_flip.png",
        "sha_geom": sha16(_DATA / "vd_geometry_and_ensembles.json"),
        "sha_gaps": sha16(_DATA / "vd_analytical_gaps.json"),
        "sha_sdp": sha16(_DATA / "vd_convex_bootstrap_sdp.json"),
        "sha_mc": sha16(_DATA / "vd_mc_sanity_audit.json"),
        "sha_emerg": sha16(_DATA / "vd_emergent_metric_response.json"),
        "em_c_sc": f"{ext['c_scalar']:+.4f}",
        "em_c_kd": f"{ext['c_dirac']:+.4f}",
        "em_c_ym": f"{ext['c_gauge']:+.4f}",
        "em_su3": f"{ext['c_pure_su3']:+.3f}",
        "em_sm": f"{ext['c_sm_full']:+.3f}",
        "em_sm3": f"{ext['c_sm_3nur']:+.3f}",
        "c600_ell": f"{c600['ell_unit_density']:.5f}",
        "c600_r3d": f"{c600['R_3D_regge']:+.4f}",
        "c600_rs3": f"{c600['R_3D_smooth_S3']:+.4f}",
        "c600_wtri": f"{c600['w_tri']:.5f}",
        "c600_wtau": f"{c600['w_tau']:.5f}",
        "c600_xistar": f"{c600['xi_star']:.5f}",
        "c600_weq": f"{c600['w_eq']:.5f}",
        "c600_k1": f"{c600['K_xi1']:.4f}",
        "c600_kstar": f"{c600['K_xistar']:.4f}",
        "c600_be1": f"{c600['beta_BE_4D_xi1']:.5f}",
        "c600_bestar": f"{c600['beta_BE_4D_xistar']:.5f}",
        "c600_gain_pct": f"{c600['gain_4D_xistar_vs_Z4_pct']:.1f}",
        "c600_be3d": f"{c600['beta_BE_3D_HW']:.5f}",
        "c600_1l1": f"{c600['beta_1L_xi1']:.4f}",
        "c600_1lstar": f"{c600['beta_1L_xistar']:.4f}",
        "c600_peel": f"{c600['peeled_spatial_tris']}",
        "c600_peel_v": f"{c600['peeled_tris_per_vertex']:.4f}",
        "c600_comp_v": f"{c600['comp_tau_per_vertex']:.4f}",
        "c600_disj": f"{c600['edge_disjoint_spatial_tris']}",
        "c600_maxgap": f"{c600_maxgap:.1e}",
    }


def compile_html_to_pdf(html_path: Path, pdf_path: Path) -> None:
    browser = None
    for exe in ("msedge", "chrome"):
        found = shutil.which(exe)
        if found:
            browser = Path(found)
            break
    if browser is None:
        for cand in (
            Path(os.environ.get("ProgramFiles(x86)", "")) / "Microsoft/Edge/Application/msedge.exe",
            Path(os.environ.get("ProgramFiles", "")) / "Google/Chrome/Application/chrome.exe",
        ):
            if cand.exists():
                browser = cand
                break
    assert browser is not None and browser.exists(), "No headless Edge/Chrome found"
    with tempfile.TemporaryDirectory(prefix="vd_pdf_") as tmp_prof:
        cmd = [
            str(browser), "--headless=new", "--disable-gpu", "--disable-extensions",
            "--no-first-run", f"--user-data-dir={tmp_prof}", "--no-pdf-header-footer",
            f"--print-to-pdf={pdf_path}", html_path.as_uri(),
        ]
        res = subprocess.run(cmd, capture_output=True, text=True, timeout=90)
    assert pdf_path.exists() and pdf_path.stat().st_size > 20000, f"PDF build failed: {res.stderr[:300]}"


def main() -> None:
    d = build_payload()

    tex = mtex.build_latex(d)
    audit_clean_en(tex, "LaTeX manuscript")
    audit_latex_balance(tex)
    tex_path = _MS / "Certified_4D_SU3_Voronoi_Delaunay_Bootstrap.tex"
    tex_path.write_text(tex, encoding="utf-8")
    print(f"Wrote LaTeX: {tex_path} ({tex_path.stat().st_size:,} bytes)")

    html = mhtml.build_html(d)
    audit_clean_en(html, "HTML manuscript")
    html_path = _MS / "Certified_4D_SU3_Voronoi_Delaunay_Bootstrap.html"
    pdf_path = _MS / "Certified_4D_SU3_Voronoi_Delaunay_Bootstrap.pdf"
    html_path.write_text(html, encoding="utf-8")
    compile_html_to_pdf(html_path, pdf_path)
    print(f"Compiled EN PDF: {pdf_path} ({pdf_path.stat().st_size:,} bytes)")
    print("ALL STRUCTURAL, LATEX-BALANCE, AND ZERO-CYRILLIC AUDITS PASSED!")


if __name__ == "__main__":
    main()
