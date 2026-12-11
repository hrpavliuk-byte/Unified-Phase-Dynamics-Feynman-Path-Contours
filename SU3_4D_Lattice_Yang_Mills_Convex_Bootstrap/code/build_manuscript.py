#!/usr/bin/env python3
"""
Programmatic Manuscript Builder for:
  "Machine-Verifiable Non-Perturbative Convex Bootstrap and Infinite-Volume Spectral Gap
   Certification for Four-Dimensional SU(3) Lattice Yang-Mills Theory"

Generates:
  1. manuscript/Certified_4D_SU3_Convex_Bootstrap.tex  (arXiv / PRD / JHEP / CMP LaTeX)
  2. manuscript/Certified_4D_SU3_Convex_Bootstrap.html -> .pdf (print-ready PDF via headless Edge/Chrome)

Integrates all 9 certified zero-Monte-Carlo datasets with dual (beta, alpha_0 = 3/(2*pi*beta))
labeling, verifies LaTeX structural balance, and enforces strict zero-jargon and zero-Cyrillic audits.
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
if str(_HERE) not in sys.path:
    sys.path.insert(0, str(_HERE))

import manuscript_tex_en as mtex  # noqa: E402
import manuscript_html_en as mhtml  # noqa: E402


FORBIDDEN_JARGON = [
    "Level-8", "Level-9", "Level-10", "Level-11", "Level-12", "Level-13",
    "L8-G", "Codd", "v_u4", "v_{u4}", "2-nnz",
    "primal X-ray", "39/39 OK", "Wait:",
    "Theorem 10.", "Thm 10.", "Theorems 10.",
    "Theorem 11.", "Thm 11.", "Theorems 11.",
    "Theorem 12.", "Thm 12.", "Theorems 12.",
    "Theorem 13.", "Thm 13.", "Theorems 13.",
]


def alpha0(beta: float) -> float:
    return 3.0 / (2.0 * math.pi * beta)


def fmt_a0(beta: float) -> str:
    a = alpha0(beta)
    if a >= 10.0:
        return f"{a:.2f}"
    if a >= 1.0:
        return f"{a:.3f}"
    return f"{a:.4f}"


def sha16(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()[:16]


def audit_clean_text(text: str, label: str) -> None:
    cyr = re.findall(r"[\u0400-\u04FF]+", text)
    assert not cyr, f"Cyrillic detected in {label}: {cyr[:5]}"
    for bad in FORBIDDEN_JARGON:
        assert bad not in text, f"Forbidden internal label '{bad}' found in {label}!"
    if "HTML" in label:
        assert "&Big" not in text, f"Invalid HTML entity '&Big...' found in {label}!"
        assert "&#8492;" not in text, f"Deprecated script-B entity found in {label}!"


def audit_latex_balance(tex: str) -> None:
    opens = tex.count("{")
    closes = tex.count("}")
    assert opens == closes, f"Unbalanced braces in LaTeX: {opens} opens vs {closes} closes!"
    begins = re.findall(r"\\begin\{([^}]+)\}", tex)
    ends = re.findall(r"\\end\{([^}]+)\}", tex)
    assert len(begins) == len(ends), f"Unbalanced begin/end count: {len(begins)} vs {len(ends)}"
    stack: List[str] = []
    for m in re.finditer(r"\\(begin|end)\{([^}]+)\}", tex):
        kind, env = m.group(1), m.group(2)
        if kind == "begin":
            stack.append(env)
        else:
            assert stack and stack[-1] == env, f"Mismatched environment \\end{{{env}}} (stack={stack[-3:]})"
            stack.pop()
    assert not stack, f"Unclosed LaTeX environments: {stack}"


def _fmt_pos_tex(val: float, fmt: str = ".4f", zero_str: str = "--") -> str:
    return f"{val:{fmt}}" if val > 1e-6 else zero_str


def _fmt_pos_html(val: float, fmt: str = ".4f", zero_str: str = "&mdash;") -> str:
    return f"{val:{fmt}}" if val > 1e-6 else zero_str


def main() -> None:
    root = _HERE.parent
    data = root / "data"
    figs = root / "figures"
    ms = root / "manuscript"
    ms.mkdir(parents=True, exist_ok=True)

    # Remove any legacy draft filenames so only clean final manuscript files remain
    for old_name in (
        "Certified_4D_SU3_Bootstrap_Level10.tex",
        "Certified_4D_SU3_Bootstrap_Level10.html",
        "Certified_4D_SU3_Bootstrap_Level10.pdf",
    ):
        old_p = ms / old_name
        if old_p.exists():
            old_p.unlink()

    # Prefer the 100%-clean unconstrained 39-beta R_2 refresh if present
    clean_r2_path = data / "bootstrap_psi_4d_su3_level10b_clean_results.json"
    r2_path = clean_r2_path if clean_r2_path.exists() else (data / "bootstrap_psi_4d_su3_level10b_results.json")
    print(f"Using R_2 39-beta dataset: {r2_path.name}")

    macro_path = data / "bootstrap_psi_4d_su3_level11a_results.json"
    glue_path = data / "results_level11b_os2_2pp_v2.json"
    creutz_path = data / "results_level11c_ultimate_creutz.json"
    allb_path = data / "results_level12a_all_beta_theorem.json"
    vstar_path = data / "results_level12b_rg_dobrushin_ball.json"
    bridge_path = data / "results_level12c_rg_bridge.json"
    ks_path = data / "results_level13a_hamiltonian_ks.json"
    dec_path = data / "results_level13b_checkerboard_decimation.json"

    r2_doc = json.loads(r2_path.read_text(encoding="utf-8-sig"))
    macro_doc = json.loads(macro_path.read_text(encoding="utf-8-sig"))
    glue_doc = json.loads(glue_path.read_text(encoding="utf-8-sig"))
    creutz_doc = json.loads(creutz_path.read_text(encoding="utf-8-sig"))
    vstar_doc = json.loads(vstar_path.read_text(encoding="utf-8-sig"))
    ks_doc = json.loads(ks_path.read_text(encoding="utf-8-sig"))
    dec_doc = json.loads(dec_path.read_text(encoding="utf-8-sig"))

    r2_rows = r2_doc["rows"]
    r2_map = {round(float(r["beta"]), 4): r for r in r2_rows}
    macro_map = {round(float(r["beta"]), 4): r for r in macro_doc["rows"]}
    creutz_rows = sorted(creutz_doc["rows"], key=lambda r: float(r["beta"]))
    glue_rows = sorted(glue_doc["rows"], key=lambda r: float(r["beta"]))

    worst_eig = min(float(r["min_eig"]) for r in r2_rows)
    c02_row = next(r for r in creutz_rows if abs(float(r["beta"]) - 0.20) < 1e-6)
    r60 = r2_map[6.0]

    # ---- Table 1: 9-Point R_4 Creutz Band (dual beta, alpha_0) ----
    tex_creutz_lines: List[str] = []
    html_creutz_lines: List[str] = []
    for r in creutz_rows:
        b = float(r["beta"])
        a0s = fmt_a0(b)
        chi = float(r["chi_22_LB"])
        chi_sc = -math.log(b / 18.0 + b * b / 216.0)
        mark_tex = f"\\textbf{{${chi:+.4f}$}}" if chi > 0 else f"${chi:+.4f}$"
        tex_creutz_lines.append(
            f"{b:4.2f} & {a0s} & {r['P_max']:.5f} & {r['W12_min']:.4e} & {r['W22_max']:.4e} & "
            f"{r['R6_ub']:5.1f} & {mark_tex} & {chi_sc:.4f} & ${r['min_eig']:.2e}$ \\\\"
        )
        cls = ' class="pos"' if chi > 0 else ""
        html_creutz_lines.append(
            f"<tr><td><b>{b:.2f}</b></td><td>{a0s}</td><td>{r['P_max']:.5f}</td><td>{r['W12_min']:.4e}</td>"
            f"<td>{r['W22_max']:.4e}</td><td>{r['R6_ub']:.1f}</td>"
            f"<td{cls}>{chi:+.4f}</td><td>{chi_sc:.4f}</td><td>{r['min_eig']:.2e}</td></tr>"
        )

    # ---- Table 2: Zero-VEV 2++ & 1+- Glueballs (dual beta, alpha_0) ----
    tex_glue_lines: List[str] = []
    html_glue_lines: List[str] = []
    for r in glue_rows:
        b = float(r["beta"])
        a0s = fmt_a0(b)
        m2pp_02 = float(r["a_m_eff_2pp_02_LB"])
        m2pp_01 = float(r["a_m_eff_2pp_01_LB"])
        m1pm_02 = float(r["a_m_eff_1pm_02_LB"])
        m2_02_t = f"\\textbf{{{m2pp_02:.4f}}}" if m2pp_02 > 1e-6 else "--"
        m2_01_t = f"{m2pp_01:.4f}" if m2pp_01 > 1e-6 else "--"
        m1_02_t = f"\\textbf{{{m1pm_02:.4f}}}" if m1pm_02 > 1e-6 else "--"
        tex_glue_lines.append(
            f"{b:4.2f} & {a0s} & {r['C2pp_0_LB']:.5f} & {m2_02_t} & {m2_01_t} & "
            f"{r['C1pm_0_LB']:.5f} & {m1_02_t} & ${r['min_eig']:.2e}$ \\\\"
        )
        c2 = ' class="pos"' if m2pp_02 > 1e-6 else ""
        c1 = ' class="pos"' if m1pm_02 > 1e-6 else ""
        html_glue_lines.append(
            f"<tr><td><b>{b:.2f}</b></td><td>{a0s}</td><td>{r['C2pp_0_LB']:.5f}</td>"
            f"<td{c2}>{_fmt_pos_html(m2pp_02)}</td><td>{_fmt_pos_html(m2pp_01)}</td>"
            f"<td>{r['C1pm_0_LB']:.5f}</td><td{c1}>{_fmt_pos_html(m1pm_02)}</td>"
            f"<td>{r['min_eig']:.2e}</td></tr>"
        )

    # ---- Table 3: Four-Tier Infinite-Volume Gap V_* & RG Ball D_DS ----
    vstar_select = {0.10, 0.20, 0.30, 0.35, 0.37, 0.44, 0.48, 0.50, 0.54, 0.56, 0.57, 0.58}
    tex_vstar_lines: List[str] = []
    html_vstar_lines: List[str] = []
    for r in vstar_doc["wilson_and_rg_ball"]:
        b = round(float(r["beta"]), 4)
        if b not in vstar_select:
            continue
        a0s = fmt_a0(b)
        g1 = float(r["gap_1link"])
        gp1 = float(r["gap_1plaq"])
        gp2 = float(r["gap_2plaq"])
        gs = float(r["gap_star"])
        rs = float(r["row_star"])
        es = float(r["eps_RG_max_star"])
        eb = float(r["eps_RG_max_best"])
        gs_t = f"\\textbf{{{gs:.4f}}}" if gs > 0 else "--"
        tex_vstar_lines.append(
            f"{b:4.2f} & {a0s} & {_fmt_pos_tex(g1)} & {_fmt_pos_tex(gp1)} & {_fmt_pos_tex(gp2)} & "
            f"{rs:.4f} & {gs_t} & {es:.5f} & {eb:.5f} \\\\"
        )
        cls = ' class="pos"' if gs > 0 else ""
        html_vstar_lines.append(
            f"<tr><td><b>{b:.2f}</b></td><td>{a0s}</td><td>{_fmt_pos_html(g1)}</td>"
            f"<td>{_fmt_pos_html(gp1)}</td><td>{_fmt_pos_html(gp2)}</td><td>{rs:.4f}</td>"
            f"<td{cls}>{_fmt_pos_html(gs)}</td><td>{es:.5f}</td><td>{eb:.5f}</td></tr>"
        )

    # ---- Table 4: Canonical Improved Lattice-QCD Actions in D_DS ----
    pretty_act_tex = {
        "Symanzik_tree": "Symanzik (tree)",
        "Iwasaki_RG": "Iwasaki RG",
        "DBW2_RG": "DBW2 RG",
        "Luescher_Weisz_1loop": r"L\"uscher--Weisz (1-loop)",
    }
    pretty_act_html = {
        "Symanzik_tree": "Symanzik (tree)",
        "Iwasaki_RG": "Iwasaki RG",
        "DBW2_RG": "DBW2 RG",
        "Luescher_Weisz_1loop": "L&uuml;scher&ndash;Weisz (1-loop)",
    }
    imp_by_fam: Dict[str, List[Dict[str, Any]]] = {}
    for r in vstar_doc["improved_actions_in_D_DS"]:
        imp_by_fam.setdefault(r["action_family"], []).append(r)
    tex_imp_lines: List[str] = []
    html_imp_lines: List[str] = []
    for fam in ("Symanzik_tree", "Iwasaki_RG", "DBW2_RG", "Luescher_Weisz_1loop"):
        flist = sorted(imp_by_fam[fam], key=lambda x: float(x["beta"]))
        # Show strongest (beta=0.05) and highest certified beta for each action family
        chosen = [flist[0], flist[-1]]
        for r in chosen:
            b = float(r["beta"])
            a0s = fmt_a0(b)
            tex_imp_lines.append(
                f"{pretty_act_tex[fam]} & {b:4.2f} & {a0s} & ${r['c_rect']:+.5f}$ & {r['K_eff']:.3f} & "
                f"{r['row_sum']:.4f} & \\textbf{{{r['a_Delta_TRUE_LB']:.4f}}} & {r['eps_RG_max']:.4f} \\\\"
            )
            html_imp_lines.append(
                f"<tr><td>{pretty_act_html[fam]}</td><td>{b:.2f}</td><td>{a0s}</td>"
                f"<td>{r['c_rect']:+.5f}</td><td>{r['K_eff']:.3f}</td><td>{r['row_sum']:.4f}</td>"
                f"<td class=\"pos\">{r['a_Delta_TRUE_LB']:.4f}</td><td>{r['eps_RG_max']:.4f}</td></tr>"
            )

    # ---- Table 5: Non-Balaban Kogut-Susskind & Checkerboard Decimation ----
    ks_select = {0.10, 0.20, 0.30, 0.40, 0.50, 1.00, 1.40, 1.49, 2.00, 4.00, 6.00, 10.00}
    dec_map = {round(float(r["beta"]), 4): float(r["a_Delta_TRUE_dec_LB"]) for r in dec_doc["decimated_2component_rows"]}
    tex_nb_lines: List[str] = []
    html_nb_lines: List[str] = []
    for r in ks_doc["rows"]:
        b = round(float(r["beta"]), 4)
        if b not in ks_select:
            continue
        a0s = fmt_a0(b)
        be = float(r["a_Delta_BE_HW_LB"])
        dff = float(r["a_Delta_DFF_full_KS_LB"])
        dec_g = dec_map.get(b, 0.0)
        be_t = f"\\textbf{{{be:.4f}}}" if be > 1e-6 else "--"
        dff_t = f"{dff:.3f}" if dff > 1e-6 else "--"
        dec_t = f"\\textbf{{{dec_g:.4f}}}" if dec_g > 1e-6 else "--"
        tex_nb_lines.append(
            f"{b:5.2f} & {a0s} & {r['e0_KS_LB']:.4f} & {r['e0_KS_UB']:.4f} & "
            f"{r['P_KS_LB']:.4f} & {r['P_KS_UB']:.4f} & {be_t} & {dff_t} & {dec_t} \\\\"
        )
        c_be = ' class="pos"' if be > 1e-6 else ""
        c_dec = ' class="pos"' if dec_g > 1e-6 else ""
        html_nb_lines.append(
            f"<tr><td><b>{b:.2f}</b></td><td>{a0s}</td><td>{r['e0_KS_LB']:.4f}</td><td>{r['e0_KS_UB']:.4f}</td>"
            f"<td>{r['P_KS_LB']:.4f}</td><td>{r['P_KS_UB']:.4f}</td>"
            f"<td{c_be}>{_fmt_pos_html(be)}</td><td>{_fmt_pos_html(dff, '.3f')}</td>"
            f"<td{c_dec}>{_fmt_pos_html(dec_g)}</td></tr>"
        )

    # ---- Table 6: Complete 39-Coupling Master Table (dual beta, alpha_0 + clean macro-plaquette) ----
    tex_39_lines: List[str] = []
    html_39_lines: List[str] = []
    for r in r2_rows:
        b = round(float(r["beta"]), 4)
        a0s = fmt_a0(b)
        mr = macro_map[b]
        lz = int(mr["L_min_Z"])
        mz = float(mr["a_m_eff_L_Z_LB"])
        ly = int(mr["L_min_Codd"])
        my = float(mr["a_m_eff_L_Codd_LB"])
        tex_39_lines.append(
            f"{b:5.2f} & {a0s} & [{r['P_min']:.5f},\\,{r['P_max']:.5f}] & {r['exact_P_ref']:.5f} & "
            f"{r['R4_ub']:6.1f} & {r['W22_max']:.3e} & {r['sigma_2x2_LB']:.4f} & "
            f"{r['sigma_4x4_LB']:.4f} & {lz} & {mz:.3f} & {ly} & {my:.3f} \\\\"
        )
        html_39_lines.append(
            f"<tr><td><b>{b:.2f}</b></td><td>{a0s}</td><td>[{r['P_min']:.5f}, {r['P_max']:.5f}]</td>"
            f"<td>{r['exact_P_ref']:.5f}</td><td>{r['R4_ub']:.1f}</td><td>{r['W22_max']:.3e}</td>"
            f"<td>{r['sigma_2x2_LB']:.4f}</td><td>{r['sigma_4x4_LB']:.4f}</td>"
            f"<td>{lz}</td><td class=\"pos\">{mz:.3f}</td><td>{ly}</td><td class=\"pos\">{my:.3f}</td></tr>"
        )

    payload: Dict[str, Any] = {
        "worst_eig": worst_eig,
        "c02_chi": float(c02_row["chi_22_LB"]),
        "w22_60": float(r60["W22_max"]),
        "tex_table_creutz": "\n".join(tex_creutz_lines),
        "tex_table_glueballs": "\n".join(tex_glue_lines),
        "tex_table_vstar": "\n".join(tex_vstar_lines),
        "tex_table_improved": "\n".join(tex_imp_lines),
        "tex_table_nonbalaban": "\n".join(tex_nb_lines),
        "tex_table_full39": "\n".join(tex_39_lines),
        "html_table_creutz": "\n".join(html_creutz_lines),
        "html_table_glueballs": "\n".join(html_glue_lines),
        "html_table_vstar": "\n".join(html_vstar_lines),
        "html_table_improved": "\n".join(html_imp_lines),
        "html_table_nonbalaban": "\n".join(html_nb_lines),
        "html_table_full39": "\n".join(html_39_lines),
        "f1_uri": "../figures/fig1_plaquette_and_string_tensions.png",
        "f2_uri": "../figures/fig2_creutz_pure_area_law.png",
        "f3_uri": "../figures/fig3_macro_plaquette_and_all_beta.png",
        "f4_uri": "../figures/fig4_glueball_spin2_and_pseudovector.png",
        "f5_uri": "../figures/fig5_true_infinite_volume_gap_and_rg_ball.png",
        "f6_uri": "../figures/fig6_rg_bridge_mk_tomboulis.png",
        "f7_uri": "../figures/fig7_non_balaban_hamiltonian_and_decimation.png",
        "shas": {
            "r2": sha16(r2_path),
            "macro": sha16(macro_path),
            "glue": sha16(glue_path),
            "creutz": sha16(creutz_path),
            "allb": sha16(allb_path),
            "vstar": sha16(vstar_path),
            "bridge": sha16(bridge_path),
            "ks": sha16(ks_path),
            "dec": sha16(dec_path),
        },
    }

    tex = mtex.build_latex(payload)
    audit_clean_text(tex, "LaTeX manuscript")
    audit_latex_balance(tex)
    tex_path = ms / "Certified_4D_SU3_Convex_Bootstrap.tex"
    tex_path.write_text(tex, encoding="utf-8")
    print(f"Wrote LaTeX: {tex_path} ({tex_path.stat().st_size:,} bytes, {len(tex.splitlines())} lines)")

    html = mhtml.build_html(payload)
    audit_clean_text(html, "HTML manuscript")
    html_path = ms / "Certified_4D_SU3_Convex_Bootstrap.html"
    pdf_path = ms / "Certified_4D_SU3_Convex_Bootstrap.pdf"
    html_path.write_text(html, encoding="utf-8")
    print(f"Wrote HTML:  {html_path} ({html_path.stat().st_size:,} bytes)")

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
    assert browser is not None and browser.exists(), "No headless Edge/Chrome found for PDF rendering"
    with tempfile.TemporaryDirectory(prefix="su3_pdf_") as tmp_prof:
        cmd = [
            str(browser),
            "--headless=new",
            "--disable-gpu",
            "--disable-extensions",
            "--no-first-run",
            f"--user-data-dir={tmp_prof}",
            "--no-pdf-header-footer",
            f"--print-to-pdf={pdf_path}",
            html_path.as_uri(),
        ]
        res = subprocess.run(cmd, capture_output=True, text=True, timeout=90)
    assert pdf_path.exists() and pdf_path.stat().st_size > 20000, f"PDF build failed: {res.stderr[:300]}"
    print(f"Compiled PDF: {pdf_path} ({pdf_path.stat().st_size:,} bytes)")
    print("ALL STRUCTURAL, ZERO-JARGON, AND ZERO-CYRILLIC AUDITS PASSED!")


if __name__ == "__main__":
    main()
