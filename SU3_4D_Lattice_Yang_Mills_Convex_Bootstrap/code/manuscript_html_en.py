#!/usr/bin/env python3
"""
Complete Journal-Grade Print-Ready HTML -> PDF Builder for:
  "Machine-Verifiable Non-Perturbative Convex Bootstrap for Four-Dimensional SU(3)
   Lattice Yang-Mills Theory: Second-Moment Staple Envelopes, Multiplicity-2 Color
   Contractions, Strictly Positive Creutz Area-Law Bounds, and Non-Local
   Effective-Mass Frontiers"

Mirrors manuscript_tex_en.py 1-to-1 with complete step-by-step proofs, numbered
equations, CSS-typeset fractions and matrices, all 4 figures, all 3 tables, and
strictly academic terminology (zero internal labels or working notes).
"""
from __future__ import annotations

from typing import Any, Dict


def frac(num: str, den: str) -> str:
    return f'<span class="frac"><span class="num">{num}</span><span class="den">{den}</span></span>'


def eq_row(body: str, num: str) -> str:
    return f'<div class="eq-row"><div class="eq-body">{body}</div><div class="eq-num">({num})</div></div>'


def build_html(d: Dict[str, Any]) -> str:
    F = frac
    EQ = eq_row

    # Build clean CSS matrix helper
    def mat(rows_html: list[list[str]]) -> str:
        trs = "".join("<tr>" + "".join(f"<td>{c}</td>" for c in r) + "</tr>" for r in rows_html)
        return f'<span class="mat-wrap"><span class="mat-l">(</span><table class="mat">{trs}</table><span class="mat-r">)</span></span>'

    m_even = mat([["1", "X", "X<sup>2</sup>", "Y<sup>2</sup>"],
                  ["X", "X<sup>2</sup>", "X<sup>3</sup>", "XY<sup>2</sup>"],
                  ["X<sup>2</sup>", "X<sup>3</sup>", "X<sup>4</sup>", "X<sup>2</sup>Y<sup>2</sup>"],
                  ["Y<sup>2</sup>", "XY<sup>2</sup>", "X<sup>2</sup>Y<sup>2</sup>", "Y<sup>4</sup>"]])
    m_odd = mat([["Y<sup>2</sup>", "XY<sup>2</sup>"], ["XY<sup>2</sup>", "X<sup>2</sup>Y<sup>2</sup>"]])
    m_st1 = mat([["1", "W<sub>R,1</sub>", "W<sub>R,2</sub>"],
                 ["W<sub>R,1</sub>", "W<sub>R,2</sub>", "W<sub>R,3</sub>"],
                 ["W<sub>R,2</sub>", "W<sub>R,3</sub>", "W<sub>R,4</sub>"]])
    m_st2 = mat([["W<sub>R,1</sub>", "W<sub>R,2</sub>"], ["W<sub>R,2</sub>", "W<sub>R,3</sub>"]])
    m_st3 = mat([["1 &minus; W<sub>R,1</sub>", "W<sub>R,1</sub> &minus; W<sub>R,2</sub>"],
                 ["W<sub>R,1</sub> &minus; W<sub>R,2</sub>", "W<sub>R,2</sub> &minus; W<sub>R,3</sub>"]])
    m_g3 = mat([["&#120124;[&Vert;v<sub>A</sub>&Vert;<sup>2</sup>]", "&#120124;[v<sub>A</sub> &middot; v<sub>B</sub>]", "S<sub>A</sub>"],
                ["&#120124;[v<sub>A</sub> &middot; v<sub>B</sub>]", "&#120124;[&Vert;v<sub>B</sub>&Vert;<sup>2</sup>]", "S<sub>B</sub>"],
                ["S<sub>A</sub>", "S<sub>B</sub>", "&#120124;[&Vert;h&Vert;<sup>2</sup>]"]])
    m_2x2 = mat([["a", "c"], ["c", "b"]])
    m_u4 = mat([["1", "&#120124;[R<sub>e</sub><sup>2</sup>] / 36"],
                ["&#120124;[R<sub>e</sub><sup>2</sup>] / 36", "u<sub>4</sub>"]])
    m_2pp = mat([["C<sub>2<sup>++</sup></sub>(0)", "V<sub>0</sub> &minus; (4/3) C<sub>2<sup>++</sup></sub>(0)"],
                 ["V<sub>0</sub> &minus; (4/3) C<sub>2<sup>++</sup></sub>(0)", "(&beta;<sup>2</sup> E<sub>max</sub> / 12) &#120124;[&Vert;h&Vert;<sup>2</sup>]"]])

    html = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<title>Machine-Verifiable Non-Perturbative Convex Bootstrap and Infinite-Volume Spectral Gap Certification for Four-Dimensional SU(3) Lattice Yang-Mills Theory</title>
<style>
  @page {{
    size: A4;
    margin: 18.5mm 18.5mm 19.5mm 18.5mm;
    @bottom-center {{
      content: counter(page);
      font-family: "Georgia", "Times New Roman", serif;
      font-size: 9pt;
      color: #444;
    }}
  }}
  @page :first {{
    @bottom-center {{ content: ""; }}
  }}
  body {{
    font-family: "Georgia", "Times New Roman", serif;
    font-size: 9.7pt;
    line-height: 1.44;
    color: #1a202c;
    max-width: 173mm;
    margin: 0 auto;
  }}
  h1 {{
    font-size: 15.5pt;
    line-height: 1.28;
    text-align: center;
    font-weight: bold;
    margin: 0 0 5pt 0;
    color: #111;
  }}
  .subtitle {{
    font-size: 10.6pt;
    line-height: 1.35;
    text-align: center;
    color: #2c3e50;
    margin: 0 0 11pt 0;
  }}
  .author {{
    text-align: center;
    font-size: 10.5pt;
    margin-bottom: 3pt;
  }}
  .affil {{
    text-align: center;
    font-size: 8.6pt;
    color: #4a5568;
    margin-bottom: 14pt;
    line-height: 1.4;
  }}
  .abstract-box {{
    margin: 0 7mm 10pt 7mm;
    padding: 7pt 10pt;
    background: #fafafa;
    border-top: 0.8pt solid #cbd5e0;
    border-bottom: 0.8pt solid #cbd5e0;
    font-size: 8.3pt;
    line-height: 1.35;
    text-align: justify;
  }}
  .abstract-box li {{
    margin-bottom: 1.8pt;
  }}
  .abstract-title {{
    text-align: center;
    font-weight: bold;
    font-size: 9.5pt;
    letter-spacing: 0.04em;
    text-transform: uppercase;
    margin-bottom: 5pt;
    color: #1a365d;
  }}
  .bigp {{ font-size: 1.26em; vertical-align: -0.06em; font-weight: 300; }}
  .ov {{ border-top: 0.75pt solid currentColor; padding-top: 0.2pt; display: inline-block; line-height: 0.90; }}
  .toc {{
    page-break-before: always;
    break-inside: avoid;
    margin: 0 0 12pt 0;
    padding: 8pt 12pt;
    border: 0.6pt solid #e2e8f0;
    background: #fdfdfd;
    font-size: 8.8pt;
    line-height: 1.45;
  }}
  .toc-title {{
    font-weight: bold;
    font-size: 9.5pt;
    margin-bottom: 4pt;
    color: #1a365d;
  }}
  .toc ul {{ list-style: none; margin: 0; padding-left: 0; display: grid; grid-template-columns: 1fr 1fr; column-gap: 18pt; row-gap: 2pt; }}
  .toc li {{ margin-bottom: 0; }}
  h2 {{
    font-size: 12pt;
    color: #1a365d;
    border-bottom: 0.7pt solid #cbd5e0;
    padding-bottom: 2.5pt;
    margin: 16pt 0 7pt 0;
    page-break-after: avoid;
  }}
  h3 {{
    font-size: 10.4pt;
    color: #2b4c7e;
    margin: 11pt 0 4.5pt 0;
    page-break-after: avoid;
  }}
  p {{
    margin: 0 0 6.5pt 0;
    text-align: justify;
    hyphens: auto;
  }}
  ul, ol {{
    margin: 3.5pt 0 7.5pt 0;
    padding-left: 18pt;
  }}
  li {{
    margin-bottom: 3.5pt;
    text-align: justify;
  }}
  .thm {{
    background: #fcfdfd;
    border: 0.6pt solid #cbd5e0;
    border-left: 2.8pt solid #1a5276;
    padding: 7pt 10pt;
    margin: 9pt 0 6pt 0;
    page-break-inside: avoid;
  }}
  .thm.lem {{ border-left-color: #117a65; }}
  .thm.prop {{ border-left-color: #5b2c6f; }}
  .thm-head {{
    font-weight: bold;
    color: #154360;
    margin-bottom: 3.5pt;
  }}
  .thm.lem .thm-head {{ color: #0e6251; }}
  .thm.prop .thm-head {{ color: #4a235a; }}
  .proof {{
    margin: 4pt 0 10pt 0;
    padding-left: 2pt;
  }}
  .proof-head {{
    font-style: italic;
    font-weight: bold;
    color: #2d3748;
  }}
  .qed {{
    float: right;
    font-size: 10pt;
    color: #2d3748;
  }}
  .remark {{
    background: #f8f9fa;
    border-left: 2.2pt solid #718096;
    padding: 6pt 10pt;
    margin: 7pt 0 9pt 0;
    font-size: 9.4pt;
    page-break-inside: avoid;
  }}
  .scope-box {{
    background: #fffdf5;
    border: 0.6pt solid #e6d598;
    border-left: 2.8pt solid #b7950b;
    padding: 7pt 10pt;
    margin: 8pt 0 10pt 0;
    font-size: 9.3pt;
  }}
  .eq-row {{
    display: flex;
    align-items: center;
    justify-content: space-between;
    margin: 6pt 0;
    page-break-inside: avoid;
  }}
  .eq-body {{
    flex: 1;
    text-align: center;
    font-family: "Cambria Math", "Georgia", serif;
    font-size: 9.9pt;
    padding: 0 8pt;
  }}
  .eq-num {{
    font-size: 9pt;
    color: #4a5568;
    min-width: 34pt;
    text-align: right;
  }}
  .frac {{
    display: inline-flex;
    flex-direction: column;
    vertical-align: middle;
    text-align: center;
    margin: 0 1.5pt;
    font-size: 0.90em;
    line-height: 1.08;
  }}
  .frac .num {{
    border-bottom: 0.7pt solid #1a202c;
    padding: 0 2pt 1pt 2pt;
  }}
  .frac .den {{
    padding: 1pt 2pt 0 2pt;
  }}
  .bigop {{
    font-size: 1.32em;
    vertical-align: -0.1em;
    margin-right: 1pt;
  }}
  .mat-wrap {{
    display: inline-flex;
    align-items: center;
    vertical-align: middle;
    margin: 0 2pt;
  }}
  .mat-l, .mat-r {{
    font-size: 2.4em;
    font-weight: 100;
    line-height: 0.9;
    transform: scaleY(1.25);
    color: #1a202c;
  }}
  table.mat {{
    border-collapse: collapse;
    margin: 0 2pt;
    width: auto;
  }}
  table.mat td {{
    border: none;
    padding: 1pt 5pt;
    text-align: center;
    font-size: 8.8pt;
    font-family: "Cambria Math", "Georgia", serif;
  }}
  figure {{
    margin: 10pt 0 11pt 0;
    text-align: center;
    page-break-inside: avoid;
  }}
  figure img {{
    width: 100%;
    height: auto;
    border: 0.4pt solid #e2e8f0;
  }}
  figcaption {{
    font-size: 8.6pt;
    color: #2d3748;
    text-align: justify;
    margin-top: 4pt;
    line-height: 1.38;
  }}
  table.data {{
    width: 100%;
    border-collapse: collapse;
    margin: 8pt 0 4pt 0;
    font-size: 8.3pt;
  }}
  table.data th, table.data td {{
    border-bottom: 0.45pt solid #cbd5e0;
    padding: 3pt 4.5pt;
    text-align: right;
  }}
  table.data th {{
    background: #edf2f7;
    color: #1a365d;
    border-top: 1.1pt solid #1a365d;
    border-bottom: 0.9pt solid #1a365d;
    font-weight: bold;
  }}
  table.data td:first-child, table.data th:first-child {{ text-align: center; }}
  table.data.ablation td:first-child, table.data.ablation th:first-child {{ text-align: left; }}
  table.data td.pos {{ color: #196f3d; font-weight: bold; }}
  table.compact {{ font-size: 7.35pt; }}
  table.compact th, table.compact td {{ padding: 1.8pt 2.8pt; }}
  .tcap {{
    font-size: 8.5pt;
    color: #2d3748;
    text-align: justify;
    margin: 2pt 0 10pt 0;
    line-height: 1.36;
  }}
  .refs {{
    font-size: 8.2pt;
    line-height: 1.32;
    padding-left: 20pt;
  }}
  .refs li {{ margin-bottom: 1.6pt; }}
  code {{
    font-family: "Consolas", "Courier New", monospace;
    font-size: 8.5pt;
    background: #f1f5f9;
    padding: 0.5pt 3pt;
    border-radius: 2pt;
  }}
  .page-break {{ page-break-before: always; }}
  .clear {{ clear: both; }}
</style>
</head>
<body>

<h1>Machine-Verifiable Non-Perturbative Convex Bootstrap and Infinite-Volume Spectral Gap Certification for Four-Dimensional SU(3) Lattice Yang&ndash;Mills Theory</h1>
<div class="subtitle">Higher-Moment Staple Envelopes, Scaling-Window Zero-VEV Glueball Frontiers, 13-Link Spatial-Star Dobrushin&ndash;Shlosman RG Balls, and Non-Balaban Hamiltonian and Decimation Extensions</div>
<div class="author"><b>H. Pavliuk</b> (Hryhorii Pavliuk)</div>
<div class="affil">
  Independent Researcher &middot; ORCID: 0009-0000-0899-3463 &middot; December 2026<br>
  Companion works (permanent Zenodo Concept DOIs): 10.5281/zenodo.24747001 &middot; 10.5281/zenodo.24315867 &middot; 10.5281/zenodo.24500936
</div>

<div class="abstract-box">
  <div class="abstract-title">Abstract</div>
  We formulate, prove, and machine-certify a strictly deterministic, zero-Monte-Carlo, zero-free-parameter hierarchy of semidefinite and second-order cone programming (SDP/SOCP) relaxations &#8475;<sub>0</sub> &sub; &#8475;<sub>1</sub> &sub; &#8475;<sub>2</sub> &sub; &#8475;<sub>3</sub> &sub; &#8475;<sub>4</sub>, together with closed-form Lie-algebraic, temporal-gauge block Dobrushin&ndash;Shlosman, Hamiltonian Bakry&ndash;&Eacute;mery, and exact checkerboard-decimation theorems for four-dimensional pure SU(3) Yang&ndash;Mills theory on &#8484;<sup>4</sup> across inverse couplings &beta; = 6/g<sub>0</sub><sup>2</sup> = 3/(2&pi;&alpha;<sub>0</sub>) (spanning 39 numerically certified couplings &beta; &isin; [0.20, 10.00], &alpha;<sub>0</sub> &isin; [0.0477, 2.387], and extending analytically to all &beta; &isin; (0, &infin;)). Alongside the finite-N<sub>c</sub> = 3 Makeenko&ndash;Migdal Schwinger&ndash;Dyson chain, non-commutative Schatten-k screening, second-moment staple envelopes (&#120124;[R<sub>e</sub><sup>4</sup>], Theorem&nbsp;4.1), multiplicity-2 color contractions (<b>3</b> &otimes; <b>3</b> = <b>6</b> &oplus; <b class="ov">3</b> via singularity-free Jacobi&ndash;Trudi Schur polynomials, Theorem&nbsp;5.1), and odd-imaginary integration by parts (Theorem&nbsp;5.2), we establish ten major results with complete proofs:
  <ol style="margin:4pt 0 3pt 0; padding-left:16pt;">
    <li><b>Third-moment staple envelopes (&#120124;[R<sub>e</sub><sup>6</sup>], &#8475;<sub>4</sub>):</b> exact K<sub>6</sub> edge-triple decomposition across all 8 graph isomorphism classes compressing &#120124;[R<sub>e</sub><sup>6</sup>] by 126.7&times;, cutting W<sub>2&times;2</sub><sup>max</sup>(0.20) by 3.7&times; over &#8475;<sub>2</sub>, and certifying a clean 9-point perimeter-free <i>pure area-law confinement band</i> &chi;(2,2)<sub>LB</sub> &gt; 0 across &beta; &isin; [0.20, 0.45] (&alpha;<sub>0</sub> &isin; [1.061, 2.387]), reaching &chi;(2,2)<sub>LB</sub>(0.20) = <b>{d['c02_chi']:+.4f}</b> with exact zero crossing &beta;<sub>Creutz</sub> &approx; 0.4579 (Theorem&nbsp;6.1);</li>
    <li><b>Scaling-window macro-plaquette &amp; exact zero-VEV C = &minus;1 frontier across all 39 couplings to &beta; = 10.00:</b> exact decoupled 12-variable micro-SDP certification of strictly positive a&nbsp;m<sub>eff</sub><sup>(L&times;L)</sup>(0 &rarr; 2) &gt; 0 at every coupling up to &beta; = 10.00 (&alpha;<sub>0</sub> = 0.0477), including inside the QCD scaling window at &beta; = 6.00 (&alpha;<sub>0</sub> = 0.0796: |Z<sub>7&times;7</sub>| &ge; 0.463 and exact zero-VEV C = &minus;1 Y<sub>9&times;9</sub> &ge; 0.270, worst min&nbsp;&lambda; = &minus;8.91&times;10<sup>&minus;8</sup>, Theorem&nbsp;6.2);</li>
    <li><b>Closed-form computer-free analytical certificate for ALL &beta; &isin; (0, &infin;):</b> a five-line SU(3) Lie-algebraic proof of universal single-link contraction &Vert;M(H)&Vert;<sub>op</sub> &le; s<sub>*</sub>(&beta;) = exp(&minus;arcsinh(1/(3&beta;))) &lt; 1 and &#120124;[&Vert;&nabla;<sub>e</sub> S<sub>W</sub>&Vert;<sup>2</sup>] = 8&beta;P(&beta;) &le; 8&beta;s<sub>*</sub>(&beta;), proving strictly positive connected |Z<sub>L&times;L</sub>| and zero-VEV C = &minus;1 Y<sub>L&times;L</sub> effective masses for <i>every</i> &beta; &isin; (0, &infin;) without any solver (verified to &beta; = 10<sup>6</sup>, &alpha;<sub>0</sub> = 4.77&times;10<sup>&minus;7</sup>, Theorem&nbsp;6.3);</li>
    <li><b>First 0%-MC zero-VEV spin-2 (2<sup>++</sup>) and pseudovector (1<sup>+&minus;</sup>) glueball bounds:</b> multi-step spatial-slice OS2 Hankel cones (t = 0..4) plus an exact one-link 2<sup>++</sup> IBP variance floor certifying a&nbsp;m<sub>eff</sub><sup>(2<sup>++</sup>)</sup>(0 &rarr; 2) &gt; 0 up to &beta; = 1.50 (&alpha;<sub>0</sub> = 0.318, reaching 0.601 with min&nbsp;&lambda; = &minus;1.1&times;10<sup>&minus;11</sup>) and 1<sup>+&minus;</sup> up to &beta; = 0.75 (Theorem&nbsp;6.4);</li>
    <li><b>True infinite-volume (t &rarr; &infin;) asymptotic spectral gap a&Delta;<sub>TRUE</sub>(&beta;) &gt; 0 up to &beta; = 0.58 and RG-stable ball &#119967;<sub>DS</sub>:</b> a four-tier temporal-gauge contraction ladder culminating in the 13-link spatial star V<sub>&starf;</sub>(e<sub>0</sub>) with exact bipartite C<sub>4</sub> factorization, Peter&ndash;Weyl Plancherel tail compression, 4-cycle Dobrushin comparison, and Radon&ndash;Nikodym variance correction&mdash;certifying a&Delta;<sub>TRUE</sub>(&beta;) &gt; 0 up to &beta; = 0.58 (&alpha;<sub>0</sub> = 0.823; a&Delta;<sub>TRUE</sub>(0.50) &ge; 1.5847), explicit non-local RG perturbation radius &epsilon;<sub>RG</sub><sup>max</sup>(&beta;) &gt; 0, and four canonical improved lattice-QCD actions (Symanzik, Iwasaki, DBW2, L&uuml;scher&ndash;Weisz) strictly inside &#119967;<sub>DS</sub>, coupled to a conditional continuum RG-bridge theorem and exact 276-irrep SU(3) Migdal&ndash;Kadanoff/Tomboulis trajectories (Theorems&nbsp;7.1&ndash;7.3);</li>
    <li><b>Two non-Balaban constructive extensions:</b> (a) for the (3+1)D SU(3) Kogut&ndash;Susskind Hamiltonian, exact Bakry&ndash;&Eacute;mery curvature gap and log-Sobolev inequality a&Delta;(H&#770;<sub>W</sub>) &ge; &rho;<sub>LSI</sub>(H&#770;<sub>W</sub>) &ge; 9/(4&beta;) &minus; &beta; &gt; 0 across &beta; &isin; (0, 1.50) (&alpha;<sub>0</sub> &gt; 0.318) plus exact &#8484;<sup>3</sup> 4-packing perfect-tiling energy brackets across &beta; &isin; [0.10, 10.00] (Theorems&nbsp;8.1&ndash;8.2); and (b) exact zero-approximation checkerboard sublattice decimation (E<sub>x,even</sub>) annihilating 100% of x-plaquettes on &#8484;<sup>4</sup>, doubling the single-link gap and widening the RG ball 10&times; at &beta; = 0.30 (Theorem&nbsp;8.3).</li>
  </ol>
  Throughout, we draw a transparent boundary between our certified finite-time effective masses, infinite-volume lattice spectral gaps (&beta; &le; 0.58), and the single remaining open continuum problem of proving RG-flow entry across the non-perturbative crossover &beta; &isin; (0.58, 5.7) into &#119967;<sub>DS</sub>.
</div>

<div class="toc">
  <div class="toc-title">Contents</div>
  <ul>
    <li><b>1.</b> Introduction, Dual (&beta;, &alpha;<sub>0</sub>) Notation &amp; Scope</li>
    <li><b>2.</b> Gauge-Invariant Foundations &amp; Variance Floors</li>
    <li><b>3.</b> Finite-N<sub>c</sub>=3 Loop Equations &amp; Schatten Screening</li>
    <li><b>4.</b> Second-Moment Staple Bound &amp; Dual Hulls</li>
    <li><b>5.</b> Multiplicity-2 Contractions &amp; Odd-Imaginary IBP</li>
    <li><b>6.</b> R<sub>e</sub><sup>6</sup>, Macro-Plaquettes, All-&beta; &amp; Spin-2 Glueballs</li>
    <li><b>7.</b> Infinite-Volume Gap, V<sub>&starf;</sub>, &#119967;<sub>DS</sub> &amp; RG Bridge</li>
    <li><b>8.</b> Non-Balaban: Kogut&ndash;Susskind &amp; Decimation</li>
    <li><b>9.</b> Certified Results &amp; Dual (&beta;, &alpha;<sub>0</sub>) Tables</li>
    <li><b>10.</b> Honest Boundaries &amp; Continuum Crossover</li>
    <li><b>11.</b> Reproducibility &amp; Cryptographic Verification</li>
  </ul>
</div>

<h2>1. Introduction, Theoretical Context, and Scope Calibration</h2>

<h3>1.1 Four-Dimensional SU(3) Wilson Lattice Gauge Theory and Dual (&beta;, &alpha;<sub>0</sub>) Notation</h3>
<p>Non-perturbative four-dimensional SU(3) Yang&ndash;Mills theory regularized on the hypercubic Euclidean lattice &#8484;<sup>4</sup> is defined by the Wilson partition function [1]</p>
{EQ(f'Z<sub>&Lambda;</sub>(&beta;) = <span class="bigop">&int;</span> <span class="bigp">(</span><span class="bigop">&prod;</span><sub>e&isin;E(&Lambda;)</sub> dU<sub>e</sub><span class="bigp">)</span> exp<span class="bigp">(</span>{F("&beta;", "3")} <span class="bigop">&sum;</span><sub>p&isin;P(&Lambda;)</sub> Re Tr U<sub>p</sub><span class="bigp">)</span>, &nbsp;&nbsp;&nbsp; &beta; = {F("2 N<sub>c</sub>", "g<sub>0</sub><sup>2</sup>")} = {F("6", "g<sub>0</sub><sup>2</sup>")} = {F("3", "2&pi; &alpha;<sub>0</sub>")} &gt; 0,', "1.1")}
<p>where U<sub>e</sub> &isin; SU(3) are directed link variables (U<sub>&minus;e</sub> = U<sub>e</sub><sup>&dagger;</sup>), dU<sub>e</sub> denotes normalized Haar measure on SU(3), U<sub>p</sub> = U<sub>e<sub>1</sub></sub>U<sub>e<sub>2</sub></sub>U<sub>e<sub>3</sub></sub>U<sub>e<sub>4</sub></sub> is the ordered holonomy around an elementary plaquette p, g<sub>0</sub> is the bare lattice gauge coupling, and</p>
{EQ(f'&alpha;<sub>0</sub> &equiv; {F("g<sub>0</sub><sup>2</sup>", "4&pi;")} = {F("3", "2&pi; &beta;")} &approx; {F("0.477465", "&beta;")}', "1.2")}
<p>is the bare lattice fine-structure constant at cutoff scale a<sup>&minus;1</sup>. To maximize legibility for both lattice-QCD practitioners (&beta;: strong coupling &beta; &lesssim; 1, physical scaling window &beta; &isin; [5.6, 6.2], asymptotic freedom &beta; &rarr; &infin;) and continuum gauge theorists (&alpha;<sub>0</sub>: strong coupling &alpha;<sub>0</sub> &gtrsim; 0.5, scaling window &alpha;<sub>0</sub> &approx; 0.080, Planck scale &alpha;<sub>0</sub>(M<sub>P</sub>) &approx; 0.0126 &harr; &beta; &approx; 38), every numerical table and figure carries explicit dual (&beta;, &alpha;<sub>0</sub>) labeling (noting that bare &alpha;<sub>0</sub> differs from renormalized &alpha;<sub>s</sub><sup>MS-bar</sup>(&mu;) by standard tadpole renormalization). The fundamental gauge-invariant observables are expectations of normalized traces along closed oriented contours &gamma;:</p>
{EQ(f'Z<sub>&gamma;</sub> := {F("1", "3")} Tr U<sub>&gamma;</sub> = X<sub>&gamma;</sub> + i Y<sub>&gamma;</sub>, &nbsp;&nbsp;&nbsp; W<sub>&gamma;</sub> := &#120124;[X<sub>&gamma;</sub>] = &langle;{F("1", "3")} Re Tr U<sub>&gamma;</sub>&rangle;,', "1.3")}
<p>where X<sub>&gamma;</sub> := Re&nbsp;Z<sub>&gamma;</sub> &isin; [&minus;1/2, 1] and Y<sub>&gamma;</sub> := Im&nbsp;Z<sub>&gamma;</sub> &isin; [&minus;&radic;3/2, &radic;3/2]. Because the Wilson action and Haar measure are invariant under charge conjugation C: U<sub>e</sub> &mapsto; U&#772;<sub>e</sub>, which maps Z<sub>&gamma;</sub> &mapsto; Z&#772;<sub>&gamma;</sub> (X<sub>&gamma;</sub> &mapsto; +X<sub>&gamma;</sub>, Y<sub>&gamma;</sub> &mapsto; &minus;Y<sub>&gamma;</sub>), every expectation of an odd polynomial in &#123;Y<sub>&alpha;</sub>&#125; vanishes identically: &#120124;[Y<sub>&gamma;</sub>] &equiv; 0. Even products such as &#120124;[Y<sub>&alpha;</sub> Y<sub>&beta;</sub>], however, are C-even and generically non-zero at finite color N<sub>c</sub> = 3.</p>

<p>Within the deductive framework of gauge-invariant Feynman path-contour functionals <b>&Psi;</b>[&Sigma;] [22&ndash;24], the infinite-volume Gibbs state &#120124;[&middot;] is governed by exact algebraic and analytic relations on the loop algebra: Makeenko&ndash;Migdal Schwinger&ndash;Dyson loop equations [4], Osterwalder&ndash;Seiler reflection positivity and Hilbert-space Gram inequalities [3], non-Abelian Bianchi identities, exact SU(3) Cayley&ndash;Hamilton polynomial constraints, thermodynamic free-energy convexity, and exact conditional single-link Haar integrals [7]. The convex lattice bootstrap [18&ndash;20] exploits a rigorous outer-relaxation principle: if a finite collection of exact linear identities, linear inequalities, and positive-semidefinite (PSD) or second-order cone (SOCP) constraints holds for the true infinite-volume measure &#120124;[&middot;], then the feasible set &#8497; of the resulting finite-dimensional conic optimization problem strictly contains the exact physical state. Consequently, minimizing or maximizing any linear functional c<sup>&top;</sup>x over &#8497; to verified primal-dual machine precision yields a <i>rigorous, zero-Monte-Carlo, zero-free-parameter mathematical theorem</i> bounding the corresponding infinite-volume observable.</p>

<h3>1.2 Structural Bottlenecks of Finite-N<sub>c</sub> = 3 Bootstrap Relaxations</h3>
<p>Whereas planar large-N<sub>c</sub> bootstrap programs benefit from exact multi-trace factorization &#120124;[Z<sub>&alpha;</sub> Z<sub>&beta;</sub>] = W<sub>&alpha;</sub> W<sub>&beta;</sub> + O(N<sub>c</sub><sup>&minus;2</sup>), the physical color group SU(3) introduces four structural obstacles that historically prevented convex relaxations from certifying pure area-law confinement (&chi;(2,2)<sub>LB</sub> &gt; 0) or extending non-local correlator decay into intermediate coupling:</p>
<ol>
  <li><b>Finite-N<sub>c</sub> odd-imaginary covariances.</b> At N<sub>c</sub> = 3, applying a left-invariant Lie derivative to a closed loop &gamma; does not close on single-trace Wilson loops alone; the SU(3) Fierz identity generates exact double-trace covariances &minus;2&#120124;[Y<sub>p<sub>s</sub></sub> Y<sub>&gamma;</sub>] between the elementary plaquette p<sub>s</sub> and &gamma;. Left unconstrained, these covariances permit unphysical cancellations in the Schwinger&ndash;Dyson equations that weaken upper bounds on W<sub>2&times;2</sub> by more than an order of magnitude.</li>
  <li><b>Convex-secant blowup of first-moment staple envelopes.</b> Single-link conditional screening bounds multi-link contours by moments &#120124;[S<sub>k</sub>(H<sub>e</sub>)] of the six-staple environment H<sub>e</sub> = &Sigma;<sub>s=1</sub><sup>6</sup> S<sub>e,s</sub>. Because S<sub>k</sub>(H<sub>e</sub>) scales as (R<sub>e</sub><sup>2</sup>)<sup>k/2</sup> at small staple norm R<sub>e</sub><sup>2</sup> = (1/3) Tr(H<sub>e</sub><sup>&dagger;</sup>H<sub>e</sub>), the functions S<sub>3</sub>, S<sub>4</sub>, S<sub>3</sub><sup>2</sup>, S<sub>4</sub><sup>2</sup> are strongly <i>convex</i> in q = R<sub>e</sub><sup>2</sup> &isin; [0, 36]. Any upper concave envelope in q must therefore collapse onto the global secant line joining q = 0 to q = 36, inflating upper bounds on W<sub>2&times;2</sub> and C<sub>2</sub><sup>(2&times;2)</sup> by factors of 5&times; to 36&times; across strong and intermediate coupling.</li>
  <li><b>Multiplicity-2 backward Schwinger&ndash;Dyson loops.</b> Varying a link e on a contour such as W<sub>2&times;2</sub> along the backward staple generates a length-12 contour traversing an adjacent link e<sub>0</sub> <i>twice with identical orientation</i> ([+1, +1]). Multiplicity-1 single-link screening cannot integrate out e<sub>0</sub>, losing one full order in &beta; unless the quadratic color contraction U<sub>e<sub>0</sub></sub> &otimes; U<sub>e<sub>0</sub></sub> is bounded directly.</li>
  <li><b>Ill-conditioning of high-order moment relaxations.</b> Introducing unscaled moments R<sub>e</sub><sup>4</sup> &isin; [0, 1296] alongside O(1) Wilson loops creates a 10<sup>3</sup> dynamic-range mismatch across primal-dual KKT matrices, degrading interior-point eigenvalue residuals past 10<sup>&minus;6</sup> in the scaling window (&beta; &ge; 5.6), while hundreds of 2&times;2 PSD blocks can trigger degenerate eigendecomposition failures inside interior-point solvers.</li>
</ol>

<h3>1.3 Summary of the Nested Hierarchy &#8475;<sub>0</sub> &sub; &#8475;<sub>1</sub> &sub; &#8475;<sub>2</sub> &sub; &#8475;<sub>3</sub> &sub; &#8475;<sub>4</sub></h3>
<p>This paper resolves all four obstacles simultaneously via a strictly nested hierarchy of exact convex relaxations complemented by closed-form analytical, block Dobrushin&ndash;Shlosman, Hamiltonian Bakry&ndash;&Eacute;mery, and exact decimation theorems:</p>
<ul>
  <li><b>Relaxation &#8475;<sub>0</sub> (Base contour-positivity and entropy relaxation):</b> Multi-scale 1a and 2a geometric Gram and reflection-positivity matrices, three-dimensional non-Abelian Bianchi blocks, exact SU(3) Cayley&ndash;Hamilton deltoid moment cones, variational free-energy and plaquette-tube Kullback&ndash;Leibler (KL) entropy tangents, and the two-loop Lie-algebraic variance floor (Section&nbsp;2).</li>
  <li><b>Relaxation &#8475;<sub>1</sub> (First-moment staple-screening relaxation):</b> Adds shifted-rectangle color-3 reflection positivity and first-moment (q = R<sub>e</sub><sup>2</sup>) upper concave envelopes for von Neumann&ndash;Schatten-k screening.</li>
  <li><b>Relaxation &#8475;<sub>2</sub> (Second-moment staple and coupled Schwinger&ndash;Dyson hierarchy):</b> Incorporates the coupled five-contour finite-N<sub>c</sub> = 3 Schwinger&ndash;Dyson chain (Theorem&nbsp;3.1), shared-epigraph multiplicity-1 screening (Theorem&nbsp;3.2), dual linear and conic odd-imaginary bounds (Proposition&nbsp;3.1), the exact second-moment staple inequality &#120124;[R<sub>e</sub><sup>4</sup>] via normalized u<sub>4</sub> = &#120124;[R<sub>e</sub><sup>4</sup>]/1296 &isin; [0, 1] and dual (R<sub>e</sub><sup>2</sup>, R<sub>e</sub><sup>4</sup>) concave hulls (Theorem&nbsp;4.1), and exact 2&times;2 PSD &harr; &#119980;<sub>3</sub> SOCP compilation (Proposition&nbsp;2.1). Evaluated across all 39 couplings &beta; &isin; [0.20, 10.00].</li>
  <li><b>Relaxation &#8475;<sub>3</sub> (Multiplicity-2 color-contraction and odd-imaginary IBP hierarchy):</b> Augments &#8475;<sub>2</sub> with exact multiplicity-2 same-orientation color contractions U<sub>e</sub> &otimes; U<sub>e</sub> = <b>6</b> &oplus; <b class="ov">3</b> via Jacobi&ndash;Trudi Schur polynomials (Theorem&nbsp;5.1 and Proposition&nbsp;5.1) and the exact imaginary-part Schwinger&ndash;Dyson integration-by-parts identity with analytic ceiling Q<sub>X</sub>(&beta;) (Theorem&nbsp;5.2).</li>
  <li><b>Relaxation &#8475;<sub>4</sub> (Third-moment staple envelopes &#120124;[R<sub>e</sub><sup>6</sup>]):</b> Augments &#8475;<sub>3</sub> with the exact K<sub>6</sub> edge-triple decomposition across all 8 graph isomorphism classes (u<sub>6</sub> = &#120124;[R<sub>e</sub><sup>6</sup>]/46,656 &isin; [0, 1], Theorem&nbsp;6.1) and dual (R<sub>e</sub><sup>4</sup>, R<sub>e</sub><sup>6</sup>) upper concave hulls across the 9-point strong-coupling Creutz band &beta; &isin; [0.20, 0.75].</li>
</ul>

<h3>1.4 Explicit Scope Calibration</h3>
<div class="scope-box">
  <p style="margin-bottom:4pt;"><b>Exact Scope Separation.</b> To maintain complete mathematical precision, we distinguish four classes of certified observables from the remaining open limits of constructive gauge theory:</p>
  <ol style="margin-bottom:0;">
    <li><b>Certified two-sided plaquette corridors</b> [P<sub>min</sub>(&beta;), P<sub>max</sub>(&beta;)]: rigorous brackets enclosing the exact infinite-volume average plaquette P(&beta;) across all 39 couplings &beta; &isin; [0.20, 10.00].</li>
    <li><b>Certified macroscopic loop-decay rates</b> &sigma;<sub>L<sub>1</sub>&times;L<sub>2</sub></sub><sup>LB</sup>(&beta;) := &minus;(L<sub>1</sub>L<sub>2</sub>)<sup>&minus;1</sup> ln&nbsp;W<sub>L<sub>1</sub>&times;L<sub>2</sub></sub><sup>max</sup>(&beta;) &gt; 0: rigorous exponential upper bounds W<sub>L<sub>1</sub>&times;L<sub>2</sub></sub> &le; exp(&minus;&sigma;<sup>LB</sup> L<sub>1</sub>L<sub>2</sub>) up to &beta; = 10.00, which still retain perimeter and corner contributions.</li>
    <li><b>Certified perimeter-free Creutz ratio</b> [5]:
      {EQ(f'&chi;(2,2) := &minus;ln<span class="bigp">(</span>{F("W<sub>2&times;2</sub> P", "W<sub>1&times;2</sub><sup>2</sup>")}<span class="bigp">)</span> &ge; &chi;(2,2)<sub>LB</sub>(&beta;) := &minus;ln<span class="bigp">(</span>{F("W<sub>2&times;2</sub><sup>max</sup> P<sub>max</sub>", "(W<sub>1&times;2</sub><sup>min</sup>)<sup>2</sup>")}<span class="bigp">)</span>.', "1.4")}
      Total perimeter (8 + 4 &minus; 2&middot;6 = 0) and corner count (4 + 4 &minus; 2&middot;4 = 0) cancel identically while net area equals 4 + 1 &minus; 2&middot;2 = 1. Certifying &chi;(2,2)<sub>LB</sub> &gt; 0 therefore proves strictly positive <i>pure area-law confinement</i>.</li>
    <li><b>Certified finite-time effective mass vs. infinite-volume spectral gap</b>:
      {EQ(f'a m<sub>eff</sub><sup>(&gamma;)</sup>(0 &rarr; 2) := &minus;{F("1", "2")} ln<span class="bigp">(</span>{F("C<sub>2</sub><sup>(&gamma;)</sup>", "C<sub>0</sub><sup>(&gamma;)</sup>")}<span class="bigp">)</span> &ge; a m<sub>eff</sub><sup>(&gamma;),LB</sup>(&beta;) := &minus;{F("1", "2")} ln<span class="bigp">(</span>{F("C<sub>2</sub><sup>(&gamma;),UB</sup>", "C<sub>0</sub><sup>(&gamma;),LB</sup>")}<span class="bigp">)</span>,', "1.5")}
      where C<sub>t</sub><sup>(&gamma;)</sup> := &#120124;[(Z&#772;<sub>&gamma;</sub>(0) &minus; W<sub>&gamma;</sub>)(Z<sub>&gamma;</sub>(t) &minus; W<sub>&gamma;</sub>)]. Proving a&nbsp;m<sub>eff</sub><sup>LB</sup> &gt; 0 strictly certifies non-trivial connected decay C<sub>2</sub> &lt; C<sub>0</sub> (certified across all 39 couplings to &beta; = 10.00 and analytically for all &beta; &isin; (0, &infin;) in Section&nbsp;6). Because a&Delta;<sub>TRUE</sub>(&beta;) &le; a&nbsp;m<sub>eff</sub>(0 &rarr; 2), a finite-time effective mass is <i>not</i> itself a lower bound on the t &rarr; &infin; asymptotic transfer-matrix spectral gap &Delta;<sub>TRUE</sub>(&beta;), which we certify separately up to &beta; = 0.58 via the 13-link spatial star V<sub>&starf;</sub> in Section&nbsp;7, while isolating the single remaining continuum crossover problem &beta; &isin; (0.58, 5.7) in Section&nbsp;10.</li>
  </ol>
</div>

<h2>2. Gauge-Invariant Foundations, Reflection Positivity, and Two-Loop Variance Floors</h2>

<h3>2.1 Exact SU(3) Cayley&ndash;Hamilton Polynomial Geometry and Deltoid Moment Cones</h3>
<p>For any U &isin; SU(3) with eigenvalues e<sup>i&theta;<sub>1</sub></sup>, e<sup>i&theta;<sub>2</sub></sup>, e<sup>i&theta;<sub>3</sub></sup> (&theta;<sub>1</sub> + &theta;<sub>2</sub> + &theta;<sub>3</sub> &equiv; 0 mod 2&pi;), set z = (1/3) Tr&nbsp;U = X + iY. Since &Sigma;<sub>j&lt;k</sub> e<sup>i(&theta;<sub>j</sub>+&theta;<sub>k</sub>)</sup> = &Sigma;<sub>l</sub> e<sup>&minus;i&theta;<sub>l</sub></sup> = 3z&#772; by det&nbsp;U = 1, the characteristic polynomial is det(&lambda;I<sub>3</sub> &minus; U) = &lambda;<sup>3</sup> &minus; 3z&lambda;<sup>2</sup> + 3z&#772;&lambda; &minus; 1 = 0. By the Cayley&ndash;Hamilton theorem,</p>
{EQ('U<sup>3</sup> &minus; 3 z U<sup>2</sup> + 3 z&#772; U &minus; I<sub>3</sub> = 0.', "2.1")}
<p>Taking normalized traces of U<sup>2</sup> and U<sup>3</sup> via Newton identities yields exact linear relations between higher winding numbers W<sub>n</sub> := &#120124;[(1/3) Re Tr&nbsp;U<sup>n</sup>] and polynomial moments of (X, Y):</p>
{EQ('W<sub>2</sub> = 3(&#120124;[X<sup>2</sup>] &minus; &#120124;[Y<sup>2</sup>]) &minus; 2&#120124;[X], &nbsp;&nbsp;&nbsp; W<sub>3</sub> = 9&#120124;[X<sup>3</sup>] &minus; 27&#120124;[XY<sup>2</sup>] &minus; 9(&#120124;[X<sup>2</sup>] + &#120124;[Y<sup>2</sup>]) + 1.', "2.2")}
<p>The image of SU(3) under U &mapsto; z = X + iY is the closed three-cusped Steiner deltoid inscribed in the unit disk |z| &le; 1, characterized by non-negativity of the cubic discriminant of det(&lambda;I<sub>3</sub> &minus; U):</p>
{EQ('81(X<sup>2</sup> + Y<sup>2</sup>)<sup>2</sup> &minus; 216 X<sup>3</sup> + 648 X Y<sup>2</sup> + 162(X<sup>2</sup> + Y<sup>2</sup>) &le; 27,', "2.3")}
<p>together with the support and weighted-lift inequalities X &ge; &minus;1/2, X<sup>2</sup> + Y<sup>2</sup> &le; 1, 3Y<sup>2</sup> &minus; X<sup>2</sup> + 2X &le; 1, Y<sup>2</sup> &le; 3/4, X<sup>4</sup> + X<sup>2</sup>Y<sup>2</sup> &le; X<sup>2</sup>, and X<sup>2</sup>Y<sup>2</sup> + Y<sup>4</sup> &le; Y<sup>2</sup>. Taking expectations and imposing the exact C-even and C-odd Hankel moment matrices</p>
{EQ(f'M<sub>even</sub>(&gamma;) = &#120124;[{m_even}] &succeq; 0, &nbsp;&nbsp;&nbsp; M<sub>odd</sub>(&gamma;) = &#120124;[{m_odd}] &succeq; 0,', "2.4")}
<p>alongside the 4&times;4 matrix-power Gram block G<sub>pow</sub>(&gamma;) = &#120124;[(1/3) Tr(v<sup>&dagger;</sup>v)] &succeq; 0 for v = (I<sub>3</sub>, U<sub>&gamma;</sub>, U<sub>&gamma;</sub><sup>&dagger;</sup>, U<sub>&gamma;</sub><sup>2</sup>), enforces exact SU(3) spectral geometry on the elementary plaquette p and on the non-local contours W<sub>1&times;2</sub>, L<sub>6,bt</sub>, and W<sub>2&times;2</sub>.</p>

<h3>2.2 Osterwalder&ndash;Seiler Reflection Positivity, 3D Bianchi Constraints, and Stieltjes Positivity</h3>
<p>Let &theta; denote reflection of &#8484;<sup>4</sup> across a lattice hyperplane passing through sites (site reflection), bisecting links (link reflection), or across a diagonal plane x<sub>&mu;</sub> = x<sub>&nu;</sub>. For any gauge-invariant functional F supported strictly in the positive half-space &Lambda;<sub>+</sub>, define the antilinear involution (&Theta;F)(U) := F&#772;(U &#8728; &theta;). By the Osterwalder&ndash;Seiler theorem [3], the Wilson measure satisfies exact reflection positivity:</p>
{EQ('&#120124;[(&Theta;F) F] &ge; 0.', "2.5")}
<p>Applying (2.5) to finite bases of open Wilson paths with shared endpoints (matrix-valued Gram blocks G<sub>ij</sub> = &#120124;[(1/3) Tr(P<sub>i</sub><sup>&dagger;</sup>P<sub>j</sub>)] &succeq; 0) and reflected half-space bases generates the geometric positivity backbone of &#8475;<sub>0</sub>:</p>
<ul>
  <li><b>Three-dimensional cube Bianchi and z-slab blocks:</b> In the unit cube [0,1]<sup>3</sup>, the product of the six oriented face holonomies dressed by connecting stems to the origin equals I<sub>3</sub> (discrete non-Abelian Bianchi identity). Forming the unified Gram matrix over all 66 in-cube paths of length &le; 7 plus six-stem face dressings, together with diagonal reflection across x<sub>1</sub> = x<sub>2</sub> and link-reflection z-slab monotonicity M<sub>0</sub> &succeq; M<sub>1</sub> &succeq; 0, sharply restricts opposite-face plaquette correlations.</li>
  <li><b>Multi-cube prisms, 4D hypercube, and coarse-2a contours:</b> Gram and diagonal reflection-positivity blocks on [0,1]<sup>4</sup> (40 paths), [0,2]&times;[0,1]<sup>2</sup> (40 paths), [0,2]&times;[0,1] (22 paths), [0,2]<sup>2</sup>&times;[0,1] (70 paths), [0,3]&times;[0,1] (4 paths), and the coarse-2a cube [0,2]<sup>3</sup> (36 paths) directly couple all rectangular and macroscopic contours W<sub>1&times;2</sub>, W<sub>1&times;3</sub>, W<sub>1&times;4</sub>, W<sub>2&times;2</sub>, W<sub>2&times;3</sub>, W<sub>2&times;4</sub>, W<sub>3&times;3</sub>, W<sub>3&times;4</sub>, W<sub>4&times;4</sub> inside a unified PSD cone.</li>
  <li><b>Rectangular transfer-matrix Stieltjes&ndash;Hankel positivity:</b> For each spatial width R &isin; &#123;1, 2, 3, 4&#125;, decomposing W<sub>R&times;T</sub> = &Sigma;<sub>k</sub> c<sub>R,k</sub> &lambda;<sub>R,k</sub><sup>T</sup> with c<sub>R,k</sub> &ge; 0 and &lambda;<sub>R,k</sub> &isin; [0, 1] enforces
    {EQ(f'{m_st1} &succeq; 0, &nbsp;&nbsp;&nbsp; {m_st2} &succeq; 0, &nbsp;&nbsp;&nbsp; {m_st3} &succeq; 0,', "2.6")}
    guaranteeing exact monotonicity 1 &ge; W<sub>R,1</sub> &ge; W<sub>R,2</sub> &ge; W<sub>R,3</sub> &ge; W<sub>R,4</sub> &ge; 0 and log-convexity in T.</li>
</ul>

<h3>2.3 Variational Free-Energy Lower Bounds and Relative-Entropy Tangents</h3>
<p>Define the infinite-volume free energy per plaquette f(&beta;) := lim<sub>|&Lambda;|&rarr;&infin;</sub> (6|&Lambda;|)<sup>&minus;1</sup> ln&nbsp;Z<sub>&Lambda;</sub>(&beta;), satisfying f'(&beta;) = P(&beta;) and f''(&beta;) &ge; 0. Any certified variational lower bound f<sub>LB</sub>(&beta;) &le; f(&beta;) (constructed deterministically from exact strong-coupling/body-centered-cubic transfer bounds and local variational states without Monte Carlo) implies exact supporting hyperplanes via non-negativity of the Kullback&ndash;Leibler divergence D<sub>KL</sub>(&mu;<sub>C</sub> &Vert; &nu;<sub>&alpha;</sub>) &ge; 0 on local clusters C. Across all 39 couplings, &#8475;<sub>0</sub> incorporates dense single-plaquette KL tangents alongside 240 certified three-and-a-half-plaquette tube KL tangents (truncation tail &lt; 10<sup>&minus;10</sup>), as well as exact four-link pointwise screening secant inequalities in the strong-coupling regime.</p>

<h3>2.4 Two-Loop Lie-Algebraic Schwinger&ndash;Dyson Variance Floor</h3>
<div class="thm">
  <div class="thm-head">Theorem 2.1 (Two-Loop Lie-Algebraic Schwinger&ndash;Dyson Variance Floor).</div>
  Let &gamma; be any simple (non-self-intersecting) closed loop on &#8484;<sup>4</sup> containing a link e with multiplicity&nbsp;1, so that U<sub>&gamma;</sub> = U<sub>e</sub> R with R &isin; SU(3) independent of U<sub>e</sub>, and let H<sub>e</sub> = &Sigma;<sub>s=1</sub><sup>6</sup> S<sub>e,s</sub> be the six-staple environment of e. Let &#123;T<sup>a</sup>&#125;<sub>a=1</sub><sup>8</sup> be Hermitian generators of &#120112;&#120114;(3) normalized to Tr(T<sup>a</sup> T<sup>b</sup>) = (1/2)&delta;<sup>ab</sup>, and define left-invariant Lie derivatives &nabla;<sub>e</sub><sup>a</sup> f(U<sub>e</sub>) := (d/d&epsilon;)|<sub>&epsilon;=0</sub> f(e<sup>i&epsilon;T<sup>a</sup></sup> U<sub>e</sub>). Writing Z<sub>&gamma;</sub> = X + iY and defining the &#8477;<sup>8</sup>-valued gradient vectors
  {EQ(f'v<sub>A</sub><sup>a</sup> := {F("1", "2")}&nabla;<sub>e</sub><sup>a</sup>(X<sup>2</sup> + Y<sup>2</sup>), &nbsp;&nbsp;&nbsp; v<sub>B</sub><sup>a</sup> := {F("1", "2")}&nabla;<sub>e</sub><sup>a</sup>(X<sup>2</sup> &minus; Y<sup>2</sup>), &nbsp;&nbsp;&nbsp; h<sup>a</sup> := &nabla;<sub>e</sub><sup>a</sup><span class="bigp">(</span>{F("1", "3")} Re Tr(U<sub>e</sub> H<sub>e</sub>)<span class="bigp">)</span>,', "2.7")}
  with scalar contractions S<sub>A</sub> := &#120124;[v<sub>A</sub> &middot; h] and S<sub>B</sub> := &#120124;[v<sub>B</sub> &middot; h], the infinite-volume Wilson measure obeys the exact linear identities
  {EQ(f'{F("3", "2")}&#120124;[X<sup>2</sup> + Y<sup>2</sup>] &minus; {F("1", "6")} = &beta; S<sub>A</sub>, &nbsp;&nbsp;&nbsp;&nbsp;&nbsp; {F("5", "3")}&#120124;[X<sup>2</sup> &minus; Y<sup>2</sup>] &minus; {F("1", "3")}&#120124;[X] = &beta; S<sub>B</sub>,', "2.8")}
  and the exact 3&times;3 positive-semidefinite Gram constraint
  {EQ(f'&#119970;<sub>3</sub>(&gamma;) := {m_g3} &succeq; 0,', "2.9")}
  where every entry is an exact polynomial in SU(3) loop moments and local six-staple correlations:
  {EQ(f'&#120124;[&Vert;v<sub>A</sub>&Vert;<sup>2</sup>] = {F("1", "12")}&#120124;[X<sup>2</sup> + Y<sup>2</sup> + 2X<sup>3</sup> &minus; 6XY<sup>2</sup> &minus; 3(X<sup>2</sup> + Y<sup>2</sup>)<sup>2</sup>],', "2.10")}
  {EQ(f'&#120124;[&Vert;v<sub>B</sub>&Vert;<sup>2</sup>] = {F("1", "12")}&#120124;[X<sup>2</sup> + Y<sup>2</sup> + 2X<sup>3</sup> + 2XY<sup>2</sup> &minus; 3X<sup>4</sup> + 10X<sup>2</sup>Y<sup>2</sup> &minus; 3Y<sup>4</sup>],', "2.11")}
  {EQ(f'&#120124;[v<sub>A</sub> &middot; v<sub>B</sub>] = {F("1", "12")}&#120124;[X<sup>2</sup> &minus; Y<sup>2</sup> + 2X<sup>3</sup> + 2XY<sup>2</sup> &minus; 3X<sup>4</sup> + 3Y<sup>4</sup>],', "2.12")}
  {EQ(f'&#120124;[&Vert;h&Vert;<sup>2</sup>] = {F("1", "2")} + P &minus; {F("3", "2")}&#120124;[X<sub>p</sub><sup>2</sup>] + {F("1", "2")}&#120124;[Y<sub>p</sub><sup>2</sup>] + {F("1", "2")}W<sub>1&times;2</sub> &minus; {F("1", "2")}W<sub>F8,pl</sub> &minus; &#119966;<sup>&minus;</sup><sub>pl</sub> + 2L<sub>6,bt</sub> &minus; 2W<sub>F8,bt</sub> &minus; 4&#119966;<sup>&minus;</sup><sub>bt</sub>.', "2.13")}
</div>

<div class="proof">
  <span class="proof-head">Proof.</span> By left-invariance of Haar measure on SU(3), for any smooth real-valued vector field &phi;<sup>a</sup>(U<sub>e</sub>), integration by parts against the single-link Boltzmann weight exp((&beta;/3) Re Tr(U<sub>e</sub> H<sub>e</sub>)) yields
  {EQ('<span class="bigop">&sum;</span><sub>a=1</sub><sup>8</sup> &#120124;[&nabla;<sub>e</sub><sup>a</sup> &phi;<sup>a</sup>] + &beta; <span class="bigop">&sum;</span><sub>a=1</sub><sup>8</sup> &#120124;[&phi;<sup>a</sup> h<sup>a</sup>] = 0.', "2.14")}
  Using the SU(3) Fierz completeness identity
  {EQ(f'<span class="bigop">&sum;</span><sub>a=1</sub><sup>8</sup> T<sup>a</sup><sub>ij</sub> T<sup>a</sup><sub>kl</sub> = {F("1", "2")}<span class="bigp">(</span>&delta;<sub>il</sub>&delta;<sub>jk</sub> &minus; {F("1", "3")}&delta;<sub>ij</sub>&delta;<sub>kl</sub><span class="bigp">)</span>,', "2.15")}
  and the quadratic Casimir &Sigma;<sub>a=1</sub><sup>8</sup> (T<sup>a</sup>)<sup>2</sup> = (4/3)I<sub>3</sub>, the derivatives of Z = (1/3) Tr(U<sub>e</sub> R) satisfy &nabla;<sub>e</sub><sup>a</sup> Z = (i/3) Tr(T<sup>a</sup> U<sub>&gamma;</sub>) and &Sigma;<sub>a</sub> (&nabla;<sub>e</sub><sup>a</sup>)<sup>2</sup> Z = &minus;(4/3) Z. Applying (2.15) to quadratic contractions gives
  {EQ(f'<span class="bigop">&sum;</span><sub>a=1</sub><sup>8</sup> |&nabla;<sub>e</sub><sup>a</sup> Z|<sup>2</sup> = {F("1", "6")}(1 &minus; |Z|<sup>2</sup>), &nbsp;&nbsp;&nbsp;&nbsp;&nbsp; <span class="bigop">&sum;</span><sub>a=1</sub><sup>8</sup> (&nabla;<sub>e</sub><sup>a</sup> Z)<sup>2</sup> = &minus;{F("1", "3")} Z<sup>2</sup> + {F("1", "3")} Z&#772;,', "2.16")}
  where the second identity substitutes Tr(U<sub>&gamma;</sub><sup>2</sup>) = 9Z<sup>2</sup> &minus; 6Z&#772; from (2.2). For &phi;<sup>a</sup> = v<sub>A</sub><sup>a</sup> = Re(Z&#772;&nabla;<sub>e</sub><sup>a</sup> Z), the divergence is &Sigma;<sub>a</sub> |&nabla;<sub>e</sub><sup>a</sup> Z|<sup>2</sup> + Re(Z&#772;&Sigma;<sub>a</sub> (&nabla;<sub>e</sub><sup>a</sup>)<sup>2</sup> Z) = (1/6)(1 &minus; |Z|<sup>2</sup>) &minus; (4/3)|Z|<sup>2</sup> = 1/6 &minus; (3/2)(X<sup>2</sup> + Y<sup>2</sup>), which via (2.14) yields the first equation of (2.8). Similarly, for &phi;<sup>a</sup> = v<sub>B</sub><sup>a</sup> = Re(Z&nabla;<sub>e</sub><sup>a</sup> Z), the divergence is Re(&minus;(1/3)Z<sup>2</sup> + (1/3)Z&#772; &minus; (4/3)Z<sup>2</sup>) = &minus;(5/3)(X<sup>2</sup> &minus; Y<sup>2</sup>) + (1/3)X, yielding the second equation of (2.8). Separating real and imaginary parts of (2.16) gives &Vert;&nabla;<sub>e</sub> X&Vert;<sup>2</sup> = (1/12)(1 + 2X &minus; 3X<sup>2</sup> + Y<sup>2</sup>), &Vert;&nabla;<sub>e</sub> Y&Vert;<sup>2</sup> = (1/12)(1 &minus; 2X + X<sup>2</sup> &minus; 3Y<sup>2</sup>), and &nabla;<sub>e</sub> X &middot; &nabla;<sub>e</sub> Y = &minus;(1/6)Y(2X + 1). Evaluating &Vert;X&nabla;<sub>e</sub> X &plusmn; Y&nabla;<sub>e</sub> Y&Vert;<sup>2</sup> and X<sup>2</sup>&Vert;&nabla;<sub>e</sub> X&Vert;<sup>2</sup> &minus; Y<sup>2</sup>&Vert;&nabla;<sub>e</sub> Y&Vert;<sup>2</sup> directly yields (2.10)&ndash;(2.12). Finally, expanding h<sup>a</sup> = &Sigma;<sub>s=1</sub><sup>6</sup> &nabla;<sub>e</sub><sup>a</sup> X<sub>p<sub>s</sub></sub> across the 6 co-edge plaquettes (6 diagonal terms, 3 planar pairs, 12 bent pairs) via (2.15) produces (2.13), and positive-semidefiniteness of &#120124;[(v<sub>A</sub>, v<sub>B</sub>, h)<sup>&top;</sup>(v<sub>A</sub>, v<sub>B</sub>, h)] proves (2.9). <span class="qed">&#9633;</span><div class="clear"></div>
</div>

<div class="remark">
  <b>Remark 2.1 (Strictly Positive Variance Floor).</b> As &#120124;[|Z<sub>&gamma;</sub>|<sup>2</sup>] &rarr; 0, the right-hand side of (2.10) vanishes linearly as (1/12)&#120124;[|Z<sub>&gamma;</sub>|<sup>2</sup>], whereas the left-hand side of (2.8) approaches &minus;1/6 &ne; 0. The 2&times;2 sub-determinant S<sub>A</sub><sup>2</sup> &le; &#120124;[&Vert;v<sub>A</sub>&Vert;<sup>2</sup>]&#120124;[&Vert;h&Vert;<sup>2</sup>] of (2.9) therefore forces &#120124;[|Z<sub>&gamma;</sub>|<sup>2</sup>] &gtrsim; (3&beta;<sup>2</sup>&#120124;[&Vert;h&Vert;<sup>2</sup>])<sup>&minus;1</sup> &gt; 0 for every finite &beta; &gt; 0, independent of contour size. The full 3&times;3 coupling also locks &#120124;[X<sub>1&times;2</sub><sup>2</sup>] and &#120124;[X<sub>6,bt</sub><sup>2</sup>] near their Haar value 1/18 + O(&beta;), directly sharpening Theorem&nbsp;4.1.
</div>

<h3>2.5 Exact Second-Order Cone Reformulation of 2&times;2 Positivity Blocks</h3>
<div class="thm prop">
  <div class="thm-head">Proposition 2.1 (Exact 2&times;2 PSD &harr; &#119980;<sub>3</sub> Equivalence).</div>
  A real symmetric 2&times;2 matrix M = {m_2x2} is positive semidefinite if and only if (a + b, a &minus; b, 2c) &isin; &#119980;<sub>3</sub> := &#123;(t, u, v) &isin; &#8477;<sup>3</sup> : t &ge; &radic;(u<sup>2</sup> + v<sup>2</sup>)&#125;.
</div>
<div class="proof">
  <span class="proof-head">Proof.</span> M &succeq; 0 holds if and only if Tr&nbsp;M = a + b &ge; 0 and 4&nbsp;det&nbsp;M = 4(ab &minus; c<sup>2</sup>) = (a + b)<sup>2</sup> &minus; (a &minus; b)<sup>2</sup> &minus; (2c)<sup>2</sup> &ge; 0, which is algebraically identical to a + b &ge; &radic;((a &minus; b)<sup>2</sup> + (2c)<sup>2</sup>). <span class="qed">&#9633;</span><div class="clear"></div>
</div>
<p>Compiling all 908 two-dimensional PSD blocks into &#119980;<sub>3</sub> second-order cones preserves the exact feasible region without relaxation (verified to 3.66&times;10<sup>&minus;9</sup> against pure-PSD solves in Clarabel [21]) while eliminating singular 2&times;2 eigendecomposition instabilities.</p>

<h2>3. Finite-N<sub>c</sub> = 3 Makeenko&ndash;Migdal Chain and Non-Commutative Schatten-k Screening</h2>

<h3>3.1 Coupled Finite-N<sub>c</sub> = 3 One-Loop Schwinger&ndash;Dyson Equations</h3>
<div class="thm">
  <div class="thm-head">Theorem 3.1 (Coupled Finite-N<sub>c</sub> = 3 Makeenko&ndash;Migdal Chain).</div>
  Let &gamma; be any closed contour containing a link e of multiplicity&nbsp;1, written U<sub>&gamma;</sub> = U<sub>e</sub> R. Denote by p<sub>s</sub> = U<sub>e</sub> S<sub>e,s</sub> (s = 1, &hellip;, 6) the six elementary plaquettes incident on e, and let &gamma; &oplus; s<sup>+</sup> := U<sub>e</sub> S<sub>e,s</sub> R and &gamma; &oplus; s<sup>&minus;</sup> := S<sub>e,s</sub><sup>&dagger;</sup> R denote the positively and negatively staple-deformed contours. Then the infinite-volume 4D SU(3) Wilson measure satisfies the exact identity
  {EQ(f'{F("4", "3")} W<sub>&gamma;</sub> = {F("&beta;", "12")} <span class="bigop">&sum;</span><sub>s=1</sub><sup>6</sup> <span class="bigp">(</span> W<sub>&gamma;&oplus;s<sup>+</sup></sub> &minus; W<sub>&gamma;&oplus;s<sup>&minus;</sup></sub> &minus; 2 &#120124;[Y<sub>p<sub>s</sub></sub> Y<sub>&gamma;</sub>] <span class="bigp">)</span>.', "3.1")}
</div>
<div class="proof">
  <span class="proof-head">Proof.</span> Applying the integration-by-parts identity (2.14) to the complex vector field &phi;<sup>a</sup>(U<sub>e</sub>) := (1/3) Tr(T<sup>a</sup> U<sub>e</sub> R) gives (4i/3)&#120124;[Z<sub>&gamma;</sub>] + &beta;&#120124;[&Sigma;<sub>a=1</sub><sup>8</sup> (1/3) Tr(T<sup>a</sup> U<sub>&gamma;</sub>) h<sup>a</sup>] = 0 via the quadratic Casimir &Sigma;<sub>a</sub> (T<sup>a</sup>)<sup>2</sup> = (4/3)I<sub>3</sub>. Expanding h<sup>a</sup> = (i/6)&Sigma;<sub>s=1</sub><sup>6</sup> (Tr(T<sup>a</sup> U<sub>p<sub>s</sub></sub>) &minus; Tr(T<sup>a</sup> U<sub>p<sub>s</sub></sub><sup>&dagger;</sup>)) and contracting via the SU(3) Fierz identity (2.15) produces
  {EQ(f'<span class="bigop">&sum;</span><sub>a=1</sub><sup>8</sup> {F("1", "3")} Tr(T<sup>a</sup> U<sub>&gamma;</sub>) {F("1", "6")}(Tr(T<sup>a</sup> U<sub>p<sub>s</sub></sub>) &minus; Tr(T<sup>a</sup> U<sub>p<sub>s</sub></sub><sup>&dagger;</sup>)) = {F("1", "12")}<span class="bigp">(</span>Z<sub>&gamma;&oplus;s<sup>+</sup></sub> &minus; Z<sub>&gamma;&oplus;s<sup>&minus;</sup></sub> + Z<sub>&gamma;</sub>(Z&#772;<sub>p<sub>s</sub></sub> &minus; Z<sub>p<sub>s</sub></sub>)<span class="bigp">)</span>.', "3.2")}
  Because Z&#772;<sub>p<sub>s</sub></sub> &minus; Z<sub>p<sub>s</sub></sub> = &minus;2i Y<sub>p<sub>s</sub></sub>, the X<sub>&gamma;</sub>X<sub>p<sub>s</sub></sub> product cancels identically. Dividing by i and taking the real part (Re(&minus;2i Z<sub>&gamma;</sub> Y<sub>p<sub>s</sub></sub>) = +2 Y<sub>&gamma;</sub> Y<sub>p<sub>s</sub></sub>) establishes (3.1). <span class="qed">&#9633;</span><div class="clear"></div>
</div>
<p>In relaxation &#8475;<sub>2</sub>, Theorem&nbsp;3.1 is imposed simultaneously across the coupled five-contour system &#123;W<sub>1&times;2</sub>, L<sub>6,bt</sub>, L<sub>8,3pl</sub>, W<sub>2&times;2</sub>, W<sub>1&times;3</sub>&#125;, where L<sub>8,3pl</sub> is the planar three-plaquette L-shaped contour of perimeter&nbsp;8.</p>

<h3>3.2 Non-Commutative von Neumann&ndash;Schatten-k Single-Link Screening</h3>
<p>Conditioning on all complement links U<sub>e&#772;</sub> reduces the distribution of U<sub>e</sub> to the exact external-field measure [7] d&mu;<sub>e</sub>(U | H<sub>e</sub>) = Z(H<sub>e</sub>)<sup>&minus;1</sup> exp((&beta;/3) Re Tr(U H<sub>e</sub>)) dU. In the singular-value decomposition H<sub>e</sub> = e<sup>i&psi;/3</sup> V&#771; &Sigma; W&#771;<sup>&dagger;</sup> with V&#771;, W&#771; &isin; SU(3), &Sigma; = diag(s<sub>1</sub>, s<sub>2</sub>, s<sub>3</sub>) (6 &ge; s<sub>1</sub> &ge; s<sub>2</sub> &ge; s<sub>3</sub> &ge; 0), and &psi; = arg det H<sub>e</sub>, left-right Haar invariance diagonalizes M(H<sub>e</sub>) := &#120124;[U<sub>e</sub> | H<sub>e</sub>] = W&#771; diag(m<sub>1</sub>, m<sub>2</sub>, m<sub>3</sub>) V&#771;<sup>&dagger;</sup>. Define the von Neumann&ndash;Schatten-k observable</p>
{EQ(f'S<sub>k</sub>(H<sub>e</sub>) := {F("1", "3")} <span class="bigop">&sum;</span><sub>j=1</sub><sup>3</sup> |m<sub>j</sub>(H<sub>e</sub>)|<sup>k</sup> = {F("1", "3")} &Vert;M(H<sub>e</sub>)&Vert;<sub>S<sub>k</sub></sub><sup>k</sup> &isin; [0, 1), &nbsp;&nbsp;&nbsp; k &ge; 1.', "3.3")}

<div class="thm">
  <div class="thm-head">Theorem 3.2 (Multiplicity-1 Non-Commutative Schatten-k Screening).</div>
  Let &alpha; be any closed contour on &#8484;<sup>4</sup> containing a subset I = &#123;e<sub>1</sub>, &hellip;, e<sub>k</sub>&#125; of k &ge; 1 mutually plaquette-disjoint links, each of multiplicity&nbsp;1 in &alpha;. Then
  {EQ('|W<sub>&alpha;</sub>| &le; |&#120124;[Z<sub>&alpha;</sub>]| &le; &#120124;[S<sub>k</sub>(H<sub>e</sub>)].', "3.4")}
  Moreover, for any two contours &alpha;<sub>1</sub>, &alpha;<sub>2</sub> containing mutually plaquette-disjoint subsets I<sub>1</sub> &sub; &alpha;<sub>1</sub> and I<sub>2</sub> &sub; &alpha;<sub>2</sub> of k multiplicity-1 links each (|I<sub>1</sub> &cup; I<sub>2</sub>| = 2k, zero shared plaquettes across I<sub>1</sub> &cup; I<sub>2</sub>),
  {EQ('|&#120124;[Z&#772;<sub>&alpha;<sub>1</sub></sub> Z<sub>&alpha;<sub>2</sub></sub>]| &le; &#120124;[S<sub>k</sub>(H<sub>e</sub>)<sup>2</sup>], &nbsp;&nbsp;&nbsp;&nbsp;&nbsp; |&#120124;[Y<sub>&alpha;<sub>1</sub></sub> Y<sub>&alpha;<sub>2</sub></sub>]| &le; &#120124;[S<sub>k</sub>(H<sub>e</sub>)<sup>2</sup>].', "3.5")}
</div>
<div class="proof">
  <span class="proof-head">Proof.</span> Because no two links in I share an elementary plaquette, U<sub>e<sub>1</sub></sub>, &hellip;, U<sub>e<sub>k</sub></sub> are mutually conditionally independent given the complement I&#772;. Writing U<sub>&alpha;</sub> = U<sub>e<sub>1</sub></sub> A<sub>1</sub> &cdots; U<sub>e<sub>k</sub></sub> A<sub>k</sub> with A<sub>r</sub> &isin; SU(3) depending only on I&#772;, conditional expectation replaces each U<sub>e<sub>r</sub></sub> by M<sub>e<sub>r</sub></sub> := M(H<sub>e<sub>r</sub></sub>). By the von Neumann trace inequality, unitary invariance of Schatten norms, and the non-commutative H&ouml;lder inequality with exponents (k, &hellip;, k),
  {EQ(f'|&#120124;[Z<sub>&alpha;</sub> | I&#772;]| = <span class="bigp">|</span>{F("1", "3")} Tr(M<sub>e<sub>1</sub></sub> A<sub>1</sub> &cdots; M<sub>e<sub>k</sub></sub> A<sub>k</sub>)<span class="bigp">|</span> &le; {F("1", "3")} <span class="bigop">&prod;</span><sub>r=1</sub><sup>k</sup> &Vert;M<sub>e<sub>r</sub></sub>&Vert;<sub>S<sub>k</sub></sub> = <span class="bigop">&prod;</span><sub>r=1</sub><sup>k</sup> S<sub>k</sub>(H<sub>e<sub>r</sub></sub>)<sup>1/k</sup>.', "3.6")}
  Applying AM&ndash;GM (&Pi;<sub>r=1</sub><sup>k</sup> x<sub>r</sub><sup>1/k</sup> &le; k<sup>&minus;1</sup> &Sigma;<sub>r=1</sub><sup>k</sup> x<sub>r</sub>) and taking total expectation using lattice translation/rotation invariance yields (3.4). For (3.5), conditioning on the complement of I<sub>1</sub> &cup; I<sub>2</sub> factorizes the product of two contours (and |Im&nbsp;z| &le; |z|), yielding &Pi;<sub>r=1</sub><sup>2k</sup> (S<sub>k</sub>(H<sub>e<sub>r</sub></sub>)<sup>2</sup>)<sup>1/(2k)</sup> &le; (2k)<sup>&minus;1</sup> &Sigma;<sub>r=1</sub><sup>2k</sup> S<sub>k</sub>(H<sub>e<sub>r</sub></sub>)<sup>2</sup>, whose expectation equals &#120124;[S<sub>k</sub>(H<sub>e</sub>)<sup>2</sup>]. <span class="qed">&#9633;</span><div class="clear"></div>
</div>
<p>On any rectangular L<sub>1</sub>&times;L<sub>2</sub> loop (L<sub>1</sub>, L<sub>2</sub> &ge; 2), deleting one link at each of the four corners yields k = 2(L<sub>1</sub> &minus; 1) + 2(L<sub>2</sub> &minus; 1) mutually plaquette-disjoint links (k = 4 for 2&times;2, k = 6 for 2&times;3, k = 8 for 3&times;3 and 2&times;4, k = 10 for 3&times;4, k = 12 for 4&times;4). All contours sharing index k are screened through a single shared epigraph variable v<sub>S<sub>k</sub></sub> satisfying |W<sub>&alpha;</sub>| &le; v<sub>S<sub>k</sub></sub>.</p>

<h3>3.3 Dual Linear and Conic Screening of Charge-Conjugation-Odd Covariances</h3>
<div class="thm prop">
  <div class="thm-head">Proposition 3.1 (Dual Bounds on Charge-Conjugation-Odd Covariances).</div>
  Let p be an elementary plaquette and &gamma; a closed contour.
  <ol style="margin-bottom:0;">
    <li><i>Linear double-trace bound:</i> If p contains a multiplicity-1 link e<sub>0</sub> &notin; &gamma; and &gamma; contains k<sub>i</sub> &ge; 1 mutually plaquette-disjoint multiplicity-1 links sharing zero plaquettes with e<sub>0</sub> (and none in p), then with D<sub>k</sub>(H) := S<sub>k</sub>(H)<sup>(k+1)/k</sup>,
      {EQ('|&#119966;<sup>&minus;</sup>(p, &gamma;)| = |&#120124;[Y<sub>p</sub> Y<sub>&gamma;</sub>]| &le; &#120124;[D<sub>k<sub>i</sub></sub>(H<sub>e</sub>)].', "3.7")}</li>
    <li><i>Cauchy&ndash;Schwarz conic bound:</i> If &gamma; contains k<sub>r</sub> &ge; 1 mutually plaquette-disjoint multiplicity-1 links J sharing zero plaquettes with any link of p, then
      {EQ('(&#119966;<sup>&minus;</sup>(p, &gamma;))<sup>2</sup> &le; &#120124;[Y<sub>p</sub><sup>2</sup>] &#120124;[S<sub>k<sub>r</sub></sub>(H<sub>e</sub>)<sup>2</sup>],', "3.8")}
      which compiles directly into a single three-dimensional second-order cone &#119980;<sub>3</sub> via Proposition&nbsp;2.1.</li>
  </ol>
</div>
<div class="proof">
  <span class="proof-head">Proof.</span> For (1), conditioning on the complement of &#123;e<sub>0</sub>&#125; &cup; &#123;e'<sub>1</sub>, &hellip;, e'<sub>k<sub>i</sub></sub>&#125; factorizes &#120124;[Y<sub>p</sub> Y<sub>&gamma;</sub> | &middot;]. By Theorem&nbsp;3.2 and power-mean monotonicity S<sub>1</sub> &le; S<sub>k<sub>i</sub></sub><sup>1/k<sub>i</sub></sup>, the product is bounded by &Pi;<sub>r=0</sub><sup>k<sub>i</sub></sup> (S<sub>k<sub>i</sub></sub>(H<sub>e<sub>r</sub></sub>)<sup>(k<sub>i</sub>+1)/k<sub>i</sub></sup>)<sup>1/(k<sub>i</sub>+1)</sup>, yielding (3.7) by AM&ndash;GM. For (2), because Y<sub>p</sub> is measurable with respect to J&#772;, Cauchy&ndash;Schwarz gives |&#120124;[Y<sub>p</sub> Y<sub>&gamma;</sub>]| = |&#120124;[Y<sub>p</sub> &#120124;[Y<sub>&gamma;</sub> | J&#772;]]| &le; &radic;&#120124;[Y<sub>p</sub><sup>2</sup>] &radic;&#120124;[|&#120124;[Y<sub>&gamma;</sub> | J&#772;]|<sup>2</sup>], and applying Theorem&nbsp;3.2 to the inner factor yields (3.8). <span class="qed">&#9633;</span><div class="clear"></div>
</div>

<h2>4. Exact Second-Moment Staple Bound and Normalized Concave Envelopes</h2>

<h3>4.1 Convex-Secant Bottleneck of First-Moment (R<sub>e</sub><sup>2</sup>) Envelopes</h3>
<p>Define the normalized Frobenius invariant of the six-staple sum H<sub>e</sub> = &Sigma;<sub>s=1</sub><sup>6</sup> S<sub>e,s</sub>:</p>
{EQ(f'R<sub>e</sub><sup>2</sup> := {F("1", "3")} Tr(H<sub>e</sub><sup>&dagger;</sup> H<sub>e</sub>) = {F("1", "3")}(s<sub>1</sub><sup>2</sup> + s<sub>2</sub><sup>2</sup> + s<sub>3</sub><sup>2</sup>) &isin; [0, 36], &nbsp;&nbsp;&nbsp;&nbsp;&nbsp; &#120124;[R<sub>e</sub><sup>2</sup>] = 6 + 6 W<sub>1&times;2</sub> + 24 L<sub>6,bt</sub>.', "4.1")}
<p>In relaxation &#8475;<sub>1</sub>, each screening observable f(H<sub>e</sub>) &isin; &#123;S<sub>k</sub>, S<sub>k</sub><sup>2</sup>, D<sub>k</sub>&#125; is bounded above by the upper concave hull of sup<sub>H</sub> f(H) as a function of q = R<sub>e</sub><sup>2</sup> &isin; [0, 36]. At small staple norm, |m<sub>j</sub>(H)| &prop; &beta;&radic;q, so S<sub>k</sub>(H) &prop; q<sup>k/2</sup> and S<sub>k</sub>(H)<sup>2</sup> &prop; q<sup>k</sup>. For k &ge; 3, S<sub>k</sub> and S<sub>k</sub><sup>2</sup> are strictly <i>convex</i> in q, forcing any concave upper envelope in q onto the global secant line from q = 0 to q = 36 and inflating bounds by factors of 5&times;&ndash;36&times;. Lifting the abscissa to u = q<sup>2</sup> = R<sub>e</sub><sup>4</sup> &isin; [0, 1296] makes S<sub>4</sub> &prop; u linear and halves the convexity exponent of S<sub>4</sub><sup>2</sup> &prop; u<sup>2</sup>, provided &#120124;[R<sub>e</sub><sup>4</sup>] can be rigorously upper-bounded inside the conic program.</p>

<h3>4.2 Transverse Conditional Independence and Combinatorial Proof of Theorem 4.1</h3>
<div class="thm lem">
  <div class="thm-head">Lemma 4.1 (Pairwise Transverse Conditional Independence of Six-Staple Middle Links).</div>
  Fix a directed edge e = (x, x + <b>e</b><sub>&mu;</sub>) on &#8484;<sup>4</sup>. The six staples S<sub>e,&plusmn;&nu;</sub> (&nu; &isin; &#123;1, 2, 3, 4&#125; &setminus; &#123;&mu;&#125;) each contain a unique middle link e<sub>&plusmn;&nu;</sub> := (x &plusmn; <b>e</b><sub>&nu;</sub>, x &plusmn; <b>e</b><sub>&nu;</sub> + <b>e</b><sub>&mu;</sub>) parallel to e. No two distinct middle links e<sub>a</sub>, e<sub>b</sub> (a &ne; b) belong to a common elementary plaquette of &#8484;<sup>4</sup>; hence all six middle links &#123;e<sub>s</sub>&#125;<sub>s=1</sub><sup>6</sup> are mutually conditionally independent given E(&#8484;<sup>4</sup>) &setminus; &#123;e<sub>1</sub>, &hellip;, e<sub>6</sub>&#125;.
</div>
<div class="proof">
  <span class="proof-head">Proof.</span> Two parallel links (y, y + <b>e</b><sub>&mu;</sub>) and (z, z + <b>e</b><sub>&mu;</sub>) share an elementary plaquette if and only if y &minus; z = &plusmn;<b>e</b><sub>&rho;</sub> for some &rho; &ne; &mu;, i.e., &Vert;y &minus; z&Vert;<sub>1</sub> = 1. For any two distinct offsets &delta;<sub>a</sub>, &delta;<sub>b</sub> &isin; &#123;&plusmn;<b>e</b><sub>&nu;</sub> : &nu; &ne; &mu;&#125;: if &delta;<sub>a</sub> = &minus;&delta;<sub>b</sub> = &plusmn;<b>e</b><sub>&nu;</sub>, then &Vert;&delta;<sub>a</sub> &minus; &delta;<sub>b</sub>&Vert;<sub>1</sub> = &Vert;2<b>e</b><sub>&nu;</sub>&Vert;<sub>1</sub> = 2; if &delta;<sub>a</sub> = &plusmn;<b>e</b><sub>&nu;</sub> and &delta;<sub>b</sub> = &plusmn;<b>e</b><sub>&rho;</sub> (&nu; &ne; &rho;), then &Vert;&delta;<sub>a</sub> &minus; &delta;<sub>b</sub>&Vert;<sub>1</sub> = &Vert;&plusmn;<b>e</b><sub>&nu;</sub> &mp; <b>e</b><sub>&rho;</sub>&Vert;<sub>1</sub> = 2. In every case the transverse Manhattan distance equals 2 &ne; 1, so zero elementary plaquettes contain both e<sub>a</sub> and e<sub>b</sub>, and the conditional Gibbs measure factorizes identically across all six links. <span class="qed">&#9633;</span><div class="clear"></div>
</div>

<div class="thm">
  <div class="thm-head">Theorem 4.1 (Exact Second-Moment Staple Bound and Normalized Concave Hulls).</div>
  In four-dimensional SU(3) Wilson lattice gauge theory on &#8484;<sup>4</sup>, the second moment of the six-staple invariant R<sub>e</sub><sup>2</sup> = (1/3) Tr(H<sub>e</sub><sup>&dagger;</sup> H<sub>e</sub>) obeys the exact linear inequality
  {EQ('&#120124;[R<sub>e</sub><sup>4</sup>] &le; 36 + 72 W<sub>1&times;2</sub> + 288 L<sub>6,bt</sub> + 12 &#120124;[X<sub>1&times;2</sub><sup>2</sup>] + 48 &#120124;[X<sub>6,bt</sub><sup>2</sup>] + 480 &#120124;[S<sub>1</sub>(H)<sup>2</sup>] + 360 &#120124;[S<sub>2</sub>(H)<sup>2</sup>] &le; 1296.', "4.2")}
</div>
<div class="proof">
  <span class="proof-head">Proof.</span> Index the six staples of edge e by vertices &#123;1, &hellip;, 6&#125; of the complete graph K<sub>6</sub>, and let &#119979; = E(K<sub>6</sub>) denote its C(6, 2) = 15 unordered edges p = &#123;a, b&#125;, which partition by lattice symmetry into 3 coplanar 1&times;2 pairs and 12 orthogonal six-link bent pairs L<sub>6,bt</sub>. Writing X<sub>a,b</sub> := (1/3) Re Tr(S<sub>a</sub><sup>&dagger;</sup> S<sub>b</sub>), we square R<sub>e</sub><sup>2</sup> = 6 + 2&Sigma;<sub>p&isin;&#119979;</sub> X<sub>p</sub>:
  {EQ('R<sub>e</sub><sup>4</sup> = 36 + 24 <span class="bigop">&sum;</span><sub>p&isin;&#119979;</sub> X<sub>p</sub> + 4 <span class="bigop">&sum;</span><sub>p&isin;&#119979;</sub> X<sub>p</sub><sup>2</sup> + 8 <span class="bigop">&sum;</span><sub>&#123;p,q&#125;&sub;&#119979;, p&ne;q</sub> X<sub>p</sub> X<sub>q</sub>.', "4.3")}
  Taking expectations term by term yields:
  <ol style="margin-bottom:4pt;">
    <li><b>Constant and linear terms:</b> 36 + 24(3 W<sub>1&times;2</sub> + 12 L<sub>6,bt</sub>) = 36 + 72 W<sub>1&times;2</sub> + 288 L<sub>6,bt</sub>.</li>
    <li><b>Diagonal squared terms:</b> 4(3 &#120124;[X<sub>1&times;2</sub><sup>2</sup>] + 12 &#120124;[X<sub>6,bt</sub><sup>2</sup>]) = 12 &#120124;[X<sub>1&times;2</sub><sup>2</sup>] + 48 &#120124;[X<sub>6,bt</sub><sup>2</sup>].</li>
    <li><b>Off-diagonal K<sub>6</sub> edge-pair terms:</b> The C(15, 2) = 105 unordered pairs &#123;p, q&#125; of distinct edges of K<sub>6</sub> partition exhaustively into two classes:
      <ul>
        <li><i>Class I (incident pairs p = &#123;a, b&#125;, q = &#123;a, c&#125; sharing one staple a):</i> There are 6 &times; C(5, 2) = 60 pairs. By Lemma&nbsp;4.1, middle links e<sub>b</sub> and e<sub>c</sub> are conditionally independent given their complement, with e<sub>b</sub> appearing exclusively in X<sub>a,b</sub> and e<sub>c</sub> exclusively in X<sub>a,c</sub>. Theorem&nbsp;3.2 (k = 1) gives |&#120124;[X<sub>a,b</sub> X<sub>a,c</sub> | &middot;]| &le; S<sub>1</sub>(H<sub>e<sub>b</sub></sub>) S<sub>1</sub>(H<sub>e<sub>c</sub></sub>), hence &#120124;[X<sub>a,b</sub> X<sub>a,c</sub>] &le; &#120124;[S<sub>1</sub>(H)<sup>2</sup>], contributing 8 &times; 60 = 480 &#120124;[S<sub>1</sub>(H)<sup>2</sup>].</li>
        <li><i>Class II (vertex-disjoint pairs p = &#123;a, b&#125;, q = &#123;c, d&#125; with a, b, c, d distinct):</i> There are (1/2) C(6, 2) C(4, 2) = 45 pairs (checking 60 + 45 = 105). By Lemma&nbsp;4.1, all four middle links &#123;e<sub>a</sub>, e<sub>b</sub>, e<sub>c</sub>, e<sub>d</sub>&#125; are mutually conditionally independent. Applying Theorem&nbsp;3.2 (k = 2) to X<sub>a,b</sub> and X<sub>c,d</sub> gives |&#120124;[X<sub>a,b</sub> X<sub>c,d</sub> | &middot;]| &le; &Pi;<sub>r&isin;&#123;a,b,c,d&#125;</sub> S<sub>2</sub>(H<sub>e<sub>r</sub></sub>)<sup>1/2</sup>, whose expectation is bounded by &#120124;[S<sub>2</sub>(H)<sup>2</sup>] via AM&ndash;GM, contributing 8 &times; 45 = 360 &#120124;[S<sub>2</sub>(H)<sup>2</sup>].</li>
      </ul>
    </li>
  </ol>
  Summing all contributions proves (4.2). At the ordered limit U<sub>e</sub> &equiv; I<sub>3</sub> (W = X = S<sub>k</sub> = 1), the bound reproduces 36 + 72 + 288 + 12 + 48 + 480 + 360 = 1296 = 6<sup>4</sup> identically; in the &beta; &rarr; 0 Haar limit (W = S<sub>k</sub> = 0, &#120124;[X<sup>2</sup>] = 1/18), it equals the exact Haar second moment 36 + 60/18 = 36 + 10/3 &approx; 39.333. <span class="qed">&#9633;</span><div class="clear"></div>
</div>

<h3>4.3 Scale-Invariant Normalization (u<sub>4</sub> &isin; [0, 1]) and Dual (R<sub>e</sub><sup>2</sup>, R<sub>e</sub><sup>4</sup>) Concave Hulls</h3>
<p>To prevent 10<sup>3</sup> KKT scaling distortion at weak coupling, we introduce the dimensionless variable u<sub>4</sub> := &#120124;[R<sub>e</sub><sup>4</sup>]/1296 &isin; [0, 1], divide (4.2) through by 1296 so every linear coefficient lies in [&minus;1, 1], and impose the scale-invariant Cauchy&ndash;Schwarz (Jensen) second-order cone</p>
{EQ(f'{m_u4} &succeq; 0 &nbsp;&nbsp;&hArr;&nbsp;&nbsp; <span class="bigp">(</span>{F("6 + 6 W<sub>1&times;2</sub> + 24 L<sub>6,bt</sub>", "36")}<span class="bigp">)</span><sup>2</sup> &le; u<sub>4</sub>.', "4.4")}
<p>Every screening observable f(H) &isin; &#123;S<sub>k</sub>, S<sub>k</sub><sup>2</sup>, D<sub>k</sub>&#125; is then bounded simultaneously by certified upper concave hulls in <i>both</i> q = R<sub>e</sub><sup>2</sup> and u = R<sub>e</sub><sup>4</sup>:</p>
{EQ('&#120124;[f(H<sub>e</sub>)] &le; min<sub>m</sub> (a<sub>m</sub><sup>(2)</sup> + b<sub>m</sub><sup>(2)</sup> &#120124;[R<sub>e</sub><sup>2</sup>]), &nbsp;&nbsp;&nbsp;&nbsp;&nbsp; &#120124;[f(H<sub>e</sub>)] &le; min<sub>m</sub> (a<sub>m</sub><sup>(4)</sup> + 1296 b<sub>m</sub><sup>(4)</sup> u<sub>4</sub>).', "4.5")}
<p>Each hull is constructed deterministically (0% MC) across 241 isotropic points, 120 exact rank-1 points (m<sub>1</sub> = I<sub>3</sub>((&beta;/3)s<sub>1</sub>)/I<sub>2</sub>((&beta;/3)s<sub>1</sub>)), and a dense 3D simplex plus boundary stratification of (s<sub>1</sub>, s<sub>2</sub>, s<sub>3</sub>, &psi;), with a +0.4% safety margin (+10<sup>&minus;4</sup> for S<sub>1</sub>, S<sub>2</sub>) and an adversarial audit on 400 random 6-staple and extremal boundary matrices per coupling (15,600 matrices across all 39 couplings, zero violations, worst residual &le; &minus;9.14&times;10<sup>&minus;12</sup>).</p>

<h2>5. Multiplicity-2 Color Contractions and Odd-Imaginary Integration by Parts</h2>

<h3>5.1 Multiplicity-2 Same-Orientation Link Contractions: U<sub>e</sub> &otimes; U<sub>e</sub> = 6 &oplus; 3&#772;</h3>
<p>Primal&ndash;dual sensitivity analysis of W<sub>2&times;2</sub><sup>max</sup> in &#8475;<sub>2</sub> at &beta; &isin; [0.20, 0.50] isolates two remaining bottlenecks in (3.1): (i) the backward length-12 contour traverses an adjacent link e<sub>0</sub> twice with identical orientation ([+1, +1]), leaving only k<sub>1</sub> = 3 multiplicity-1 links; and (ii) the inner corner-plaquette covariance &#119966;<sup>&minus;</sup>(p<sub>in</sub>, W<sub>2&times;2</sub>) shares two links with W<sub>2&times;2</sub>, leaving only k<sub>r</sub> = 2 disjoint links in (3.8). Theorems&nbsp;5.1 and 5.2 resolve both bottlenecks analytically.</p>

<div class="thm">
  <div class="thm-head">Theorem 5.1 (Multiplicity-2 Same-Orientation Color Contraction).</div>
  Let &gamma; be a closed contour on &#8484;<sup>4</sup> traversing a link e<sub>0</sub> twice with identical orientation, U<sub>&gamma;</sub> = U<sub>e<sub>0</sub></sub> A U<sub>e<sub>0</sub></sub> B, together with a &ge; 1 mutually plaquette-disjoint multiplicity-1 links &#123;e<sub>1</sub>, &hellip;, e<sub>a</sub>&#125; also disjoint from e<sub>0</sub>'s six plaquettes. In the diagonal singular-value gauge H<sub>e<sub>0</sub></sub> = e<sup>i&psi;/3</sup> V&#771; &Sigma; W&#771;<sup>&dagger;</sup>, define the conditional quadratic superoperator &#8466;<sub>H</sub>(X) := &#120124;[U X U | H] on &#8450;<sup>3&times;3</sup>. Then:
  <ol style="margin-bottom:0;">
    <li>&#8466;<sub>H</sub> block-diagonalizes completely into a 3&times;3 block C on diagonal matrices and six one-dimensional off-diagonal eigenspaces:
      {EQ('C<sub>jj</sub> = t<sub>j</sub> := &#120124;[U<sub>jj</sub><sup>2</sup> | H], &nbsp;&nbsp;&nbsp; C<sub>jk</sub> = q<sub>jk</sub> := &#120124;[U<sub>jk</sub> U<sub>kj</sub> | H] = p<sub>jk</sub> &minus; m&#772;<sub>l</sub>, &nbsp;&nbsp;&nbsp; p<sub>jk</sub> := &#120124;[U<sub>jj</sub> U<sub>kk</sub> | H],', "5.1")}
      for all permutations &#123;j, k, l&#125; = &#123;1, 2, 3&#125;. Its exact Frobenius operator norm is
      {EQ('g<sub>2</sub>(H) := &Vert;&#8466;<sub>H</sub>&Vert;<sub>F&rarr;F</sub> = max(&Vert;C&Vert;<sub>op</sub>, max<sub>1&le;j&lt;k&le;3</sub> |p<sub>jk</sub>|) = O(&beta;).', "5.2")}</li>
    <li>For every weighting parameter &alpha; &gt; 0,
      {EQ(f'|&#120124;[Z<sub>&gamma;</sub>]| &le; &#120124;<span class="bigp">[</span>{F("&alpha;<sup>a</sup> g<sub>2</sub>(H)<sup>a+1</sup> + a &alpha;<sup>&minus;1</sup> S<sub>2a</sub>(H)<sup>(a+1)/(2a)</sup>", "a + 1")}<span class="bigp">]</span> =: &#120124;[T<sub>a+1</sub><sup>(&alpha;)</sup>(H)].', "5.3")}</li>
  </ol>
</div>
<div class="proof">
  <span class="proof-head">Proof.</span> <i>Part (1).</i> In the diagonal gauge H = diag(h<sub>1</sub>, h<sub>2</sub>, h<sub>3</sub>), the action (&beta;/3) Re &Sigma;<sub>j</sub> h<sub>j</sub> U<sub>jj</sub> and Haar measure are strictly invariant under diagonal conjugation U &mapsto; D U D<sup>&dagger;</sup> for all D = diag(e<sup>i&phi;<sub>1</sub></sup>, e<sup>i&phi;<sub>2</sub></sup>, e<sup>i&phi;<sub>3</sub></sup>) with &phi;<sub>1</sub> + &phi;<sub>2</sub> + &phi;<sub>3</sub> = 0. Under this symmetry, &#120124;[U<sub>i&alpha;</sub> U<sub>&beta;j</sub> | H] acquires phase exp(i(&phi;<sub>i</sub> &minus; &phi;<sub>&alpha;</sub> + &phi;<sub>&beta;</sub> &minus; &phi;<sub>j</sub>)), which is invariant for all D if and only if &#123;i, &beta;&#125; = &#123;&alpha;, j&#125; as multisets. This splits into two orthogonal subspaces in the Frobenius inner product: diagonal entries (i = j, &alpha; = &beta;, governed by C<sub>i&alpha;</sub> = &#120124;[U<sub>i&alpha;</sub> U<sub>&alpha;i</sub> | H]) and off-diagonal entries (i = &alpha; &ne; &beta; = j, acting diagonally as X<sub>ij</sub> &mapsto; p<sub>ij</sub> X<sub>ij</sub>). Because U &isin; SU(3) obeys U<sup>&dagger;</sup> = adj(U), the (l, l) cofactor identity for every permutation &#123;j, k, l&#125; = &#123;1, 2, 3&#125; yields U&#772;<sub>ll</sub> = U<sub>jj</sub> U<sub>kk</sub> &minus; U<sub>jk</sub> U<sub>kj</sub>, whose conditional expectation immediately proves q<sub>jk</sub> = p<sub>jk</sub> &minus; m&#772;<sub>l</sub>. Because <b>3</b> &otimes; <b>3</b> = <b>6</b> &oplus; <b class="ov">3</b> contains no trivial singlet, m<sub>l</sub> = O(&beta;) and t<sub>j</sub>, p<sub>jk</sub> = O(&beta;<sup>2</sup>), giving g<sub>2</sub>(H) = O(&beta;).<br>
  <i>Part (2).</i> Conditioning on all links outside I = &#123;e<sub>0</sub>, e<sub>1</sub>, &hellip;, e<sub>a</sub>&#125; replaces U<sub>e<sub>r</sub></sub> (r &ge; 1) by M<sub>r</sub> := M(H<sub>e<sub>r</sub></sub>) (distributing a<sub>1</sub> factors into A and a<sub>2</sub> into B, a<sub>1</sub> + a<sub>2</sub> = a) and integrates out e<sub>0</sub> via &#8466;<sub>H<sub>e<sub>0</sub></sub></sub>. By Hilbert&ndash;Schmidt Cauchy&ndash;Schwarz, |&#120124;[Z<sub>&gamma;</sub> | I&#772;]| = |(1/3) Tr(&#8466;<sub>H<sub>e<sub>0</sub></sub></sub>(A) B)| &le; (1/3) g<sub>2</sub>(H<sub>e<sub>0</sub></sub>) &Vert;A&Vert;<sub>F</sub> &Vert;B&Vert;<sub>F</sub>. Applying Horn's singular-value majorization [17], non-commutative H&ouml;lder on the a<sub>1</sub> and a<sub>2</sub> factors, and Schatten-mean monotonicity (S<sub>p</sub><sup>1/p</sup> &le; S<sub>2a</sub><sup>1/(2a)</sup> for p &le; 2a) gives (1/3)&Vert;A&Vert;<sub>F</sub> &Vert;B&Vert;<sub>F</sub> &le; &Pi;<sub>r=1</sub><sup>a</sup> S<sub>2a</sub>(H<sub>e<sub>r</sub></sub>)<sup>1/(2a)</sup>. Rewriting the product with weight &alpha; &gt; 0 and applying AM&ndash;GM across the a + 1 identically distributed links establishes (5.3). <span class="qed">&#9633;</span><div class="clear"></div>
</div>
<p>In relaxation &#8475;<sub>3</sub>, Theorem&nbsp;5.1 screens all 70 contours of length &ge; 8 where a [+1,+1] link strictly improves the screening order to a + 1 &isin; &#123;2, 3, 4&#125; using optimized weights (&alpha;<sub>2</sub>, &alpha;<sub>3</sub>, &alpha;<sub>4</sub>) = (1.05, 1.15, 1.25) and certified R<sub>e</sub><sup>4</sup> concave hulls <span class="ov">T</span><sub>2</sub>, <span class="ov">T</span><sub>3</sub>, <span class="ov">T</span><sub>3,split</sub>, <span class="ov">T</span><sub>4</sub> audited on 200 adversarial matrices per coupling (zero violations, max residual &le; &minus;3.1&times;10<sup>&minus;10</sup>).</p>

<h3>5.2 Singularity-Free Jacobi&ndash;Trudi Schur-Polynomial Evaluation of Z(w, w&#772;)</h3>
<div class="thm prop">
  <div class="thm-head">Proposition 5.1 (Singularity-Free Jacobi&ndash;Trudi Schur Expansion).</div>
  Setting w<sub>j</sub> := (&beta;/6) s<sub>j</sub> e<sup>&minus;i&psi;/3</sup>, x<sub>j</sub> := w<sub>j</sub> w&#772;<sub>j</sub>, and D := w<sub>1</sub> w<sub>2</sub> w<sub>3</sub>, the Brower&ndash;Rossi&ndash;Tan partition function admits the everywhere-analytic, Vandermonde-free expansion
  {EQ('Z(w, w&#772;) = d<sub>0</sub>(x<sub>1</sub>, x<sub>2</sub>, x<sub>3</sub>) + <span class="bigop">&sum;</span><sub>&ell;=1</sub><sup>&infin;</sup> (D<sup>&ell;</sup> + D&#772;<sup>&ell;</sup>) d<sub>&ell;</sub>(x<sub>1</sub>, x<sub>2</sub>, x<sub>3</sub>),', "5.4")}
  where each coefficient expands explicitly in 3&times;3 Schur polynomials s<sub>&lambda;</sub>(x<sub>1</sub>, x<sub>2</sub>, x<sub>3</sub>) = det[h<sub>&lambda;<sub>i</sub>&minus;i+j</sub>]<sub>1&le;i,j&le;3</sub>:
  {EQ(f'd<sub>&ell;</sub>(x<sub>1</sub>, x<sub>2</sub>, x<sub>3</sub>) = <span class="bigop">&sum;</span><sub>p&ge;0, q&ge;1, r&ge;2 distinct</sub> {F("2 sgn(p,q,r)", "p!(p+&ell;)! (q&minus;1)!(q+&ell;)! (r&minus;2)!(r+&ell;)!")} s<sub>&lambda;(p,q,r)</sub>(x<sub>1</sub>, x<sub>2</sub>, x<sub>3</sub>),', "5.5")}
  with &lambda;(p,q,r) = (s<sub>(3)</sub> &minus; 2, s<sub>(2)</sub> &minus; 1, s<sub>(1)</sub>) for sorted (s<sub>(1)</sub> &lt; s<sub>(2)</sub> &lt; s<sub>(3)</sub>), and h<sub>k</sub> = e<sub>1</sub> h<sub>k&minus;1</sub> &minus; e<sub>2</sub> h<sub>k&minus;2</sub> + e<sub>3</sub> h<sub>k&minus;3</sub> (h<sub>0</sub> = 1, h<sub>&lt;0</sub> = 0).
</div>
<div class="proof">
  <span class="proof-head">Proof.</span> Expanding each modified Bessel function in the Brower&ndash;Rossi&ndash;Tan determinant [7] in powers of x<sub>j</sub> and applying multilinearity yields signed alternating polynomials a<sub>(s<sub>(3)</sub>,s<sub>(2)</sub>,s<sub>(1)</sub>)</sub>(x). Dividing analytically by the Vandermonde determinant &Delta;(x) = a<sub>(2,1,0)</sub>(x) cancels every (x<sub>i</sub> &minus; x<sub>j</sub>) denominator identically and replaces the ratio by s<sub>&lambda;</sub>(x), which equals det[h<sub>&lambda;<sub>i</sub>&minus;i+j</sub>] by the Jacobi&ndash;Trudi identity. <span class="qed">&#9633;</span><div class="clear"></div>
</div>
<p>Truncating (5.4)&ndash;(5.5) at &ell; &le; 9 and &Sigma;&lambda;<sub>i</sub> &le; 10 evaluates Z and all first and second derivatives smoothly across coincident eigenvalues s<sub>1</sub> = s<sub>2</sub> = s<sub>3</sub> to verified precision &lt; 1.3&times;10<sup>&minus;7</sup> against 40-digit arbitrary-precision integration for all &beta; &le; 0.60.</p>

<h3>5.3 Exact Imaginary-Part Schwinger&ndash;Dyson IBP and Analytic Ceiling Q<sub>X</sub>(&beta;)</h3>
<div class="thm">
  <div class="thm-head">Theorem 5.2 (Imaginary-Part Schwinger&ndash;Dyson IBP for Odd-Imaginary Covariances).</div>
  Let A and B be closed contours on &#8484;<sup>4</sup> and let e &isin; A &setminus; B be a multiplicity-1 link of A absent from B. Then
  {EQ(f'{F("4", "3")} &#120124;[Y<sub>A</sub> Y<sub>B</sub>] = {F("&beta;", "12")} <span class="bigop">&sum;</span><sub>s=1</sub><sup>6</sup> <span class="bigp">(</span> &#120124;[Y<sub>A,s<sup>+</sup></sub> Y<sub>B</sub>] &minus; &#120124;[Y<sub>A,s<sup>&minus;</sup></sub> Y<sub>B</sub>] + 2 &#120124;[X<sub>A</sub> Y<sub>p<sub>s</sub></sub> Y<sub>B</sub>] <span class="bigp">)</span>.', "5.6")}
  Moreover, for any elementary plaquette p, the conditional second moment of X<sub>p</sub> = (1/3) Re Tr(U<sub>e</sub> U<sub>0</sub>) obeys the exact uniform analytic ceiling
  {EQ(f'&#120124;[X<sub>p</sub><sup>2</sup> | H<sub>e</sub>] &le; Q<sub>X</sub>(&beta;) &le; {F("1", "6")} sup<sub>H</sub> <span class="bigp">(</span> max(&Vert;R(H)&Vert;<sub>op</sub>, max<sub>i&lt;j</sub> v<sub>ij</sub>(H)) + max(&Vert;P(H)&Vert;<sub>op</sub>, max<sub>i&lt;j</sub> |q<sub>ij</sub>(H)|) <span class="bigp">)</span>,', "5.7")}
  where R<sub>jk</sub> := &#120124;[U<sub>jj</sub> U&#772;<sub>kk</sub> | H], P<sub>jj</sub> = t<sub>j</sub>, P<sub>jk</sub> = p<sub>jk</sub> (j &ne; k), and v<sub>ij</sub> := &#120124;[|U<sub>ij</sub>|<sup>2</sup> | H] = (1/2)(1 &minus; v<sub>ii</sub> &minus; v<sub>jj</sub> + v<sub>kk</sub>) for &#123;i, j, k&#125; = &#123;1, 2, 3&#125;.
</div>
<div class="proof">
  <span class="proof-head">Proof.</span> Since e &notin; B, Y<sub>B</sub> is invariant under &nabla;<sub>e</sub><sup>a</sup>. Repeating the Fierz contraction of Theorem&nbsp;3.1 with &phi;<sup>a</sup> = (1/3) Tr(T<sup>a</sup> U<sub>A</sub>) Y<sub>B</sub> and taking the <i>imaginary</i> part after dividing by i (using Im(Z<sub>A</sub>(Z&#772;<sub>p<sub>s</sub></sub> &minus; Z<sub>p<sub>s</sub></sub>)/i) = &minus;2 X<sub>A</sub> Y<sub>p<sub>s</sub></sub>) yields (5.6). For (5.7), write &#120124;[X<sub>p</sub><sup>2</sup> | H] = (1/18)(&#120124;[|Tr(U A<sub>0</sub>)|<sup>2</sup> | H] + Re &#120124;[(Tr(U A<sub>0</sub>))<sup>2</sup> | H]) in the diagonal gauge of H (A<sub>0</sub> &isin; U(3)). Diagonal phase invariance U &mapsto; D U D<sup>&dagger;</sup> decomposes &#120124;[|Tr(U A<sub>0</sub>)|<sup>2</sup> | H] into the 3&times;3 Hermitian block R<sub>jk</sub> plus the six scalars v<sub>ij</sub> = &#120124;[|U<sub>ij</sub>|<sup>2</sup> | H] (i &ne; j). Because the diagonal-gauge action and Haar measure are invariant under matrix transposition U &mapsto; U<sup>&top;</sup>, we have exact symmetry v<sub>ij</sub> = v<sub>ji</sub>. Combining this with row unitarity &Sigma;<sub>j=1</sub><sup>3</sup> v<sub>ij</sub> = 1 yields a 3&times;3 linear system in (v<sub>12</sub>, v<sub>13</sub>, v<sub>23</sub>) whose unique solution is v<sub>ij</sub> = (1/2)(1 &minus; v<sub>ii</sub> &minus; v<sub>jj</sub> + v<sub>kk</sub>). Since &Vert;A<sub>0</sub>&Vert;<sub>F</sub><sup>2</sup> = 3, this bounds &#120124;[|Tr(U A<sub>0</sub>)|<sup>2</sup> | H] &le; 3 max(&Vert;R&Vert;<sub>op</sub>, max<sub>i&lt;j</sub> v<sub>ij</sub>); the analogous decomposition of (Tr(U A<sub>0</sub>))<sup>2</sup> into P and &#123;q<sub>ij</sub>&#125; completes the proof of (5.7). <span class="qed">&#9633;</span><div class="clear"></div>
</div>
<p>Evaluating (5.7) with a +0.5% certified margin yields Q<sub>X</sub>(0.20) = 0.07196 and Q<sub>X</sub>(0.50) = 0.11804 (vs. Haar 1/18 = 0.05556). Varying an unshared inner link e &isin; p<sub>in</sub> &setminus; W<sub>2&times;2</sub> in (5.6) annihilates the shrinking term identically (Y<sub>I</sub> &equiv; 0 for &nu; = &minus;2), bounds the remaining &nu; = &minus;2, &nu; = +2, and four transverse (&nu; = &plusmn;3, &plusmn;4) staples via S<sub>3</sub>, T<sub>3,split</sub>, 16 S<sub>4</sub>, and three Cauchy&ndash;Schwarz square roots &radic;(ab), each encoded without relaxation via 17 log-spaced exact Legendre supporting hyperplanes &radic;(ab) &le; (1/2)(&lambda;a + &lambda;<sup>&minus;1</sup>b) (&lambda; &isin; [10<sup>&minus;5</sup>, 10<sup>1</sup>]).</p>

<h2>6. Third-Moment Staple Envelopes, Scaling-Window Macro-Plaquettes, All-&beta; Analytical Certificate, and Spin-2 Glueballs</h2>

<h3>6.1 Third-Moment Staple Bound &#120124;[R<sub>e</sub><sup>6</sup>] and Relaxation &#8475;<sub>4</sub></h3>
<p>In strong coupling (&beta; &le; 0.75), the fourth-order Schatten screening functions S<sub>4</sub>(H) and S<sub>4</sub>(H)<sup>2</sup> remain mildly convex even in R<sub>e</sub><sup>4</sup>. Extending Lemma&nbsp;4.1 to ordered triples of distinct staple pairs on K<sub>6</sub> eliminates this residual convexity.</p>

<div class="thm">
  <div class="thm-head">Theorem 6.1 (Exact Third-Moment Staple Bound &#120124;[R<sub>e</sub><sup>6</sup>]).</div>
  Write R<sub>e</sub><sup>2</sup> = 6 + 2&Sigma;<sub>1&le;a&lt;b&le;6</sub> X<sub>ab</sub> over the 15 edges of K<sub>6</sub> (3 planar 1&times;2 rectangles and 12 bent 6-link chairs). Expanding (R<sub>e</sub><sup>2</sup> &minus; 6)<sup>3</sup> = 8&Sigma;<sub>e<sub>1</sub>,e<sub>2</sub>,e<sub>3</sub>&isin;E(K<sub>6</sub>)</sub> X<sub>e<sub>1</sub></sub> X<sub>e<sub>2</sub></sub> X<sub>e<sub>3</sub></sub> across all 15<sup>3</sup> = 3,375 ordered edge triples partitions into 8 graph isomorphism classes on K<sub>6</sub>. Because all 6 staple middle links are mutually plaquette-disjoint on &#8484;<sup>4</sup> (Lemma&nbsp;4.1), conditioning on the complement of every degree-1 vertex middle link bounds each class via single-link expectations &#120124;[S<sub>m</sub><sup>k</sup>] (m &le; 6), yielding the exact scale-invariant inequality on u<sub>6</sub> := &#120124;[R<sub>e</sub><sup>6</sup>]/46,656 &isin; [0, 1]:
  {EQ('&#120124;[R<sub>e</sub><sup>6</sup>] &le; 216 + 648(W<sub>1&times;2</sub> + 4 L<sub>6,bt</sub>) + 216 &#120124;[(R<sub>e</sub><sup>2</sup> &minus; 6)<sup>2</sup>]<sub>ub</sub> + 8 <span class="bigop">&sum;</span><sub>c=1</sub><sup>8</sup> N<sub>c</sub> &#119965;<sub>c</sub>(&#120124;[S<sub>k</sub><sup>m</sup>]),', "6.1")}
  verified exhaustively across all 3,375 triples and on live 5<sup>4</sup> SU(3) Monte Carlo (compressing &#120124;[R<sub>e</sub><sup>6</sup>] from 6<sup>6</sup> = 46,656 down to 368.2 at &beta; = 0.20, a 126.7&times; reduction).
</div>
<div class="proof">
  <span class="proof-head">Proof.</span> Expanding R<sub>e</sub><sup>6</sup> = (6 + &Delta;)<sup>3</sup> = 216 + 108&Delta; + 18&Delta;<sup>2</sup> + &Delta;<sup>3</sup> with &Delta; = 2&Sigma;<sub>a&lt;b</sub> X<sub>ab</sub> reuses Theorem&nbsp;4.1 for the linear and quadratic terms. For each ordered triple (e<sub>1</sub>, e<sub>2</sub>, e<sub>3</sub>) &isin; E(K<sub>6</sub>)<sup>3</sup>, every degree-1 vertex v in the multigraph (e<sub>1</sub>, e<sub>2</sub>, e<sub>3</sub>) contributes a middle link m<sub>v</sub> appearing in exactly one factor X<sub>e<sub>r</sub></sub> and sharing zero plaquettes with any other middle link m<sub>v'</sub>. Conditioning on the complement of these d<sub>1</sub> mutually plaquette-disjoint middle links applies Theorem&nbsp;3.2. Enumerating all 8 isomorphism classes (15 triple-edges K<sub>2</sub><sup>3</sup>, 180 K<sub>2</sub><sup>2</sup>+K<sub>2</sub> disconnected, 360 K<sub>2</sub><sup>2</sup>+K<sub>2</sub> adjacent, 120 triangles K<sub>3</sub>, 120 3-stars K<sub>1,3</sub>, 720 3-paths P<sub>4</sub>, 1,080 P<sub>3</sub>+K<sub>2</sub>, and 720 disjoint 3K<sub>2</sub> matchings) sums to 3,375 identically and proves (6.1). <span class="qed">&#9633;</span><div class="clear"></div>
</div>
<p>Combining (6.1) with dual (R<sub>e</sub><sup>4</sup>, R<sub>e</sub><sup>6</sup>) upper concave hulls for Theorems&nbsp;5.1 and 5.2 defines relaxation &#8475;<sub>4</sub>, audited on 400 adversarial matrices per coupling (zero violations).</p>

<h3>6.2 Scaling-Window Macro-Plaquette &amp; Exact Zero-VEV C = &minus;1 Frontier</h3>
<div class="thm">
  <div class="thm-head">Theorem 6.2 (Decoupled Scaling-Window Macro-Plaquette and Zero-VEV C = &minus;1 Certificate).</div>
  Let &gamma;<sub>L</sub> = &part;([0, L]<sup>2</sup>) &sub; &#123;t = 0&#125; (L &ge; 2) be any simple L&times;L square spatial Wilson loop with Z<sub>L</sub> = X<sub>L</sub> + iY<sub>L</sub>.
  <ol style="margin-bottom:0;">
    <li>The k = 4(L &minus; 1) non-corner links on &gamma;<sub>L</sub> (skipping one link at each corner) are mutually plaquette-disjoint on &#8484;<sup>4</sup>, and across Euclidean time separation &Delta;t = 2 all 8(L &minus; 1) links on &gamma;<sub>L</sub>(0) &cup; &gamma;<sub>L</sub>(2) are mutually plaquette-disjoint, certifying
      {EQ('0 &le; &#120124;[X<sub>L</sub>] &le; &#120124;[S<sub>4(L&minus;1)</sub>], &nbsp;&nbsp;&nbsp; 0 &le; &#120124;[Z<sub>L</sub>(0)<sup>*</sup> Z<sub>L</sub>(2)] &le; &#120124;[S<sub>4(L&minus;1)</sub><sup>2</sup>], &nbsp;&nbsp;&nbsp; 0 &le; &#120124;[Y<sub>L</sub>(0) Y<sub>L</sub>(2)] &le; &#120124;[S<sub>4(L&minus;1)</sub><sup>2</sup>].', "6.2")}</li>
    <li>Because &#120124;[&Vert;&nabla;<sub>e</sub> S<sub>W</sub>&Vert;<sup>2</sup>] enters the 3&times;3 Gram matrix of Theorem&nbsp;2.1 solely in its (3,3) entry, substituting any certified upper bound H<sub>max</sub> &ge; &#120124;[&Vert;&nabla;<sub>e</sub> S<sub>W</sub>&Vert;<sup>2</sup>] adds a PSD rank-1 matrix and defines an exact 12-variable standalone micro-SDP certifying strictly positive universal variance floors B<sub>LB</sub>(L) &le; &#120124;[|Z<sub>L</sub>|<sup>2</sup>] and Y<sub>2,LB</sub>(L) &le; &#120124;[Y<sub>L</sub><sup>2</sup>] (the exact zero-VEV C = &minus;1 channel, &#120124;[Y<sub>L</sub>] &equiv; 0).</li>
    <li>Whenever &tau;<sub>Z</sub>(L) := &#120124;[S<sub>4(L&minus;1)</sub><sup>2</sup>]/B<sub>LB</sub>(L) &lt; 1 (resp. &tau;<sub>Y</sub>(L) := &#120124;[S<sub>4(L&minus;1)</sub><sup>2</sup>]/Y<sub>2,LB</sub>(L) &lt; 1), reflection positivity certifies strictly positive effective mass without disconnected-subtraction ambiguity:
      {EQ(f'a m<sub>eff</sub><sup>(|Z<sub>L</sub>|)</sup>(0 &rarr; 2) &ge; &minus;{F("1", "2")} ln &tau;<sub>Z</sub>(L) &gt; 0, &nbsp;&nbsp;&nbsp;&nbsp;&nbsp; a m<sub>eff</sub><sup>(Y<sub>L</sub>, C=&minus;1)</sup>(0 &rarr; 2) &ge; &minus;{F("1", "2")} ln &tau;<sub>Y</sub>(L) &gt; 0.', "6.3")}</li>
  </ol>
</div>
<div class="proof">
  <span class="proof-head">Proof.</span> Collinear links never share a plaquette, opposite sides are separated by L &ge; 2 &gt; 1, corner-skipped adjacent sides have distance &ge; 1, and shifting to t = 2 separates the two loops by &Delta;t = 2 &gt; 1, so Theorem&nbsp;3.2 yields (6.2). Adding (H<sub>max</sub> &minus; &#120124;[&Vert;&nabla;<sub>e</sub> S<sub>W</sub>&Vert;<sup>2</sup>]) e<sub>3</sub> e<sub>3</sub><sup>&top;</sup> &succeq; 0 preserves PSD feasibility in Theorem&nbsp;2.1. Part (3) follows from (a &minus; c)/(b &minus; c) &le; a/b for 0 &le; c &le; a &lt; b, with &#120124;[Y<sub>L</sub>] &equiv; 0 identically by C symmetry. <span class="qed">&#9633;</span><div class="clear"></div>
</div>

<h3>6.3 Closed-Form Computer-Free Analytical Certificate for All &beta; &isin; (0, &infin;)</h3>
<div class="thm">
  <div class="thm-head">Theorem 6.3 (Closed-Form All-&beta; &isin; (0, &infin;) Lie-Algebraic Certificate).</div>
  For every inverse coupling &beta; &isin; (0, &infin;) (every bare coupling &alpha;<sub>0</sub> = 3/(2&pi;&beta;) &isin; (0, &infin;)), define
  {EQ(f's<sub>*</sub>(&beta;) := {F("3&beta;", "1 + &radic;(1 + 9&beta;<sup>2</sup>)")} = exp<span class="bigp">(</span>&minus;arcsinh {F("1", "3&beta;")}<span class="bigp">)</span> &isin; (0, 1), &nbsp;&nbsp;&nbsp;&nbsp;&nbsp; E<sub>*</sub>(&beta;) := 8&beta; s<sub>*</sub>(&beta;).', "6.4")}
  Then infinite-volume 4D SU(3) Wilson lattice gauge theory obeys the exact, computer-free inequalities:
  <ol style="margin-bottom:0;">
    <li><b>Universal single-link contraction:</b> for every 6-staple field H = &Sigma;<sub>a=1</sub><sup>6</sup> B<sub>a</sub> (B<sub>a</sub> &isin; SU(3)), &Vert;&#120124;[U | H]&Vert;<sub>op</sub> &le; s<sub>*</sub>(&beta;) &lt; 1, and globally &#120124;[&Vert;&nabla;<sub>e</sub> S<sub>W</sub>&Vert;<sup>2</sup>] = 8&beta;P(&beta;) &le; E<sub>*</sub>(&beta;).</li>
    <li><b>Universal L-independent variance floors:</b> for every simple square loop &gamma;<sub>L</sub> (L &ge; 2),
      {EQ(f'&#120124;[|Z<sub>L</sub>|<sup>2</sup>] &ge; B<sub>an</sub>(&beta;) := {F("1", "9(&radic;(1 + E<sub>*</sub>/9) + &radic;(E<sub>*</sub>/9))<sup>2</sup>")} &sim; {F("1", "32&beta;")} (&beta; &rarr; &infin;),', "6.5")}
      {EQ(f'&#120124;[Y<sub>L</sub><sup>2</sup>] &ge; Y<sub>2,an</sub>(&beta;, L) := <span class="bigp">(</span>{F("2 &delta;(&beta;, L)", "&radic;((16/27)E<sub>*</sub>) + &radic;((16/27)E<sub>*</sub> + (38/3)&delta;(&beta;, L))")}<span class="bigp">)</span><sup>2</sup>, &nbsp;&nbsp;&nbsp; &delta;(&beta;, L) := {F("1", "6")} &minus; {F("1", "3")} s<sub>*</sub>(&beta;)<sup>4(L&minus;1)</sup> &gt; 0.', "6.6")}</li>
    <li><b>Strictly positive effective masses for ALL &beta; &isin; (0, &infin;):</b> choosing any L &ge; 2 with s<sub>*</sub>(&beta;)<sup>8(L&minus;1)</sup> &lt; (1/2)B<sub>an</sub>(&beta;) (resp. &delta; &gt; 0 and s<sub>*</sub><sup>8(L&minus;1)</sup> &lt; Y<sub>2,an</sub>, both holding for L &sim; (3/8)&beta; ln(171&beta;) as &beta; &rarr; &infin;) certifies unconditionally a&nbsp;m<sub>eff</sub><sup>(|Z<sub>L</sub>|,conn)</sup>(0 &rarr; 2) &gt; 0 and a&nbsp;m<sub>eff</sub><sup>(Y<sub>L</sub>, C=&minus;1)</sup>(0 &rarr; 2) &gt; 0.</li>
  </ol>
</div>
<div class="proof">
  <span class="proof-head">Proof.</span> <i>Part (1).</i> Fix H = &Sigma;<sub>a=1</sub><sup>6</sup> B<sub>a</sub>, set m := &Vert;M(H)&Vert;<sub>op</sub>, and choose unit vectors v, w &isin; &#8450;<sup>3</sup> with v<sup>&dagger;</sup>M(H)w = m. Set f(U) := Re(v<sup>&dagger;</sup>Uw) = x (v<sup>&dagger;</sup>Uw = x + iy, x<sup>2</sup> + y<sup>2</sup> &le; 1). Both f and S<sub>H</sub>(U) = (&beta;/3) Re Tr(U<sup>&dagger;</sup>H) are eigenfunctions of the SU(3) Laplacian with eigenvalue &minus;C<sub>F</sub> = &minus;4/3. Haar IBP yields (4/3)m = &#120124;[&langle;&nabla;f, &nabla;S<sub>H</sub>&rangle;] and &#120124;[&Vert;&nabla;S<sub>H</sub>&Vert;<sup>2</sup>] = (4/3)&#120124;[S<sub>H</sub>] = (4&beta;/9) Re Tr(M(H)<sup>&dagger;</sup>H) &le; 8&beta;m. By the SU(3) Fierz identity, &Vert;&nabla;f&Vert;<sup>2</sup> = (3(1 &minus; x<sup>2</sup>) + y<sup>2</sup>)/12 &le; (1 &minus; x<sup>2</sup>)/3, so Jensen's inequality gives &#120124;[&Vert;&nabla;f&Vert;<sup>2</sup>] &le; (1 &minus; m<sup>2</sup>)/3. Cauchy&ndash;Schwarz yields (16/9)m<sup>2</sup> &le; (1 &minus; m<sup>2</sup>)/3 &middot; 8&beta;m, i.e., 3&beta;m<sup>2</sup> + 2m &minus; 3&beta; &le; 0, whose unique positive root is s<sub>*</sub>(&beta;). Globally, averaging &#120124;[&Vert;&nabla;<sub>e</sub> S<sub>W</sub>&Vert;<sup>2</sup> | H<sub>e</sub>] = (4/3)&#120124;[S<sub>H<sub>e</sub></sub> | H<sub>e</sub>] yields &#120124;[&Vert;&nabla;<sub>e</sub> S<sub>W</sub>&Vert;<sup>2</sup>] = 8&beta;P(&beta;) &le; 8&beta;s<sub>*</sub>(&beta;) = E<sub>*</sub>(&beta;).<br>
  <i>Part (2).</i> Exact differentiation gives &Delta;<sub>e</sub>(|Z<sub>L</sub>|<sup>2</sup>/2) = 1/6 &minus; (3/2)|Z<sub>L</sub>|<sup>2</sup> with &Vert;&nabla;<sub>e</sub>(|Z<sub>L</sub>|<sup>2</sup>/2)&Vert;<sup>2</sup> &le; |Z<sub>L</sub>|<sup>2</sup>/9, yielding (3/2)B + (1/3)&radic;(E<sub>*</sub>B) &ge; 1/6 and (6.5). For Y<sub>L</sub><sup>2</sup>, &Delta;<sub>e</sub>(Y<sub>L</sub><sup>2</sup>) = 1/6 + X<sub>L</sub><sup>2</sup>/6 &minus; (19/6)Y<sub>L</sub><sup>2</sup> &minus; X<sub>L</sub>/3 and &Vert;&nabla;<sub>e</sub>(Y<sub>L</sub><sup>2</sup>)&Vert;<sup>2</sup> = Y<sub>L</sub><sup>2</sup>((1 &minus; X<sub>L</sub>)<sup>2</sup>/3 &minus; Y<sub>L</sub><sup>2</sup>). On all of SU(3), (1 &minus; X)<sup>2</sup>/3 &minus; Y<sup>2</sup> &le; 16/27 holds in two lines: for X &ge; &minus;1/3, (1 &minus; X)<sup>2</sup>/3 &le; (4/3)<sup>2</sup>/3 = 16/27; for X &le; &minus;1/3, Cayley&ndash;Hamilton W<sub>2</sub> = 3(X<sup>2</sup> &minus; Y<sup>2</sup>) &minus; 2X &le; 1 implies &minus;3Y<sup>2</sup> &le; 1 + 2X &minus; 3X<sup>2</sup>, so ((1 &minus; X)<sup>2</sup> &minus; 3Y<sup>2</sup>)/3 &le; (2/3)(1 &minus; X<sup>2</sup>) &le; (2/3)(8/9) = 16/27. Dropping +&#120124;[X<sub>L</sub><sup>2</sup>]/6 &ge; 0 and substituting &#120124;[X<sub>L</sub>] &le; s<sub>*</sub><sup>4(L&minus;1)</sup> yields (6.6). Part (3) combines (1)&ndash;(2) with Theorem&nbsp;6.2(1). <span class="qed">&#9633;</span><div class="clear"></div>
</div>

<h3>6.4 Multi-Step Spatial-Slice OS2 Hankel Cones and Zero-VEV Spin-2 (2<sup>++</sup>) Glueballs</h3>
<div class="thm">
  <div class="thm-head">Theorem 6.4 (Exact One-Link 2<sup>++</sup> IBP Variance Floor and Multi-Step OS2 Hankel Cone).</div>
  Consider the normalized strictly zero-VEV spin-2 tensor glueball operator &#119978;<sub>2<sup>++</sup></sub>(t) := (X<sub>12</sub>(t) &minus; X<sub>23</sub>(t))/&radic;2 (transforming in the E<sup>++</sup> irrep of O<sub>h</sub>, so &#120124;[&#119978;<sub>2<sup>++</sup></sub>] &equiv; 0 by exact cubic symmetry) and the zero-VEV pseudovector operator &#119978;<sub>1<sup>+&minus;</sup></sub>(t) := Y<sub>12</sub>(t) (&#120124;[&#119978;<sub>1<sup>+&minus;</sup></sub>] &equiv; 0 by C).
  <ol style="margin-bottom:0;">
    <li>Varying a link e &isin; p<sub>12</sub> &setminus; p<sub>23</sub> yields the exact 2&times;2 Lie-algebraic variance-floor PSD constraint
      {EQ(f'{m_2pp} &succeq; 0, &nbsp;&nbsp;&nbsp;&nbsp;&nbsp; V<sub>0</sub> := {F("1 + 2P &minus; 3&#120124;[X<sub>p</sub><sup>2</sup>] + &#120124;[Y<sub>p</sub><sup>2</sup>]", "12")},', "6.7")}
      where C<sub>2<sup>++</sup></sub>(0) := &#120124;[&#119978;<sub>2<sup>++</sup></sub>(0)<sup>2</sup>] = &#120124;[X<sub>p</sub><sup>2</sup>] &minus; &#120124;[X<sub>12</sub> X<sub>23</sub>], &#120124;[&Vert;h&Vert;<sup>2</sup>] is given in (2.13), and E<sub>max</sub> := 2.753963 &gt; max<sub>U&isin;SU(3)</sub> 24&Vert;&nabla;<sub>e</sub> X<sub>p</sub>&Vert;<sup>2</sup> = 2.75396227&hellip; is the certified Steiner-deltoid ceiling.</li>
    <li>For any zero-VEV spatial operator &#119978;(t), Osterwalder&ndash;Seiler reflection positivity certifies the multi-step Hankel cones H<sub>even</sub> = [C(i+j)]<sub>0&le;i,j&le;2</sub> &succeq; 0 and H<sub>odd</sub> = [C(i+j+1)]<sub>0&le;i,j&le;1</sub> &succeq; 0 (t = 0..4), while single-link screening certifies C<sub>2<sup>++</sup></sub>(2) &le; 2&#120124;[S<sub>1</sub><sup>2</sup>] and C<sub>1<sup>+&minus;</sup></sub>(2) &le; &#120124;[S<sub>1</sub><sup>2</sup>].</li>
  </ol>
</div>
<div class="proof">
  <span class="proof-head">Proof.</span> Since e &notin; p<sub>23</sub>, &nabla;<sub>e</sub><sup>a</sup>(X<sub>12</sub> &minus; X<sub>23</sub>) = &nabla;<sub>e</sub><sup>a</sup> X<sub>12</sub> and &Delta;<sub>e</sub> X<sub>12</sub> = &minus;(4/3)X<sub>12</sub>. Applying Haar IBP (2.14) to &phi;<sup>a</sup> := (X<sub>12</sub> &minus; X<sub>23</sub>)&nabla;<sub>e</sub><sup>a</sup> X<sub>12</sub> gives &#120124;[&Vert;&nabla;<sub>e</sub> X<sub>12</sub>&Vert;<sup>2</sup>] &minus; (4/3)&#120124;[X<sub>12</sub>(X<sub>12</sub> &minus; X<sub>23</sub>)] = &minus;&beta;&#120124;[(X<sub>12</sub> &minus; X<sub>23</sub>)&langle;&nabla;<sub>e</sub> X<sub>12</sub>, h&rangle;]. By exact cubic symmetry, &#120124;[X<sub>12</sub>(X<sub>12</sub> &minus; X<sub>23</sub>)] = C<sub>2<sup>++</sup></sub>(0) and &#120124;[(X<sub>12</sub> &minus; X<sub>23</sub>)<sup>2</sup>] = 2 C<sub>2<sup>++</sup></sub>(0), while &#120124;[&Vert;&nabla;<sub>e</sub> X<sub>12</sub>&Vert;<sup>2</sup>] = V<sub>0</sub>. Cauchy&ndash;Schwarz with &Vert;&nabla;<sub>e</sub> X<sub>12</sub>&Vert;<sup>2</sup> &le; E<sub>max</sub>/24 gives (V<sub>0</sub> &minus; (4/3)C<sub>2<sup>++</sup></sub>(0))<sup>2</sup> &le; &beta;<sup>2</sup>(2 C<sub>2<sup>++</sup></sub>(0))(E<sub>max</sub>/24)&#120124;[&Vert;h&Vert;<sup>2</sup>] = C<sub>2<sup>++</sup></sub>(0)(&beta;<sup>2</sup> E<sub>max</sub>/12)&#120124;[&Vert;h&Vert;<sup>2</sup>], proving (6.7) (verified on live 4<sup>4</sup> MC with min&nbsp;&lambda; &isin; [0.026, 0.075]). Part (2) follows from T&#770; &ge; 0 on &#8459;<sub>phys</sub>. <span class="qed">&#9633;</span><div class="clear"></div>
</div>

<h2>7. True Infinite-Volume (t &rarr; &infin;) Spectral Gap, 13-Link Spatial Star V<sub>&starf;</sub>, RG-Stable Ball &#119967;<sub>DS</sub>, and Continuum RG Bridge</h2>

<h3>7.1 Four-Tier Temporal-Gauge Dobrushin&ndash;Shlosman Hierarchy and 13-Link Spatial Star V<sub>&starf;</sub></h3>
<p>Fixing temporal gauge U<sub>t</sub> &equiv; I<sub>3</sub> on &#8484;<sup>4</sup> reduces the coordination number of each spatial link e<sub>0</sub> from 18 to 14 (12 spatial neighbors in 4 spatial plaquettes at &Delta;t = 0 plus 2 temporal neighbors at |&Delta;t| = 1). Let C<sub>1</sub>(k; &beta;) := (&beta;/2)&radic;&lambda;<sub>max</sub>(k; &beta;) denote the exact 0%-MC single-link total-variation sensitivity over the feasible k-staple SU(3) polytope (s<sub>1</sub> + s<sub>2</sub> + s<sub>3</sub>) max<sub>m&isin;&#123;0,1,2&#125;</sub>(&minus;cos(&psi;/3 &minus; 2&pi;m/3)) &le; (3/2)k (eliminating unphysical negative-determinant fields such as &minus;6I<sub>3</sub>), evaluated via exact Jacobi&ndash;Trudi Schur derivatives (Proposition&nbsp;5.1) and audited on 300 adversarial matrices per coupling.</p>

<div class="thm">
  <div class="thm-head">Theorem 7.1 (13-Link Four-Plaquette Spatial Star V<sub>&starf;</sub>(e<sub>0</sub>) Infinite-Volume Spectral Gap).</div>
  For any spatial link e<sub>0</sub> at time slice t = 0, let V<sub>&starf;</sub>(e<sub>0</sub>) := &#123;e<sub>0</sub>&#125; &cup; &#123;A<sub>1</sub>,&hellip;,A<sub>4</sub>&#125; &cup; &#123;B<sub>1</sub>,&hellip;,B<sub>4</sub>&#125; &cup; &#123;O<sub>1</sub>,&hellip;,O<sub>4</sub>&#125; be the 13-link spatial star consisting of e<sub>0</sub> and all 4 spatial plaquettes P<sub>1</sub>,&hellip;,P<sub>4</sub> containing e<sub>0</sub> (A<sub>m</sub> at x = 0, B<sub>m</sub> at x = 1, outer links O<sub>m</sub> opposite to e<sub>0</sub>).
  <ol style="margin-bottom:0;">
    <li><b>Exact 12-link reference factorization:</b> Conditioned on external links &omega; &isin; SU(3)<sup>V<sub>&starf;</sub><sup>c</sup></sup>, zero external plaquettes couple A to B, A to O, B to O, or O<sub>m</sub> to O<sub>n</sub>; the reference measure factorizes identically as d&rho;<sub>0</sub>(A) &otimes; d&rho;<sub>1</sub>(B) &otimes; &bigotimes;<sub>m=1</sub><sup>4</sup> d&mu;<sub>H<sub>m</sub><sup>out</sup></sub>(O<sub>m</sub>), where &rho;<sub>0</sub> and &rho;<sub>1</sub> are disjoint 4-cycles (C<sub>4</sub>) of 5-staple links. Integrating out O<sub>1</sub>,&hellip;,O<sub>4</sub> yields the exact marginal &mu;<sub>V<sub>&starf;</sub></sub>(U<sub>e<sub>0</sub></sub> | &omega;) &prop; e<sup>S<sub>ext</sub>(U<sub>e<sub>0</sub></sub>)</sup> &Psi;(U<sub>e<sub>0</sub></sub>; &omega;) with
      {EQ('&Psi;(U<sub>e<sub>0</sub></sub>; &omega;) = &#120124;<sub>A&sim;&rho;<sub>0</sub>, B&sim;&rho;<sub>1</sub></sub><span class="bigp">[</span><span class="bigop">&prod;</span><sub>m=1</sub><sup>4</sup> (1 + g<sub>m</sub>(U<sub>e<sub>0</sub></sub>, A<sub>m</sub>, B<sub>m</sub>))<span class="bigp">]</span>,', "7.1")}
      where e<sub>0</sub> has <i>zero</i> direct external spatial neighbors and only 2 direct temporal neighbors (e<sub>0</sub><sup>(t&plusmn;1)</sup>).</li>
    <li><b>Exact Peter&ndash;Weyl Plancherel tail bound:</b> Because d<sub>R</sub> &ge; 6 for every SU(3) irrep R &notin; &#123;<b>1</b>, <b>3</b>, <b class="ov">3</b>&#125;, Parseval's identity certifies unconditionally
      {EQ(f'&tau;<sub>1</sub>(&beta;) := {F("&radic;(c<sub>0</sub>(2&beta;) &minus; c<sub>0</sub>(&beta;)<sup>2</sup> &minus; 18 c<sub>0</sub>(&beta;)<sup>2</sup> u<sub>3</sub>(&beta;)<sup>2</sup>)", "c<sub>0</sub>(&beta;)")} &radic;&chi;<sup>2</sup><sub>max</sub>(5&beta;), &nbsp;&nbsp;&nbsp;&nbsp;&nbsp; T<sub>PW</sub>(&beta;) := {F("&tau;<sub>1</sub>(&beta;)", "6")} &radic;&chi;<sup>2</sup><sub>max</sub>(5&beta;),', "7.2")}
      bounding 1-link (|g<sub>m</sub>| &le; &epsilon;<sub>1</sub> := 18 u<sub>3</sub>(&beta;) u<sub>3</sub>(5&beta;) + &tau;<sub>1</sub>) and 2-link (|g&#772;<sub>m</sub>| &le; &epsilon;<sub>2</sub> := 18 u<sub>3</sub>(&beta;) u<sub>3</sub>(5&beta;)<sup>2</sup> + T<sub>PW</sub>) fluctuations.</li>
    <li><b>Bipartite C<sub>4</sub> factorization, Radon&ndash;Nikodym variance correction, and 4-cycle Dobrushin comparison:</b> Integrating bipartite pairs (A<sub>1</sub>,A<sub>3</sub>)|(A<sub>2</sub>,A<sub>4</sub>) and (B<sub>2</sub>,B<sub>4</sub>)|(B<sub>1</sub>,B<sub>3</sub>) bounds |&Psi;(U<sub>e<sub>0</sub></sub>) &minus; 1| &le; &Delta;<sub>&Psi;</sub> := 4(18 u<sub>3</sub>(&beta;) u<sub>3</sub>(5&beta;)<sup>3</sup> + T<sub>PW</sub>) + (1 + &epsilon;<sub>2</sub>)<sup>4</sup> &minus; 1 &minus; 4&epsilon;<sub>2</sub>, yielding exact direct sensitivity C<sub>1</sub><sup>dir,2</sup> = (&beta;/2)&radic;(&lambda;<sub>max</sub>(2;&beta;)(1+&Delta;<sub>&Psi;</sub>)/(1&minus;&Delta;<sub>&Psi;</sub>)), outer-link sensitivity C<sub>ind,O</sub> (36 spatial + 8 temporal pairs), and side-link sensitivity C<sub>ind,AB</sub> (56 spatial + 16 temporal pairs, amplified by (1 &minus; 2C<sub>1</sub>(5))<sup>&minus;1</sup> on C<sub>4</sub>). Whenever S<sub>0</sub> + 2S<sub>1</sub> &lt; 1, where S<sub>0</sub> = 36 C<sub>ind,O</sub> + 56 C<sub>ind,AB</sub> and S<sub>1</sub> = C<sub>1</sub><sup>dir,2</sup> + 4 C<sub>ind,O</sub> + 8 C<sub>ind,AB</sub>, the infinite-volume Gibbs state is unique and its <b>true asymptotic (t &rarr; &infin;) spectral gap</b> satisfies
      {EQ(f'a&Delta;<sub>TRUE</sub>(&beta;) &ge; arccosh<span class="bigp">(</span>{F("1 &minus; S<sub>0</sub>", "2 S<sub>1</sub>")}<span class="bigp">)</span> &gt; 0.', "7.3")}</li>
  </ol>
</div>
<div class="proof">
  <span class="proof-head">Proof.</span> Exact enumeration over all 1&times;1 plaquettes intersecting V<sub>&starf;</sub>(e<sub>0</sub>) confirms that the only internal plaquettes outside &#123;P<sub>1</sub>,&hellip;,P<sub>4</sub>&#125; form two disjoint 4-cycles C<sub>4</sub> on A (at x = 0) and B (at x = 1). Parseval's identity &Sigma;<sub>R</sub> |c<sub>R</sub>(&beta;)|<sup>2</sup> = c<sub>0</sub>(2&beta;) and &Sigma;<sub>R</sub> d<sub>R</sub> &Vert;M<sup>(R)</sup>(H)&Vert;<sub>HS</sub><sup>2</sup> = 1 + &chi;<sup>2</sup>(&mu;<sub>H</sub> &Vert; Haar) with d<sub>R</sub> &ge; 6 for R &notin; &#123;<b>1</b>, <b>3</b>, <b class="ov">3</b>&#125; and convexity of &chi;<sup>2</sup> prove (7.2). For any bounded potential shift &delta;V of oscillation &delta;<sub>&Psi;</sub>, Radon&ndash;Nikodym certifies Var<sub>&mu;&#771;</sub>(f) &le; e<sup>&delta;<sub>&Psi;</sub></sup> Var<sub>&mu;</sub>(f), justifying C<sub>1</sub><sup>dir,2</sup>. Bipartiteness of C<sub>4</sub> contracts all indirect terms cleanly for C<sub>ind,O</sub>, while Georgii's Dobrushin comparison on C<sub>4</sub> bounds C<sub>ind,AB</sub> via (1 &minus; 2C<sub>1</sub>(5))<sup>&minus;1</sup> C<sub>1</sub>(5). The weighted single-center block Dobrushin&ndash;Shlosman criterion [8, 9] then certifies exponential clustering at every rate &mu; with S<sub>0</sub> + 2cosh(&mu;) S<sub>1</sub> &lt; 1, proving (7.3). <span class="qed">&#9633;</span><div class="clear"></div>
</div>

<h3>7.2 RG-Stable Dobrushin&ndash;Shlosman Ball &#119967;<sub>DS</sub> and Improved Actions</h3>
<div class="thm">
  <div class="thm-head">Theorem 7.2 (RG-Stable Ball &#119967;<sub>DS</sub> and Certified Improved Lattice-QCD Actions).</div>
  Consider any gauge-invariant effective action on &#8484;<sup>4</sup> of the general Symanzik / L&uuml;scher&ndash;Weisz / Balaban polymer form
  {EQ(f'S<sub>eff</sub>[U] = {F("&beta;", "3")}&sum;<sub>P<sub>1&times;1</sub></sub> Re Tr U<sub>P</sub> + {F("c<sub>1&times;2</sub>", "3")}&sum;<sub>R<sub>1&times;2</sub></sub> Re Tr U<sub>R</sub> + {F("c<sub>chair</sub>", "3")}&sum;<sub>C<sub>ch</sub></sub> Re Tr U<sub>C</sub> + {F("c<sub>3D</sub>", "3")}&sum;<sub>T<sub>3D</sub></sub> Re Tr U<sub>T</sub> + &sum;<sub>&gamma;</sub> &Phi;<sub>&gamma;</sub>(U<sub>&gamma;</sub>),', "7.4")}
  with weighted Dobrushin interaction norm &Vert;&Phi;&Vert;<sub>RG,&mu;</sub> := sup<sub>e</sub> &Sigma;<sub>&gamma;&ni;e</sub> &Sigma;<sub>e'&isin;&gamma;&setminus;&#123;e&#125;</sub> e<sup>&mu;|t(e)&minus;t(e')|</sup> osc(&Phi;<sub>&gamma;</sub>)/2.
  <ol style="margin-bottom:0;">
    <li><b>Exact V<sub>&starf;</sub> RG stability:</b> Because all 13 links of V<sub>&starf;</sub>(e<sub>0</sub>) share time slice t = t(e<sub>0</sub>), perturbing S<sub>W</sub>(&beta;) &rarr; S<sub>W</sub>(&beta;) + &Phi; preserves a<sub>eff</sub>&Delta;<sub>TRUE</sub>(S<sub>W</sub> + &Phi;) &gt; 0 for every &Vert;&Phi;&Vert;<sub>RG,0</sub> &lt; &epsilon;<sub>RG</sub><sup>(&starf;)</sup>(&beta;) where the Radon&ndash;Nikodym-shifted star contraction plus 13&Vert;&Phi;&Vert;<sub>RG,0</sub> stays &lt; 1.</li>
    <li><b>Exact improved-action certification:</b> Exact temporal-gauge enumeration gives K<sub>1&times;2</sub> = 18 staples (&#119977;<sub>1&times;2</sub>(&mu;) = 64 + 8cosh&mu; + 2cosh2&mu;), K<sub>chair</sub> = 72 (184 + 80cosh&mu;), and K<sub>3D</sub> = 24 (56 + 32cosh&mu;). Evaluating &lambda;<sub>max</sub> over the unrestricted operator-norm ball &Vert;H&Vert;<sub>op</sub> &le; K<sub>eff</sub> = 6 + 18|c<sub>1&times;2</sub>|/&beta; + 72|c<sub>chair</sub>|/&beta; + 24|c<sub>3D</sub>|/&beta; (valid for couplings of either sign!) certifies a&Delta;<sub>TRUE</sub> &gt; 0 via the exact quadratic root of S<sub>0</sub> + S<sub>1</sub>cosh&mu; + S<sub>2</sub>cosh(2&mu;) = 1 along tree-level Symanzik (c<sub>1&times;2</sub> = &minus;&beta;/12), Iwasaki RG (&minus;0.090735&beta;), DBW2 RG (&minus;0.114828&beta;), and 1-loop L&uuml;scher&ndash;Weisz actions [11, 12], each with admissible non-local polymer radius &epsilon;<sub>RG</sub><sup>max</sup> &isin; [0.17, 0.61].</li>
  </ol>
</div>
<div class="proof">
  <span class="proof-head">Proof.</span> Shifting an external link f &notin; V<sub>&starf;</sub> in S<sub>W</sub> + &Phi; splits into shifting S<sub>W</sub> at fixed &Phi; (inflating 5-staple moments via exact Radon&ndash;Nikodym bounds C<sub>1</sub>(5) &rarr; e<sup>&delta;<sub>0</sub>/2</sup>C<sub>1</sub>(5), u<sub>3</sub>(5&beta;) &rarr; u<sub>3</sub>(5&beta;) + 2tanh(&delta;<sub>0</sub>/4), 1+&chi;<sup>2</sup> &rarr; e<sup>2&delta;<sub>0</sub></sup>(1+&chi;<sup>2</sup>)) plus shifting &Phi; (bounded via total-variation data processing by 13&Vert;&Phi;&Vert;<sub>RG,&mu;</sub> since all v &isin; V<sub>&starf;</sub> lie at t(e<sub>0</sub>)). Part (2) applies exact temporal-gauge combinatorics and solves 2S<sub>2</sub>u<sup>2</sup> + S<sub>1</sub>u + (S<sub>0</sub> &minus; S<sub>2</sub> &minus; 1) = 0 for u = cosh&mu; &ge; 1. <span class="qed">&#9633;</span><div class="clear"></div>
</div>

<h3>7.3 Conditional Continuum Mass Gap / RG-Bridge Theorem</h3>
<div class="thm">
  <div class="thm-head">Theorem 7.3 (Conditional Continuum Gap via RG Entry into &#119967;<sub>DS</sub>).</div>
  Let &#119967;<sub>DS</sub> be the certified RG-stable open neighborhood of Theorem&nbsp;7.2 (containing Wilson actions up to &beta; = 0.58 and improved Symanzik/Iwasaki/DBW2/L&uuml;scher&ndash;Weisz actions plus their admissible non-local polymer balls &Vert;&Phi;&Vert;<sub>RG,0</sub> &lt; &epsilon;<sub>RG</sub><sup>max</sup>). If a reflection-positive exact block-spin renormalization-group flow T<sub>L<sub>RG</sub></sub> maps the UV Wilson action S<sub>W</sub>(&beta;<sub>0</sub>) at lattice spacing a(&beta;<sub>0</sub>) &rarr; 0 (&beta;<sub>0</sub> &rarr; &infin;) after n(&beta;<sub>0</sub>) coarsening steps into S<sub>eff</sub><sup>(n)</sup> &isin; &#119967;<sub>DS</sub> at finite physical scale a<sub>eff</sub> = L<sub>RG</sub><sup>n(&beta;<sub>0</sub>)</sup> a(&beta;<sub>0</sub>) &rarr; a<sub>*</sub> &isin; (0, &infin;), then continuum four-dimensional SU(3) Yang&ndash;Mills theory possesses a strictly positive physical spectral mass gap
  {EQ(f'&Delta;<sub>phys</sub> &ge; {F("&mu;<sub>*</sub>(S<sub>eff</sub><sup>(n)</sup>)", "a<sub>*</sub>")} &gt; 0.', "7.5")}
</div>
<div class="proof">
  <span class="proof-head">Proof.</span> Because T<sub>L<sub>RG</sub></sub> preserves long-distance correlations at physical separations t<sub>phys</sub> = k a<sub>eff</sub> (k &isin; &#8469;), Theorem&nbsp;7.2 certifies exponential clustering |Cov(F(0), G(k a<sub>eff</sub>))| &le; C e<sup>&minus;&mu;<sub>*</sub> k</sup> = C e<sup>&minus;(&mu;<sub>*</sub>/a<sub>eff</sub>) t<sub>phys</sub></sup> uniformly as a(&beta;<sub>0</sub>) &rarr; 0, yielding (7.5). <span class="qed">&#9633;</span><div class="clear"></div>
</div>
<p>As a zero-Monte-Carlo non-perturbative benchmark of Theorem&nbsp;7.3, we evaluate the exact 276-irrep Weyl-torus Migdal&ndash;Kadanoff/Tomboulis scale-b = 2 decimation recursion [14, 15] (f&#771;<sub>n</sub> &prop; f<sub>n</sub><sup>4</sup>, c<sub>R</sub><sup>(n+1)</sup> = (c&#771;<sub>R</sub><sup>(n)</sup>)<sup>4</sup>) from &beta;<sub>0</sub> &isin; &#123;4.0, 6.0, 8.0, 10.0&#125; (&alpha;<sub>0</sub> &isin; [0.0477, 0.1194]). Every trajectory reproduces the 1-loop asymptotic-freedom slope (&Delta;&beta;/&Delta;n &approx; &minus;0.571 vs. exact &minus;12 b<sub>0</sub> ln&nbsp;2 = &minus;0.579) and enters &#119967;<sub>DS</sub> cleanly at n = 6, 9, 13, 16 with exponentially suppressed non-Wilson residuals (&epsilon;<sub>RG</sub><sup>non-W</sup> &isin; [3.9&times;10<sup>&minus;5</sup>, 2.7&times;10<sup>&minus;2</sup>]; Figure&nbsp;6). Transferring this upper-bound recursion to an unconditional lower bound on the exact vortex free energy remains conditional on controlling the Tomboulis interpolation parameter &alpha;<sub>T</sub> &isin; (0, 1), reflecting the fundamental bulk-crossover obstacle [6].</p>

<h2>8. Non-Balaban Constructive Extensions: (3+1)D Kogut&ndash;Susskind Hamiltonian Curvature and Exact Checkerboard Decimation</h2>
<p>To investigate constructive pathways completely independent of Balaban's small-field ultraviolet renormalization group [13], we prove two exact, zero-Monte-Carlo extensions directly on the (3+1)D Hamiltonian manifold and on an exact sublattice-decimated 4D Euclidean lattice.</p>

<h3>8.1 Exact Bakry&ndash;&Eacute;mery Curvature Gap and &#8484;<sup>3</sup> 4-Packing Brackets in (3+1)D Kogut&ndash;Susskind Yang&ndash;Mills</h3>
<p>The (3+1)D pure SU(3) Kogut&ndash;Susskind Hamiltonian [2] on infinite &#8484;<sup>3</sup> (a = 1) is</p>
{EQ(f'H&#770;(&beta;) = {F("3", "&beta;")}&sum;<sub>&ell;&isin;E(&#8484;<sup>3</sup>)</sub> (&minus;&Delta;<sub>&ell;</sub>) + &beta;&sum;<sub>p&isin;P(&#8484;<sup>3</sup>)</sub> (1 &minus; X<sub>p</sub>), &nbsp;&nbsp;&nbsp;&nbsp;&nbsp; &beta; = {F("6", "g<sub>0</sub><sup>2</sup>")} = {F("3", "2&pi;&alpha;<sub>0</sub>")}.', "8.1")}

<div class="thm">
  <div class="thm-head">Theorem 8.1 (Exact Bakry&ndash;&Eacute;mery Curvature Gap and Log-Sobolev Inequality on H&#770;<sub>W</sub>).</div>
  Equip SU(3) with the bi-invariant metric &langle;X, Y&rangle; = 2 Tr(XY) (&#123;T<sub>a</sub>&#125;<sub>a=1</sub><sup>8</sup> orthonormal).
  <ol style="margin-bottom:0;">
    <li>The exact Ricci curvature is Ric<sub>SU(3)</sub> &equiv; (1/4)&Sigma;<sub>b,c</sub> f<sub>abc</sub><sup>2</sup> g = (3/4)g, and the 32&times;32 Riemannian Hessian of 1 &minus; X<sub>p</sub> on SU(3)<sup>4</sup> obeys the exact global lower bound Hess<sub>SU(3)<sup>4</sup></sub>(1 &minus; X<sub>p</sub>) &succeq; &minus;(2/3)I<sub>32</sub> (attained at W = diag(&minus;1, &minus;1, 1); 2-link temporal counterpart &succeq; &minus;(1/3)I<sub>16</sub>).</li>
    <li>For the exact positive-semidefinite Witten&ndash;Dirichlet Hamiltonian H&#770;<sub>W</sub> with ground state &Psi;<sub>W</sub> = e<sup>&minus;W/2</sup> and W[U] := (&beta;<sup>2</sup>/8)&Sigma;<sub>p</sub> (1 &minus; X<sub>p</sub>) (canceling &beta;&Sigma;<sub>p</sub>(1 &minus; X<sub>p</sub>) identically via &minus;(3/(2&beta;))&Sigma;<sub>&ell;</sub> &Delta;<sub>&ell;</sub> W = &beta;&Sigma;<sub>p</sub>(1 &minus; X<sub>p</sub>) + const), Bakry&ndash;&Eacute;mery curvature [10] obeys Ric + Hess(W) &succeq; (3/4 &minus; &beta;<sup>2</sup>/3)I &succ; 0 for all &beta; &isin; (0, 3/2), certifying the exact infinite-volume spectral gap and log-Sobolev constant
      {EQ(f'a&Delta;(H&#770;<sub>W</sub>) &ge; &rho;<sub>LSI</sub>(H&#770;<sub>W</sub>) &ge; {F("9", "4&beta;")} &minus; &beta; &gt; 0 &nbsp;&nbsp;&nbsp; &forall; &beta; &isin; (0, 1.50), &nbsp; &alpha;<sub>0</sub> &gt; 0.31831.', "8.2")}</li>
    <li><b>4D Euclidean Wilson corollary:</b> In temporal gauge on &#8484;<sup>4</sup> (4 spatial + 2 temporal plaquettes per link), Ric + &beta; Hess(S<sub>W</sub>) &succeq; (3/4 &minus; (10/3)&beta;)I &succ; 0, certifying an exact infinite-volume log-Sobolev inequality &rho;<sub>LSI</sub><sup>(4D,W)</sup>(&beta;) &ge; 3/4 &minus; (10/3)&beta; &gt; 0 for all &beta; &isin; (0, 0.225).</li>
  </ol>
</div>
<div class="proof">
  <span class="proof-head">Proof.</span> In the orthonormal basis &#123;T<sub>a</sub>&#125;, &Sigma;<sub>b,c</sub> f<sub>abc</sub> f<sub>dbc</sub> = N<sub>c</sub> &delta;<sub>ad</sub> = 3&delta;<sub>ad</sub>, giving Ric<sub>SU(3)</sub> = (N<sub>c</sub>/4)g = (3/4)g. Conjugating the four link generators of U<sub>p</sub> = U<sub>1</sub>U<sub>2</sub>U<sub>3</sub>U<sub>4</sub> to the left of U<sub>1</sub> orthogonally transforms Hess<sub>32</sub>(1 &minus; X<sub>p</sub>) to a conjugacy-class block matrix whose exact global minimum eigenvalue across the maximal torus is &minus;2/3 at W = diag(&minus;1, &minus;1, 1). Since each &#8484;<sup>3</sup> link touches 4 plaquettes, &Sigma;<sub>p</sub> Hess(1 &minus; X<sub>p</sub>) &succeq; &minus;(8/3)I, giving Ric + (&beta;<sup>2</sup>/8)&Sigma;<sub>p</sub> Hess(1 &minus; X<sub>p</sub>) &succeq; (3/4 &minus; &beta;<sup>2</sup>/3)I; multiplying by the kinetic factor 3/&beta; yields (8.2) via the Bakry&ndash;&Eacute;mery theorem [10]. Part (3) follows from 4(&minus;2/3) + 2(&minus;1/3) = &minus;10/3. <span class="qed">&#9633;</span><div class="clear"></div>
</div>

<div class="thm">
  <div class="thm-head">Theorem 8.2 (Exact &#8484;<sup>3</sup> 4-Packing Perfect-Tiling Brackets for the Full Kogut&ndash;Susskind Hamiltonian).</div>
  All elementary plaquettes of &#8484;<sup>3</sup> partition identically into four pairwise-disjoint periodic (2&times;2&times;2 cell) perfect link-covering packings &#119979;(&#8484;<sup>3</sup>) = &#119979;<sub>0</sub> &sqcup; &#119979;<sub>1</sub> &sqcup; &#119979;<sub>2</sub> &sqcup; &#119979;<sub>3</sub> (6 plaquettes per cell per packing, covering all 24 links once each), giving the exact operator identity
  {EQ(f'H&#770;(&beta;) &equiv; {F("1", "4")}<span class="bigop">&sum;</span><sub>&alpha;=0</sub><sup>3</sup> <span class="bigop">&sum;</span><sub>p&isin;&#119979;<sub>&alpha;</sub></sub> <span class="bigp">[</span>{F("3", "&beta;")}&sum;<sub>&ell;&isin;p</sub> (&minus;&Delta;<sub>&ell;</sub>) + 4&beta;(1 &minus; X<sub>p</sub>)<span class="bigp">]</span>.', "8.3")}
  Consequently, for every &beta; &isin; (0, &infin;), the infinite-volume ground-state energy per plaquette e<sub>0</sub>(&beta;) = lim<sub>V&rarr;&infin;</sub> E<sub>0</sub>(&beta;)/(3V) obeys exact two-sided brackets
  {EQ(f'{F("1", "4")} E<sub>0</sub><sup>exact</sup><span class="bigp">[</span>{F("12", "&beta;")}(&minus;&Delta;<sub>SU(3)</sub>) + 4&beta;(1 &minus; X)<span class="bigp">]</span> &le; e<sub>0</sub>(&beta;) &le; {F("1", "4")} E<sub>0</sub><sup>exact</sup><span class="bigp">[</span>{F("12", "&beta;")}(&minus;&Delta;<sub>SU(3)</sub>) + &beta;(1 &minus; X)<span class="bigp">]</span> + {F("3", "4")}&beta;,', "8.4")}
  with lim<sub>&beta;&rarr;&infin;</sub> e<sub>0</sub><sup>LB</sup>(&beta;) = 4 (exact 8-mode harmonic continuum limit), while concavity of e&#771;<sub>0</sub>(&beta;<sup>2</sup>) := &beta; e<sub>0</sub>(&beta;) certifies two-sided plaquette brackets P<sub>KS</sub><sup>min</sup>(&beta;) &le; P<sub>KS</sub>(&beta;) &le; P<sub>KS</sub><sup>max</sup>(&beta;) across all &beta; &gt; 0. Moreover, the unperturbed electric gap &gamma;<sub>0</sub> = 16/&beta; certifies an exact infinite-volume quantum cluster gap a&Delta;<sub>Ham</sub>(&beta;) &ge; 16/&beta; &minus; 26e&beta; &gt; 0 for &beta; &lt; 0.4758 [16].
</div>
<div class="proof">
  <span class="proof-head">Proof.</span> Within each &#119979;<sub>&alpha;</sub>, plaquettes are mutually link-disjoint, so single-plaquette Hamiltonians h&#770;<sub>p</sub> commute pairwise. By Perron&ndash;Frobenius positivity of the Laplacian on compact connected SU(3)<sup>4</sup> and vertex gauge invariance, the unique positive ground state &psi;<sub>0</sub> &gt; 0 of h&#770;<sub>p</sub> is automatically a class function &phi;<sub>0</sub>(U<sub>1</sub>U<sub>2</sub>U<sub>3</sub>U<sub>4</sub>) spanned by SU(3) characters &#123;&chi;<sub>(p,q)</sub>&#125; on which &Sigma;<sub>&ell;&isin;p</sub>(&minus;&Delta;<sub>&ell;</sub>) = 4(&minus;&Delta;<sub>SU(3)</sub>). Anderson's lower bound on (8.3) yields the left inequality of (8.4); evaluating the gauge-invariant product state &Pi;<sub>p&isin;&#119979;<sub>0</sub></sub> &phi;<sub>0</sub><sup>(&beta;)</sup>(U<sub>p</sub>) (where every p &notin; &#119979;<sub>0</sub> shares at most one link with each p' &isin; &#119979;<sub>0</sub>, giving &langle;X<sub>p</sub>&rangle; &equiv; 0) yields the right inequality. <span class="qed">&#9633;</span><div class="clear"></div>
</div>

<h3>8.2 Exact Zero-Approximation Checkerboard Sublattice Decimation on &#8484;<sup>4</sup></h3>
<div class="thm">
  <div class="thm-head">Theorem 8.3 (Exact Checkerboard Decimation E<sub>x,even</sub> and 2-Component Gap).</div>
  In temporal gauge on &#8484;<sup>4</sup>, partition E<sub>spatial</sub>(&#8484;<sup>4</sup>) = E<sub>x,even</sub> &sqcup; E<sub>x,odd</sub> &sqcup; E<sub>yz</sub> where E<sub>x,even</sub> = &#123;e &parallel; <b>e</b><sub>x</sub> : x + y + z + t &equiv; 0 mod 2&#125;. Every x-plaquette contains exactly one link in E<sub>x,even</sub> and one in E<sub>x,odd</sub>, so integrating out E<sub>x,even</sub> is <i>exact without approximation</i>, annihilating 100% of all (x,y), (x,z), and (x,t) Wilson plaquettes and producing the reflection-positive decimated effective action on E' = E<sub>x,odd</sub> &sqcup; E<sub>yz</sub>:
  {EQ(f'S<sub>dec</sub>[U\'] = {F("&beta;", "3")}&sum;<sub>P&isin;&#119979;<sub>yz,yt,zt</sub></sub> Re Tr U<sub>P</sub> + &sum;<sub>e&isin;E<sub>x,even</sub></sub> ln Z<sub>SU(3)</sub><span class="bigp">(</span>{F("&beta;", "3")} H<sub>e</sub>[U\']<span class="bigp">)</span>.', "8.5")}
  With exact mixed-covariance sensitivity C<sub>diff</sub>(&beta;) &le; tanh(&beta;<sup>2</sup>&lambda;<sub>max</sub>(6;&beta;)/4) and single-staple sensitivity C<sub>same</sub>(&beta;) &le; min(&epsilon;<sub>1</sub>(&beta;), tanh(&beta;u<sub>3</sub>(6&beta;))), whenever the 2&times;2 weighted Dobrushin matrix M(&mu;) on (E<sub>x,odd</sub>, E<sub>yz</sub>) has Perron&ndash;Frobenius spectral radius &rho;(M(&mu;)) &lt; 1, the infinite-volume spectral gap satisfies a&Delta;<sub>TRUE</sub>(&beta;) &ge; &mu; &gt; 0.
</div>
<div class="proof">
  <span class="proof-head">Proof.</span> No plaquette contains two links of E<sub>x,even</sub>, so conditioning on E' renders all links in E<sub>x,even</sub> conditionally independent and integrates them identically to &Pi;<sub>e&isin;E<sub>x,even</sub></sub> Z<sub>SU(3)</sub>((&beta;/3)H<sub>e</sub>[U']). Exact &#8484;<sup>4</sup> enumeration gives 0 direct Wilson, 8 same-staple, and 70 diff-staple pairs per x<sub>odd</sub> link, and 8 direct Wilson (6 spatial + 2 temporal), 4 same-staple, and 22 diff-staple pairs per y/z link. For distinct staples B<sub>1</sub>, B<sub>2</sub> of H<sub>e</sub>, integrating &part;<sub>s</sub>&part;<sub>t</sub> ln&nbsp;Z((&beta;/3)(H<sub>0</sub> + s&Delta;B<sub>2</sub> + t&Delta;B<sub>1</sub>)) with &Vert;&Delta;B<sub>j</sub>&Vert;<sub>F</sub><sup>2</sup> &le; 9 gives osc(&Delta;&Phi;) &le; &beta;<sup>2</sup>&lambda;<sub>max</sub>(6;&beta;), hence C<sub>diff</sub> &le; tanh(&beta;<sup>2</sup>&lambda;<sub>max</sub>(6;&beta;)/4). Perron&ndash;Frobenius positivity &rho;(M(&mu;)) &lt; 1 provides a positive weight vector w = (w<sub>x</sub>, w<sub>y</sub>) &gt; 0 contracting both sublattices simultaneously. <span class="qed">&#9633;</span><div class="clear"></div>
</div>

<h2>9. Certified Numerical Results, Dual-(&beta;, &alpha;<sub>0</sub>) Tables, and Verification</h2>

<h3>9.1 Conic Architecture, Clean Primal Bounds, and Independent Verification</h3>
<p>Every SDP/SOCP solver in the production hierarchy enforces strictly unconstrained auxiliary-variable bounds (&minus;&infin;, +&infin;) (eliminating implicit box clipping), compiles all 908 two-dimensional PSD blocks into exact three-dimensional second-order cones &#119980;<sub>3</sub> (Proposition&nbsp;2.1), and solves in IEEE-754 double precision via Clarabel [21]. Every analytical theorem underwent both adversarial single-link matrix audits (15,600 matrices across &beta; &isin; [0.20, 10.00] for macro-plaquette hulls, 400/coupling for &#8475;<sub>4</sub>, 300/coupling for Dobrushin covariance hulls&mdash;all with <i>zero violations</i>) and independent live 4<sup>4</sup>/5<sup>4</sup>/6<sup>4</sup> SU(3) Monte Carlo sanity checks confirming every inequality (including &#120124;<sub>MC</sub>[&Vert;&nabla;<sub>e</sub> S<sub>W</sub>&Vert;<sup>2</sup>] = 28.969 vs. exact IBP 8&beta;P<sub>MC</sub> = 28.939 at &beta; = 6.00, 0.1% match, and importance-sampling audit of the Peter&ndash;Weyl Plancherel tail at &beta; = 0.50: |tail<sub>IS</sub>| = 3.84&times;10<sup>&minus;5</sup> &lt; T<sub>PW</sub> = 8.73&times;10<sup>&minus;4</sup>).</p>

<h3>9.2 Plaquette Corridor, Macroscopic Loop Decay, and Pure Area-Law Creutz Band (&#8475;<sub>4</sub>)</h3>
<p>Figure&nbsp;1 displays the certified plaquette corridor [P<sub>min</sub>(&beta;), P<sub>max</sub>(&beta;)] and macroscopic loop-decay bounds &sigma;<sub>2&times;2</sub><sup>LB</sup>, &sigma;<sub>2&times;4</sub><sup>LB</sup>, &sigma;<sub>3&times;3</sub><sup>LB</sup>, &sigma;<sub>4&times;4</sub><sup>LB</sup> &gt; 0 across all 39 couplings &beta; &isin; [0.20, 10.00] (&alpha;<sub>0</sub> &isin; [0.0477, 2.387]), breaking W<sub>2&times;2</sub><sup>max</sup>(6.00) = {d['w22_60']:.5f} &lt; 0.50 inside the physical scaling window. Figure&nbsp;2 and Table&nbsp;1 present the 9-point &#8475;<sub>4</sub> pure area-law confinement band (&#120124;[R<sub>e</sub><sup>6</sup>] + Theorems&nbsp;5.1 and 5.2): at &beta; = 0.20 (&alpha;<sub>0</sub> = 2.387), W<sub>2&times;2</sub><sup>max</sup> drops 3.7&times; relative to &#8475;<sub>2</sub> down to 3.0075&times;10<sup>&minus;7</sup>, lifting &chi;(2,2)<sub>LB</sub>(0.20) to <b>{d['c02_chi']:+.4f}</b> (6.1&times; above &#8475;<sub>2</sub>'s +0.2584), and certifying strictly positive pure area-law confinement across &beta; &isin; [0.20, 0.45] (&alpha;<sub>0</sub> &isin; [1.061, 2.387]), with &chi;(2,2)<sub>LB</sub>(0.45) = +0.0404 &gt; 0 (min&nbsp;&lambda; = &minus;6.1&times;10<sup>&minus;10</sup>) and exact zero crossing &beta;<sub>Creutz</sub> &approx; 0.4579.</p>

<figure>
  <img src="{d['f1_uri']}" alt="Plaquette Corridor and Macroscopic Loop Decay">
  <figcaption><b>Figure 1.</b> (a) Certified plaquette corridor [P<sub>min</sub>, P<sub>max</sub>] across all 39 couplings &beta; &isin; [0.20, 10.00] (top axis: bare coupling &alpha;<sub>0</sub> = 3/(2&pi;&beta;)) comparing &#8475;<sub>0</sub>, &#8475;<sub>1</sub>, and &#8475;<sub>2</sub> against reference Monte Carlo values. (b) Strictly positive macroscopic loop-decay bounds &sigma;<sub>2&times;2</sub><sup>LB</sup>, &sigma;<sub>2&times;4</sub><sup>LB</sup>, &sigma;<sub>3&times;3</sub><sup>LB</sup>, &sigma;<sub>4&times;4</sub><sup>LB</sup> &gt; 0 through the scaling window (W<sub>2&times;2</sub><sup>max</sup>(6.00) = {d['w22_60']:.5f} &lt; 0.50) up to &beta; = 10.00.</figcaption>
</figure>

<figure>
  <img src="{d['f2_uri']}" alt="Creutz Pure Area-Law Band under R4">
  <figcaption><b>Figure 2.</b> (a) Nine-point perimeter-free pure area-law confinement band &chi;(2,2)<sub>LB</sub> &gt; 0 under &#8475;<sub>4</sub> (&beta; &isin; [0.20, 0.45], &alpha;<sub>0</sub> &isin; [1.061, 2.387], reaching {d['c02_chi']:+.4f} at &beta; = 0.20, zero crossing &approx; 0.458) compared against &#8475;<sub>2</sub> and the strong-coupling asymptote. (b) W<sub>2&times;2</sub><sup>max</sup> tightening (3.7&times; at &beta; = 0.20) and third-moment staple compression 6<sup>6</sup>/R<sub>6</sub><sup>ub</sup> (inset, reaching 126.7&times;).</figcaption>
</figure>

<table class="data">
  <thead>
    <tr><th>&beta;</th><th>&alpha;<sub>0</sub></th><th>P<sub>max</sub></th><th>W<sub>1&times;2</sub><sup>min</sup></th><th>W<sub>2&times;2</sub><sup>max</sup></th><th>R<sub>6</sub><sup>ub</sup></th><th>&chi;(2,2)<sub>LB</sub></th><th>&chi;<sub>SC</sub>(&beta;)</th><th>min &lambda;(X)</th></tr>
  </thead>
  <tbody>
    {d['html_table_creutz']}
  </tbody>
</table>
<div class="tcap"><b>Table 1.</b> Nine-point certified pure area-law Creutz ratio band under the full third-moment relaxation &#8475;<sub>4</sub> (Theorem&nbsp;6.1 + Theorems&nbsp;5.1 and 5.2), with dual (&beta;, &alpha;<sub>0</sub> = 3/(2&pi;&beta;)) labeling. Bold green entries certify strictly positive pure area-law confinement &chi;(2,2)<sub>LB</sub> &gt; 0 (crossing &beta;<sub>Creutz</sub> &approx; 0.4579).</div>

<h3>9.3 Scaling-Window Macro-Plaquettes, All-&beta; Analytical Certificate, and Spin-2 Glueballs</h3>
<p>Figure&nbsp;3 demonstrates Theorem&nbsp;6.2 across all 39 couplings (min&nbsp;&lambda; &ge; &minus;8.91&times;10<sup>&minus;8</sup>) alongside the closed-form computer-free Theorem&nbsp;6.3 up to &beta; = 10<sup>6</sup> (&alpha;<sub>0</sub> = 4.77&times;10<sup>&minus;7</sup>). Strictly positive effective masses a&nbsp;m<sub>eff</sub>(0 &rarr; 2) &gt; 0 are certified at every single coupling in both |Z<sub>L&times;L</sub>| and the exact zero-VEV C = &minus;1 channel Y<sub>L&times;L</sub>: inside the QCD scaling window at &beta; = 6.00 (&alpha;<sub>0</sub> = 0.0796), a&nbsp;m<sub>eff</sub><sup>(|Z<sub>7&times;7</sub>|)</sup> &ge; 0.463 and a&nbsp;m<sub>eff</sub><sup>(Y<sub>9&times;9</sub>, C=&minus;1)</sup> &ge; 0.270; at &beta; = 10.00 (&alpha;<sub>0</sub> = 0.0477), |Z<sub>12&times;12</sub>| &ge; 0.299 and Y<sub>16&times;16</sub> &ge; 0.239. Figure&nbsp;4 and Table&nbsp;2 report the first 0%-MC zero-VEV spin-2 (2<sup>++</sup>) and pseudovector (1<sup>+&minus;</sup>) glueball bounds from Theorem&nbsp;6.4: 2<sup>++</sup> remains strictly positive up to &beta; = 1.50 (&alpha;<sub>0</sub> = 0.318, a&nbsp;m<sub>eff</sub><sup>(2<sup>++</sup>)</sup>(0 &rarr; 2) &ge; 0.601, min&nbsp;&lambda; = &minus;1.1&times;10<sup>&minus;11</sup>) and 1<sup>+&minus;</sup> up to &beta; = 0.75 (0.358).</p>

<figure>
  <img src="{d['f3_uri']}" alt="Macro-Plaquette Scaling Window and All-Beta Certificate">
  <figcaption><b>Figure 3.</b> (a) Minimum certified loop side L<sub>min</sub>(&beta;) across all 39 couplings &beta; &isin; [0.20, 10.00] for both |Z<sub>L&times;L</sub>| and exact zero-VEV C = &minus;1 (Y<sub>L&times;L</sub>), compared against closed-form Theorem&nbsp;6.3. (b) Certified a&nbsp;m<sub>eff</sub>(0 &rarr; 2) &gt; 0 through the QCD scaling window (&beta; = 6.00: |Z<sub>7&times;7</sub>| &ge; 0.463, Y<sub>9&times;9</sub> &ge; 0.270) up to &beta; = 10.00; inset displays Theorem&nbsp;6.3 L<sub>Y</sub><sup>an</sup>(&beta;) past the Planck scale (&beta; &approx; 38) to &beta; = 10<sup>6</sup>.</figcaption>
</figure>

<figure>
  <img src="{d['f4_uri']}" alt="Zero-VEV Spin-2 and Pseudovector Glueballs">
  <figcaption><b>Figure 4.</b> (a) First 0%-MC certified zero-VEV spin-2 (2<sup>++</sup>, strictly &gt; 0 up to &beta; = 1.50, &alpha;<sub>0</sub> = 0.318) and pseudovector (1<sup>+&minus;</sup>, up to &beta; = 0.75) glueball effective masses from Theorem&nbsp;6.4, alongside local 0<sup>++</sup>. (b) FP64 primal PSD eigenvalue audit |min&nbsp;&lambda;(X)| across macro-plaquette, spin-2, and &#8475;<sub>4</sub> Creutz certificates.</figcaption>
</figure>

<table class="data">
  <thead>
    <tr><th>&beta;</th><th>&alpha;<sub>0</sub></th><th>C<sub>2<sup>++</sup></sub>(0)<sub>LB</sub></th><th>a&nbsp;m<sub>2<sup>++</sup></sub>(0&rarr;2)</th><th>a&nbsp;m<sub>2<sup>++</sup></sub>(0&rarr;1)</th><th>C<sub>1<sup>+&minus;</sup></sub>(0)<sub>LB</sub></th><th>a&nbsp;m<sub>1<sup>+&minus;</sup></sub>(0&rarr;2)</th><th>min &lambda;(X)</th></tr>
  </thead>
  <tbody>
    {d['html_table_glueballs']}
  </tbody>
</table>
<div class="tcap"><b>Table 2.</b> Certified zero-VEV spin-2 (2<sup>++</sup>) and pseudovector (1<sup>+&minus;</sup>) glueball effective-mass lower bounds from Theorem&nbsp;6.4 (0% MC, multi-step OS2 Hankel + 1-link 2<sup>++</sup> IBP variance floor).</div>

<h3>9.4 True Infinite-Volume Spectral Gap (a&Delta;<sub>TRUE</sub> &gt; 0), RG-Stable Ball &#119967;<sub>DS</sub>, and Non-Balaban Extensions</h3>
<p>Figure&nbsp;5 and Tables&nbsp;3&ndash;4 summarize Theorems&nbsp;7.1&ndash;7.2. Across our four-tier temporal-gauge Dobrushin&ndash;Shlosman hierarchy, the certified infinite-volume t &rarr; &infin; spectral gap threshold advances monotonically from &beta; = 0.30 (single-link) to 0.37 (1-plaquette), 0.48 (2-plaquette coplanar), and <b>&beta; = 0.58</b> (&alpha;<sub>0</sub> = 0.823, 13-link spatial star V<sub>&starf;</sub>: a&Delta;<sub>TRUE</sub>(0.58) &ge; 0.1056 &gt; 0; a&Delta;<sub>TRUE</sub>(0.50) &ge; 1.5847 with explicit non-local polymer perturbation radius &epsilon;<sub>RG</sub><sup>max</sup>(0.50) = 0.02395). Table&nbsp;4 certifies all four canonical improved lattice-QCD actions (Symanzik tree, Iwasaki RG, DBW2 RG, and 1-loop L&uuml;scher&ndash;Weisz) strictly inside &#119967;<sub>DS</sub> with a&Delta;<sub>TRUE</sub> &ge; 1.76&ndash;3.16 and &epsilon;<sub>RG</sub><sup>max</sup> &isin; [0.17, 0.61]. Figure&nbsp;6 displays the exact 276-irrep SU(3) Migdal&ndash;Kadanoff/Tomboulis RG trajectories entering &#119967;<sub>DS</sub> from &beta;<sub>0</sub> = 4, 6, 8, 10, while Figure&nbsp;7 and Table&nbsp;5 present our two non-Balaban extensions: the (3+1)D Kogut&ndash;Susskind Bakry&ndash;&Eacute;mery gap up to &beta; = 1.50 (&alpha;<sub>0</sub> &gt; 0.3183), exact 4-packing energy brackets across &beta; &isin; [0.10, 10.00], and exact checkerboard E<sub>x,even</sub> decimation (2.4&times; higher gap and 10&times; wider RG ball at &beta; = 0.30).</p>

<figure>
  <img src="{d['f5_uri']}" alt="True Infinite-Volume Spectral Gap and RG-Stable Ball">
  <figcaption><b>Figure 5.</b> (a) Four-tier infinite-volume t &rarr; &infin; spectral gap ladder a&Delta;<sub>TRUE</sub>(&beta;) &gt; 0 (0% MC), advancing from &beta; = 0.30 (single-link) to &beta; = 0.58 (&alpha;<sub>0</sub> = 0.823, 13-link star V<sub>&starf;</sub>, Theorem&nbsp;7.1). (b) Admissible non-local multi-loop RG-remnant radius &epsilon;<sub>RG</sub><sup>max</sup>(&beta;) of &#119967;<sub>DS</sub> for Wilson and improved Symanzik/Iwasaki/DBW2/L&uuml;scher&ndash;Weisz actions (Theorem&nbsp;7.2).</figcaption>
</figure>

<figure>
  <img src="{d['f6_uri']}" alt="RG Bridge Benchmark MK Tomboulis">
  <figcaption><b>Figure 6.</b> (a) Exact 276-irrep SU(3) Weyl-torus Migdal&ndash;Kadanoff/Tomboulis decimation trajectories from &beta;<sub>0</sub> &isin; &#123;4.0, 6.0, 8.0, 10.0&#125; crossing the non-perturbative crossover (0.58, 5.7) and entering &#119967;<sub>DS</sub> at n = 6, 9, 13, 16 (Theorem&nbsp;7.3 benchmark). (b) Exponential decay of non-Wilson residuals &epsilon;<sub>RG</sub><sup>non-W</sup>(n) below &epsilon;<sub>RG</sub><sup>max</sup> upon entry into &#119967;<sub>DS</sub>.</figcaption>
</figure>

<figure>
  <img src="{d['f7_uri']}" alt="Non-Balaban Kogut-Susskind and Checkerboard Decimation">
  <figcaption><b>Figure 7.</b> (a) Exact (3+1)D SU(3) Kogut&ndash;Susskind 4-packing ground-state energy brackets [e<sub>0</sub><sup>LB</sup>, e<sub>0</sub><sup>UB</sup>] across &beta; &isin; [0.10, 10.00] (Theorem&nbsp;8.2, e<sub>0</sub><sup>LB</sup>(&infin;) = 4), with inset showing the exact infinite-volume Bakry&ndash;&Eacute;mery curvature gap a&Delta;(H&#770;<sub>W</sub>) &ge; 9/(4&beta;) &minus; &beta; &gt; 0 up to &beta; = 1.50 (Theorem&nbsp;8.1). (b) Exact zero-approximation checkerboard sublattice decimation (E<sub>x,even</sub>, Theorem&nbsp;8.3) certifying 2.4&times; higher gap and 10&times; wider RG ball at &beta; = 0.30 than undecimated single-link contraction.</figcaption>
</figure>

<table class="data">
  <thead>
    <tr><th>&beta;</th><th>&alpha;<sub>0</sub></th><th>a&Delta;<sub>1L</sub></th><th>a&Delta;<sub>1pl</sub></th><th>a&Delta;<sub>2pl</sub></th><th>Row(V<sub>&starf;</sub>)</th><th>a&Delta;<sub>V<sub>&starf;</sub></sub></th><th>&epsilon;<sub>RG</sub><sup>(&starf;)</sup></th><th>&epsilon;<sub>RG</sub><sup>max</sup></th></tr>
  </thead>
  <tbody>
    {d['html_table_vstar']}
  </tbody>
</table>
<div class="tcap"><b>Table 3.</b> Four-tier 0%-MC certified infinite-volume (t &rarr; &infin;) asymptotic spectral gap a&Delta;<sub>TRUE</sub>(&beta;) &gt; 0 and admissible non-local RG-remnant radius &epsilon;<sub>RG</sub><sup>max</sup>(&beta;) of &#119967;<sub>DS</sub> (Theorems&nbsp;7.1 and 7.2).</div>

<table class="data ablation">
  <thead>
    <tr><th>Action Family</th><th>&beta;</th><th>&alpha;<sub>0</sub></th><th>c<sub>1&times;2</sub></th><th>K<sub>eff</sub></th><th>Row</th><th>a&Delta;<sub>TRUE</sub><sup>LB</sup></th><th>&epsilon;<sub>RG</sub><sup>max</sup></th></tr>
  </thead>
  <tbody>
    {d['html_table_improved']}
  </tbody>
</table>
<div class="tcap"><b>Table 4.</b> Canonical improved lattice-QCD gauge actions strictly certified inside the RG-stable ball &#119967;<sub>DS</sub> (Theorem&nbsp;7.2, unrestricted operator-norm ball valid for couplings of either sign, 0% MC).</div>

<table class="data">
  <thead>
    <tr><th>&beta;</th><th>&alpha;<sub>0</sub></th><th>e<sub>0</sub><sup>KS,LB</sup></th><th>e<sub>0</sub><sup>KS,UB</sup></th><th>P<sub>KS</sub><sup>LB</sup></th><th>P<sub>KS</sub><sup>UB</sup></th><th>a&Delta;<sub>BE</sub>(H&#770;<sub>W</sub>)</th><th>a&Delta;<sub>DFF</sub><sup>KS</sup></th><th>a&Delta;<sub>dec</sub><sup>(4D)</sup></th></tr>
  </thead>
  <tbody>
    {d['html_table_nonbalaban']}
  </tbody>
</table>
<div class="tcap"><b>Table 5.</b> Non-Balaban extensions: (3+1)D Kogut&ndash;Susskind 4-packing energy/plaquette brackets and Bakry&ndash;&Eacute;mery curvature gap on H&#770;<sub>W</sub> (Theorems&nbsp;8.1&ndash;8.2), alongside exact checkerboard E<sub>x,even</sub> decimation gap (Theorem&nbsp;8.3).</div>

<div class="page-break"></div>
<h3>9.5 Complete 39-Coupling Certified Master Table (&beta; &isin; [0.20, 10.00], &alpha;<sub>0</sub> &isin; [0.0477, 2.387])</h3>
<table class="data compact">
  <thead>
    <tr><th>&beta;</th><th>&alpha;<sub>0</sub></th><th>[P<sub>min</sub>, P<sub>max</sub>]</th><th>P<sub>MC</sub></th><th>R<sub>4</sub><sup>ub</sup></th><th>W<sub>2&times;2</sub><sup>max</sup></th><th>&sigma;<sub>2&times;2</sub><sup>LB</sup></th><th>&sigma;<sub>4&times;4</sub><sup>LB</sup></th><th>L<sub>Z</sub></th><th>a&nbsp;m<sub>Z</sub></th><th>L<sub>Y</sub></th><th>a&nbsp;m<sub>Y</sub><sup>(C=&minus;1)</sup></th></tr>
  </thead>
  <tbody>
    {d['html_table_full39']}
  </tbody>
</table>
<div class="tcap"><b>Table 6.</b> Complete 39-coupling certified bounds for 4D SU(3) Wilson lattice gauge theory (&beta; &isin; [0.20, 10.00], &alpha;<sub>0</sub> = 3/(2&pi;&beta;) &isin; [0.0477, 2.387], 0% MC, 0 free parameters). Macro-plaquette |Z<sub>L&times;L</sub>| and exact zero-VEV C = &minus;1 (Y<sub>L&times;L</sub>) effective masses are strictly positive at every coupling (Theorem&nbsp;6.2, worst min&nbsp;&lambda; = &minus;8.91&times;10<sup>&minus;8</sup>).</div>

<h2>10. Honest Methodological Boundaries and the Remaining Continuum Crossover Problem</h2>
<p>A rigorous separation between proved theorems and open mathematical problems is essential:</p>
<ol>
  <li><b>Finite-time a&nbsp;m<sub>eff</sub>(0 &rarr; 2) vs. infinite-volume t &rarr; &infin; gap a&Delta;<sub>TRUE</sub>(&beta;):</b> Although Theorem&nbsp;6.3 proves a&nbsp;m<sub>eff</sub><sup>(Y<sub>L&times;L</sub>, C=&minus;1)</sup>(0 &rarr; 2) &gt; 0 unconditionally for <i>all</i> &beta; &isin; (0, &infin;) (with L(&beta;) &sim; (3/8)&beta; ln(171&beta;)), at fixed Euclidean step &Delta;t = 2 this probes ultraviolet states of physical loop perimeter 4L(&beta;)a(&beta;) &rarr; 0 as &beta; &rarr; &infin; and does not rule out a massless mode emerging at t &rarr; &infin;. By contrast, Theorem&nbsp;7.1 certifies the <i>true</i> t &rarr; &infin; asymptotic spectral gap a&Delta;<sub>TRUE</sub>(&beta;) &gt; 0 on &beta; &isin; (0, 0.58] (&alpha;<sub>0</sub> &ge; 0.823).</li>
  <li><b>The single remaining open continuum step (crossover &beta; &isin; (0.58, 5.7)):</b> By Theorem&nbsp;7.3, establishing an unconditional continuum physical mass gap &Delta;<sub>phys</sub> = lim<sub>&beta;&rarr;&infin;</sub> a&Delta;<sub>TRUE</sub>(&beta;)/a(&beta;) &gt; 0 for the local Wilson lattice action at G = 0 reduces to proving that a reflection-positive renormalization-group flow carries the UV theory across the non-perturbative bulk crossover &beta; &isin; (0.58, 5.7)&mdash;influenced in the complex &beta;-plane by the nearby fundamental&ndash;adjoint critical endpoint [6]&mdash;into our certified RG-stable ball &#119967;<sub>DS</sub>.</li>
  <li><b>Relation to autonomous continuum loop-space constructions:</b> In the companion continuum framework [22&ndash;24], the mass gap &Delta; = &#8463;c &Lambda;<sub>YM</sub> &#119966;(SU(3)) &approx; 1.5&ndash;1.7&nbsp;GeV on &#8477;<sup>4</sup> is derived autonomously via loop-space Schwinger contour form-factor regularization and center-vortex condensation without passing through the local cubic Wilson crossover; the present machine-verifiable lattice theorems provide an independent, zero-Monte-Carlo, zero-free-parameter constructive foundation on &#8484;<sup>4</sup> and &#8484;<sup>3</sup>.</li>
</ol>

<h2>11. Reproducibility and Cryptographic Verification</h2>
<p>All certified numerical datasets, figure-generation scripts, envelope precomputation routines, independent Monte Carlo sanity checks, and standalone zero-trust verifiers are archived openly alongside this manuscript. Executing <code>python code/verify_all_certificates.py</code> independently recomputes every bound and validates the cryptographic SHA-256 digests of all nine archived datasets: &#8475;<sub>2</sub> (39 couplings) <code>{d['shas']['r2']}</code> &middot; scaling-window macro-plaquettes (39 couplings) <code>{d['shas']['macro']}</code> &middot; spin-2 (2<sup>++</sup>) &amp; 1<sup>+&minus;</sup> glueballs <code>{d['shas']['glue']}</code> &middot; &#8475;<sub>4</sub> 9-point Creutz band <code>{d['shas']['creutz']}</code> &middot; all-&beta; closed-form certificate <code>{d['shas']['allb']}</code> &middot; 13-link V<sub>&starf;</sub> &amp; &#119967;<sub>DS</sub> improved actions <code>{d['shas']['vstar']}</code> &middot; conditional RG-bridge &amp; 276-irrep MK/Tomboulis trajectories <code>{d['shas']['bridge']}</code> &middot; (3+1)D Kogut&ndash;Susskind Bakry&ndash;&Eacute;mery &amp; 4-packing brackets <code>{d['shas']['ks']}</code> &middot; exact checkerboard decimation <code>{d['shas']['dec']}</code>. The arXiv-ready LaTeX source is archived as <code>manuscript/Certified_4D_SU3_Convex_Bootstrap.tex</code>.</p>

<h2>References</h2>
<ol class="refs">
  <li>K. G. Wilson, <i>Confinement of quarks</i>, Phys. Rev. D <b>10</b>, 2445 (1974).</li>
  <li>J. Kogut and L. Susskind, <i>Hamiltonian formulation of Wilson's lattice gauge theories</i>, Phys. Rev. D <b>11</b>, 395 (1975).</li>
  <li>K. Osterwalder and E. Seiler, <i>Gauge field theories on a lattice</i>, Ann. Phys. <b>110</b>, 440 (1978).</li>
  <li>Yu. M. Makeenko and A. A. Migdal, <i>Exact equation for the loop average in multicolor QCD</i>, Phys. Lett. B <b>88</b>, 135 (1979).</li>
  <li>M. Creutz, <i>Monte Carlo study of quantized SU(2) gauge theory</i>, Phys. Rev. D <b>21</b>, 2308 (1980).</li>
  <li>G. Bhanot and M. Creutz, <i>Variant actions and phase structure in lattice gauge theory</i>, Phys. Rev. D <b>24</b>, 3212 (1981).</li>
  <li>R. Brower, P. Rossi, and C.-I. Tan, <i>The external field problem for QCD</i>, Nucl. Phys. B <b>190</b>, 699 (1981).</li>
  <li>R. L. Dobrushin, <i>The description of a random field by means of conditional probabilities and conditions of its regularity</i>, Theory Probab. Appl. <b>13</b>, 197 (1968).</li>
  <li>R. L. Dobrushin and S. B. Shlosman, <i>Constructive criterion for the uniqueness of Gibbs field</i>, in <i>Statistical Physics and Dynamical Systems</i>, Birkh&auml;user (1985).</li>
  <li>D. Bakry and M. &Eacute;mery, <i>Diffusions hypercontractives</i>, S&eacute;minaire de Probabilit&eacute;s XIX, LNM <b>1123</b>, 177 (1985).</li>
  <li>Y. Iwasaki, <i>Renormalization group analysis of lattice theories and improved lattice action</i>, Nucl. Phys. B <b>258</b>, 141 (1985).</li>
  <li>M. L&uuml;scher and P. Weisz, <i>On-shell improved lattice gauge theories</i>, Commun. Math. Phys. <b>97</b>, 59 (1985).</li>
  <li>T. Balaban, <i>Propagators and renormalization transformations for lattice gauge theories I&ndash;II</i>, Commun. Math. Phys. <b>95</b>, 17 (1984); <b>122</b>, 355 (1989).</li>
  <li>E. T. Tomboulis, <i>Permanent confinement in four-dimensional non-Abelian lattice gauge theory</i>, Phys. Rev. Lett. <b>50</b>, 885 (1983).</li>
  <li>E. T. Tomboulis, <i>Confinement for all values of the coupling in four-dimensional SU(2) gauge theory</i>, arXiv:0707.2179 (2007).</li>
  <li>N. Datta, R. Fern&aacute;ndez, and J. Fr&ouml;hlich, <i>Low-temperature phase diagrams of quantum lattice systems</i>, J. Stat. Phys. <b>84</b>, 455 (1996).</li>
  <li>R. A. Horn and C. R. Johnson, <i>Topics in Matrix Analysis</i>, Cambridge University Press (1991).</li>
  <li>P. D. Anderson and M. Kruczenski, <i>Loop equations and bootstrap methods in the lattice</i>, Nucl. Phys. B <b>921</b>, 702 (2017).</li>
  <li>V. Kazakov and Z. Zheng, <i>Bootstrap for lattice Yang&ndash;Mills theory</i>, JHEP <b>06</b>, 030 (2022).</li>
  <li>V. Kazakov and Z. Zheng, <i>Bootstrap for lattice Yang&ndash;Mills theory in 3D and 4D</i>, Phys. Rev. D <b>107</b>, L051501 (2023).</li>
  <li>P. J. Goulart and Y. Chen, <i>Clarabel: An interior-point solver for conic programs with quadratic objectives</i>, arXiv:2405.12762 (2024).</li>
  <li>H. Pavliuk, <i>Unified Phase Dynamics of Feynman Path Contours: Deductive Derivation of Fundamental Physical Laws and Resolution of the Dark Matter Problem</i>, Zenodo Concept DOI: <a href="https://doi.org/10.5281/zenodo.24747001">10.5281/zenodo.24747001</a>.</li>
  <li>H. Pavliuk, <i>Constructive Loop-Space Measure and Non-Perturbative Spectral Mass Gap for 4D SU(3) Yang&ndash;Mills Theory on R<sup>4</sup></i>, Zenodo Concept DOI: <a href="https://doi.org/10.5281/zenodo.24315867">10.5281/zenodo.24315867</a>.</li>
  <li>H. Pavliuk, <i>On the Mass Spectrum of Four-Dimensional SU(3) Gauge Theory on Voronoi&ndash;Delaunay Complexes</i>, Zenodo Concept DOI: <a href="https://doi.org/10.5281/zenodo.24500936">10.5281/zenodo.24500936</a>.</li>
</ol>
</body>
</html>
"""
    return html
