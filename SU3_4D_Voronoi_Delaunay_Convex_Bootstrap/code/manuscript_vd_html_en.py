#!/usr/bin/env python3
"""
Journal-Grade Print-Ready HTML -> PDF Builder (English) for:
  "Dual-Certified Convex Bootstrap and Uniform Strong-Coupling Spectral Gap Bounds
   for Four-Dimensional SU(3) Yang-Mills Theory on Foliated Voronoi-Delaunay Complexes"
Compiles the complete LaTeX source from manuscript_vd_tex_en.py 1-to-1 into offline
print-ready journal HTML (zero CDN dependencies, exact theorem/equation/table/figure
cross-references, complete proofs of all 16 theorems/lemmas/propositions, all 9 tables,
all 5 figures, Appendices A & B, and all 21 references) with zero-leak LaTeX verification.
"""
from __future__ import annotations

import html as _html
import re
from typing import Any, Dict, List, Tuple

import manuscript_vd_tex_en as mtex


# ==============================================================================
# 1. BALANCED-BRACE PARSING & OFFLINE MATH-TO-HTML CONVERTER
# ==============================================================================
_GREEK_AND_SYM: Dict[str, str] = {
    r"\alpha": "&alpha;", r"\beta": "&beta;", r"\gamma": "&gamma;", r"\delta": "&delta;",
    r"\epsilon": "&epsilon;", r"\varepsilon": "&epsilon;", r"\zeta": "&zeta;", r"\eta": "&eta;",
    r"\theta": "&theta;", r"\vartheta": "&vartheta;", r"\iota": "&iota;", r"\kappa": "&kappa;",
    r"\lambda": "&lambda;", r"\mu": "&mu;", r"\nu": "&nu;", r"\xi": "&xi;",
    r"\pi": "&pi;", r"\rho": "&rho;", r"\sigma": "&sigma;", r"\tau": "&tau;",
    r"\upsilon": "&upsilon;", r"\phi": "&phi;", r"\varphi": "&phi;", r"\chi": "&chi;",
    r"\psi": "&psi;", r"\omega": "&omega;",
    r"\Gamma": "&Gamma;", r"\Delta": "&Delta;", r"\Theta": "&Theta;", r"\Lambda": "&Lambda;",
    r"\Xi": "&Xi;", r"\Pi": "&Pi;", r"\Sigma": "&Sigma;", r"\Upsilon": "&Upsilon;",
    r"\Phi": "&Phi;", r"\Psi": "&Psi;", r"\Omega": "&Omega;",
    r"\infty": "&infin;", r"\partial": "&part;", r"\nabla": "&nabla;", r"\forall": "&forall;",
    r"\exists": "&exist;", r"\emptyset": "&empty;", r"\in": "&in;", r"\notin": "&notin;",
    r"\ni": "&ni;", r"\subset": "&sub;", r"\subseteq": "&sube;", r"\supset": "&sup;", r"\supseteq": "&supe;", r"\cup": "&cup;",
    r"\cap": "&cap;", r"\sqcup": "&#8852;", r"\bigcup": "&#8899;", r"\bigcap": "&#8898;",
    r"\bigoplus": "&#8853;", r"\oplus": "&oplus;", r"\otimes": "&otimes;", r"\times": "&times;",
    r"\cdot": "&middot;", r"\cdots": "&ctdot;", r"\dots": "&hellip;", r"\ldots": "&hellip;",
    r"\pm": "&plusmn;", r"\mp": "&#8723;", r"\le": "&le;", r"\leq": "&le;", r"\ge": "&ge;",
    r"\geq": "&ge;", r"\ll": "&#8810;", r"\gg": "&#8811;", r"\neq": "&ne;", r"\ne": "&ne;",
    r"\equiv": "&equiv;", r"\approx": "&asymp;", r"\sim": "&sim;", r"\propto": "&prop;",
    r"\succeq": "&#10928;", r"\preceq": "&#10927;", r"\succ": "&#8827;", r"\prec": "&#8826;",
    r"\to": "&rarr;", r"\rightarrow": "&rarr;", r"\leftarrow": "&larr;",
    r"\leftrightarrow": "&harr;", r"\mapsto": "&#8614;", r"\implies": "&rArr;",
    r"\Longrightarrow": "&rArr;", r"\iff": "&hArr;", r"\Longleftrightarrow": "&hArr;",
    r"\xrightarrow": "&rarr;", r"\dagger": "&dagger;", r"\star": "&#8902;",
    r"\triangle": "&Delta;", r"\diamond": "&#9671;", r"\circ": "&#8728;", r"\setminus": "&#8726;",
    r"\perp": "&perp;", r"\parallel": "&parallel;", r"\angle": "&ang;", r"\ell": "&#8467;",
    r"\sum": "&sum;", r"\prod": "&prod;", r"\int": "&int;",
    r"\langle": "&lang;", r"\rangle": "&rang;", r"\lceil": "&lceil;", r"\rceil": "&rceil;",
    r"\lfloor": "&lfloor;", r"\rfloor": "&rfloor;", r"\Vert": "&#8214;", r"\|": "&#8214;",
    r"\top": "&#8868;", r"\bot": "&perp;", r"\neg": "&not;", r"\wedge": "&and;", r"\vee": "&or;",
    r"\RePart": "Re", r"\ImPart": "Im", r"\Tr": "Tr", r"\Var": "Var", r"\Cov": "Cov",
    r"\diag": "diag", r"\op": "op", r"\osc": "osc", r"\cof": "cof", r"\spec": "spec",
    r"\supp": "supp", r"\ln": "ln", r"\log": "log", r"\exp": "exp", r"\sin": "sin",
    r"\cos": "cos", r"\tan": "tan", r"\sinh": "sinh", r"\cosh": "cosh", r"\tanh": "tanh",
    r"\arcsin": "arcsin", r"\arccos": "arccos", r"\arctan": "arctan",
    r"\sup": "sup", r"\inf": "inf", r"\max": "max", r"\min": "min", r"\lim": "lim",
    r"\det": "det", r"\dim": "dim", r"\arg": "arg", r"\deg": "deg",
}

_BB_MAP = {"R": "&#8477;", "Z": "&#8484;", "C": "&#8450;", "N": "&#8469;", "Q": "&#8474;", "E": "&#120124;", "S": "&#120138;"}
_FRAK_MAP = {"h": "&#120101;", "s": "&#120112;", "u": "&#120114;", "g": "&#120100;"}


def _read_braced(s: str, idx: int) -> Tuple[str, int]:
    """Read {...} starting at s[idx] == '{', returning (inner, next_idx)."""
    assert idx < len(s) and s[idx] == "{", f"Expected '{{' at {idx}: {s[max(0,idx-15):idx+25]!r}"
    depth = 0
    start = idx + 1
    i = idx
    while i < len(s):
        ch = s[i]
        if ch == "\\" and i + 1 < len(s):
            i += 2
            continue
        if ch == "{":
            depth += 1
        elif ch == "}":
            depth -= 1
            if depth == 0:
                return s[start:i], i + 1
        i += 1
    raise ValueError(f"Unclosed brace starting at {idx}: {s[idx:idx+40]!r}")


def _read_arg(s: str, idx: int) -> Tuple[str, int]:
    """Read either a braced group {...} or a single token/command."""
    while idx < len(s) and s[idx] == " ":
        idx += 1
    if idx >= len(s):
        return "", idx
    if s[idx] == "{":
        return _read_braced(s, idx)
    if s[idx] == "\\":
        j = idx + 1
        if j < len(s) and not s[j].isalpha():
            return s[idx:j + 1], j + 1
        while j < len(s) and s[j].isalpha():
            j += 1
        return s[idx:j], j
    return s[idx], idx + 1


def _convert_pmatrix(inner: str) -> str:
    rows = [r.strip() for r in re.split(r"\\\\", inner.strip()) if r.strip()]
    trs = []
    for r in rows:
        cols = [c.strip() for c in r.split("&")]
        tds = "".join(f"<td>{render_math(c)}</td>" for c in cols)
        trs.append(f"<tr>{tds}</tr>")
    return '<span class="mat-wrap"><span class="mat-l">(</span><table class="mat">' + "".join(trs) + '</table><span class="mat-r">)</span></span>'


def render_math(expr: str) -> str:
    """Convert a LaTeX math expression to crisp offline HTML."""
    s = expr.strip()
    # Handle pmatrix blocks first
    while r"\begin{pmatrix}" in s:
        p0 = s.index(r"\begin{pmatrix}")
        p1 = s.index(r"\end{pmatrix}", p0)
        inner = s[p0 + len(r"\begin{pmatrix}"):p1]
        s = s[:p0] + "@@MAT@@" + _convert_pmatrix(inner) + "@@ENDMAT@@" + s[p1 + len(r"\end{pmatrix}"):]

    # Strip display sizing commands and harmless spacing
    s = re.sub(r"\\(left|right|big|Big|bigg|Bigg|bigl|bigr|Bigl|Bigr|displaystyle|textstyle)\b", "", s)
    s = s.replace(r"\,", "&thinsp;").replace(r"\;", "&ensp;").replace(r"\:", "&thinsp;").replace(r"\!", "")
    s = s.replace(r"\quad", "&emsp;").replace(r"\qquad", "&emsp;&emsp;")
    s = s.replace(r"\{", "{").replace(r"\}", "}")  # careful: handle escaped braces via sentinel
    # Actually re-do escaped braces safely before brace parsing!
    # Wait: restore properly:
    return _render_math_walk(expr.strip())


def _render_math_walk(s: str) -> str:
    """Single-pass recursive descent LaTeX-math -> offline HTML renderer."""
    out: List[str] = []
    i = 0
    n = len(s)
    while i < n:
        ch = s[i]
        if ch == "\\":
            # Check \begin{pmatrix}
            if s.startswith(r"\begin{pmatrix}", i):
                p1 = s.index(r"\end{pmatrix}", i)
                inner = s[i + len(r"\begin{pmatrix}"):p1]
                out.append(_convert_pmatrix(inner))
                i = p1 + len(r"\end{pmatrix}")
                continue
            # Two-char escaped punctuation
            if i + 1 < n and not s[i + 1].isalpha():
                esc = s[i:i + 2]
                i += 2
                if esc == r"\{":
                    out.append("{")
                elif esc == r"\}":
                    out.append("}")
                elif esc == r"\|":
                    out.append("&#8214;")
                elif esc == r"\,":
                    out.append("&thinsp;")
                elif esc == r"\;":
                    out.append("&ensp;")
                elif esc == r"\:":
                    out.append("&thinsp;")
                elif esc == r"\!":
                    pass
                elif esc == r"\ ":
                    out.append(" ")
                elif esc == r"\%":
                    out.append("%")
                elif esc == r"\_":
                    out.append("_")
                else:
                    out.append(_html.escape(esc[1]))
                continue
            # Alphabetic macro
            j = i + 1
            while j < n and s[j].isalpha():
                j += 1
            cmd = s[i:j]
            i = j
            if cmd in (r"\left", r"\right", r"\big", r"\Big", r"\bigg", r"\Bigg",
                       r"\bigl", r"\bigr", r"\Bigl", r"\Bigr", r"\displaystyle", r"\textstyle",
                       r"\limits", r"\nolimits"):
                if cmd in (r"\left", r"\right") and i < n and s[i] == ".":
                    i += 1
                continue
            if cmd == r"\quad":
                out.append("&emsp;")
                continue
            if cmd == r"\qquad":
                out.append("&emsp;&emsp;")
                continue
            if cmd in (r"\frac", r"\tfrac", r"\dfrac"):
                num, i = _read_arg(s, i)
                den, i = _read_arg(s, i)
                out.append(f'<span class="frac"><span class="num">{_render_math_walk(num)}</span><span class="den">{_render_math_walk(den)}</span></span>')
                continue
            if cmd == r"\sqrt":
                if i < n and s[i] == "[":
                    rb = s.index("]", i)
                    deg = s[i + 1:rb]
                    i = rb + 1
                    arg, i = _read_arg(s, i)
                    out.append(f'<sup>{_render_math_walk(deg)}</sup>&radic;<span class="sqrt-bar">{_render_math_walk(arg)}</span>')
                else:
                    arg, i = _read_arg(s, i)
                    out.append(f'&radic;<span class="sqrt-bar">{_render_math_walk(arg)}</span>')
                continue
            if cmd in (r"\mathrm", r"\operatorname", r"\text", r"\mbox"):
                arg, i = _read_arg(s, i)
                if cmd == r"\text":
                    out.append(f'<span class="m-rm">{render_inline_text(arg)}</span>')
                else:
                    out.append(f'<span class="m-rm">{_render_math_walk(arg)}</span>')
                continue
            if cmd in (r"\mathbf", r"\bm"):
                arg, i = _read_arg(s, i)
                out.append(f'<strong>{_render_math_walk(arg)}</strong>')
                continue
            if cmd == r"\mathcal":
                arg, i = _read_arg(s, i)
                out.append(f'<span class="m-cal">{_html.escape(arg)}</span>')
                continue
            if cmd == r"\mathbb":
                arg, i = _read_arg(s, i)
                mapped = "".join(_BB_MAP.get(c, c) for c in arg)
                out.append(f'<span class="m-bb">{mapped}</span>')
                continue
            if cmd == r"\mathfrak":
                arg, i = _read_arg(s, i)
                mapped = "".join(_FRAK_MAP.get(c, c) for c in arg)
                out.append(f'<span class="m-frak">{mapped}</span>')
                continue
            if cmd == r"\texttt":
                arg, i = _read_arg(s, i)
                out.append(f'<code>{_html.escape(arg)}</code>')
                continue
            if cmd in (r"\hat", r"\tilde", r"\bar", r"\overline", r"\widehat", r"\widetilde"):
                arg, i = _read_arg(s, i)
                inner_h = _render_math_walk(arg)
                if cmd in (r"\bar", r"\overline"):
                    out.append(f'<span class="m-bar">{inner_h}</span>')
                elif cmd in (r"\hat", r"\widehat"):
                    out.append(f'<span class="m-acc">{inner_h}<span class="acc-hat">^</span></span>')
                else:
                    out.append(f'<span class="m-acc">{inner_h}<span class="acc-tilde">~</span></span>')
                continue
            if cmd == r"\underbrace":
                arg, i = _read_arg(s, i)
                sub_html = ""
                if i < n and s[i] == "_":
                    sub_arg, i = _read_arg(s, i + 1)
                    sub_html = f'<span class="ub-sub">{_render_math_walk(sub_arg)}</span>'
                out.append(f'<span class="ub-wrap"><span class="ub-top">{_render_math_walk(arg)}</span>{sub_html}</span>')
                continue
            if cmd == r"\xrightarrow":
                arg, i = _read_arg(s, i)
                out.append(f'<span class="xarr"><span class="xarr-top">{_render_math_walk(arg)}</span><span class="xarr-bot">&rarr;</span></span>')
                continue
            if cmd == r"\not":
                arg, i = _read_arg(s, i)
                out.append(f'{_render_math_walk(arg)}&#x0338;')
                continue
            if cmd in _GREEK_AND_SYM:
                sym = _GREEK_AND_SYM[cmd]
                if sym.isalpha() and len(sym) > 1:
                    out.append(f'<span class="m-rm">{sym}</span>')
                else:
                    out.append(sym)
                continue
            # Unknown command fallback: raise error during build to catch typos!
            raise ValueError(f"Unhandled LaTeX math macro: {cmd!r} in {s[max(0,j-20):j+30]!r}")
        elif ch == "^":
            arg, i = _read_arg(s, i + 1)
            out.append(f"<sup>{_render_math_walk(arg)}</sup>")
        elif ch == "_":
            arg, i = _read_arg(s, i + 1)
            out.append(f"<sub>{_render_math_walk(arg)}</sub>")
        elif ch == "{":
            arg, i = _read_braced(s, i)
            out.append(_render_math_walk(arg))
        elif ch == "<":
            out.append("&lt;")
            i += 1
        elif ch == ">":
            out.append("&gt;")
            i += 1
        elif ch == "&":
            out.append(" ")
            i += 1
        elif ch == "-":
            out.append("&minus;")
            i += 1
        elif ch == "'":
            out.append("&prime;")
            i += 1
        else:
            if ch.isalpha():
                out.append(f"<i>{ch}</i>")
            else:
                out.append(_html.escape(ch))
            i += 1
    return "".join(out)


# ==============================================================================
# 2. INLINE TEXT & DOCUMENT COMPILER WITH AUTOMATIC CROSS-REFERENCES
# ==============================================================================
_REF_MAP: Dict[str, str] = {}
_CITE_MAP: Dict[str, int] = {}


def render_inline_text(s: str) -> str:
    r"""Convert inline LaTeX text (including $...$, \textbf, \emph, \ref, \eqref, \cite, \href) to HTML."""
    out: List[str] = []
    i = 0
    n = len(s)
    while i < n:
        ch = s[i]
        if ch == "$":
            j = i + 1
            while j < n and s[j] != "$":
                if s[j] == "\\" and j + 1 < n:
                    j += 2
                else:
                    j += 1
            math_src = s[i + 1:j]
            out.append(f'<span class="math">{_render_math_walk(math_src)}</span>')
            i = j + 1
            continue
        if ch == "~":
            out.append("&nbsp;")
            i += 1
            continue
        if s.startswith("---", i):
            out.append("&mdash;")
            i += 3
            continue
        if s.startswith("--", i):
            out.append("&ndash;")
            i += 2
            continue
        if s.startswith("``", i):
            out.append("&ldquo;")
            i += 2
            continue
        if s.startswith("''", i):
            out.append("&rdquo;")
            i += 2
            continue
        if ch == "\\":
            if i + 1 < n and not s[i + 1].isalpha():
                esc = s[i:i + 2]
                i += 2
                if esc == r"\'":
                    # Accent like \'E
                    nxt, i = _read_arg(s, i)
                    accent_map = {"E": "&Eacute;", "e": "&eacute;", "a": "&aacute;", "o": "&oacute;"}
                    out.append(accent_map.get(nxt, nxt))
                elif esc == r"\"":
                    nxt, i = _read_arg(s, i)
                    uml_map = {"o": "&ouml;", "u": "&uuml;", "a": "&auml;", "O": "&Ouml;"}
                    out.append(uml_map.get(nxt, nxt))
                elif esc == r"\%":
                    out.append("%")
                elif esc == r"\_":
                    out.append("_")
                elif esc == r"\&":
                    out.append("&amp;")
                elif esc == r"\ ":
                    out.append(" ")
                elif esc == r"\\ ":
                    out.append("<br>")
                elif esc == r"\\":
                    out.append("<br>")
                elif esc == r"\{":
                    out.append("{")
                elif esc == r"\}":
                    out.append("}")
                else:
                    out.append(_html.escape(esc[1]))
                continue
            j = i + 1
            while j < n and s[j].isalpha():
                j += 1
            cmd = s[i:j]
            i = j
            if cmd == r"\textbf":
                arg, i = _read_arg(s, i)
                out.append(f"<strong>{render_inline_text(arg)}</strong>")
            elif cmd in (r"\emph", r"\textit"):
                arg, i = _read_arg(s, i)
                out.append(f"<em>{render_inline_text(arg)}</em>")
            elif cmd == r"\texttt":
                arg, i = _read_arg(s, i)
                out.append(f"<code>{_html.escape(arg.replace(chr(92) + '_', '_'))}</code>")
            elif cmd == r"\href":
                url, i = _read_arg(s, i)
                lbl, i = _read_arg(s, i)
                out.append(f'<a href="{_html.escape(url)}">{render_inline_text(lbl)}</a>')
            elif cmd == r"\ref":
                lbl, i = _read_arg(s, i)
                val = _REF_MAP.get(lbl, lbl)
                out.append(f'<a href="#{lbl}">{val}</a>')
            elif cmd == r"\eqref":
                lbl, i = _read_arg(s, i)
                val = _REF_MAP.get(lbl, lbl)
                out.append(f'<a href="#{lbl}">({val})</a>')
            elif cmd == r"\cite":
                keys, i = _read_arg(s, i)
                nums = [str(_CITE_MAP.get(k.strip(), "?")) for k in keys.split(",")]
                out.append("[" + ",".join(nums) + "]")
            elif cmd in (r"\label", r"\noindent", r"\large"):
                if cmd == r"\label":
                    _, i = _read_arg(s, i)
            else:
                raise ValueError(f"Unhandled LaTeX text macro: {cmd!r} near {s[max(0,j-20):j+30]!r}")
            continue
        if ch == "{":
            arg, i = _read_braced(s, i)
            out.append(render_inline_text(arg))
            continue
        out.append(_html.escape(ch))
        i += 1
    return "".join(out)


def _split_paragraphs_and_blocks(body: str) -> List[Tuple[str, Any]]:
    """Tokenize a LaTeX body into structural blocks (sections, theorems, proofs, math, lists, figs, tables, paras)."""
    # Strip comment-only lines
    lines = [ln for ln in body.splitlines() if not ln.lstrip().startswith("%")]
    txt = "\n".join(lines)

    tokens: List[Tuple[str, Any]] = []
    pos = 0
    n = len(txt)

    block_envs = (
        "theorem", "lemma", "proposition", "corollary", "remark", "proof",
        "equation", "align", "enumerate", "itemize", "figure", "table", "thebibliography"
    )
    pattern = re.compile(
        r"\\appendix\b"
        r"|\\(sub)?section\{"
        r"|\\begin\{(" + "|".join(block_envs) + r")\}"
        r"|\\\["
    )

    def flush_paras(chunk: str) -> None:
        for para in re.split(r"\n\s*\n", chunk):
            p = para.strip()
            if p:
                tokens.append(("para", p))

    while pos < n:
        m = pattern.search(txt, pos)
        if not m:
            flush_paras(txt[pos:])
            break
        flush_paras(txt[pos:m.start()])
        matched = m.group(0)
        if matched == r"\appendix":
            tokens.append(("appendix", None))
            pos = m.end()
        elif matched.startswith(r"\section{") or matched.startswith(r"\subsection{"):
            kind = "subsection" if matched.startswith(r"\subsection") else "section"
            title, end_i = _read_braced(txt, m.end() - 1)
            # Check for immediate \label{...}
            lbl = ""
            m_lbl = re.match(r"\s*\\label\{([^}]+)\}", txt[end_i:])
            if m_lbl:
                lbl = m_lbl.group(1)
                end_i += m_lbl.end()
            tokens.append((kind, (title, lbl)))
            pos = end_i
        elif matched == r"\[":
            end_i = txt.index(r"\]", m.end())
            tokens.append(("dispmath", txt[m.end():end_i].strip()))
            pos = end_i + 2
        else:
            env = m.group(2)
            # Find matching \end{env} with nesting awareness
            start_inner = m.end()
            depth = 1
            scan = start_inner
            open_re = re.compile(r"\\(begin|end)\{" + re.escape(env) + r"\}")
            end_inner = -1
            end_after = -1
            for em in open_re.finditer(txt, scan):
                if em.group(1) == "begin":
                    depth += 1
                else:
                    depth -= 1
                    if depth == 0:
                        end_inner = em.start()
                        end_after = em.end()
                        break
            assert end_inner != -1, f"Unclosed \\begin{{{env}}}"
            tokens.append((env, txt[start_inner:end_inner]))
            pos = end_after
    return tokens


def _extract_opt_title_and_label(raw: str) -> Tuple[str, str, str]:
    s = raw.lstrip()
    opt = ""
    if s.startswith("["):
        depth = 0
        for idx, ch in enumerate(s):
            if ch == "[":
                depth += 1
            elif ch == "]":
                depth -= 1
                if depth == 0:
                    opt = s[1:idx]
                    s = s[idx + 1:].lstrip()
                    break
    lbl = ""
    m_lbl = re.match(r"\\label\{([^}]+)\}", s)
    if m_lbl:
        lbl = m_lbl.group(1)
        s = s[m_lbl.end():].lstrip()
    return opt, lbl, s


def _split_items(raw: str) -> List[Tuple[str, str]]:
    """Split an enumerate/itemize body into [(opt_label, text), ...] respecting nested lists."""
    tok_re = re.compile(r"\\(begin|end)\{(enumerate|itemize)\}|\\item\b")
    depth = 0
    splits: List[int] = []
    for m in tok_re.finditer(raw):
        if m.group(1) == "begin":
            depth += 1
        elif m.group(1) == "end":
            depth -= 1
        elif depth == 0:
            splits.append(m.start())
    items: List[Tuple[str, str]] = []
    for idx, st in enumerate(splits):
        end = splits[idx + 1] if idx + 1 < len(splits) else len(raw)
        s = raw[st + len(r"\item"):end].lstrip()
        opt = ""
        if s.startswith("["):
            rb = s.index("]")
            opt = s[1:rb]
            s = s[rb + 1:].lstrip()
        items.append((opt, s.strip()))
    return items


def compile_latex_to_html(tex: str, d: Dict[str, Any], lang: str = "en",
                          labels_i18n: Dict[str, str] | None = None) -> str:
    """Compile the full journal LaTeX manuscript into offline print-ready HTML with 100% 1-to-1 parity."""
    global _REF_MAP, _CITE_MAP
    _REF_MAP = {}
    _CITE_MAP = {}

    L = labels_i18n or {
        "abstract": "Abstract",
        "toc": "Contents",
        "theorem": "Theorem",
        "lemma": "Lemma",
        "proposition": "Proposition",
        "corollary": "Corollary",
        "remark": "Remark",
        "proof": "Proof.",
        "figure": "Figure",
        "table": "Table",
        "references": "References",
        "appendix": "Appendix",
        "author_line": "H. Pavliuk",
        "affil_line": (
            "Independent Researcher &middot; ORCID: "
            '<a href="https://orcid.org/0009-0000-0899-3463">0009-0000-0899-3463</a> &middot; '
            'Permanent Concept DOI: <a href="https://doi.org/10.5281/zenodo.25141157">10.5281/zenodo.25141157</a> &middot; December 2026<br>'
            'Companion Permanent Concept DOIs: '
            '<a href="https://doi.org/10.5281/zenodo.24500936">10.5281/zenodo.24500936</a> (4D Voronoi&ndash;Delaunay) &middot; '
            '<a href="https://doi.org/10.5281/zenodo.24315867">10.5281/zenodo.24315867</a> (4D SU(3) on R<sup>4</sup>) &middot; '
            '<a href="https://doi.org/10.5281/zenodo.24799502">10.5281/zenodo.24799502</a> (Emergent Gravity) &middot; '
            '<a href="https://doi.org/10.5281/zenodo.24747001">10.5281/zenodo.24747001</a> (Monograph)'
        ),
    }

    # Extract title / subtitle
    m_title = re.search(r"\\title\{", tex)
    assert m_title is not None
    title_raw, _ = _read_braced(tex, m_title.end() - 1)
    if r"\large" in title_raw:
        t_main, t_sub = title_raw.split(r"\large", 1)
        t_main = re.sub(r"\\\\(\[\d+pt\])?", "", t_main).strip()
        t_sub = t_sub.strip()
    else:
        t_main, t_sub = title_raw, ""

    # Extract document body after \maketitle
    doc_start = tex.index(r"\maketitle") + len(r"\maketitle")
    doc_end = tex.index(r"\end{document}")
    doc = tex[doc_start:doc_end]

    # Extract abstract
    m_abs = re.search(r"\\begin\{abstract\}(.*?)\\end\{abstract\}", doc, re.S)
    assert m_abs is not None
    abs_raw = m_abs.group(1).strip()
    body_raw = doc[m_abs.end():]
    body_raw = body_raw.replace(r"\tableofcontents", "").replace(r"\clearpage", "")

    # Map figure paths and HTML tables by LaTeX label
    fig_map = {
        "fig:fig1": d["f1_uri"],
        "fig:fig2": d["f2_uri"],
        "fig:fig3": d["f3_uri"],
        "fig:fig4": d["f4_uri"],
        "fig:fig5": d["f5_uri"],
        "fig:fig6": d["f6_uri"],
    }
    html_table_by_label = {
        "tab:geometry": ("Ensemble / Complex", ["Flips", "WC%", "[<i>w</i><sub>&Delta;</sub><sup>min</sup>, <i>w</i><sub>&Delta;</sub><sup>max</sup>]", "<i>K</i><sub>1,max</sub>", "&beta;<sub>BE</sub><sup>4D</sup>(&xi;=1)", "&beta;<sub>BE</sub><sup>4D</sup>(&xi;<sub>*</sub>)", "&beta;<sub>BE</sub><sup><i>W</i></sup>", "vs. <b>Z</b><sup>3</sup>"], d["html_table_geometry"]),
        "tab:ks15": ("&beta;", ["&alpha;<sub>0</sub>", "[<i>e</i><sub>0</sub><sup>LB</sup>, <i>e</i><sub>0</sub><sup>UB</sup>] / tri", "[<i>e</i><sub>0</sub><sup>LB</sup>, <i>e</i><sub>0</sub><sup>UB</sup>] / vol", "<i>a</i>&Delta;<sub>1&Delta;</sub><sup>LB</sup>", "<i>a</i>&Delta;(<i>H</i><sub><i>W</i>,VD</sub>)", "<i>a</i>&Delta;(<i>H</i><sub><i>W</i>,Z<sup>3</sup></sub>)", "Tail wt"], d["html_table_ks15"]),
        "tab:gap_ladder": ("&beta;", ["&alpha;<sub>0</sub>", "<i>a</i>&Delta;<sub>1L</sub>(&xi;=1)", "<i>a</i>&Delta;<sub>dec</sub>(&xi;=1)", "<i>a</i>&Delta;<sub>Star</sub>(&xi;=1)", "<i>a</i>&Delta;<sub>1L</sub>(&xi;<sub>*</sub>)", "<i>a</i>&Delta;<sub>Star</sub>(&xi;<sub>*</sub>)", "&epsilon;<sub>RG</sub><sup>max</sup>(&xi;<sub>*</sub>)", "<i>a</i>&Delta;<sup>Z<sup>4</sup></sup>"], d["html_table_gapladder"]),
        "tab:ensembles": ("Jitter &epsilon;", ["&beta;<sub>max</sub><sup>1L</sup>(&xi;=1)", "&beta;<sub>max</sub><sup>Star</sup>(&xi;=1)", "&beta;<sub>max</sub><sup>1L</sup>(&xi;<sub>*</sub>)", "&beta;<sub>max</sub><sup>Star</sup>(&xi;<sub>*</sub>)", "&alpha;<sub>0,min</sub><sup>Star</sup>(&xi;<sub>*</sub>)", "<i>a</i>&Delta;<sub>Star</sub><sup>&xi;<sub>*</sub></sup>(0.58)"], d["html_table_ensembles"]),
        "tab:allbeta": ("&beta;", ["&alpha;<sub>0</sub>", "<i>s</i><sub>*</sub><sup>Z<sup>4</sup></sup>", "<i>s</i><sub>*</sub><sup>VD,T1</sup>", "<i>s</i><sub>*</sub><sup>VD,T2</sup>", "(1&minus;<i>s</i><sub>*</sub><sup>T1</sup>)/(1&minus;<i>s</i><sub>*</sub><sup>Z<sup>4</sup></sup>)"], d["html_table_allbeta"]),
        "tab:sdp25": ("&beta;", ["&alpha;<sub>0</sub>", "[<i>P</i><sub>&Delta;</sub><sup>min</sup>, <i>P</i><sub>&Delta;</sub><sup>max</sup>]", "[<i>P</i><sub>&tau;,1</sub><sup>min</sup>, <i>P</i><sub>&tau;,1</sub><sup>max</sup>]", "&chi;<sub>VD</sub><sup>spatial</sup>", "<i>a m</i><sub>&Delta;</sub>", "<i>a m</i><sub><i>Y</i><sub>&Delta;</sub></sub>", "<i>a m</i><sub>2<sup>++</sup></sub>", "<i>L<sub>Z</sub></i> / <i>a m<sub>Z</sub></i>", "<i>L<sub>Y</sub></i> / <i>a m<sub>Y</sub></i>", "IV gap"], d["html_table_sdp25"]),
        "tab:macro39": ("&beta;", ["&alpha;<sub>0</sub>", "<i>u</i><sub>3,cert</sub>(&beta;<i>K</i><sub>2</sub>)", "<i>s</i><sub>*</sub>(&beta;; <i>K</i><sub>2</sub>)", "<i>L<sub>Z</sub></i>", "<i>a m<sub>Z</sub></i>(0&rarr;2)", "<i>L<sub>Y</sub></i>", "<i>a m<sub>Y</sub></i>(0&rarr;2)", "Dual-IV"], d["html_table_macro39"]),
        "tab:mc_audit": ("&beta;", ["&alpha;<sub>0</sub>", "Dual-IV <i>P</i><sub>&Delta;</sub>", "Live MC <i>P</i><sub>&Delta;</sub>", "Dual-IV <i>P</i><sub>&tau;,1</sub>", "Live MC <i>P</i><sub>&tau;,1</sub>", "Dual-IV <i>P</i><sub>&tau;,2</sub>", "Live MC <i>P</i><sub>&tau;,2</sub>"], d["html_table_mc_audit"]),
        "tab:ens_macro": ("Jitter &epsilon;", ["<i>K</i><sub>2,max</sub>(&epsilon;)", "&beta;=6: <i>L<sub>Z</sub></i> / <i>a m<sub>Z</sub></i>", "&beta;=6: <i>L<sub>Y</sub></i> / <i>a m<sub>Y</sub></i>", "&beta;=10: <i>L<sub>Z</sub></i> / <i>a m<sub>Z</sub></i>", "&beta;=10: <i>L<sub>Y</sub></i> / <i>a m<sub>Y</sub></i>", "Dual-IV"], d["html_table_ens_macro"]),
        "tab:xistab": ("&beta;", ["&alpha;<sub>0</sub>", "&xi;<sub>min</sub>(&beta;)", "&Gamma;<sub>min</sub>/<i>V</i><sub>4</sub>", "&Gamma;(&xi;<sub>*</sub>)/<i>V</i><sub>4</sub>", "&part;<sup>2</sup>&Gamma;/&part;&xi;<sup>2</sup>", "Stability"], d["html_table_xistab"]),
        "tab:emerg": ("DEC Complex / Benchmark", ["<i>c</i><sub>scalar</sub>", "<i>c</i><sub>Dirac</sub> (KD)", "<i>c</i><sub>gauge</sub> (YM)", "Pure SU(3)", "SM&minus;Higgs", "Full SM", "SM+3&nu;<sub>R</sub>"], d["html_table_emerg"]),
        "tab:c600": ("&beta;", ["&alpha;<sub>0</sub>", "600-Cell Dual-IV <i>P</i><sub>&Delta;</sub>", "600-Cell Dual-IV <i>P</i><sub>&tau;</sub>", "Flat BCC Dual-IV <i>P</i><sub>&Delta;</sub>", "<i>f</i><sub>LB</sub><sup>(600)</sup>", "IV gap", "Dual-IV"], d["html_table_c600"]),
    }
    if "html_table_headers_override" in d:
        for k, (first_col, rest_cols) in d["html_table_headers_override"].items():
            if k in html_table_by_label:
                html_table_by_label[k] = (first_col, rest_cols, html_table_by_label[k][2])

    tokens = _split_paragraphs_and_blocks(body_raw)

    # PASS 1: collect all section, theorem, equation, figure, table, and bibitem numbers
    sec_num = 0
    sub_num = 0
    thm_num = 0
    eq_num = 0
    fig_num = 0
    tab_num = 0
    in_app = False
    toc_entries: List[Tuple[str, str, str]] = []

    def sec_id_str() -> str:
        return chr(ord("A") + sec_num - 1) if in_app else str(sec_num)

    def scan_nested_eqs(raw_chunk: str) -> None:
        nonlocal eq_num
        for bt, bv in _split_paragraphs_and_blocks(raw_chunk):
            if bt == "equation":
                eq_num += 1
                ml = re.search(r"\\label\{([^}]+)\}", bv)
                if ml:
                    _REF_MAP[ml.group(1)] = f"{sec_id_str()}.{eq_num}"
            elif bt == "align":
                for row in re.split(r"\\\\", bv):
                    if not row.strip() or r"\nonumber" in row:
                        continue
                    eq_num += 1
                    ml = re.search(r"\\label\{([^}]+)\}", row)
                    if ml:
                        _REF_MAP[ml.group(1)] = f"{sec_id_str()}.{eq_num}"
            elif bt in ("enumerate", "itemize"):
                for _, item_txt in _split_items(bv):
                    scan_nested_eqs(item_txt)

    for kind, val in tokens:
        if kind == "appendix":
            in_app = True
            sec_num = 0
            sub_num = 0
        elif kind == "section":
            sec_num += 1
            sub_num = 0
            thm_num = 0
            eq_num = 0
            title, lbl = val
            sid = sec_id_str()
            if lbl:
                _REF_MAP[lbl] = sid
            prefix = f"{L['appendix']} {sid}." if in_app else f"{sid}."
            toc_entries.append((lbl or f"sec-{sid}", prefix, title))
        elif kind == "subsection":
            sub_num += 1
            title, lbl = val
            if lbl:
                _REF_MAP[lbl] = f"{sec_id_str()}.{sub_num}"
        elif kind in ("theorem", "lemma", "proposition", "corollary", "remark"):
            thm_num += 1
            _, lbl, inner = _extract_opt_title_and_label(val)
            if lbl:
                _REF_MAP[lbl] = f"{sec_id_str()}.{thm_num}"
            scan_nested_eqs(inner)
        elif kind == "proof":
            scan_nested_eqs(val)
        elif kind == "equation":
            eq_num += 1
            ml = re.search(r"\\label\{([^}]+)\}", val)
            if ml:
                _REF_MAP[ml.group(1)] = f"{sec_id_str()}.{eq_num}"
        elif kind == "align":
            for row in re.split(r"\\\\", val):
                if not row.strip() or r"\nonumber" in row:
                    continue
                eq_num += 1
                ml = re.search(r"\\label\{([^}]+)\}", row)
                if ml:
                    _REF_MAP[ml.group(1)] = f"{sec_id_str()}.{eq_num}"
        elif kind in ("enumerate", "itemize"):
            for _, item_txt in _split_items(val):
                scan_nested_eqs(item_txt)
        elif kind == "figure":
            fig_num += 1
            ml = re.search(r"\\label\{([^}]+)\}", val)
            if ml:
                _REF_MAP[ml.group(1)] = str(fig_num)
        elif kind == "table":
            tab_num += 1
            ml = re.search(r"\\label\{([^}]+)\}", val)
            if ml:
                _REF_MAP[ml.group(1)] = str(tab_num)
        elif kind == "thebibliography":
            for idx, bm in enumerate(re.finditer(r"\\bibitem\{([^}]+)\}", val), start=1):
                _CITE_MAP[bm.group(1)] = idx

    # PASS 2: render full HTML 1-to-1
    sec_num = 0
    sub_num = 0
    thm_num = 0
    eq_num = 0
    fig_num = 0
    tab_num = 0
    in_app = False

    def render_blocks(blk_list: List[Tuple[str, Any]]) -> str:
        nonlocal sec_num, sub_num, thm_num, eq_num, fig_num, tab_num, in_app
        parts: List[str] = []
        for kind, val in blk_list:
            if kind == "appendix":
                in_app = True
                sec_num = 0
                sub_num = 0
                parts.append('<div class="app-sep"></div>')
            elif kind == "section":
                sec_num += 1
                sub_num = 0
                thm_num = 0
                eq_num = 0
                title, lbl = val
                sid = sec_id_str()
                prefix = f"{L['appendix']} {sid}." if in_app else f"{sid}."
                aid = f' id="{lbl}"' if lbl else f' id="sec-{sid}"'
                parts.append(f'<h2{aid}>{prefix} {render_inline_text(title)}</h2>')
            elif kind == "subsection":
                sub_num += 1
                title, lbl = val
                aid = f' id="{lbl}"' if lbl else ""
                parts.append(f'<h3{aid}>{sec_id_str()}.{sub_num} {render_inline_text(title)}</h3>')
            elif kind == "para":
                parts.append(f"<p>{render_inline_text(val)}</p>")
            elif kind == "dispmath":
                parts.append(f'<div class="eq-row eq-unnum"><div class="eq-body">{_render_math_walk(val)}</div></div>')
            elif kind == "equation":
                eq_num += 1
                ml = re.search(r"\\label\{([^}]+)\}", val)
                aid = f' id="{ml.group(1)}"' if ml else ""
                clean = re.sub(r"\\label\{[^}]+\}", "", val).strip()
                parts.append(
                    f'<div class="eq-row"{aid}><div class="eq-body">{_render_math_walk(clean)}</div>'
                    f'<div class="eq-num">({sec_id_str()}.{eq_num})</div></div>'
                )
            elif kind == "align":
                rows = [r.strip() for r in re.split(r"\\\\", val) if r.strip()]
                for row in rows:
                    has_nonum = r"\nonumber" in row
                    ml = re.search(r"\\label\{([^}]+)\}", row)
                    clean = re.sub(r"\\(label\{[^}]+\}|nonumber)", "", row).strip()
                    clean = clean.replace("&=", "=").replace("&", " ")
                    if has_nonum:
                        parts.append(f'<div class="eq-row eq-unnum"><div class="eq-body">{_render_math_walk(clean)}</div></div>')
                    else:
                        eq_num += 1
                        aid = f' id="{ml.group(1)}"' if ml else ""
                        parts.append(
                            f'<div class="eq-row"{aid}><div class="eq-body">{_render_math_walk(clean)}</div>'
                            f'<div class="eq-num">({sec_id_str()}.{eq_num})</div></div>'
                        )
            elif kind in ("enumerate", "itemize"):
                items = _split_items(val)
                has_opt = any(opt for opt, _ in items)
                if kind == "enumerate" and not has_opt:
                    tag = "ol"
                    lis = []
                    for _, it in items:
                        sub_blks = _split_paragraphs_and_blocks(it)
                        if len(sub_blks) == 1 and sub_blks[0][0] == "para":
                            lis.append(f"<li>{render_inline_text(sub_blks[0][1])}</li>")
                        else:
                            lis.append(f"<li>{render_blocks(sub_blks)}</li>")
                    parts.append(f"<{tag}>" + "".join(lis) + f"</{tag}>")
                elif has_opt:
                    lis = []
                    for opt, it in items:
                        sub_blks = _split_paragraphs_and_blocks(it)
                        prefix_h = f"<strong>{render_inline_text(opt)}</strong> " if opt else ""
                        if len(sub_blks) == 1 and sub_blks[0][0] == "para":
                            lis.append(f"<li>{prefix_h}{render_inline_text(sub_blks[0][1])}</li>")
                        else:
                            first_p = render_blocks(sub_blks)
                            if first_p.startswith("<p>"):
                                first_p = "<p>" + prefix_h + first_p[3:]
                            else:
                                first_p = prefix_h + first_p
                            lis.append(f"<li>{first_p}</li>")
                    parts.append('<ul class="opt-list">' + "".join(lis) + "</ul>")
                else:
                    lis = []
                    for _, it in items:
                        sub_blks = _split_paragraphs_and_blocks(it)
                        if len(sub_blks) == 1 and sub_blks[0][0] == "para":
                            lis.append(f"<li>{render_inline_text(sub_blks[0][1])}</li>")
                        else:
                            lis.append(f"<li>{render_blocks(sub_blks)}</li>")
                    parts.append("<ul>" + "".join(lis) + "</ul>")
            elif kind in ("theorem", "lemma", "proposition", "corollary", "remark"):
                thm_num += 1
                opt, lbl, inner = _extract_opt_title_and_label(val)
                aid = f' id="{lbl}"' if lbl else ""
                cls = {"theorem": "thm", "lemma": "thm lem", "proposition": "thm prop",
                       "corollary": "thm", "remark": "thm rem"}[kind]
                head_lbl = f"{L[kind]} {sec_id_str()}.{thm_num}"
                if opt:
                    head_lbl += f" ({render_inline_text(opt)})"
                inner_html = render_blocks(_split_paragraphs_and_blocks(inner))
                parts.append(f'<div class="{cls}"{aid}><div class="thm-head">{head_lbl}.</div>{inner_html}</div>')
            elif kind == "proof":
                inner_html = render_blocks(_split_paragraphs_and_blocks(val.strip()))
                if inner_html.startswith("<p>"):
                    inner_html = f'<p><em class="pf-head">{L["proof"]}</em> ' + inner_html[3:]
                else:
                    inner_html = f'<p><em class="pf-head">{L["proof"]}</em></p>' + inner_html
                if inner_html.endswith("</p>"):
                    inner_html = inner_html[:-4] + ' <span class="qed">&#9633;</span></p>'
                else:
                    inner_html += '<div class="qed-row">&#9633;</div>'
                parts.append(f'<div class="proof">{inner_html}</div>')
            elif kind == "figure":
                fig_num += 1
                ml = re.search(r"\\label\{([^}]+)\}", val)
                lbl = ml.group(1) if ml else ""
                mc = re.search(r"\\caption\{", val)
                cap_raw, _ = _read_braced(val, mc.end() - 1) if mc else ("", 0)
                uri = fig_map.get(lbl, "")
                parts.append(
                    f'<figure id="{lbl}"><img src="{uri}" alt="{L["figure"]} {fig_num}">'
                    f'<figcaption><strong>{L["figure"]} {fig_num}.</strong> {render_inline_text(cap_raw)}</figcaption></figure>'
                )
            elif kind == "table":
                tab_num += 1
                ml = re.search(r"\\label\{([^}]+)\}", val)
                lbl = ml.group(1) if ml else ""
                mc = re.search(r"\\caption\{", val)
                cap_raw, _ = _read_braced(val, mc.end() - 1) if mc else ("", 0)
                first_col, rest_cols, rows_html = html_table_by_label[lbl]
                ths = f"<th>{first_col}</th>" + "".join(f"<th>{c}</th>" for c in rest_cols)
                wide_cls = " compact-tbl" if lbl in ("tab:sdp25", "tab:geometry", "tab:mc_audit", "tab:macro39") else ""
                parts.append(
                    f'<div class="tbl-wrap" id="{lbl}">'
                    f'<div class="tbl-cap"><strong>{L["table"]} {tab_num}.</strong> {render_inline_text(cap_raw)}</div>'
                    f'<table class="data{wide_cls}"><thead><tr>{ths}</tr></thead><tbody>{rows_html}</tbody></table></div>'
                )
            elif kind == "thebibliography":
                bib_items = re.split(r"\\bibitem\{([^}]+)\}", val)
                lis = []
                # bib_items[0] is "{99}" header, then pairs (key, body)
                for idx in range(1, len(bib_items), 2):
                    key = bib_items[idx].strip()
                    btxt = bib_items[idx + 1].strip()
                    num = _CITE_MAP[key]
                    lis.append(f'<li><span class="bib-num">[{num}]</span> {render_inline_text(btxt)}</li>')
                parts.append(f'<h2 id="sec-refs">{L["references"]}</h2><ul class="bib">' + "".join(lis) + "</ul>")
        return "\n".join(parts)

    abs_html = render_blocks(_split_paragraphs_and_blocks(abs_raw))
    body_html = render_blocks(tokens)
    toc_html = "".join(
        f'<li><a href="#{tid}"><strong>{pref}</strong> {render_inline_text(ttl)}</a></li>'
        for tid, pref, ttl in toc_entries
    )
    title_html = render_inline_text(t_main)
    sub_html = render_inline_text(t_sub)
    plain_title = re.sub(r"<[^>]+>", "", title_html)

    full_html = f"""<!DOCTYPE html>
<html lang="{lang}">
<head>
<meta charset="UTF-8">
<meta name="citation_title" content="{plain_title}">
<meta name="citation_author" content="Pavliuk, Hryhorii">
<meta name="citation_publication_date" content="2026/12/13">
<meta name="citation_doi" content="10.5281/zenodo.25141157">
<meta name="DC.identifier" content="doi:10.5281/zenodo.25141157">
<title>{plain_title}</title>
<style>
  @page {{
    size: A4;
    margin: 18mm 18mm 19mm 18mm;
    @bottom-center {{
      content: counter(page);
      font-family: "Georgia", "Times New Roman", serif;
      font-size: 9pt;
      color: #444;
    }}
  }}
  @page :first {{ @bottom-center {{ content: ""; }} }}
  body {{
    font-family: "Georgia", "Times New Roman", serif;
    font-size: 9.7pt;
    line-height: 1.44;
    color: #1a202c;
    max-width: 174mm;
    margin: 0 auto;
  }}
  a {{ color: #1a4b84; text-decoration: none; }}
  h1 {{ font-size: 14.2pt; line-height: 1.26; text-align: center; font-weight: bold; margin: 0 0 5pt 0; color: #111; }}
  .subtitle {{ font-size: 9.8pt; line-height: 1.32; text-align: center; color: #2c3e50; margin: 0 0 9pt 0; }}
  .author {{ text-align: center; font-size: 10.4pt; font-weight: bold; margin-bottom: 3pt; }}
  .affil {{ text-align: center; font-size: 8.1pt; color: #4a5568; margin-bottom: 10pt; line-height: 1.38; }}
  .abstract-box {{
    margin: 0 3mm 10pt 3mm; padding: 7.5pt 10pt; background: #fafafa;
    border-top: 0.8pt solid #cbd5e0; border-bottom: 0.8pt solid #cbd5e0;
    font-size: 8.3pt; line-height: 1.35; text-align: justify;
  }}
  .abstract-box p {{ margin: 0 0 4pt 0; }}
  .abstract-box li {{ margin-bottom: 2.2pt; }}
  .abstract-title {{ text-align: center; font-weight: bold; font-size: 9.0pt; letter-spacing: 0.05em; text-transform: uppercase; margin-bottom: 5pt; color: #1a365d; }}
  .toc {{
    page-break-before: always; break-inside: avoid; margin: 0 0 12pt 0; padding: 8pt 12pt;
    border: 0.6pt solid #cbd5e0; background: #fdfdfd; font-size: 8.9pt; line-height: 1.48;
  }}
  .toc-title {{ font-weight: bold; font-size: 9.6pt; margin-bottom: 5pt; color: #1a365d; text-transform: uppercase; letter-spacing: 0.04em; }}
  .toc ul {{ list-style: none; margin: 0; padding-left: 0; }}
  .toc li {{ margin-bottom: 2.5pt; }}
  h2 {{ font-size: 11.4pt; color: #1a365d; border-bottom: 0.7pt solid #cbd5e0; padding-bottom: 2.5pt; margin: 14pt 0 7pt 0; page-break-after: avoid; }}
  h3 {{ font-size: 10.0pt; color: #2b4c7e; margin: 10pt 0 4.5pt 0; page-break-after: avoid; }}
  p {{ margin: 0 0 6.5pt 0; text-align: justify; hyphens: auto; }}
  ul, ol {{ margin: 3pt 0 7pt 0; padding-left: 17pt; }}
  ul.opt-list {{ list-style: none; padding-left: 8pt; }}
  li {{ margin-bottom: 3pt; text-align: justify; }}
  .thm {{
    background: #fcfdfd; border: 0.6pt solid #cbd5e0; border-left: 2.8pt solid #1a5276;
    padding: 7pt 10pt; margin: 8.5pt 0 6pt 0;
  }}
  .thm.prop {{ border-left-color: #5b2c6f; }}
  .thm.lem {{ border-left-color: #0f766e; }}
  .thm.rem {{ border-left-color: #9c4221; background: #fffaf5; }}
  .thm-head {{ font-weight: bold; color: #154360; margin-bottom: 3.5pt; page-break-after: avoid; }}
  .thm.prop .thm-head {{ color: #4a235a; }}
  .thm.lem .thm-head {{ color: #115e59; }}
  .thm.rem .thm-head {{ color: #7b341e; }}
  .proof {{ margin: 4pt 0 9pt 0; padding-left: 4pt; border-left: 1.2pt solid #e2e8f0; }}
  .pf-head {{ font-style: italic; font-weight: bold; color: #2d3748; }}
  .qed {{ float: right; font-style: normal; color: #4a5568; }}
  .qed-row {{ text-align: right; color: #4a5568; margin-top: -4pt; }}
  .eq-row {{
    display: flex; align-items: center; justify-content: space-between;
    margin: 5.5pt 0; padding: 2pt 2pt; page-break-inside: avoid;
  }}
  .eq-body {{ flex: 1; text-align: center; font-size: 9.4pt; line-height: 1.5; overflow-wrap: break-word; }}
  .eq-num {{ width: 34pt; text-align: right; font-size: 8.8pt; color: #4a5568; flex-shrink: 0; }}
  .math {{ white-space: normal; }}
  .m-rm, .m-rm i {{ font-style: normal; }}
  .m-cal, .m-cal i {{ font-family: "Georgia", serif; font-style: italic; font-weight: 500; }}
  .m-bb, .m-bb i {{ font-style: normal; font-weight: bold; }}
  .m-frak, .m-frak i {{ font-style: normal; }}
  .m-bar {{ border-top: 0.65pt solid #1a202c; padding-top: 0.5pt; display: inline-block; line-height: 1.05; }}
  .m-acc {{ position: relative; display: inline-block; }}
  .acc-hat, .acc-tilde {{ position: absolute; top: -0.36em; left: 50%; transform: translateX(-50%); font-size: 0.72em; font-style: normal; }}
  .frac {{ display: inline-flex; flex-direction: column; vertical-align: middle; text-align: center; margin: 0 1.5pt; font-size: 0.86em; line-height: 1.08; }}
  .frac .num {{ border-bottom: 0.65pt solid #1a202c; padding: 0 2pt 0.5pt 2pt; }}
  .frac .den {{ padding: 0.5pt 2pt 0 2pt; }}
  .sqrt-bar {{ border-top: 0.65pt solid #1a202c; padding: 0 1.5pt; }}
  .ub-wrap {{ display: inline-flex; flex-direction: column; align-items: center; vertical-align: middle; margin: 0 2pt; }}
  .ub-top {{ border-bottom: 0.8pt solid #4a5568; padding: 0 2pt; }}
  .ub-sub {{ font-size: 0.75em; color: #4a5568; }}
  .xarr {{ display: inline-flex; flex-direction: column; align-items: center; vertical-align: middle; margin: 0 3pt; line-height: 0.9; }}
  .xarr-top {{ font-size: 0.72em; }}
  .mat-wrap {{ display: inline-flex; align-items: center; vertical-align: middle; margin: 0 2pt; }}
  .mat-l, .mat-r {{ font-size: 2.1em; font-weight: 300; line-height: 0.9; padding: 0 1pt; }}
  table.mat {{ border-collapse: collapse; font-size: 0.86em; }}
  table.mat td {{ padding: 1.5pt 4pt; text-align: center; }}
  code {{ font-family: "Consolas", "Courier New", monospace; font-size: 8.4pt; background: #f4f6f8; padding: 0.5pt 2.5pt; border-radius: 2pt; }}
  figure {{ margin: 9pt 0 10pt 0; text-align: center; page-break-inside: avoid; }}
  figure img {{ max-width: 100%; height: auto; border: 0.4pt solid #e2e8f0; }}
  figcaption {{ font-size: 8.3pt; line-height: 1.35; color: #2d3748; text-align: justify; margin-top: 4pt; }}
  .tbl-wrap {{ margin: 9pt 0 11pt 0; }}
  .tbl-cap {{ font-size: 8.4pt; line-height: 1.35; color: #1a202c; margin-bottom: 4pt; text-align: justify; page-break-after: avoid; }}
  table.data {{ width: 100%; border-collapse: collapse; font-size: 7.7pt; line-height: 1.28; }}
  table.data.compact-tbl {{ font-size: 6.9pt; }}
  table.data th {{ border-top: 1.1pt solid #1a365d; border-bottom: 0.8pt solid #1a365d; padding: 3pt 3pt; text-align: right; font-weight: bold; color: #1a365d; background: #f8fafc; }}
  table.data th:first-child, table.data td:first-child {{ text-align: left; }}
  table.data td {{ border-bottom: 0.35pt solid #e2e8f0; padding: 2.3pt 3pt; text-align: right; font-variant-numeric: tabular-nums; }}
  table.data tr:last-child td {{ border-bottom: 1.1pt solid #1a365d; }}
  .app-sep {{ margin-top: 12pt; }}
  ul.bib {{ list-style: none; padding-left: 0; font-size: 8.3pt; line-height: 1.38; }}
  ul.bib li {{ margin-bottom: 3.5pt; padding-left: 24pt; text-indent: -24pt; }}
  .bib-num {{ display: inline-block; width: 22pt; font-weight: bold; color: #1a365d; }}
</style>
</head>
<body>
<h1>{title_html}</h1>
<div class="subtitle">{sub_html}</div>
<div class="author">{L["author_line"]}</div>
<div class="affil">{L["affil_line"]}</div>

<div class="abstract-box">
  <div class="abstract-title">{L["abstract"]}</div>
  {abs_html}
</div>

<div class="toc">
  <div class="toc-title">{L["toc"]}</div>
  <ul>{toc_html}</ul>
</div>

{body_html}
</body>
</html>
"""
    # Strict zero-leak check: ensure no raw LaTeX command like \alpha, \frac, \begin survived outside style/URLs!
    visible = re.sub(r"<style>.*?</style>", "", full_html, flags=re.S)
    leaks = re.findall(r"\\[A-Za-z]{2,}", visible)
    assert not leaks, f"Unrendered LaTeX macros leaked into HTML: {leaks[:10]}"
    return full_html


def build_html(d: Dict[str, Any]) -> str:
    tex = mtex.build_latex(d)
    return compile_latex_to_html(tex, d, lang="en")
