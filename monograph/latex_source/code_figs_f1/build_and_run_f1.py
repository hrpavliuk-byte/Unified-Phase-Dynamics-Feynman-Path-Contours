#!/usr/bin/env python3
"""
Isolated builder & runner for Treatise Chapters 2-6 figures (13 PNGs).
Creates 13 standalone sanitized scripts in treatise_en/code_figs_f1/,
redirects all JSON/TeX outputs to code_figs_f1/tmp/, saves the 13 PNGs
directly to treatise_en/figures/, verifies zero forbidden labels in
every make_figure() body, and renders high-resolution contact sheets.

NEVER modifies any file inside papers_28/, publication_slate_15/,
upload_ready_top15/, monograph_v7_living_book/figures/, or treatise_en/chapters/.
"""
from __future__ import annotations

import re
import subprocess
import sys
import time
from pathlib import Path
from PIL import Image, ImageDraw, ImageFont

BASE = Path(__file__).resolve().parents[4] / 'branch4_open_problems'
TREATISE_EN = BASE / "monograph_v7_living_book" / "treatise_en"
FIGURES_DIR = TREATISE_EN / "figures"
CODE_DIR = TREATISE_EN / "code_figs_f1"
TMP_DIR = CODE_DIR / "tmp"

FIGURES_DIR.mkdir(parents=True, exist_ok=True)
CODE_DIR.mkdir(parents=True, exist_ok=True)
TMP_DIR.mkdir(parents=True, exist_ok=True)

# Comprehensive regex audit for make_figure() source code
FORBIDDEN_PATTERNS = [
    (r"Paper\s+P\d+", "Paper P##"),
    (r"v4\.\d", "v4.x"),
    (r"\bB4\b", "B4"),
    (r"Branch\s*4", "Branch 4"),
    (r"Model\s*F", "Model F"),
    (r"\bVFP\b", "VFP"),
    (r"\bBMV\b", "BMV"),
    (r"P02/P20", "P02/P20"),
    (r"\bP(?:0[1-9]|1[0-9]|2[0-9])\b", "P## paper code"),
    (r"Problem\s+\d+", "Problem #"),
    (r"\[DERIVED\]", "[DERIVED]"),
    (r"\[MODEL\]", "[MODEL]"),
    (r"\[NO-GO\]", "[NO-GO]"),
    (r"\[OPEN\]", "[OPEN]"),
    (r"\[INPUT\]", "[INPUT]"),
    (r"\[POSTULATE\]", "[POSTULATE]"),
    (r"\[AXIOM\]", "[AXIOM]"),
    (r"\bNO-GO\b", "NO-GO"),
    (r"\\le(?![a-zA-Z])", r"bare \le instead of \leq"),
]

# Each spec: (target_png, relative_source_py, list_of_(old, new, expected_count))
SPECS = [
    # 1. Chapter 2: Quantum Galileo & WEP
    (
        "fig_p07_quantum_galileo_wep.png",
        r"publication_slate_15\01_flagship_top15\03_p07_quantum_galileo_wep\zenodo_github_en\code\verify_p07_quantum_galileo_wep.py",
        [
            # Redirect outputs to TMP_DIR and FIGURES_DIR
            (
                'def resolve_paths() -> tuple[Path, Path]:\n'
                '    """Support both structured (code/ + data/) and flat single-directory execution."""\n'
                '    here = Path(__file__).resolve().parent\n'
                '    if here.name == "code":\n'
                '        data_dir = here.parent / "data"\n'
                '        data_dir.mkdir(parents=True, exist_ok=True)\n'
                '        return data_dir, here.parent\n'
                '    return here, here',
                'def resolve_paths() -> tuple[Path, Path]:\n'
                '    """Isolated treatise wrapper: redirect JSON/TeX to code_figs_f1/tmp/."""\n'
                f'    tmp_dir = Path(r"{TMP_DIR}")\n'
                '    tmp_dir.mkdir(parents=True, exist_ok=True)\n'
                '    return tmp_dir, tmp_dir',
                1,
            ),
            (
                '    fig_path = root_dir / "fig_p07_quantum_galileo_wep.png"',
                f'    fig_path = Path(r"{FIGURES_DIR / "fig_p07_quantum_galileo_wep.png"}")',
                1,
            ),
            # Plot text sanitization ONLY
            (
                '"Quantum Galileo & Equivalence Principles (v4.2.0-B4): 1-Loop UV-Finite Ward Proof, Spin(3,1) Soldering & 5-Experiment Audit"',
                '"Chapter 2: Quantum Galileo & Equivalence Principles — 1-Loop Ward Proof, Spin(3,1) Soldering & 5-Experiment Audit"',
                1,
            ),
            (
                'label=r"UPD + Model F ($c_{14} = 10^{-7}$)"',
                'label=r"UPD IR $\\mathcal{Q}_D$ ($c_{14} = 10^{-7}$)"',
                1,
            ),
            (
                '("Model F LLR $\\\\eta_N$ ($c_{14}=10^{-7}$)", 4.0e-7, "#2980b9")',
                '(r"IR $\\mathcal{Q}_D$ LLR $\\eta_N$ ($c_{14}=10^{-7}$)", 4.0e-7, "#2980b9")',
                1,
            ),
            (
                '("Model F Pulsar $\\\\Delta_{\\\\mathrm{SEP}}$", 3.0e-8, "#2980b9")',
                '(r"IR $\\mathcal{Q}_D$ Pulsar $\\Delta_{\\mathrm{SEP}}$", 3.0e-8, "#2980b9")',
                1,
            ),
        ],
    ),

    # 2. Chapter 3: 4D SU(3) Yang-Mills on R^4
    (
        "fig_p02_yang_mills_r4.png",
        r"publication_slate_15\01_flagship_top15\05_p02_yang_mills_r4\zenodo_github_en\code\verify_p02_yang_mills_r4.py",
        [
            (
                'def _resolve_paths() -> tuple[Path, Path]:\n'
                '    """Return (data_dir, root_dir) supporting both code/+data/ and flat layouts."""\n'
                '    here = Path(__file__).resolve().parent\n'
                '    if here.name == "code":\n'
                '        root = here.parent\n'
                '        data_dir = root / "data"\n'
                '        data_dir.mkdir(parents=True, exist_ok=True)\n'
                '        return data_dir, root\n'
                '    return here, here',
                'def _resolve_paths() -> tuple[Path, Path]:\n'
                f'    tmp_dir = Path(r"{TMP_DIR}")\n'
                '    tmp_dir.mkdir(parents=True, exist_ok=True)\n'
                '    return tmp_dir, tmp_dir',
                1,
            ),
            (
                '    fig_path = root_dir / "fig_p02_yang_mills_r4.png"',
                f'    fig_path = Path(r"{FIGURES_DIR / "fig_p02_yang_mills_r4.png"}")',
                1,
            ),
            (
                'r"Paper P02 (v4.3.0-B4): 4D $SU(3)_c$ UV Regulator, Physical $r_0$ Floor, Balaban-Tomboulis Crossover & Glueball Spectrum"',
                'r"Chapter 3: 4D $SU(3)_c$ UV Regulator, Physical $r_0$ Floor, Balaban\u2013Tomboulis Crossover & Glueball Spectrum"',
                1,
            ),
            (
                'tag = f"{err_pct:+.1f}%" + ("\\n[OPEN]" if s == "0-+" else "")',
                'tag = f"{err_pct:+.1f}%" + ("\\n(open)" if s == "0-+" else "")',
                1,
            ),
        ],
    ),

    # 3. Chapter 3: 4D Foliated Voronoi-Delaunay SU(3) Gauge Dynamics
    (
        "fig_p20_voronoi_4d_gauge.png",
        r"publication_slate_15\01_flagship_top15\06_p20_voronoi_4d_gauge\zenodo_github_en\code\verify_p20_voronoi_4d_gauge.py",
        [
            (
                'def _resolve_paths() -> tuple[Path, Path]:\n'
                '    here = Path(__file__).resolve().parent\n'
                '    if here.name == "code":\n'
                '        root = here.parent\n'
                '        data_dir = root / "data"\n'
                '        data_dir.mkdir(parents=True, exist_ok=True)\n'
                '        return data_dir, root\n'
                '    return here, here',
                'def _resolve_paths() -> tuple[Path, Path]:\n'
                f'    tmp_dir = Path(r"{TMP_DIR}")\n'
                '    tmp_dir.mkdir(parents=True, exist_ok=True)\n'
                '    return tmp_dir, tmp_dir',
                1,
            ),
            (
                '    fig_path = root_dir / "fig_p20_voronoi_4d_gauge.png"',
                f'    fig_path = Path(r"{FIGURES_DIR / "fig_p20_voronoi_4d_gauge.png"}")',
                1,
            ),
            (
                'r"Paper P20 (v4.3.0-B4): 4D Foliated Voronoi-Delaunay $SU(3)_c$ Isotropy, OS2, Smooth Crossover & Necco-Sommer Scaling"',
                'r"Chapter 3: 4D Foliated Voronoi\u2013Delaunay $SU(3)_c$ Isotropy, OS2, Smooth Crossover & Necco\u2013Sommer Scaling"',
                1,
            ),
        ],
    ),

    # 4. Chapter 3: Hamiltonian 3D Voronoi-Delaunay SU(3) Gauge Theory
    (
        "fig_p21_voronoi_3d_mass_gap.png",
        r"papers_28\p21_voronoi_3d_mass_gap\zenodo_github_en\code\verify_p21_voronoi_3d_mass_gap.py",
        [
            (
                'def _resolve_paths() -> tuple[Path, Path]:\n'
                '    here = Path(__file__).resolve().parent\n'
                '    if here.name == "code":\n'
                '        root = here.parent\n'
                '        data_dir = root / "data"\n'
                '        data_dir.mkdir(parents=True, exist_ok=True)\n'
                '        return data_dir, root\n'
                '    return here, here',
                'def _resolve_paths() -> tuple[Path, Path]:\n'
                f'    tmp_dir = Path(r"{TMP_DIR}")\n'
                '    tmp_dir.mkdir(parents=True, exist_ok=True)\n'
                '    return tmp_dir, tmp_dir',
                1,
            ),
            (
                '    fig_path = root_dir / "fig_p21_voronoi_3d_mass_gap.png"',
                f'    fig_path = Path(r"{FIGURES_DIR / "fig_p21_voronoi_3d_mass_gap.png"}")',
                1,
            ),
            (
                'r"Paper P21: Hamiltonian 3D Voronoi-Delaunay $SU(3)$ Gauge Theory ($SO(3)$ Isotropy, Vortex Percolation, and Mass Gap)"',
                'r"Chapter 3: Hamiltonian 3D Voronoi\u2013Delaunay $SU(3)_c$ Gauge Theory ($SO(3)$ Isotropy, Vortex Percolation & Mass Gap)"',
                1,
            ),
            (
                'r"Scale-free $2\\sqrt{\\pi}$ (P02/P20)"',
                'r"Scale-free $2\\sqrt{\\pi}$ (4D continuum)"',
                1,
            ),
            (
                'rf"Consistency with P02/P20: $2\\sqrt{{\\pi}}\\sqrt{{\\sigma}} = {vp[\'Delta_sommer_GeV\']:.3f}\\,\\mathrm{{GeV}}$ (Sommer, ${vp[\'Chen2006_pull\']:+.2f}\\sigma$)"',
                'rf"Continuum consistency: $2\\sqrt{{\\pi}}\\sqrt{{\\sigma}} = {vp[\'Delta_sommer_GeV\']:.3f}\\,\\mathrm{{GeV}}$ (Sommer, ${vp[\'Chen2006_pull\']:+.2f}\\sigma$)"',
                1,
            ),
        ],
    ),

    # 5. Chapter 3: Live 156-Qubit IBM Quantum Hardware Verification
    (
        "fig_p29_ibm_quantum_hardware.png",
        r"publication_slate_15\01_flagship_top15\07_p29_ibm_quantum_hardware\zenodo_github_en\code\verify_p29_ibm_quantum_hardware.py",
        [
            (
                'def _resolve_paths() -> tuple[Path, Path]:\n'
                '    """Return (data_dir, root_dir) supporting both code/+data/ and flat layouts."""\n'
                '    here = Path(__file__).resolve().parent\n'
                '    if here.name == "code":\n'
                '        root = here.parent\n'
                '        data_dir = root / "data"\n'
                '        data_dir.mkdir(parents=True, exist_ok=True)\n'
                '        return data_dir, root\n'
                '    return here, here',
                'def _resolve_paths() -> tuple[Path, Path]:\n'
                f'    tmp_dir = Path(r"{TMP_DIR}")\n'
                '    tmp_dir.mkdir(parents=True, exist_ok=True)\n'
                '    return tmp_dir, tmp_dir',
                1,
            ),
            (
                '    raw_mar = _load_raw_json(data_dir, root_dir, "ibm_marrakesh_raw.json")\n'
                '    raw_fez = _load_raw_json(data_dir, root_dir, "ibm_fez_raw.json")',
                f'    src_data = Path(r"{BASE / r"publication_slate_15\01_flagship_top15\07_p29_ibm_quantum_hardware\zenodo_github_en\data"}")\n'
                '    raw_mar = _load_raw_json(src_data, src_data, "ibm_marrakesh_raw.json")\n'
                '    raw_fez = _load_raw_json(src_data, src_data, "ibm_fez_raw.json")',
                1,
            ),
            (
                '    fig_path = root_dir / "fig_p29_ibm_quantum_hardware.png"',
                f'    fig_path = Path(r"{FIGURES_DIR / "fig_p29_ibm_quantum_hardware.png"}")',
                1,
            ),
            (
                'r"Paper P29: Live 156-Qubit IBM Quantum Hardware Verification (ibm_marrakesh & ibm_fez, 286,720 Raw Shots)"',
                'r"Chapter 3: Live 156-Qubit IBM Quantum Hardware Verification (ibm_marrakesh & ibm_fez, 286,720 Raw Shots)"',
                1,
            ),
        ],
    ),

    # 6. Chapter 4: Hadronic Nucleon Mass & Three-Quark Y-Junction Structure
    (
        "fig_p22_hadronic_nucleon_mass.png",
        r"papers_28\p22_hadronic_nucleon_mass\zenodo_github_en\code\verify_p22_hadronic_nucleon_mass.py",
        [
            (
                'def _resolve_paths() -> tuple[Path, Path]:\n'
                '    here = Path(__file__).resolve().parent\n'
                '    if here.name == "code":\n'
                '        root = here.parent\n'
                '        data_dir = root / "data"\n'
                '        data_dir.mkdir(parents=True, exist_ok=True)\n'
                '        return data_dir, root\n'
                '    return here, here',
                'def _resolve_paths() -> tuple[Path, Path]:\n'
                f'    tmp_dir = Path(r"{TMP_DIR}")\n'
                '    tmp_dir.mkdir(parents=True, exist_ok=True)\n'
                '    return tmp_dir, tmp_dir',
                1,
            ),
            (
                '    fig_path = root_dir / "fig_p22_hadronic_nucleon_mass.png"',
                f'    fig_path = Path(r"{FIGURES_DIR / "fig_p22_hadronic_nucleon_mass.png"}")',
                1,
            ),
            (
                'r"Paper P22 (v4.3.0-B4): Three-Quark Y-Junction Mass Budget, Chiral Limit, 3-Loop RG $g_S^{u-d}$, Spin/EM & WEP"',
                'r"Chapter 4: Three-Quark Y-Junction Mass Budget, Chiral Limit, 3-Loop RG $g_S^{u-d}$, Spin/EM & WEP"',
                1,
            ),
            (
                'cats = ["Trace-Anomaly\\nGluon & Binding\\n([DERIVED]/[MODEL])", "Higgs Quark\\nSigma Terms\\n([INPUT])", "Bare Valence\\n$2m_u+m_d$\\n(subset)", "EM Self-\\nEnergy\\n(p vs n)"]',
                'cats = ["Trace-Anomaly\\nGluon & Binding\\n(effective)", "Higgs Quark\\nSigma Terms\\n(input)", "Bare Valence\\n$2m_u+m_d$\\n(subset)", "EM Self-\\nEnergy\\n(p vs n)"]',
                1,
            ),
            (
                '"Problem 5 Single-Frame Spin(3,1) WEP Soldering:\\n"',
                '"Single-Frame Spin(3,1) WEP Soldering:\\n"',
                1,
            ),
        ],
    ),

    # 7. Chapter 4: Nuclear EOS & Relativistic Neutron Stars
    (
        "fig_p19_nuclear_eos_ns.png",
        r"papers_28\p19_nuclear_eos_ns\zenodo_github_en\code\verify_p19_nuclear_eos_ns.py",
        [
            (
                'HERE = Path(__file__).resolve().parent\n'
                'if HERE.name == "code" and (HERE.parent / "data").is_dir():\n'
                '    ROOT_EN = HERE.parent\n'
                '    DATA_DIR = ROOT_EN / "data"\n'
                'else:\n'
                '    ROOT_EN = HERE\n'
                '    DATA_DIR = (HERE / "data") if (HERE / "data").is_dir() else HERE',
                f'ROOT_EN = Path(r"{TMP_DIR}")\n'
                f'DATA_DIR = Path(r"{TMP_DIR}")\n'
                'ROOT_EN.mkdir(parents=True, exist_ok=True)',
                1,
            ),
            (
                '    fig_path = ROOT_EN / "fig_p19_nuclear_eos_ns.png"',
                f'    fig_path = Path(r"{FIGURES_DIR / "fig_p19_nuclear_eos_ns.png"}")',
                1,
            ),
            (
                'label="UPD-Peak [MODEL] + SLy crust"',
                'label="UPD-Peak (effective) + SLy crust"',
                2,
            ),
        ],
    ),

    # 8. Chapter 5: SPARC 175-Galaxy RAR, BTFR & High-z Disks
    (
        "fig_p08_sparc_galaxies_rar.png",
        r"publication_slate_15\01_flagship_top15\09_p08_sparc_galaxies_rar\zenodo_github_en\code\verify_p08_sparc_galaxies_rar.py",
        [
            (
                'HERE = Path(__file__).resolve().parent\n'
                'if HERE.name == "code" and (HERE.parent / "data").is_dir():\n'
                '    ROOT_EN = HERE.parent\n'
                '    DATA_DIR = ROOT_EN / "data"\n'
                'else:\n'
                '    ROOT_EN = HERE\n'
                '    DATA_DIR = (HERE / "data") if (HERE / "data").is_dir() else HERE',
                f'HERE = Path(__file__).resolve().parent\n'
                f'ROOT_EN = Path(r"{TMP_DIR}")\n'
                f'DATA_DIR = Path(r"{TMP_DIR}")\n'
                'ROOT_EN.mkdir(parents=True, exist_ok=True)',
                1,
            ),
            (
                'def load_sparc_dataset() -> dict:\n'
                '    for cand in (DATA_DIR / "sparc_175_dataset.json", HERE / "sparc_175_dataset.json"):\n'
                '        if cand.is_file():\n'
                '            return json.loads(cand.read_text(encoding="utf-8"))\n'
                '    raise FileNotFoundError("sparc_175_dataset.json not found in data/ or script directory.")',
                'def load_sparc_dataset() -> dict:\n'
                f'    cand = Path(r"{BASE / r"publication_slate_15\01_flagship_top15\09_p08_sparc_galaxies_rar\zenodo_github_en\data\sparc_175_dataset.json"}")\n'
                '    return json.loads(cand.read_text(encoding="utf-8"))',
                1,
            ),
            (
                '    fig_path = ROOT_EN / "fig_p08_sparc_galaxies_rar.png"',
                f'    fig_path = Path(r"{FIGURES_DIR / "fig_p08_sparc_galaxies_rar.png"}")',
                1,
            ),
            (
                'label=r"Model F V3 ($\\tilde{\\nu}=[e^{\\sqrt{y}}-1]^{-1}$, $a_0=1.046\\times10^{-10}$)"',
                'label=r"UPD IR $\\mathcal{Q}_D$ V3 ($\\tilde{\\nu}=[e^{\\sqrt{y}}-1]^{-1}$, $a_0=1.046\\times10^{-10}$)"',
                1,
            ),
            (
                'label=r"Branch 4 $v_f^4 = G M_b a_0$ ($H_0=67.627$)"',
                'label=r"UPD $v_f^4 = G M_b a_0$ ($H_0=67.627$)"',
                1,
            ),
            (
                'f"[OPEN] NGC 2419: $R_{{\\\\mathrm{{scr}}}}={ngc[\'R_scr_pc\']:.2f}<r_h=21$ pc"',
                'f"NGC 2419 (open): $R_{{\\\\mathrm{{scr}}}}={ngc[\'R_scr_pc\']:.2f}<r_h=21$ pc"',
                1,
            ),
        ],
    ),

    # 9. Chapter 5: Gaia DR3 Wide Binaries & Local Tidal Screening
    (
        "fig_p09_gaia_wide_binaries.png",
        r"publication_slate_15\01_flagship_top15\10_p09_gaia_wide_binaries\zenodo_github_en\code\verify_p09_gaia_wide_binaries.py",
        [
            (
                'HERE = Path(__file__).resolve().parent\n'
                'if HERE.name == "code" and (HERE.parent / "data").is_dir():\n'
                '    ROOT_EN = HERE.parent\n'
                '    DATA_DIR = ROOT_EN / "data"\n'
                'else:\n'
                '    ROOT_EN = HERE\n'
                '    DATA_DIR = (HERE / "data") if (HERE / "data").is_dir() else HERE',
                f'ROOT_EN = Path(r"{TMP_DIR}")\n'
                f'DATA_DIR = Path(r"{TMP_DIR}")\n'
                'ROOT_EN.mkdir(parents=True, exist_ok=True)',
                1,
            ),
            (
                '    fig_path = ROOT_EN / "fig_p09_gaia_wide_binaries.png"',
                f'    fig_path = Path(r"{FIGURES_DIR / "fig_p09_gaia_wide_binaries.png"}")',
                1,
            ),
            (
                'label=r"Tidal-screened Model F ($\\omega_*=1.5\\times10^{-13}\\,\\mathrm{s}^{-1}$)"',
                'label=r"Tidal-screened IR $\\mathcal{Q}_D$ ($\\omega_*=1.5\\times10^{-13}\\,\\mathrm{s}^{-1}$)"',
                1,
            ),
        ],
    ),

    # 10. Chapter 5: Relativistic Gravitational Lensing & Merging Clusters
    (
        "fig_p10_relativistic_lensing.png",
        r"publication_slate_15\01_flagship_top15\11_p10_relativistic_lensing\zenodo_github_en\code\verify_p10_relativistic_lensing.py",
        [
            (
                'HERE = Path(__file__).resolve().parent\n'
                'if HERE.name == "code" and (HERE.parent / "data").is_dir():\n'
                '    ROOT_EN = HERE.parent\n'
                '    DATA_DIR = ROOT_EN / "data"\n'
                'else:\n'
                '    ROOT_EN = HERE\n'
                '    DATA_DIR = (HERE / "data") if (HERE / "data").is_dir() else HERE',
                f'ROOT_EN = Path(r"{TMP_DIR}")\n'
                f'DATA_DIR = Path(r"{TMP_DIR}")\n'
                'ROOT_EN.mkdir(parents=True, exist_ok=True)',
                1,
            ),
            (
                '    fig_path = ROOT_EN / "fig_p10_relativistic_lensing.png"',
                f'    fig_path = Path(r"{FIGURES_DIR / "fig_p10_relativistic_lensing.png"}")',
                1,
            ),
            (
                'label=r"Single-metric Model F ($\\gamma\\equiv 1$, unscreened RAR)"',
                'label=r"Single-metric IR $\\mathcal{Q}_D$ ($\\gamma\\equiv 1$, unscreened RAR)"',
                1,
            ),
            (
                'label=r"Model F + IGM Yukawa turnover ($R_{\\mathrm{out}}=1.5\\,\\mathrm{Mpc}$)"',
                'label=r"IR $\\mathcal{Q}_D$ + IGM Yukawa turnover ($R_{\\mathrm{out}}=1.5\\,\\mathrm{Mpc}$)"',
                1,
            ),
            (
                'label=r"Model F + collisionless Mode 1 ($\\sigma/m\\equiv 0$)"',
                'label=r"IR $\\mathcal{Q}_D$ + collisionless Mode 1 ($\\sigma/m\\equiv 0$)"',
                1,
            ),
            (
                'label="Pure galactic RAR (NO-GO: peaks on gas)"',
                'label="Pure galactic RAR (excluded: peaks on gas)"',
                1,
            ),
            (
                'labels = ["Newton\\nbaryons\\n(NO-GO)", "Pure galactic\\nRAR\\n(NO-GO)", "Mode-1 NFW\\n($c=2.0$, $\\\\sigma/m=0$)", "Mode-1 NFW\\n($c=2.5$, $\\\\sigma/m=0$)"]',
                'labels = ["Newton\\nbaryons\\n(excluded)", "Pure galactic\\nRAR\\n(excluded)", "Mode-1 NFW\\n($c=2.0$, $\\\\sigma/m=0$)", "Mode-1 NFW\\n($c=2.5$, $\\\\sigma/m=0$)"]',
                1,
            ),
            (
                'ax.set_title(r"(c) Bullet Core: Pure RAR [NO-GO] vs Collisionless Mode-1 Halo")',
                'ax.set_title(r"(c) Bullet Core: Pure RAR (Excluded) vs Collisionless Mode-1 Halo")',
                1,
            ),
            (
                'f"Jeans-cored Model F ($r_c={m1[\'c_2p5\'][\'Jeans_core_r_c_kpc\']:.1f}$ kpc):\\n"',
                'f"Jeans-cored IR $\\\\mathcal{{Q}}_D$ ($r_c={m1[\'c_2p5\'][\'Jeans_core_r_c_kpc\']:.1f}$ kpc):\\n"',
                1,
            ),
        ],
    ),

    # 11. Chapter 6: CMB Perturbations & Cold cosh-Dust Limit
    (
        "fig_p11_cmb_perturbations.png",
        r"publication_slate_15\01_flagship_top15\12_p11_cmb_perturbations\zenodo_github_en\code\verify_p11_cmb_perturbations.py",
        [
            (
                'def resolve_paths() -> Tuple[Path, Path, Path]:\n'
                '    here = Path(__file__).resolve().parent\n'
                '    if here.name == "code":\n'
                '        root = here.parent\n'
                '        data_dir = root / "data"\n'
                '        data_dir.mkdir(parents=True, exist_ok=True)\n'
                '        return (\n'
                '            data_dir / "results_p11_cmb_perturbations.json",\n'
                '            root / "numbers_p11_cmb_perturbations.tex",\n'
                '            root / "fig_p11_cmb_perturbations.png",\n'
                '        )\n'
                '    return (\n'
                '        here / "results_p11_cmb_perturbations.json",\n'
                '        here / "numbers_p11_cmb_perturbations.tex",\n'
                '        here / "fig_p11_cmb_perturbations.png",\n'
                '    )',
                'def resolve_paths() -> Tuple[Path, Path, Path]:\n'
                f'    tmp_dir = Path(r"{TMP_DIR}")\n'
                '    tmp_dir.mkdir(parents=True, exist_ok=True)\n'
                '    return (\n'
                '        tmp_dir / "results_p11_cmb_perturbations.json",\n'
                '        tmp_dir / "numbers_p11_cmb_perturbations.tex",\n'
                f'        Path(r"{FIGURES_DIR / "fig_p11_cmb_perturbations.png"}"),\n'
                '    )',
                1,
            ),
            (
                'label=f"5-ODE Mode-1 cold VFP ($H_3/H_2={w5[\'H3_over_H2\']:.3f}$)"',
                'label=f"5-ODE Mode-1 cold $\\\\cosh$-dust ($H_3/H_2={w5[\'H3_over_H2\']:.3f}$)"',
                1,
            ),
            (
                'label=f"Pure baryons NO-GO ($H_3/H_2={b5[\'H3_over_H2\']:.3f}$)"',
                'label=f"Pure baryons (excluded, $H_3/H_2={b5[\'H3_over_H2\']:.3f}$)"',
                1,
            ),
            (
                'ax1.set_title(r"(a) 5-ODE 6-Peak Boltzmann Spectrum ($z_*=1090$) & Pure-Baryon NO-GO")',
                'ax1.set_title(r"(a) 5-ODE 6-Peak Boltzmann Spectrum ($z_*=1090$) & Pure-Baryon Control")',
                1,
            ),
            (
                'f"$\\\\Omega_1/\\\\Omega_b = {vfp[\'Omega1_over_Omegab_input\']:.3f}$ [INPUT]\\n"',
                'f"$\\\\Omega_1/\\\\Omega_b = {vfp[\'Omega1_over_Omegab_input\']:.3f}$ (input)\\n"',
                1,
            ),
            (
                'label=r"Causal VFP ODE $c_{s,\\mathrm{bg}}^2(z)/c^2$ (DOP853)"',
                'label=r"Causal $\\cosh$-dust ODE $c_{s,\\mathrm{bg}}^2(z)/c^2$ (DOP853)"',
                1,
            ),
            (
                'label=r"Unrelaxed $c_{s0}=500\\,\\mathrm{km/s}$ NO-GO ($2.78\\times 10^{-6}$)"',
                'label=r"Unrelaxed $c_{s0}=500\\,\\mathrm{km/s}$ (excluded, $2.78\\times 10^{-6}$)"',
                1,
            ),
            (
                'ax2.set_title(r"(b) Causal Two-Mode VFP Cold Limit vs Planck GDM Bound")',
                'ax2.set_title(r"(b) Causal IR Phase Medium Cold Limit vs Planck GDM Bound")',
                1,
            ),
            (
                'label=r"$\\Phi_\\chi/\\Phi_N$ (Model F coupling)"',
                'label=r"$\\Phi_\\chi/\\Phi_N$ (IR $\\mathcal{Q}_D$ coupling)"',
                1,
            ),
            (
                'label="Model F + Mode-1 cold VFP (CAMB lensed)"',
                'label=r"IR $\\mathcal{Q}_D$ + Mode-1 cold $\\cosh$-dust (CAMB lensed)"',
                1,
            ),
            (
                'label=f"Pure baryons ($\\\\Omega_1=0$, $A_1/A_3={bm[\'PureBaryon_Control\'][\'A1_over_A3\']:.2f}$ NO-GO)"',
                'label=f"Pure baryons ($\\\\Omega_1=0$, $A_1/A_3={bm[\'PureBaryon_Control\'][\'A1_over_A3\']:.2f}$, excluded)"',
                1,
            ),
        ],
    ),

    # 12. Chapter 6: S8 Tension & Nonlinear Cosmic Shear
    (
        "fig_p14_s8_cosmic_shear.png",
        r"papers_28\p14_s8_cosmic_shear\zenodo_github_en\code\verify_p14_s8_cosmic_shear.py",
        [
            (
                'def resolve_paths() -> Tuple[Path, Path, Path]:\n'
                '    here = Path(__file__).resolve().parent\n'
                '    if here.name == "code":\n'
                '        root = here.parent\n'
                '        data_dir = root / "data"\n'
                '        data_dir.mkdir(parents=True, exist_ok=True)\n'
                '        return (\n'
                '            data_dir / "results_p14_s8_cosmic_shear.json",\n'
                '            root / "numbers_p14_s8_cosmic_shear.tex",\n'
                '            root / "fig_p14_s8_cosmic_shear.png",\n'
                '        )\n'
                '    return (\n'
                '        here / "results_p14_s8_cosmic_shear.json",\n'
                '        here / "numbers_p14_s8_cosmic_shear.tex",\n'
                '        here / "fig_p14_s8_cosmic_shear.png",\n'
                '    )',
                'def resolve_paths() -> Tuple[Path, Path, Path]:\n'
                f'    tmp_dir = Path(r"{TMP_DIR}")\n'
                '    tmp_dir.mkdir(parents=True, exist_ok=True)\n'
                '    return (\n'
                '        tmp_dir / "results_p14_s8_cosmic_shear.json",\n'
                '        tmp_dir / "numbers_p14_s8_cosmic_shear.tex",\n'
                f'        Path(r"{FIGURES_DIR / "fig_p14_s8_cosmic_shear.png"}"),\n'
                '    )',
                1,
            ),
            (
                'label=r"Model F $f(z)$ ($f_0=0.52237$)"',
                'label=r"IR $\\mathcal{Q}_D$ $f(z)$ ($f_0=0.52237$)"',
                1,
            ),
            (
                'label=r"Model F $f\\sigma_8(z)$"',
                'label=r"IR $\\mathcal{Q}_D$ $f\\sigma_8(z)$"',
                1,
            ),
            (
                'label=r"Model F 1-Halo Jeans Suppression [MODEL]"',
                'label=r"IR $\\mathcal{Q}_D$ 1-Halo Jeans Suppression (effective)"',
                1,
            ),
            (
                '"Branch 4 Linear ($k=0.1$)"',
                '"UPD Linear ($k=0.1$)"',
                1,
            ),
            (
                '"Branch 4 1-Halo WL"',
                '"UPD 1-Halo WL"',
                1,
            ),
            (
                'mk = "D" if "Branch 4" in lb else "o"',
                'mk = "D" if "UPD" in lb else "o"',
                1,
            ),
        ],
    ),

    # 13. Chapter 6: JWST High-Redshift Massive Galaxies
    (
        "fig_p12_jwst_highz_galaxies.png",
        r"papers_28\p12_jwst_highz_galaxies\zenodo_github_en\code\verify_p12_jwst_highz_galaxies.py",
        [
            (
                'def resolve_paths() -> Tuple[Path, Path, Path]:\n'
                '    here = Path(__file__).resolve().parent\n'
                '    if here.name == "code":\n'
                '        root = here.parent\n'
                '        data_dir = root / "data"\n'
                '        data_dir.mkdir(parents=True, exist_ok=True)\n'
                '        return (\n'
                '            data_dir / "results_p12_jwst_highz_galaxies.json",\n'
                '            root / "numbers_p12_jwst_highz_galaxies.tex",\n'
                '            root / "fig_p12_jwst_highz_galaxies.png",\n'
                '        )\n'
                '    return (\n'
                '        here / "results_p12_jwst_highz_galaxies.json",\n'
                '        here / "numbers_p12_jwst_highz_galaxies.tex",\n'
                '        here / "fig_p12_jwst_highz_galaxies.png",\n'
                '    )',
                'def resolve_paths() -> Tuple[Path, Path, Path]:\n'
                f'    tmp_dir = Path(r"{TMP_DIR}")\n'
                '    tmp_dir.mkdir(parents=True, exist_ok=True)\n'
                '    return (\n'
                '        tmp_dir / "results_p12_jwst_highz_galaxies.json",\n'
                '        tmp_dir / "numbers_p12_jwst_highz_galaxies.tex",\n'
                f'        Path(r"{FIGURES_DIR / "fig_p12_jwst_highz_galaxies.png"}"),\n'
                '    )',
                1,
            ),
            (
                'label=r"Branch 4 Causal Lag ($c_{s,\\mathrm{bg}}=0.172\\,\\mathrm{km\\,s}^{-1}$)"',
                'label=r"UPD Causal Lag ($c_{s,\\mathrm{bg}}=0.172\\,\\mathrm{km\\,s}^{-1}$)"',
                1,
            ),
            (
                'label=rf"$\\varepsilon_* = {eps_k}$ (Model F + Lag)"',
                'label=rf"$\\varepsilon_* = {eps_k}$ (IR $\\mathcal{{Q}}_D$ + Lag)"',
                1,
            ),
            (
                'ax4.set_xlabel(r"Star-Formation Efficiency $\\varepsilon_*$ [MODEL]")',
                'ax4.set_xlabel(r"Star-Formation Efficiency $\\varepsilon_*$ (effective)")',
                1,
            ),
        ],
    ),
]


def extract_make_figure_body(src: str) -> str:
    m = re.search(r"^def make_figure\b.*?(?=^def |\Z)", src, flags=re.M | re.S)
    if not m:
        raise ValueError("make_figure() not found!")
    return m.group(0)


def strip_python_comments(code: str) -> str:
    """Strip full-line comments and trailing comments outside strings (simple line-level audit)."""
    lines = []
    for ln in code.splitlines():
        s = ln.lstrip()
        if s.startswith("#"):
            continue
        lines.append(ln)
    return "\n".join(lines)


def build_scripts() -> list[tuple[str, Path]]:
    built: list[tuple[str, Path]] = []
    for png_name, rel_src, replacements in SPECS:
        src_path = BASE / rel_src
        if not src_path.is_file():
            raise FileNotFoundError(f"Missing source script: {src_path}")
        # Normalize CRLF -> LF for consistent exact matching
        text = src_path.read_text(encoding="utf-8").replace("\r\n", "\n")

        for old, new, expected_count in replacements:
            cnt = text.count(old)
            if cnt != expected_count:
                raise AssertionError(
                    f"[{png_name}] Replacement mismatch (expected {expected_count}, got {cnt}):\n  OLD: {old!r}"
                )
            text = text.replace(old, new)

        # Static audit of make_figure() string literals (excluding code comments & dict keys)
        mf_body = strip_python_comments(extract_make_figure_body(text))
        # Audit only actual plotted string arguments / literals inside make_figure,
        # ignoring dict lookup keys like ["ModelF_Branch4"] or ["pure_baryon_flat_NO_GO"]
        # by removing bracketed dict subscript lookups ['...'] or ["..."]
        mf_no_keys = re.sub(r"\[\s*['\"][^'\"]+['\"]\s*\]", "[_KEY_]", mf_body)
        # Also remove variable names / identifiers before checking? Better: extract all string literals!
        str_literals = re.findall(r"(?:[rRfFbBuU]{0,2})(?:\"(?:\\.|[^\"\\])*\"|'(?:\\.|[^'\\])*')", mf_no_keys)
        all_plot_text = "\n".join(str_literals)

        violations = []
        for pat, desc in FORBIDDEN_PATTERNS:
            hits = re.findall(pat, all_plot_text)
            if hits:
                violations.append((desc, hits))
        if violations:
            raise AssertionError(
                f"[{png_name}] FORBIDDEN TOKEN(S) STILL IN make_figure() STRINGS:\n"
                + "\n".join(f"  - {d}: {h}" for d, h in violations)
            )

        out_py = CODE_DIR / f"gen_{Path(png_name).stem}.py"
        out_py.write_text(text, encoding="utf-8")
        built.append((png_name, out_py))
        print(f"[BUILT & AUDITED] {out_py.name} -> {png_name} (0 forbidden plot strings)")
    return built


def run_scripts(built: list[tuple[str, Path]]) -> None:
    t0 = time.time()
    for idx, (png_name, py_path) in enumerate(built, 1):
        ts = time.time()
        print(f"\n[{idx:02d}/{len(built)}] Running {py_path.name} ...", flush=True)
        proc = subprocess.run(
            [sys.executable, str(py_path)],
            cwd=str(CODE_DIR),
            capture_output=True,
            text=True,
            encoding="utf-8",
            errors="replace",
        )
        elapsed = time.time() - ts
        if proc.returncode != 0:
            print("STDOUT:\n", proc.stdout)
            print("STDERR:\n", proc.stderr)
            raise RuntimeError(f"Script {py_path.name} failed with exit code {proc.returncode}")
        out_png = FIGURES_DIR / png_name
        if not out_png.is_file() or out_png.stat().st_size < 10_000:
            raise RuntimeError(f"Missing or tiny PNG output: {out_png}")
        print(f"  [OK] {png_name} ({out_png.stat().st_size:,} bytes, {elapsed:.1f}s)")
    print(f"\nAll {len(built)} figures generated in {time.time() - t0:.1f}s!")


def build_contact_sheets(png_names: list[str]) -> None:
    def make_sheet(names: list[str], cols: int, tile_w: int, out_path: Path) -> None:
        imgs = []
        for nm in names:
            im = Image.open(FIGURES_DIR / nm).convert("RGB")
            w, h = im.size
            new_h = int(round(tile_w * h / w))
            im_r = im.resize((tile_w, new_h), Image.Resampling.LANCZOS)
            imgs.append((nm, im_r))

        rows = (len(imgs) + cols - 1) // cols
        header_h = 34
        pad = 16
        max_h = max(im.size[1] for _, im in imgs)
        sheet_w = cols * tile_w + (cols + 1) * pad
        sheet_h = rows * (max_h + header_h) + (rows + 1) * pad
        canvas = Image.new("RGB", (sheet_w, sheet_h), (245, 247, 250))
        draw = ImageDraw.Draw(canvas)
        for i, (nm, im) in enumerate(imgs):
            r, c = divmod(i, cols)
            x = pad + c * (tile_w + pad)
            y = pad + r * (max_h + header_h + pad)
            draw.rectangle([x, y, x + tile_w, y + header_h], fill=(25, 45, 75))
            draw.text((x + 10, y + 9), f"{i + 1}. {nm}", fill=(255, 255, 255))
            canvas.paste(im, (x, y + header_h))
        canvas.save(out_path)
        print(f"[SHEET] Wrote {out_path} ({canvas.size[0]}x{canvas.size[1]})")

    # 2 high-res sheets (2 columns, crisp readable text) + 1 all-13 sheet
    make_sheet(png_names[:7], cols=2, tile_w=1200, out_path=TMP_DIR / "contact_sheet_f1_part1.png")
    make_sheet(png_names[7:], cols=2, tile_w=1200, out_path=TMP_DIR / "contact_sheet_f1_part2.png")
    make_sheet(png_names, cols=3, tile_w=900, out_path=TMP_DIR / "contact_sheet_f1_all13.png")


if __name__ == "__main__":
    built = build_scripts()
    run_scripts(built)
    build_contact_sheets([nm for nm, _ in built])
