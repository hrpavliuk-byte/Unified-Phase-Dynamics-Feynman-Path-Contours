#!/usr/bin/env python3
"""
Branch 4 Complete Unified Programme -- Core Monograph P00 (v5.4.0-B4, Raw-Data Audit & Grand Synthesis Edition)
Permanent Concept DOI: 10.5281/zenodo.24226129

Author: H. Pavliuk (Hryhorii Pavliuk, ORCID: 0009-0000-0899-3463)

100% Portable Verification, Cross-Consistency Aggregation, and Synthesis Engine:
  - Live structured mode (papers_28/p00_core_monograph/zenodo_github_en/code/):
      Reads live from all 29 sibling companion paper JSONs (p01..p29, including
      the 16 upgraded v4.2-v4.4-B4 Grand Synthesis & Raw-Data Audit volumes
      P01, P02, P03, P04, P05, P06, P07, P08, P10, P11, P15, P20, P22, P23,
      P26, P28 and the 6 v4.1.0-B4 boundary-state & raw-data volumes P14, P16,
      P17, P18, P24, P25) and the 5 Branch 4 foundation JSONs (release_v2_0_0),
      enforces 27 strict zero-drift, boundary-state, raw-data, and Grand
      Synthesis cross-paper assertions, writes a compact portable snapshot
      data/branch4_29paper_snapshot.json, and generates all outputs from that
      exact verified snapshot.
  - Standalone flat mode (without sibling p01..p29 directories):
      Automatically falls back to branch4_29paper_snapshot.json, executes the
      exact same 27 consistency assertions, and produces byte-identical
      results_p00_core_monograph.json, numbers_p00_core_monograph.tex, and
      fig_p00_core_monograph.png.

Outputs:
  - data/branch4_29paper_snapshot.json (portable snapshot of all 29 papers + 5 v2 foundations)
  - data/results_p00_core_monograph.json
  - numbers_p00_core_monograph.tex (purely alphabetical LaTeX macros covering Chapters 1-7)
  - fig_p00_core_monograph.png (300 dpi 4-panel executive synthesis figure)
"""

from __future__ import annotations

import json
import math
import re
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker
import numpy as np


# --- Exact CODATA 2018 / SI fundamental constants ---
C = 2.99792458e8
HBAR = 1.054571817e-34
G_N = 6.67430e-11
GEV_J = 1.602176634e-10
MPC_M = 3.0856775814913673e22
L_P = math.sqrt(HBAR * G_N / (C ** 3))
M_P_KG = math.sqrt(HBAR * C / G_N)
M_P_GEV = (M_P_KG * C * C) / GEV_J

# --- Canonical Branch 4 Targets (zero-drift reference values) ---
N_G_CANON = 48.0
S_MIN_CANON = (L_P ** 2) / N_G_CANON
M_UV_CANON_GEV = (HBAR * C / math.sqrt(S_MIN_CANON)) / GEV_J
MU_FLOOR_CANON_GEV = 0.5 * M_P_GEV
SHIELDING_MARGIN_CANON = 8.0 * math.sqrt(3.0)  # M_UV / mu_floor = r_0 / sqrt(s_min)
H0_CANON = 67.627
A0_CANON = C * (H0_CANON * 1000.0 / MPC_M) / (2.0 * math.pi)
OMEGA_LAMBDA_BARE_CANON = 0.0
C14_CANON = 1.0e-7
ETA_WEP_CANON = 0.0
R_LOC_CANON_M = 2.05e-13
TWO_SQRT_PI_CANON = 2.0 * math.sqrt(math.pi)
SQRT_SIGMA_SOMMER_GEV = 1.160 * 0.410  # 0.4756 GeV
DELTA_0PP_SOMMER_CANON_GEV = TWO_SQRT_PI_CANON * SQRT_SIGMA_SOMMER_GEV

CONSOLIDATED_DOI = "Consolidated in P00 (10.5281/zenodo.24226129)"

# Complete 29-module companion registry (P01-P29):
#   - 14 active flagship Concept DOIs + 1 Erratum companion (P06) = 15 active published companion records
#   - 14 early standalone technical modules consolidated directly into Core Monograph P00
COMPANION_REGISTRY = [
    (1,  "p01_master_functional",      CONSOLIDATED_DOI,         "Ch. 1", "Master-Functional Psi[Sigma], Vacuum Floor r0=2lP & Fakeon G_LW^(2) [v4.2]"),
    (2,  "p02_yang_mills_r4",          "10.5281/zenodo.24315867", "Ch. 2", "4D SU(3) Loop Measure, Nambu-Goto Ring & Balaban-Tomboulis [v4.3]"),
    (3,  "p03_emergent_gravitation",   "10.5281/zenodo.24348874", "Ch. 1", "Emergent Gravitation, 2->2 Scattering, TEGR & UV Shielding 8sqrt(3) [v4.2]"),
    (4,  "p04_regular_black_holes",    "10.5281/zenodo.24312841", "Ch. 4", "Regular Black Holes, Closure III-SE (kappa-=0) & Unitary Page Curve [v4.2]"),
    (5,  "p05_qnm_gw_echoes",          CONSOLIDATED_DOI,         "Ch. 4", "QNM, GW Echoes, Closure III-SE Cavity & Exp-Throat NEC No-Go [v4.2]"),
    (6,  "p06_experimentum_crucis_1",  "10.5281/zenodo.24339964", "Ch. 6", "EC1: 7-Bound XENONnT, Unitary Baseline, Legacy Erratum & Tier-1/2 [v4.3, Erratum]"),
    (7,  "p07_quantum_galileo_wep",    "10.5281/zenodo.24408030", "Ch. 6", "Quantum Galileo, 1-Loop Quantum WEP (<1e-16) & 5-Test WEP/SEP [v4.2]"),
    (8,  "p08_sparc_galaxies_rar",     "10.5281/zenodo.24293023", "Ch. 3", "SPARC 175 Galaxies, Two-Mode VFP, Noether Recoil & Planck Control [v4.4]"),
    (9,  "p09_gaia_wide_binaries",     "10.5281/zenodo.24496118", "Ch. 3", "Gaia DR3 Wide Binaries, EFE & Local Tidal Screening"),
    (10, "p10_relativistic_lensing",   "10.5281/zenodo.24293793", "Ch. 3", "Bullet/El Gordo, Mistele+24 1 Mpc Lensing & Coma/Fornax 2D Audit [v4.3]"),
    (11, "p11_cmb_perturbations",      "10.5281/zenodo.24301701", "Ch. 3", "CMB CAMB TT/EE, Causal VFP Cold Limit, 5-ODE 6-Peak & FIRAS 43ch [v4.4]"),
    (12, "p12_jwst_highz_galaxies",    CONSOLIDATED_DOI,         "Ch. 3", "JWST High-z Galaxies (z=14.2) via Causal Relaxation Lag"),
    (13, "p13_hubble_tension_kbc",     CONSOLIDATED_DOI,         "Ch. 3", "Hubble Tension Audit: Mode-2 & Local KBC Supervoid"),
    (14, "p14_s8_cosmic_shear",        CONSOLIDATED_DOI,         "Ch. 3", "S_8 Tension, Nonlinear Cosmic Shear & Planck-Locked SDSS DR16 [v4.1]"),
    (15, "p15_cosmological_constant",  "10.5281/zenodo.24338193", "Ch. 3", "Unimodular SDiff(M), Mode-2 & Ext. 1-Param Buchert-Wiltshire DESI [v4.3]"),
    (16, "p16_primordial_inflation",   "10.5281/zenodo.24338709", "Ch. 3", "Primordial Inflation: Critical-Boundary xi R chi^2 [v4.1]"),
    (17, "p17_pbh_nanograv_sgwb",      CONSOLIDATED_DOI,         "Ch. 3", "PBH & NANOGrav SGWB: Phase-Boundary Walls vs 120 MeV PT [v4.1]"),
    (18, "p18_bbn_lithium",            CONSOLIDATED_DOI,         "Ch. 3", "BBN & Lithium Boundary Audit: NGC 6397 Closure [v4.1]"),
    (19, "p19_nuclear_eos_ns",         CONSOLIDATED_DOI,         "Ch. 2", "Phase Nuclear EOS with SLy Crust, NICER & GW170817"),
    (20, "p20_voronoi_4d_gauge",       "10.5281/zenodo.24500936", "Ch. 2", "4D Foliated Voronoi SU(3), SO(4) Isotropy & Balaban-Tomboulis [v4.3]"),
    (21, "p21_voronoi_3d_mass_gap",    CONSOLIDATED_DOI,         "Ch. 2", "Hamiltonian 3D Voronoi SU(3), Percolation & Mass Gap"),
    (22, "p22_hadronic_nucleon_mass",  CONSOLIDATED_DOI,         "Ch. 2", "Hadronic Nucleon Mass, Chiral Model, 3-Loop RG & Spin/EM [v4.3]"),
    (23, "p23_electroweak_higgs",      CONSOLIDATED_DOI,         "Ch. 5", "Higgs Veltman/MPP, 3D Vortex/Hopfion Flavor & 3-Way Convergence [v4.3]"),
    (24, "p24_strong_cp_problem",      CONSOLIDATED_DOI,         "Ch. 5", "Strong CP: 4x4 Boundary Nelson-Barr Closure [v4.1]"),
    (25, "p25_primordial_baryogenesis",CONSOLIDATED_DOI,         "Ch. 5", "Baryogenesis: Moving EW Wall & Dim-5 Leptogenesis [v4.1]"),
    (26, "p26_neutrino_mass_spectrum", "10.5281/zenodo.24445777", "Ch. 5", "Neutrino Seesaw/IR Anchor & Exact A4-Vortex PMNS Closure [v4.2]"),
    (27, "p27_muon_g2_leptons",        CONSOLIDATED_DOI,         "Ch. 5", "Muon g-2 under G_LW^(2) & Fermilab 2025 / WP25"),
    (28, "p28_bell_entanglement",      "10.5281/zenodo.24553270", "Ch. 6", "Bell CHSH, Two-Boundary Local Bell (v<=c0) & BMV Fork [v4.2]"),
    (29, "p29_ibm_quantum_hardware",   "10.5281/zenodo.24561412", "Ch. 2", "156-Qubit IBM Heron r2 Hardware (ibm_marrakesh & ibm_fez)"),
]

ACTIVE_PUBLISHED_IDS = {2, 3, 4, 6, 7, 8, 9, 10, 11, 15, 16, 20, 26, 28, 29}
CONSOLIDATED_IN_P00_IDS = {1, 5, 12, 13, 14, 17, 18, 19, 21, 22, 23, 24, 25, 27}
GRAND_SYNTHESIS_V42_IDS = {1, 2, 3, 4, 5, 6, 7, 8, 10, 11, 15, 20, 22, 23, 26, 28}
BOUNDARY_UPGRADED_IDS = {16, 17, 18, 23, 24, 25, 26}


def _resolve_paths() -> tuple[Path, Path]:
    """Return (data_dir, root_dir) supporting both code/+data/ and flat layouts."""
    here = Path(__file__).resolve().parent
    if here.name == "code":
        root = here.parent
        data_dir = root / "data"
        data_dir.mkdir(parents=True, exist_ok=True)
        return data_dir, root
    return here, here


def _detect_live_corpus(root_dir: Path) -> tuple[Path | None, Path | None]:
    """Detect sibling papers_28/ and release_v2_0_0/ directories if present."""
    papers_root = root_dir.parent.parent
    if (papers_root / "p01_master_functional").is_dir() and (
        papers_root / "p29_ibm_quantum_hardware"
    ).is_dir():
        v2_data = papers_root.parent / "release_v2_0_0" / "zenodo_github_en" / "data"
        if v2_data.is_dir():
            return papers_root, v2_data
    return None, None


def _count_pdf_pages(pdf_path: Path) -> int:
    """Count PDF pages using PyMuPDF if available, else parse PDF /Count fallback."""
    try:
        import pymupdf
        doc = pymupdf.open(str(pdf_path))
        n = len(doc)
        doc.close()
        return n
    except Exception:
        try:
            import fitz
            doc = fitz.open(str(pdf_path))
            n = len(doc)
            doc.close()
            return n
        except Exception:
            raw = pdf_path.read_bytes()
            counts = [int(m) for m in re.findall(rb"/Count\s+(\d+)", raw)]
            return max(counts) if counts else 0


def _read_json(path: Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8"))


def _norm_ver(obj: dict) -> str:
    raw = obj.get("version") or obj.get("meta", {}).get("version", "4.0.0-B4")
    return str(raw).lstrip("v")


def _build_live_snapshot(papers_root: Path, v2_data: Path) -> dict:
    """Read live JSONs from all 29 sibling papers + 5 v2 foundations and build compact snapshot."""
    raw_p: dict[int, dict] = {}
    portfolio_rows: list[dict] = []

    for pid, slug, expected_doi, ch_tag, short_title in COMPANION_REGISTRY:
        pdir = papers_root / slug
        en_dir = pdir / "zenodo_github_en"
        ru_dir = pdir / "local_ru_review"
        jfiles = sorted((en_dir / "data").glob("results_*.json"))
        if not jfiles:
            raise FileNotFoundError(f"Missing results JSON for {slug}")
        obj = _read_json(jfiles[0])
        raw_p[pid] = obj

        j_doi = obj.get("concept_doi") or obj.get("meta", {}).get("concept_doi", "")
        if pid in ACTIVE_PUBLISHED_IDS:
            if j_doi != expected_doi:
                raise AssertionError(f"DOI drift in active companion {slug}: {j_doi} != {expected_doi}")
            pub_status = "active_erratum" if pid == 6 else "active_flagship"
            record_doi = expected_doi
        else:
            pub_status = "consolidated_in_P00"
            record_doi = CONSOLIDATED_DOI

        j_ver = _norm_ver(obj)
        if pid in GRAND_SYNTHESIS_V42_IDS and j_ver not in {"4.2.0-B4", "4.3.0-B4", "4.4.0-B4"}:
            raise AssertionError(f"Expected 4.2.0-B4..4.4.0-B4 in {slug}, got {j_ver}")
        if pid in BOUNDARY_UPGRADED_IDS and j_ver not in {"4.1.0-B4", "4.2.0-B4", "4.3.0-B4", "4.4.0-B4"}:
            raise AssertionError(f"Expected 4.1.0-B4..4.4.0-B4 in {slug}, got {j_ver}")

        num_files = sorted(en_dir.glob("numbers_*.tex"))
        macros_n = 0
        if num_files:
            macros_n = len(re.findall(r"\\newcommand\{\\([A-Za-z]+)\}", num_files[0].read_text(encoding="utf-8")))
        en_pdfs = sorted(en_dir.glob("*.pdf"))
        ru_pdfs = sorted(ru_dir.glob("*_LOCAL_RU.pdf")) if ru_dir.is_dir() else []
        en_pages = _count_pdf_pages(en_pdfs[0]) if en_pdfs else 0
        ru_pages = _count_pdf_pages(ru_pdfs[0]) if ru_pdfs else 0

        portfolio_rows.append({
            "id": pid,
            "slug": slug,
            "version": j_ver,
            "publication_status": pub_status,
            "concept_doi": record_doi,
            "chapter": ch_tag,
            "short_title": short_title,
            "macros": macros_n,
            "en_pages": en_pages,
            "ru_pages": ru_pages,
        })

    # Read 5 foundational v2.0.0 JSONs
    v2 = {f"p{k}": _read_json(v2_data / f"results_p{k}_v2.json") for k in range(1, 6)}

    p01, p02, p03, p04, p05 = raw_p[1], raw_p[2], raw_p[3], raw_p[4], raw_p[5]
    p06, p07, p08, p09, p10 = raw_p[6], raw_p[7], raw_p[8], raw_p[9], raw_p[10]
    p11, p12, p13, p14, p15 = raw_p[11], raw_p[12], raw_p[13], raw_p[14], raw_p[15]
    p16, p17, p18, p19, p20 = raw_p[16], raw_p[17], raw_p[18], raw_p[19], raw_p[20]
    p21, p22, p23, p24, p25 = raw_p[21], raw_p[22], raw_p[23], raw_p[24], raw_p[25]
    p26, p27, p28, p29 = raw_p[26], raw_p[27], raw_p[28], raw_p[29]

    cross_checks = {
        "N_G": {
            "v2_p1": v2["p1"]["regulator_comparison"]["LW_quartic_sq"]["N_G"],
            "p01": p01["regulator_comparison"]["LW_quartic_sq"]["N_G"],
            "p03": p03["induced_gravity_and_gs"]["N_G_LW2"],
            "p04": p04["branch4_uv_scale"]["N_G"],
            "p05": p05["branch4_uv_scale"]["N_G"],
            "p23": p23["induced_gravity_A1"]["N_G_B4"],
        },
        "s_min_m2": {
            "v2_p1": v2["p1"]["regulator_comparison"]["LW_quartic_sq"]["s_min_m2"],
            "p01": p01["regulator_comparison"]["LW_quartic_sq"]["s_min_m2"],
            "p02": p02["uv_os2_audit"]["s_min_B4_m2"],
            "p03": p03["induced_gravity_and_gs"]["s_min_m2"],
            "p04": p04["branch4_uv_scale"]["s_min_m2"],
            "p23": p23["induced_gravity_A1"]["s_min_m2"],
            "p29": p29["branch4_bridge"]["s_min_B4_m2"],
        },
        "M_UV_GeV": {
            "v2_p1": v2["p1"]["regulator_comparison"]["LW_quartic_sq"]["M_UV_GeV"],
            "p01": p01["regulator_comparison"]["LW_quartic_sq"]["M_UV_GeV"],
            "p02": p02["uv_os2_audit"]["M_UV_B4_GeV"],
            "p03": p03["induced_gravity_and_gs"]["M_UV_GeV"],
            "p04": p04["branch4_uv_scale"]["M_UV_GeV"],
            "p05": p05["branch4_uv_scale"]["M_UV_GeV"],
            "p07": p07["one_loop_quantum_wep"]["M_UV_GeV"],
            "p16": p16["scale_and_obs_audit"]["M_UV_B4_GeV"],
            "p23": p23["induced_gravity_A1"]["M_UV_GeV"],
            "p27": p27["lepton_shifts_and_alignment"]["M_UV_GeV"],
            "p29": p29["branch4_bridge"]["M_UV_B4_GeV"],
        },
        "H0_km_s_Mpc": {
            "p08": p08["meta"]["H0_canon_kms_Mpc"],
            "p10": p10["meta"]["H0_canon_kms_Mpc"],
            "p11": p11["boltzmann_spectra"]["ModelF_Branch4"]["H0"],
            "p13": p13["mode2_global_background"]["H0_global_kms_Mpc"],
            "p15": p15["mode2_cosmology"]["H0_km_s_Mpc"],
        },
        "a0_m_s2": {
            "p08": p08["meta"]["a0_canon_m_s2"],
            "p10": p10["meta"]["a0_canon_m_s2"],
        },
        "Omega_Lambda_bare": {
            "v2_p1": v2["p1"]["unimodular_mode2_cosmology"]["bare_Omega_Lambda"],
            "p03": p03["unimodular_and_wep_sep"]["unimodular_bare_Omega_Lambda"],
            "p13": p13["mode2_global_background"]["Omega_Lambda_bare"],
            "p15": p15["unimodular_decoupling"]["bare_Omega_Lambda"],
            "p15_bw": p15["buchert_wiltshire_void_wall"]["Omega_Lambda_bare"],
        },
        "c14_bench": {
            "v2_p2": v2["p2"]["ppn_stability"]["benchmarks_on_exact_curve"][1]["c14"],
            "p11": p11["model_f_and_flrw_4x4"]["c14"],
            "p18": p18["model_f_bbn_background"]["c14_bench"],
        },
        "cT_sq": {
            "v2_p2": v2["p2"]["ppn_stability"]["benchmarks_on_exact_curve"][1]["cT2"],
            "p10": p10["solar_lensing"]["cT_over_c"] ** 2,
            "p11": p11["model_f_and_flrw_4x4"]["cT2"],
        },
        "eta_WEP": {
            "v2_p5": v2["p5"]["five_experiment_synthesis"][0]["UPD_ModelF_pred"],
            "p03": p03["unimodular_and_wep_sep"]["experiments"][0]["pred"],
            "p07": p07["five_experiment_synthesis"][0]["UPD_ModelF_pred"],
            "p07_1L": p07["one_loop_quantum_wep"]["max_delta_eta_WEP_1L_all_species"],
            "p22": p22["damour_donoghue_wep"]["eta_WEP_UPD_exact"],
        },
        "r_loc_m": {
            "v2_p4": v2["p4"]["six_empirical_bounds"]["parameters"]["r_loc_m"],
            "p06": p06["seven_empirical_bounds"]["parameters"]["r_loc_m"],
        },
        "Delta_0pp_sommer_GeV": {
            "v2_p3": v2["p3"]["scale_free_2sqrtpi"]["Sommer_476MeV_GeV"],
            "p02": p02["vortex_and_flux_tube"]["Delta_0pp_sommer_GeV"],
            "p20": p20["continuum_and_spectrum"]["Delta_sommer_GeV"],
            "p21": p21["vortex_and_continuum"]["Delta_sommer_GeV"],
            "p29": p29["branch4_bridge"]["Delta_0pp_sommer_GeV"],
        },
        "w2_z0": {
            "v2_p1": v2["p1"]["unimodular_mode2_cosmology"]["w2_at_z0"],
            "p03": p03["unimodular_and_wep_sep"]["mode2_w2_z0"],
            "p11": p11["debye_jeans_and_acoustic"]["acoustic_benchmark"]["w2_z0"],
            "p13": p13["mode2_global_background"]["w2_z0"],
            "p15": p15["mode2_cosmology"]["w2_z0"],
            "p26": p26["mode2_desi_relaxation"]["w2_z0"],
        },
    }

    # --- Extract 7 boundary-state closures (P16/P17/P18/P23/P24/P25/P26) ---
    p16b = p16["boundary_state_audit"]
    p17b = p17["phase_boundary_sgwb_audit"]
    p18b = p18["lithium_boundary_audit"]
    p23b = p23["uv_veltman_mpp_boundary_audit"]
    p24b = p24["boundary_nelson_barr_4x4_closure"]
    p25a = p25["mechanism_25A_moving_ew_wall"]
    p25b = p25["mechanism_25B_seesaw_leptogenesis"]
    p26b = p26["boundary_scale_proofs"]

    boundary_states_7 = {
        "p16_inflation": {
            "version": _norm_ver(p16),
            "M_sr_N55_GeV": p16b["starobinsky_sr_N55"]["M_req_GeV"],
            "H_inf_sr_GeV": p16b["starobinsky_sr_N55"]["H_inf_GeV"],
            "mech16A_Dvali_Lambda_sp_GeV": p16b["mechanism_16A_horizon_species"]["Dvali_species_scale_GeV"],
            "mech16A_N_species_req": p16b["mechanism_16A_horizon_species"]["N_species_needed_for_alpha_req"],
            "mech16B_xi_over_sqrt_lam": p16b["mechanism_16B_critical_boundary_xi"]["required_xi_over_sqrt_lambda"],
            "mech16B_xi_at_1e6": p16b["mechanism_16B_critical_boundary_xi"]["by_lambda"]["1e-06"]["xi_required"],
            "mech16B_xi_at_1e4": p16b["mechanism_16B_critical_boundary_xi"]["by_lambda"]["1e-04"]["xi_required"],
            "mech16B_LamU_over_H_at_1e4": p16b["mechanism_16B_critical_boundary_xi"]["by_lambda"]["1e-04"]["Lambda_U_vac_over_H_inf"],
            "mech16B_LamU_over_H_at_1e6": p16b["mechanism_16B_critical_boundary_xi"]["by_lambda"]["1e-06"]["Lambda_U_vac_over_H_inf"],
            "mech16B_unitary_1e4": p16b["mechanism_16B_critical_boundary_xi"]["by_lambda"]["1e-04"]["strictly_unitary_in_vacuum"],
            "mech16B_unitary_1e6": p16b["mechanism_16B_critical_boundary_xi"]["by_lambda"]["1e-06"]["strictly_unitary_in_vacuum"],
            "mech16C_quartic_corr": p16b["mechanism_16C_fakeon_UV_pole"]["quartic_fakeon_correction_at_H_inf"],
        },
        "p17_pbh_sgwb": {
            "version": _norm_ver(p17),
            "mech17A_T155_fpeak_nHz": p17b["mechanism_17A_domain_walls"]["by_case"]["QCD_crossover_155MeV"]["f_peak_nHz"],
            "mech17A_T155_sigma_cbrt_GeV": p17b["mechanism_17A_domain_walls"]["by_case"]["QCD_crossover_155MeV"]["sigma_DW_cbrt_GeV"],
            "mech17A_T155_shortfall_vs_QCD": p17b["mechanism_17A_domain_walls"]["by_case"]["QCD_crossover_155MeV"]["ratio_sigma_req_to_QCD_wall"],
            "mech17A_BBN_margin": p17b["BBN_margin_vs_NG15"],
            "mech17B_T_star_MeV": p17b["mechanism_17B_1st_order_bubbles"]["T_star_MeV"],
            "mech17B_a0p5_Omega_sw_h2": p17b["mechanism_17B_1st_order_bubbles"]["by_alpha"]["a0p5"]["Omega_sw_h2"],
            "mech17B_a1p0_Omega_sw_h2": p17b["mechanism_17B_1st_order_bubbles"]["by_alpha"]["a1p0"]["Omega_sw_h2"],
            "mech17B_a0p5_f_sw_nHz": p17b["mechanism_17B_1st_order_bubbles"]["by_alpha"]["a0p5"]["f_sw_nHz"],
            "mech17B_a1p0_f_sw_nHz": p17b["mechanism_17B_1st_order_bubbles"]["by_alpha"]["a1p0"]["f_sw_nHz"],
        },
        "p18_bbn_lithium": {
            "version": _norm_ver(p18),
            "mech18A_req_boost": p18b["mechanism_18A_nuclear_threshold"]["required_boost_7Be_dp_for_Spite"],
            "mech18A_shortfall": p18b["mechanism_18A_nuclear_threshold"]["experimental_shortfall_factor"],
            "mech18B_q97_pull_sigma": p18b["mechanism_18B_tsallis_gamow_boundary"]["by_q"]["q97"]["Li7_pull_sigma"],
            "mech18B_q107_pull_sigma": p18b["mechanism_18B_tsallis_gamow_boundary"]["by_q"]["q107"]["Li7_pull_sigma"],
            "mech18C_Korn2006_dex": p18b["mechanism_18C_stellar_convective_boundary"]["Korn2006_measured_depletion_dex"],
            "mech18C_pull_sigma": p18b["mechanism_18C_stellar_convective_boundary"]["pull_PRIMAT_vs_Korn2006_sigma"],
        },
        "p23_higgs_hierarchy": {
            "version": _norm_ver(p23),
            "C_Velt_at_mt": p23b["central_mt_172p57"]["C_Velt_at_mt"],
            "C_Velt_at_MUV": p23b["central_mt_172p57"]["C_Velt_at_MUV"],
            "C_Velt_suppression": p23b["central_mt_172p57"]["C_Velt_suppression_factor"],
            "log10_mu_Veltman_GeV": p23b["central_mt_172p57"]["log10_mu_Veltman_GeV"],
            "mech23A_mt_Velt_GeV": p23b["mechanism_23A_exact_Veltman_at_MUV"]["mt_required_GeV"],
            "mech23A_pull_sigma": p23b["mechanism_23A_exact_Veltman_at_MUV"]["pull_vs_PDG2024_sigma"],
            "mech23B_mt_MPP_GeV": p23b["mechanism_23B_exact_MPP_criticality"]["mt_critical_GeV"],
            "mech23B_pull_sigma": p23b["mechanism_23B_exact_MPP_criticality"]["pull_vs_PDG2024_sigma"],
            "mech23B_log10_mu_MPP_GeV": p23b["mechanism_23B_exact_MPP_criticality"]["log10_mu_MPP_GeV"],
            "honest_2loop_residual_GeV": p23b["honest_2loop_finite_residual_GeV"],
        },
        "p24_strong_cp": {
            "version": _norm_ver(p24),
            "arg_det_M4": p24b["tree_level_arg_det_M4"],
            "exact_zero_tree": p24b["exact_machine_zero_tree_theta"],
            "J_CP": p24b["reproduced_CKM"]["J_CP"],
            "J_CP_rel_err_pct": p24b["reproduced_CKM"]["J_CP_rel_err_pct"],
            "Delta_theta_1L_y1e2": p24b["radiative_loop_scan"][2]["Delta_theta_1L_portal"],
            "Delta_theta_2L_y1e2": p24b["radiative_loop_scan"][2]["Delta_theta_2L_irred"],
            "PASS_nEDM_y1e2": p24b["radiative_loop_scan"][2]["PASS_nEDM_1e10"],
            "quality_eta_max_GeV": p24b["quality_bound_eta_max_GeV"],
        },
        "p25_baryogenesis": {
            "version": _norm_ver(p25),
            "mech25A_grad_lo": p25a["scan"][0]["wall_gradient_over_Hubble"],
            "mech25A_grad_hi": p25a["scan"][2]["wall_gradient_over_Hubble"],
            "mech25B_K": p25b["washout_parameter_K"],
            "mech25B_kappa_f": p25b["exact_Boltzmann_efficiency_kappa_f"],
            "mech25B_M1_DI_min_GeV": p25b["Davidson_Ibarra_M1_min_GeV"],
            "mech25B_M1_bench_GeV": p25b["benchmark_M1_GeV"],
            "mech25B_sin_phi_CP": p25b["sin_CP_phase_required_at_benchmark"],
            "mech25B_eta_B": p25b["eta_B_reproduced"],
            "mech25B_H_inf_P16_GeV": p25b["H_inf_P16_GeV"],
            "mech25B_compat_P16": p25b["reheat_compat_M1_lt_Hinf"],
            "mech25B_preserves_A1_Neff": p25b["preserves_A1_eq_1_and_Neff_3p044"],
        },
        "p26_neutrino_scales": {
            "version": _norm_ver(p26),
            "mech26A_rho2_meV": p26b["mechanism_26A_IR_Mode2_anchor"]["rho2_qtrt_meV"],
            "mech26A_Sum_meV": p26b["mechanism_26A_IR_Mode2_anchor"]["Sum_m_nu_meV"],
            "mech26A_m_beta_meV": p26b["mechanism_26A_IR_Mode2_anchor"]["m_beta_meV"],
            "mech26A_Euclid_sigma": p26b["mechanism_26A_IR_Mode2_anchor"]["Euclid_CMBS4_detection_sigma"],
            "mech26A_passes_DESI_LCDM": p26b["mechanism_26A_IR_Mode2_anchor"]["passes_DESI_LCDM_72meV"],
            "mech26A_passes_DESI_Mode2": p26b["mechanism_26A_IR_Mode2_anchor"]["passes_DESI_Mode2_114meV"],
            "mech26B_M3_P16_GeV": p26b["mechanism_26B_unified_P16_P25_seesaw"]["M_3_P16_Minf_GeV"],
            "mech26B_y_nu3": p26b["mechanism_26B_unified_P16_P25_seesaw"]["y_nu3_at_Minf"],
            "mech26B_M1_P25_GeV": p26b["mechanism_26B_unified_P16_P25_seesaw"]["M_1_P25_lepto_GeV"],
            "mech26B_y_nu1": p26b["mechanism_26B_unified_P16_P25_seesaw"]["y_nu1_at_Mlepto"],
            "mech26C_UV_no_go_ueV": p26b["mechanism_26C_bare_UV_no_go"]["m_nu_vh2_over_MUV_ueV"],
            "mech26C_shortfall": p26b["mechanism_26C_bare_UV_no_go"]["shortfall_vs_m3"],
        },
    }

    # --- Extract 8 Grand Synthesis v4.2.0-B4 Pillars across all 15 upgraded papers ---
    p01_vf = p01["lehmann_os2_and_vacuum_floor"]["vacuum_depletion_floor"]
    p01_os2 = p01["lehmann_os2_and_vacuum_floor"]["lehmann_os2_24x24_audit"]
    p01_bsw = p01["lehmann_os2_and_vacuum_floor"]["timeless_bsw_sympy_proofs"]
    p03_ig = p03["induced_gravity_and_gs"]
    p03_sc = p03["scattering_2to2_and_unitarity"]
    p04_iiise = p04["closure_IIISE_family"][-1]
    p04_mi = p04["dynamical_mass_inflation_resolution"]
    p04_vf = p04["vacuum_floor_boundary_scaling"]
    p05_iiise = p05["closure_IIISE_cavity_stability"]
    p05_exp = p05["exponential_throat_nogo"]
    p06_7b = p06["seven_empirical_bounds"]
    p06_err = p06["legacy_erratum_audit"]
    p06_trl = p06["trl_hierarchy"]
    p07_1l = p07["one_loop_quantum_wep"]
    p08_deb = p08["debye_recoil_highz_and_ngc2419"]
    p10_cl = p10["cluster_wave_and_member_galaxies"]
    p10_ggl = p10["galaxy_galaxy_lensing"]["mistele2024_1Mpc_audit"]
    p11_vfp = p11["causal_vfp_cold_limit"]
    p11_6pk = p11["boltzmann_5ode_6peak"]
    p15_bw = p15["buchert_wiltshire_void_wall"]
    p02_vf = p02["physical_uv_floor_r0"]
    p02_bt = p02["balaban_tomboulis_bridge"]
    p02_ng = p02["nambu_goto_wave_ring"]
    p20_bt = p20["balaban_tomboulis_bridge"]
    p22_v42 = p22["v42_zero_param_extensions"]
    p23_fl = p23["vortex_hopfion_flavor_micro_topology"]
    p23_3w = p23["three_way_intermediate_convergence"]
    p26_a4 = p26["a4_vortex_pmns_closure"]
    p28_tb = p28["two_boundary_timeless_bell"]

    grand_synthesis_v42 = {
        "p1_uv_regulator_hierarchy": {
            "r0_over_lP_exact": p01_vf["sympy_r0_over_lP_exact"],
            "r0_m": p01_vf["r0_m"],
            "mu_floor_p01_GeV": p01_vf["mu_r0_GeV"],
            "mu_floor_p03_GeV": p03_ig["mu_floor_GeV"],
            "mu_floor_p02_GeV": p02_vf["mu_UV_r0_GeV"],
            "shielding_margin_p01": p01_vf["r0_over_sqrt_smin"],
            "shielding_margin_p03": p03_ig["shielding_margin_Muv_over_mufloor"],
            "G_rel_closure_err_p01": p01_vf["G_rel_closure_err"],
            "hbar_rel_closure_err_p01": p01_vf["hbar_rel_closure_err"],
            "G_rel_closure_err_p04": p04_vf["G_rel_closure_err"],
            "hbar_rel_closure_err_p04": p04_vf["hbar_rel_closure_err"],
            "os2_standard_2deriv_pass": p01_os2["standard_2deriv"]["OS2_exact_pass"],
            "os2_discrete_transfer_pass": p01_os2["discrete_transfer"]["OS2_exact_pass"],
            "os2_lw2_unproj_pass": p01_os2["lw2_euclidean_unprojected"]["OS2_exact_pass"],
            "os2_p02_floor_pass": p02_vf["OS2_positive_at_physical_floor_r0"],
            "bsw_all_6_sectors_exact": p01_bsw["all_6_sectors_exact_action_dim"],
        },
        "p2_qft_scattering_optical_1l_wep": {
            "moller_LHC_14TeV_rel_dev": p03_sc["moller_LHC_14TeV_rel_dev"],
            "optical_max_fakeon_heavy_residual": p03_sc["optical_theorem_max_fakeon_heavy_residual"],
            "tegr_symbolic_residual": p03_ig["tegr_symbolic_residual"],
            "wep_1L_species_count": len(p07_1l["species"]),
            "wep_1L_max_delta_eta": p07_1l["max_delta_eta_WEP_1L_all_species"],
            "wep_1L_ward_rel_diff": p07_1l["ward_4D_richardson_rel_diff"],
        },
        "p3_closure_IIISE_echo_cavity": {
            "p04_M_over_r0": p04_iiise["M_over_r0"],
            "p05_M_over_r0": p05_iiise["M_over_r0"],
            "p04_kappa_minus": p04_iiise["kappa_minus_exact"],
            "p05_kappa_minus": p05_iiise["kappa_minus_exact"],
            "p04_s_min": p04_iiise["s_min"],
            "p04_s_max": p04_iiise["s_max"],
            "p05_s_min": p05_iiise["s_min"],
            "p05_s_max": p05_iiise["s_max"],
            "p04_WEC_NEC_DEC": p04_iiise["WEC_NEC_DEC_everywhere"],
            "p05_WEC_NEC_DEC": p05_iiise["WEC_NEC_DEC_everywhere"],
            "cauchy_growth_IIISE": p04_mi["exp_growth_factor_Closure_IIISE"],
            "cauchy_rho_unbounded_v25": p04_mi["rho_unbounded_at_v25"],
            "cavity_amp_100_cycles": p05_iiise["cavity_amp_factor_100_cycles"],
            "exp_throat_nec": p05_exp["nec_G00_plus_G11_at_throat"],
            "exp_throat_violates_NEC": p05_exp["violates_NEC"],
            "EHT_SgrA_delta_b_over_b": p05_iiise["EHT_SgrA_delta_b_over_b_r0_2lP"],
            "Closure_IIIS_kB_Tmax_GeV": p04_vf["Closure_IIIS_kB_Tmax_GeV"],
        },
        "p4_ec1_7bounds_xenonnt_trl": {
            "n_bounds": len(p06_7b["bounds"]),
            "ALL_7_BOUNDS_PASSED": p06_7b["ALL_7_BOUNDS_PASSED"],
            "r0_xenonnt_m": p06_7b["markovian_diagnostics"]["r0_xenonnt_m"],
            "xenonnt_markov_excess": p06_7b["markovian_diagnostics"]["xenonnt_markov_excess"],
            "xenonnt_lorentzian_margin": p06_7b["bounds"]["XENONnT_keV_Lorentzian_margin"],
            "legacy_R_nm": p06_err["legacy_R_nm"],
            "legacy_tau_uniform_sphere_s": p06_err["legacy_tau_uniform_sphere_s"],
            "unitary_core_DeltaC_81nm": p06_err["unitary_core_DeltaC_81nm"],
            "arndt_record_amu": p06_trl["arndt_interferometry_record_amu"],
            "mass_gap_decades_Os_vs_Arndt": p06_trl["mass_gap_decades_Os192_vs_Arndt"],
        },
        "p5_buchert_wiltshire_desi": {
            "Omega_Lambda_bare": p15_bw["Omega_Lambda_bare"],
            "free_DE_shape_parameters": p15_bw["free_DE_shape_parameters"],
            "LCDM_chi2_DESI_13": p15_bw["LCDM_ref"]["chi2_DESI_13bins_fullcov"],
            "LCDM_chi2_DESI_13_diag": p15_bw["LCDM_ref"]["chi2_DESI_13bins_diag"],
            "LCDM_chi2_SDSS_12": p15_bw["LCDM_ref"]["chi2_SDSS_DR16_12pts_fullcov"],
            "Mode2_fix_pull_100theta_sigma": p15_bw["Mode2_fixed_PlanckH0"]["pull_100theta_sigma"],
            "Mode2_fix_chi2_DESI_13": p15_bw["Mode2_fixed_PlanckH0"]["chi2_DESI_13bins_fullcov"],
            "Mode2_lock_H0": p15_bw["Mode2_PlanckTheta_locked"]["H0_km_s_Mpc"],
            "Mode2_lock_chi2_DESI_13": p15_bw["Mode2_PlanckTheta_locked"]["chi2_DESI_13bins_fullcov"],
            "Mode2_lock_chi2_SDSS_12": p15_bw["Mode2_PlanckTheta_locked"]["chi2_SDSS_DR16_12pts_fullcov"],
            "Pan12_fv0": p15_bw["Pan2012_SDSS_DR7_fv0_0p620"]["f_v0"],
            "Pan12_chi2_DESI_13": p15_bw["Pan2012_SDSS_DR7_fv0_0p620"]["chi2_DESI_13bins_fullcov"],
            "Pan12_chi2_SDSS_12": p15_bw["Pan2012_SDSS_DR7_fv0_0p620"]["chi2_SDSS_DR16_12pts_fullcov"],
            "Seifert_fv0": p15_bw["Seifert25_SN_only_fv0_0p737"]["f_v0"],
            "Seifert_chi2_DESI_13": p15_bw["Seifert25_SN_only_fv0_0p737"]["chi2_DESI_13bins_fullcov"],
            "Seifert_Delta_chi2_vs_LCDM": p15_bw["Seifert25_SN_only_fv0_0p737"]["Delta_chi2_vs_LCDM"],
            "Seifert_chi2_SDSS_12": p15_bw["Seifert25_SN_only_fv0_0p737"]["chi2_SDSS_DR16_12pts_fullcov"],
            "Wiltshire_fv0": p15_bw["Wiltshire_tracker_fv0_0p762"]["f_v0"],
            "Wiltshire_chi2_DESI_13": p15_bw["Wiltshire_tracker_fv0_0p762"]["chi2_DESI_13bins_fullcov"],
            "Wiltshire_Delta_chi2_vs_LCDM": p15_bw["Wiltshire_tracker_fv0_0p762"]["Delta_chi2_vs_LCDM"],
            "Wiltshire_chi2_SDSS_12": p15_bw["Wiltshire_tracker_fv0_0p762"]["chi2_SDSS_DR16_12pts_fullcov"],
            "Wiltshire_w0": p15_bw["Wiltshire_tracker_fv0_0p762"]["w0_analytic"],
            "Wiltshire_z_pk": p15_bw["Wiltshire_tracker_fv0_0p762"]["z_pk_analytic"],
            "Opt_fv0": p15_bw["BAO_1param_opt_fv0_0p785"]["f_v0"],
            "Opt_chi2_DESI_13": p15_bw["BAO_1param_opt_fv0_0p785"]["chi2_DESI_13bins_fullcov"],
            "Opt_Delta_chi2_vs_LCDM": p15_bw["BAO_1param_opt_fv0_0p785"]["Delta_chi2_vs_LCDM"],
            "Opt_chi2_SDSS_12": p15_bw["BAO_1param_opt_fv0_0p785"]["chi2_SDSS_DR16_12pts_fullcov"],
            "Opt_w0": p15_bw["BAO_1param_opt_fv0_0p785"]["w0_analytic"],
            "Opt_z_pk": p15_bw["BAO_1param_opt_fv0_0p785"]["z_pk_analytic"],
            "Opt_pull_100theta_sigma": p15_bw["BAO_1param_opt_fv0_0p785"]["pull_100theta_sigma"],
        },
        "p6_two_mode_vfp_6peak_cmb": {
            "cs0_p08_kms": p08_deb["cs0_postulate_kms"],
            "cs0_p10_kms": p10_cl["cs0_postulate_kms"],
            "cs0_p11_kms": p11_vfp["cs0_postulate_kms"],
            "noether_rel_err": p08_deb["noether_momentum_recoil"]["exact_recoil_residual_rel"],
            "mw_R_half_Mpc": p08_deb["noether_momentum_recoil"]["mw_60shell_R_half_Mpc"],
            "R_scr_kAU": p08_deb["solar_tidal_screening_P09_link"]["R_scr_kAU"],
            "highz_delta_chi2": p08_deb["high_z_rc100_a0_audit"]["delta_chi2_run_minus_const"],
            "ngc2419_R_scr_pc": p08_deb["ngc2419_open_globular_audit"]["R_scr_pc"],
            "sparc_planck18_rms_dex": p08["sparc_benchmark"]["planck_cmb_out_of_sample_control"]["rms_Planck18_dex"],
            "bullet_cs1_kms": p10["cluster_core_and_mode1"]["mode1_cluster_collapse"]["cs1_kms"],
            "sigma_over_m_p10": p10_cl["sigma_over_m"],
            "mistele_chi2_1h2h": p10_ggl["chi2_ModelF_1h2h_R1000"],
            "coma_fornax_2d_chi2": p10_cl["cluster_member_galaxies_22"]["chi2_2D_PDE_total_sys15"],
            "coma_fornax_2d_dchi2": p10_cl["cluster_member_galaxies_22"]["delta_chi2_2D_PDE_vs_null"],
            "cs2_over_c2_CMB": p11_vfp["cs2_over_c2_CMB"],
            "GDM_safety_margin": p11_vfp["GDM_safety_margin"],
            "Omega1_over_Omegab_input": p11_vfp["Omega1_over_Omegab_input"],
            "cmb_5ode_n_peaks": len(p11_6pk["wave_inertia_3D"]["peaks"]),
            "cmb_5ode_H3_over_H2": p11_6pk["wave_inertia_3D"]["H3_over_H2"],
            "firas_n_channels": p11["cobe_firas_43ch_vfp_audit"]["n_channels"],
            "firas_mu_VFP_max": p11["cobe_firas_43ch_vfp_audit"]["mu_VFP_max_eps1"],
            "firas_y_VFP_max": p11["cobe_firas_43ch_vfp_audit"]["y_VFP_max_eps1"],
            "firas_chi2_raw43": p11["cobe_firas_43ch_vfp_audit"]["chi2_raw43_ModelF_fixed2p725K"],
            "s8_WL_PlanckLocked": p14["out_of_sample_planck_locked_and_sdss_dr16"]["S8_WL_ModelF_PlanckLocked"],
            "sdss16_chi2_PlanckLocked": p14["out_of_sample_planck_locked_and_sdss_dr16"]["SDSS_DR16_fullcov_12pts_PlanckLocked"]["chi2_total_12"],
        },
        "p7_balaban_tomboulis_and_timeless_bell": {
            "N_MK_decimations": p02_vf["N_MK_decimations_r0_to_conf"],
            "F_vortex_at_1p5fm": p02_vf["F_vortex_at_1p5fm"],
            "n_lattice_plaq_p02": p02_bt["n_lattice_plaq_benchmarks"],
            "n_lattice_plaq_p20": p20_bt["n_lattice_plaq_benchmarks"],
            "plaq_RMS_p02": p02_bt["plaquette_bridge_RMS_vs_lattice"],
            "plaq_RMS_p20": p20_bt["plaquette_bridge_RMS_vs_lattice"],
            "CV_beta_p02": p02_bt["specific_heat_peak_beta"],
            "CV_beta_p20": p20_bt["specific_heat_peak_beta"],
            "CV_peak_p02": p02_bt["specific_heat_finite_peak_CV"],
            "CV_peak_p20": p20_bt["specific_heat_finite_peak_CV"],
            "first_order_absent_p02": p02_bt["first_order_discontinuity_absent"],
            "first_order_absent_p20": p20_bt["first_order_discontinuity_absent"],
            "NeccoSommer_RMS_pct_p02": p02_bt["string_tension_NeccoSommer_rel_RMS_pct"],
            "NeccoSommer_RMS_pct_p20": p20_bt["string_tension_NeccoSommer_rel_RMS_pct"],
            "OS2_bridge_p02": p02_bt["OS2_positive_across_entire_bridge"],
            "OS2_bridge_p20": p20_bt["OS2_positive_across_entire_bridge"],
            "ng_planar_GeV": p02_ng["planar_2sigma_regime"]["Delta_0pp_GeV"],
            "ng_casimir_GeV": p02_ng["casimir_9_4_sigma_regime"]["Delta_0pp_GeV"],
            "ng_R_rms_fm": p02_ng["casimir_9_4_sigma_regime"]["R_rms_fm"],
            "ng_spectral_err": p02_ng["casimir_9_4_sigma_regime"]["spectral_solver_rel_err"],
            "p22_M_N_chiral_MeV": p22_v42["chiral_bagfree_y_junction"]["M_N_chiral_MeV"],
            "p22_g_S_RG_2GeV": p22_v42["qcd_rg_isovector_bridge"]["g_S_RG_2GeV"],
            "p22_g_S_pull_sigma": p22_v42["qcd_rg_isovector_bridge"]["pull_vs_FLAG_sigma"],
            "p22_Delta_Mq_RG_MeV": p22_v42["qcd_rg_isovector_bridge"]["Delta_M_q_RG_MeV"],
            "p22_g_A_Melosh": p22_v42["electroweak_spin_observables"]["g_A_Melosh"],
            "p22_mu_p_mid_muN": p22_v42["electroweak_spin_observables"]["mu_p_bracket_mid_muN"],
            "p22_mu_p_lo_muN": p22_v42["electroweak_spin_observables"]["cloudy_core_chiral"]["mu_p_muN"],
            "p22_mu_p_hi_muN": p22_v42["electroweak_spin_observables"]["cloudy_vmd_mp3"]["mu_p_muN"],
            "p22_g_A_band": p22_v42["electroweak_spin_observables"]["g_A_band_bN_pm10pct"],
            "p22_rn_sq_pull_sigma": p22_v42["electroweak_spin_observables"]["rn_sq_Foldy_pull_sigma"],
            "p22_chiral_excess_pct": [p22_v42["chiral_bagfree_y_junction"]["chiral_excess_vs_lattice_pct"], p22_v42["chiral_bagfree_y_junction"]["chiral_excess_vs_RoySteiner_pct"]],
            "ng_adj_ratio": p02_ng["adjoint_ratio_over_sqrt_sigma"],
            "ng_adj_diff_pct": p02_ng["adjoint_rel_diff_AT2020_pct"],
            "ng_lat_at_res_GeV": p02_ng["AT2020_0pp_at_sqrt_sigma_res_GeV"],
            "p22_rn_sq_Foldy_fm2": p22_v42["electroweak_spin_observables"]["rn_sq_Foldy_pred_fm2"],
            "bell_2b_CHSH_S": p28_tb["CHSH_S_two_boundary"],
            "bell_2b_no_sig_Alice": p28_tb["no_signaling_max_err_Alice"],
            "bell_2b_quasar_DPI_loss": p28_tb["quasar_DPI_scattering_loss"],
            "bell_2b_Beltrami_dH_zero": p28_tb["SymPy_ABC_Beltrami_helicity_dH_dlambda_exact_zero"],
            "bell_2b_v_le_c0": p28_tb["propagation_speed_strictly_le_c0"],
        },
        "p8_vortex_hopfion_a4_3way": {
            "Delta_r_over_xi": p23_fl["slater_3d_vortex_overlap"]["vortex_shell_spacing_Delta_r_over_xi"],
            "lambda_C_p23": p23_fl["slater_3d_vortex_overlap"]["lambda_C_target"],
            "lambda_C_p26": p26_a4["lambda_C_input"],
            "Q_leptons_pole": p23_fl["koide_s3_audit"]["Q_leptons_pole"],
            "CKM_max_abs_pull_sigma": max(
                abs(p23_fl["quark_vortex_ckm_svd"]["Vus_pull_sigma"]),
                abs(p23_fl["quark_vortex_ckm_svd"]["Vcb_pull_sigma"]),
                abs(p23_fl["quark_vortex_ckm_svd"]["Vub_pull_sigma"]),
                abs(p23_fl["quark_vortex_ckm_svd"]["J_CP_pull_sigma"]),
            ),
            "hopfions_all_bound": all(
                p23_fl["solitons_3d_gp_and_hopfions"]["hopfions_3D_Faddeev_Niemi"][k]["exothermically_bound"]
                for k in ("H1", "H2", "H3")
            ),
            "hopfions_virial_max_err": max(
                abs(p23_fl["solitons_3d_gp_and_hopfions"]["hopfions_3D_Faddeev_Niemi"][k]["Derrick_virial_E2_over_E4"] - 1.0)
                for k in ("H1", "H2", "H3")
            ),
            "A4_PMNS_max_pull_sigma": p26_a4["Vortex_A4_2angle_closure"]["max_abs_pull_sigma"],
            "A4_PMNS_J_lep": p26_a4["Vortex_A4_2angle_closure"]["J_lep"],
            "A4_PMNS_unitarity_err": p26_a4["Vortex_A4_2angle_closure"]["PMNS_unitarity_max_err"],
            "three_way_M_NB_GeV": p23_3w["P24_Nelson_Barr_M_NB_GeV"],
            "three_way_mu_inst_GeV": p23_3w["P23_Higgs_2L_mu_inst_GeV"],
            "three_way_M1_GeV": p23_3w["P25B_Leptogenesis_M1_GeV"],
            "three_way_log10_M_NB": p23_3w["P24_Nelson_Barr_M_NB_log10"],
            "three_way_log10_mu_inst": p23_3w["P23_Higgs_2L_mu_inst_log10"],
            "three_way_log10_M1": p23_3w["P25B_Leptogenesis_M1_log10"],
            "three_way_span_decades": p23_3w["window_span_decades"],
        },
    }

    snapshot = {
        "schema": "branch4_29paper_snapshot_v5_4_0_B4",
        "author": "H. Pavliuk (Hryhorii Pavliuk, ORCID: 0009-0000-0899-3463)",
        "core_monograph_concept_doi": "10.5281/zenodo.24226129",
        "active_published_companions": sorted(ACTIVE_PUBLISHED_IDS),
        "consolidated_in_P00_modules": sorted(CONSOLIDATED_IN_P00_IDS),
        "portfolio": portfolio_rows,
        "cross_checks": cross_checks,
        "boundary_states_7": boundary_states_7,
        "grand_synthesis_v42": grand_synthesis_v42,
        "ch1_foundations": {
            "N_G": p01["regulator_comparison"]["LW_quartic_sq"]["N_G"],
            "I1_LW2": p01["regulator_comparison"]["LW_quartic_sq"]["I_1"],
            "I0_LW2": p03["induced_gravity_and_gs"]["I0_LW2"],
            "s_min_m2": p01["regulator_comparison"]["LW_quartic_sq"]["s_min_m2"],
            "M_UV_GeV": p01["regulator_comparison"]["LW_quartic_sq"]["M_UV_GeV"],
            "mu_floor_GeV": p01_vf["mu_r0_GeV"],
            "shielding_margin": p01_vf["r0_over_sqrt_smin"],
            "tau_acausal_tP": v2["p1"]["macroscopic_causality"]["tau_acausal_over_t_Planck"],
            "tau_acausal_s": v2["p1"]["macroscopic_causality"]["tau_acausal_s"],
            "l_acausal_m": v2["p1"]["macroscopic_causality"]["l_acausal_m"],
            "bounded_all_angles_LW2": p01["regulator_comparison"]["LW_quartic_sq"]["bounded_all_angles"],
            "bounded_all_angles_E2": p01["regulator_comparison"]["E2"]["bounded_all_angles"],
            "max_F_R3_E2": p01["regulator_comparison"]["E2"]["max_F_quadrant_R3"],
            "max_F_R3_LW2": p01["regulator_comparison"]["LW_quartic_sq"]["max_F_quadrant_R3"],
            "S_tau_min_LW2_w1": p01["regulator_comparison"]["LW_quartic_sq"]["S_tau_sign_w1"]["min_S"],
            "S_tau_min_E2_w1": p01["regulator_comparison"]["E2"]["S_tau_sign_w1"]["min_S"],
            "S_tau_strictly_pos_LW2": p01["regulator_comparison"]["LW_quartic_sq"]["S_tau_sign_w1"]["strictly_positive_S_tau"],
            "I_GS_LW2": p01["regulator_comparison"]["LW_quartic_sq"]["I_GS_2loop_D6"],
            "I_GS_E2": p01["regulator_comparison"]["E2"]["I_GS_2loop_D6"],
            "I_GS_tighter_vs_E2_pct": p03["induced_gravity_and_gs"]["I_GS_tighter_vs_E2_pct"],
            "one_loop_optical_err": v2["p1"]["one_and_two_loop_unitarity"]["one_loop_max_abs_err"],
            "two_loop_optical_rel_err": v2["p1"]["one_and_two_loop_unitarity"]["two_loop_max_rel_err"],
            "two_loop_spectator_im": v2["p1"]["one_and_two_loop_unitarity"]["two_loop_max_heavy_spectator_im"],
            "bare_Omega_Lambda": p03["unimodular_and_wep_sep"]["unimodular_bare_Omega_Lambda"],
            "solar_deflection_arcsec": p03["dyson_wkb_ppn_gw"]["solar_deflection_gamma1_arcsec"],
            "gw170817_dt_s": p03["dyson_wkb_ppn_gw"]["gw170817_single_metric_dt_s"],
            "gw170817_disformal_days": p03["dyson_wkb_ppn_gw"]["gw170817_disformal_dt_days"],
            "A0_SM": p03["induced_gravity_and_gs"]["A0_SM"],
            "A1_SM": p03["induced_gravity_and_gs"]["A1_SM"],
        },
        "ch2_gauge_qcd_ibm": {
            "two_sqrt_pi": p02["vortex_and_flux_tube"]["two_sqrt_pi"],
            "sqrt_sigma_sommer_MeV": p02["vortex_and_flux_tube"]["sqrt_sigma_sommer_MeV"],
            "sqrt_sigma_legacy_MeV": p02["vortex_and_flux_tube"]["sqrt_sigma_legacy_MeV"],
            "Delta_0pp_sommer_GeV": p02["vortex_and_flux_tube"]["Delta_0pp_sommer_GeV"],
            "Delta_0pp_legacy_GeV": p02["vortex_and_flux_tube"]["Delta_0pp_legacy_GeV"],
            "Chen2006_pull": p02["vortex_and_flux_tube"]["Chen2006_pull"],
            "MP1999_pull": p02["vortex_and_flux_tube"]["MP1999_pull"],
            "rg_2loop": p20["continuum_and_spectrum"]["rg_2loop"],
            "rg_lattice": p20["continuum_and_spectrum"]["rg_lattice"],
            "rg_pull": p20["continuum_and_spectrum"]["rg_pull"],
            "voronoi_4d_scan": [
                {"pa": row["pa"], "gain": row["improvement_factor"]}
                for row in p20["so4_isotropy_4d"]["scan"]
            ],
            "voronoi_3d_scan": [
                {"pa": row["pa"], "gain": row["improvement_factor"]}
                for row in p21["so3_isotropy_3d"]["scan"]
            ],
            "nucleon_frac_QCD_pct": 100.0 * p22["nucleon_y_junction"]["sommer_476MeV"]["frac_QCD_proton"],
            "nucleon_r_p_fm": p22["nucleon_y_junction"]["sommer_476MeV"]["r_p_charge_fm"],
            "nucleon_Delta_M_np_MeV": p22["nucleon_y_junction"]["sommer_476MeV"]["Delta_M_np_MeV"],
            "ng_planar_GeV": p02_ng["planar_2sigma_regime"]["Delta_0pp_GeV"],
            "ng_casimir_GeV": p02_ng["casimir_9_4_sigma_regime"]["Delta_0pp_GeV"],
            "ng_R_rms_fm": p02_ng["casimir_9_4_sigma_regime"]["R_rms_fm"],
            "nucleon_M_chiral_MeV": p22_v42["chiral_bagfree_y_junction"]["M_N_chiral_MeV"],
            "nucleon_g_S_RG_2GeV": p22_v42["qcd_rg_isovector_bridge"]["g_S_RG_2GeV"],
            "nucleon_g_A_Melosh": p22_v42["electroweak_spin_observables"]["g_A_Melosh"],
            "nucleon_mu_p_mid_muN": p22_v42["electroweak_spin_observables"]["mu_p_bracket_mid_muN"],
            "nucleon_rn_sq_Foldy_fm2": p22_v42["electroweak_spin_observables"]["rn_sq_Foldy_pred_fm2"],
            "ns_UPD_Mmax_solar": p19["models"]["UPD_Peak_SLy"]["M_max_solar"],
            "ns_UPD_R1p4_km": p19["models"]["UPD_Peak_SLy"]["R_1p4_km"],
            "ns_UPD_Lambda1p4": p19["models"]["UPD_Peak_SLy"]["Lambda_1p4"],
            "ns_GW170817_in_90CI": p19["tensions_upd"]["GW170817_in_90CI"],
            "ibm_total_circuits": p29["total_circuits"],
            "ibm_total_raw_shots": p29["total_raw_shots"],
            "ibm_marrakesh_shots": p29["ibm_marrakesh"]["run_metadata"]["total_shots"],
            "ibm_fez_shots": p29["ibm_fez"]["run_metadata"]["total_shots"],
            "ibm_mar_sig_min": p29["ibm_marrakesh"]["min_gap_sigma"],
            "ibm_mar_sig_max": p29["ibm_marrakesh"]["max_gap_sigma"],
            "ibm_fez_sig_min": p29["ibm_fez"]["min_gap_sigma"],
            "ibm_fez_sig_max": p29["ibm_fez"]["max_gap_sigma"],
            "ibm_euclid_err_pct": p29["ibm_marrakesh"]["euclidean_decay_g2_160"]["rel_err_pct"],
            "ibm_ghost_qpu": p29["ibm_marrakesh"]["os2_ghost_control"]["qpu_metric_norm"],
            "ibm_ghost_sigma": p29["ibm_marrakesh"]["os2_ghost_control"]["violation_sigma"],
            "ibm_z3_area_factor": p29["ibm_fez"]["z3_triality"]["area_law_prefactor_1_minus_z3"],
            "ibm_rr_sommer_GeV": p29["ibm_fez"]["rayleigh_ritz"]["minimum_point"]["E_qpu_rescaled_Sommer_GeV"],
            "ibm_rr_sommer_err_GeV": p29["ibm_fez"]["rayleigh_ritz"]["minimum_point"]["E_err_rescaled_Sommer_GeV"],
            "ibm_rr_chen_pull": p29["ibm_fez"]["rayleigh_ritz"]["chen2006_pull_qpu_sommer"],
            "ibm_mar_sweep": [
                {
                    "g2": r["g2"],
                    "Delta_ED": r["Delta_ED"],
                    "Delta_qpu": r["Delta_qpu"],
                    "Delta_err": r["Delta_err"],
                }
                for r in p29["ibm_marrakesh"]["ks_3p_sweep"]
            ],
            "ibm_fez_sweep": [
                {
                    "g2": r["g2"],
                    "Delta_ED": r["Delta_ED"],
                    "Delta_qpu": r["Delta_qpu"],
                    "Delta_err": r["Delta_err"],
                }
                for r in p29["ibm_fez"]["ks_4p_ring_sweep"]
            ],
        },
        "ch3_cosmology_modelf": {
            "H0_kms_Mpc": p08["meta"]["H0_canon_kms_Mpc"],
            "a0_m_s2": p08["meta"]["a0_canon_m_s2"],
            "tau_rel_Gyr": p08["meta"]["tau_rel_Gyr"],
            "c14_bench": p11["model_f_and_flrw_4x4"]["c14"],
            "sparc_n_gal": p08["sparc_benchmark"]["counts"]["n_total_galaxies"],
            "sparc_rms_ModelF_dex": p08["sparc_benchmark"]["model_f_sparc_audit"]["rms_ModelF_dex"],
            "sparc_max_dc_pct": p08["sparc_benchmark"]["model_f_sparc_audit"]["max_dc_pct"],
            "mw_max_dc_120kpc_pct": p08["hydrostatic_mode1"]["MilkyWay"]["max_dc_pct_120kpc"],
            "saturn_log10_nu": p08["five_variants_and_mc"]["saturn_log10_nu_tilde"],
            "cassini_Q2_z_unscreened": p09["g_mw_benchmarks"]["gMW_2p092"]["cassini_Q2"]["z_unscreened_sigma"],
            "cassini_Q2_z_screened": p09["g_mw_benchmarks"]["gMW_2p092"]["cassini_Q2"]["z_tidal_screened_sigma"],
            "gaia_banik_z_tidal": p09["empirical_audit"]["z_tidal_samp_vs_Banik2024"],
            "bullet_deficit_factor": p10["cluster_core_and_mode1"]["pure_baryon_deficit"]["deficit_factor"],
            "bullet_kappa_total_c2": p10["cluster_core_and_mode1"]["mode1_cluster_collapse"]["cored_nfw"]["c_2p0"]["kappa_total"],
            "bullet_pull_c2": p10["cluster_core_and_mode1"]["mode1_cluster_collapse"]["cored_nfw"]["c_2p0"]["pull_vs_Clowe06_sigma"],
            "cmb_rms_TT_pct": p11["boltzmann_spectra"]["rms_TT_ell30_2000_pct"],
            "cmb_rms_EE_pct": p11["boltzmann_spectra"]["rms_EE_ell30_2000_pct"],
            "cmb_Phi_chi_over_PhiN": p11["debye_jeans_and_acoustic"]["multi_redshift_table"][0]["Phi_chi_over_PhiN"],
            "cmb_ell_A": p11["boltzmann_spectra"]["ModelF_Branch4"]["ell_A"],
            "jwst_z14p2_log10Phi_pred": p12["uvlf_z14p2_scan"]["0.10"]["log10_Phi_m20p25"],
            "jwst_Donnan24_log10Phi_obs": p12["observations_reference"]["Donnan24_z14p5_Muv_m20p25_log10Phi"],
            "jwst_Donnan24_err_plus": p12["observations_reference"]["Donnan24_err_plus"],
            "jwst_eps_match": p12["eps_star_matching_Donnan24"],
            "kbc_H0_local_pred": p13["void_outflow_benchmarks"]["ModelF_e0p05_delta_m0p38"]["H0_local_kms_Mpc"],
            "kbc_SH0ES_obs": p13["observations_reference"]["SH0ES2022_H0"],
            "kbc_SH0ES_err": p13["observations_reference"]["SH0ES2022_err"],
            "s8_WL_ModelF": p14["nonlinear_halo_model_s8"]["S8_WL_ModelF_Jeans"],
            "s8_DES_Y3_obs": p14["observations_reference"]["DES_Y3_S8"],
            "s8_DES_Y3_err": p14["observations_reference"]["DES_Y3_err"],
            "mode2_w2_z0": p15["mode2_cosmology"]["w2_z0"],
            "mode2_NEC_min": p15["mode2_cosmology"]["NEC_min_1_plus_w"],
            "mode2_DL_diff_z1_pct": p15["mode2_cosmology"]["rel_DL_diff_z1_pct"],
            "inf_ns_N55": p16["starobinsky_ode"]["by_N"]["N_55"]["n_s"],
            "inf_r_N55": p16["starobinsky_ode"]["by_N"]["N_55"]["r"],
            "inf_M_scalaron_GeV": p16["scale_and_obs_audit"]["M_scalaron_req_N55_GeV"],
            "inf_pull_ns55_Planck": p16["scale_and_obs_audit"]["pull_ns55_Planck"],
            "inf_log10_alpha_shortfall": p16["scale_and_obs_audit"]["log10_alpha_shortfall"],
            "pbh_M_rem_over_MP": p17["regular_fakeon_core"]["M_rem_over_M_P"],
            "pbh_M_rem_GeV": p17["regular_fakeon_core"]["M_rem_GeV"],
            "pbh_enhancement_req": p17["sgwb_pbh_audit"]["enhancement_over_As"],
            "bbn_Neff": p18["model_f_bbn_background"]["N_eff_exact"],
            "bbn_abs_dG_over_G": p18["model_f_bbn_background"]["abs_delta_G_over_G_BBN"],
            "bbn_Yp_pull": p18["PRIMAT_audit"]["Yp_pull_sigma"],
            "bbn_Li7_ratio_Spite": p18["PRIMAT_audit"]["Li7H_ratio_Spite"],
        },
        "ch4_black_holes": {
            "l0_core_m": p04["branch4_uv_scale"]["l0_m"],
            "M_crit_over_MP": p04["extremal_and_hawking"]["M_crit_l0_MP"],
            "M_crit_kg": p04["extremal_and_hawking"]["M_crit_l0_kg"],
            "K0_over_lP4": p04["core_l0_smin"]["K0_over_lP4"],
            "T_max_over_TP": p04["extremal_and_hawking"]["T_max_l0_TP"],
            "tau_page_grey": p04["page_curve"]["tau_page_grey"],
            "qnm_gw150914_f_det_Hz": p05["qnm_benchmarks"]["gw150914_kerr"]["f_det_Hz"],
            "qnm_gw150914_prompt_shift": p05["hayward_sweeps"]["gw150914_prompt_shift_l0"],
            "echo_gw150914_dt_det_s": p05["echo_catalog_l0_smin"]["GW150914"]["dt_prop_kerr_det_s"],
            "echo_gw150914_df_det_Hz": p05["echo_catalog_l0_smin"]["GW150914"]["df_prop_kerr_det_Hz"],
            "echo_gw190521_dt_det_s": p05["echo_catalog_l0_smin"]["GW190521"]["dt_prop_kerr_det_s"],
            "echo_l0_vs_r0_shift_pct": p05["l0_vs_r0_delay_shift_pct"],
        },
        "ch5_sm_particle": {
            "A1_Higgs": p23["induced_gravity_A1"]["A1_Higgs_term"],
            "A1_fermion": p23["induced_gravity_A1"]["A1_fermion_term"],
            "A1_vector": p23["induced_gravity_A1"]["A1_vector_term"],
            "A1_total": p23["induced_gravity_A1"]["A1_SM_total"],
            "m_H_GeV": p23["ewsb_holonomy"]["m_H_GeV"],
            "v_EW_GeV": p23["ewsb_holonomy"]["v_EW_GeV"],
            "log10_mu_inst_GeV": p23["rge_2loop_central"]["log10_mu_inst_GeV"],
            "log10_tau_EW_over_t0": p23["rge_2loop_central"]["log10_tau_EW_over_t0"],
            "log10_v2_over_MUV2": p23["uv_finite_hierarchy_audit"]["log10_v2_over_MUV2"],
            "strong_cp_parity_err": p24["parity_and_superselection"]["parity_qtop_oddness_err"],
            "strong_cp_chi_3f_MeV": p24["susceptibility_edm_and_audit"]["chi_3f_14_MeV"],
            "strong_cp_theta_bound": p24["susceptibility_edm_and_audit"]["theta_bound_canonical"],
            "baryo_s_over_ngamma": p25["entropy_and_ckm"]["s_over_n_gamma"],
            "baryo_T_fo_GeV": p25["sphaleron_boltzmann"]["T_fo_exact_GeV"],
            "baryo_eta_B_Planck": p25["entropy_and_ckm"]["eta_B_Planck"],
            "baryo_Hubble_shortfall": p25["sphaleron_boltzmann"]["Hubble_shortfall_factor"],
            "nu_Sum_NO_min_eV": p26["spectrum_and_seesaw"]["Sum_mnu_NO_min_eV"],
            "nu_Sum_IO_min_eV": p26["spectrum_and_seesaw"]["Sum_mnu_IO_min_eV"],
            "nu_Mode2_DESI_lo_eV": p26["mode2_desi_relaxation"]["Mode2_relaxed_upper_lo_eV"],
            "nu_Mode2_DESI_hi_eV": p26["mode2_desi_relaxation"]["Mode2_relaxed_upper_hi_eV"],
            "nu_A1_Majorana": p26["spectrum_and_seesaw"]["A1_Majorana_SM"],
            "nu_A1_Dirac_3nuR": p26["spectrum_and_seesaw"]["A1_Dirac_3nuR"],
            "muon_Delta_a_LW2": p27["lepton_shifts_and_alignment"]["leptons"]["muon"]["Delta_a_LW2"],
            "muon_pull_2025_WP25": p27["lepton_shifts_and_alignment"]["pull_2025_WP25_sigma"],
            "muon_Lambda_min_95CL_GeV": p27["lepton_shifts_and_alignment"]["Lambda_LW2_min_95CL_GeV"],
        },
        "ch6_experimental": {
            "ec1_r_loc_fm": p06_7b["parameters"]["r_loc_m"] * 1e15,
            "ec1_all_7_bounds_pass": p06_7b["ALL_7_BOUNDS_PASSED"],
            "ec1_Os192_R_nm": p06["budgets_21ch"]["Os192_1e16"]["R_nm"],
            "ec1_Os192_M_amu": p06["budgets_21ch"]["Os192_1e16"]["M_amu"],
            "ec1_Os192_SNR": p06["budgets_21ch"]["Os192_1e16"]["SNR"],
            "ec1_Os192_Gamma_DP": p06["budgets_21ch"]["Os192_1e16"]["Gamma_DP"],
            "ec1_Os192_Gamma_env": p06["budgets_21ch"]["Os192_1e16"]["Gamma_env_total"],
            "ec1_Pb208_R_nm": p06["budgets_21ch"]["Pb208_1e16"]["R_nm"],
            "ec1_Pb208_SNR": p06["budgets_21ch"]["Pb208_1e16"]["SNR"],
            "ec1_Pb208_Gamma_DP": p06["budgets_21ch"]["Pb208_1e16"]["Gamma_DP"],
            "ec1_Pb208_Gamma_env": p06["budgets_21ch"]["Pb208_1e16"]["Gamma_env_total"],
            "ec1_Si28_legacy_SNR": p06["budgets_21ch"]["Si28_1e14"]["SNR"],
            "ec1_slope_DP": p06["fingerprint_and_1000shot_mc"]["scaling_slope_Gamma_DP_vs_R"],
            "ec1_slope_env": p06["fingerprint_and_1000shot_mc"]["scaling_slope_Gamma_env_vs_R"],
            "ec1_mc_sigma": p06["fingerprint_and_1000shot_mc"]["mc_1000_shots"]["detection_significance_sigma"],
            "ec1_three_point_Os": p06["fingerprint_and_1000shot_mc"]["three_point_scan_192Os"],
            "wep_experiments": [
                {
                    "experiment": e["experiment"],
                    "pull_sigma": e["pull_sigma"],
                    "PASS": e["PASS"],
                }
                for e in p07["five_experiment_synthesis"]
            ],
            "wep_torsion_eta": p07["einstein_cartan_torsion_eta_100pct_pol"],
            "bell_S_CHSH": p28["standard_qm_chsh_ghz"]["S_CHSH_abs"],
            "bell_no_sig_pass": p28["no_signaling_audit"]["STRICT_NO_SIGNALING_PASSED"],
            "bell_no_sig_err": p28["no_signaling_audit"]["max_trace_distance_rhoA"],
            "bell_t_Bell_Os_ms": p28["macroscopic_192Os_bell"]["t_Bell_total_ms"],
            "bmv_ratio_Gamma_over_Omega": p28["bmv_bell_fork"]["ratio_Gamma_DP_over_Omega_BMV"],
            "bmv_S_Hor_unitary_max": p28["bmv_bell_fork"]["S_Hor_unitary_max"],
            "bmv_S_Hor_ChIII_max": p28["bmv_bell_fork"]["S_Hor_ChIII_max"],
        },
    }
    return snapshot


def _assert_all_27(snapshot: dict) -> dict:
    """Enforce 12 zero-drift + 7 boundary-state + 8 Grand Synthesis v4.2 assertions (27/27 PASS)."""
    cc = snapshot["cross_checks"]
    bs = snapshot["boundary_states_7"]
    gs = snapshot["grand_synthesis_v42"]
    audit: dict[str, dict] = {}

    def check_rel(name: str, values: dict[str, float], target: float, rtol: float = 1e-12) -> None:
        max_rel = 0.0
        for src, val in values.items():
            rel = abs(val - target) / abs(target)
            max_rel = max(max_rel, rel)
            if rel > rtol:
                raise AssertionError(f"Cross-paper drift in {name} at {src}: {val} vs {target} (rel={rel:.3e})")
        audit[name] = {
            "category": "core_zero_drift",
            "target": target,
            "sources_checked": len(values),
            "max_rel_drift": max_rel,
            "PASS": True,
        }

    def check_abs(name: str, values: dict[str, float], target: float, atol: float = 1e-15) -> None:
        max_abs = 0.0
        for src, val in values.items():
            diff = abs(val - target)
            max_abs = max(max_abs, diff)
            if diff > atol:
                raise AssertionError(f"Cross-paper drift in {name} at {src}: {val} vs {target} (abs={diff:.3e})")
        audit[name] = {
            "category": "core_zero_drift",
            "target": target,
            "sources_checked": len(values),
            "max_abs_drift": max_abs,
            "PASS": True,
        }

    # --- 1-12: Core Zero-Drift Assertions (< 1e-12) ---
    check_rel("N_G", cc["N_G"], N_G_CANON, rtol=1e-12)
    check_rel("s_min_m2", cc["s_min_m2"], S_MIN_CANON, rtol=1e-12)
    check_rel("M_UV_GeV", cc["M_UV_GeV"], M_UV_CANON_GEV, rtol=1e-12)
    check_rel("H0_km_s_Mpc", cc["H0_km_s_Mpc"], H0_CANON, rtol=1e-12)
    check_rel("a0_m_s2", cc["a0_m_s2"], A0_CANON, rtol=1e-12)
    check_abs("Omega_Lambda_bare", cc["Omega_Lambda_bare"], OMEGA_LAMBDA_BARE_CANON, atol=1e-15)
    check_rel("c14_bench", cc["c14_bench"], C14_CANON, rtol=1e-12)
    check_rel("cT_sq", cc["cT_sq"], 1.0, rtol=1e-12)
    check_abs("eta_WEP", cc["eta_WEP"], ETA_WEP_CANON, atol=1e-15)
    check_rel("r_loc_m", cc["r_loc_m"], R_LOC_CANON_M, rtol=1e-12)
    check_rel("Delta_0pp_sommer_GeV", cc["Delta_0pp_sommer_GeV"], DELTA_0PP_SOMMER_CANON_GEV, rtol=1e-12)
    w2_ref = cc["w2_z0"]["v2_p1"]
    check_rel("w2_z0", cc["w2_z0"], w2_ref, rtol=1e-12)

    # --- 13-19: Boundary-State Cross-Paper Assertions (v4.1.0-B4 / v4.2.0-B4) ---
    b16 = bs["p16_inflation"]
    assert b16["version"] == "4.1.0-B4"
    assert abs(b16["mech16B_xi_at_1e4"] / b16["mech16B_xi_at_1e6"] - 10.0) < 1e-12
    assert b16["mech16B_unitary_1e4"] and b16["mech16B_unitary_1e6"]
    assert b16["mech16B_LamU_over_H_at_1e4"] > 350.0 and b16["mech16B_LamU_over_H_at_1e6"] > 3500.0
    audit["boundary_P16_16B_xi_unitarity"] = {
        "category": "boundary_state_closure",
        "xi_range": [b16["mech16B_xi_at_1e6"], b16["mech16B_xi_at_1e4"]],
        "LamU_over_H_range": [b16["mech16B_LamU_over_H_at_1e4"], b16["mech16B_LamU_over_H_at_1e6"]],
        "PASS": True,
    }

    b17 = bs["p17_pbh_sgwb"]
    assert b17["version"] == "4.1.0-B4"
    assert 4.8e16 < b17["mech17A_T155_shortfall_vs_QCD"] < 5.0e16
    assert 6.0e-10 < b17["mech17B_a0p5_Omega_sw_h2"] < 7.0e-10
    assert 1.9e-9 < b17["mech17B_a1p0_Omega_sw_h2"] < 2.0e-9
    audit["boundary_P17_17AB_wall_vs_PT"] = {
        "category": "boundary_state_closure",
        "wall_shortfall_vs_QCD": b17["mech17A_T155_shortfall_vs_QCD"],
        "PT_120MeV_Omega_sw_range": [b17["mech17B_a0p5_Omega_sw_h2"], b17["mech17B_a1p0_Omega_sw_h2"]],
        "PASS": True,
    }

    b18 = bs["p18_bbn_lithium"]
    assert b18["version"] == "4.1.0-B4"
    assert 200.0 < b18["mech18A_shortfall"] < 203.0
    assert b18["mech18B_q97_pull_sigma"] > 8.0 and b18["mech18B_q107_pull_sigma"] > 33.0
    assert abs(b18["mech18C_pull_sigma"]) < 1.0
    audit["boundary_P18_18ABC_lithium"] = {
        "category": "boundary_state_closure",
        "B9_shortfall": b18["mech18A_shortfall"],
        "NGC6397_pull_sigma": b18["mech18C_pull_sigma"],
        "PASS": True,
    }

    b23 = bs["p23_higgs_hierarchy"]
    assert b23["version"] in {"4.1.0-B4", "4.2.0-B4", "4.3.0-B4"}
    assert abs(b23["C_Velt_at_MUV"] - (-0.13666729593780522)) < 1e-6
    assert abs(b23["C_Velt_suppression"] - abs(b23["C_Velt_at_mt"] / b23["C_Velt_at_MUV"])) < 1e-10
    assert 170.90 < b23["mech23B_mt_MPP_GeV"] < 170.95
    assert 2.65e17 < b23["honest_2loop_residual_GeV"] < 2.70e17
    audit["boundary_P23_23AB_veltman_mpp"] = {
        "category": "boundary_state_closure",
        "C_Velt_MUV": b23["C_Velt_at_MUV"],
        "mt_MPP_GeV": b23["mech23B_mt_MPP_GeV"],
        "two_loop_residual_GeV": b23["honest_2loop_residual_GeV"],
        "PASS": True,
    }

    b24 = bs["p24_strong_cp"]
    assert b24["version"] == "4.1.0-B4"
    assert b24["exact_zero_tree"] is True and abs(b24["arg_det_M4"]) < 1e-15
    assert b24["J_CP_rel_err_pct"] < 0.05
    assert b24["PASS_nEDM_y1e2"] is True and b24["Delta_theta_2L_y1e2"] < 1e-10
    assert abs(b24["quality_eta_max_GeV"] - 1e-10 * M_UV_CANON_GEV) / (1e-10 * M_UV_CANON_GEV) < 1e-12
    audit["boundary_P24_4x4_nelson_barr"] = {
        "category": "boundary_state_closure",
        "arg_det_M4": b24["arg_det_M4"],
        "J_CP": b24["J_CP"],
        "Delta_theta_2L_y1e2": b24["Delta_theta_2L_y1e2"],
        "PASS": True,
    }

    b25 = bs["p25_baryogenesis"]
    assert b25["version"] == "4.1.0-B4"
    assert b25["mech25A_grad_lo"] > 5.0e14 and b25["mech25A_grad_hi"] > 1.0e15
    assert abs(b25["mech25B_eta_B"] - 6.12e-10) / 6.12e-10 < 1e-9
    assert b25["mech25B_compat_P16"] is True and b25["mech25B_preserves_A1_Neff"] is True
    assert abs(b25["mech25B_H_inf_P16_GeV"] - b16["H_inf_sr_GeV"]) / b16["H_inf_sr_GeV"] < 1e-3
    audit["boundary_P25_25AB_wall_leptogenesis"] = {
        "category": "boundary_state_closure",
        "M1_bench_GeV": b25["mech25B_M1_bench_GeV"],
        "sin_phi_CP": b25["mech25B_sin_phi_CP"],
        "eta_B_reproduced": b25["mech25B_eta_B"],
        "PASS": True,
    }

    b26 = bs["p26_neutrino_scales"]
    assert b26["version"] in {"4.1.0-B4", "4.2.0-B4", "4.3.0-B4"}
    assert 0.35 < b26["mech26C_UV_no_go_ueV"] < 0.37 and b26["mech26C_shortfall"] > 1.39e5
    assert abs(b26["mech26B_M3_P16_GeV"] - b16["M_sr_N55_GeV"]) / b16["M_sr_N55_GeV"] < 1e-3
    assert abs(b26["mech26B_M1_P25_GeV"] - b25["mech25B_M1_bench_GeV"]) < 1e-6
    assert 0.220 < b26["mech26B_y_nu3"] < 0.224
    assert 61.2 < b26["mech26A_Sum_meV"] < 61.4 and b26["mech26A_passes_DESI_LCDM"] and b26["mech26A_passes_DESI_Mode2"]
    audit["boundary_P26_26ABC_unified_seesaw"] = {
        "category": "boundary_state_closure",
        "y_nu3_at_Minf": b26["mech26B_y_nu3"],
        "IR_Sum_mnu_meV": b26["mech26A_Sum_meV"],
        "UV_no_go_ueV": b26["mech26C_UV_no_go_ueV"],
        "PASS": True,
    }

    # --- 20-27: Eight Grand Synthesis v4.2.0-B4 Assertions ---
    # 20. Unified UV-Regulator Hierarchy (P01 + P03 + P02/P20 + P04)
    g1 = gs["p1_uv_regulator_hierarchy"]
    assert g1["r0_over_lP_exact"] == 2
    for key in ("mu_floor_p01_GeV", "mu_floor_p03_GeV", "mu_floor_p02_GeV"):
        assert abs(g1[key] - MU_FLOOR_CANON_GEV) / MU_FLOOR_CANON_GEV < 1e-12
    for key in ("shielding_margin_p01", "shielding_margin_p03"):
        assert abs(g1[key] - SHIELDING_MARGIN_CANON) / SHIELDING_MARGIN_CANON < 1e-12
    assert g1["G_rel_closure_err_p01"] == 0.0 and g1["G_rel_closure_err_p04"] == 0.0
    assert g1["hbar_rel_closure_err_p01"] < 1e-15 and g1["hbar_rel_closure_err_p04"] < 1e-15
    assert g1["os2_standard_2deriv_pass"] is True and g1["os2_discrete_transfer_pass"] is True
    assert g1["os2_p02_floor_pass"] is True and g1["bsw_all_6_sectors_exact"] is True
    audit["gs_P01_P03_P02_uv_regulator_hierarchy"] = {
        "category": "grand_synthesis_v42",
        "mu_floor_GeV": g1["mu_floor_p01_GeV"],
        "shielding_margin_8sqrt3": g1["shielding_margin_p01"],
        "hbar_rel_err": g1["hbar_rel_closure_err_p01"],
        "PASS": True,
    }

    # 21. QFT 2->2 Scattering, Optical Theorem & 1-Loop WEP (P03 + P07)
    g2 = gs["p2_qft_scattering_optical_1l_wep"]
    assert 1.49e-63 < g2["moller_LHC_14TeV_rel_dev"] < 1.51e-63
    assert g2["optical_max_fakeon_heavy_residual"] <= 6.05e-17
    assert g2["tegr_symbolic_residual"] == 0
    assert g2["wep_1L_species_count"] == 6
    assert g2["wep_1L_max_delta_eta"] < 1e-16 and g2["wep_1L_ward_rel_diff"] == 0.0
    audit["gs_P03_P07_scattering_optical_1L_wep"] = {
        "category": "grand_synthesis_v42",
        "moller_LHC_14TeV_rel_dev": g2["moller_LHC_14TeV_rel_dev"],
        "optical_fakeon_residual": g2["optical_max_fakeon_heavy_residual"],
        "wep_1L_max_delta_eta": g2["wep_1L_max_delta_eta"],
        "PASS": True,
    }

    # 22. Closure III-SE & Echo Cavity Stability (P04 + P05)
    g3 = gs["p3_closure_IIISE_echo_cavity"]
    assert abs(g3["p04_M_over_r0"] - g3["p05_M_over_r0"]) < 1e-12
    assert abs(g3["p04_kappa_minus"] - g3["p05_kappa_minus"]) < 1e-25
    assert g3["p04_kappa_minus"] < 1e-14 and 3715.0 < g3["p04_M_over_r0"] < 3716.0
    assert g3["p04_WEC_NEC_DEC"] is True and g3["p05_WEC_NEC_DEC"] is True
    assert g3["p04_s_min"] >= 0.0 and abs(g3["p04_s_max"] - 4.0) < 1e-12
    assert abs(g3["cauchy_growth_IIISE"] - 1.0) < 1e-12 and g3["cauchy_rho_unbounded_v25"] > 2.78e14
    assert abs(g3["cavity_amp_100_cycles"] - 1.0) < 1e-11
    assert g3["exp_throat_violates_NEC"] is True and -0.272 < g3["exp_throat_nec"] < -0.270
    assert -1.20e-30 < g3["EHT_SgrA_delta_b_over_b"] < -1.18e-30
    assert 4.87e16 < g3["Closure_IIIS_kB_Tmax_GeV"] < 4.88e16
    audit["gs_P04_P05_closure_IIISE_cavity"] = {
        "category": "grand_synthesis_v42",
        "M_over_r0": g3["p04_M_over_r0"],
        "kappa_minus_exact": g3["p04_kappa_minus"],
        "kB_Tmax_GeV": g3["Closure_IIIS_kB_Tmax_GeV"],
        "PASS": True,
    }

    # 23. 7-Bound EC1 (XENONnT), Unitary Baseline & Tier-1/Tier-2 Hierarchy (P06)
    g4 = gs["p4_ec1_7bounds_xenonnt_trl"]
    assert g4["n_bounds"] == 7 and g4["ALL_7_BOUNDS_PASSED"] is True
    assert abs(g4["r0_xenonnt_m"] - 4.5e-10) < 1e-18
    assert g4["xenonnt_markov_excess"] > 1.05e10 and g4["xenonnt_lorentzian_margin"] > 2.18e14
    assert 81.0 < g4["legacy_R_nm"] < 81.2 and 3940.0 < g4["legacy_tau_uniform_sphere_s"] < 3946.0
    assert g4["unitary_core_DeltaC_81nm"] < 1e-37
    assert abs(g4["arndt_record_amu"] - 1.7e5) < 1e-6 and 7.55 < g4["mass_gap_decades_Os_vs_Arndt"] < 7.58
    audit["gs_P06_7bound_xenonnt_erratum_trl"] = {
        "category": "grand_synthesis_v42",
        "xenonnt_lorentzian_margin": g4["xenonnt_lorentzian_margin"],
        "legacy_tau_s": g4["legacy_tau_uniform_sphere_s"],
        "trl_gap_decades": g4["mass_gap_decades_Os_vs_Arndt"],
        "PASS": True,
    }

    # 24. External 1-Param Buchert-Wiltshire & Mode-2 Joint CMB+DESI Audit (P15 v4.3)
    g5 = gs["p5_buchert_wiltshire_desi"]
    assert g5["Omega_Lambda_bare"] == 0.0 and g5["free_DE_shape_parameters"] == 1
    assert 29.75 < g5["LCDM_chi2_DESI_13"] < 29.88 and 16.55 < g5["LCDM_chi2_SDSS_12"] < 16.70
    assert g5["Mode2_fix_pull_100theta_sigma"] > 14.0
    assert g5["Mode2_lock_chi2_DESI_13"] > 52.0 and g5["Mode2_lock_chi2_SDSS_12"] > 22.5
    assert abs(g5["Pan12_fv0"] - 0.620) < 1e-12 and g5["Pan12_chi2_DESI_13"] > 66.5
    assert abs(g5["Wiltshire_fv0"] - 0.762) < 1e-12
    assert 10.40 < g5["Wiltshire_chi2_DESI_13"] < 10.55 and g5["Wiltshire_Delta_chi2_vs_LCDM"] < -19.25
    assert abs(g5["Opt_fv0"] - 0.785) < 1e-12
    assert 9.90 < g5["Opt_chi2_DESI_13"] < 10.05
    assert abs(g5["Opt_Delta_chi2_vs_LCDM"] - (g5["Opt_chi2_DESI_13"] - g5["LCDM_chi2_DESI_13"])) < 1e-12
    assert g5["Opt_Delta_chi2_vs_LCDM"] < -19.75
    assert abs(g5["Opt_w0"] - (-0.8225)) < 1e-6 and 0.493 < g5["Opt_z_pk"] < 0.495
    assert abs(g5["Opt_pull_100theta_sigma"]) < 0.33
    audit["gs_P15_buchert_wiltshire_desi"] = {
        "category": "grand_synthesis_v42",
        "free_DE_shape_parameters": g5["free_DE_shape_parameters"],
        "LCDM_chi2_DESI_13_fullcov": g5["LCDM_chi2_DESI_13"],
        "Mode2_lock_chi2_DESI_13": g5["Mode2_lock_chi2_DESI_13"],
        "Pan12_chi2_DESI_13": g5["Pan12_chi2_DESI_13"],
        "Wiltshire_chi2_DESI_13": g5["Wiltshire_chi2_DESI_13"],
        "Opt_chi2_DESI_13": g5["Opt_chi2_DESI_13"],
        "Opt_Delta_chi2_vs_LCDM": g5["Opt_Delta_chi2_vs_LCDM"],
        "w0_analytic": g5["Opt_w0"],
        "PASS": True,
    }

    # 25. Two-Mode Causal VFP, Noether Recoil, 1 Mpc Lensing, 2D Clusters, 6-Peak CMB & Raw-Data Controls (P08 + P10 + P11 + P14)
    g6 = gs["p6_two_mode_vfp_6peak_cmb"]
    assert g6["cs0_p08_kms"] == 500.0 and g6["cs0_p10_kms"] == 500.0 and g6["cs0_p11_kms"] == 500.0
    assert g6["noether_rel_err"] < 2.0e-3 and 8.5 < g6["mw_R_half_Mpc"] < 8.8
    assert 16.28 < g6["R_scr_kAU"] < 16.29
    assert 10.2 < g6["highz_delta_chi2"] < 10.5 and 7.60 < g6["ngc2419_R_scr_pc"] < 7.65
    assert 0.1335 < g6["sparc_planck18_rms_dex"] < 0.1340
    assert g6["sigma_over_m_p10"] == 0.0 and 265.0 < g6["bullet_cs1_kms"] < 266.5
    assert 4.8 < g6["mistele_chi2_1h2h"] < 5.1 and -1.0 < g6["coma_fornax_2d_dchi2"] < 1.0
    assert g6["cs2_over_c2_CMB"] < 1.0e-20 and g6["GDM_safety_margin"] > 1.0e15
    assert 5.32 < g6["Omega1_over_Omegab_input"] < 5.34
    assert g6["cmb_5ode_n_peaks"] == 6 and 1.13 < g6["cmb_5ode_H3_over_H2"] < 1.14
    assert g6["firas_n_channels"] == 43 and g6["firas_mu_VFP_max"] < 1.1e-31 and g6["firas_y_VFP_max"] < 1.3e-21
    assert 44.8 < g6["firas_chi2_raw43"] < 45.2
    assert 0.793 < g6["s8_WL_PlanckLocked"] < 0.796
    assert abs(g6["sdss16_chi2_PlanckLocked"] - g5["LCDM_chi2_SDSS_12"]) < 0.02
    audit["gs_P08_P10_P11_two_mode_vfp_cmb"] = {
        "category": "grand_synthesis_v42",
        "cs0_kms": g6["cs0_p08_kms"],
        "bullet_cs1_kms": g6["bullet_cs1_kms"],
        "R_scr_kAU": g6["R_scr_kAU"],
        "sparc_planck18_rms_dex": g6["sparc_planck18_rms_dex"],
        "cs2_over_c2_CMB": g6["cs2_over_c2_CMB"],
        "firas_mu_VFP_max": g6["firas_mu_VFP_max"],
        "firas_chi2_raw43": g6["firas_chi2_raw43"],
        "s8_WL_PlanckLocked": g6["s8_WL_PlanckLocked"],
        "coma_fornax_2d_dchi2": g6["coma_fornax_2d_dchi2"],
        "H3_over_H2": g6["cmb_5ode_H3_over_H2"],
        "PASS": True,
    }

    # 26. 4D SU(3)_c Balaban-Tomboulis, Nambu-Goto Ring, P22 Chiral/RG/Spin & Timeless Bell (P02 + P20 + P22 + P28)
    g7 = gs["p7_balaban_tomboulis_and_timeless_bell"]
    assert 64.0 < g7["N_MK_decimations"] < 64.2 and 6.6e-6 < g7["F_vortex_at_1p5fm"] < 6.7e-6
    assert g7["n_lattice_plaq_p02"] == 16 and g7["n_lattice_plaq_p20"] == 16
    assert abs(g7["plaq_RMS_p02"] - g7["plaq_RMS_p20"]) < 1e-12 and g7["plaq_RMS_p02"] < 0.0085
    assert abs(g7["CV_beta_p02"] - g7["CV_beta_p20"]) < 1e-12 and 5.48 < g7["CV_beta_p02"] < 5.50
    assert abs(g7["CV_peak_p02"] - g7["CV_peak_p20"]) < 1e-12 and 6.01 < g7["CV_peak_p02"] < 6.03
    assert g7["first_order_absent_p02"] is True and g7["first_order_absent_p20"] is True
    assert abs(g7["NeccoSommer_RMS_pct_p02"] - g7["NeccoSommer_RMS_pct_p20"]) < 1e-12
    assert 4.10 < g7["NeccoSommer_RMS_pct_p02"] < 4.20
    assert g7["OS2_bridge_p02"] is True and g7["OS2_bridge_p20"] is True
    assert 1.557 < g7["ng_planar_GeV"] < 1.559 and 1.652 < g7["ng_casimir_GeV"] < 1.653
    assert 0.084 < g7["ng_R_rms_fm"] < 0.085 and g7["ng_spectral_err"] < 1e-12
    assert 905.2 < g7["p22_M_N_chiral_MeV"] < 905.3
    assert 0.974 < g7["p22_g_S_RG_2GeV"] < 0.975 and abs(g7["p22_g_S_pull_sigma"]) < 1.0
    assert 1.276 < g7["p22_g_A_Melosh"] < 1.277 and 2.784 < g7["p22_mu_p_mid_muN"] < 2.786
    assert g7["p22_mu_p_lo_muN"] < 2.7928 < g7["p22_mu_p_hi_muN"]
    assert g7["p22_g_A_band"][0] < 1.2754 < g7["p22_g_A_band"][1]
    assert g7["p22_rn_sq_pull_sigma"] < -5.0
    assert 3.75 < g7["ng_adj_ratio"] < 3.77 and 10.0 < g7["ng_adj_diff_pct"] < 10.8
    assert -0.129 < g7["p22_rn_sq_Foldy_fm2"] < -0.127
    assert abs(g7["bell_2b_CHSH_S"] - 2.0 * math.sqrt(2.0)) < 1e-14
    assert g7["bell_2b_no_sig_Alice"] < 1e-15 and g7["bell_2b_quasar_DPI_loss"] == 0.0
    assert g7["bell_2b_Beltrami_dH_zero"] is True and g7["bell_2b_v_le_c0"] is True
    audit["gs_P02_P20_P28_balaban_tomboulis_bell"] = {
        "category": "grand_synthesis_v42",
        "N_MK_decimations": g7["N_MK_decimations"],
        "CV_finite_peak": g7["CV_peak_p02"],
        "ng_casimir_GeV": g7["ng_casimir_GeV"],
        "p22_M_N_chiral_MeV": g7["p22_M_N_chiral_MeV"],
        "p22_g_S_RG_2GeV": g7["p22_g_S_RG_2GeV"],
        "p22_g_A_Melosh": g7["p22_g_A_Melosh"],
        "bell_2b_CHSH_S": g7["bell_2b_CHSH_S"],
        "PASS": True,
    }

    # 27. 3D Vortex/Hopfion Flavor, A4-PMNS & 3-Way Intermediate Convergence (P23 + P24 + P25 + P26)
    g8 = gs["p8_vortex_hopfion_a4_3way"]
    assert 3.733 < g8["Delta_r_over_xi"] < 3.734
    assert abs(g8["lambda_C_p23"] - 0.22431) < 1e-12 and abs(g8["lambda_C_p26"] - g8["lambda_C_p23"]) < 1e-12
    assert abs(g8["Q_leptons_pole"] - 2.0 / 3.0) < 1e-5
    assert g8["CKM_max_abs_pull_sigma"] < 0.48
    assert g8["hopfions_all_bound"] is True and g8["hopfions_virial_max_err"] < 1e-5
    assert g8["A4_PMNS_max_pull_sigma"] < 1e-12 and -0.0324 < g8["A4_PMNS_J_lep"] < -0.0323
    assert g8["A4_PMNS_unitarity_err"] < 1e-15
    assert abs(g8["three_way_M_NB_GeV"] - 1e10) < 1e-6
    assert abs(g8["three_way_M1_GeV"] - b25["mech25B_M1_bench_GeV"]) < 1e-6
    assert abs(g8["three_way_log10_mu_inst"] - snapshot["ch5_sm_particle"]["log10_mu_inst_GeV"]) < 1e-12
    assert abs(g8["three_way_span_decades"] - (g8["three_way_log10_M1"] - g8["three_way_log10_M_NB"])) < 1e-12
    assert 1.39 < g8["three_way_span_decades"] < 1.41
    audit["gs_P23_P24_P25_P26_flavor_3way"] = {
        "category": "grand_synthesis_v42",
        "Delta_r_over_xi": g8["Delta_r_over_xi"],
        "A4_PMNS_J_lep": g8["A4_PMNS_J_lep"],
        "three_way_span_decades": g8["three_way_span_decades"],
        "PASS": True,
    }

    # Boolean integrity assertions
    assert len(snapshot["portfolio"]) == 29
    assert len(audit) == 27
    assert snapshot["ch1_foundations"]["bounded_all_angles_LW2"] is True
    assert snapshot["ch1_foundations"]["bounded_all_angles_E2"] is False
    assert snapshot["ch1_foundations"]["S_tau_strictly_pos_LW2"] is True
    assert snapshot["ch2_gauge_qcd_ibm"]["ibm_total_circuits"] == 70
    assert snapshot["ch2_gauge_qcd_ibm"]["ibm_total_raw_shots"] == 286720
    assert snapshot["ch6_experimental"]["ec1_all_7_bounds_pass"] is True
    assert all(e["PASS"] for e in snapshot["ch6_experimental"]["wep_experiments"])
    assert snapshot["ch6_experimental"]["bell_no_sig_pass"] is True

    return audit


def _fmt_sci_tex(val: float, digits: int = 2) -> str:
    """Format float as clean LaTeX scientific notation, e.g. 5.44\\times 10^{-72}."""
    if val == 0.0:
        return "0"
    sign = "-" if val < 0 else ""
    av = abs(val)
    exp = int(math.floor(math.log10(av)))
    mant = av / (10.0 ** exp)
    fmt = f"{mant:.{digits}f}"
    if float(fmt) >= 10.0:
        mant /= 10.0
        exp += 1
        fmt = f"{mant:.{digits}f}"
    return rf"{sign}{fmt}\times 10^{{{exp}}}"


def _build_macros(snap: dict, n_assertions: int) -> dict[str, str]:
    """Generate purely alphabetical LaTeX macros covering all 7 chapters, 7 boundary states & 8 Grand Synthesis pillars."""
    pf = snap["portfolio"]
    c1 = snap["ch1_foundations"]
    c2 = snap["ch2_gauge_qcd_ibm"]
    c3 = snap["ch3_cosmology_modelf"]
    c4 = snap["ch4_black_holes"]
    c5 = snap["ch5_sm_particle"]
    c6 = snap["ch6_experimental"]
    bs = snap["boundary_states_7"]
    gs = snap["grand_synthesis_v42"]

    total_macros_sub = sum(r["macros"] for r in pf)
    total_en_pages_sub = sum(r["en_pages"] for r in pf)
    total_ru_pages_sub = sum(r["ru_pages"] for r in pf)
    max_wep_pull = max(abs(e["pull_sigma"]) for e in c6["wep_experiments"])
    min_qpu_sigma = min(c2["ibm_mar_sig_min"], c2["ibm_fez_sig_min"])
    n_v42 = sum(1 for r in pf if r["version"] in {"4.2.0-B4", "4.3.0-B4", "4.4.0-B4"})

    g1 = gs["p1_uv_regulator_hierarchy"]
    g2 = gs["p2_qft_scattering_optical_1l_wep"]
    g3 = gs["p3_closure_IIISE_echo_cavity"]
    g4 = gs["p4_ec1_7bounds_xenonnt_trl"]
    g5 = gs["p5_buchert_wiltshire_desi"]
    g6 = gs["p6_two_mode_vfp_6peak_cmb"]
    g7 = gs["p7_balaban_tomboulis_and_timeless_bell"]
    g8 = gs["p8_vortex_hopfion_a4_3way"]

    macros = {
        # Portfolio totals (9; self-count filled right below)
        "MonoPapersCount": f"{len(pf)}",
        "MonoTotalVolumes": f"{len(pf) + 1}",
        "MonoVfourtwoCount": f"{n_v42}",
        "MonoTotalMacrosSub": f"{total_macros_sub:,}".replace(",", "{,}"),
        "MonoTotalEnPagesSub": f"{total_en_pages_sub}",
        "MonoTotalRuPagesSub": f"{total_ru_pages_sub}",
        "MonoAssertionsCount": f"{n_assertions}",
        "MonoPzeroMacros": "",
        "MonoTotalMacrosAll": "",
        # Chapter 1 core + UV-Regulator Hierarchy & Scattering (14)
        "MonoNG": f"{int(round(c1['N_G']))}",
        "MonoSmin": _fmt_sci_tex(c1["s_min_m2"], 3),
        "MonoMuv": _fmt_sci_tex(c1["M_UV_GeV"], 3),
        "MonoMuFloor": _fmt_sci_tex(g1["mu_floor_p01_GeV"], 3),
        "MonoShieldMargin": f"{g1['shielding_margin_p01']:.3f}",
        "MonoHbarErr": _fmt_sci_tex(g1["hbar_rel_closure_err_p01"], 2),
        "MonoRzeroLen": _fmt_sci_tex(g1["r0_m"], 3),
        "MonoMollerLhc": _fmt_sci_tex(g2["moller_LHC_14TeV_rel_dev"], 2),
        "MonoOptFakeonRes": _fmt_sci_tex(g2["optical_max_fakeon_heavy_residual"], 2),
        "MonoTauAcausal": f"{c1['tau_acausal_tP']:.3f}",
        "MonoIgsTighterPct": f"{c1['I_GS_tighter_vs_E2_pct']:.1f}",
        "MonoSlwMin": _fmt_sci_tex(c1["S_tau_min_LW2_w1"], 2),
        "MonoTwoLoopErr": _fmt_sci_tex(c1["two_loop_optical_rel_err"], 2),
        "MonoOmegaLamBare": f"{int(round(c1['bare_Omega_Lambda']))}",
        # Chapter 2 core + Balaban-Tomboulis Crossover (17)
        "MonoTwoSqrtPi": f"{c2['two_sqrt_pi']:.4f}",
        "MonoDeltaGlueSom": f"{c2['Delta_0pp_sommer_GeV']:.3f}",
        "MonoChenPull": f"{c2['Chen2006_pull']:+.2f}",
        "MonoBtMkSteps": f"{g7['N_MK_decimations']:.1f}",
        "MonoBtFvort": _fmt_sci_tex(g7["F_vortex_at_1p5fm"], 2),
        "MonoBtCvPeak": f"{g7['CV_peak_p02']:.2f}",
        "MonoBtNsRmsPct": f"{g7['NeccoSommer_RMS_pct_p02']:.2f}",
        "MonoVorFourMax": f"{c2['voronoi_4d_scan'][-1]['gain']:.1f}",
        "MonoVorThreeMax": f"{c2['voronoi_3d_scan'][-1]['gain']:.1f}",
        "MonoNgPlanarGeV": f"{g7['ng_planar_GeV']:.3f}",
        "MonoNgCasimirGeV": f"{g7['ng_casimir_GeV']:.3f}",
        "MonoNgRadFm": f"{g7['ng_R_rms_fm']:.4f}",
        "MonoGluonFracPct": f"{c2['nucleon_frac_QCD_pct']:.2f}",
        "MonoNucChiralMeV": f"{g7['p22_M_N_chiral_MeV']:.2f}",
        "MonoNucGsRg": f"{g7['p22_g_S_RG_2GeV']:.4f}",
        "MonoNucGsPull": f"{g7['p22_g_S_pull_sigma']:+.2f}",
        "MonoNucGaLo": f"{g7['p22_g_A_band'][0]:.2f}",
        "MonoNucGaHi": f"{g7['p22_g_A_band'][1]:.2f}",
        "MonoNucMuPLo": f"{g7['p22_mu_p_lo_muN']:+.3f}",
        "MonoNucMuPHi": f"{g7['p22_mu_p_hi_muN']:+.3f}",
        "MonoNucRnSqFoldy": f"{g7['p22_rn_sq_Foldy_fm2']:.4f}",
        "MonoNucRnSqPull": f"{g7['p22_rn_sq_pull_sigma']:+.1f}",
        "MonoNucChiralExLo": f"{g7['p22_chiral_excess_pct'][0]:+.1f}",
        "MonoNucChiralExHi": f"{g7['p22_chiral_excess_pct'][1]:+.1f}",
        "MonoNgAdjRatio": f"{g7['ng_adj_ratio']:.3f}",
        "MonoNgAdjDiffPct": f"{g7['ng_adj_diff_pct']:+.1f}",
        "MonoNgLatAtRes": f"{g7['ng_lat_at_res_GeV']:.3f}",
        "MonoNsMmax": f"{c2['ns_UPD_Mmax_solar']:.3f}",
        "MonoNsLam": f"{c2['ns_UPD_Lambda1p4']:.1f}",
        "MonoIbmShots": f"{c2['ibm_total_raw_shots']:,}".replace(",", "{,}"),
        "MonoIbmCircuits": f"{c2['ibm_total_circuits']}",
        "MonoIbmGapSigmaMin": f"{min_qpu_sigma:.1f}",
        "MonoIbmGhostSigma": f"{c2['ibm_ghost_sigma']:.1f}",
        "MonoIbmRrSom": f"{c2['ibm_rr_sommer_GeV']:.3f}",
        # Chapter 3 core + Two-Mode VFP + Buchert-Wiltshire + P16/P17/P18 (41)
        "MonoHzero": f"{c3['H0_kms_Mpc']:.3f}",
        "MonoAzero": _fmt_sci_tex(c3["a0_m_s2"], 4),
        "MonoSparcRms": f"{c3['sparc_rms_ModelF_dex']:.4f}",
        "MonoSparcDcMax": f"{c3['mw_max_dc_120kpc_pct']:.3f}",
        "MonoVfpCsZero": f"{g6['cs0_p08_kms']:.0f}",
        "MonoTidalRscr": f"{g6['R_scr_kAU']:.2f}",
        "MonoBulletCsOne": f"{g6['bullet_cs1_kms']:.1f}",
        "MonoBulletKappa": f"{c3['bullet_kappa_total_c2']:.3f}",
        "MonoBulletPull": f"{c3['bullet_pull_c2']:+.2f}",
        "MonoNoetherErr": _fmt_sci_tex(g6["noether_rel_err"], 2),
        "MonoMisteleChiSq": f"{g6['mistele_chi2_1h2h']:.2f}",
        "MonoClusterTwoDDelta": f"{g6['coma_fornax_2d_dchi2']:+.1f}",
        "MonoVfpCsSq": _fmt_sci_tex(g6["cs2_over_c2_CMB"], 2),
        "MonoVfpOmegaRatio": f"{g6['Omega1_over_Omegab_input']:.3f}",
        "MonoCmbHthreeTwo": f"{g6['cmb_5ode_H3_over_H2']:.3f}",
        "MonoCassiniUnscr": f"{c3['cassini_Q2_z_unscreened']:+.2f}",
        "MonoCassiniScr": f"{c3['cassini_Q2_z_screened']:+.2f}",
        "MonoBulletDeficit": f"{c3['bullet_deficit_factor']:.2f}",
        "MonoCmbRmsTt": f"{c3['cmb_rms_TT_pct']:.2f}",
        "MonoCmbPhiRatio": _fmt_sci_tex(c3["cmb_Phi_chi_over_PhiN"], 2),
        "MonoJwstPred": f"{c3['jwst_z14p2_log10Phi_pred']:.2f}",
        "MonoKbcHlocal": f"{c3['kbc_H0_local_pred']:.2f}",
        "MonoSeightWl": f"{c3['s8_WL_ModelF']:.3f}",
        "MonoModeTwoWz": f"{c3['mode2_w2_z0']:.4f}",
        "MonoNecMargin": f"{c3['mode2_NEC_min']:.4f}",
        "MonoBwChiSq": f"{g5['Opt_chi2_DESI_13']:.2f}",
        "MonoLcdmChiSq": f"{g5['LCDM_chi2_DESI_13']:.2f}",
        "MonoBwDeltaChi": f"{g5['Opt_Delta_chi2_vs_LCDM']:.2f}",
        "MonoBwWzero": f"{g5['Opt_w0']:.3f}",
        "MonoBwZpk": f"{g5['Opt_z_pk']:.3f}",
        "MonoBwCmbPull": f"{g5['Opt_pull_100theta_sigma']:+.2f}",
        "MonoModeTwoFixThetaSig": f"{g5['Mode2_fix_pull_100theta_sigma']:+.2f}",
        "MonoModeTwoLockDesi": f"{g5['Mode2_lock_chi2_DESI_13']:.2f}",
        "MonoPanDesiChi": f"{g5['Pan12_chi2_DESI_13']:.2f}",
        "MonoSeifDesiChi": f"{g5['Seifert_chi2_DESI_13']:.2f}",
        "MonoSeifDeltaChi": f"{g5['Seifert_Delta_chi2_vs_LCDM']:.2f}",
        "MonoWiltDesiChi": f"{g5['Wiltshire_chi2_DESI_13']:.2f}",
        "MonoWiltDeltaChi": f"{g5['Wiltshire_Delta_chi2_vs_LCDM']:.2f}",
        "MonoFirasMuVfp": _fmt_sci_tex(g6["firas_mu_VFP_max"], 2),
        "MonoFirasChiSq": f"{g6['firas_chi2_raw43']:.2f}",
        "MonoPlockSeight": f"{g6['s8_WL_PlanckLocked']:.4f}",
        "MonoPlockSparcRms": f"{g6['sparc_planck18_rms_dex']:.4f}",
        "MonoInfNs": f"{c3['inf_ns_N55']:.5f}",
        "MonoInfR": f"{c3['inf_r_N55']:.5f}",
        "MonoBbnDeltaG": _fmt_sci_tex(c3["bbn_abs_dG_over_G"], 2),
        "MonoInfXiLo": f"{bs['p16_inflation']['mech16B_xi_at_1e6']:.1f}",
        "MonoInfXiHi": f"{bs['p16_inflation']['mech16B_xi_at_1e4']:.1f}",
        "MonoInfLamUnitLo": f"{int(round(bs['p16_inflation']['mech16B_LamU_over_H_at_1e4']))}",
        "MonoInfLamUnitHi": f"{int(round(bs['p16_inflation']['mech16B_LamU_over_H_at_1e6'])):,}".replace(",", "{,}"),
        "MonoPbhWallShort": _fmt_sci_tex(bs["p17_pbh_sgwb"]["mech17A_T155_shortfall_vs_QCD"], 2),
        "MonoPbhPtLo": _fmt_sci_tex(bs["p17_pbh_sgwb"]["mech17B_a0p5_Omega_sw_h2"], 2),
        "MonoPbhPtHi": _fmt_sci_tex(bs["p17_pbh_sgwb"]["mech17B_a1p0_Omega_sw_h2"], 2),
        "MonoBbnBnineShort": f"{int(round(bs['p18_bbn_lithium']['mech18A_shortfall']))}",
        "MonoBbnKornPull": f"{bs['p18_bbn_lithium']['mech18C_pull_sigma']:+.2f}",
        # Chapter 4 core + Closure III-SE & Echo Cavity (8)
        "MonoBhMcrit": f"{c4['M_crit_over_MP']:.4f}",
        "MonoBhEchoGw": f"{c4['echo_gw150914_dt_det_s']:.3f}",
        "MonoBhKappaMinus": _fmt_sci_tex(g3["p04_kappa_minus"], 2),
        "MonoBhMoverRzero": f"{g3['p04_M_over_r0']:,.1f}".replace(",", "{,}"),
        "MonoBhRhoUnb": _fmt_sci_tex(g3["cauchy_rho_unbounded_v25"], 2),
        "MonoBhTmaxGut": _fmt_sci_tex(g3["Closure_IIIS_kB_Tmax_GeV"], 3),
        "MonoBhEhtShift": _fmt_sci_tex(g3["EHT_SgrA_delta_b_over_b"], 2),
        "MonoBhExpNec": f"{g3['exp_throat_nec']:.3f}",
        # Chapter 5 core + Boundary Closures + Vortex/Hopfion/A4/4-Way (26)
        "MonoHiggsMuInst": f"{c5['log10_mu_inst_GeV']:.2f}",
        "MonoHiggsTauEw": f"{c5['log10_tau_EW_over_t0']:.1f}",
        "MonoHiggsCveltMuv": f"{bs['p23_higgs_hierarchy']['C_Velt_at_MUV']:.4f}",
        "MonoHiggsCveltSupp": f"{bs['p23_higgs_hierarchy']['C_Velt_suppression']:.1f}",
        "MonoHiggsMtMpp": f"{bs['p23_higgs_hierarchy']['mech23B_mt_MPP_GeV']:.2f}",
        "MonoHiggsTwoLoopRes": _fmt_sci_tex(bs["p23_higgs_hierarchy"]["honest_2loop_residual_GeV"], 2),
        "MonoFlavDrXi": f"{g8['Delta_r_over_xi']:.4f}",
        "MonoFlavLamC": f"{g8['lambda_C_p23']:.5f}",
        "MonoFlavKoideQ": f"{g8['Q_leptons_pole']:.6f}",
        "MonoFlavCkmMax": f"{g8['CKM_max_abs_pull_sigma']:.2f}",
        "MonoPmnsJlep": f"{g8['A4_PMNS_J_lep']:.4f}",
        "MonoThreeWaySpan": f"{g8['three_way_span_decades']:.2f}",
        "MonoCpNbJcp": _fmt_sci_tex(bs["p24_strong_cp"]["J_CP"], 3),
        "MonoCpNbTwoLoop": _fmt_sci_tex(bs["p24_strong_cp"]["Delta_theta_2L_y1e2"], 2),
        "MonoCpNbEtaMax": _fmt_sci_tex(bs["p24_strong_cp"]["quality_eta_max_GeV"], 2),
        "MonoBaryoTfo": f"{c5['baryo_T_fo_GeV']:.2f}",
        "MonoBaryoWallLo": _fmt_sci_tex(bs["p25_baryogenesis"]["mech25A_grad_lo"], 2),
        "MonoBaryoWallHi": _fmt_sci_tex(bs["p25_baryogenesis"]["mech25A_grad_hi"], 2),
        "MonoBaryoMone": _fmt_sci_tex(bs["p25_baryogenesis"]["mech25B_M1_bench_GeV"], 2),
        "MonoBaryoSinPhi": f"{bs['p25_baryogenesis']['mech25B_sin_phi_CP']:.3f}",
        "MonoNuSumNo": f"{c5['nu_Sum_NO_min_eV']:.4f}",
        "MonoNuUvNoGo": f"{bs['p26_neutrino_scales']['mech26C_UV_no_go_ueV']:.3f}",
        "MonoNuYthree": f"{bs['p26_neutrino_scales']['mech26B_y_nu3']:.3f}",
        "MonoNuIrSum": f"{bs['p26_neutrino_scales']['mech26A_Sum_meV']:.2f}",
        "MonoNuEuclidSig": f"{bs['p26_neutrino_scales']['mech26A_Euclid_sigma']:.2f}",
        "MonoMuonDelta": _fmt_sci_tex(c5["muon_Delta_a_LW2"], 2),
        # Chapter 6 core + XENONnT, Legacy Erratum, TRL & Two-Boundary Bell (11)
        "MonoEcOsSnr": f"{c6['ec1_Os192_SNR']:.1f}",
        "MonoEcPbSnr": f"{c6['ec1_Pb208_SNR']:.1f}",
        "MonoEcMcSigma": f"{c6['ec1_mc_sigma']:.1f}",
        "MonoXenonMarkov": _fmt_sci_tex(g4["xenonnt_markov_excess"], 2),
        "MonoXenonColor": _fmt_sci_tex(g4["xenonnt_lorentzian_margin"], 2),
        "MonoLegacyRnm": f"{g4['legacy_R_nm']:.1f}",
        "MonoLegacyTau": f"{int(round(g4['legacy_tau_uniform_sphere_s'])):,}".replace(",", "{,}"),
        "MonoTrlGapDec": f"{g4['mass_gap_decades_Os_vs_Arndt']:.1f}",
        "MonoWepMaxPull": f"{max_wep_pull:.2f}",
        "MonoBmvRatio": f"{c6['bmv_ratio_Gamma_over_Omega']:.2f}",
        "MonoBellTwoNoSig": _fmt_sci_tex(g7["bell_2b_no_sig_Alice"], 2),
    }

    n_p00 = len(macros)
    macros["MonoPzeroMacros"] = f"{n_p00}"
    macros["MonoTotalMacrosAll"] = f"{total_macros_sub + n_p00:,}".replace(",", "{,}")

    for k in macros:
        if not re.fullmatch(r"[A-Za-z]+", k):
            raise ValueError(f"Non-alphabetical macro name: {k}")
    return macros


def _write_macros_tex(path: Path, macros: dict[str, str]) -> None:
    lines = [
        "% Auto-generated by verify_p00_core_monograph.py (v5.4.0-B4) -- DO NOT EDIT BY HAND",
        f"% Total purely alphabetical macros: {len(macros)}",
    ]
    for name, val in macros.items():
        lines.append(f"\\newcommand{{\\{name}}}{{{val}}}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _make_figure(snap: dict, out_png: Path) -> None:
    """Create a 300-dpi 4-panel executive synthesis figure for v5.4.0-B4 with zero overlap."""
    c1 = snap["ch1_foundations"]
    c2 = snap["ch2_gauge_qcd_ibm"]
    c3 = snap["ch3_cosmology_modelf"]
    c5 = snap["ch5_sm_particle"]
    c6 = snap["ch6_experimental"]
    bs = snap["boundary_states_7"]
    gs = snap["grand_synthesis_v42"]
    g1 = gs["p1_uv_regulator_hierarchy"]
    g3 = gs["p3_closure_IIISE_echo_cavity"]
    g4 = gs["p4_ec1_7bounds_xenonnt_trl"]
    g5 = gs["p5_buchert_wiltshire_desi"]
    g6 = gs["p6_two_mode_vfp_6peak_cmb"]
    g7 = gs["p7_balaban_tomboulis_and_timeless_bell"]
    g8 = gs["p8_vortex_hopfion_a4_3way"]

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 8.8,
        "axes.titlesize": 9.8,
        "axes.titleweight": "bold",
        "axes.labelsize": 8.9,
        "xtick.labelsize": 8.1,
        "ytick.labelsize": 7.8,
        "legend.fontsize": 7.4,
        "axes.edgecolor": "#334155",
        "axes.linewidth": 0.9,
    })

    fig, axes = plt.subplots(2, 2, figsize=(15.6, 11.2), dpi=300)
    fig.patch.set_facecolor("white")
    fig.suptitle(
        "Unified Phase Dynamics (Branch 4, v5.4.0-B4): Grand Synthesis & Raw-Data Audit (P01-P29, 27/27 PASS)",
        fontsize=12.6,
        fontweight="bold",
        color="#0F172A",
        y=0.970,
    )
    fig.subplots_adjust(left=0.165, right=0.980, top=0.908, bottom=0.068, wspace=0.37, hspace=0.34)

    # ------------------------------------------------------------------
    # Panel (a): 62-Decade Ladder, UV Shielding (8*sqrt(3)) & 3-Way Window
    # ------------------------------------------------------------------
    ax = axes[0, 0]
    h0_eV = (HBAR * (c3["H0_kms_Mpc"] * 1000.0 / MPC_M)) / (GEV_J * 1e-9)
    a0_eV = h0_eV / (2.0 * math.pi)
    scales = [
        (r"$a_0 / c = H_0/(2\pi)$ (P08)",            math.log10(a0_eV * 1e-9),                              "#0284C7"),
        (r"IR Anchor $\rho_2^{1/4}$ (P15/26A)",      math.log10(bs["p26_neutrino_scales"]["mech26A_rho2_meV"] * 1e-12), "#0284C7"),
        (r"Neutrino $\sum m_\nu$ (P26A)",            math.log10(bs["p26_neutrino_scales"]["mech26A_Sum_meV"] * 1e-12),  "#0284C7"),
        (r"$\sqrt{\sigma}$ Sommer (P02/P20)",        math.log10(c2["sqrt_sigma_sommer_MeV"] * 1e-3),       "#059669"),
        (r"$0^{++}$ Glueball $\Delta$ (P02/P29)",    math.log10(c2["Delta_0pp_sommer_GeV"]),               "#059669"),
        (r"EW Scale $v_{\mathrm{EW}}$ (P23)",        math.log10(c5["v_EW_GeV"]),                           "#7C3AED"),
        (r"NB $M_{\mathrm{NB}}$ (P24)",              g8["three_way_log10_M_NB"],                           "#9333EA"),
        (r"Higgs $\mu_{\mathrm{inst}}$ (P23)",       g8["three_way_log10_mu_inst"],                        "#9333EA"),
        (r"Lepto. $M_1$ (P25B/P26B)",                g8["three_way_log10_M1"],                             "#9333EA"),
        (r"Scalaron $M_{\mathrm{inf}}=M_3$ (P16B)",  math.log10(bs["p16_inflation"]["M_sr_N55_GeV"]),       "#0284C7"),
        (r"BH Peak $k_B T_{\max}$ (P04)",            math.log10(g3["Closure_IIIS_kB_Tmax_GeV"]),            "#B45309"),
        (r"Floor $\mu_{\mathrm{floor}}=M_P/2$ (P01)", math.log10(g1["mu_floor_p01_GeV"]),                   "#EA580C"),
        (r"Fakeon $M_{\mathrm{UV}}=\sqrt{48}M_P$",   math.log10(c1["M_UV_GeV"]),                           "#DC2626"),
    ]
    y_pos = np.arange(len(scales))
    vals = [s[1] for s in scales]
    cols = [s[2] for s in scales]
    labels = [s[0] for s in scales]

    # Highlight 3-way intermediate convergence band (10^10.0 to 10^11.40 GeV)
    ax.axvspan(g8["three_way_log10_M_NB"], g8["three_way_log10_M1"], color="#EDE9FE", alpha=0.85, zorder=0)
    # Highlight UV shielding margin band (mu_floor to M_UV)
    ax.axvspan(math.log10(g1["mu_floor_p01_GeV"]), math.log10(c1["M_UV_GeV"]), color="#FEE2E2", alpha=0.70, zorder=0)
    ax.axvline(0.0, color="#94A3B8", linestyle=":", linewidth=0.9, zorder=1)

    ax.hlines(y_pos, -45.0, vals, color=cols, linewidth=2.0, alpha=0.85, zorder=2)
    ax.scatter(vals, y_pos, color=cols, s=38, edgecolor="white", linewidth=0.7, zorder=3)
    for yp, xv in zip(y_pos, vals):
        ax.text(xv + 1.2, yp, f"{xv:+.1f}", va="center", ha="left", fontsize=7.0, color="#1E293B", fontweight="bold")

    ax.text(
        29.2, 0.20,
        rf"UV Shielding: $M_{{\mathrm{{UV}}}}/\mu_{{\mathrm{{floor}}}} = 8\sqrt{{3}} = {g1['shielding_margin_p01']:.2f}$" "\n"
        rf"3-Way Window: $10^{{{g8['three_way_log10_M_NB']:.1f}}}$--$10^{{{g8['three_way_log10_M1']:.2f}}}$ GeV ({g8['three_way_span_decades']:.2f} dec.)" "\n"
        "  P24 $M_{\\mathrm{NB}}$, P23 $\\mu_{\\mathrm{inst}}$, P25B $M_1$\n"
        rf"P08/10/11 VFP: $c_{{s0}}={g6['cs0_p08_kms']:.0f}$ km/s, $R_{{\mathrm{{scr}}}}={g6['R_scr_kAU']:.2f}$ kAU",
        fontsize=6.6, color="#3B0764", va="bottom", ha="right",
        bbox=dict(boxstyle="round,pad=0.34", facecolor="#FAF5FF", edgecolor="#C4B5FD", alpha=0.96),
    )

    ax.set_yticks(y_pos)
    ax.set_yticklabels(labels, fontsize=7.1)
    ax.set_xlim(-45.0, 30.5)
    ax.set_xlabel(r"$\log_{10}(\mathrm{Energy\ Scale}\ /\ \mathrm{GeV})$")
    ax.set_title(r"(a) 62-Decade Ladder, UV Shielding ($8\sqrt{3}$) & 3-Way Convergence")
    ax.grid(axis="x", linestyle="--", alpha=0.35)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    # ------------------------------------------------------------------
    # Panel (b): Cross-Domain Empirical Alignment (14 Benchmarks <= 1.0 sigma)
    # ------------------------------------------------------------------
    ax = axes[0, 1]
    jwst_pull = (c3["jwst_z14p2_log10Phi_pred"] - c3["jwst_Donnan24_log10Phi_obs"]) / c3["jwst_Donnan24_err_plus"]
    kbc_pull = (c3["kbc_H0_local_pred"] - c3["kbc_SH0ES_obs"]) / c3["kbc_SH0ES_err"]
    s8_pull = (c3["s8_WL_ModelF"] - c3["s8_DES_Y3_obs"]) / c3["s8_DES_Y3_err"]

    pulls = [
        ("Glueball 0++ vs Chen+06 (P02)",     c2["Chen2006_pull"],                     "#059669"),
        ("IBM fez RR vs Chen+06 (P29)",       c2["ibm_rr_chen_pull"],                  "#059669"),
        ("2-Loop RG sqrt(sigma)/Lam (P20)",   c2["rg_pull"],                           "#059669"),
        ("MICROSCOPE Ti-Pt WEP (P07)",        c6["wep_experiments"][0]["pull_sigma"],  "#DC2626"),
        ("Stanford 85/87Rb WEP (P07)",        c6["wep_experiments"][2]["pull_sigma"],  "#DC2626"),
        ("LLR Earth-Moon SEP (P07)",          c6["wep_experiments"][3]["pull_sigma"],  "#DC2626"),
        ("Cassini Q2 (Tidal Scr., P09)",      c3["cassini_Q2_z_screened"],             "#0284C7"),
        ("Bullet 100 kpc BCG (P10)",          c3["bullet_pull_c2"],                    "#0284C7"),
        ("JWST z=14.2 Donnan+24 (P12)",       jwst_pull,                               "#0284C7"),
        ("KBC Local H0 vs SH0ES (P13)",       kbc_pull,                                "#0284C7"),
        ("S8 Shear vs DES Y3 (P14)",          s8_pull,                                 "#0284C7"),
        ("Ext. BW CMB 100theta* (P15)",       g5["Opt_pull_100theta_sigma"],           "#0284C7"),
        ("BBN 7Li NGC 6397 Korn+06 (P18C)",   bs["p18_bbn_lithium"]["mech18C_pull_sigma"], "#0284C7"),
        ("Muon g-2 FNAL25/WP25 (P27)",        c5["muon_pull_2025_WP25"],               "#7C3AED"),
    ]
    yp = np.arange(len(pulls))
    pvals = [p[1] for p in pulls]
    pcols = [p[2] for p in pulls]
    plabs = [p[0] for p in pulls]

    ax.axvspan(-1.0, 1.0, color="#DCFCE7", alpha=0.75, zorder=0, label=r"$\pm 1\sigma$")
    ax.axvspan(-2.0, -1.0, color="#FEF9C3", alpha=0.65, zorder=0)
    ax.axvspan(1.0, 2.0, color="#FEF9C3", alpha=0.65, zorder=0, label=r"$\pm 2\sigma$")
    ax.axvline(0.0, color="#475569", linestyle="-", linewidth=0.9, zorder=1)
    ax.scatter(pvals, yp, color=pcols, s=40, edgecolor="white", linewidth=0.7, zorder=3)
    for i, pv in enumerate(pvals):
        ha = "left" if pv >= 0 else "right"
        dx = 0.13 if pv >= 0 else -0.13
        ax.text(pv + dx, i, f"{pv:+.2f}", va="center", ha=ha, fontsize=7.0, color="#1E293B", fontweight="bold")

    cass_idx = 6
    ax.annotate(
        f"Unscr. {c3['cassini_Q2_z_unscreened']:+.2f}$\\sigma$",
        xy=(2.42, cass_idx),
        xytext=(1.15, cass_idx),
        va="center",
        fontsize=6.9,
        color="#B91C1C",
        fontweight="bold",
        arrowprops=dict(arrowstyle="->", color="#B91C1C", lw=1.1),
    )

    ax.text(
        -2.42, 13.35,
        f"DESI 13x13 cov (P15, ext. 1p BW):\n"
        rf"$\chi^2={g5['Opt_chi2_DESI_13']:.2f}$ vs $\Lambda$CDM {g5['LCDM_chi2_DESI_13']:.2f} ($\Delta\chi^2={g5['Opt_Delta_chi2_vs_LCDM']:.2f}$)" "\n"
        rf"Closure III-SE (P04/05): $\kappa_-={_fmt_sci_tex(g3['p04_kappa_minus'], 2)}$" "\n"
        rf"$A_4$-PMNS $\leq 0.00\sigma$ | CKM $\leq {g8['CKM_max_abs_pull_sigma']:.2f}\sigma$",
        fontsize=6.4, color="#0F172A", va="top", ha="left",
        bbox=dict(boxstyle="round,pad=0.30", facecolor="#F0F9FF", edgecolor="#7DD3FC", alpha=0.95),
    )

    ax.set_yticks(yp)
    ax.set_yticklabels(plabs, fontsize=7.1)
    ax.set_xlim(-2.50, 2.50)
    ax.set_ylim(-0.7, 13.8)
    ax.set_xlabel(r"Empirical Residual Pull $(\mathrm{Model} - \mathrm{Obs})/\sigma$")
    ax.set_title("(b) Cross-Domain Empirical Alignment (All 14 Within 1.4 sigma)")
    ax.legend(loc="lower right", frameon=True, framealpha=0.93)
    ax.grid(axis="x", linestyle="--", alpha=0.35)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    # ------------------------------------------------------------------
    # Panel (c): Live 156-Qubit IBM Heron r2 + Voronoi & Balaban-Tomboulis
    # ------------------------------------------------------------------
    ax = axes[1, 0]
    g2_mar = np.array([r["g2"] for r in c2["ibm_mar_sweep"]])
    ed_mar = np.array([r["Delta_ED"] for r in c2["ibm_mar_sweep"]])
    qpu_mar = np.array([r["Delta_qpu"] for r in c2["ibm_mar_sweep"]])
    err_mar = np.array([r["Delta_err"] for r in c2["ibm_mar_sweep"]])

    g2_fez = np.array([r["g2"] for r in c2["ibm_fez_sweep"]])
    ed_fez = np.array([r["Delta_ED"] for r in c2["ibm_fez_sweep"]])
    qpu_fez = np.array([r["Delta_qpu"] for r in c2["ibm_fez_sweep"]])
    err_fez = np.array([r["Delta_err"] for r in c2["ibm_fez_sweep"]])

    ax.plot(g2_mar, ed_mar, "-", color="#1D4ED8", lw=1.8, label="3p Open Chain ED (8x8)")
    ax.errorbar(
        g2_mar, qpu_mar, yerr=err_mar, fmt="o", color="#1D4ED8",
        markersize=5.2, capsize=3.0, lw=1.2, label="ibm_marrakesh Raw QPU (135,168 shots)"
    )
    ax.plot(g2_fez, ed_fez, "--", color="#059669", lw=1.8, label="4p Closed Ring ED (16x16)")
    ax.errorbar(
        g2_fez, qpu_fez, yerr=err_fez, fmt="s", color="#059669",
        markersize=5.0, capsize=3.0, lw=1.2, label="ibm_fez Raw QPU (151,552 shots)"
    )
    ax.set_xlim(0.90, 2.60)
    ax.set_ylim(0.36, 2.25)
    ax.set_xlabel(r"Gauge Coupling $g^2$")
    ax.set_ylabel(r"Lattice Spectral Mass Gap $\Delta(g^2)$")
    ax.set_title("(c) IBM Heron r2 (P29), Voronoi (P20/21) & Balaban-Tomboulis (P02)")
    ax.legend(loc="upper left", frameon=True, framealpha=0.94, fontsize=7.0, ncol=1)
    ax.grid(True, linestyle="--", alpha=0.35)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    ax.text(
        0.025, 0.035,
        f"IBM: {c2['ibm_total_circuits']} circ., {c2['ibm_total_raw_shots']:,} shots\n"
        f"Gaps {min(c2['ibm_mar_sig_min'], c2['ibm_fez_sig_min']):.1f}--{max(c2['ibm_mar_sig_max'], c2['ibm_fez_sig_max']):.1f}$\\sigma$ | Ghost {c2['ibm_ghost_sigma']:.1f}$\\sigma$\n"
        f"BT (P02/20): {g7['N_MK_decimations']:.1f} MK, $C_V={g7['CV_peak_p02']:.2f}$\n"
        f"NS RMS {g7['NeccoSommer_RMS_pct_p02']:.2f}% | RR {c2['ibm_rr_sommer_GeV']:.3f} GeV",
        transform=ax.transAxes, ha="left", va="bottom", fontsize=6.4, color="#1E293B",
        bbox=dict(boxstyle="round,pad=0.30", facecolor="#F8FAFC", edgecolor="#94A3B8", alpha=0.95),
    )

    ax_in = ax.inset_axes([0.58, 0.16, 0.39, 0.25])
    pa_v = np.array([r["pa"] for r in c2["voronoi_4d_scan"]])
    g4d = np.array([r["gain"] for r in c2["voronoi_4d_scan"]])
    g3d = np.array([r["gain"] for r in c2["voronoi_3d_scan"]])
    ax_in.plot(pa_v, g4d, "o-", color="#7C3AED", lw=1.4, markersize=3.6, label="4D SO(4) (71x)")
    ax_in.plot(pa_v, g3d, "s--", color="#D97706", lw=1.4, markersize=3.6, label="3D SO(3) (111x)")
    ax_in.set_xlabel(r"$pa$", fontsize=6.8, labelpad=1.0)
    ax_in.set_ylabel(r"Gain ($\times$)", fontsize=6.8, labelpad=1.0)
    ax_in.set_ylim(-5.0, 125.0)
    ax_in.tick_params(labelsize=6.4)
    ax_in.set_title("Voronoi Isotropy Gain", fontsize=7.0, fontweight="bold", pad=2.0)
    ax_in.legend(loc="upper left", fontsize=5.9, frameon=True, handlelength=1.3, borderpad=0.22)
    ax_in.grid(True, linestyle=":", alpha=0.4)

    # ------------------------------------------------------------------
    # Panel (d): Tier-1 Cosmology vs Tier-2 EC1 Meissner Fork & 27/27 Audit
    # ------------------------------------------------------------------
    ax = axes[1, 1]
    pts = c6["ec1_three_point_Os"]
    r_pts = np.array([p["R_nm"] for p in pts])
    gdp_pts = np.array([p["Gamma_DP"] for p in pts])
    genv_pts = np.array([p["Gamma_env"] for p in pts])

    r_grid = np.geomspace(220.0, 760.0, 200)
    r_ref = c6["ec1_Os192_R_nm"]
    gdp_curve = c6["ec1_Os192_Gamma_DP"] * (r_grid / r_ref) ** c6["ec1_slope_DP"]
    genv_curve = c6["ec1_Os192_Gamma_env"] * (r_grid / r_ref) ** c6["ec1_slope_env"]

    ax.loglog(r_grid, gdp_curve, "-", color="#DC2626", lw=2.0,
              label=rf"Channel III $\Gamma_{{\mathrm{{DP}}}} \propto R^{{{c6['ec1_slope_DP']:.3f}}}$ ($^{{192}}\mathrm{{Os}}$)")
    ax.loglog(r_grid, genv_curve, "--", color="#1E40AF", lw=1.8,
              label=rf"21-Ch. Env. $\Gamma_{{\mathrm{{env}}}} \propto R^{{{c6['ec1_slope_env']:.3f}}}$ (10 mK, $10^{{-16}}$ mbar)")
    ax.fill_between(r_grid, genv_curve, gdp_curve, color="#FEE2E2", alpha=0.35)
    ax.loglog(r_pts, gdp_pts, "o", color="#DC2626", markersize=6.0, markeredgecolor="white", zorder=4)
    ax.loglog(r_pts, genv_pts, "s", color="#1E40AF", markersize=5.4, markeredgecolor="white", zorder=4)

    ax.loglog([c6["ec1_Pb208_R_nm"]], [c6["ec1_Pb208_Gamma_DP"]], "D", color="#059669",
              markersize=6.0, markeredgecolor="white", zorder=5,
              label=rf"$^{{208}}\mathrm{{Pb}}$ ($R={c6['ec1_Pb208_R_nm']:.0f}$ nm, SNR={c6['ec1_Pb208_SNR']:.1f}:1)")

    ax.annotate(
        "", xy=(r_ref, c6["ec1_Os192_Gamma_DP"] * 0.88),
        xytext=(r_ref, c6["ec1_Os192_Gamma_env"] * 1.15),
        arrowprops=dict(arrowstyle="<->", color="#0F172A", lw=1.3),
    )
    ax.text(
        r_ref * 0.94, 8.0,
        f"SNR = {c6['ec1_Os192_SNR']:.1f}:1\n1000-shot MC: {c6['ec1_mc_sigma']:.1f}$\\sigma$",
        ha="right", va="center", fontsize=7.3, fontweight="bold", color="#0F172A",
        bbox=dict(boxstyle="round,pad=0.28", facecolor="white", edgecolor="#CBD5E1", alpha=0.94),
    )

    ax.text(
        0.975, 0.04,
        f"7/7 Bounds PASS (XENONnT: $2.18\\times 10^{{14}}\\times$ colored, $r_{{\\mathrm{{loc}}}}={c6['ec1_r_loc_fm']:.0f}$ fm)\n"
        f"Tier-1 (2026-30): DESI ($\\Delta\\chi^2={g5['Opt_Delta_chi2_vs_LCDM']:.2f}$ ext.1p), Euclid, Gaia DR4, JWST\n"
        f"Tier-2 (Lab Fork): EC1 / BMV ($\\Gamma/\\Omega={c6['bmv_ratio_Gamma_over_Omega']:.2f}$, {g4['mass_gap_decades_Os_vs_Arndt']:.1f} dec. > Arndt)\n"
        f"1-Loop WEP $<10^{{-16}}$ | 2-Bdry Bell $v\\leq c_0$ | 27/27 Assertions PASS",
        transform=ax.transAxes, ha="right", va="bottom", fontsize=6.5, color="#1E293B",
        bbox=dict(boxstyle="round,pad=0.32", facecolor="#F8FAFC", edgecolor="#94A3B8", alpha=0.96),
    )

    ax.set_xlim(220.0, 760.0)
    ax.set_ylim(0.008, 1800.0)
    ax.set_xticks([250, 300, 400, 500, 600, 700])
    ax.get_xaxis().set_major_formatter(matplotlib.ticker.ScalarFormatter())
    ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax.set_xlabel(r"Superconducting Sphere Radius $R$ [nm]")
    ax.set_ylabel(r"Decoherence Rate $\Gamma$ [$\mathrm{s}^{-1}$]")
    ax.set_title("(d) Tier-1 vs Tier-2 Priority, 7-Bound EC1 (XENONnT) & BMV Fork")
    ax.legend(loc="upper left", frameon=True, framealpha=0.93, fontsize=7.0)
    ax.grid(True, which="both", linestyle="--", alpha=0.30)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    fig.savefig(out_png, dpi=300, metadata={"Software": "UPD-Branch4-P00-v5.4.0"})
    plt.close(fig)


def main() -> None:
    data_dir, root_dir = _resolve_paths()
    snapshot_path = data_dir / "branch4_29paper_snapshot.json"
    results_path = data_dir / "results_p00_core_monograph.json"
    macros_path = root_dir / "numbers_p00_core_monograph.tex"
    fig_path = root_dir / "fig_p00_core_monograph.png"

    papers_root, v2_data = _detect_live_corpus(root_dir)
    if papers_root is not None and v2_data is not None:
        mode = "LIVE_29_PAPER_CORPUS"
        snapshot = _build_live_snapshot(papers_root, v2_data)
        snapshot_path.write_text(json.dumps(snapshot, indent=2, sort_keys=False) + "\n", encoding="utf-8")
    else:
        mode = "STANDALONE_FLAT_SNAPSHOT"
        if not snapshot_path.is_file():
            raise FileNotFoundError(
                f"Standalone flat mode requires {snapshot_path.name} next to the script."
            )
        snapshot = _read_json(snapshot_path)

    consistency_audit = _assert_all_27(snapshot)
    macros = _build_macros(snapshot, len(consistency_audit))
    _write_macros_tex(macros_path, macros)
    _make_figure(snapshot, fig_path)

    pf = snapshot["portfolio"]
    results = {
        "paper": "P00_Core_Monograph",
        "version": "5.4.0-B4",
        "concept_doi": "10.5281/zenodo.24226129",
        "author": snapshot["author"],
        "companion_papers_count": len(pf),
        "grand_synthesis_v42_papers": sorted(GRAND_SYNTHESIS_V42_IDS),
        "boundary_upgraded_papers": sorted(BOUNDARY_UPGRADED_IDS),
        "total_volumes_count": len(pf) + 1,
        "companion_macros_sum": sum(r["macros"] for r in pf),
        "companion_en_pages_sum": sum(r["en_pages"] for r in pf),
        "companion_ru_pages_sum": sum(r["ru_pages"] for r in pf),
        "p00_macros_count": len(macros),
        "total_programme_macros": sum(r["macros"] for r in pf) + len(macros),
        "cross_paper_consistency_audit": consistency_audit,
        "all_consistency_checks_pass": all(v["PASS"] for v in consistency_audit.values()),
        "boundary_states_7": snapshot["boundary_states_7"],
        "grand_synthesis_v42": snapshot["grand_synthesis_v42"],
        "chapter_summary": {
            "ch1_foundations": snapshot["ch1_foundations"],
            "ch2_gauge_qcd_ibm": {
                k: v for k, v in snapshot["ch2_gauge_qcd_ibm"].items()
                if not k.endswith("_sweep")
            },
            "ch3_cosmology_modelf": snapshot["ch3_cosmology_modelf"],
            "ch4_black_holes": snapshot["ch4_black_holes"],
            "ch5_sm_particle": snapshot["ch5_sm_particle"],
            "ch6_experimental": {
                k: v for k, v in snapshot["ch6_experimental"].items()
                if k != "ec1_three_point_Os"
            },
        },
        "portfolio": pf,
    }
    results_path.write_text(json.dumps(results, indent=2, sort_keys=False) + "\n", encoding="utf-8")

    n_v42p = sum(1 for r in pf if r["version"] in {"4.2.0-B4", "4.3.0-B4", "4.4.0-B4"})
    n_v41 = sum(1 for r in pf if r["version"] == "4.1.0-B4")
    n_v40 = sum(1 for r in pf if r["version"] == "4.0.0-B4")
    print(f"[P00 Core Monograph v5.4.0-B4] Mode={mode}")
    print(f"  Companion papers audited: {len(pf)} ({n_v42p} v4.2-v4.4-B4 + {n_v41} v4.1.0-B4 + {n_v40} v4.0.0-B4)")
    print(f"  Macros: companions={results['companion_macros_sum']} + P00={len(macros)} = {results['total_programme_macros']}")
    print(f"  Companion pages: EN={results['companion_en_pages_sum']} | RU={results['companion_ru_pages_sum']}")
    print(f"  Cross-paper assertions: {len(consistency_audit)}/{len(consistency_audit)} PASS")
    print(f"  Wrote: {results_path.name}, {macros_path.name}, {fig_path.name}")


if __name__ == "__main__":
    main()
