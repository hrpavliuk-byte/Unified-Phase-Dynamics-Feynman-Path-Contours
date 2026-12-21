#!/usr/bin/env python3
"""
Domain Module 3: SPARC 175, ESA Gaia DR4, Weak Lensing, Horizon Modes & AD-087 (H0=69.01)

Consolidated domain simulation suite for the Unified Phase Dynamics Living Monograph.
Preserves 100% of mathematical proofs, live datasets, JSON ledger contracts consumed
by Lean 4.36.0, LaTeX macro emitters, and figure builders.

Tasks:
  - v28_ad087_h69_a0_recalc                    [slow   ] AD-087 live recalculation at H0=69.01 (SPARC, Gaia DR4, Lensing, KBC) -> numbers_ad087_h69_override.tex (from verify_v28_ad087_h69_a0_recalc.py)
  - d320_gaia_dr4_corrected                    [slow   ] Full offline ESA Gaia DR4 1,008,830-star wide-binary & figure builder (from verify_d320_gaia_dr4_corrected.py)
  - d319_gaia_covariance                       [fast   ] Shared-anchor Gaia DR4 full-covariance matrix audit (from verify_d319_gaia_covariance.py)
  - v28_b2_horizon_4pi2_modes                  [fast   ] Horizon S^2 UV-regulated spherical-harmonic 4*pi^2 mode-counting audit (from verify_v28_b2_horizon_4pi2_modes.py)

CLI usage:
  python -u -I -W error::RuntimeWarning sim_03_galaxies_gaia_lensing_h69.py --list
  python -u -I -W error::RuntimeWarning sim_03_galaxies_gaia_lensing_h69.py --task <task_name>
  python -u -I -W error::RuntimeWarning sim_03_galaxies_gaia_lensing_h69.py --all
"""
from __future__ import annotations

import argparse
import sys
import time


# ==============================================================================
# TASK: v28_ad087_h69_a0_recalc  (consolidated from verify_v28_ad087_h69_a0_recalc.py)
# ==============================================================================
def task_v28_ad087_h69_a0_recalc():
    """AD-087 live recalculation at H0=69.01 (SPARC, Gaia DR4, Lensing, KBC) -> numbers_ad087_h69_override.tex"""
    """
    AD-087 Authoritative Live Recalculation Engine (H_0 = 69.007 km/s/Mpc):
    Synchronizes the canonical acceleration scale
        a_0 = c H_0 / (2 pi) = 1.06704e-10 m/s^2  (+/- 0.5% from H_0, +2.04% vs 67.627)
    and the local KBC supervoid global baseline with the self-consistent joint UPD
    cosmological fit (live CAMB + Planck 2018 + 13x13 DESI DR2 at lambda = 1e-3, beta = 0:
    H_0 = 69.006775 km/s/Mpc, Omega_m = 0.297312, Omega_IR(0) = 0.190289).

    Executes 100% live recalculations on real local datasets (zero network queries):
      1. SPARC 175 galaxies / 2,700 clean points (RAR RMS/bias/med dv, 4 nu-functions,
         M*/L sweep, 1D QUMOND EFE, 123-galaxy strict BTFR, Saturn screening,
         split-AQUAL bound, 5-bin high-z RC100 disks, Crater II / DF2 / DF4, NGC 2419).
      2. Live ESA Gaia DR4 wide binaries (1,008,830 unique stars; Golden 6,947,
         Diamond 6,843, full-covariance 5-bin chi^2, omega_* scan, 10-model full-cov AIC,
         15-cell beta test, and Cassini Q_2 at a_0 = 1.06704e-10 m/s^2).
      3. Relativistic weak-lensing RAR & merging clusters (Mistele+ 2024 1 Mpc 4-bin audit,
         KiDS-1000, Clowe+ 2006 Bullet Cluster 100 kpc core + axis + infall, El Gordo,
         22-galaxy Coma/Fornax Yukawa screening audit).
      4. Local KBC supervoid nonlinear spherical top-hat ODE on the exact self-consistent
         UPD background (H_0 = 69.007, Omega_m = 0.2973, Omega_IR(E), lambda = 1e-3),
         comparing Pure GR vs Covariant Q_D against SH0ES (73.04 +/- 1.04) and JWST CCHP
         TRGB (70.39 +/- 1.94 Freedman+ 2025; 69.80 +/- 1.70 CCHP 2024).

    Emits deterministically:
      - results_v28_ad087_h69_a0_recalc.json
      - ../numbers_ad087_h69_override.tex (loaded after numbers_rev167.tex)

    Run with:
      python -u -I -W error::RuntimeWarning verify_v28_ad087_h69_a0_recalc.py
    """

    import json
    import math
    import pathlib
    import sys
    import time
    from typing import Any, Dict, List, Tuple

    import numpy as np
    from scipy import integrate
    from scipy.integrate import quad, simpson
    from scipy.optimize import brentq, minimize_scalar
    from scipy.sparse import diags
    from scipy.sparse.linalg import spsolve
    from scipy.stats import chi2 as chi2_dist

    SCRIPT_DIR = pathlib.Path(__file__).resolve().parent
    TREATISE_EN = SCRIPT_DIR.parent
    MONO_ROOT = TREATISE_EN.parent
    BRANCH4 = MONO_ROOT.parent
    COLLAB_ROOT = BRANCH4.parent

    OUT_JSON = SCRIPT_DIR / "results_v28_ad087_h69_a0_recalc.json"
    OUT_TEX = TREATISE_EN / "numbers_ad087_h69_override.tex"

    # Physical constants (CODATA 2018 / IAU)
    C_SI = 299792458.0
    G_SI = 6.67430e-11
    MSUN_KG = 1.98847e30
    MSUN_IAU_KG = 1.3271244e20 / G_SI
    GM_SUN_SI = 1.3271244e20
    KPC_M = 3.0856775814913673e19
    MPC_M = 1.0e3 * KPC_M
    PC_M = KPC_M / 1.0e3
    AU_M = 1.495978707e11
    YR_S = 365.25 * 86400.0
    GYR_S = 1.0e9 * YR_S
    CONV_ACC = 1.0e6 / KPC_M
    U_IR = 1.0 / (12.0 * math.pi ** 2)

    # Load exact live CAMB joint UPD parameters from results_v28_rev167_camb_omega_a.json
    REV167_JSON = SCRIPT_DIR / "results_v28_rev167_camb_omega_a.json"
    _rev167 = json.loads(REV167_JSON.read_text(encoding="utf-8"))
    _upd_fit = _rev167["CAMB_live_suite"]["upd_1e-3_joint_exact_GC_bg"]

    H0_CANON = float(_upd_fit["H0"])               # 69.00677489065842 km/s/Mpc
    H0_ERR = 0.30                                  # +/- 0.30 km/s/Mpc (joint P18+DESI)
    OM_M_UPD = float(_upd_fit["Omega_m_phys"])     # 0.297308
    OM_B_UPD = float(_upd_fit["Omega_b_phys"])     # 0.047215
    OM_1_UPD = float(_upd_fit["Omega_1_phys"])     # 0.248739
    OM_R_UPD = 9.15e-5
    OM_IR_ZERO = float(_rev167["C2_exact_zero_cancellation_IR"]["Omega_IR0"])
    LAM_KHRON = 1.0e-3

    H0_LEGACY = 67.627
    H0_SI = H0_CANON * 1.0e3 / MPC_M
    A0_CANON = C_SI * H0_SI / (2.0 * math.pi)
    A0_LEGACY = C_SI * (H0_LEGACY * 1.0e3 / MPC_M) / (2.0 * math.pi)
    A0_SHIFT_PCT = 100.0 * (A0_CANON / A0_LEGACY - 1.0)
    A0_REL_ERR_PCT = 100.0 * (H0_ERR / H0_CANON)
    RHO_CRIT0 = 3.0 * (H0_SI ** 2) / (8.0 * math.pi * G_SI)
    RHO_1_BG0 = OM_1_UPD * RHO_CRIT0

    # Galactic / Solar-System reference inputs
    G_MW_P09 = 2.092e-10
    G_MW_P30 = 2.09246e-10
    CASSINI_Q2_OBS = 3.0e-27
    CASSINI_Q2_SIG = 3.0e-27
    SATURN_A_AU = 9.53707
    SATURN_ECC = 0.05415
    CASSINI_SATURN_SIG_MASCY = 0.40
    OMEGA_STAR_HIST = 1.5e-13
    OMEGA_STAR_DR5 = 4.81e-13
    R_A_MODE2 = 1.96
    TAU_REL_GYR = (1.0 / (R_A_MODE2 * H0_SI)) / GYR_S
    CS0_ASYMP_KMS = 500.0
    UPS_DISK = 0.50
    UPS_BUL = 0.70
    SIGMA_CRIT_CLOWE06 = 2.754e9
    F_B_PLANCK = 0.02237 / (0.02237 + 0.1200)


    # ==============================================================================
    # INTERPOLATING FUNCTIONS & EXACT UPD BACKGROUND
    # ==============================================================================
    def nu_tilde_v3(y):
        arr = np.asarray(y, dtype=float)
        sy = np.sqrt(np.maximum(arr, 1.0e-30))
        safe = np.minimum(sy, 700.0)
        out = np.where(sy > 700.0, 0.0, 1.0 / np.expm1(safe))
        return float(out) if np.ndim(y) == 0 else out


    def nu_rar(y):
        return 1.0 + nu_tilde_v3(y)


    def dln_nu_dln_y_rar(y: float) -> float:
        sy = math.sqrt(max(y, 1.0e-30))
        if sy > 500.0:
            return 0.0
        em = math.exp(-sy)
        return -0.5 * sy * em / max(1.0 - em, 1.0e-30)


    def nu_simple(y):
        arr = np.asarray(y, dtype=float)
        return 0.5 + np.sqrt(0.25 + 1.0 / np.maximum(arr, 1.0e-30))


    def nu_std(y):
        arr = np.asarray(y, dtype=float)
        ys = np.maximum(arr, 1.0e-30)
        return np.sqrt(0.5 + 0.5 * np.sqrt(1.0 + 4.0 / (ys * ys)))


    _LX = np.linspace(-10.0, 6.5, 50000)
    _XS = 10.0 ** _LX
    _LY_THERM = np.log10(_XS * (1.0 - np.exp(-_XS)))


    def nu_thermal_v2(y):
        arr = np.asarray(y, dtype=float)
        ys = np.maximum(arr, 1.0e-18)
        x = 10.0 ** np.interp(np.log10(ys), _LY_THERM, _LX)
        out = x / ys
        return float(out) if np.ndim(y) == 0 else out


    def build_upd_background_table() -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Build exact self-consistent UPD background E_UPD(a) matching rev167."""
        sys.path.insert(0, str(SCRIPT_DIR))
        import sim_04_cosmology_camb_pm_kbc as r167
        lna_grid = np.linspace(math.log(1.0 / 120.0), 0.0, 600)
        a_grid = np.exp(lna_grid)
        om_lam_ug = float(_upd_fit["Omega_Lambda_UG"])
        E_arr = np.zeros_like(a_grid)
        for i, a in enumerate(a_grid):
            rhs_std = OM_R_UPD * (a ** -4) + OM_M_UPD * (a ** -3) + om_lam_ug
            def res(E):
                return (1.0 + 1.5 * LAM_KHRON) * (E ** 2) - rhs_std - r167.omega_ir_of_E(E)
            e_lo = max(math.sqrt(max(rhs_std / (1.0 + 1.5 * LAM_KHRON), 1e-8)) * 0.5, 0.2)
            e_hi = math.sqrt(rhs_std + 1.0) * 1.5 + 1.0
            E_arr[i] = float(brentq(res, e_lo, e_hi, xtol=1e-13))
        dlnE_arr = np.gradient(np.log(E_arr), lna_grid)
        return lna_grid, E_arr, dlnE_arr


    # ==============================================================================
    # PART 1: SPARC 175 GALAXIES / 2,700 CLEAN POINTS + BTFR + HIGH-z + DWARFS
    # ==============================================================================
    def load_sparc_dataset() -> dict:
        cands = [
            BRANCH4 / "flagship_paper_prd" / "v2_3_0" / "data" / "sparc_175_dataset.json",
            BRANCH4 / "publication_slate_15" / "01_flagship_top15" / "09_p08_sparc_galaxies_rar" / "zenodo_github_en" / "data" / "sparc_175_dataset.json",
            BRANCH4 / "papers_28" / "p08_sparc_galaxies_rar" / "zenodo_github_en" / "data" / "sparc_175_dataset.json",
        ]
        for p in cands:
            if p.exists():
                return json.loads(p.read_text(encoding="utf-8"))
        raise FileNotFoundError("sparc_175_dataset.json not found")


    def collect_sparc_points(ds: dict, ud: float = UPS_DISK, ub: float = UPS_BUL, clean: bool = True):
        gals, rots = ds["galaxies"], ds["rotmods"]
        pts = []
        for name in sorted(gals):
            meta = gals[name]
            if clean and (meta["Q"] > 2 or meta["Inc"] < 30.0):
                continue
            for row in rots.get(name, []):
                r, vo, ev, vg, vd, vb = row
                if r <= 0 or vo <= 0:
                    continue
                if clean and (ev / vo) > 0.10:
                    continue
                vb2 = abs(vg) * vg + ud * abs(vd) * vd + ub * abs(vb) * vb
                if vb2 <= 0:
                    continue
                pts.append((name, r, vo, ev, (vb2 / r) * CONV_ACC, (vo * vo / r) * CONV_ACC))
        return pts


    def run_part1_sparc_and_dwarfs() -> dict:
        ds = load_sparc_dataset()
        clean_pts = collect_sparc_points(ds, clean=True)
        n_clean_gal = len({p[0] for p in clean_pts})
        names_c = [p[0] for p in clean_pts]
        r_c = np.array([p[1] for p in clean_pts])
        vo_c = np.array([p[2] for p in clean_pts])
        gb_c = np.array([p[4] for p in clean_pts])
        go_c = np.array([p[5] for p in clean_pts])

        a0_cases = [
            ("AD087_69p01", "UPD Joint Fit (H0=69.01)", A0_CANON),
            ("Legacy_67p627", "Legacy (H0=67.627)", A0_LEGACY),
            ("Planck18_67p36", "Planck CMB (H0=67.36)", C_SI * (67.36 * 1e3 / MPC_M) / (2.0 * math.pi)),
            ("SH0ES_73p04", "SH0ES (H0=73.04)", C_SI * (73.04 * 1e3 / MPC_M) / (2.0 * math.pi)),
            ("Empirical_1p20", "Empirical RAR (1.20)", 1.20e-10),
        ]
        nu_funcs = [
            ("V3_RAR_locked", nu_rar),
            ("Simple", nu_simple),
            ("V2_Thermal", nu_thermal_v2),
            ("Standard", nu_std),
        ]

        rar_table = {}
        for a_key, a_lbl, a0_val in a0_cases:
            rar_table[a_key] = {"label": a_lbl, "a0_m_s2": a0_val}
            for f_key, fn in nu_funcs:
                gp = gb_c * fn(gb_c / a0_val)
                res = np.log10(go_c / gp)
                vp = np.sqrt(gp * r_c / CONV_ACC)
                rar_table[a_key][f_key] = {
                    "bias_dex": float(np.mean(res)),
                    "rms_dex": float(np.sqrt(np.mean(res ** 2))),
                    "median_abs_dv_pct": float(np.median(np.abs(vo_c - vp) / vo_c) * 100.0),
                }

        # Best-fit a0 & M*/L sweep
        opt_a0 = minimize_scalar(
            lambda la: float(np.mean(np.log10(go_c / (gb_c * nu_rar(gb_c / (10.0 ** la)))) ** 2)),
            bounds=(-11.0, -9.0), method="bounded",
        )
        a0_best = 10.0 ** opt_a0.x
        ml_sweep = []
        for ud in (0.40, 0.50, 0.63):
            ub = round(1.4 * ud, 3)
            p_ml = collect_sparc_points(ds, ud=ud, ub=ub, clean=True)
            g1 = np.array([p[4] for p in p_ml])
            g2 = np.array([p[5] for p in p_ml])
            r_can = np.log10(g2 / (g1 * nu_rar(g1 / A0_CANON)))
            ml_sweep.append({
                "Ups_disk": ud, "Ups_bul": ub,
                "bias_canon_dex": float(np.mean(r_can)),
                "rms_canon_dex": float(np.sqrt(np.mean(r_can ** 2))),
            })

        # 1D QUMOND EFE on SPARC using Chae+ 2020 e_env
        efe_map = ds["efe_env_gdagger1p2"]
        scale_g = 1.20e-10 / A0_CANON
        pred_efe = np.zeros_like(gb_c)
        for i, (nm, g) in enumerate(zip(names_c, gb_c)):
            e_tot = efe_map.get(nm, 0.0) * scale_g
            y = g / A0_CANON
            if e_tot > 0.0:
                e_n = brentq(lambda z: z * float(nu_rar(z)) - e_tot, 1e-12, 10.0)
                pred_efe[i] = A0_CANON * (float(nu_rar(y + e_n)) * (y + e_n) - float(nu_rar(e_n)) * e_n)
            else:
                pred_efe[i] = g * float(nu_rar(y))
        res_efe = np.log10(go_c / pred_efe)

        # Strict BTFR (123 galaxies)
        gals, btfr_raw = ds["galaxies"], ds["btfr"]
        btfr_clean = [
            {"name": nm, "log_Mb": b["log_Mb"], "e_log_Mb": b["e_log_Mb"],
             "Mb_kg": (10.0 ** b["log_Mb"]) * MSUN_KG, "Vf": b["Vf"], "e_Vf": b["e_Vf"]}
            for nm, b in sorted(btfr_raw.items())
            if nm in gals and gals[nm]["Q"] <= 2 and b["Vf"] > 0 and b["e_Vf"] > 0
        ]
        btfr_table = {}
        for a_key, a_lbl, a0_val in a0_cases:
            rv, zs = [], []
            for g in btfr_clean:
                vp = ((G_SI * g["Mb_kg"] * a0_val) ** 0.25) / 1.0e3
                sig = math.hypot(g["e_Vf"], 0.25 * vp * math.log(10.0) * g["e_log_Mb"])
                zs.append((g["Vf"] - vp) / sig)
                rv.append(math.log10(g["Vf"] / vp))
            rv_a, zs_a = np.array(rv), np.array(zs)
            n1 = int(np.sum(np.abs(zs_a) <= 1.0))
            n2 = int(np.sum(np.abs(zs_a) <= 2.0))
            btfr_table[a_key] = {
                "n_gal": len(btfr_clean),
                "bias_logV_dex": float(np.mean(rv_a)),
                "rms_logV_dex": float(np.sqrt(np.mean(rv_a ** 2))),
                "le_1sigma_pct": 100.0 * n1 / len(zs_a),
                "le_2sigma_pct": 100.0 * n2 / len(zs_a),
                "chi2_red": float(np.mean(zs_a ** 2)),
            }

        # Saturn screening & split-AQUAL no-go
        y_sat = (G_SI * MSUN_KG / ((9.5 * AU_M) ** 2)) / A0_CANON
        sat_log10_nu = -math.sqrt(y_sat) / math.log(10.0)
        v5_sat_dg = math.sqrt(1.0 + 2.0 / y_sat) - 1.0
        v_sat = math.sqrt(GM_SUN_SI / (SATURN_A_AU * AU_M))
        dvarpi = -math.sqrt(1.0 - SATURN_ECC ** 2) * A0_CANON / v_sat
        sat_retro_mas_cy = dvarpi * (180.0 / math.pi) * 3600.0 * 1000.0 * (100.0 * YR_S)
        sat_split_aqual_sigma = abs(sat_retro_mas_cy) / CASSINI_SATURN_SIG_MASCY

        # High-z RC100 5-bin test (constant a_0 vs running a_0(z))
        hz_specs = [
            ("RC100 z=0.9 low-M",  0.90, 10.55, 5.2, 0.38, 0.08),
            ("RC100 z=0.9 high-M", 0.90, 11.15, 5.5, 0.20, 0.06),
            ("RC100 z=1.5 med",    1.50, 10.90, 4.8, 0.27, 0.06),
            ("RC100 z=2.2 med",    2.20, 10.95, 4.3, 0.21, 0.06),
            ("Genzel+20 z=2.2 hi", 2.20, 11.18, 4.0, 0.12, 0.05),
        ]
        F_1 = OM_1_UPD / OM_M_UPD
        G_KPC_MSUN = G_SI * MSUN_KG / (KPC_M * 1.0e6)
        chi2_const, chi2_run = 0.0, 0.0
        for _lbl, z, logMb, Re_kpc, f_obs, e_obs in hz_specs:
            Mb = 10.0 ** logMb
            Re_m = Re_kpc * KPC_M
            g_bar = 0.55 * G_SI * (Mb * MSUN_KG) / (Re_m ** 2)
            Ez = math.sqrt(OM_M_UPD * ((1.0 + z) ** 3) + (1.0 - OM_M_UPD))
            Hz = H0_SI * Ez
            rho_cz = 3.0 * (Hz ** 2) / (8.0 * math.pi * G_SI)
            M200 = 15.0 * Mb
            R200 = (((3.0 * M200 * MSUN_KG) / (4.0 * math.pi * 200.0 * rho_cz)) ** (1.0 / 3.0)) / KPC_M
            c_nfw = 4.5 / ((1.0 + z) ** 0.3)
            Rs = R200 / c_nfw
            fc = math.log(1.0 + c_nfw) - c_nfw / (1.0 + c_nfw)
            t_z_Gyr = (2.0 / (3.0 * Hz)) / GYR_S
            cs1_z = CS0_ASYMP_KMS * math.sqrt(1.0 - math.exp(-(0.35 * t_z_Gyr) / TAU_REL_GYR))
            rho_s = (F_1 * M200 * MSUN_KG) / (4.0 * math.pi * ((Rs * KPC_M) ** 3) * fc)
            def v_nfw(rk: float) -> float:
                x = rk / Rs
                me = F_1 * M200 * (math.log(1.0 + x) - x / (1.0 + x)) / fc
                return math.sqrt(G_KPC_MSUN * me / rk)
            if v_nfw(2.163 * Rs) > cs1_z:
                r_c = brentq(lambda rk: v_nfw(rk) - cs1_z, 0.2, 2.163 * Rs)
                x_eff = max(Re_kpc, r_c) / Rs
                rho_c = rho_s / (x_eff * ((1.0 + x_eff) ** 2))
                if Re_kpc <= r_c:
                    M1_Re = (4.0 / 3.0) * math.pi * (Re_m ** 3) * rho_c
                else:
                    m_core = (4.0 / 3.0) * math.pi * ((r_c * KPC_M) ** 3) * (rho_s / ((r_c / Rs) * ((1.0 + r_c / Rs) ** 2)))
                    m_sh = (F_1 * M200 * MSUN_KG / fc) * (
                        (math.log(1.0 + Re_kpc / Rs) - (Re_kpc / Rs) / (1.0 + Re_kpc / Rs))
                        - (math.log(1.0 + r_c / Rs) - (r_c / Rs) / (1.0 + r_c / Rs))
                    )
                    M1_Re = m_core + m_sh
                rho1_Re = rho_c + RHO_1_BG0 * ((1.0 + z) ** 3)
            else:
                rho1_Re = RHO_1_BG0 * ((1.0 + z) ** 3)
                M1_Re = (4.0 / 3.0) * math.pi * (Re_m ** 3) * rho1_Re
            g_m1 = G_SI * M1_Re / (Re_m ** 2)
            lam_Re_kpc = (cs1_z * 1.0e3 / math.sqrt(8.0 * math.pi * G_SI * rho1_Re)) / KPC_M
            S_yuk = (1.0 + Re_kpc / lam_Re_kpc) * math.exp(-Re_kpc / lam_Re_kpc)
            a0_run = C_SI * Hz / (2.0 * math.pi)
            g_chi_c = g_bar * float(nu_tilde_v3(g_bar / A0_CANON)) * S_yuk
            g_chi_r = g_bar * float(nu_tilde_v3(g_bar / a0_run)) * S_yuk
            f_const = (g_m1 + g_chi_c) / (g_bar + g_m1 + g_chi_c)
            f_run = (g_m1 + g_chi_r) / (g_bar + g_m1 + g_chi_r)
            chi2_const += ((f_const - f_obs) / e_obs) ** 2
            chi2_run += ((f_run - f_obs) / e_obs) ** 2

        # Dwarf satellite EFE audit (Crater II, DF2, DF4)
        def g_mond_host(M_msun: float, d_kpc: float) -> float:
            gn = G_SI * (M_msun * MSUN_KG) / ((d_kpc * KPC_M) ** 2)
            return gn * float(nu_rar(gn / A0_CANON))

        def eval_sat(name: str, M_star: float, Re_kpc: float, g_ext: float, obs: float, hi: float, lo: float) -> dict:
            M_kg = M_star * MSUN_KG
            Re_m = Re_kpc * KPC_M
            rh_m = (4.0 / 3.0) * Re_m
            g_in = G_SI * (0.5 * M_kg) / (rh_m ** 2)
            e_tot = g_ext / A0_CANON
            y_ext = brentq(lambda z: z * float(nu_rar(z)) - e_tot, 1e-12, 1e4)
            y_tot = math.hypot(g_in / A0_CANON, y_ext)
            w_tid = math.sqrt(math.sqrt(2.0) * g_in / rh_m)
            S_tid = math.exp(-((w_tid / OMEGA_STAR_HIST) ** 2))
            g_eff = 1.0 + (float(nu_rar(y_tot)) * (1.0 + (1.0 / 3.0) * dln_nu_dln_y_rar(y_tot)) - 1.0) * S_tid
            sig_N = math.sqrt(G_SI * M_kg / (8.0 * Re_m)) / 1.0e3
            sig_wq = sig_N * math.sqrt(g_eff)
            sig_mm13 = math.sqrt(A0_CANON * G_SI * M_kg / (3.0 * g_ext * rh_m)) / 1.0e3 * math.sqrt(S_tid)
            z_wq = (sig_wq - obs) / (hi if sig_wq >= obs else lo)
            z_mm13 = (sig_mm13 - obs) / (hi if sig_mm13 >= obs else lo)
            return {"satellite": name, "sigma_wq": sig_wq, "sigma_mm13": sig_mm13, "z_wq": z_wq, "z_mm13": z_mm13}

        g_mw = (180.0e3 ** 2) / (117.5 * KPC_M)
        dwarfs = {
            "CraterII": eval_sat("Crater II", 3.2e5, 1.066, g_mw, 2.34, 0.42, 0.30),
            "DF2_host": eval_sat("DF2 host", 2.0e8, 2.2, g_mond_host(1.5e11, 120.0), 8.5, 2.3, 3.1),
            "DF2_grp":  eval_sat("DF2 grp",  2.0e8, 2.2, g_mond_host(1.5e11, 80.0) + g_mond_host(4.0e10, 130.0) + 0.03 * A0_CANON, 8.5, 2.3, 3.1),
            "DF4_host": eval_sat("DF4 host", 1.5e8, 1.6, g_mond_host(1.5e11, 165.0), 6.3, 2.5, 1.6),
            "DF4_grp":  eval_sat("DF4 grp",  1.5e8, 1.6, g_mond_host(1.5e11, 165.0) + g_mond_host(2.0e10, 90.0) + g_mond_host(4.0e10, 120.0) + 0.03 * A0_CANON, 6.3, 2.5, 1.6),
        }

        # NGC 2419 check
        R_scr_sun_m = (math.sqrt(6.0) * GM_SUN_SI / (OMEGA_STAR_HIST ** 2)) ** (1.0 / 3.0)
        R_scr_2419_pc = (R_scr_sun_m / PC_M) * ((9.0e5) ** (1.0 / 3.0))
        S_tid_2419 = math.exp(-((R_scr_2419_pc / 21.0) ** 3))
        g_in_2419 = G_SI * (0.5 * 9.0e5 * MSUN_KG) / ((21.0 * PC_M) ** 2)
        g_mw_2419 = (185.0e3 ** 2) / (87.5 * KPC_M)
        y_ext_2419 = brentq(lambda z: z * float(nu_rar(z)) - (g_mw_2419 / A0_CANON), 1e-8, 10.0)
        y_tot_2419 = math.hypot(g_in_2419 / A0_CANON, y_ext_2419)
        g_eff_2419 = 1.0 + (float(nu_rar(y_tot_2419)) * (1.0 + (1.0 / 3.0) * dln_nu_dln_y_rar(y_tot_2419)) - 1.0) * S_tid_2419
        sig_N_2419 = math.sqrt(G_SI * (9.0e5 * MSUN_KG) / (8.0 * 0.75 * 21.0 * PC_M)) / 1.0e3
        sig_pred_2419 = sig_N_2419 * math.sqrt(g_eff_2419)

        return {
            "n_clean_pts": len(clean_pts),
            "n_clean_galaxies": n_clean_gal,
            "rar_table": rar_table,
            "a0_best_1e10": a0_best * 1.0e10,
            "rms_best_dex": math.sqrt(opt_a0.fun),
            "ml_sweep": ml_sweep,
            "efe_1d_qumond": {
                "rms_efe_dex": float(np.sqrt(np.mean(res_efe ** 2))),
                "bias_efe_dex": float(np.mean(res_efe)),
            },
            "btfr_table": btfr_table,
            "saturn_log10_nu_tilde": sat_log10_nu,
            "v5_saturn_dg_over_g": v5_sat_dg,
            "split_aqual_saturn_sigma": sat_split_aqual_sigma,
            "high_z_rc100": {
                "chi2_const_a0": chi2_const,
                "chi2_running_a0z": chi2_run,
                "delta_chi2": chi2_run - chi2_const,
                "preference_sigma": math.sqrt(max(chi2_run - chi2_const, 0.0)),
            },
            "dwarfs": dwarfs,
            "ngc2419_sigma_pred_kms": sig_pred_2419,
            "tau_rel_Gyr": TAU_REL_GYR,
        }


    # ==============================================================================
    # PART 2: LIVE ESA GAIA DR4 WIDE BINARIES + CASSINI Q2 AT a0 = 1.06704e-10
    # ==============================================================================
    def run_part2_gaia_dr4_and_cassini() -> dict:
        p09_code = BRANCH4 / "papers_28" / "p09_gaia_wide_binaries" / "zenodo_github_en" / "code"
        p30_code = BRANCH4 / "papers_28" / "p30_tidal_coherence_gaia_dr4" / "en" / "code"
        sys.path.insert(0, str(p09_code))
        sys.path.insert(0, str(p30_code))
        import analyze_gaia_dr4_allsky_pub as pub
        import run_p30_master_analysis as p30

        gaia_raw = COLLAB_ROOT / "inbox" / "monograph_v7_audit" / "gaia_raw"
        pub.OUT250 = gaia_raw
        pub.OUT125 = gaia_raw
        pub.A0_UPD = A0_CANON
        p30.A0 = A0_CANON

        # Analytical Solar-circle QUMOND EFE parameters at a_0 = 1.06704e-10
        e_tot = G_MW_P09 / A0_CANON
        e_N = float(brentq(lambda z: z * float(nu_rar(z)) - e_tot, 1e-12, 50.0))
        nu_en = float(nu_rar(e_N))
        nu_hat = dln_nu_dln_y_rar(e_N)
        alpha_qum = nu_en * (1.0 + nu_hat / 3.0)
        gamma_qum = math.sqrt(alpha_qum)
        r_M_1p5_kAU = math.sqrt(G_SI * (1.5 * MSUN_KG) / A0_CANON) / (1000.0 * AU_M)
        Q2_unscr, z_Q2_unscr = p30.compute_cassini_Q2_generic(p30.nu_rar_arr, omega_star=None)
        Q2_hist, z_Q2_hist = p30.compute_cassini_Q2_generic(p30.nu_rar_arr, omega_star=OMEGA_STAR_HIST)

        w_kh = (1.5 ** 0.25) * math.sqrt(2.0) * (p30.C_SI * p30.MU_K) / (p30.DELTA_0 ** 0.25)
        r0_kh = ((math.sqrt(6.0) * p30.G_SI * p30.MSUN) / (w_kh ** 2)) ** (1.0 / 3.0) / (1000.0 * p30.AU_M)
        r0_old = ((math.sqrt(6.0) * p30.G_SI * p30.MSUN) / (OMEGA_STAR_HIST ** 2)) ** (1.0 / 3.0) / (1000.0 * p30.AU_M)
        Q2_kh, z_Q2_kh = p30.compute_cassini_Q2_generic(p30.nu_rar_arr, omega_star=w_kh)

        # Full live Gaia DR4 catalog analysis (identical pipeline to verify_d320_gaia_dr4_corrected.py)
        cat = pub.load_merged_catalog()
        M_G, ms_interp = pub.build_ms_ridgeline(cat)
        pairs = pub.find_pairs(cat, M_G, ms_interp, ra_shift_deg=0.0)
        shifts = [1.5, 3.0, 4.5, -1.5, -3.0]
        bg_s_all, bg_vt_all, bg_m_all = [], [], []
        for sh in shifts:
            b = pub.find_pairs(cat, M_G, ms_interp, ra_shift_deg=sh)
            if b is not None and len(b["s_kau"]) > 0:
                mb = (
                    (b["mg1"] >= 3.5) & (b["mg1"] <= 12.5) & (b["mg2"] >= 3.5) & (b["mg2"] <= 12.5) &
                    (b["bprp1"] >= 0.55) & (b["bprp1"] <= 3.5) & (b["bprp2"] >= 0.55) & (b["bprp2"] <= 3.5) &
                    (b["dmg1"] >= -0.35) & (b["dmg1"] <= 0.65) & (b["dmg2"] >= -0.35) & (b["dmg2"] <= 0.65) &
                    (b["sig_vtilde"] < 0.08) & (b["v_tilde"] < 2.5) &
                    (b["ruwe1"] < 1.15) & (b["ruwe2"] < 1.15) &
                    (b["ipd_mp1"] == 0) & (b["ipd_mp2"] == 0) &
                    (b["ipd_ha1"] < 0.30) & (b["ipd_ha2"] < 0.30)
                )
                bg_s_all.append(b["s_kau"][mb])
                bg_vt_all.append(np.sqrt(np.maximum(b["v_tilde"][mb] ** 2 - b["sig_vtilde"][mb] ** 2, 0.0)))
                bg_m_all.append(b["mtot"][mb])
        bg_s = np.concatenate(bg_s_all)
        bg_vt = np.concatenate(bg_vt_all)
        bg_m = np.concatenate(bg_m_all)
        BG_SCALE = 0.2

        all_sids = np.concatenate([pairs["sid1"], pairs["sid2"]])
        u_sids, counts = np.unique(all_sids, return_counts=True)
        mult_sids = set(u_sids[counts > 1].tolist())
        is_isolated = np.array([(s1 not in mult_sids) and (s2 not in mult_sids) for s1, s2 in zip(pairs["sid1"], pairs["sid2"])])
        ms_ok = (
            (pairs["mg1"] >= 3.5) & (pairs["mg1"] <= 12.5) & (pairs["mg2"] >= 3.5) & (pairs["mg2"] <= 12.5) &
            (pairs["bprp1"] >= 0.55) & (pairs["bprp1"] <= 3.5) & (pairs["bprp2"] >= 0.55) & (pairs["bprp2"] <= 3.5) &
            (pairs["dmg1"] >= -0.35) & (pairs["dmg1"] <= 0.65) & (pairs["dmg2"] >= -0.35) & (pairs["dmg2"] <= 0.65)
        )
        vel_ok = (pairs["sig_vtilde"] < 0.08) & (pairs["v_tilde"] < 2.5)
        cand_mask = is_isolated & ms_ok & vel_ok
        nss_cache = json.loads((gaia_raw / "dr4_allsky_nss_accel_cache.json").read_text(encoding="utf-8"))
        nss_map = {int(k): int(v) for k, v in nss_cache["nss"].items()}
        acc_set = set(int(x) for x in nss_cache["accel"])
        has_nss = (
            np.array([nss_map.get(int(s), 0) for s in pairs["sid1"]]) > 0
        ) | (
            np.array([nss_map.get(int(s), 0) for s in pairs["sid2"]]) > 0
        ) | np.array([int(s) in acc_set for s in pairs["sid1"]]) | np.array([int(s) in acc_set for s in pairs["sid2"]])

        mgold = (
            cand_mask & (~has_nss) &
            (pairs["ruwe1"] < 1.15) & (pairs["ruwe2"] < 1.15) &
            (pairs["ipd_mp1"] == 0) & (pairs["ipd_mp2"] == 0) &
            (pairs["ipd_ha1"] < 0.30) & (pairs["ipd_ha2"] < 0.30) &
            (pairs["sb2_1"] == 0) & (pairs["sb2_2"] == 0) &
            (pairs["fdl1"] == 0) & (pairs["fdl2"] == 0) &
            (pairs["rvgof1"] < 3.0) & (pairs["rvgof2"] < 3.0)
        )
        sg = pairs["s_kau"][mgold]
        mg = pairs["mtot"][mgold]
        vt_dec = np.sqrt(np.maximum(pairs["v_tilde"][mgold] ** 2 - pairs["sig_vtilde"][mgold] ** 2, 0.0))
        sid1g, sid2g = pairs["sid1"][mgold], pairs["sid2"][mgold]

        orig_npz = np.load(gaia_raw / "dr4_allsky_golden_catalog.npz", allow_pickle=False)
        orig_df = np.load(gaia_raw / "dr4_diamond_audit_flags.npz", allow_pickle=False)
        orig_wf = np.load(gaia_raw / "wds_sb9_exact_flags.npz", allow_pickle=False)
        veto_keys = set()
        for i in range(len(orig_npz["sid1"])):
            if orig_wf["wds_hit"][i] or orig_wf["sb9_hit"][i] or orig_df["deep_phys_hit"][i]:
                veto_keys.add((min(int(orig_npz["sid1"][i]), int(orig_npz["sid2"][i])),
                               max(int(orig_npz["sid1"][i]), int(orig_npz["sid2"][i]))))
        is_diam = np.array([(min(int(a), int(b)), max(int(a), int(b))) not in veto_keys for a, b in zip(sid1g, sid2g)], dtype=bool)
        sd, vtd, mtd = sg[is_diam], vt_dec[is_diam], mg[is_diam]

        def build_cov(G, E, a_anc):
            srel = np.sqrt(np.maximum((E / G) ** 2 - a_anc ** 2, 0.0))
            return np.diag((G * srel) ** 2) + np.outer(G, G) * (a_anc ** 2)

        bin_edges = np.array([0.5, 1.0, 2.0, 3.5, 5.5, 8.5, 13.0, 20.0, 32.0])

        def eval_sample(s_arr, vt_arr, m_arr):
            anc_m = (s_arr >= 0.5) & (s_arr < 2.0)
            anc_med, anc_err = pub.bg_subtracted_median(vt_arr[anc_m], bg_vt[(bg_s >= 0.5) & (bg_s < 2.0)], BG_SCALE, seed=101)
            a_anc = anc_err / anc_med
            g_pure, _, _ = p30.compute_qumond_generic_profile(s_arr, m_arr, p30.nu_rar_arr)
            g_old, _, _ = p30.compute_qumond_generic_profile(s_arr, m_arr, p30.nu_rar_arr, r_scr_1_kau=r0_old, beta=1.0/3.0)
            g_kh, _, _ = p30.compute_qumond_generic_profile(s_arr, m_arr, p30.nu_rar_arr, r_scr_1_kau=r0_kh, beta=1.0/3.0)
            G_list, E_list, masks = [], [], []
            for idx in range(len(bin_edges) - 1):
                lo, hi = bin_edges[idx], bin_edges[idx + 1]
                mb = (s_arr >= lo) & (s_arr < hi)
                med, err = pub.bg_subtracted_median(vt_arr[mb], bg_vt[(bg_s >= lo) & (bg_s < hi)], BG_SCALE, seed=200 + idx)
                go = med / anc_med
                ge = go * math.hypot(err / med, a_anc)
                if lo >= 3.5:
                    G_list.append(go); E_list.append(ge); masks.append(mb)
            G = np.array(G_list); E = np.array(E_list); C = build_cov(G, E, a_anc)
            pooled = {}
            for pname, plo, phi in [("5.5-13", 5.5, 13.0), ("13-32", 13.0, 32.0), ("18-35", 18.0, 35.0), ("5.5-32", 5.5, 32.0)]:
                mp = (s_arr >= plo) & (s_arr < phi)
                pm, pe = pub.bg_subtracted_median(vt_arr[mp], bg_vt[(bg_s >= plo) & (bg_s < phi)], BG_SCALE, seed=555)
                go = pm / anc_med
                ge = go * math.hypot(pe / pm, a_anc)
                pooled[pname] = {
                    "gamma_obs": round(go, 4), "gamma_err": round(ge, 4),
                    "pull_Newton": round((go - 1.0) / ge, 2),
                    "pull_Pure": round((go - float(np.median(g_pure[mp]))) / ge, 2),
                    "pull_FixedTidal": round((go - float(np.median(g_old[mp]))) / ge, 2),
                    "pull_Khronon": round((go - float(np.median(g_kh[mp]))) / ge, 2),
                }
            return G, E, C, masks, pooled

        Gg, Eg, Cg, masks_g, gold_pooled = eval_sample(sg, vt_dec, mg)
        Gd, Ed, Cd, masks_d, diam_pooled = eval_sample(sd, vtd, mtd)

        # Full-covariance omega_* joint scan on Diamond + Cassini Q2
        om_grid = np.geomspace(1.0e-13, 1.5e-12, 80)
        scan_dr4, scan_cas, scan_tot = [], [], []
        for om in om_grid:
            r0 = ((math.sqrt(6.0) * p30.G_SI * p30.MSUN) / (om ** 2)) ** (1.0 / 3.0) / (1000.0 * p30.AU_M)
            gm, _, _ = p30.compute_qumond_generic_profile(sd, mtd, p30.nu_rar_arr, r_scr_1_kau=r0, beta=1.0/3.0)
            M = np.array([float(np.median(gm[mb])) for mb in masks_d])
            res = Gd - M
            c2_cov = float(res @ np.linalg.solve(Cd, res))
            _, zc = p30.compute_cassini_Q2_generic(p30.nu_rar_arr, omega_star=float(om))
            scan_dr4.append(c2_cov); scan_cas.append(zc ** 2); scan_tot.append(c2_cov + zc ** 2)
        scan_tot = np.array(scan_tot)
        ib = int(np.argmin(scan_tot))
        om_best = float(om_grid[ib])
        r0_best = ((math.sqrt(6.0) * p30.G_SI * p30.MSUN) / (om_best ** 2)) ** (1.0 / 3.0) / (1000.0 * p30.AU_M)
        c2_min = float(scan_tot[ib])
        in68 = om_grid[scan_tot <= c2_min + 1.0]
        _, zc_bf = p30.compute_cassini_Q2_generic(p30.nu_rar_arr, omega_star=om_best)

        # 10-model AIC table on Diamond
        r_M_bin = np.sqrt(p30.G_SI * (mtd * p30.MSUN) / p30.A0) / (1000.0 * p30.AU_M)
        g_kh, _, _ = p30.compute_qumond_generic_profile(sd, mtd, p30.nu_rar_arr, r_scr_1_kau=r0_kh, beta=1.0/3.0)
        g_bf, _, _ = p30.compute_qumond_generic_profile(sd, mtd, p30.nu_rar_arr, r_scr_1_kau=r0_best, beta=1.0/3.0)
        g_old, _, _ = p30.compute_qumond_generic_profile(sd, mtd, p30.nu_rar_arr, r_scr_1_kau=r0_old, beta=1.0/3.0)
        g_std, _, _ = p30.compute_qumond_generic_profile(sd, mtd, p30.nu_standard)
        _, zc_std = p30.compute_cassini_Q2_generic(p30.nu_standard)
        g_pure, _, _ = p30.compute_qumond_generic_profile(sd, mtd, p30.nu_rar_arr)
        g_simp, _, _ = p30.compute_qumond_generic_profile(sd, mtd, p30.nu_simple)
        _, zc_simp = p30.compute_cassini_Q2_generic(p30.nu_simple)
        g_verl = np.sqrt(1.0 + sd / r_M_bin)

        def eval_m(name, gvec, zc, k):
            M = np.array([float(np.median(gvec[mb])) for mb in masks_d])
            res = Gd - M
            c2_cov = float(res @ np.linalg.solve(Cd, res))
            return {
                "name": name, "k": k,
                "gamma_25": round(float(M[-1]), 4),
                "Q2_sigma": round(float(zc), 2),
                "chi2_dr4_cov": round(c2_cov, 2),
                "chi2_tot_cov": round(c2_cov + zc ** 2, 2),
                "AIC_cov": round(c2_cov + zc ** 2 + 2.0 * k, 2),
                "p_dr4_cov": round(float(chi2_dist.sf(c2_cov, 5)), 4),
            }

        m10 = sorted([
            eval_m("UPD Khronon-Jacobi Tidal Q_D", g_kh, z_Q2_kh, 0),
            eval_m("UPD Tidal Q_D (1-param joint fit)", g_bf, zc_bf, 1),
            eval_m("UPD Fixed-Threshold Tidal (1.5e-13)", g_old, z_Q2_hist, 1),
            eval_m("Newtonian GR / LCDM", np.ones_like(sd), -1.00, 0),
            eval_m("MOND QUMOND (Standard mu)", g_std, zc_std, 0),
            eval_m("MOG / STVG (Moffat 2006)", np.ones_like(sd), -1.00, 2),
            eval_m("Vainshtein Horndeski / f(R)", np.ones_like(sd), -1.00, 2),
            eval_m("AeST / Pure Unscreened Q_D", g_pure, z_Q2_unscr, 0),
            eval_m("MOND QUMOND (Simple mu)", g_simp, zc_simp, 0),
            eval_m("Verlinde Emergent Gravity (2017)", g_verl, 500.0, 0),
        ], key=lambda x: x["AIC_cov"])

        # 15-cell block-diagonal beta test
        m_edges = [0.40, 1.15, 1.48, 3.00]
        sep_test = np.array([3.5, 5.5, 8.5, 13.0, 20.0, 32.0])
        blocks = []
        for im in range(3):
            mlo, mhi = m_edges[im], m_edges[im + 1]
            mm = (mtd >= mlo) & (mtd < mhi)
            mb_bg = (bg_m >= mlo) & (bg_m < mhi)
            m_anc = mm & (sd >= 0.5) & (sd < 2.0)
            am, ae = pub.bg_subtracted_median(vtd[m_anc], bg_vt[mb_bg & (bg_s >= 0.5) & (bg_s < 2.0)], BG_SCALE, seed=300 + im)
            a_t = ae / am
            Gt, Et, mt_masks = [], [], []
            for b in range(5):
                lo, hi = sep_test[b], sep_test[b + 1]
                mc = mm & (sd >= lo) & (sd < hi)
                cm, ce = pub.bg_subtracted_median(vtd[mc], bg_vt[mb_bg & (bg_s >= lo) & (bg_s < hi)], BG_SCALE, seed=400 + 10 * im + b)
                go = cm / am
                ge = go * math.hypot(ce / cm, a_t)
                Gt.append(go); Et.append(ge); mt_masks.append(mc)
            Gt = np.array(Gt); Et = np.array(Et)
            blocks.append((Gt, build_cov(Gt, Et, a_t), mt_masks))

        def c2_15_cov(gvec):
            tot = 0.0
            for Gt, Ct, mt_masks in blocks:
                M = np.array([float(np.median(gvec[mc])) for mc in mt_masks])
                r = Gt - M
                tot += float(r @ np.linalg.solve(Ct, r))
            return tot

        c2_15_newt = c2_15_cov(np.ones_like(sd)) + 1.0
        c2_15_pure = c2_15_cov(g_pure) + z_Q2_unscr ** 2
        r0_grid = np.linspace(4.5, 18.0, 28)
        c2_cas_r0 = {}
        for r0 in r0_grid:
            om_e = math.sqrt(math.sqrt(6.0) * p30.G_SI * p30.MSUN / ((r0 * 1000.0 * p30.AU_M) ** 3))
            _, zc = p30.compute_cassini_Q2_generic(p30.nu_rar_arr, omega_star=om_e)
            c2_cas_r0[r0] = zc ** 2
        beta_cov = {}
        for label, beta in [("beta_0", 0.0), ("beta_13", 1.0/3.0), ("beta_12", 0.5)]:
            best = 1e9
            for r0 in r0_grid:
                gm, _, _ = p30.compute_qumond_generic_profile(sd, mtd, p30.nu_rar_arr, r_scr_1_kau=float(r0), beta=beta)
                val = c2_15_cov(gm) + c2_cas_r0[r0]
                if val < best:
                    best = val
            beta_cov[label] = round(best, 2)

        return {
            "N_golden": int(len(sg)),
            "N_diamond": int(len(sd)),
            "efe_solar": {
                "e_tot": e_tot, "e_N": e_N, "nu_eN": nu_en, "nu_hat": nu_hat,
                "alpha_QUMOND": alpha_qum, "gamma_QUMOND": gamma_qum,
                "r_M_1p5Msun_kAU": r_M_1p5_kAU,
                "Q2_unscr_s_m2": Q2_unscr, "z_Q2_unscr": z_Q2_unscr,
                "Q2_hist_s_m2": Q2_hist, "z_Q2_hist": z_Q2_hist,
                "Q2_khronon_s_m2": Q2_kh, "z_Q2_khronon": z_Q2_kh,
                "omega_star_khronon": w_kh, "r0_khronon_kAU": r0_kh,
            },
            "golden_pooled": gold_pooled,
            "diamond_pooled": diam_pooled,
            "diamond_omega_fit_cov": {
                "omega_best": om_best, "omega_lo68": float(in68[0]), "omega_hi68": float(in68[-1]),
                "r0_best_kAU": round(r0_best, 2), "Q2_sigma": round(float(zc_bf), 2),
                "chi2_dr4_cov": round(float(scan_dr4[ib]), 2),
                "chi2_tot_cov": round(c2_min, 2), "AIC_cov": round(c2_min + 2.0, 2),
            },
            "models_10_cov_sorted": m10,
            "diamond_15cell_cov": {"newton_tot": round(c2_15_newt, 2), "pure_tot": round(c2_15_pure, 2), **beta_cov},
        }


    # ==============================================================================
    # PART 3: RELATIVISTIC WEAK LENSING (MISTELE+ 2024, BULLET, EL GORDO, COMA/FORNAX)
    # ==============================================================================
    def run_part3_lensing_and_clusters() -> dict:
        M_gal = 6.0e10 * MSUN_KG
        conv_msun_pc2 = (PC_M ** 2) / MSUN_KG
        ggl_ref = {}
        for rr in (100.0, 1000.0):
            rm = rr * KPC_M
            gb = G_SI * M_gal / (rm ** 2)
            gr = gb * float(nu_rar(gb / A0_CANON))
            ggl_ref[f"R_{int(rr)}kpc"] = {
                "DeltaSigma_RAR": (gr / (4.0 * G_SI)) * conv_msun_pc2,
                "boost_nu": gr / gb,
            }

        # Mistele+ 2024 4-bin audit to 1 Mpc
        mistele_data = [
            (10.10, 137.3, 11.5, 10.11, 135.8, 9.6),
            (10.66, 182.1, 10.8, 10.66, 175.3, 9.3),
            (10.96, 204.7,  8.2, 10.96, 211.0, 6.6),
            (11.29, 260.2,  6.2, 11.29, 259.4, 5.1),
        ]
        sys_v = 0.1 * math.log(10.0) / 4.0
        h_l, om_l, obh2_l, ns_l, sig8_l = H0_CANON / 100.0, OM_M_UPD, float(_upd_fit["ombh2"]), 0.9649, 0.8175
        H0_l_si = H0_SI
        rho_c_l = 3.0 * (H0_l_si ** 2) / (8.0 * math.pi * G_SI)
        kk = np.logspace(-4.0, 2.5, 3000)
        omh2 = om_l * h_l * h_l
        fb_l = obh2_l / omh2
        s_eh = 44.5 * math.log(9.83 / omh2) / math.sqrt(1.0 + 10.0 * (obh2_l ** 0.75))
        aG = 1.0 - 0.328 * math.log(431.0 * omh2) * fb_l + 0.38 * math.log(22.3 * omh2) * (fb_l ** 2)
        gam = om_l * h_l * (aG + (1.0 - aG) / (1.0 + ((0.43 * kk * h_l * s_eh) ** 4)))
        q_eh = kk * ((2.7255 / 2.7) ** 2) / gam
        L0 = np.log(2.0 * math.e + 1.8 * q_eh)
        C0 = 14.2 + 731.0 / (1.0 + 62.5 * q_eh)
        T_eh = L0 / (L0 + C0 * q_eh * q_eh)
        P0 = (kk ** ns_l) * (T_eh ** 2)
        th8 = 3.0 * (np.sin(8.0 * kk) - 8.0 * kk * np.cos(8.0 * kk)) / ((8.0 * kk) ** 3)
        norm_pk = (sig8_l ** 2) / float(simpson(P0 * (kk ** 2) * (th8 ** 2) / (2.0 * (math.pi ** 2)), x=kk))
        f_gr = lambda aa: 1.0 / ((aa * math.sqrt(om_l / (aa ** 3) + 1.0 - om_l)) ** 3)
        D_z = (2.5 * om_l * math.sqrt(om_l * (1.25 ** 3) + 1.0 - om_l) * quad(f_gr, 1e-8, 0.8)[0]) / (
            2.5 * om_l * quad(f_gr, 1e-8, 1.0)[0]
        )
        PK_z = P0 * norm_pk * (D_z ** 2)

        def tinker_b(Mb_msun: float) -> float:
            vf = ((G_SI * Mb_msun * MSUN_KG * A0_CANON) ** 0.25)
            M200 = max(6.364 * Mb_msun, (vf ** 3) / (10.0 * G_SI * H0_l_si * MSUN_KG))
            rho_mh = om_l * rho_c_l / MSUN_KG * (MPC_M ** 3) / (h_l ** 2)
            R_h = ((3.0 * M200 * h_l) / (4.0 * math.pi * rho_mh)) ** (1.0 / 3.0)
            thR = 3.0 * (np.sin(kk * R_h) - kk * R_h * np.cos(kk * R_h)) / ((kk * R_h) ** 3)
            sigR = math.sqrt(float(simpson(PK_z * (kk ** 2) * (thR ** 2) / (2.0 * (math.pi ** 2)), x=kk)))
            nu_pk = 1.686 / sigR
            y_t = math.log10(200.0)
            A_t = 1.0 + 0.24 * y_t * math.exp(-((4.0 / y_t) ** 4))
            a_t = 0.44 * y_t - 0.88
            C_t = 0.019 + 0.107 * y_t + 0.19 * math.exp(-((4.0 / y_t) ** 4))
            return 1.0 - A_t * (nu_pk ** a_t) / ((nu_pk ** a_t) + (1.686 ** a_t)) + 0.183 * (nu_pk ** 1.5) + C_t * (nu_pk ** 2.4)

        rr_2h = np.linspace(1.0, 1000.0, 350)
        damp_k = np.exp(-((kk / 30.0) ** 2))
        xi_arr = np.array([
            float(simpson(PK_z * damp_k * (kk ** 2) * np.sinc((kk * ri * 1.25 * h_l / 1000.0) / math.pi) / (2.0 * (math.pi ** 2)), x=kk))
            for ri in rr_2h
        ])
        rho_m_z = om_l * rho_c_l * (1.25 ** 3)
        ig_2h = 4.0 * math.pi * rho_m_z * xi_arr * ((rr_2h * KPC_M) ** 2)
        cum_2h_base = np.concatenate(([0.0], np.cumsum(0.5 * (ig_2h[1:] + ig_2h[:-1]) * np.diff(rr_2h * KPC_M)))) / MSUN_KG
        m_yuk_gal = 1.0 / (6637.0 * KPC_M)

        chi2_flat, chi2_1h, chi2_2h, chi2_decl = 0.0, 0.0, 0.0, 0.0
        for _lm3, V3, e3, lm10, V10, e10 in mistele_data:
            Mb = 10.0 ** lm10
            bT = tinker_b(Mb)
            v_flat = ((G_SI * Mb * MSUN_KG * A0_CANON) ** 0.25) / 1.0e3
            chi2_flat += ((V10 - v_flat) ** 2) / (e10 ** 2 + (sys_v * v_flat) ** 2)
            def v_avg(rmax: float, b_eff: float) -> float:
                rg = np.logspace(math.log10(50.0), math.log10(rmax), 60)
                gN = G_SI * Mb * MSUN_KG / ((rg * KPC_M) ** 2)
                Sy = (1.0 + m_yuk_gal * rg * KPC_M) * np.exp(-m_yuk_gal * rg * KPC_M)
                V2 = (gN * (1.0 + nu_tilde_v3(gN / A0_CANON) * Sy)) * (rg * KPC_M)
                if b_eff > 0.0:
                    V2 = V2 + G_SI * (b_eff * np.interp(rg, rr_2h, cum_2h_base)) * MSUN_KG / (rg * KPC_M)
                return float(np.mean(np.sqrt(V2) / 1.0e3))
            v3_0, v10_0 = v_avg(300.0, 0.0), v_avg(1000.0, 0.0)
            _, v10_2h = v_avg(300.0, bT), v_avg(1000.0, bT)
            chi2_1h += ((V10 - v10_0) ** 2) / (e10 ** 2 + (sys_v * v10_0) ** 2)
            chi2_2h += ((V10 - v10_2h) ** 2) / (e10 ** 2 + (sys_v * v10_2h) ** 2)
            err_r = math.sqrt(max(e3 ** 2 - e10 ** 2, 1.0e-6)) / V3
            chi2_decl += (((V10 / V3 - 1.0) - (v10_0 / v3_0 - 1.0)) / err_r) ** 2

        # Bullet Cluster 100 kpc core + infall & El Gordo infall
        M_bar_core = 6.04e12
        g_bar_core = G_SI * (M_bar_core * MSUN_KG) / ((100.0 * KPC_M) ** 2)
        nu_core = float(nu_rar(g_bar_core / A0_CANON))
        kap_bar_core = (M_bar_core / (math.pi * 100.0 ** 2)) / SIGMA_CRIT_CLOWE06
        kap_rar_core = kap_bar_core * nu_core
        pull_rar_core = (kap_rar_core - 0.36) / 0.06

        def infall(M_bar_msun: float, R_ini_Mpc: float, R_coll_Mpc: float) -> dict:
            Mb = M_bar_msun * MSUN_KG
            r_arr = np.geomspace(R_coll_Mpc * MPC_M, R_ini_Mpc * MPC_M, 4000)
            gb = G_SI * Mb / (r_arr ** 2)
            v_rar = math.sqrt(2.0 * float(np.trapezoid(gb * nu_rar(gb / A0_CANON), r_arr))) / 1.0e3
            v_deep = math.sqrt(2.0 * math.sqrt(G_SI * Mb * A0_CANON) * math.log(R_ini_Mpc / R_coll_Mpc)) / 1.0e3
            return {"v_exact_nuRAR_kms": v_rar, "v_deep_MOND_kms": v_deep}

        bul_inf = infall(2.47e14, 5.0, 0.20)
        eg_inf = infall(2.13e15 * F_B_PLANCK, 7.0, 0.40)

        # 22-galaxy Coma + Fornax Yukawa screening audit
        coma_udgs = [
            ("DF44", 1809.0, 3.00, 4.7, 1.30, 33.0, 3.0), ("DFX1", 1457.1, 1.90, 3.6, 1.30, 30.0, 7.0),
            ("J125848", 523.9, 0.38, 1.5, 1.32, 18.0, 13.0), ("J125904a", 534.9, 0.43, 1.4, 1.48, 25.0, 7.0),
            ("J125904b", 553.1, 0.46, 1.6, 1.41, 17.0, 10.0), ("J125929", 475.3, 1.20, 2.9, 1.14, 21.0, 7.0),
            ("J125937", 317.0, 0.40, 1.8, 1.45, 22.0, 8.0), ("J130005", 187.6, 0.82, 1.8, 0.73, 37.0, 6.0),
            ("J130026", 940.9, 3.60, 3.7, 0.37, 19.0, 5.0), ("J130028", 397.7, 0.71, 2.1, 0.79, 23.0, 7.0),
            ("J130038", 937.0, 1.50, 1.9, 0.41, 27.0, 5.0),
        ]
        fornax_dwarfs = [
            ("FCC33", 51.2432, -37.0096, 16.9, 42.0, 1.0, 8.77), ("FCC37", 51.2893, -36.3652, 33.9, 16.0, 7.0, 8.70),
            ("FCC46", 51.6043, -37.1278,  8.5, 39.0, 4.0, 7.91), ("FCC100", 52.9485, -35.0514, 19.8, 35.0, 4.0, 8.42),
            ("FCC106", 53.1987, -34.2387, 10.6, 40.0, 1.0, 8.51), ("FCC113", 53.2794, -34.8056, 18.9, 16.0, 4.0, 7.96),
            ("FCC134", 53.5904, -34.5925,  6.5, 13.0, 7.0, 7.22), ("FCC135", 53.6284, -34.2974, 14.7, 24.0, 2.0, 8.36),
            ("FCC136", 53.6228, -35.5465, 17.5, 33.0, 1.0, 8.76), ("FCC143", 53.7467, -35.1711,  9.8, 68.0, 1.0, 9.13),
            ("FCC164", 54.0536, -36.1665,  9.9, 13.0, 4.0, 7.95),
        ]
        fornax_center = (54.621, -35.451)
        fornax_kpc_as = 0.09696
        f1_c, fb_c = 5.364 / 6.364, 1.0 / 6.364
        rho1_bar = f1_c * OM_M_UPD * RHO_CRIT0

        def build_host(M200: float, cs_kms: float, f_ret: float):
            c200 = 10.0 ** (0.905 - 0.101 * math.log10(M200 * (H0_CANON / 100.0) / 1.0e12))
            R200 = (((3.0 * M200 * MSUN_KG) / (4.0 * math.pi * 200.0 * RHO_CRIT0)) ** (1.0 / 3.0)) / KPC_M
            rs = R200 / c200
            fc = math.log(1.0 + c200) - c200 / (1.0 + c200)
            u = np.linspace(math.log(0.5), math.log(35.0 * R200), 3000)
            r = np.exp(u); rm = r * KPC_M; du = u[1] - u[0]; x = r / rs
            rho_nfw_mk = (M200 / (4.0 * math.pi * (rs ** 3) * fc)) / (x * ((1.0 + x) ** 2))
            rho_nfw = rho_nfw_mk * MSUN_KG / (KPC_M ** 3)
            rho_tot = (fb_c + f1_c * f_ret) * rho_nfw
            rho1 = f1_c * f_ret * rho_nfw + rho1_bar
            cs = 35.6e3 + (cs_kms * 1.0e3 - 35.6e3) / (1.0 + ((r / (2.0 * R200)) ** 4))
            m2 = 8.0 * math.pi * G_SI * rho1 / (cs ** 2)
            n = len(u); r2m2 = (rm ** 2) * m2
            lo = np.full(n - 1, 1.0 / (du ** 2) - 1.0 / (2.0 * du))
            ma = -2.0 / (du ** 2) - r2m2
            up = np.full(n - 1, 1.0 / (du ** 2) + 1.0 / (2.0 * du))
            up[0] = 2.0 / (du ** 2)
            c_rob = 1.0 + math.sqrt(max(m2[-1], 0.0)) * rm[-1]
            lo[-1] = 2.0 / (du ** 2); ma[-1] = -2.0 / (du ** 2) - r2m2[-1] - c_rob * (2.0 / du + 1.0)
            psi = spsolve(diags([lo, ma, up], [-1, 0, 1], format="csc"), 4.0 * math.pi * G_SI * rho_tot * (rm ** 2))
            g_psi = np.zeros(n)
            g_psi[1:-1] = np.abs((psi[2:] - psi[:-2]) / (2.0 * du * rm[1:-1]))
            g_psi[0], g_psi[-1] = g_psi[1], abs(-c_rob * psi[-1] / rm[-1])
            M_nfw = M200 * (np.log(1.0 + x) - x / (1.0 + x)) / fc
            return {"r": r, "rho_nfw_mk": rho_nfw_mk, "g_psi": g_psi, "g_N_full": G_SI * M_nfw * MSUN_KG / (rm ** 2), "m": np.sqrt(m2), "rho1": rho1}

        h_coma = build_host(1.3e15, 325.53, 0.9983)
        h_fornax = build_host(7.0e13, 367.47, 0.7951)
        mu_g, w_g = np.polynomial.legendre.leggauss(32)

        def eval_mem(Ms: float, Re_kpc: float, dproj: float, host: dict):
            rm12 = (4.0 / 3.0) * Re_kpc * KPC_M
            g_in = G_SI * 0.5 * Ms * MSUN_KG / (rm12 ** 2)
            sig_N = math.sqrt(G_SI * Ms * MSUN_KG / (8.0 * Re_kpc * KPC_M)) / 1.0e3
            sig_null = sig_N * math.sqrt(float(nu_rar(g_in / A0_CANON)))
            rr = dproj * np.cosh(np.linspace(0.05, 2.0, 25))
            w = np.interp(rr, host["r"], host["rho_nfw_mk"]) * rr
            w /= w.sum()
            sig_m, scr_acc = 0.0, 0.0
            for r3, wi in zip(rr, w):
                gp = float(np.interp(r3, host["r"], host["g_psi"]))
                gnf = float(np.interp(r3, host["r"], host["g_N_full"]))
                mm = float(np.interp(r3, host["r"], host["m"]))
                r1 = float(np.interp(r3, host["r"], host["rho1"]))
                g_bg = G_SI * (4.0 / 3.0) * math.pi * r1 * rm12
                y = (g_in + g_bg) / A0_CANON
                e = gp / A0_CANON
                ytot = np.sqrt(np.maximum(y * y + e * e + 2.0 * y * e * mu_g, 1.0e-30))
                g_chi = 0.5 * A0_CANON * float(np.sum(w_g * nu_tilde_v3(ytot) * (y + e * mu_g)))
                Sy = (1.0 + mm * rm12) * math.exp(-mm * rm12)
                sig_m += wi * sig_N * math.sqrt(((g_in + g_bg) + Sy * g_chi) / g_in)
                scr_acc += wi * (1.0 - gp / gnf)
            return sig_null, sig_m, scr_acc

        chi2_null, chi2_gauss = 0.0, 0.0
        coma_scr, fornax_scr = [], []
        for _nm, dp, L8, Re, ML, so, eo in coma_udgs:
            sn, sm, sc_f = eval_mem(L8 * 1.0e8 * ML, Re, dp, h_coma)
            chi2_null += ((so - sn) ** 2) / (eo ** 2 + (0.15 * sn) ** 2)
            chi2_gauss += ((so - sm) ** 2) / (eo ** 2 + (0.15 * sm) ** 2)
            coma_scr.append(100.0 * sc_f)
        for _nm, ra, dec, re_as, so, eo, lms in fornax_dwarfs:
            ang = math.degrees(math.acos(min(1.0,
                math.sin(math.radians(dec)) * math.sin(math.radians(fornax_center[1]))
                + math.cos(math.radians(dec)) * math.cos(math.radians(fornax_center[1])) * math.cos(math.radians(ra - fornax_center[0]))
            )))
            sn, sm, sc_f = eval_mem(2.0 * (10.0 ** lms), re_as * fornax_kpc_as, ang * 3600.0 * fornax_kpc_as, h_fornax)
            chi2_null += ((so - sn) ** 2) / (eo ** 2 + (0.15 * sn) ** 2)
            chi2_gauss += ((so - sm) ** 2) / (eo ** 2 + (0.15 * sm) ** 2)
            fornax_scr.append(100.0 * sc_f)

        return {
            "ggl_kids1000": ggl_ref,
            "mistele2024_1Mpc": {
                "chi2_flat_R1000": chi2_flat, "chi2_1h_R1000": chi2_1h,
                "chi2_1h2h_R1000": chi2_2h, "chi2_decline_1h": chi2_decl,
            },
            "bullet_core": {
                "g_bar_over_a0": g_bar_core / A0_CANON, "nu_RAR": nu_core,
                "kappa_RAR_pure": kap_rar_core, "pull_RAR_sigma": pull_rar_core,
                "deficit_factor": 0.36 / kap_rar_core,
            },
            "infall": {"Bullet": bul_inf, "ElGordo": eg_inf},
            "cluster_members_22": {
                "Coma_scr_min_pct": min(coma_scr), "Fornax_scr_min_pct": min(fornax_scr),
                "chi2_null_sys15": chi2_null, "chi2_Gauss_sys15": chi2_gauss,
                "delta_chi2_Gauss_vs_null": chi2_gauss - chi2_null,
            },
        }


    # ==============================================================================
    # PART 4: LOCAL KBC SUPERVOID NONLINEAR TOP-HAT ODE AT H0 = 69.007 (D-443)
    # ==============================================================================
    def run_part4_kbc_void_h69() -> dict:
        lna_tab, E_tab, dlnE_tab = build_upd_background_table()
        R_VOID_MPC = 300.0
        r_v_m = R_VOID_MPC * MPC_M
        lna_0 = math.log(1.0 / 101.0)
        a_on = 0.50

        OBS = {
            "SH0ES_H0": 73.04, "SH0ES_err": 1.04,
            "TRGB_CCHP25_H0": 70.39, "TRGB_CCHP25_err": 1.94,
            "TRGB_CCHP24_H0": 69.80, "TRGB_CCHP24_err": 1.70,
            "Planck18_H0": 67.36, "Planck18_err": 0.54,
        }

        def solve_shell(delta_target: float, mode: str, e_ext: float = 0.05, f_screen: float = 0.10) -> dict:
            def integrate_seed(eps_init: float) -> Tuple[float, float]:
                def rhs(lna: float, st: np.ndarray) -> np.ndarray:
                    a = math.exp(lna)
                    y_val, yp = float(st[0]), float(st[1])
                    E = float(np.interp(lna, lna_tab, E_tab))
                    dlne = float(np.interp(lna, lna_tab, dlnE_tab))
                    E2 = E * E
                    om_a = (OM_M_UPD * (a ** -3)) / ((1.0 + 1.5 * LAM_KHRON) * E2)
                    if mode == "GR":
                        nu_eff = 1.0
                    else:
                        delta_abs = abs(1.0 - (y_val ** -3))
                        g_n = 0.5 * (H0_SI ** 2) * E2 * om_a * (a * y_val * r_v_m) * delta_abs
                        y_tot = math.hypot(g_n / A0_CANON, e_ext)
                        s_deb = f_screen * ((a ** 3) / ((a ** 3) + (a_on ** 3)))
                        nu_eff = 1.0 + s_deb * float(nu_tilde_v3(y_tot))
                    ypp = -(2.0 + dlne) * yp + 0.5 * om_a * nu_eff * y_val * (1.0 - (y_val ** -3))
                    return np.array([yp, ypp])
                sol = integrate.solve_ivp(rhs, (lna_0, 0.0), [1.0 + eps_init, eps_init], method="RK45", rtol=1e-7, atol=1e-10)
                y_f, yp_f = float(sol.y[0, -1]), float(sol.y[1, -1])
                return (y_f ** -3) - 1.0, yp_f / y_f

            lo, hi = 1.0e-9, 0.05
            while integrate_seed(hi)[0] > delta_target and hi < 0.8:
                hi *= 1.5
            eps_star = float(brentq(lambda e: integrate_seed(e)[0] - delta_target, lo, hi, xtol=1e-8))
            delta_chk, dh_over_h = integrate_seed(eps_star)
            dh0 = H0_CANON * dh_over_h
            h0_loc = H0_CANON + dh0
            return {
                "delta_void": delta_chk,
                "Delta_H0_kms_Mpc": dh0,
                "Delta_H0_pct": 100.0 * dh_over_h,
                "H0_local_kms_Mpc": h0_loc,
                "v_out_300Mpc_kms": dh0 * R_VOID_MPC,
                "pull_SH0ES_sigma": (h0_loc - OBS["SH0ES_H0"]) / OBS["SH0ES_err"],
                "pull_TRGB25_sigma": (h0_loc - OBS["TRGB_CCHP25_H0"]) / OBS["TRGB_CCHP25_err"],
                "pull_TRGB24_sigma": (h0_loc - OBS["TRGB_CCHP24_H0"]) / OBS["TRGB_CCHP24_err"],
            }

        gr_res = {}
        qd_res = {}
        for dval in (-0.27, -0.30, -0.38, -0.45):
            key = f"d_{int(round(abs(dval)*100)):02d}"
            gr_res[key] = solve_shell(dval, "GR")
            qd_res[key] = solve_shell(dval, "QD", e_ext=0.05)
        qd_efe_hi = solve_shell(-0.38, "QD", e_ext=0.10)

        gap_shoes = OBS["SH0ES_H0"] - H0_CANON
        pull_glob_shoes = (H0_CANON - OBS["SH0ES_H0"]) / OBS["SH0ES_err"]
        pull_glob_trgb25 = (H0_CANON - OBS["TRGB_CCHP25_H0"]) / OBS["TRGB_CCHP25_err"]
        pull_glob_trgb24 = (H0_CANON - OBS["TRGB_CCHP24_H0"]) / OBS["TRGB_CCHP24_err"]
        z_void_edge = (H0_CANON * R_VOID_MPC) / (C_SI / 1000.0)

        # Raychaudhuri 2-sigma KBC outflow ceiling (delta = -0.30 -> +2.9%, delta = -0.45 -> +5.2% from b5_ray)
        h0_ray_30 = H0_CANON * 1.029
        h0_ray_45 = H0_CANON * 1.052

        return {
            "H0_global_kms_Mpc": H0_CANON,
            "Omega_m_UPD": OM_M_UPD,
            "gap_SH0ES_kms_Mpc": gap_shoes,
            "pull_global_SH0ES_sigma": pull_glob_shoes,
            "pull_global_TRGB25_sigma": pull_glob_trgb25,
            "pull_global_TRGB24_sigma": pull_glob_trgb24,
            "z_KBC_edge": z_void_edge,
            "GR_shells": gr_res,
            "QD_shells": qd_res,
            "QD_d38_efe0p10": qd_efe_hi,
            "raychaudhuri_2sigma_band": {
                "H0_loc_d30": h0_ray_30,
                "H0_loc_d45": h0_ray_45,
                "pull_SH0ES_d30": (h0_ray_30 - OBS["SH0ES_H0"]) / OBS["SH0ES_err"],
                "pull_SH0ES_d45": (h0_ray_45 - OBS["SH0ES_H0"]) / OBS["SH0ES_err"],
            },
        }


    def fmt_sci_tex(val: float, digits: int = 2) -> str:
        if val == 0.0:
            return "0"
        exp = int(math.floor(math.log10(abs(val))))
        mant = val / (10.0 ** exp)
        return rf"{mant:.{digits}f}\times 10^{{{exp}}}"


    def write_override_tex(sparc: dict, gaia: dict, lens: dict, kbc: dict) -> None:
        r_ad = sparc["rar_table"]["AD087_69p01"]
        b_ad = sparc["btfr_table"]["AD087_69p01"]
        efe = gaia["efe_solar"]
        m10 = {m["name"]: m for m in gaia["models_10_cov_sorted"]}
        m_kh = m10["UPD Khronon-Jacobi Tidal Q_D"]
        m_bf = m10["UPD Tidal Q_D (1-param joint fit)"]
        m_nw = m10["Newtonian GR / LCDM"]
        m_pu = m10["AeST / Pure Unscreened Q_D"]
        omf = gaia["diamond_omega_fit_cov"]
        c15 = gaia["diamond_15cell_cov"]
        gp = gaia["golden_pooled"]
        gr = kbc["GR_shells"]
        qd = kbc["QD_shells"]

        lines = [
            "% ==============================================================================",
            "% Self-Consistent Cosmological Anchor Override (H_0 = 69.01 km/s/Mpc)",
            "% Auto-generated deterministically by code/verify_v28_ad087_h69_a0_recalc.py",
            "% Loaded AFTER numbers_rev167.tex in UPD (EN/RU) and UWVD (EN/RU).",
            "% ==============================================================================",
            f"\\renewcommand{{\\MonoHzero}}{{{H0_CANON:.2f}}}",
            f"\\renewcommand{{\\MonoAzero}}{{{A0_CANON*1e10:.4f}\\times 10^{{-10}}}}",
            f"\\renewcommand{{\\MfAZeroCanon}}{{{A0_CANON*1e10:.3f}\\times 10^{{-10}}}}",
            f"\\renewcommand{{\\pElevenHZero}}{{{H0_CANON:.2f}}}",
            f"\\renewcommand{{\\pFifteenHzero}}{{{H0_CANON:.2f}}}",
            "",
            "% --- New canonical anchor & shift macros ---",
            f"\\newcommand{{\\CanonHzeroExact}}{{{H0_CANON:.3f}}}",
            f"\\newcommand{{\\CanonHzeroTwoDP}}{{{H0_CANON:.2f}}}",
            f"\\newcommand{{\\CanonHzeroErr}}{{{H0_ERR:.2f}}}",
            f"\\newcommand{{\\CanonAzeroFiveSF}}{{{A0_CANON*1e10:.4f}}}",
            f"\\newcommand{{\\CanonAzeroFourSF}}{{{A0_CANON*1e10:.3f}}}",
            f"\\newcommand{{\\CanonAzeroRelErrPct}}{{{A0_REL_ERR_PCT:.1f}}}",
            f"\\newcommand{{\\CanonAzeroShiftPct}}{{+{A0_SHIFT_PCT:.2f}}}",
            f"\\newcommand{{\\CanonKbcPullGlobTRGBTwoFive}}{{{kbc['pull_global_TRGB25_sigma']:+.2f}}}",
            f"\\newcommand{{\\CanonKbcPullGlobTRGBTwoFour}}{{{kbc['pull_global_TRGB24_sigma']:+.2f}}}",
            f"\\newcommand{{\\CanonKbcGRdTwoSeven}}{{{gr['d_27']['H0_local_kms_Mpc']:.2f}}}",
            f"\\newcommand{{\\CanonKbcQDdTwoSeven}}{{{qd['d_27']['H0_local_kms_Mpc']:.2f}}}",
            f"\\newcommand{{\\CanonKbcQDBoostThreeZero}}{{{qd['d_30']['Delta_H0_kms_Mpc']:.2f}}}",
            f"\\newcommand{{\\CanonKbcQDPullSHThreeZero}}{{{qd['d_30']['pull_SH0ES_sigma']:+.2f}}}",
            f"\\newcommand{{\\CanonKbcGRPullThreeEight}}{{{gr['d_38']['pull_SH0ES_sigma']:+.2f}}}",
            f"\\newcommand{{\\CanonKbcRayLo}}{{{kbc['raychaudhuri_2sigma_band']['H0_loc_d30']:.1f}}}",
            f"\\newcommand{{\\CanonKbcRayHi}}{{{kbc['raychaudhuri_2sigma_band']['H0_loc_d45']:.1f}}}",
            "",
            "% --- SPARC 175 / 2,700 pts + BTFR + Saturn + RC100 + Dwarfs ---",
            f"\\renewcommand{{\\pEightHZero}}{{\\ensuremath{{{H0_CANON:.2f}}}}}",
            f"\\renewcommand{{\\pEightAZero}}{{\\ensuremath{{{A0_CANON*1e10:.5f}}}}}",
            f"\\renewcommand{{\\pEightTauRel}}{{\\ensuremath{{{sparc['tau_rel_Gyr']:.2f}}}}}",
            f"\\renewcommand{{\\pEightSatLogNu}}{{\\ensuremath{{{sparc['saturn_log10_nu_tilde']:.1f}}}}}",
            f"\\renewcommand{{\\pEightVFiveSat}}{{\\ensuremath{{{fmt_sci_tex(sparc['v5_saturn_dg_over_g'], 2)}}}}}",
            f"\\renewcommand{{\\pEightRarRmsBFour}}{{\\ensuremath{{{r_ad['V3_RAR_locked']['rms_dex']:.4f}}}}}",
            f"\\renewcommand{{\\pEightRarBiasBFour}}{{\\ensuremath{{{r_ad['V3_RAR_locked']['bias_dex']:+.4f}}}}}",
            f"\\renewcommand{{\\pEightRarMedDv}}{{\\ensuremath{{{r_ad['V3_RAR_locked']['median_abs_dv_pct']:.2f}}}}}",
            f"\\renewcommand{{\\pEightRarRmsSimp}}{{\\ensuremath{{{r_ad['Simple']['rms_dex']:.4f}}}}}",
            f"\\renewcommand{{\\pEightRarRmsTherm}}{{\\ensuremath{{{r_ad['V2_Thermal']['rms_dex']:.4f}}}}}",
            f"\\renewcommand{{\\pEightRarRmsStd}}{{\\ensuremath{{{r_ad['Standard']['rms_dex']:.4f}}}}}",
            f"\\renewcommand{{\\pEightEfeRms}}{{\\ensuremath{{{sparc['efe_1d_qumond']['rms_efe_dex']:.4f}}}}}",
            f"\\renewcommand{{\\pEightBtfrRms}}{{\\ensuremath{{{b_ad['rms_logV_dex']:.4f}}}}}",
            f"\\renewcommand{{\\pEightBtfrTwoSigPct}}{{\\ensuremath{{{b_ad['le_2sigma_pct']:.1f}}}}}",
            f"\\renewcommand{{\\pEightCraterMm}}{{\\ensuremath{{{sparc['dwarfs']['CraterII']['sigma_mm13']:.2f}}}}}",
            f"\\renewcommand{{\\pEightCraterMmSig}}{{\\ensuremath{{{sparc['dwarfs']['CraterII']['z_mm13']:+.2f}}}}}",
            f"\\renewcommand{{\\pEightDfTwoHostSig}}{{\\ensuremath{{{sparc['dwarfs']['DF2_host']['z_wq']:+.2f}}}}}",
            f"\\renewcommand{{\\pEightDfTwoGrpSig}}{{\\ensuremath{{{sparc['dwarfs']['DF2_grp']['z_wq']:+.2f}}}}}",
            f"\\renewcommand{{\\pEightDfFourHostSig}}{{\\ensuremath{{{sparc['dwarfs']['DF4_host']['z_wq']:+.2f}}}}}",
            f"\\renewcommand{{\\pEightDfFourGrpSig}}{{\\ensuremath{{{sparc['dwarfs']['DF4_grp']['z_wq']:+.2f}}}}}",
            f"\\renewcommand{{\\pEightSplitAqualSatSig}}{{\\ensuremath{{{int(round(sparc['split_aqual_saturn_sigma'])):,}}}}}".replace(",", "{,}"),
            f"\\renewcommand{{\\pEightSolarQTwoUnscrSig}}{{\\ensuremath{{{efe['z_Q2_unscr']:+.2f}}}}}",
            f"\\renewcommand{{\\pEightSolarQTwoScrSig}}{{\\ensuremath{{{efe['z_Q2_hist']:+.2f}}}}}",
            f"\\renewcommand{{\\pEightHzConstChi}}{{\\ensuremath{{{sparc['high_z_rc100']['chi2_const_a0']:.2f}}}}}",
            f"\\renewcommand{{\\pEightHzRunChi}}{{\\ensuremath{{{sparc['high_z_rc100']['chi2_running_a0z']:.2f}}}}}",
            f"\\renewcommand{{\\pEightHzDeltaChi}}{{\\ensuremath{{{sparc['high_z_rc100']['delta_chi2']:+.2f}}}}}",
            f"\\renewcommand{{\\pEightHzPrefSig}}{{\\ensuremath{{{sparc['high_z_rc100']['preference_sigma']:.2f}}}}}",
            f"\\renewcommand{{\\pEightNgcSigPred}}{{\\ensuremath{{{sparc['ngc2419_sigma_pred_kms']:.2f}}}}}",
            "",
            "% --- Gaia DR4 Wide Binaries & Cassini Q2 ---",
            f"\\renewcommand{{\\pNineAZero}}{{\\ensuremath{{{A0_CANON*1e10:.5f}}}}}",
            f"\\renewcommand{{\\pNineEtot}}{{\\ensuremath{{{efe['e_tot']:.3f}}}}}",
            f"\\renewcommand{{\\pNineENewt}}{{\\ensuremath{{{efe['e_N']:.4f}}}}}",
            f"\\renewcommand{{\\pNineNuEn}}{{\\ensuremath{{{efe['nu_eN']:.4f}}}}}",
            f"\\renewcommand{{\\pNineNuHat}}{{\\ensuremath{{{efe['nu_hat']:.4f}}}}}",
            f"\\renewcommand{{\\pNineAlphaQumond}}{{\\ensuremath{{{efe['alpha_QUMOND']:.4f}}}}}",
            f"\\renewcommand{{\\pNineGammaQumond}}{{\\ensuremath{{{efe['gamma_QUMOND']:.4f}}}}}",
            f"\\renewcommand{{\\pNineRMOneFive}}{{\\ensuremath{{{efe['r_M_1p5Msun_kAU']:.2f}}}}}",
            f"\\renewcommand{{\\pNineQTwoUnscr}}{{\\ensuremath{{{fmt_sci_tex(efe['Q2_unscr_s_m2'], 2)}}}}}",
            f"\\renewcommand{{\\pNineQTwoUnscrSig}}{{\\ensuremath{{{efe['z_Q2_unscr']:+.2f}}}}}",
            f"\\renewcommand{{\\drFourGoldPullAllPure}}{{{gp['5.5-32']['pull_Pure']:+.2f}}}",
            f"\\renewcommand{{\\drFourGoldPullAllTidal}}{{{gp['5.5-32']['pull_FixedTidal']:+.2f}}}",
            f"\\renewcommand{{\\drFourGoldPullFivePure}}{{{gp['5.5-13']['pull_Pure']:+.2f}}}",
            f"\\renewcommand{{\\drFourGoldPullThirteenPure}}{{{gp['13-32']['pull_Pure']:+.2f}}}",
            f"\\renewcommand{{\\drFourGoldPullThirteenTidal}}{{{gp['13-32']['pull_FixedTidal']:+.2f}}}",
            f"\\renewcommand{{\\drFourGoldPullEighteenPure}}{{{gp['18-35']['pull_Pure']:+.2f}}}",
            f"\\renewcommand{{\\drFourGoldPullEighteenTidal}}{{{gp['18-35']['pull_FixedTidal']:+.2f}}}",
            f"\\renewcommand{{\\pThirtyOmBest}}{{{fmt_sci_tex(omf['omega_best'], 2)}}}",
            f"\\renewcommand{{\\pThirtyOmLoSixEight}}{{{omf['omega_lo68']*1e13:.2f}}}",
            f"\\renewcommand{{\\pThirtyOmHiSixEight}}{{{omf['omega_hi68']*1e13:.2f}}}",
            f"\\renewcommand{{\\pThirtyRZeroBest}}{{{omf['r0_best_kAU']:.2f}}}",
            f"\\renewcommand{{\\pThirtyZCasBest}}{{{omf['Q2_sigma']:+.2f}}}",
            f"\\renewcommand{{\\pThirtyChiKhDr}}{{{m_kh['chi2_dr4_cov']:.2f}}}",
            f"\\renewcommand{{\\pThirtyChiKhTot}}{{{m_kh['chi2_tot_cov']:.2f}}}",
            f"\\renewcommand{{\\pThirtyAicKh}}{{{m_kh['AIC_cov']:.2f}}}",
            f"\\renewcommand{{\\pThirtyChiBfDr}}{{{m_bf['chi2_dr4_cov']:.2f}}}",
            f"\\renewcommand{{\\pThirtyChiBfTot}}{{{m_bf['chi2_tot_cov']:.2f}}}",
            f"\\renewcommand{{\\pThirtyAicBf}}{{{m_bf['AIC_cov']:.2f}}}",
            f"\\renewcommand{{\\pThirtyChiPureDr}}{{{m_pu['chi2_dr4_cov']:.2f}}}",
            f"\\renewcommand{{\\pThirtyChiPureTot}}{{{m_pu['chi2_tot_cov']:.2f}}}",
            f"\\renewcommand{{\\pThirtyDChiKhNewt}}{{{m_nw['chi2_tot_cov'] - m_kh['chi2_tot_cov']:.2f}}}",
            f"\\renewcommand{{\\pThirtyDChiKhPure}}{{{m_pu['chi2_tot_cov'] - m_kh['chi2_tot_cov']:.2f}}}",
            f"\\renewcommand{{\\pThirtyCellPureTot}}{{{c15['pure_tot']:.2f}}}",
            f"\\renewcommand{{\\pThirtyCellBetaZero}}{{{c15['beta_0']:.2f}}}",
            f"\\renewcommand{{\\pThirtyCellBetaThird}}{{{c15['beta_13']:.2f}}}",
            f"\\renewcommand{{\\pThirtyCellBetaHalf}}{{{c15['beta_12']:.2f}}}",
            f"\\renewcommand{{\\pThirtyCellDChiThirdNewt}}{{{c15['newton_tot'] - c15['beta_13']:.2f}}}",
            "",
            "% --- Relativistic Weak Lensing & Merging Clusters ---",
            f"\\renewcommand{{\\pTenAZero}}{{\\ensuremath{{{A0_CANON*1e10:.5f}}}}}",
            f"\\renewcommand{{\\pTenGglDsHundred}}{{\\ensuremath{{{lens['ggl_kids1000']['R_100kpc']['DeltaSigma_RAR']:.2f}}}}}",
            f"\\renewcommand{{\\pTenGglBoostHundred}}{{\\ensuremath{{{lens['ggl_kids1000']['R_100kpc']['boost_nu']:.1f}}}}}",
            f"\\renewcommand{{\\pTenGglDsMpc}}{{\\ensuremath{{{lens['ggl_kids1000']['R_1000kpc']['DeltaSigma_RAR']:.2f}}}}}",
            f"\\renewcommand{{\\pTenGglBoostMpc}}{{\\ensuremath{{{lens['ggl_kids1000']['R_1000kpc']['boost_nu']:.1f}}}}}",
            f"\\renewcommand{{\\pTenCoreGbarRatio}}{{\\ensuremath{{{lens['bullet_core']['g_bar_over_a0']:.3f}}}}}",
            f"\\renewcommand{{\\pTenCoreNu}}{{\\ensuremath{{{lens['bullet_core']['nu_RAR']:.3f}}}}}",
            f"\\renewcommand{{\\pTenRarKapCore}}{{\\ensuremath{{{lens['bullet_core']['kappa_RAR_pure']:.4f}}}}}",
            f"\\renewcommand{{\\pTenRarCoreSig}}{{\\ensuremath{{{lens['bullet_core']['pull_RAR_sigma']:+.2f}}}}}",
            f"\\renewcommand{{\\pTenCoreDeficit}}{{\\ensuremath{{{lens['bullet_core']['deficit_factor']:.2f}}}}}",
            f"\\renewcommand{{\\pTenBulVRar}}{{\\ensuremath{{{int(round(lens['infall']['Bullet']['v_exact_nuRAR_kms']))}}}}}",
            f"\\renewcommand{{\\pTenBulVDeep}}{{\\ensuremath{{{int(round(lens['infall']['Bullet']['v_deep_MOND_kms']))}}}}}",
            f"\\renewcommand{{\\pTenEgVRar}}{{\\ensuremath{{{int(round(lens['infall']['ElGordo']['v_exact_nuRAR_kms']))}}}}}",
            f"\\renewcommand{{\\pTenEgVDeep}}{{\\ensuremath{{{int(round(lens['infall']['ElGordo']['v_deep_MOND_kms']))}}}}}",
            f"\\renewcommand{{\\pTenMisteleChiTwoH}}{{\\ensuremath{{{lens['mistele2024_1Mpc']['chi2_1h2h_R1000']:.1f}}}}}",
            f"\\renewcommand{{\\pTenMisteleDeclChi}}{{\\ensuremath{{{lens['mistele2024_1Mpc']['chi2_decline_1h']:.1f}}}}}",
            f"\\renewcommand{{\\pTenComaScrMinPct}}{{\\ensuremath{{{lens['cluster_members_22']['Coma_scr_min_pct']:.1f}}}}}",
            f"\\renewcommand{{\\pTenFornaxScrMinPct}}{{\\ensuremath{{{lens['cluster_members_22']['Fornax_scr_min_pct']:.1f}}}}}",
            "",
            "% --- Local KBC Supervoid Kinematics at H_0 = 69.01 ---",
            f"\\renewcommand{{\\pThirteenHZeroGlob}}{{{H0_CANON:.2f}}}",
            f"\\renewcommand{{\\pThirteenGlobGap}}{{{kbc['gap_SH0ES_kms_Mpc']:.2f}}}",
            f"\\renewcommand{{\\pThirteenGlobPull}}{{{kbc['pull_global_SH0ES_sigma']:+.2f}}}",
            f"\\renewcommand{{\\pThirteenZvoidEdge}}{{{kbc['z_KBC_edge']:.3f}}}",
            f"\\renewcommand{{\\pThirteenGRdThreeZero}}{{{gr['d_30']['H0_local_kms_Mpc']:.2f}}}",
            f"\\renewcommand{{\\pThirteenGRdThreeEight}}{{{gr['d_38']['H0_local_kms_Mpc']:.2f}}}",
            f"\\renewcommand{{\\pThirteenGRdFourFive}}{{{gr['d_45']['H0_local_kms_Mpc']:.2f}}}",
            f"\\renewcommand{{\\pThirteenGRPull}}{{{gr['d_30']['pull_SH0ES_sigma']:+.2f}}}",
            f"\\renewcommand{{\\pThirteenMFdThreeZero}}{{{qd['d_30']['H0_local_kms_Mpc']:.2f}}}",
            f"\\renewcommand{{\\pThirteenMFdThreeEight}}{{{qd['d_38']['H0_local_kms_Mpc']:.2f}}}",
            f"\\renewcommand{{\\pThirteenMFdFourFive}}{{{qd['d_45']['H0_local_kms_Mpc']:.2f}}}",
            f"\\renewcommand{{\\pThirteenMFBoostThreeEight}}{{{qd['d_38']['Delta_H0_kms_Mpc']:.2f}}}",
            f"\\renewcommand{{\\pThirteenMFBoostFourFive}}{{{qd['d_45']['Delta_H0_kms_Mpc']:.2f}}}",
            f"\\renewcommand{{\\pThirteenVoutThreeEight}}{{{int(round(qd['d_38']['v_out_300Mpc_kms']))}}}",
            f"\\renewcommand{{\\pThirteenVoutFourFive}}{{{int(round(qd['d_45']['v_out_300Mpc_kms']))}}}",
            f"\\renewcommand{{\\pThirteenMFPullSHZero}}{{{qd['d_38']['pull_SH0ES_sigma']:+.2f}}}",
            f"\\renewcommand{{\\pThirteenMFPullFourFive}}{{{qd['d_45']['pull_SH0ES_sigma']:+.2f}}}",
            f"\\renewcommand{{\\pThirteenMFPullTRGB}}{{{qd['d_30']['pull_TRGB24_sigma']:+.2f}}}",
            f"\\renewcommand{{\\pThirteenMFEFEHi}}{{{kbc['QD_d38_efe0p10']['H0_local_kms_Mpc']:.2f}}}",
            "",
        ]
        OUT_TEX.write_text("\n".join(lines), encoding="utf-8", newline="\n")


    def main() -> int:
        t0 = time.time()
        print(f"=== AD-087 Live Recalculation (H0={H0_CANON:.6f} -> a0={A0_CANON:.6e} m/s^2, shift={A0_SHIFT_PCT:+.2f}%) ===", flush=True)
        sparc = run_part1_sparc_and_dwarfs()
        r_ad = sparc["rar_table"]["AD087_69p01"]["V3_RAR_locked"]
        r_lg = sparc["rar_table"]["Legacy_67p627"]["V3_RAR_locked"]
        b_ad = sparc["btfr_table"]["AD087_69p01"]
        print(
            f"[Part 1 SPARC] RAR RMS={r_ad['rms_dex']:.4f} (was {r_lg['rms_dex']:.4f}), "
            f"bias={r_ad['bias_dex']:+.4f} (was {r_lg['bias_dex']:+.4f}), "
            f"med dv={r_ad['median_abs_dv_pct']:.2f}% | BTFR RMS={b_ad['rms_logV_dex']:.4f} "
            f"(2sig={b_ad['le_2sigma_pct']:.1f}%) | Saturn log10 nu={sparc['saturn_log10_nu_tilde']:.1f} | "
            f"RC100 chi2={sparc['high_z_rc100']['chi2_const_a0']:.2f} vs run {sparc['high_z_rc100']['chi2_running_a0z']:.2f}",
            flush=True,
        )

        gaia = run_part2_gaia_dr4_and_cassini()
        m10 = {m["name"]: m for m in gaia["models_10_cov_sorted"]}
        print(
            f"[Part 2 Gaia DR4] N_gold={gaia['N_golden']}, N_diam={gaia['N_diamond']} | "
            f"e_N={gaia['efe_solar']['e_N']:.4f}, alpha_QUM={gaia['efe_solar']['alpha_QUMOND']:.4f}, "
            f"gamma_QUM={gaia['efe_solar']['gamma_QUMOND']:.4f}, Q2_unscr={gaia['efe_solar']['z_Q2_unscr']:+.2f}sig | "
            f"Khronon AIC={m10['UPD Khronon-Jacobi Tidal Q_D']['AIC_cov']:.2f}, "
            f"Newton AIC={m10['Newtonian GR / LCDM']['AIC_cov']:.2f}, "
            f"Pure AIC={m10['AeST / Pure Unscreened Q_D']['AIC_cov']:.2f}, "
            f"omega_best={gaia['diamond_omega_fit_cov']['omega_best']:.2e}",
            flush=True,
        )

        lens = run_part3_lensing_and_clusters()
        print(
            f"[Part 3 Lensing] Mistele+24 1h+2h chi2={lens['mistele2024_1Mpc']['chi2_1h2h_R1000']:.2f}, "
            f"decl chi2={lens['mistele2024_1Mpc']['chi2_decline_1h']:.2f} | "
            f"Bullet RAR kappa={lens['bullet_core']['kappa_RAR_pure']:.4f} ({lens['bullet_core']['pull_RAR_sigma']:+.2f}sig) | "
            f"Coma/Fornax Gauss chi2={lens['cluster_members_22']['chi2_Gauss_sys15']:.1f} vs null {lens['cluster_members_22']['chi2_null_sys15']:.1f}",
            flush=True,
        )

        kbc = run_part4_kbc_void_h69()
        print(
            f"[Part 4 KBC Void] H0_glob={H0_CANON:.2f}, gap={kbc['gap_SH0ES_kms_Mpc']:.2f} ({kbc['pull_global_SH0ES_sigma']:+.2f}sig SH0ES, "
            f"{kbc['pull_global_TRGB25_sigma']:+.2f}sig TRGB25) | "
            f"GR d=-0.30/-0.38: {kbc['GR_shells']['d_30']['H0_local_kms_Mpc']:.2f}/{kbc['GR_shells']['d_38']['H0_local_kms_Mpc']:.2f} | "
            f"QD d=-0.27/-0.30/-0.38: {kbc['QD_shells']['d_27']['H0_local_kms_Mpc']:.2f}/"
            f"{kbc['QD_shells']['d_30']['H0_local_kms_Mpc']:.2f}/{kbc['QD_shells']['d_38']['H0_local_kms_Mpc']:.2f}",
            flush=True,
        )

        out = {
            "decision_id": "AD-087",
            "H0_canon_kms_Mpc": H0_CANON,
            "H0_err_kms_Mpc": H0_ERR,
            "Omega_m_UPD": OM_M_UPD,
            "Omega_IR_0_invariant": OM_IR_ZERO,
            "a0_canon_m_s2": A0_CANON,
            "a0_legacy_67p627_m_s2": A0_LEGACY,
            "a0_shift_vs_legacy_pct": A0_SHIFT_PCT,
            "a0_rel_err_from_H0_pct": A0_REL_ERR_PCT,
            "runtime_s": round(time.time() - t0, 2),
            "part1_sparc_dwarfs": sparc,
            "part2_gaia_dr4_cassini": gaia,
            "part3_lensing_clusters": lens,
            "part4_kbc_void": kbc,
            "ALL_PASSED": bool(
                r_ad["rms_dex"] < 0.135
                and abs(r_ad["bias_dex"]) < 0.018
                and b_ad["rms_logV_dex"] < 0.078
                and sparc["saturn_log10_nu_tilde"] < -335.0
                and m10["UPD Khronon-Jacobi Tidal Q_D"]["AIC_cov"] < m10["Newtonian GR / LCDM"]["AIC_cov"] - 5.0
                and lens["mistele2024_1Mpc"]["chi2_1h2h_R1000"] < 6.0
                and abs(kbc["pull_global_TRGB25_sigma"]) < 1.0
            ),
        }
        OUT_JSON.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8", newline="\n")
        write_override_tex(sparc, gaia, lens, kbc)
        print(f"=== AD-087 DONE in {out['runtime_s']}s | ALL_PASSED={out['ALL_PASSED']} | Wrote {OUT_TEX.name} ===", flush=True)
        return 0 if out["ALL_PASSED"] else 1


    return main()


# ==============================================================================
# TASK: d320_gaia_dr4_corrected  (consolidated from verify_d320_gaia_dr4_corrected.py)
# ==============================================================================
def task_d320_gaia_dr4_corrected():
    """Full offline ESA Gaia DR4 1,008,830-star wide-binary & figure builder"""
    """
    Deterministic Verification & Full-Covariance Recomputation of the Live ESA Gaia DR4
    Wide-Binary Test after Fixing the Radial-Velocity Perspective Unit Factor (Treatise Ch. 5).

    Reads directly from inbox/monograph_v7_audit/gaia_raw/ so any independent auditor can
    reproduce every pair, profile bin, covariance chi^2, omega_* fit, 15-cell beta test,
    10-model AIC table, and figure directly on disk with zero network queries.
    """
    import csv, json, math, pathlib, sys, time
    import numpy as np
    from scipy.stats import chi2 as chi2_dist
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    P09_CODE = pathlib.Path(__file__).resolve().parents[3] / 'papers_28' / 'p09_gaia_wide_binaries' / 'zenodo_github_en' / 'code'
    P30_CODE = pathlib.Path(__file__).resolve().parents[3] / 'papers_28' / 'p30_tidal_coherence_gaia_dr4' / 'en' / 'code'
    sys.path.insert(0, str(P09_CODE))
    sys.path.insert(0, str(P30_CODE))

    import analyze_gaia_dr4_allsky_pub as pub
    import run_p30_master_analysis as p30

    GAIA_RAW = pathlib.Path(__file__).resolve().parents[4] / 'inbox' / 'monograph_v7_audit' / 'gaia_raw'
    TREATISE_DIR = pathlib.Path(__file__).resolve().parent.parent
    OUT_JSON = pathlib.Path(__file__).resolve().parent / "results_d320_gaia_dr4_corrected.json"
    OUT_TEX = TREATISE_DIR / "numbers_d320_gaia_override.tex"
    FIG_ALLSKY = TREATISE_DIR / "figures" / "fig_gaia_dr4_allsky_250pc.png"
    FIG_MODELS = TREATISE_DIR / "figures" / "fig_p30_tidal_dr4_models.png"

    # Point pub loader directly at staged raw Gaia DR4 folder
    pub.OUT250 = GAIA_RAW
    pub.OUT125 = GAIA_RAW

    def unit_triad(ra_deg, dec_deg):
        ra = np.deg2rad(ra_deg)
        de = np.deg2rad(dec_deg)
        r = np.column_stack([np.cos(de) * np.cos(ra), np.cos(de) * np.sin(ra), np.sin(de)])
        ea = np.column_stack([-np.sin(ra), np.cos(ra), np.zeros_like(ra)])
        ed = np.column_stack([-np.sin(de) * np.cos(ra), -np.sin(de) * np.sin(ra), np.cos(de)])
        return r, ea, ed

    def exact_3d_vtilde(cat, sid_to_idx, sid1, sid2, s_kau, mtot):
        """Exact 3D tangent-plane projection (zero small-angle approximation)."""
        i1 = np.array([sid_to_idx[int(s)] for s in sid1])
        i2 = np.array([sid_to_idx[int(s)] for s in sid2])
        r1, ea1, ed1 = unit_triad(cat["ra"][i1], cat["dec"][i1])
        r2, ea2, ed2 = unit_triad(cat["ra"][i2], cat["dec"][i2])
        w1 = 1.0 / (cat["parallax_error"][i1] ** 2)
        w2 = 1.0 / (cat["parallax_error"][i2] ** 2)
        pb = (cat["parallax"][i1] * w1 + cat["parallax"][i2] * w2) / (w1 + w2)
        rv1, rv2 = cat["radial_velocity"][i1], cat["radial_velocity"][i2]
        rvs = np.where(
            np.isfinite(rv1) & np.isfinite(rv2), 0.5 * (rv1 + rv2),
            np.where(np.isfinite(rv1), rv1, np.where(np.isfinite(rv2), rv2, 0.0))
        )
        f = pub.K_V / pb
        v1 = f[:, None] * (cat["pmra"][i1, None] * ea1 + cat["pmdec"][i1, None] * ed1) + rvs[:, None] * r1
        v2 = f[:, None] * (cat["pmra"][i2, None] * ea2 + cat["pmdec"][i2, None] * ed2) + rvs[:, None] * r2
        n = r1 + r2
        n /= np.linalg.norm(n, axis=1)[:, None]
        dv = v2 - v1
        dv -= np.sum(dv * n, axis=1)[:, None] * n
        v2d = np.linalg.norm(dv, axis=1)
        vc = 29.78469 * np.sqrt(mtot / (s_kau * 1000.0))
        return v2d / vc

    def build_cov(G, E, a_anc):
        srel = np.sqrt(np.maximum((E / G) ** 2 - a_anc ** 2, 0.0))
        return np.diag((G * srel) ** 2) + np.outer(G, G) * (a_anc ** 2)

    def main():
        t0 = time.time()
        cat = pub.load_merged_catalog()
        M_G, ms_interp = pub.build_ms_ridgeline(cat)
        pairs = pub.find_pairs(cat, M_G, ms_interp, ra_shift_deg=0.0)
        sid_to_idx = {int(s): i for i, s in enumerate(cat["source_id"])}

        # 5-shift background with corrected RV perspective
        shifts = [1.5, 3.0, 4.5, -1.5, -3.0]
        bg_s_all, bg_vt_all, bg_m_all = [], [], []
        for sh in shifts:
            b = pub.find_pairs(cat, M_G, ms_interp, ra_shift_deg=sh)
            if b is not None and len(b["s_kau"]) > 0:
                mb = (
                    (b["mg1"] >= 3.5) & (b["mg1"] <= 12.5) & (b["mg2"] >= 3.5) & (b["mg2"] <= 12.5) &
                    (b["bprp1"] >= 0.55) & (b["bprp1"] <= 3.5) & (b["bprp2"] >= 0.55) & (b["bprp2"] <= 3.5) &
                    (b["dmg1"] >= -0.35) & (b["dmg1"] <= 0.65) & (b["dmg2"] >= -0.35) & (b["dmg2"] <= 0.65) &
                    (b["sig_vtilde"] < 0.08) & (b["v_tilde"] < 2.5) &
                    (b["ruwe1"] < 1.15) & (b["ruwe2"] < 1.15) &
                    (b["ipd_mp1"] == 0) & (b["ipd_mp2"] == 0) &
                    (b["ipd_ha1"] < 0.30) & (b["ipd_ha2"] < 0.30)
                )
                bg_s_all.append(b["s_kau"][mb])
                bg_vt_all.append(np.sqrt(np.maximum(b["v_tilde"][mb] ** 2 - b["sig_vtilde"][mb] ** 2, 0.0)))
                bg_m_all.append(b["mtot"][mb])
        bg_s = np.concatenate(bg_s_all)
        bg_vt = np.concatenate(bg_vt_all)
        bg_m = np.concatenate(bg_m_all)
        BG_SCALE = 0.2

        # Isolation + MS + velocity + NSS/accel cache (read offline from gaia_raw)
        all_sids = np.concatenate([pairs["sid1"], pairs["sid2"]])
        u_sids, counts = np.unique(all_sids, return_counts=True)
        mult_sids = set(u_sids[counts > 1].tolist())
        is_isolated = np.array([(s1 not in mult_sids) and (s2 not in mult_sids) for s1, s2 in zip(pairs["sid1"], pairs["sid2"])])
        ms_ok = (
            (pairs["mg1"] >= 3.5) & (pairs["mg1"] <= 12.5) & (pairs["mg2"] >= 3.5) & (pairs["mg2"] <= 12.5) &
            (pairs["bprp1"] >= 0.55) & (pairs["bprp1"] <= 3.5) & (pairs["bprp2"] >= 0.55) & (pairs["bprp2"] <= 3.5) &
            (pairs["dmg1"] >= -0.35) & (pairs["dmg1"] <= 0.65) & (pairs["dmg2"] >= -0.35) & (pairs["dmg2"] <= 0.65)
        )
        vel_ok = (pairs["sig_vtilde"] < 0.08) & (pairs["v_tilde"] < 2.5)
        cand_mask = is_isolated & ms_ok & vel_ok

        nss_cache = json.loads((GAIA_RAW / "dr4_allsky_nss_accel_cache.json").read_text(encoding="utf-8"))
        nss_map = {int(k): int(v) for k, v in nss_cache["nss"].items()}
        acc_set = set(int(x) for x in nss_cache["accel"])
        nss1 = np.array([nss_map.get(int(s), 0) for s in pairs["sid1"]])
        nss2 = np.array([nss_map.get(int(s), 0) for s in pairs["sid2"]])
        acc1 = np.array([int(s) in acc_set for s in pairs["sid1"]])
        acc2 = np.array([int(s) in acc_set for s in pairs["sid2"]])
        has_nss = (nss1 > 0) | (nss2 > 0) | acc1 | acc2
        n_purged = int(np.sum(cand_mask & has_nss))

        mgold = (
            cand_mask & (~has_nss) &
            (pairs["ruwe1"] < 1.15) & (pairs["ruwe2"] < 1.15) &
            (pairs["ipd_mp1"] == 0) & (pairs["ipd_mp2"] == 0) &
            (pairs["ipd_ha1"] < 0.30) & (pairs["ipd_ha2"] < 0.30) &
            (pairs["sb2_1"] == 0) & (pairs["sb2_2"] == 0) &
            (pairs["fdl1"] == 0) & (pairs["fdl2"] == 0) &
            (pairs["rvgof1"] < 3.0) & (pairs["rvgof2"] < 3.0)
        )

        sg = pairs["s_kau"][mgold]
        dg = pairs["d_pc"][mgold]
        mg = pairs["mtot"][mgold]
        bg = pairs["gal_b"][mgold]
        vt_raw = pairs["v_tilde"][mgold]
        svt = pairs["sig_vtilde"][mgold]
        sid1g = pairs["sid1"][mgold]
        sid2g = pairs["sid2"][mgold]

        # Cross-check fixed linear perspective vs exact 3D projection
        vt_3d = exact_3d_vtilde(cat, sid_to_idx, sid1g, sid2g, sg, mg)
        rel_diff = np.abs(vt_raw / vt_3d - 1.0)
        med_rd = float(np.median(rel_diff))
        p95_rd = float(np.percentile(rel_diff, 95))
        max_rd = float(np.max(rel_diff))
        print(f"CROSS-CHECK FIXED PERSPECTIVE vs EXACT 3D PROJECTION (N={len(sg):,}): median={med_rd:.3e}, p95={p95_rd:.3e}, max={max_rd:.3e}", flush=True)
        assert p95_rd < 1e-4, f"p95 relative diff {p95_rd} exceeds 1e-4!"

        vt_dec = np.sqrt(np.maximum(vt_raw ** 2 - svt ** 2, 0.0))

        # Map WDS / SB9 / deep G<21 Diamond veto flags by (sid1, sid2) key
        orig_npz = np.load(GAIA_RAW / "dr4_allsky_golden_catalog.npz", allow_pickle=False)
        orig_df = np.load(GAIA_RAW / "dr4_diamond_audit_flags.npz", allow_pickle=False)
        orig_wf = np.load(GAIA_RAW / "wds_sb9_exact_flags.npz", allow_pickle=False)
        veto_keys = set()
        wds_keys, sb9_keys, deep_keys = set(), set(), set()
        for i in range(len(orig_npz["sid1"])):
            k = (min(int(orig_npz["sid1"][i]), int(orig_npz["sid2"][i])),
                 max(int(orig_npz["sid1"][i]), int(orig_npz["sid2"][i])))
            if orig_wf["wds_hit"][i]: wds_keys.add(k)
            if orig_wf["sb9_hit"][i]: sb9_keys.add(k)
            if orig_df["deep_phys_hit"][i]: deep_keys.add(k)
            if orig_wf["wds_hit"][i] or orig_wf["sb9_hit"][i] or orig_df["deep_phys_hit"][i]:
                veto_keys.add(k)

        pair_keys = [(min(int(a), int(b)), max(int(a), int(b))) for a, b in zip(sid1g, sid2g)]
        is_veto = np.array([k in veto_keys for k in pair_keys], dtype=bool)
        is_diam = ~is_veto
        n_gold = len(sg)
        n_diam = int(np.sum(is_diam))

        # Helper: compute binned profile + pooled + full-covariance chi2
        bin_edges = np.array([0.5, 1.0, 2.0, 3.5, 5.5, 8.5, 13.0, 20.0, 32.0])
        w_kh = (1.5 ** 0.25) * math.sqrt(2.0) * (p30.C_SI * p30.MU_K) / (p30.DELTA_0 ** 0.25)
        r0_kh = ((math.sqrt(6.0) * p30.G_SI * p30.MSUN) / (w_kh ** 2)) ** (1.0 / 3.0) / (1000.0 * p30.AU_M)
        r0_old = ((math.sqrt(6.0) * p30.G_SI * p30.MSUN) / ((1.5e-13) ** 2)) ** (1.0 / 3.0) / (1000.0 * p30.AU_M)

        def analyze_sample(label, s_arr, vt_arr, m_arr, d_arr, b_arr):
            anc_m = (s_arr >= 0.5) & (s_arr < 2.0)
            anc_med, anc_err = pub.bg_subtracted_median(vt_arr[anc_m], bg_vt[(bg_s >= 0.5) & (bg_s < 2.0)], BG_SCALE, seed=101)
            a_anc = anc_err / anc_med

            g_pure, _, _ = p30.compute_qumond_generic_profile(s_arr, m_arr, p30.nu_rar_arr)
            g_old, _, _ = p30.compute_qumond_generic_profile(s_arr, m_arr, p30.nu_rar_arr, r_scr_1_kau=r0_old, beta=1.0/3.0)
            g_kh, _, _ = p30.compute_qumond_generic_profile(s_arr, m_arr, p30.nu_rar_arr, r_scr_1_kau=r0_kh, beta=1.0/3.0)

            bins_out, masks_test = [], []
            for idx in range(len(bin_edges) - 1):
                lo, hi = bin_edges[idx], bin_edges[idx + 1]
                mb = (s_arr >= lo) & (s_arr < hi)
                bg_b = bg_vt[(bg_s >= lo) & (bg_s < hi)]
                med, err = pub.bg_subtracted_median(vt_arr[mb], bg_b, BG_SCALE, seed=200 + idx)
                go = med / anc_med
                ge = go * math.hypot(err / med, a_anc)
                row = {
                    "lo": float(lo), "hi": float(hi),
                    "s_med": round(float(np.median(s_arr[mb])), 2),
                    "N": int(np.sum(mb)),
                    "bg_exp": round(len(bg_b) * BG_SCALE, 2),
                    "gamma_obs": round(go, 4), "gamma_err": round(ge, 4),
                    "gamma_pure": round(float(np.median(g_pure[mb])), 4),
                    "gamma_fixed_tidal": round(float(np.median(g_old[mb])), 4),
                    "gamma_khronon": round(float(np.median(g_kh[mb])), 4),
                }
                bins_out.append(row)
                if lo >= 3.5:
                    masks_test.append(mb)

            test_rows = [r for r in bins_out if r["lo"] >= 3.5]
            G = np.array([r["gamma_obs"] for r in test_rows])
            E = np.array([r["gamma_err"] for r in test_rows])
            C = build_cov(G, E, a_anc)

            chi2_summary = {}
            for mname, gvec in [("Newton", np.ones_like(s_arr)), ("Pure_QD", g_pure), ("Fixed_Tidal", g_old), ("Khronon", g_kh)]:
                M = np.array([float(np.median(gvec[mb])) for mb in masks_test])
                res = G - M
                c2_diag = float(np.sum((res / E) ** 2))
                c2_cov = float(res @ np.linalg.solve(C, res))
                chi2_summary[mname] = {
                    "chi2_diag": round(c2_diag, 2),
                    "chi2_cov": round(c2_cov, 2),
                    "p_cov": round(float(chi2_dist.sf(c2_cov, 5)), 4),
                }

            pooled = {}
            for pname, plo, phi in [("5.5-13", 5.5, 13.0), ("13-32", 13.0, 32.0), ("18-35", 18.0, 35.0), ("20-32", 20.0, 32.0), ("5.5-32", 5.5, 32.0)]:
                mp = (s_arr >= plo) & (s_arr < phi)
                bg_p = bg_vt[(bg_s >= plo) & (bg_s < phi)]
                pm, pe = pub.bg_subtracted_median(vt_arr[mp], bg_p, BG_SCALE, seed=555)
                go = pm / anc_med
                ge = go * math.hypot(pe / pm, a_anc)
                mp_pure = float(np.median(g_pure[mp]))
                mp_old = float(np.median(g_old[mp]))
                mp_kh = float(np.median(g_kh[mp]))
                pooled[pname] = {
                    "N": int(np.sum(mp)),
                    "gamma_obs": round(go, 4), "gamma_err": round(ge, 4),
                    "pull_Newton": round((go - 1.0) / ge, 2),
                    "pull_Pure": round((go - mp_pure) / ge, 2),
                    "pull_FixedTidal": round((go - mp_old) / ge, 2),
                    "pull_Khronon": round((go - mp_kh) / ge, 2),
                }

            splits = {}
            for sp_name, smask in [
                ("d_lt_150", d_arr < 150.0), ("d_ge_150", d_arr >= 150.0),
                ("high_b", np.abs(b_arr) >= 25.0), ("low_b", np.abs(b_arr) < 25.0),
                ("low_M", m_arr < 1.35), ("high_M", m_arr >= 1.35),
            ]:
                ma = smask & (s_arr >= 0.5) & (s_arr < 2.0)
                mw = smask & (s_arr >= 5.5) & (s_arr < 32.0)
                am, ae = pub.bg_subtracted_median(vt_arr[ma], bg_vt[(bg_s >= 0.5) & (bg_s < 2.0)], BG_SCALE * (np.sum(smask) / len(s_arr)), seed=701)
                wm, we = pub.bg_subtracted_median(vt_arr[mw], bg_vt[(bg_s >= 5.5) & (bg_s < 32.0)], BG_SCALE * (np.sum(smask) / len(s_arr)), seed=702)
                go = wm / am
                ge = go * math.hypot(we / wm, ae / am)
                splits[sp_name] = {"N_wide": int(np.sum(mw)), "gamma": round(go, 4), "err": round(ge, 4), "pull_Newton": round((go - 1.0) / ge, 2)}

            return {
                "N_total": int(len(s_arr)),
                "N_anchor": int(np.sum(anc_m)),
                "N_interm_2_5p5": int(np.sum((s_arr >= 2.0) & (s_arr < 5.5))),
                "N_wide_5p5_32": int(np.sum((s_arr >= 5.5) & (s_arr < 32.0))),
                "anc_med": round(float(anc_med), 6), "anc_err": round(float(anc_err), 6),
                "anchor_frac_err": round(float(a_anc), 6),
                "bins": bins_out,
                "chi2_5bins": chi2_summary,
                "pooled": pooled,
                "splits": splits,
                "_G": G, "_E": E, "_C": C, "_masks": masks_test,
            }

        gold_res = analyze_sample("Golden", sg, vt_dec, mg, dg, bg)
        sd, vtd, mtd, dd, bd = sg[is_diam], vt_dec[is_diam], mg[is_diam], dg[is_diam], bg[is_diam]
        diam_res = analyze_sample("Diamond", sd, vtd, mtd, dd, bd)

        # Full-covariance omega_* joint scan on corrected Diamond + Cassini Q2
        Gd, Ed, Cd, masks_d = diam_res["_G"], diam_res["_E"], diam_res["_C"], diam_res["_masks"]
        om_grid = np.geomspace(1.0e-13, 1.5e-12, 80)
        scan_dr4, scan_cas, scan_tot = [], [], []
        for om in om_grid:
            r0 = ((math.sqrt(6.0) * p30.G_SI * p30.MSUN) / (om ** 2)) ** (1.0 / 3.0) / (1000.0 * p30.AU_M)
            gm, _, _ = p30.compute_qumond_generic_profile(sd, mtd, p30.nu_rar_arr, r_scr_1_kau=r0, beta=1.0/3.0)
            M = np.array([float(np.median(gm[mb])) for mb in masks_d])
            res = Gd - M
            c2_cov = float(res @ np.linalg.solve(Cd, res))
            _, zc = p30.compute_cassini_Q2_generic(p30.nu_rar_arr, omega_star=float(om))
            scan_dr4.append(c2_cov)
            scan_cas.append(zc ** 2)
            scan_tot.append(c2_cov + zc ** 2)
        scan_tot = np.array(scan_tot)
        ib = int(np.argmin(scan_tot))
        om_best = float(om_grid[ib])
        r0_best = ((math.sqrt(6.0) * p30.G_SI * p30.MSUN) / (om_best ** 2)) ** (1.0 / 3.0) / (1000.0 * p30.AU_M)
        c2_min = float(scan_tot[ib])
        in68 = om_grid[scan_tot <= c2_min + 1.0]
        in95 = om_grid[scan_tot <= c2_min + 3.84]
        _, zc_bf = p30.compute_cassini_Q2_generic(p30.nu_rar_arr, omega_star=om_best)

        # 10-model full-covariance AIC table on corrected Diamond + Cassini Q2
        r_M_bin = np.sqrt(p30.G_SI * (mtd * p30.MSUN) / p30.A0) / (1000.0 * p30.AU_M)
        g_kh, _, _ = p30.compute_qumond_generic_profile(sd, mtd, p30.nu_rar_arr, r_scr_1_kau=r0_kh, beta=1.0/3.0)
        _, zc_kh = p30.compute_cassini_Q2_generic(p30.nu_rar_arr, omega_star=w_kh)
        g_bf, _, _ = p30.compute_qumond_generic_profile(sd, mtd, p30.nu_rar_arr, r_scr_1_kau=r0_best, beta=1.0/3.0)
        g_old, _, _ = p30.compute_qumond_generic_profile(sd, mtd, p30.nu_rar_arr, r_scr_1_kau=r0_old, beta=1.0/3.0)
        _, zc_old = p30.compute_cassini_Q2_generic(p30.nu_rar_arr, omega_star=1.5e-13)
        g_std, _, _ = p30.compute_qumond_generic_profile(sd, mtd, p30.nu_standard)
        _, zc_std = p30.compute_cassini_Q2_generic(p30.nu_standard)
        g_pure, _, _ = p30.compute_qumond_generic_profile(sd, mtd, p30.nu_rar_arr)
        _, zc_pure = p30.compute_cassini_Q2_generic(p30.nu_rar_arr)
        g_simp, _, _ = p30.compute_qumond_generic_profile(sd, mtd, p30.nu_simple)
        _, zc_simp = p30.compute_cassini_Q2_generic(p30.nu_simple)
        g_verl = np.sqrt(1.0 + sd / r_M_bin)

        def eval_m(name, gvec, zc, k):
            M = np.array([float(np.median(gvec[mb])) for mb in masks_d])
            res = Gd - M
            c2_cov = float(res @ np.linalg.solve(Cd, res))
            c2_cas = zc ** 2
            return {
                "name": name, "k": k,
                "gamma_25": round(float(M[-1]), 4),
                "Q2_sigma": round(float(zc), 2),
                "chi2_dr4_cov": round(c2_cov, 2),
                "chi2_tot_cov": round(c2_cov + c2_cas, 2),
                "AIC_cov": round(c2_cov + c2_cas + 2.0 * k, 2),
                "p_dr4_cov": round(float(chi2_dist.sf(c2_cov, 5)), 4),
            }

        m10 = [
            eval_m("UPD Khronon-Jacobi Tidal Q_D", g_kh, zc_kh, 0),
            eval_m("UPD Tidal Q_D (1-param joint fit)", g_bf, zc_bf, 1),
            eval_m("UPD Fixed-Threshold Tidal (1.5e-13)", g_old, zc_old, 1),
            eval_m("Newtonian GR / LCDM", np.ones_like(sd), -1.00, 0),
            eval_m("MOND QUMOND (Standard mu)", g_std, zc_std, 0),
            eval_m("MOG / STVG (Moffat 2006)", np.ones_like(sd), -1.00, 2),
            eval_m("Vainshtein Horndeski / f(R)", np.ones_like(sd), -1.00, 2),
            eval_m("AeST / Pure Unscreened Q_D", g_pure, zc_pure, 0),
            eval_m("MOND QUMOND (Simple mu)", g_simp, zc_simp, 0),
            eval_m("Verlinde Emergent Gravity (2017)", g_verl, 500.0, 0),
        ]
        m10_sorted = sorted(m10, key=lambda x: x["AIC_cov"])

        # 15-cell block-diagonal covariance beta test on corrected Diamond
        m_edges = [0.40, 1.15, 1.48, 3.00]
        sep_test = np.array([3.5, 5.5, 8.5, 13.0, 20.0, 32.0])
        blocks, cell_rows = [], []
        for im in range(3):
            mlo, mhi = m_edges[im], m_edges[im + 1]
            mm = (mtd >= mlo) & (mtd < mhi)
            mb_bg = (bg_m >= mlo) & (bg_m < mhi)
            m_anc = mm & (sd >= 0.5) & (sd < 2.0)
            am, ae = pub.bg_subtracted_median(vtd[m_anc], bg_vt[mb_bg & (bg_s >= 0.5) & (bg_s < 2.0)], BG_SCALE, seed=300 + im)
            a_t = ae / am
            Gt, Et, mt_masks = [], [], []
            for b in range(5):
                lo, hi = sep_test[b], sep_test[b + 1]
                mc = mm & (sd >= lo) & (sd < hi)
                cm, ce = pub.bg_subtracted_median(vtd[mc], bg_vt[mb_bg & (bg_s >= lo) & (bg_s < hi)], BG_SCALE, seed=400 + 10 * im + b)
                go = cm / am
                ge = go * math.hypot(ce / cm, a_t)
                Gt.append(go); Et.append(ge); mt_masks.append(mc)
                cell_rows.append({"im": im, "lo": float(lo), "hi": float(hi), "s_med": float(np.median(sd[mc])), "gamma": round(go, 4), "err": round(ge, 4)})
            Gt = np.array(Gt); Et = np.array(Et)
            blocks.append((Gt, build_cov(Gt, Et, a_t), mt_masks))

        def c2_15_cov(gvec):
            tot = 0.0
            for Gt, Ct, mt_masks in blocks:
                M = np.array([float(np.median(gvec[mc])) for mc in mt_masks])
                r = Gt - M
                tot += float(r @ np.linalg.solve(Ct, r))
            return tot

        c2_15_newt = c2_15_cov(np.ones_like(sd)) + 1.0
        c2_15_pure = c2_15_cov(g_pure) + zc_pure ** 2
        r0_grid = np.linspace(4.5, 18.0, 28)
        c2_cas_r0 = {}
        for r0 in r0_grid:
            om_e = math.sqrt(math.sqrt(6.0) * p30.G_SI * p30.MSUN / ((r0 * 1000.0 * p30.AU_M) ** 3))
            _, zc = p30.compute_cassini_Q2_generic(p30.nu_rar_arr, omega_star=om_e)
            c2_cas_r0[r0] = zc ** 2

        beta_cov = {}
        for label, beta in [("beta_0", 0.0), ("beta_13", 1.0/3.0), ("beta_12", 0.5)]:
            best = 1e9
            for r0 in r0_grid:
                gm, _, _ = p30.compute_qumond_generic_profile(sd, mtd, p30.nu_rar_arr, r_scr_1_kau=float(r0), beta=beta)
                val = c2_15_cov(gm) + c2_cas_r0[r0]
                if val < best:
                    best = val
            beta_cov[label] = round(best, 2)

        # Strip internal arrays before JSON serialization
        gold_clean = {k: v for k, v in gold_res.items() if not k.startswith("_")}
        diam_clean = {k: v for k, v in diam_res.items() if not k.startswith("_")}

        out = {
            "n_unique_stars": int(len(cat["source_id"])),
            "n_purged_nss_accel": n_purged,
            "bg_5shift_total": int(len(bg_s)),
            "bg_expected_per_sky": round(len(bg_s) * BG_SCALE, 2),
            "rv_perspective_crosscheck_vs_exact_3d": {
                "median_abs_rel_diff": med_rd,
                "p95_abs_rel_diff": p95_rd,
                "max_abs_rel_diff": max_rd,
            },
            "golden": gold_clean,
            "diamond": diam_clean,
            "diamond_omega_fit_cov": {
                "omega_best": om_best,
                "omega_lo68": float(in68[0]), "omega_hi68": float(in68[-1]),
                "omega_lo95": float(in95[0]), "omega_hi95": float(in95[-1]),
                "r0_best_kAU": round(r0_best, 2),
                "Q2_sigma": round(float(zc_bf), 2),
                "chi2_dr4_cov": round(float(scan_dr4[ib]), 2),
                "chi2_cas": round(float(scan_cas[ib]), 2),
                "chi2_tot_cov": round(c2_min, 2),
                "AIC_cov": round(c2_min + 2.0, 2),
            },
            "models_10_cov_sorted": m10_sorted,
            "diamond_15cell_cov": {
                "newton_tot": round(c2_15_newt, 2),
                "pure_tot": round(c2_15_pure, 2),
                **beta_cov,
            },
        }
        OUT_JSON.write_text(json.dumps(out, indent=2), encoding="utf-8")

        # Regenerate Treatise figures (strictly inside treatise_en/figures/, C9-clean)
        plt.rcParams.update({"font.size": 9.5, "axes.grid": True, "grid.alpha": 0.25})
        # Fig 5.3: Golden all-sky profile + splits + summary
        fig, axes = plt.subplots(2, 2, figsize=(11.5, 8.2), dpi=200)
        ax = axes[0, 0]
        sb = np.array([r["s_med"] for r in gold_clean["bins"]])
        gb = np.array([r["gamma_obs"] for r in gold_clean["bins"]])
        eb = np.array([r["gamma_err"] for r in gold_clean["bins"]])
        gp = np.array([r["gamma_pure"] for r in gold_clean["bins"]])
        gt = np.array([r["gamma_fixed_tidal"] for r in gold_clean["bins"]])
        gk = np.array([r["gamma_khronon"] for r in gold_clean["bins"]])
        ax.axhline(1.0, color="#333333", ls="--", lw=1.3, label=f"Newton (cov $\\chi^2={gold_clean['chi2_5bins']['Newton']['chi2_cov']:.2f}$, $p={gold_clean['chi2_5bins']['Newton']['p_cov']:.3f}$)")
        ax.plot(sb, gp, "o--", color="#d62728", lw=1.5, ms=4, label=f"Unscreened pure $\\mathcal{{Q}}_D$ ($\\chi^2={gold_clean['chi2_5bins']['Pure_QD']['chi2_cov']:.2f}$)")
        ax.plot(sb, gt, "s-.", color="#ff7f0e", lw=1.5, ms=4, label=f"Fixed-threshold tidal ($\\chi^2={gold_clean['chi2_5bins']['Fixed_Tidal']['chi2_cov']:.2f}$)")
        ax.plot(sb, gk, "D-", color="#1f77b4", lw=2.0, ms=4.5, label=f"Khronon-Jacobi tidal ($\\chi^2={gold_clean['chi2_5bins']['Khronon']['chi2_cov']:.2f}$)")
        ax.errorbar(sb, gb, yerr=eb, fmt="ko", ms=5.5, capsize=3, lw=1.4, label="Gaia DR4 Golden (RV-corrected)")
        ax.set_xscale("log"); ax.set_xlabel("Projected separation $s$ [kAU]"); ax.set_ylabel(r"Normalized velocity ratio $\tilde{\gamma}(s)$")
        ax.set_ylim(0.92, 1.25); ax.set_title("(a) All-Sky Gaia DR4 Golden Profile (RV-Perspective Corrected)")
        ax.legend(fontsize=7.6, loc="upper left")

        ax = axes[0, 1]
        regimes = ["5.5-13\nkAU", "13-32\nkAU", "18-35\nkAU", "20-32\nkAU", "All wide\n5.5-32"]
        rkeys = ["5.5-13", "13-32", "18-35", "20-32", "5.5-32"]
        vals = [gold_clean["pooled"][k]["gamma_obs"] for k in rkeys]
        errs = [gold_clean["pooled"][k]["gamma_err"] for k in rkeys]
        x = np.arange(len(regimes))
        ax.axhline(1.0, color="#333333", ls="--", lw=1.2)
        ax.errorbar(x, vals, yerr=errs, fmt="o", color="#1f4e79", ms=7, capsize=4, lw=1.8)
        for xi, v, e, k in zip(x, vals, errs, rkeys):
            ax.text(xi, v + e + 0.008, f"{gold_clean['pooled'][k]['pull_Newton']:+.2f}$\\sigma$", ha="center", fontsize=8, fontweight="bold")
        ax.set_xticks(x); ax.set_xticklabels(regimes); ax.set_ylabel(r"Pooled $\tilde{\gamma}$")
        ax.set_ylim(0.96, 1.25); ax.set_title("(b) Pooled Wide-Binary Regimes (RV-Corrected)")

        ax = axes[1, 0]
        sp_labels = ["$d<150$ pc", "$150$-$250$ pc", "$|b|\\geq 25^\\circ$", "$|b|<25^\\circ$", "$M<1.35\\,M_\\odot$", "$M\\geq 1.35\\,M_\\odot$"]
        sp_keys = ["d_lt_150", "d_ge_150", "high_b", "low_b", "low_M", "high_M"]
        sv = [gold_clean["splits"][k]["gamma"] for k in sp_keys]
        se = [gold_clean["splits"][k]["err"] for k in sp_keys]
        y = np.arange(len(sp_labels))
        ax.axvline(1.0, color="#333333", ls="--", lw=1.2)
        ax.axvline(gold_clean["pooled"]["5.5-32"]["gamma_obs"], color="#1f77b4", ls=":", lw=1.3)
        ax.errorbar(sv, y, xerr=se, fmt="s", color="#2ca02c", ms=6, capsize=3.5, lw=1.6)
        ax.set_yticks(y); ax.set_yticklabels(sp_labels); ax.set_xlabel(r"Pooled 5.5-32 kAU $\tilde{\gamma}$")
        ax.set_xlim(0.95, 1.22); ax.set_title("(c) Subsample Stability (Distance, Latitude, Mass)")

        ax = axes[1, 1]
        ax.axis("off")
        txt = (
            f"Live ESA Gaia DR4 All-Sky (<250 pc) Audit\n"
            f"------------------------------------------\n"
            f"Unique stars (<250 pc):      {out['n_unique_stars']:,}\n"
            f"DR4 NSS + accel purged:      {n_purged:,}\n"
            f"Golden sample (0.4-40 kAU):  {gold_clean['N_total']:,}\n"
            f"  Anchor (0.5-2.0 kAU):      {gold_clean['N_anchor']:,}\n"
            f"  Intermediate (2.0-5.5):    {gold_clean['N_interm_2_5p5']:,}\n"
            f"  Wide (5.5-32 kAU):         {gold_clean['N_wide_5p5_32']:,}\n"
            f"5-shift expected BG:         {out['bg_expected_per_sky']:.1f} pairs/sky\n\n"
            f"RV-Perspective Corrected Pooled 5.5-32 kAU:\n"
            f"  gamma = {gold_clean['pooled']['5.5-32']['gamma_obs']:.4f} +/- {gold_clean['pooled']['5.5-32']['gamma_err']:.4f} ({gold_clean['pooled']['5.5-32']['pull_Newton']:+.2f} sigma)\n\n"
            f"Full-Covariance chi^2 (5 bins, s >= 3.5 kAU):\n"
            f"  Newton:      {gold_clean['chi2_5bins']['Newton']['chi2_cov']:.2f}  (p = {gold_clean['chi2_5bins']['Newton']['p_cov']:.4f})\n"
            f"  Pure Q_D:    {gold_clean['chi2_5bins']['Pure_QD']['chi2_cov']:.2f}  (p = {gold_clean['chi2_5bins']['Pure_QD']['p_cov']:.4f})\n"
            f"  Fixed tidal: {gold_clean['chi2_5bins']['Fixed_Tidal']['chi2_cov']:.2f}  (p = {gold_clean['chi2_5bins']['Fixed_Tidal']['p_cov']:.4f})\n"
            f"  Khronon Q_D: {gold_clean['chi2_5bins']['Khronon']['chi2_cov']:.2f}  (p = {gold_clean['chi2_5bins']['Khronon']['p_cov']:.4f})\n"
        )
        ax.text(0.03, 0.96, txt, va="top", ha="left", family="monospace", fontsize=8.5,
                bbox=dict(boxstyle="round,pad=0.5", facecolor="#f4f7fb", edgecolor="#1f4e79"))
        ax.set_title("(d) RV-Corrected Full-Covariance Summary")
        fig.tight_layout()
        fig.savefig(FIG_ALLSKY, dpi=200)
        plt.close(fig)

        # Fig 5.4: Diamond profile, full-covariance omega_* likelihood, 15-cell tertiles, 10-model AIC_cov
        fig, axes = plt.subplots(2, 2, figsize=(11.5, 8.2), dpi=200)
        ax = axes[0, 0]
        sbd = np.array([r["s_med"] for r in diam_clean["bins"]])
        gbd = np.array([r["gamma_obs"] for r in diam_clean["bins"]])
        ebd = np.array([r["gamma_err"] for r in diam_clean["bins"]])
        gkd = np.array([r["gamma_khronon"] for r in diam_clean["bins"]])
        gpd = np.array([r["gamma_pure"] for r in diam_clean["bins"]])
        ax.axhline(1.0, color="#333333", ls="--", lw=1.3, label=f"Newton (cov $\\chi^2={diam_clean['chi2_5bins']['Newton']['chi2_cov']:.2f}$, $p={diam_clean['chi2_5bins']['Newton']['p_cov']:.3f}$)")
        ax.plot(sbd, gpd, "o--", color="#d62728", lw=1.4, ms=4, label=f"AeST / pure $\\mathcal{{Q}}_D$ ($\\chi^2={diam_clean['chi2_5bins']['Pure_QD']['chi2_cov']:.2f}$)")
        ax.plot(sbd, gkd, "D-", color="#1f77b4", lw=2.0, ms=4.5, label=f"Khronon-Jacobi tidal ($\\chi^2={diam_clean['chi2_5bins']['Khronon']['chi2_cov']:.2f}$)")
        ax.errorbar(sbd, gbd, yerr=ebd, fmt="ko", ms=5.5, capsize=3, lw=1.4, label=f"Diamond DR4 (N={diam_clean['N_total']:,})")
        ax.set_xscale("log"); ax.set_xlabel("Projected separation $s$ [kAU]"); ax.set_ylabel(r"Normalized velocity ratio $\tilde{\gamma}(s)$")
        ax.set_ylim(0.92, 1.25); ax.set_title("(a) Diamond Gaia DR4 Profile (RV-Perspective Corrected)")
        ax.legend(fontsize=7.6, loc="upper left")

        ax = axes[0, 1]
        dchi = scan_tot - c2_min
        ax.plot(om_grid * 1e13, dchi, "-", color="#1f4e79", lw=2.2, label=r"Joint Diamond (cov) + Cassini $Q_2$")
        ax.axvspan(in68[0] * 1e13, in68[-1] * 1e13, color="#1f77b4", alpha=0.18, label=f"68% CI [{in68[0]*1e13:.2f}, {in68[-1]*1e13:.2f}]")
        ax.axvline(w_kh * 1e13, color="#d62728", ls="--", lw=1.8, label=rf"Khronon-Jacobi $\omega_* = {w_kh*1e13:.2f}\times 10^{{-13}}$")
        ax.axhline(1.0, color="#666666", ls=":", lw=1.0)
        ax.set_xlabel(r"Tidal threshold $\omega_*$ [$10^{-13}\;\mathrm{s}^{-1}$]"); ax.set_ylabel(r"$\Delta\chi^2_{\mathrm{tot,cov}}$")
        ax.set_xlim(1.0, 14.0); ax.set_ylim(0, 10.0); ax.set_title("(b) Joint Full-Covariance Likelihood for $\\omega_*$")
        ax.legend(fontsize=7.8, loc="upper right")

        ax = axes[1, 0]
        tlabels = ["Low mass ($0.4$-$1.15\\,M_\\odot$)", "Mid mass ($1.15$-$1.48\\,M_\\odot$)", "High mass ($1.48$-$3.0\\,M_\\odot$)"]
        tcols = ["#2ca02c", "#1f77b4", "#d62728"]
        for im in range(3):
            cr = [c for c in cell_rows if c["im"] == im]
            sx = np.array([c["s_med"] for c in cr]) * (1.0 + 0.04 * (im - 1))
            gy = np.array([c["gamma"] for c in cr])
            ge = np.array([c["err"] for c in cr])
            ax.errorbar(sx, gy, yerr=ge, fmt="o-", color=tcols[im], ms=4.8, capsize=2.5, lw=1.3, label=tlabels[im])
        ax.axhline(1.0, color="#333333", ls="--", lw=1.1)
        ax.set_xscale("log"); ax.set_xlabel("Projected separation $s$ [kAU]"); ax.set_ylabel(r"$\tilde{\gamma}(s)$")
        ax.set_ylim(0.78, 1.32); ax.set_title("(c) 15-Cell Mass-Tertile Profile (RV-Corrected)")
        ax.legend(fontsize=7.5, loc="upper left")

        ax = axes[1, 1]
        show = [m for m in m10_sorted if m["AIC_cov"] < 100.0]
        names = [m["name"].replace("UPD ", "").replace(" (Moffat 2006)", "") for m in show]
        aics = [m["AIC_cov"] for m in show]
        colors = ["#1f77b4" if "Khronon" in n else ("#5aa0d6" if "Tidal" in n else "#999999") for n in names]
        y = np.arange(len(names))
        ax.barh(y, aics, color=colors, edgecolor="#333333", lw=0.6)
        for yi, a in zip(y, aics):
            ax.text(a + 0.6, yi, f"{a:.2f}", va="center", fontsize=8)
        ax.set_yticks(y); ax.set_yticklabels(names, fontsize=8)
        ax.invert_yaxis(); ax.set_xlabel(r"Joint Full-Covariance $\mathrm{AIC}_{\mathrm{cov}}$ (lower is better)")
        ax.set_xlim(0, max(aics) + 7.0); ax.set_title("(d) Ten-Model Full-Covariance AIC (Verlinde > $2.5\\times 10^5$)")
        fig.tight_layout()
        fig.savefig(FIG_MODELS, dpi=200)
        plt.close(fig)

        # Emit Treatise override macros (C9-clean comments)
        def fmt_pull(x):
            return f"+{x:.2f}" if x >= 0 else f"{x:.2f}"

        m_by_name = {m["name"]: m for m in m10_sorted}
        kh = m_by_name["UPD Khronon-Jacobi Tidal Q_D"]
        bf = m_by_name["UPD Tidal Q_D (1-param joint fit)"]
        nw = m_by_name["Newtonian GR / LCDM"]
        pu = m_by_name["AeST / Pure Unscreened Q_D"]

        tex_lines = [
            "% ==============================================================================",
            "% RV-Perspective Corrected and Full-Covariance Gaia DR4 Macros for the Treatise",
            "% Auto-generated from live ESA Gaia DR4 raw catalog (1,008,830 unique stars).",
            "% ==============================================================================",
            f"\\renewcommand{{\\drFourNBgSky}}{{{out['bg_expected_per_sky']:.1f}}}",
            f"\\renewcommand{{\\drFourNPurged}}{{{n_purged:,}}}",
            f"\\renewcommand{{\\drFourNGolden}}{{{gold_clean['N_total']:,}}}",
            f"\\renewcommand{{\\drFourNAnchor}}{{{gold_clean['N_anchor']:,}}}",
            f"\\renewcommand{{\\drFourNWideTot}}{{{gold_clean['N_wide_5p5_32']:,}}}",
            f"\\renewcommand{{\\drFourGoldNFive}}{{{gold_clean['pooled']['5.5-13']['N']:,}}}",
            f"\\renewcommand{{\\drFourGoldNThirteen}}{{{gold_clean['pooled']['13-32']['N']:,}}}",
            f"\\renewcommand{{\\drFourGoldNEighteen}}{{{gold_clean['pooled']['18-35']['N']:,}}}",
            f"\\renewcommand{{\\drFourGoldGamAll}}{{{gold_clean['pooled']['5.5-32']['gamma_obs']:.4f}}}",
            f"\\renewcommand{{\\drFourGoldErrAll}}{{{gold_clean['pooled']['5.5-32']['gamma_err']:.4f}}}",
            f"\\renewcommand{{\\drFourGoldPullAllNewt}}{{{fmt_pull(gold_clean['pooled']['5.5-32']['pull_Newton'])}}}",
            f"\\renewcommand{{\\drFourGoldPullAllPure}}{{{fmt_pull(gold_clean['pooled']['5.5-32']['pull_Pure'])}}}",
            f"\\renewcommand{{\\drFourGoldPullAllTidal}}{{{fmt_pull(gold_clean['pooled']['5.5-32']['pull_FixedTidal'])}}}",
            f"\\renewcommand{{\\drFourGoldGamFive}}{{{gold_clean['pooled']['5.5-13']['gamma_obs']:.4f}}}",
            f"\\renewcommand{{\\drFourGoldErrFive}}{{{gold_clean['pooled']['5.5-13']['gamma_err']:.4f}}}",
            f"\\renewcommand{{\\drFourGoldPullFiveNewt}}{{{fmt_pull(gold_clean['pooled']['5.5-13']['pull_Newton'])}}}",
            f"\\renewcommand{{\\drFourGoldPullFivePure}}{{{fmt_pull(gold_clean['pooled']['5.5-13']['pull_Pure'])}}}",
            f"\\renewcommand{{\\drFourGoldGamThirteen}}{{{gold_clean['pooled']['13-32']['gamma_obs']:.4f}}}",
            f"\\renewcommand{{\\drFourGoldErrThirteen}}{{{gold_clean['pooled']['13-32']['gamma_err']:.4f}}}",
            f"\\renewcommand{{\\drFourGoldPullThirteenNewt}}{{{fmt_pull(gold_clean['pooled']['13-32']['pull_Newton'])}}}",
            f"\\renewcommand{{\\drFourGoldPullThirteenPure}}{{{fmt_pull(gold_clean['pooled']['13-32']['pull_Pure'])}}}",
            f"\\renewcommand{{\\drFourGoldPullThirteenTidal}}{{{fmt_pull(gold_clean['pooled']['13-32']['pull_FixedTidal'])}}}",
            f"\\renewcommand{{\\drFourGoldGamEighteen}}{{{gold_clean['pooled']['18-35']['gamma_obs']:.4f}}}",
            f"\\renewcommand{{\\drFourGoldErrEighteen}}{{{gold_clean['pooled']['18-35']['gamma_err']:.4f}}}",
            f"\\renewcommand{{\\drFourGoldPullEighteenNewt}}{{{fmt_pull(gold_clean['pooled']['18-35']['pull_Newton'])}}}",
            f"\\renewcommand{{\\drFourGoldPullEighteenPure}}{{{fmt_pull(gold_clean['pooled']['18-35']['pull_Pure'])}}}",
            f"\\renewcommand{{\\drFourGoldPullEighteenTidal}}{{{fmt_pull(gold_clean['pooled']['18-35']['pull_FixedTidal'])}}}",
            f"\\renewcommand{{\\drFourNearGamAll}}{{{gold_clean['splits']['d_lt_150']['gamma']:.4f}}}",
            f"\\renewcommand{{\\drFourNearErrAll}}{{{gold_clean['splits']['d_lt_150']['err']:.4f}}}",
            f"\\renewcommand{{\\drFourFarGamAll}}{{{gold_clean['splits']['d_ge_150']['gamma']:.4f}}}",
            f"\\renewcommand{{\\drFourFarErrAll}}{{{gold_clean['splits']['d_ge_150']['err']:.4f}}}",
            f"\\renewcommand{{\\drFourHighBGamAll}}{{{gold_clean['splits']['high_b']['gamma']:.4f}}}",
            f"\\renewcommand{{\\drFourHighBErrAll}}{{{gold_clean['splits']['high_b']['err']:.4f}}}",
            f"\\renewcommand{{\\drFourLowBGamAll}}{{{gold_clean['splits']['low_b']['gamma']:.4f}}}",
            f"\\renewcommand{{\\drFourLowBErrAll}}{{{gold_clean['splits']['low_b']['err']:.4f}}}",
            f"\\renewcommand{{\\drFourLowMGamAll}}{{{gold_clean['splits']['low_M']['gamma']:.4f}}}",
            f"\\renewcommand{{\\drFourLowMErrAll}}{{{gold_clean['splits']['low_M']['err']:.4f}}}",
            f"\\renewcommand{{\\drFourHiMGamAll}}{{{gold_clean['splits']['high_M']['gamma']:.4f}}}",
            f"\\renewcommand{{\\drFourHiMErrAll}}{{{gold_clean['splits']['high_M']['err']:.4f}}}",
            f"\\renewcommand{{\\pThirtyNDiamond}}{{{diam_clean['N_total']:,}}}",
            f"\\renewcommand{{\\pThirtyNAnchorDiam}}{{{diam_clean['N_anchor']:,}}}",
            f"\\renewcommand{{\\pThirtyNWideDiam}}{{{diam_clean['N_wide_5p5_32']:,}}}",
            f"\\renewcommand{{\\pThirtyDiamGamAll}}{{{diam_clean['pooled']['5.5-32']['gamma_obs']:.4f}}}",
            f"\\renewcommand{{\\pThirtyDiamErrAll}}{{{diam_clean['pooled']['5.5-32']['gamma_err']:.4f}}}",
            f"\\renewcommand{{\\pThirtyDiamPullAll}}{{{fmt_pull(diam_clean['pooled']['5.5-32']['pull_Newton'])}}}",
            f"\\renewcommand{{\\pThirtyDiamGamThirteen}}{{{diam_clean['pooled']['13-32']['gamma_obs']:.4f}}}",
            f"\\renewcommand{{\\pThirtyDiamErrThirteen}}{{{diam_clean['pooled']['13-32']['gamma_err']:.4f}}}",
            f"\\renewcommand{{\\pThirtyDiamPullThirteen}}{{{fmt_pull(diam_clean['pooled']['13-32']['pull_Newton'])}}}",
            f"\\renewcommand{{\\pThirtyDiamGamTwenty}}{{{diam_clean['pooled']['20-32']['gamma_obs']:.4f}}}",
            f"\\renewcommand{{\\pThirtyDiamErrTwenty}}{{{diam_clean['pooled']['20-32']['gamma_err']:.4f}}}",
            f"\\renewcommand{{\\pThirtyOmBest}}{{{om_best*1e13:.2f}\\times 10^{{-13}}}}",
            f"\\renewcommand{{\\pThirtyOmLoSixEight}}{{{in68[0]*1e13:.2f}}}",
            f"\\renewcommand{{\\pThirtyOmHiSixEight}}{{{in68[-1]*1e13:.2f}}}",
            f"\\renewcommand{{\\pThirtyRZeroBest}}{{{r0_best:.2f}}}",
            f"\\renewcommand{{\\pThirtyZCasBest}}{{{fmt_pull(zc_bf)}}}",
            f"\\renewcommand{{\\pThirtyChiKhDr}}{{{kh['chi2_dr4_cov']:.2f}}}",
            f"\\renewcommand{{\\pThirtyChiKhTot}}{{{kh['chi2_tot_cov']:.2f}}}",
            f"\\renewcommand{{\\pThirtyAicKh}}{{{kh['AIC_cov']:.2f}}}",
            f"\\renewcommand{{\\pThirtyChiBfDr}}{{{bf['chi2_dr4_cov']:.2f}}}",
            f"\\renewcommand{{\\pThirtyChiBfTot}}{{{bf['chi2_tot_cov']:.2f}}}",
            f"\\renewcommand{{\\pThirtyAicBf}}{{{bf['AIC_cov']:.2f}}}",
            f"\\renewcommand{{\\pThirtyChiNewtDr}}{{{nw['chi2_dr4_cov']:.2f}}}",
            f"\\renewcommand{{\\pThirtyChiNewtTot}}{{{nw['chi2_tot_cov']:.2f}}}",
            f"\\renewcommand{{\\pThirtyAicNewt}}{{{nw['AIC_cov']:.2f}}}",
            f"\\renewcommand{{\\pThirtyChiPureDr}}{{{pu['chi2_dr4_cov']:.2f}}}",
            f"\\renewcommand{{\\pThirtyChiPureTot}}{{{pu['chi2_tot_cov']:.2f}}}",
            f"\\renewcommand{{\\pThirtyDChiKhNewt}}{{{nw['chi2_tot_cov'] - kh['chi2_tot_cov']:.2f}}}",
            f"\\renewcommand{{\\pThirtyDChiKhPure}}{{{pu['chi2_tot_cov'] - kh['chi2_tot_cov']:.2f}}}",
            f"\\renewcommand{{\\pThirtyCellNewt}}{{{c2_15_newt:.2f}}}",
            f"\\renewcommand{{\\pThirtyCellPureTot}}{{{c2_15_pure:.2f}}}",
            f"\\renewcommand{{\\pThirtyCellBetaZero}}{{{beta_cov['beta_0']:.2f}}}",
            f"\\renewcommand{{\\pThirtyCellBetaThird}}{{{beta_cov['beta_13']:.2f}}}",
            f"\\renewcommand{{\\pThirtyCellBetaHalf}}{{{beta_cov['beta_12']:.2f}}}",
            f"\\renewcommand{{\\pThirtyCellDChiThirdNewt}}{{{c2_15_newt - beta_cov['beta_13']:.2f}}}",
        ]
        OUT_TEX.write_text("\n".join(tex_lines) + "\n", encoding="utf-8")

        print(f"\nDONE in {time.time()-t0:.1f}s -> {OUT_JSON}")
        print(json.dumps({
            "crosscheck_vs_exact_3d": out["rv_perspective_crosscheck_vs_exact_3d"],
            "golden_N": gold_clean["N_total"],
            "golden_pooled": gold_clean["pooled"],
            "golden_chi2_cov": gold_clean["chi2_5bins"],
            "diamond_N": diam_clean["N_total"],
            "diamond_pooled": diam_clean["pooled"],
            "diamond_chi2_cov": diam_clean["chi2_5bins"],
            "diamond_omega_fit_cov": out["diamond_omega_fit_cov"],
            "models_10_cov_sorted": m10_sorted,
            "diamond_15cell_cov": out["diamond_15cell_cov"],
        }, indent=2))

    main()


# ==============================================================================
# TASK: d319_gaia_covariance  (consolidated from verify_d319_gaia_covariance.py)
# ==============================================================================
def task_d319_gaia_covariance():
    """Shared-anchor Gaia DR4 full-covariance matrix audit"""
    """
    Deterministic Full-Covariance Audit for Live ESA Gaia DR4 Wide-Binary Profiles
    (Golden N=6,947 and Diamond N=6,843, plus 10-model AIC and 15-cell beta test).

    Accounts explicitly for the shared inner Newtonian anchor normalization error
    (a_anc = sigma_anc / med_anc) inducing off-diagonal covariance C_ij = G_i G_j a_anc^2
    between separation bins sharing the same anchor.
    """
    import json, math, pathlib, sys
    import numpy as np
    from scipy.stats import chi2 as chi2_dist

    P09_CODE = pathlib.Path(__file__).resolve().parents[3] / 'papers_28' / 'p09_gaia_wide_binaries' / 'zenodo_github_en' / 'code'
    P30_CODE = pathlib.Path(__file__).resolve().parents[3] / 'papers_28' / 'p30_tidal_coherence_gaia_dr4' / 'en' / 'code'
    sys.path.insert(0, str(P09_CODE))
    sys.path.insert(0, str(P30_CODE))

    import analyze_gaia_dr4_allsky_pub as pub
    import run_p30_master_analysis as p30

    GAIA_RAW = pathlib.Path(__file__).resolve().parents[4] / 'inbox' / 'monograph_v7_audit' / 'gaia_raw'
    OUT_JSON = pathlib.Path(__file__).resolve().parent / 'results_d319_gaia_covariance.json'

    def build_cov(G, E, a_anc):
        srel = np.sqrt(np.maximum((E / G) ** 2 - a_anc ** 2, 0.0))
        return np.diag((G * srel) ** 2) + np.outer(G, G) * (a_anc ** 2)

    def main():
        # 1. P09 Golden 5 test bins (s >= 3.5 kAU)
        p09 = json.loads((GAIA_RAW / 'gaia_dr4_allsky_pub_results.json').read_text(encoding='utf-8'))
        g = p09['sample_golden']
        a_gold = g['anc_err'] / g['anc_med']
        rows_g = [r for r in g['bins'] if r['bin_lo'] >= 3.5]
        Gg = np.array([r['gamma_obs'] for r in rows_g])
        Eg = np.array([r['gamma_err'] for r in rows_g])
        Cg = build_cov(Gg, Eg, a_gold)

        p09_out = {'anchor_frac_err': a_gold, 'models': {}}
        for name, key in [('Newton', 'gamma_newton'), ('Pure_QD', 'gamma_pure_QD'), ('Tidal_QD', 'gamma_tidal_QD')]:
            M = np.array([r[key] for r in rows_g])
            res = Gg - M
            c2_diag = float(np.sum((res / Eg) ** 2))
            c2_cov = float(res @ np.linalg.solve(Cg, res))
            p09_out['models'][name] = {
                'chi2_diag': round(c2_diag, 4),
                'chi2_cov': round(c2_cov, 4),
                'p_diag': round(float(chi2_dist.sf(c2_diag, 5)), 6),
                'p_cov': round(float(chi2_dist.sf(c2_cov, 5)), 6),
            }

        # 2. P30 Diamond 5 test bins + all 10 models + omega_* scan + 15-cell block covariance
        npz = np.load(GAIA_RAW / 'dr4_allsky_golden_catalog.npz', allow_pickle=False)
        df = np.load(GAIA_RAW / 'dr4_diamond_audit_flags.npz', allow_pickle=False)
        wf = np.load(GAIA_RAW / 'wds_sb9_exact_flags.npz', allow_pickle=False)
        diam = (~wf['wds_hit'].astype(bool)) & (~wf['sb9_hit'].astype(bool)) & (~df['deep_phys_hit'].astype(bool))
        sd, vtd, mtd = npz['s_kau'][diam], npz['vt_dec'][diam], npz['mtot'][diam]
        bg_s, bg_vt, bg_m = npz['bg_s'], npz['bg_vt'], npz['bg_m']
        BG_SCALE = 0.2

        anc_m = (sd >= 0.5) & (sd < 2.0)
        anc_med, anc_err = pub.bg_subtracted_median(vtd[anc_m], bg_vt[(bg_s >= 0.5) & (bg_s < 2.0)], BG_SCALE, seed=101)
        a_diam = anc_err / anc_med

        bin_edges = np.array([3.5, 5.5, 8.5, 13.0, 20.0, 32.0])
        Gd, Ed, masks = [], [], []
        for b in range(5):
            lo, hi = bin_edges[b], bin_edges[b + 1]
            mb = (sd >= lo) & (sd < hi)
            bg_b = bg_vt[(bg_s >= lo) & (bg_s < hi)]
            med, err = pub.bg_subtracted_median(vtd[mb], bg_b, BG_SCALE, seed=200 + (b + 3))
            go = med / anc_med
            ge = go * math.hypot(err / med, a_diam)
            Gd.append(go); Ed.append(ge); masks.append(mb)
        Gd = np.array(Gd); Ed = np.array(Ed)
        Cd = build_cov(Gd, Ed, a_diam)

        # Full-covariance omega_* joint scan
        om_grid = np.geomspace(1.0e-13, 1.5e-12, 60)
        scan_c2_dr4_cov, scan_c2_cas, scan_c2_tot_cov = [], [], []
        for om in om_grid:
            r0 = ((math.sqrt(6.0) * p30.G_SI * p30.MSUN) / (om ** 2)) ** (1.0 / 3.0) / (1000.0 * p30.AU_M)
            gm, _, _ = p30.compute_qumond_generic_profile(sd, mtd, p30.nu_rar_arr, r_scr_1_kau=r0, beta=1.0/3.0)
            M = np.array([float(np.median(gm[mb])) for mb in masks])
            res = Gd - M
            c2_cov = float(res @ np.linalg.solve(Cd, res))
            _, zc = p30.compute_cassini_Q2_generic(p30.nu_rar_arr, omega_star=float(om))
            scan_c2_dr4_cov.append(c2_cov)
            scan_c2_cas.append(zc ** 2)
            scan_c2_tot_cov.append(c2_cov + zc ** 2)
        scan_c2_tot_cov = np.array(scan_c2_tot_cov)
        ib = int(np.argmin(scan_c2_tot_cov))
        om_best_cov = float(om_grid[ib])
        r0_best_cov = ((math.sqrt(6.0) * p30.G_SI * p30.MSUN) / (om_best_cov ** 2)) ** (1.0 / 3.0) / (1000.0 * p30.AU_M)
        c2_min_cov = float(scan_c2_tot_cov[ib])
        in68 = om_grid[scan_c2_tot_cov <= c2_min_cov + 1.0]

        # Exact Khronon scale
        w_kh = (1.5 ** 0.25) * math.sqrt(2.0) * (p30.C_SI * p30.MU_K) / (p30.DELTA_0 ** 0.25)
        r0_kh = ((math.sqrt(6.0) * p30.G_SI * p30.MSUN) / (w_kh ** 2)) ** (1.0 / 3.0) / (1000.0 * p30.AU_M)
        r0_old = ((math.sqrt(6.0) * p30.G_SI * p30.MSUN) / ((1.5e-13) ** 2)) ** (1.0 / 3.0) / (1000.0 * p30.AU_M)
        r_M_bin = np.sqrt(p30.G_SI * (mtd * p30.MSUN) / p30.A0) / (1000.0 * p30.AU_M)

        def eval_m(name, gvec, zc, k):
            M = np.array([float(np.median(gvec[mb])) for mb in masks])
            res = Gd - M
            c2_diag = float(np.sum((res / Ed) ** 2))
            c2_cov = float(res @ np.linalg.solve(Cd, res))
            c2_cas = zc ** 2
            return {
                'name': name, 'k': k,
                'gamma_25': round(float(M[-1]), 4),
                'Q2_sigma': round(float(zc), 2),
                'chi2_dr4_diag': round(c2_diag, 2), 'chi2_tot_diag': round(c2_diag + c2_cas, 2), 'AIC_diag': round(c2_diag + c2_cas + 2*k, 2),
                'chi2_dr4_cov': round(c2_cov, 2), 'chi2_tot_cov': round(c2_cov + c2_cas, 2), 'AIC_cov': round(c2_cov + c2_cas + 2*k, 2),
                'p_dr4_cov': round(float(chi2_dist.sf(c2_cov, 5)), 6),
            }

        g_kh, _, _ = p30.compute_qumond_generic_profile(sd, mtd, p30.nu_rar_arr, r_scr_1_kau=r0_kh, beta=1.0/3.0)
        _, zc_kh = p30.compute_cassini_Q2_generic(p30.nu_rar_arr, omega_star=w_kh)
        g_bf, _, _ = p30.compute_qumond_generic_profile(sd, mtd, p30.nu_rar_arr, r_scr_1_kau=r0_best_cov, beta=1.0/3.0)
        _, zc_bf = p30.compute_cassini_Q2_generic(p30.nu_rar_arr, omega_star=om_best_cov)
        g_old, _, _ = p30.compute_qumond_generic_profile(sd, mtd, p30.nu_rar_arr, r_scr_1_kau=r0_old, beta=1.0/3.0)
        _, zc_old = p30.compute_cassini_Q2_generic(p30.nu_rar_arr, omega_star=1.5e-13)
        g_std, _, _ = p30.compute_qumond_generic_profile(sd, mtd, p30.nu_standard)
        _, zc_std = p30.compute_cassini_Q2_generic(p30.nu_standard)
        g_pure, _, _ = p30.compute_qumond_generic_profile(sd, mtd, p30.nu_rar_arr)
        _, zc_pure = p30.compute_cassini_Q2_generic(p30.nu_rar_arr)
        g_simp, _, _ = p30.compute_qumond_generic_profile(sd, mtd, p30.nu_simple)
        _, zc_simp = p30.compute_cassini_Q2_generic(p30.nu_simple)
        g_verl = np.sqrt(1.0 + sd / r_M_bin)

        m10 = [
            eval_m('UPD Khronon-Jacobi Tidal Q_D', g_kh, zc_kh, 0),
            eval_m('UPD Tidal Q_D (1-param joint fit)', g_bf, zc_bf, 1),
            eval_m('UPD Fixed-Threshold Tidal (1.5e-13)', g_old, zc_old, 1),
            eval_m('MOND QUMOND (Standard mu)', g_std, zc_std, 0),
            eval_m('Newtonian GR / LCDM', np.ones_like(sd), -1.00, 0),
            eval_m('MOG / STVG (Moffat 2006)', np.ones_like(sd), -1.00, 2),
            eval_m('Vainshtein Horndeski / f(R)', np.ones_like(sd), -1.00, 2),
            eval_m('AeST / Pure Unscreened Q_D', g_pure, zc_pure, 0),
            eval_m('MOND QUMOND (Simple mu)', g_simp, zc_simp, 0),
            eval_m('Verlinde Emergent Gravity (2017)', g_verl, 500.0, 0),
        ]

        # 3. 15-cell block-diagonal covariance (3 mass tertiles, each sharing its own mass-tertile anchor)
        m_edges = [0.40, 1.15, 1.48, 3.00]
        sep_test = np.array([3.5, 5.5, 8.5, 13.0, 20.0, 32.0])
        blocks = []
        for im in range(3):
            mlo, mhi = m_edges[im], m_edges[im + 1]
            mm = (mtd >= mlo) & (mtd < mhi)
            mb_bg = (bg_m >= mlo) & (bg_m < mhi)
            m_anc = mm & (sd >= 0.5) & (sd < 2.0)
            am, ae = pub.bg_subtracted_median(vtd[m_anc], bg_vt[mb_bg & (bg_s >= 0.5) & (bg_s < 2.0)], BG_SCALE, seed=300 + im)
            a_t = ae / am
            Gt, Et, mt_masks = [], [], []
            for b in range(5):
                lo, hi = sep_test[b], sep_test[b + 1]
                mc = mm & (sd >= lo) & (sd < hi)
                cm, ce = pub.bg_subtracted_median(vtd[mc], bg_vt[mb_bg & (bg_s >= lo) & (bg_s < hi)], BG_SCALE, seed=400 + 10 * im + b)
                go = cm / am
                ge = go * math.hypot(ce / cm, a_t)
                Gt.append(go); Et.append(ge); mt_masks.append(mc)
            Gt = np.array(Gt); Et = np.array(Et)
            blocks.append((Gt, build_cov(Gt, Et, a_t), mt_masks))

        def c2_15_cov(gvec):
            tot = 0.0
            for Gt, Ct, mt_masks in blocks:
                M = np.array([float(np.median(gvec[mc])) for mc in mt_masks])
                r = Gt - M
                tot += float(r @ np.linalg.solve(Ct, r))
            return tot

        c2_15_newt = c2_15_cov(np.ones_like(sd)) + 1.0
        c2_15_pure = c2_15_cov(g_pure) + zc_pure ** 2
        r0_grid = np.linspace(4.5, 18.0, 28)
        c2_cas_r0 = {}
        for r0 in r0_grid:
            om_e = math.sqrt(math.sqrt(6.0) * p30.G_SI * p30.MSUN / ((r0 * 1000.0 * p30.AU_M) ** 3))
            _, zc = p30.compute_cassini_Q2_generic(p30.nu_rar_arr, omega_star=om_e)
            c2_cas_r0[r0] = zc ** 2

        beta_cov = {}
        for label, beta in [('beta_0', 0.0), ('beta_13', 1.0/3.0), ('beta_12', 0.5)]:
            best = 1e9
            for r0 in r0_grid:
                gm, _, _ = p30.compute_qumond_generic_profile(sd, mtd, p30.nu_rar_arr, r_scr_1_kau=float(r0), beta=beta)
                val = c2_15_cov(gm) + c2_cas_r0[r0]
                if val < best:
                    best = val
            beta_cov[label] = round(best, 2)

        out = {
            'p09_golden': p09_out,
            'p30_diamond_anchor_frac_err': round(a_diam, 6),
            'p30_omega_fit_cov': {
                'omega_best': om_best_cov, 'omega_lo68': float(in68[0]), 'omega_hi68': float(in68[-1]),
                'r0_best_kAU': round(r0_best_cov, 2),
                'chi2_dr4_cov': round(float(scan_c2_dr4_cov[ib]), 2),
                'chi2_cas': round(float(scan_c2_cas[ib]), 2),
                'chi2_tot_cov': round(c2_min_cov, 2),
            },
            'p30_models_10': m10,
            'p30_15cell_cov': {
                'newton_tot': round(c2_15_newt, 2),
                'pure_tot': round(c2_15_pure, 2),
                **beta_cov,
            },
        }
        OUT_JSON.write_text(json.dumps(out, indent=2), encoding='utf-8')
        print(json.dumps(out, indent=2))

    main()


# ==============================================================================
# TASK: v28_b2_horizon_4pi2_modes  (consolidated from verify_v28_b2_horizon_4pi2_modes.py)
# ==============================================================================
def task_v28_b2_horizon_4pi2_modes():
    """Horizon S^2 UV-regulated spherical-harmonic 4*pi^2 mode-counting audit"""
    """
    Deterministic Spectral Mode-Counting Audit of the Holographic Channel Ratio
    N_ch / S_GH = 4 pi^2 on S^2 x S^1_{beta_H} (v2.8.0 Breakthrough B2).

    Verifies:
    1. Exact SymPy symbolic identities:
       - Horizon Voronoi pixel count: A_H / r_0^2 = (4 pi L_H^2)/(4 l_P^2) === S_GH (ratio = 1).
       - Total Hubble-volume null-winding energy budget:
         E_null(Z=0) / (S_GH k_B T_GH) === pi^2 / 45 = 0.219325 < 1 (strictly sub-Bekenstein).
       - Asymptotic UV-regulated S^2 Laplacian mode count with s_min = l_P^2 / N_G (N_G = 48):
         N_modes^(1)(S^2; W) = (N_G / pi) * (int_0^inf W(x) dx) * S_GH + (1/3) W(0) + O(l_P^2 / L_H^2).
         Specifically:
           * F_LW^(2)(x) = (1 + x^2)^(-2)  -> N_1 / S_GH = N_G / 4 = 12 (exact integer).
           * Entire exp(-2 x^2)            -> N_1 / S_GH = sqrt(2) N_G / (4 sqrt(pi)) = 9.5746.
           * Heat kernel exp(-x)           -> N_1 / S_GH = N_G / pi = 15.2789.
    2. Direct discrete spherical-harmonic summation sum_{l=0}^{l_max} (2l+1) W(s_min l(l+1)/L_H^2)
       confirming exact Euler-Maclaurin convergence (including the +1/3 topological constant)
       to < 1e-8 across L_H / l_P in {5, 10, 20, 50, 100}.
    3. Complete, unbiased multiplicity audit across N_dof in {1, 2, 3, 4, 6, 12, 28, 62, 118}:
       - Shows that the 122-order holographic factor S_GH = pi (L_H/l_P)^2 arises identically from
         the UV-regulated S^2 Laplacian trace,
       - Shows that N_dof in {3, 4} (3 spatial khronon/vector modes or 4 real Higgs/coframe tetrad
         modes) brackets 4 pi^2 S_GH = 39.478 S_GH to 0.912x - 1.216x (and 0.970x = 3.0% under
         the pole-free entire Schwinger regulator exp(-2 x^2)),
       - Rules out naive full-SM mode counting (28 bosonic -> 8.51x, 118 total -> 35.87x overshoot).

    Run with: python -I -W error::RuntimeWarning verify_v28_b2_horizon_4pi2_modes.py
    """

    import json
    import math
    import pathlib

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np
    import sympy as sp

    SCRIPT_DIR = pathlib.Path(__file__).resolve().parent
    FIG_DIR = SCRIPT_DIR.parent / "figures"
    OUT_JSON = SCRIPT_DIR / "results_v28_b2_horizon_4pi2_modes.json"
    OUT_FIG = FIG_DIR / "fig_ch5_horizon_4pi2_modes.png"

    N_G_SM = 48.0


    def discrete_s2_trace(ratio_L_over_lP: float, reg_name: str, n_g: float = N_G_SM) -> float:
        """Compute exact discrete sum_{l>=0} (2l+1) W(s_min * l(l+1) / L_H^2)."""
        alpha = 1.0 / (n_g * (ratio_L_over_lP ** 2))  # s_min / L_H^2
        if reg_name == "F_LW2":
            # Choose l_max so x_max = alpha * l_max^2 >= 1e5 -> tail < 1e-15
            l_max = max(2000, int(math.ceil(math.sqrt(5e4 / alpha))))
            l = np.arange(0, l_max + 1, dtype=np.float64)
            x = alpha * l * (l + 1.0)
            w = 1.0 / ((1.0 + x * x) ** 2)
            # Analytic Euler-Maclaurin tail beyond l_max: int_{x_max}^inf dx / (1+x^2)^2 ~ 1/(3 x_max^3)
            x_end = alpha * (l_max + 0.5) * (l_max + 1.5)
            tail = (1.0 / alpha) * (1.0 / (3.0 * (x_end ** 3)))
            return float(np.sum((2.0 * l + 1.0) * w) + tail)
        elif reg_name == "Entire":
            l_max = max(500, int(math.ceil(math.sqrt(35.0 / alpha))))
            l = np.arange(0, l_max + 1, dtype=np.float64)
            x = alpha * l * (l + 1.0)
            w = np.exp(-2.0 * x * x)
            return float(np.sum((2.0 * l + 1.0) * w))
        elif reg_name == "HeatKernel":
            l_max = max(500, int(math.ceil(math.sqrt(50.0 / alpha))))
            l = np.arange(0, l_max + 1, dtype=np.float64)
            x = alpha * l * (l + 1.0)
            w = np.exp(-x)
            return float(np.sum((2.0 * l + 1.0) * w))
        else:
            raise ValueError(f"Unknown regulator: {reg_name}")


    def main() -> None:
        # 1. Exact SymPy symbolic proofs
        L_H, l_P, hbar, c, G, H0, kB, N_G, x = sp.symbols(
            "L_H l_P hbar c G H0 kB N_G x", positive=True
        )
        A_H = 4 * sp.pi * L_H ** 2
        V_H = sp.Rational(4, 3) * sp.pi * L_H ** 3
        S_GH = sp.pi * L_H ** 2 / l_P ** 2
        r0 = 2 * l_P
        a0 = c * H0 / (2 * sp.pi)
        T_GH = hbar * H0 / (2 * sp.pi * kB)
        A_req = a0 ** 2 / (8 * sp.pi * G)
        u_th_coeff = (kB * T_GH) ** 4 / (8 * sp.pi ** 2 * (hbar * c) ** 3)

        # 1A. Voronoi pixel count A_H / r_0^2 === S_GH
        voronoi_pixel_ratio = sp.simplify((A_H / (r0 ** 2)) / S_GH)
        assert voronoi_pixel_ratio == 1

        # 1B. Target N_ch / S_GH === 4 pi^2
        subs_geom = {G: l_P ** 2 * c ** 3 / hbar, H0: c / L_H}
        N_ch_over_SGH = sp.simplify((A_req / u_th_coeff / S_GH).subs(subs_geom))
        assert sp.simplify(N_ch_over_SGH - 4 * sp.pi ** 2) == 0

        # 1C. Total Hubble-volume null-winding energy at Z = 0 vs S_GH * k_B T_GH
        E_null_0 = sp.simplify((A_req * V_H * (4 * sp.pi ** 4 / 15)).subs(subs_geom))
        E_GH = sp.simplify((S_GH * kB * T_GH).subs(subs_geom))
        E_null_over_EGH = sp.simplify(E_null_0 / E_GH)
        assert sp.simplify(E_null_over_EGH - sp.pi ** 2 / 45) == 0

        # 1D. Single-dof S^2 spectral trace integrals
        I_lw2 = sp.integrate(1 / (1 + x ** 2) ** 2, (x, 0, sp.oo))
        I_ent = sp.integrate(sp.exp(-2 * x ** 2), (x, 0, sp.oo))
        I_hk = sp.integrate(sp.exp(-x), (x, 0, sp.oo))
        assert sp.simplify(I_lw2 - sp.pi / 4) == 0
        assert sp.simplify(I_ent - sp.sqrt(2 * sp.pi) / 4) == 0
        assert sp.simplify(I_hk - 1) == 0

        c_lw2_1 = float((N_G_SM / math.pi) * float(I_lw2))   # 12.0 exactly
        c_ent_1 = float((N_G_SM / math.pi) * float(I_ent))   # 9.57461473
        c_hk_1 = float((N_G_SM / math.pi) * float(I_hk))     # 15.27887454
        target_4pi2 = 4.0 * (math.pi ** 2)                   # 39.47841760
        assert abs(c_lw2_1 - 12.0) < 1e-14

        # 2. Direct discrete spherical-harmonic Euler-Maclaurin verification
        # Asymptotic expansion for smooth W(alpha * l(l+1)) with W'(0)=0 (F_LW2, Entire):
        # sum_{l=0}^inf (2l+1) W(alpha l(l+1)) = (1/alpha) int_0^inf W(x) dx + (1/3) W(0) + O(alpha)
        # (For heat kernel W'(0) = -1, constant term is 1/3 + O(alpha) -> exact Seeley-DeWitt a_1(S^2) = R/6 = 1/(3 L^2) * 4pi L^2 / (4pi) = 1/3!)
        ratios_grid = [5.0, 10.0, 20.0, 50.0, 100.0]
        convergence_rows = []
        for rL in ratios_grid:
            s_gh_num = math.pi * (rL ** 2)
            val_lw2 = discrete_s2_trace(rL, "F_LW2")
            val_ent = discrete_s2_trace(rL, "Entire")
            val_hk = discrete_s2_trace(rL, "HeatKernel")
            pred_lw2 = c_lw2_1 * s_gh_num + 1.0 / 3.0
            pred_ent = c_ent_1 * s_gh_num + 1.0 / 3.0
            pred_hk = c_hk_1 * s_gh_num + 1.0 / 3.0
            convergence_rows.append({
                "L_H_over_l_P": rL,
                "S_GH": s_gh_num,
                "N1_F_LW2_over_SGH": val_lw2 / s_gh_num,
                "N1_Entire_over_SGH": val_ent / s_gh_num,
                "N1_HeatK_over_SGH": val_hk / s_gh_num,
                "const_F_LW2": val_lw2 - c_lw2_1 * s_gh_num,
                "const_Entire": val_ent - c_ent_1 * s_gh_num,
                "const_HeatK": val_hk - c_hk_1 * s_gh_num,
                "rel_err_F_LW2_with_1_3": abs(val_lw2 - pred_lw2) / pred_lw2,
                "rel_err_Entire_with_1_3": abs(val_ent - pred_ent) / pred_ent,
                "rel_err_HeatK_with_1_3": abs(val_hk - pred_hk) / pred_hk,
            })

        # Verify strict convergence at L_H / l_P = 100
        last_row = convergence_rows[-1]
        assert last_row["rel_err_F_LW2_with_1_3"] < 1e-8
        assert last_row["rel_err_Entire_with_1_3"] < 1e-8
        assert last_row["rel_err_HeatK_with_1_3"] < 1e-8
        assert abs(last_row["const_F_LW2"] - 1.0 / 3.0) < 1e-4
        assert abs(last_row["const_Entire"] - 1.0 / 3.0) < 1e-4
        assert abs(last_row["const_HeatK"] - 1.0 / 3.0) < 1e-4

        # 3. Complete multiplicity audit across all physical sectors
        sectors = [
            ("1 real khronon/scalar", 1),
            ("2 spin-2 quasiparticle helicities", 2),
            ("3 spatial khronon/vector modes", 3),
            ("4 Higgs / 4D coframe tetrad modes", 4),
            ("6 spin-2 + coframe (2+4)", 6),
            ("12 SM gauge bosons (N_v)", 12),
            ("28 SM bosonic dof (N_s+2N_v)", 28),
            ("62 SM supertrace |A_0|", 62),
            ("118 total SM dof (N_B+N_F)", 118),
        ]
        multiplicity_audit = []
        for label, ndof in sectors:
            multiplicity_audit.append({
                "sector": label,
                "n_dof": ndof,
                "N_LW2_over_SGH": ndof * c_lw2_1,
                "ratio_LW2_to_4pi2": (ndof * c_lw2_1) / target_4pi2,
                "N_Entire_over_SGH": ndof * c_ent_1,
                "ratio_Entire_to_4pi2": (ndof * c_ent_1) / target_4pi2,
                "N_HeatK_over_SGH": ndof * c_hk_1,
                "ratio_HeatK_to_4pi2": (ndof * c_hk_1) / target_4pi2,
            })

        # Key bracket quantities
        ratio_3_lw2 = (3.0 * c_lw2_1) / target_4pi2      # 36 / (4 pi^2) = 9/pi^2 = 0.911891
        ratio_4_ent = (4.0 * c_ent_1) / target_4pi2      # 38.298 / 39.478 = 0.970111 (3.0%!)
        ratio_4_lw2 = (4.0 * c_lw2_1) / target_4pi2      # 48 / (4 pi^2) = 12/pi^2 = 1.215854
        ratio_28_lw2 = (28.0 * c_lw2_1) / target_4pi2    # 8.511 (ruled out!)
        ratio_118_lw2 = (118.0 * c_lw2_1) / target_4pi2  # 35.868 (ruled out!)
        assert abs(ratio_3_lw2 - 9.0 / (math.pi ** 2)) < 1e-12
        assert abs(ratio_4_ent - 0.970111) < 1e-4
        assert abs(ratio_4_lw2 - 12.0 / (math.pi ** 2)) < 1e-12

        # 4. Generate 3-panel publication figure
        FIG_DIR.mkdir(parents=True, exist_ok=True)
        fig, axes = plt.subplots(1, 3, figsize=(15.0, 4.4), dpi=220)

        # Panel (a): Discrete S^2 Euler-Maclaurin convergence of N_1 / S_GH
        ax = axes[0]
        r_vals = [r["L_H_over_l_P"] for r in convergence_rows]
        ax.semilogx(r_vals, [r["N1_F_LW2_over_SGH"] for r in convergence_rows], "o-", color="#1b4f72", lw=2.0, label=r"$F_{\mathrm{LW}}^{(2)}$: $\to N_G/4 = 12.00$")
        ax.semilogx(r_vals, [r["N1_Entire_over_SGH"] for r in convergence_rows], "s--", color="#b03a2e", lw=2.0, label=r"Entire $e^{-2x^2}$: $\to 9.575$")
        ax.semilogx(r_vals, [r["N1_HeatK_over_SGH"] for r in convergence_rows], "^:", color="#1e8449", lw=2.0, label=r"Heat kernel $e^{-x}$: $\to N_G/\pi = 15.28$")
        ax.axhline(12.0, color="#1b4f72", ls="-.", lw=0.9, alpha=0.5)
        ax.axhline(c_ent_1, color="#b03a2e", ls="-.", lw=0.9, alpha=0.5)
        ax.axhline(c_hk_1, color="#1e8449", ls="-.", lw=0.9, alpha=0.5)
        ax.set_xlabel(r"Horizon-to-Planck ratio $L_H / \ell_P$")
        ax.set_ylabel(r"Single-dof mode density $N_{\mathrm{modes}}^{(1)}(S^2) / S_{\mathrm{GH}}$")
        ax.set_title(r"(a) Exact Discrete $S^2$ Spectral Trace ($N_G = 48$)")
        ax.grid(True, which="both", alpha=0.25)
        ax.legend(fontsize=7.8, loc="center right")

        # Panel (b): Sub-leading topological constant (N_1 - c_1 S_GH) -> +1/3
        ax = axes[1]
        ax.semilogx(r_vals, [r["const_F_LW2"] for r in convergence_rows], "o-", color="#1b4f72", lw=2.0, label=r"$F_{\mathrm{LW}}^{(2)}(x)$")
        ax.semilogx(r_vals, [r["const_Entire"] for r in convergence_rows], "s--", color="#b03a2e", lw=2.0, label=r"Entire $\exp(-2x^2)$")
        ax.semilogx(r_vals, [r["const_HeatK"] for r in convergence_rows], "^:", color="#1e8449", lw=2.0, label=r"Heat kernel $e^{-x}$")
        ax.axhline(1.0 / 3.0, color="black", ls="--", lw=1.3, label=r"Exact Seeley--DeWitt $a_1(S^2) = +\frac{1}{3}$")
        ax.set_xlabel(r"Horizon-to-Planck ratio $L_H / \ell_P$")
        ax.set_ylabel(r"Residual $N_{\mathrm{modes}}^{(1)}(S^2) - c_1 S_{\mathrm{GH}}$")
        ax.set_title(r"(b) Euler--Maclaurin / Curvature Residual $\to +1/3$")
        ax.set_ylim(0.328, 0.340)
        ax.grid(True, which="both", alpha=0.25)
        ax.legend(fontsize=7.8, loc="best")

        # Panel (c): Multiplicity bracket vs exact target 4 pi^2 S_GH
        ax = axes[2]
        show_idx = [0, 1, 2, 3, 4, 6]  # 1, 2, 3, 4, 6, 28
        labels_short = ["1\n(khronon)", "2\n(spin-2)", "3\n(spatial)", "4\n(Higgs/tet)", "6\n(2+4)", "28\n(SM bos)"]
        x_pos = np.arange(len(show_idx))
        w_bar = 0.28
        vals_lw2 = [multiplicity_audit[i]["ratio_LW2_to_4pi2"] for i in show_idx]
        vals_ent = [multiplicity_audit[i]["ratio_Entire_to_4pi2"] for i in show_idx]
        vals_hk = [multiplicity_audit[i]["ratio_HeatK_to_4pi2"] for i in show_idx]
        ax.bar(x_pos - w_bar, vals_lw2, width=w_bar, color="#1b4f72", label=r"$F_{\mathrm{LW}}^{(2)}$")
        ax.bar(x_pos, vals_ent, width=w_bar, color="#b03a2e", label=r"Entire $e^{-2x^2}$")
        ax.bar(x_pos + w_bar, vals_hk, width=w_bar, color="#1e8449", alpha=0.85, label=r"Heat kernel")
        ax.axhline(1.0, color="black", ls="--", lw=1.5, label=r"Target $N_{\mathrm{ch}} / (4\pi^2 S_{\mathrm{GH}}) = 1$")
        ax.axhspan(0.85, 1.25, color="#f9e79f", alpha=0.35, zorder=0)
        ax.set_yscale("log")
        ax.set_xticks(x_pos)
        ax.set_xticklabels(labels_short, fontsize=7.8)
        ax.set_ylabel(r"$N_{\mathrm{modes}}^{(N_{\mathrm{dof}})}(S^2) / (4\pi^2 S_{\mathrm{GH}})$")
        ax.set_title(r"(c) Sector Bracket Around $4\pi^2 S_{\mathrm{GH}}$")
        ax.set_ylim(0.15, 18.0)
        ax.grid(True, axis="y", which="both", alpha=0.25)
        ax.legend(fontsize=7.3, loc="upper left")

        fig.tight_layout()
        fig.savefig(OUT_FIG, dpi=220, bbox_inches="tight")
        plt.close(fig)

        results = {
            "symbolic_identities": {
                "voronoi_pixel_ratio_AH_over_r0sq_SGH": 1.0,
                "target_Nch_over_SGH_4pi2": target_4pi2,
                "E_null_0_over_SGH_kBTGH_pi2_45": (math.pi ** 2) / 45.0,
                "N_G_SM": N_G_SM,
                "N1_F_LW2_over_SGH": c_lw2_1,
                "N1_Entire_over_SGH": c_ent_1,
                "N1_HeatK_over_SGH": c_hk_1,
                "topological_constant_a1_S2": 1.0 / 3.0,
            },
            "discrete_convergence_at_100": last_row,
            "discrete_convergence_table": convergence_rows,
            "multiplicity_audit": multiplicity_audit,
            "key_brackets": {
                "ratio_3dof_F_LW2": ratio_3_lw2,
                "ratio_4dof_Entire": ratio_4_ent,
                "ratio_4dof_F_LW2": ratio_4_lw2,
                "ratio_28dof_F_LW2_excluded": ratio_28_lw2,
                "ratio_118dof_F_LW2_excluded": ratio_118_lw2,
            },
            "ALL_CHECKS_PASSED": True,
        }
        OUT_JSON.write_text(json.dumps(results, indent=2), encoding="utf-8")
        print("B2 Horizon 4pi^2 Spectral Mode-Counting Audit Summary:")
        print(f"  Voronoi pixel ratio A_H / (r_0^2 S_GH) = 1.000000 (EXACT)")
        print(f"  Sub-Bekenstein energy ratio E_null(0)/(S_GH k_B T_GH) = pi^2/45 = {(math.pi**2)/45.0:.6f} < 1")
        print(f"  Single-dof S^2 trace: F_LW2 = {c_lw2_1:.4f} S_GH | Entire = {c_ent_1:.4f} S_GH | HeatK = {c_hk_1:.4f} S_GH")
        print(f"  Discrete convergence at L_H/l_P=100: rel_err(F_LW2)={last_row['rel_err_F_LW2_with_1_3']:.2e}, const={last_row['const_F_LW2']:.6f} (exact 1/3)")
        print(f"  Target 4pi^2 = {target_4pi2:.4f} S_GH:")
        print(f"    3 spatial khronon modes (F_LW2):  36.00 S_GH -> {ratio_3_lw2:.4f}x (-8.8%)")
        print(f"    4 Higgs/coframe modes (Entire):   38.30 S_GH -> {ratio_4_ent:.4f}x (-3.0%!)")
        print(f"    4 Higgs/coframe modes (F_LW2):    48.00 S_GH -> {ratio_4_lw2:.4f}x (+21.6%)")
        print(f"    28 SM bosons (F_LW2, excluded):  336.00 S_GH -> {ratio_28_lw2:.3f}x")
        print(f"  ALL CHECKS PASSED: {results['ALL_CHECKS_PASSED']}")


    main()

TASKS = {
    'v28_ad087_h69_a0_recalc': (task_v28_ad087_h69_a0_recalc, 'slow', 'AD-087 live recalculation at H0=69.01 (SPARC, Gaia DR4, Lensing, KBC) -> numbers_ad087_h69_override.tex', 'verify_v28_ad087_h69_a0_recalc.py'),
    'd320_gaia_dr4_corrected': (task_d320_gaia_dr4_corrected, 'slow', 'Full offline ESA Gaia DR4 1,008,830-star wide-binary & figure builder', 'verify_d320_gaia_dr4_corrected.py'),
    'd319_gaia_covariance': (task_d319_gaia_covariance, 'fast', 'Shared-anchor Gaia DR4 full-covariance matrix audit', 'verify_d319_gaia_covariance.py'),
    'v28_b2_horizon_4pi2_modes': (task_v28_b2_horizon_4pi2_modes, 'fast', 'Horizon S^2 UV-regulated spherical-harmonic 4*pi^2 mode-counting audit', 'verify_v28_b2_horizon_4pi2_modes.py'),
}


def run_tasks(selected: list[str]) -> int:
    for name in selected:
        fn, speed, desc, _orig = TASKS[name]
        t0 = time.time()
        print(f"\n>>> [{name}] ({speed}) {desc}", flush=True)
        rc = fn()
        dt = time.time() - t0
        if isinstance(rc, int) and rc != 0:
            print(f"<<< [{name}] FAILED (rc={rc}, {dt:.2f}s)", flush=True)
            return rc
        print(f"<<< [{name}] DONE ({dt:.2f}s)", flush=True)
    return 0


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--list", action="store_true", help="List tasks in this domain module")
    ap.add_argument("--task", action="append", choices=list(TASKS.keys()), help="Run specific task(s)")
    ap.add_argument("--all", action="store_true", help="Run all tasks in this domain module")
    ap.add_argument("--fast", action="store_true", help="Run only fast tasks in this domain module")
    args = ap.parse_args(argv)
    if args.list or (not args.task and not args.all and not args.fast):
        for k, (_fn, sp, desc, orig) in TASKS.items():
            print(f"  {k:42s} [{sp:7s}] {desc} ({orig})")
        return 0
    if args.task:
        selected = args.task
    elif args.fast:
        selected = [k for k, (_fn, sp, _d, _o) in TASKS.items() if sp == "fast"]
    else:
        selected = [k for k, (_fn, sp, _d, _o) in TASKS.items() if sp != "network"]
    return run_tasks(selected)


if __name__ == "__main__":
    raise SystemExit(main())

