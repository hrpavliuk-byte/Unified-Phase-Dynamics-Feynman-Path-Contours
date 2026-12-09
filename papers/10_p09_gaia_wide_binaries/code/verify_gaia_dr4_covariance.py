#!/usr/bin/env python3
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

P09_CODE = pathlib.Path(__file__).resolve().parent
P30_CODE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(P09_CODE))
sys.path.insert(0, str(P30_CODE))

import analyze_gaia_dr4_allsky_pub as pub
import run_p30_master_analysis as p30

GAIA_RAW = pathlib.Path(__import__('os').environ.get('GAIA_DR4_RAW_DIR', str(pathlib.Path(__file__).resolve().parent / 'gaia_dr4_raw')))
OUT_JSON = pathlib.Path(__file__).resolve().parent / 'results_gaia_dr4_covariance.json'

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

if __name__ == '__main__':
    main()
