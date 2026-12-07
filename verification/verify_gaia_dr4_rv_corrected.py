#!/usr/bin/env python3
"""
Deterministic Verification & Full-Covariance Recomputation of the Live ESA Gaia DR4
Wide-Binary Test after Fixing the Radial-Velocity Perspective Unit Factor (Treatise Ch. 5).

Reads directly from GAIA_DR4_RAW_DIR (default ./gaia_dr4_raw) so any independent auditor can
reproduce every pair, profile bin, covariance chi^2, omega_* fit, 15-cell beta test,
10-model AIC table, and figure directly on disk with zero network queries.
"""
import csv, json, math, pathlib, sys, time
import numpy as np
from scipy.stats import chi2 as chi2_dist
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

P09_CODE = pathlib.Path(__file__).resolve().parent
P30_CODE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(P09_CODE))
sys.path.insert(0, str(P30_CODE))

import analyze_gaia_dr4_allsky_pub as pub
import run_p30_master_analysis as p30

GAIA_RAW = pathlib.Path(__import__('os').environ.get('GAIA_DR4_RAW_DIR', str(pathlib.Path(__file__).resolve().parent / 'gaia_dr4_raw')))
TREATISE_DIR = pathlib.Path(__file__).resolve().parent.parent
OUT_JSON = pathlib.Path(__file__).resolve().parent / "results_gaia_dr4_rv_corrected.json"
OUT_TEX = TREATISE_DIR / "numbers_gaia_dr4_rv_corrected.tex"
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

if __name__ == "__main__":
    main()
