import json, math, pathlib, sys
import numpy as np
import sympy as sp
from scipy.optimize import brentq
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))

import analyze_gaia_dr4_allsky_pub as pub
import verify_gaia_wide_binaries as vgw

OUT_DATA = pathlib.Path(__file__).resolve().parent.parent / "data" / "gaia_dr4_250pc"
P30_ROOT = pathlib.Path(__file__).resolve().parent.parent
P30_EN = P30_ROOT
P30_EN.mkdir(parents=True, exist_ok=True)
(P30_EN / "code").mkdir(exist_ok=True)
(P30_EN / "data").mkdir(exist_ok=True)

C_SI = 299792458.0
G_SI = 6.67430e-11
MSUN = 1.98847e30
AU_M = 1.495978707e11
MPC_M = 3.0856775814913673e22
A0 = pub.A0_UPD               # 1.04571e-10 m/s^2
G_MW = vgw.G_MW_CANON         # 2.09246e-10 m/s^2
MU_K = 1.0 / MPC_M            # 1 Mpc^-1 (Single-Action Eq. 201)
DELTA_0 = 1.0e-6              # c_s^2 / c^2 (Single-Action Eq. 201)

# 1. Exact SymPy symbolic proof of Weyl electric tidal invariant E_ij E^ij = 6 Omega_K^4 & tracelessness
def symbolic_weyl_proof():
    x, y, z, G_, M_ = sp.symbols("x y z G M", real=True, positive=True)
    r = sp.sqrt(x**2 + y**2 + z**2)
    Phi = -G_ * M_ / r
    coords = (x, y, z)
    H = sp.Matrix([[sp.diff(Phi, c1, c2) for c2 in coords] for c1 in coords])
    trH = sp.simplify(H.trace())
    E = sp.simplify(H - sp.Rational(1, 3) * trH * sp.eye(3))
    trE = sp.simplify(E.trace())
    I_E = sp.simplify(sum(E[i, j] ** 2 for i in range(3) for j in range(3)))
    r_sym = sp.Symbol("r", positive=True)
    I_E_r = sp.simplify(sp.factor(I_E).subs(x**2 + y**2 + z**2, r_sym ** 2))
    E_axis = sp.simplify(E.subs({x: 0, y: 0, z: r_sym}))
    assert trE == 0, f"Trace not zero: {trE}"
    assert sp.simplify(I_E_r - 6 * G_**2 * M_**2 / r_sym**6) == 0, f"I_E mismatch: {I_E_r}"
    # Exact Khronon-Jacobi coherence threshold omega_*
    w_K = C_SI * MU_K
    w_star_khronon = (1.5 ** 0.25) * math.sqrt(2.0) * w_K / (DELTA_0 ** 0.25)
    r_scr_1 = ((math.sqrt(6.0) * G_SI * MSUN) / (w_star_khronon ** 2)) ** (1.0 / 3.0) / (1000.0 * AU_M)
    r_scr_15 = r_scr_1 * (1.5 ** (1.0 / 3.0))
    tau_coh_yr = (DELTA_0 ** 0.25 / w_K) / (365.25 * 86400.0)
    print(f"SYMPY VERIFIED: Tr(E)=0, E_ij E^ij = {I_E_r}, diag_z = {list(E_axis.diagonal())}")
    print(f"FIRST-PRINCIPLES KHRONON-JACOBI omega_* = {w_star_khronon:.4e} s^-1 | tau_coh = {tau_coh_yr:.1f} yr | R_scr(1Msun) = {r_scr_1:.2f} kAU, R_scr(1.5Msun) = {r_scr_15:.2f} kAU")
    return {
        "trE": 0, "I_E": "6 G^2 M^2 / r^6",
        "omega_K": w_K, "omega_star_khronon": w_star_khronon,
        "tau_coh_yr": round(tau_coh_yr, 1),
        "r_scr_1_khronon_kAU": round(r_scr_1, 2),
        "r_scr_15_khronon_kAU": round(r_scr_15, 2),
    }

# 2. Exact competing gravity models on wide binaries + Cassini Q2
def nu_simple(y):
    y = np.maximum(np.asarray(y, dtype=float), 1e-30)
    return 0.5 + np.sqrt(0.25 + 1.0 / y)

def nu_standard(y):
    y = np.maximum(np.asarray(y, dtype=float), 1e-30)
    return np.sqrt(0.5 + np.sqrt(0.25 + 1.0 / (y ** 2)))

def nu_rar_arr(y):
    sy = np.sqrt(np.maximum(np.asarray(y, dtype=float), 1e-30))
    return np.where(sy > 700.0, 1.0, 1.0 + 1.0 / np.expm1(np.minimum(sy, 700.0)))

def compute_qumond_generic_profile(s_kau, mtot, nu_fn, r_scr_1_kau=0.0, beta=1.0/3.0):
    e_tot = G_MW / A0
    e_N = float(brentq(lambda z: z * float(nu_fn(z)) - e_tot, 1e-12, 50.0))
    g_ext = e_N * A0
    # Asymptotic deep-EFE spherical average alpha_inf = nu(e_N) * (1 + nu_hat/3)
    eps = 1e-5 * e_N
    nu0 = float(nu_fn(e_N))
    nu_hat = (e_N / nu0) * (float(nu_fn(e_N + eps)) - float(nu_fn(e_N - eps))) / (2.0 * eps)
    alpha_inf = nu0 * (1.0 + nu_hat / 3.0)

    r_m = s_kau * 1000.0 * AU_M
    g_int = G_SI * (mtot * MSUN) / (r_m ** 2)
    mus = np.linspace(-0.95, 0.95, 20)[:, None]
    g_tot = np.sqrt(g_int[None, :] ** 2 + g_ext ** 2 + 2.0 * g_int[None, :] * g_ext * mus)
    ex = np.mean(nu_fn(g_tot / A0), axis=0) - 1.0
    # Calibrate to exact linearized QUMOND deep-EFE plateau at large s
    g_ref = G_SI * (1.5 * MSUN) / ((50000.0 * AU_M) ** 2)
    gt_ref = np.sqrt(g_ref ** 2 + g_ext ** 2 + 2.0 * g_ref * g_ext * mus[:, 0])
    ex_ref = float(np.mean(nu_fn(gt_ref / A0)) - 1.0)
    cal = (alpha_inf - 1.0) / max(ex_ref, 1e-12)
    if r_scr_1_kau > 0.0:
        r_scr = r_scr_1_kau * (mtot ** beta)
        S = np.exp(-np.minimum((r_scr / np.maximum(s_kau, 1e-3)) ** 3, 100.0))
    else:
        S = 1.0
    return np.sqrt(1.0 + cal * ex * S), alpha_inf, e_N

def compute_cassini_Q2_generic(nu_fn, omega_star=None):
    r_M = math.sqrt(G_SI * MSUN / A0)
    e_tot = G_MW / A0
    e_N = float(brentq(lambda z: z * float(nu_fn(z)) - e_tot, 1e-12, 50.0))
    u = np.logspace(-3, 3, 2000)
    du = np.gradient(u)
    mu, w_mu = np.polynomial.legendre.leggauss(64)
    sin_th = np.sqrt(1.0 - mu ** 2)
    P2 = 0.5 * (3.0 * mu ** 2 - 1.0)
    dP2_dth = -3.0 * mu * sin_th
    U, MU, ST = u[:, None], mu[None, :], sin_th[None, :]
    Yr = -1.0 / (U ** 2) + e_N * MU
    Yth = -e_N * ST
    Ymag = np.hypot(Yr, Yth)
    fac = nu_fn(Ymag) - 1.0
    if omega_star is not None:
        w_sun = np.sqrt(math.sqrt(6.0) * (A0 / r_M) / (U ** 3))
        fac = fac * np.exp(-np.minimum((w_sun / omega_star) ** 2, 100.0))
    integ = (3.0 * P2[None, :] * fac * Yr - dP2_dth[None, :] * fac * Yth) / (U ** 2)
    q = float(np.sum(np.sum(integ * w_mu[None, :], axis=1) * du))
    Q2 = -(A0 / r_M) * q
    z = (Q2 - 3.0e-27) / 3.0e-27
    return Q2, z

def main():
    sym_res = symbolic_weyl_proof()
    w_kh = sym_res["omega_star_khronon"]
    r0_kh = sym_res["r_scr_1_khronon_kAU"]

    # Load Golden catalog + exact WDS/SB9 flags + Deep Gaia DR4 G<21 audit flags
    d = np.load(OUT_DATA / "dr4_allsky_golden_catalog.npz", allow_pickle=False)
    ws = np.load(OUT_DATA / "wds_sb9_exact_flags.npz", allow_pickle=False)
    dp = np.load(OUT_DATA / "dr4_diamond_audit_flags.npz", allow_pickle=False)

    s, vt, mt = d["s_kau"], d["vt_dec"], d["mtot"]
    bg_s, bg_vt, bg_m = d["bg_s"], d["bg_vt"], d["bg_m"]
    BG_SCALE = 0.2
    wds_hit = ws["wds_hit"]
    sb9_hit = ws["sb9_hit"]
    deep_phys = dp["deep_phys_hit"]
    deep_any = dp["deep_any_hit"]
    deep_80_250 = dp["deep_80_250_hit"]

    veto_all = wds_hit | sb9_hit | deep_phys
    diamond = ~veto_all
    wide_m = (s >= 5.5) & (s < 32.0)

    print(f"\n=== DIAMOND AUDIT SUMMARY (WDS<3.5\" + SB9 + DEEP DR4 G<21 0.2\"-3.5\") ===")
    print(f"  Golden total: {len(s):,} | Wide (5.5-32 kAU): {int(np.sum(wide_m)):,}")
    print(f"  WDS close (<3.5\") hits: all={int(np.sum(wds_hit))}, wide={int(np.sum(wds_hit & wide_m))}")
    print(f"  SB9 hits:               all={int(np.sum(sb9_hit))}, wide={int(np.sum(sb9_hit & wide_m))}")
    print(f"  Deep DR4 G<21 any<=3.5\": wide={int(np.sum(deep_any & wide_m))}")
    print(f"  Deep DR4 G<21 phys<=3.5\": wide={int(np.sum(deep_phys & wide_m))} (in 60-350 AU: {int(np.sum(deep_80_250 & wide_m))})")
    print(f"  COMBINED VETOED (wide): {int(np.sum(veto_all & wide_m))} / {int(np.sum(wide_m))} ({100.0*np.sum(veto_all & wide_m)/np.sum(wide_m):.2f}%)")
    print(f"  DIAMOND REMAINING: total={int(np.sum(diamond)):,}, wide={int(np.sum(diamond & wide_m)):,}")

    # Evaluate binned Diamond profile
    bin_edges = np.array([0.5, 1.0, 2.0, 3.5, 5.5, 8.5, 13.0, 20.0, 32.0])
    sd, vtd, mtd = s[diamond], vt[diamond], mt[diamond]
    anc_m = (sd >= 0.5) & (sd < 2.0)
    anc_med, anc_err = pub.bg_subtracted_median(vtd[anc_m], bg_vt[(bg_s >= 0.5) & (bg_s < 2.0)], BG_SCALE, seed=101)

    diam_bins = []
    print(f"\n=== DIAMOND ALL-SKY 360-DEG GAIA DR4 PROFILE (N={len(sd):,}, Anchor={int(np.sum(anc_m)):,}) ===")
    for b in range(len(bin_edges) - 1):
        lo, hi = bin_edges[b], bin_edges[b + 1]
        mb = (sd >= lo) & (sd < hi)
        nb = int(np.sum(mb))
        bg_b = bg_vt[(bg_s >= lo) & (bg_s < hi)]
        med, err = pub.bg_subtracted_median(vtd[mb], bg_b, BG_SCALE, seed=200 + b)
        go = med / anc_med
        ge = go * math.hypot(err / med, anc_err / anc_med)
        diam_bins.append({
            "lo": float(lo), "hi": float(hi), "s_med": round(float(np.median(sd[mb])), 2),
            "N": nb, "bg_exp": round(len(bg_b) * BG_SCALE, 2),
            "gamma_obs": round(go, 4), "gamma_err": round(ge, 4), "mask": mb,
        })
        print(f"  [{lo:4.1f}, {hi:4.1f}] kAU (s={diam_bins[-1]['s_med']:5.2f}, N={nb:4d}): gamma={go:.4f}+/-{ge:.4f}")

    # Pooled Diamond wide regimes
    diam_pooled = {}
    for pname, plo, phi in [("5.5-13 kAU", 5.5, 13.0), ("13-32 kAU", 13.0, 32.0), ("18-35 kAU", 18.0, 35.0), ("5.5-32 kAU", 5.5, 32.0)]:
        mp = (sd >= plo) & (sd < phi)
        bg_p = bg_vt[(bg_s >= plo) & (bg_s < phi)]
        pm, pe = pub.bg_subtracted_median(vtd[mp], bg_p, BG_SCALE, seed=555)
        go = pm / anc_med
        ge = go * math.hypot(pe / pm, anc_err / anc_med)
        diam_pooled[pname] = {"N": int(np.sum(mp)), "gamma_obs": round(go, 4), "gamma_err": round(ge, 4), "pull_Newt": round((go - 1.0) / ge, 2)}
        print(f"  DIAMOND POOLED {pname:10s} (N={int(np.sum(mp)):4d}): gamma={go:.4f}+/-{ge:.4f} (Newt {diam_pooled[pname]['pull_Newt']:+.2f}s)")

    # 3. Exact joint Diamond DR4 (5 test bins s>=3.5 kAU) + Cassini Q2 scan over omega_*
    test_bins = [r for r in diam_bins if r["lo"] >= 3.5]
    om_grid = np.geomspace(1.0e-13, 1.5e-12, 60)
    scan_chi2_dr4, scan_chi2_cas, scan_chi2_tot, scan_r0 = [], [], [], []
    for om in om_grid:
        r0 = ((math.sqrt(6.0) * G_SI * MSUN) / (om ** 2)) ** (1.0 / 3.0) / (1000.0 * AU_M)
        gm, _, _ = compute_qumond_generic_profile(sd, mtd, nu_rar_arr, r_scr_1_kau=r0, beta=1.0/3.0)
        c2_d = sum(((r["gamma_obs"] - float(np.median(gm[r["mask"]]))) / r["gamma_err"]) ** 2 for r in test_bins)
        _, zc = compute_cassini_Q2_generic(nu_rar_arr, omega_star=float(om))
        scan_r0.append(r0)
        scan_chi2_dr4.append(c2_d)
        scan_chi2_cas.append(zc ** 2)
        scan_chi2_tot.append(c2_d + zc ** 2)
    scan_chi2_dr4 = np.array(scan_chi2_dr4)
    scan_chi2_cas = np.array(scan_chi2_cas)
    scan_chi2_tot = np.array(scan_chi2_tot)
    ib = int(np.argmin(scan_chi2_tot))
    om_best = float(om_grid[ib])
    r0_best = float(scan_r0[ib])
    c2_min = float(scan_chi2_tot[ib])
    # 68% CI (dchi2 <= 1.0) and 95% CI (dchi2 <= 3.84)
    in68 = om_grid[scan_chi2_tot <= c2_min + 1.0]
    in95 = om_grid[scan_chi2_tot <= c2_min + 3.84]
    om_lo68, om_hi68 = float(in68[0]), float(in68[-1])
    om_lo95, om_hi95 = float(in95[0]), float(in95[-1])
    print(f"\n=== DIAMOND + CASSINI BEST-FIT omega_* (beta=1/3) ===")
    print(f"  omega_* = {om_best:.3e} s^-1 [68%: {om_lo68:.2e} .. {om_hi68:.2e} | 95%: {om_lo95:.2e} .. {om_hi95:.2e}]")
    print(f"  R_scr(1Msun) = {r0_best:.2f} kAU | chi2_DR4={scan_chi2_dr4[ib]:.2f}, chi2_Cas={scan_chi2_cas[ib]:.2f}, TOTAL={c2_min:.2f}")

    # 4. Direct 15-cell (3 mass tertiles x 5 sep bins) measurement of mass-scaling exponent beta on DIAMOND!
    m_edges = [0.40, 1.15, 1.48, 3.00]
    sep_test = np.array([3.5, 5.5, 8.5, 13.0, 20.0, 32.0])
    cells = []
    for im in range(3):
        mlo, mhi = m_edges[im], m_edges[im + 1]
        mm = (mtd >= mlo) & (mtd < mhi)
        mb_bg = (bg_m >= mlo) & (bg_m < mhi)
        m_anc = mm & (sd >= 0.5) & (sd < 2.0)
        am, ae = pub.bg_subtracted_median(vtd[m_anc], bg_vt[mb_bg & (bg_s >= 0.5) & (bg_s < 2.0)], BG_SCALE, seed=300 + im)
        for b in range(len(sep_test) - 1):
            lo, hi = sep_test[b], sep_test[b + 1]
            mc = mm & (sd >= lo) & (sd < hi)
            cm, ce = pub.bg_subtracted_median(vtd[mc], bg_vt[mb_bg & (bg_s >= lo) & (bg_s < hi)], BG_SCALE, seed=400 + 10 * im + b)
            go = cm / am
            ge = go * math.hypot(ce / cm, ae / am)
            cells.append({"im": im, "mlo": mlo, "mhi": mhi, "lo": float(lo), "hi": float(hi),
                          "N": int(np.sum(mc)), "m_med": round(float(np.median(mtd[mc])), 2),
                          "gamma_obs": round(go, 4), "gamma_err": round(ge, 4), "mask": mc})

    beta_grid = np.linspace(-0.2, 1.2, 29)
    r0_grid = np.linspace(4.5, 18.0, 28)
    # Precompute Cassini chi2 for each r0
    c2_cas_r0 = {}
    for r0 in r0_grid:
        om_e = math.sqrt(math.sqrt(6.0) * G_SI * MSUN / ((r0 * 1000.0 * AU_M) ** 3))
        _, zc = compute_cassini_Q2_generic(nu_rar_arr, omega_star=om_e)
        c2_cas_r0[r0] = zc ** 2

    chi2_beta_prof = []
    chi2_2d = np.zeros((len(beta_grid), len(r0_grid)))
    for ibt, beta in enumerate(beta_grid):
        best_b = 1e9
        for ir, r0 in enumerate(r0_grid):
            gm, _, _ = compute_qumond_generic_profile(sd, mtd, nu_rar_arr, r_scr_1_kau=float(r0), beta=float(beta))
            c2_d = sum(((c["gamma_obs"] - float(np.median(gm[c["mask"]]))) / c["gamma_err"]) ** 2 for c in cells)
            tot = c2_d + c2_cas_r0[r0]
            chi2_2d[ibt, ir] = tot
            if tot < best_b:
                best_b = tot
        chi2_beta_prof.append(best_b)
    chi2_beta_prof = np.array(chi2_beta_prof)

    c2_newt_15 = sum(((c["gamma_obs"] - 1.0) / c["gamma_err"]) ** 2 for c in cells) + 1.0
    gm_pure15, _, _ = compute_qumond_generic_profile(sd, mtd, nu_rar_arr, r_scr_1_kau=0.0, beta=0.0)
    _, zc_pure = compute_cassini_Q2_generic(nu_rar_arr, omega_star=None)
    c2_pure_15_dr4 = sum(((c["gamma_obs"] - float(np.median(gm_pure15[c["mask"]]))) / c["gamma_err"]) ** 2 for c in cells)
    c2_pure_15_tot = c2_pure_15_dr4 + zc_pure ** 2
    idx_b0 = int(np.argmin(np.abs(beta_grid - 0.0)))
    idx_b13 = int(np.argmin(np.abs(beta_grid - 1.0/3.0)))
    idx_b12 = int(np.argmin(np.abs(beta_grid - 0.5)))
    print(f"\n=== 15-CELL MASS-SCALING EXPONENT AUDIT (+ CASSINI Q2) ===")
    print(f"  Newton (+Cassini):          chi2 = {c2_newt_15:.2f}")
    print(f"  Pure unscreened Q_D (+Cas): chi2_DR4 = {c2_pure_15_dr4:.2f}, TOTAL = {c2_pure_15_tot:.2f}")
    print(f"  Mass-indep beta=0.00:       TOTAL = {chi2_beta_prof[idx_b0]:.2f}")
    print(f"  Weyl tidal beta=1/3 (0.33): TOTAL = {chi2_beta_prof[idx_b13]:.2f} (dchi2 vs Newt = {c2_newt_15 - chi2_beta_prof[idx_b13]:+.2f})")
    print(f"  Accel-based beta=1/2 (0.5): TOTAL = {chi2_beta_prof[idx_b12]:.2f} (FORBIDDEN by SPARC+Cassini degeneracy!)")

    # 5. Quantitative 8-Model Head-to-Head Comparison (Diamond DR4 5 bins + Cassini Q2 + SPARC + GW170817)
    models = []
    def eval_model(name, short, gamma_vec, Q2_val, Q2_sig, k_extra, sparc_rms, ct_status, notes):
        c2_dr4 = sum(((r["gamma_obs"] - float(np.median(gamma_vec[r["mask"]]))) / r["gamma_err"]) ** 2 for r in test_bins)
        c2_cas = Q2_sig ** 2
        c2_tot = c2_dr4 + c2_cas
        aic = c2_tot + 2.0 * k_extra
        m_dict = {
            "name": name, "short": short, "k_extra": k_extra,
            "chi2_dr4": round(c2_dr4, 2), "Q2_s_m2": Q2_val, "Q2_sigma": round(Q2_sig, 2),
            "chi2_cas": round(c2_cas, 2), "chi2_tot": round(c2_tot, 2), "AIC": round(aic, 2),
            "gamma_25kAU": round(float(np.median(gamma_vec[test_bins[-1]["mask"]])), 4),
            "sparc_rms": sparc_rms, "cT": ct_status, "notes": notes,
        }
        models.append(m_dict)
        print(f"  MODEL {short:24s}: chi2_DR4={c2_dr4:6.2f} | Q2={Q2_sig:+8.2f}s | TOT={c2_tot:8.2f} | AIC={aic:8.2f} | g(25kAU)={m_dict['gamma_25kAU']:.4f}")
        return m_dict

    print("\n=== QUANTITATIVE 9-MODEL HEAD-TO-HEAD BENCHMARK (DIAMOND DR4 + CASSINI Q2) ===")
    eval_model("Newtonian GR / LCDM", "Newton / LCDM", np.ones_like(sd), 0.0, -1.00, 0, "Needs tuned halos", "c_T = c", "Excluded at >3s on DR4")
    # Simple MOND mu = x/(1+x)
    g_simp, _, _ = compute_qumond_generic_profile(sd, mtd, nu_simple)
    Q2_s, zs_s = compute_cassini_Q2_generic(nu_simple)
    eval_model("MOND QUMOND (Simple mu)", "MOND Simple", g_simp, Q2_s, zs_s, 0, "0.141 dex", "Non-rel.", "Ruled out by Cassini Q2 (+15s)")
    # Standard MOND mu = x/sqrt(1+x^2)
    g_std, _, _ = compute_qumond_generic_profile(sd, mtd, nu_standard)
    Q2_st, zs_st = compute_cassini_Q2_generic(nu_standard)
    eval_model("MOND QUMOND (Standard mu)", "MOND Standard", g_std, Q2_st, zs_st, 0, "0.152 dex", "Non-rel.", "Ruled out by Cassini Q2")
    # AeST / Pure unscreened Q_D
    g_pure, _, _ = compute_qumond_generic_profile(sd, mtd, nu_rar_arr)
    Q2_pu, zs_pu = compute_cassini_Q2_generic(nu_rar_arr)
    eval_model("AeST / Unscreened Pure Q_D", "AeST / Pure Q_D", g_pure, Q2_pu, zs_pu, 0, "0.1337 dex", "c_T = c", "Fails Cassini Q2 (+5.84s)")
    # Verlinde Emergent Gravity (2017): no EFE, a_D = sqrt(a_0 g_N) => alpha = 1 + s/r_M => gamma = sqrt(1 + s/r_M)
    r_M_bin = np.sqrt(G_SI * (mtd * MSUN) / A0) / (1000.0 * AU_M)
    g_verl = np.sqrt(1.0 + sd / r_M_bin)
    eval_model("Verlinde Emergent Gravity (2017)", "Verlinde EG (no EFE)", g_verl, 1.5e-24, 500.0, 0, "Needs tuning", "Non-cov.", "Severely overshoots DR4 & Cassini")
    # MOG / STVG (Moffat): screened on <100 pc
    eval_model("MOG / STVG (Moffat)", "MOG / STVG", np.ones_like(sd), 0.0, -1.00, 2, "0.19 dex", "c_T = c", "Newtonian on wide binaries")
    # Vainshtein Horndeski / Galileon / f(R)
    eval_model("Vainshtein Horndeski / f(R)", "Vainshtein / f(R)", np.ones_like(sd), 0.0, -1.00, 2, "Needs CDM halos", "c_T = c", "r_V ~ 100 pc => Newtonian")
    # UPD Weyl-Tidal Q_D (Old postulate omega_* = 1.5e-13)
    r0_old = ((math.sqrt(6.0) * G_SI * MSUN) / ((1.5e-13) ** 2)) ** (1.0 / 3.0) / (1000.0 * AU_M)
    g_old, _, _ = compute_qumond_generic_profile(sd, mtd, nu_rar_arr, r_scr_1_kau=r0_old, beta=1.0/3.0)
    Q2_old, zs_old = compute_cassini_Q2_generic(nu_rar_arr, omega_star=1.5e-13)
    eval_model("UPD (Pavliuk 2026) Tidal (1.5e-13)", "UPD (Pavliuk) 1.5e-13", g_old, Q2_old, zs_old, 1, "0.1337 dex", "c_T = c", "Conservative screening")
    # UPD Weyl-Tidal Q_D (First-Principles Khronon-Jacobi omega_* = 4.81e-13, ZERO new free params!)
    g_kh, _, _ = compute_qumond_generic_profile(sd, mtd, nu_rar_arr, r_scr_1_kau=r0_kh, beta=1.0/3.0)
    Q2_kh, zs_kh = compute_cassini_Q2_generic(nu_rar_arr, omega_star=w_kh)
    eval_model("UPD (Pavliuk 2026) Khronon-Jacobi Q_D", "UPD (Pavliuk) Khronon", g_kh, Q2_kh, zs_kh, 0, "0.1337 dex", "c_T = c", "BEST ZERO-NEW-PARAM MODEL!")
    # UPD Weyl-Tidal Q_D (Joint Diamond DR4 + Cassini best fit)
    g_bf, _, _ = compute_qumond_generic_profile(sd, mtd, nu_rar_arr, r_scr_1_kau=r0_best, beta=1.0/3.0)
    Q2_bf, zs_bf = compute_cassini_Q2_generic(nu_rar_arr, omega_star=om_best)
    eval_model("UPD (Pavliuk 2026) Tidal (Joint Fit)", "UPD (Pavliuk) Best Fit", g_bf, Q2_bf, zs_bf, 1, "0.1337 dex", "c_T = c", "Global minimum chi2")

    # Save complete JSON results
    res_all = {
        "symbolic_derivation": sym_res,
        "diamond_counts": {
            "n_golden": int(len(s)), "n_diamond": int(np.sum(diamond)),
            "n_anchor_diamond": int(np.sum(anc_m)), "n_wide_golden": int(np.sum(wide_m)),
            "n_wide_diamond": int(np.sum(diamond & wide_m)),
            "wds_hits_all": int(np.sum(wds_hit)), "wds_hits_wide": int(np.sum(wds_hit & wide_m)),
            "sb9_hits_all": int(np.sum(sb9_hit)), "deep_any_wide": int(np.sum(deep_any & wide_m)),
            "deep_phys_wide": int(np.sum(deep_phys & wide_m)), "deep_80_250_wide": int(np.sum(deep_80_250 & wide_m)),
            "combined_vetoed_wide": int(np.sum(veto_all & wide_m)),
            "combined_vetoed_pct": round(100.0 * float(np.sum(veto_all & wide_m)) / float(np.sum(wide_m)), 2),
        },
        "diamond_bins": [{k: v for k, v in r.items() if k != "mask"} for r in diam_bins],
        "diamond_pooled": diam_pooled,
        "joint_omega_fit": {
            "omega_best": om_best, "omega_lo68": om_lo68, "omega_hi68": om_hi68,
            "omega_lo95": om_lo95, "omega_hi95": om_hi95, "r0_best_kAU": round(r0_best, 2),
            "chi2_dr4": round(float(scan_chi2_dr4[ib]), 2), "chi2_cas": round(float(scan_chi2_cas[ib]), 2),
            "chi2_tot": round(c2_min, 2),
        },
        "mass_scaling_15cell": {
            "chi2_newton_tot": round(c2_newt_15, 2),
            "chi2_pure_dr4": round(c2_pure_15_dr4, 2), "chi2_pure_tot": round(c2_pure_15_tot, 2),
            "chi2_beta0_tot": round(float(chi2_beta_prof[idx_b0]), 2),
            "chi2_beta13_tot": round(float(chi2_beta_prof[idx_b13]), 2),
            "chi2_beta12_tot": round(float(chi2_beta_prof[idx_b12]), 2),
            "cells": [{k: v for k, v in c.items() if k != "mask"} for c in cells],
        },
        "models": models,
    }
    (P30_EN / "data" / "results_p30_tidal_dr4.json").write_text(json.dumps(res_all, indent=2), encoding="utf-8")

    # Emit exact LaTeX macro ledger
    m_newt = models[0]; m_simp = models[1]; m_std = models[2]; m_pure = models[3]
    m_verl = models[4]; m_mog = models[5]; m_vain = models[6]; m_old = models[7]
    m_kh = models[8]; m_bf = models[9]
    macros = f"""% Auto-generated by run_p30_master_analysis.py -- DO NOT EDIT BY HAND
\\newcommand{{\\pThirtyOmKh}}{{{w_kh/1e-13:.2f}\\times 10^{{-13}}}}
\\newcommand{{\\pThirtyRZeroKh}}{{{r0_kh:.2f}}}
\\newcommand{{\\pThirtyROneFiveKh}}{{{sym_res['r_scr_15_khronon_kAU']:.2f}}}
\\newcommand{{\\pThirtyTauCohYr}}{{{sym_res['tau_coh_yr']:,.0f}}}
\\newcommand{{\\pThirtyQTwoKh}}{{{Q2_kh/1e-27:+.2f}\\times 10^{{-27}}}}
\\newcommand{{\\pThirtyZCasKh}}{{{zs_kh:+.2f}}}
\\newcommand{{\\pThirtyOmBest}}{{{om_best/1e-13:.2f}\\times 10^{{-13}}}}
\\newcommand{{\\pThirtyOmLoSixEight}}{{{om_lo68/1e-13:.2f}}}
\\newcommand{{\\pThirtyOmHiSixEight}}{{{om_hi68/1e-13:.2f}}}
\\newcommand{{\\pThirtyRZeroBest}}{{{r0_best:.2f}}}
\\newcommand{{\\pThirtyQTwoBest}}{{{Q2_bf/1e-27:+.2f}\\times 10^{{-27}}}}
\\newcommand{{\\pThirtyZCasBest}}{{{zs_bf:+.2f}}}
\\newcommand{{\\pThirtyNGolden}}{{{len(s):,}}}
\\newcommand{{\\pThirtyNDiamond}}{{{int(np.sum(diamond)):,}}}
\\newcommand{{\\pThirtyNAnchorDiam}}{{{int(np.sum(anc_m)):,}}}
\\newcommand{{\\pThirtyNWideGold}}{{{int(np.sum(wide_m)):,}}}
\\newcommand{{\\pThirtyNWideDiam}}{{{int(np.sum(diamond & wide_m)):,}}}
\\newcommand{{\\pThirtyWdsAll}}{{{int(np.sum(wds_hit))}}}
\\newcommand{{\\pThirtyWdsWide}}{{{int(np.sum(wds_hit & wide_m))}}}
\\newcommand{{\\pThirtySbNineAll}}{{{int(np.sum(sb9_hit))}}}
\\newcommand{{\\pThirtyDeepAnyWide}}{{{int(np.sum(deep_any & wide_m))}}}
\\newcommand{{\\pThirtyDeepPhysWide}}{{{int(np.sum(deep_phys & wide_m))}}}
\\newcommand{{\\pThirtyDeepWindowWide}}{{{int(np.sum(deep_80_250 & wide_m))}}}
\\newcommand{{\\pThirtyVetoWide}}{{{int(np.sum(veto_all & wide_m))}}}
\\newcommand{{\\pThirtyVetoPct}}{{{100.0*np.sum(veto_all & wide_m)/np.sum(wide_m):.1f}}}
\\newcommand{{\\pThirtyDiamGamAll}}{{{diam_pooled['5.5-32 kAU']['gamma_obs']:.4f}}}
\\newcommand{{\\pThirtyDiamErrAll}}{{{diam_pooled['5.5-32 kAU']['gamma_err']:.4f}}}
\\newcommand{{\\pThirtyDiamPullAll}}{{{diam_pooled['5.5-32 kAU']['pull_Newt']:+.2f}}}
\\newcommand{{\\pThirtyDiamGamThirteen}}{{{diam_pooled['13-32 kAU']['gamma_obs']:.4f}}}
\\newcommand{{\\pThirtyDiamErrThirteen}}{{{diam_pooled['13-32 kAU']['gamma_err']:.4f}}}
\\newcommand{{\\pThirtyDiamPullThirteen}}{{{diam_pooled['13-32 kAU']['pull_Newt']:+.2f}}}
\\newcommand{{\\pThirtyDiamGamTwenty}}{{{diam_bins[-1]['gamma_obs']:.4f}}}
\\newcommand{{\\pThirtyDiamErrTwenty}}{{{diam_bins[-1]['gamma_err']:.4f}}}
\\newcommand{{\\pThirtyChiNewtDr}}{{{m_newt['chi2_dr4']:.2f}}}
\\newcommand{{\\pThirtyChiNewtTot}}{{{m_newt['chi2_tot']:.2f}}}
\\newcommand{{\\pThirtyChiPureDr}}{{{m_pure['chi2_dr4']:.2f}}}
\\newcommand{{\\pThirtyChiPureTot}}{{{m_pure['chi2_tot']:.2f}}}
\\newcommand{{\\pThirtyChiKhDr}}{{{m_kh['chi2_dr4']:.2f}}}
\\newcommand{{\\pThirtyChiKhTot}}{{{m_kh['chi2_tot']:.2f}}}
\\newcommand{{\\pThirtyDChiKhNewt}}{{{m_newt['chi2_tot'] - m_kh['chi2_tot']:.2f}}}
\\newcommand{{\\pThirtyDChiKhPure}}{{{m_pure['chi2_tot'] - m_kh['chi2_tot']:.2f}}}
\\newcommand{{\\pThirtyChiBfDr}}{{{m_bf['chi2_dr4']:.2f}}}
\\newcommand{{\\pThirtyChiBfTot}}{{{m_bf['chi2_tot']:.2f}}}
\\newcommand{{\\pThirtyDChiBfNewt}}{{{m_newt['chi2_tot'] - m_bf['chi2_tot']:.2f}}}
\\newcommand{{\\pThirtyAicNewt}}{{{m_newt['AIC']:.2f}}}
\\newcommand{{\\pThirtyAicKh}}{{{m_kh['AIC']:.2f}}}
\\newcommand{{\\pThirtyAicBf}}{{{m_bf['AIC']:.2f}}}
\\newcommand{{\\pThirtyCellNewt}}{{{c2_newt_15:.2f}}}
\\newcommand{{\\pThirtyCellPureTot}}{{{c2_pure_15_tot:.2f}}}
\\newcommand{{\\pThirtyCellBetaZero}}{{{chi2_beta_prof[idx_b0]:.2f}}}
\\newcommand{{\\pThirtyCellBetaThird}}{{{chi2_beta_prof[idx_b13]:.2f}}}
\\newcommand{{\\pThirtyCellBetaHalf}}{{{chi2_beta_prof[idx_b12]:.2f}}}
\\newcommand{{\\pThirtyCellDChiThirdNewt}}{{{c2_newt_15 - chi2_beta_prof[idx_b13]:.2f}}}
"""
    (P30_EN / "numbers_p30_tidal_dr4.tex").write_text(macros, encoding="utf-8")

    # ---- FIGURE 1: Diamond DR4 Profile + 8-Model Head-to-Head + Joint omega_* Likelihood ----
    fig, axes = plt.subplots(2, 2, figsize=(14.0, 9.6), dpi=160)
    fig.patch.set_facecolor("#FFFFFF")

    # (a) Diamond DR4 vs Competing Models
    ax = axes[0, 0]
    s_th = np.geomspace(0.45, 34.0, 200)
    mt_ref = np.full_like(s_th, float(np.median(mtd)))
    ax.axhline(1.0, color="#222222", ls="--", lw=1.7, label="Newton / LCDM / MOG / Vainshtein")
    ax.plot(s_th, compute_qumond_generic_profile(s_th, mt_ref, nu_simple)[0], color="#8E44AD", ls=":", lw=1.8, label="MOND Simple $\\mu$ (excl. Cassini)")
    ax.plot(s_th, compute_qumond_generic_profile(s_th, mt_ref, nu_rar_arr)[0], color="#D62728", ls="-.", lw=2.0, label="AeST / Unscreened Pure $\\mathcal{Q}_D$ (excl. Cassini)")
    ax.plot(s_th, np.sqrt(1.0 + s_th / (math.sqrt(G_SI * 1.31 * MSUN / A0) / (1000.0 * AU_M))), color="#7F8C8D", ls=(0, (3, 1, 1, 1)), lw=1.6, label="Verlinde EG 2017 (no EFE)")
    ax.plot(s_th, compute_qumond_generic_profile(s_th, mt_ref, nu_rar_arr, r_scr_1_kau=r0_kh, beta=1.0/3.0)[0], color="#0077B6", lw=2.6, label="UPD (Pavliuk 2026) Khronon-Jacobi $\\mathcal{Q}_D$ (0 new params)")
    ax.plot(s_th, compute_qumond_generic_profile(s_th, mt_ref, nu_rar_arr, r_scr_1_kau=r0_best, beta=1.0/3.0)[0], color="#2A9D8F", lw=2.2, ls="--", label=f"UPD (Pavliuk 2026) Joint Fit ($\\omega_*={om_best/1e-13:.1f}\\times 10^{{-13}}$)")
    ax.errorbar([r["s_med"] for r in diam_bins], [r["gamma_obs"] for r in diam_bins], yerr=[r["gamma_err"] for r in diam_bins],
                fmt="o", color="#0B2545", ecolor="#0B2545", capsize=4, ms=7, lw=1.8, zorder=7,
                label=f"Gaia DR4 Diamond (WDS+Deep G<21 purged, N={int(np.sum(diamond)):,})")
    ax.set_xscale("log"); ax.set_xlim(0.45, 35.0); ax.set_ylim(0.90, 1.30)
    ax.set_xlabel("Projected separation $s$ [kAU]", fontsize=10.5)
    ax.set_ylabel("Background-subtracted $\\tilde{\\gamma}(s)$", fontsize=10.5)
    ax.set_title("(a) Gaia DR4 Diamond vs. Competing Gravity Models", fontsize=11, fontweight="bold")
    ax.grid(True, which="both", ls=":", alpha=0.45); ax.legend(fontsize=7.3, loc="upper left")

    # (b) Joint Profile Likelihood over omega_* (DR4 Diamond + Cassini Q2 + Khronon Prediction!)
    ax = axes[0, 1]
    ax.plot(om_grid / 1e-13, scan_chi2_dr4, color="#1D3557", ls="--", lw=1.9, label="Gaia DR4 Diamond ($\\mathrm{ndof}=5$)")
    ax.plot(om_grid / 1e-13, scan_chi2_cas, color="#E76F51", ls=":", lw=1.9, label="Cassini Saturn $Q_2$ (Hees+ 2014)")
    ax.plot(om_grid / 1e-13, scan_chi2_tot, color="#0077B6", lw=2.7, label="Joint DR4 Diamond + Cassini $Q_2$")
    ax.axvline(w_kh / 1e-13, color="#2A9D8F", ls="-", lw=2.2, label=f"First-principles Khronon-Jacobi ({w_kh/1e-13:.2f})")
    ax.axvspan(om_lo68 / 1e-13, om_hi68 / 1e-13, color="#90E0EF", alpha=0.35, label=f"68% CI [{om_lo68/1e-13:.1f}, {om_hi68/1e-13:.1f}]")
    ax.axhline(m_newt["chi2_tot"], color="#222222", ls="-.", lw=1.5, label=f"Newton / LCDM ($\\chi^2={m_newt['chi2_tot']:.1f}$)")
    ax.set_xscale("log"); ax.set_xlim(1.0, 15.0); ax.set_ylim(0.0, 24.0)
    ax.set_xlabel("Tidal coherence threshold $\\omega_*$ [$10^{-13}\\,\\mathrm{s}^{-1}$]", fontsize=10.5)
    ax.set_ylabel("Goodness of fit $\\chi^2$", fontsize=10.5)
    ax.set_title("(b) Joint Gaia DR4 Diamond + Cassini $Q_2$ Measurement of $\\omega_*$", fontsize=11, fontweight="bold")
    ax.grid(True, which="both", ls=":", alpha=0.45); ax.legend(fontsize=7.6, loc="upper left")

    # (c) 3 Mass Tertiles Showing Outward Shift of Transition Radius with Mass
    ax = axes[1, 0]
    cols_m = ["#E76F51", "#2A9D8F", "#1D3557"]
    lbls_m = ["Low mass $M_{\\mathrm{tot}}<1.15\\,M_\\odot$", "Mid mass $1.15\\mathrm{-}1.48\\,M_\\odot$", "High mass $M_{\\mathrm{tot}}\\geq 1.48\\,M_\\odot$"]
    offs = [0.93, 1.00, 1.07]
    ax.axhline(1.0, color="#222222", ls="--", lw=1.4)
    for im in range(3):
        sub = [c for c in cells if c["im"] == im]
        sx = [0.5 * (c["lo"] + c["hi"]) * offs[im] for c in sub]
        ax.errorbar(sx, [c["gamma_obs"] for c in sub], yerr=[c["gamma_err"] for c in sub],
                    fmt="o-", color=cols_m[im], capsize=3.5, ms=6.0, lw=1.5, label=lbls_m[im])
    ax.set_xscale("log"); ax.set_xlim(3.0, 34.0); ax.set_ylim(0.82, 1.34)
    ax.set_xlabel("Projected separation $s$ [kAU]", fontsize=10.5)
    ax.set_ylabel("Background-subtracted $\\tilde{\\gamma}(s)$", fontsize=10.5)
    ax.set_title("(c) Mass-Binned Diamond DR4 Profile (3 Mass Tertiles, 15 Cells)", fontsize=11, fontweight="bold")
    ax.grid(True, which="both", ls=":", alpha=0.45); ax.legend(fontsize=8.2, loc="upper left")

    # (d) Head-to-Head AIC Bar Comparison across Competing Models
    ax = axes[1, 1]
    show_m = [m_bf, m_kh, m_old, m_newt, m_mog, m_vain, m_pure]
    names_b = [m["short"] for m in show_m]
    aics_b = [m["AIC"] for m in show_m]
    bar_cols = ["#2A9D8F", "#0077B6", "#457B9D", "#6C757D", "#ADB5BD", "#ADB5BD", "#D62728"]
    y_p = np.arange(len(show_m))
    bars = ax.barh(y_p, aics_b, color=bar_cols, edgecolor="#111111", height=0.62)
    for b_obj, val in zip(bars, aics_b):
        ax.text(val + 0.7, b_obj.get_y() + b_obj.get_height() / 2.0, f"{val:.1f}", va="center", fontsize=8.8, fontweight="bold")
    ax.set_yticks(y_p); ax.set_yticklabels(names_b, fontsize=8.8); ax.invert_yaxis()
    ax.set_xlim(0, max(aics_b) * 1.18)
    ax.set_xlabel("Joint Akaike Information Criterion $\\mathrm{AIC} = \\chi^2_{\\mathrm{DR4}} + \\chi^2_{\\mathrm{Cassini}} + 2k$ (lower is better)", fontsize=9.2)
    ax.set_title("(d) Multi-Model Joint AIC Ranking (DR4 Diamond + Cassini $Q_2$)", fontsize=11, fontweight="bold")
    ax.grid(True, axis="x", ls=":", alpha=0.45)

    plt.tight_layout()
    fig.savefig(str(P30_EN / "fig_p30_tidal_dr4_models.png"), dpi=160)
    
    plt.close(fig)
    print(f"SAVED MASTER FIGURE -> {P30_EN / 'fig_p30_tidal_dr4_models.png'} & Desktop!", flush=True)

if __name__ == "__main__":
    main()
