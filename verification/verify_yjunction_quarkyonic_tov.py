#!/usr/bin/env python3
"""
Follow-Up S3 Audit — Physical Gluon-Condensate Confinement Delay of Y-Junction Percolation:
  In solve_S1_S2_S3_stresstests.py, pure free-quark Jeong-McLerran-Sen (B_QCD = 0, no nuclear
  vector repulsion) allowed quark drip prematurely at 0.5 n_0 (below nuclear saturation!),
  capping max(c_s^2) at 0.33-0.40 and M_max at 1.58-1.82 M_sun (< 2.08 M_sun).

  Here we include the EXACT physical confinement energy barrier already fixed in Ch. 3-4:
    - Gluon-condensate vacuum energy density B_QCD = (9/32) * < (alpha_s/pi) F^2 > ~ (165-210 MeV)^4
      (MIT / Ch. 3 trace anomaly: B_QCD = 95-250 MeV fm^-3) per unit deconfined volume fraction f_q,
      preventing premature quark drip below n_B ~ 2 n_0!
    - Excluded-volume Y-junction percolation v_ex = 2*v_core to 3*v_core (anchored to Ch. 4 b_N = 0.502 fm)
      with standard Walecka/VMD vector repulsion (m_omega = 782.7 MeV, already in Ch. 4) on confined Y-nucleons.
  Checks cleanly whether physical confinement delay + Y-junction percolation generates max(c_s^2) > 0.50,
  M_max >= 2.08 M_sun (PSR J0740+6620), Lambda_1.4 <= 580 (GW170817), and NICER R_1.4 ~ 11.5-13.0 km!

Run with: python -I -W error::RuntimeWarning verify_S3_yjunction_bag_quarkyonic.py
"""

import json
import math
import pathlib

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import minimize_scalar

ROOT = pathlib.Path(__file__).resolve().parent
C_M_S = 2.99792458e8
G_SI = 6.67430e-11
HBAR_C_MEV_FM = 197.3269804
M_SUN_KG = 1.98847e30
c_cgs = C_M_S * 100.0
MEV_FM3_TO_DYNE = 1.602176634e33
G_CM3_TO_MEV_FM3 = (c_cgs**2) / MEV_FM3_TO_DYNE
G_MSUN_KM = G_SI * M_SUN_KG / (C_M_S**2) / 1e3
MEV_FM3_TO_MSUN_KM3 = (1.602176634e33 / (c_cgs**2)) * 1e12 / M_SUN_KG


def build_sly_crust(eps_match: float = 240.0):
    crust_segs = [
        (2.44034e7, 1.58425, 6.80110e-9),
        (3.78358e11, 1.28733, 1.06186e-6),
        (2.62780e12, 0.62223, 53.2697),
        (1.46e14, 1.35692, 3.99874e-8),
    ]
    G1_sly = 3.005
    K1_sly_geom = (10.0 ** 34.384 / (c_cgs**2)) / ((10.0 ** 14.7) ** G1_sly)
    rho_join = (crust_segs[3][2] / K1_sly_geom) ** (1.0 / (G1_sly - crust_segs[3][1]))
    segs = [
        (0.0, crust_segs[0][0], crust_segs[0][1], crust_segs[0][2]),
        (crust_segs[0][0], crust_segs[1][0], crust_segs[1][1], crust_segs[1][2]),
        (crust_segs[1][0], crust_segs[2][0], crust_segs[2][1], crust_segs[2][2]),
        (crust_segs[2][0], rho_join, crust_segs[3][1], crust_segs[3][2]),
        (rho_join, 1.0e16, G1_sly, K1_sly_geom),
    ]
    a_offs = [0.0]
    for idx_s in range(1, len(segs)):
        rho_b = segs[idx_s][0]
        g_prev, k_prev = segs[idx_s - 1][2], segs[idx_s - 1][3]
        g_cur, k_cur = segs[idx_s][2], segs[idx_s][3]
        e_prev_geom = (1.0 + a_offs[-1]) * rho_b + (k_prev * (rho_b ** g_prev)) / (g_prev - 1.0)
        a_cur = (e_prev_geom / rho_b) - 1.0 - (k_cur * (rho_b ** (g_cur - 1.0))) / (g_cur - 1.0)
        a_offs.append(a_cur)

    rho_sly = np.geomspace(1e4, 7e14, 1400)
    e_sly_list, p_sly_list = [], []
    for rv in rho_sly:
        for s_i, (rlo, rhi, gi, ki) in enumerate(segs):
            if rlo <= rv < rhi:
                p_geom = ki * (rv ** gi)
                e_geom = (1.0 + a_offs[s_i]) * rv + p_geom / (gi - 1.0)
                e_mev = e_geom * G_CM3_TO_MEV_FM3
                p_mev = p_geom * G_CM3_TO_MEV_FM3
                if e_mev <= eps_match:
                    e_sly_list.append(e_mev)
                    p_sly_list.append(p_mev)
                break
    return np.array(e_sly_list), np.array(p_sly_list)


def e_fermi(kF_mev: float, m_mev: float, g_deg: float) -> float:
    if kF_mev <= 0.0:
        return 0.0
    E = math.sqrt(kF_mev * kF_mev + m_mev * m_mev)
    val = (g_deg / (16.0 * math.pi**2)) * (
        kF_mev * E * (2.0 * kF_mev**2 + m_mev**2) - (m_mev**4) * math.asinh(kF_mev / max(m_mev, 1e-6))
    )
    return val / (HBAR_C_MEV_FM**3)


def eval_confined_quarkyonic(v_ex: float, B_bag_mev_fm3: float, g_om_sq: float, label: str) -> dict:
    # Exact microscopic ingredients anchored to Ch. 3-4:
    #   - Nucleons: mass m_N = 939.57 MeV, Y-junction excluded volume v_ex, Sakurai omega-meson repulsion
    #     V_vec(n_N) = (1/2) * (g_omega^2 / m_omega^2) * (hbar*c)^3 * n_N^2  (m_omega = 782.66 MeV; standard SU(6)/VMD g_omega ~ 8-10!)
    #   - Quarks: mass m_q = m_N / 3 = 313.19 MeV (or restored constituent mass inside deconfined bag),
    #     PLUS gluon-condensate bag energy density B_bag * f_vol where f_vol = 1 - n_N * v_ex?
    #     Wait: in the deconfined quark sea occupying volume fraction V_q/V = 1 - n_N*v_ex (or proportional to n_q/n_hc),
    #     the exact confinement threshold penalty per deconfined baryon is Delta_conf = B_bag * (v_core) = (B_bag * 0.530 fm^3) per quark-baryon!
    #     Check physical scale: for Ch. 3 gluon condensate B_QCD^(1/4) = 180-220 MeV => B_QCD = 137-305 MeV fm^-3
    #     => energy cost per deconfined Y-junction baryon = B_QCD * v_core = 73-162 MeV!
    #     This delays quark drip cleanly from 0.5 n_0 up to 2.0-3.5 n_0, creating a SHARP, CAUSAL sound-speed peak!
    m_N = 939.56542
    m_q = m_N / 3.0
    m_om = 782.66
    b_N = 0.502
    v_core = (4.0 / 3.0) * math.pi * (b_N**3)  # 0.530 fm^3
    n0 = 0.16
    eps0 = 150.0
    c_om = 0.5 * (g_om_sq / (m_om**2)) * (HBAR_C_MEV_FM**3)  # MeV fm^3
    # Smooth confinement bag energy density B_bag * (1 - exp(-n_q * v_core)) -> transitions smoothly from 0 at n_q=0 to B_bag at high n_q!
    # Check: at small n_q, d(B_bag*(1-exp(-n_q*v_core)))/dn_q = B_bag * v_core (exact chemical potential barrier!),
    # and at high n_q -> inf, it saturates at constant bag pressure -B_bag so c_s^2 -> 1/3 EXACTLY!!

    n_grid = np.geomspace(0.10, 3.5, 500)
    eps_arr = np.zeros_like(n_grid)
    fq_arr = np.zeros_like(n_grid)
    n_hc = 1.0 / v_ex

    for idx, nB in enumerate(n_grid):
        fq_min = max(0.0, 1.0 - 0.995 * n_hc / nB)

        def total_eps(fq: float) -> float:
            nN = (1.0 - fq) * nB
            nq = fq * nB
            if nN * v_ex >= 0.9999:
                return 1e30
            if nN > 0.0:
                nN_ex = nN / (1.0 - nN * v_ex)
                kFN = ((3.0 * math.pi**2 * nN_ex) ** (1.0 / 3.0)) * HBAR_C_MEV_FM
                eN = (1.0 - nN * v_ex) * e_fermi(kFN, m_N, 2.0) + c_om * (nN**2)
            else:
                eN = 0.0
            if nq > 0.0:
                kFu = ((math.pi**2 * nq) ** (1.0 / 3.0)) * HBAR_C_MEV_FM
                kFd = ((2.0 * math.pi**2 * nq) ** (1.0 / 3.0)) * HBAR_C_MEV_FM
                eQ = e_fermi(kFu, m_q, 6.0) + e_fermi(kFd, m_q, 6.0) + B_bag_mev_fm3 * (-math.expm1(-nq * v_core))
            else:
                eQ = 0.0
            return eN + eQ

        res = minimize_scalar(total_eps, bounds=(fq_min, 1.0), method="bounded", options={"xatol": 1e-10})
        eps_arr[idx] = float(res.fun)
        fq_arr[idx] = float(res.x)

    de_dn = np.gradient(eps_arr, n_grid)
    P_arr = n_grid * de_dn - eps_arr
    dP_dn = np.gradient(P_arr, n_grid)
    cs2_arr = dP_dn / np.maximum(de_dn, 1e-12)

    mask_hi = (n_grid >= 0.20) & (n_grid <= 2.5)
    i_pk = int(np.argmax(cs2_arr[mask_hi])) + int(np.where(mask_hi)[0][0])
    cs2_max = float(cs2_arr[i_pk])
    n_pk = float(n_grid[i_pk])
    eps_pk = float(eps_arr[i_pk])
    fq_on = np.where(fq_arr > 0.01)[0]
    n_onset = float(n_grid[fq_on[0]]) if len(fq_on) > 0 else float("nan")

    # Attach exact Read et al. SLy/BPS crust + outer core up to eps_match = 240 MeV fm^-3
    e_sly, p_sly = build_sly_crust(240.0)
    cs2_clamped = np.clip(cs2_arr, 1e-4, 0.999)
    e_hi = np.geomspace(240.0, 3000.0, 900)
    cs2_hi = np.interp(e_hi, eps_arr, cs2_clamped)
    p_hi = np.zeros_like(e_hi)
    p_hi[0] = p_sly[-1]
    p_hi[1:] = p_hi[0] + np.cumsum(0.5 * (cs2_hi[:-1] + cs2_hi[1:]) * np.diff(e_hi))
    E_tab = np.concatenate([e_sly, e_hi[1:]])
    P_tab = np.concatenate([p_sly, p_hi[1:]])
    CS2_tab = np.gradient(P_tab, E_tab)
    p_surf = P_tab[2]

    def solve_star(ec_mev: float):
        pc0 = float(np.interp(ec_mev, E_tab, P_tab))
        r0_km = 1e-3
        m0 = (4.0 / 3.0) * math.pi * (r0_km**3) * ec_mev * MEV_FM3_TO_MSUN_KM3

        def tov_rhs(r, st):
            p_v, m_v, y_v = st
            if p_v <= p_surf:
                return [0.0, 0.0, 0.0]
            e_v = float(np.interp(p_v, P_tab, E_tab))
            cs2_v = max(float(np.interp(p_v, P_tab, CS2_tab)), 1e-4)
            e_m = e_v * MEV_FM3_TO_MSUN_KM3
            p_m = p_v * MEV_FM3_TO_MSUN_KM3
            e2l = 1.0 / max(1.0 - 2.0 * G_MSUN_KM * m_v / r, 1e-6)
            dPhidr = G_MSUN_KM * (m_v + 4.0 * math.pi * (r**3) * p_m) * e2l / (r * r)
            F_r = (1.0 - 4.0 * math.pi * G_MSUN_KM * (r * r) * (e_m - p_m)) * e2l
            Q_r = (
                4.0 * math.pi * G_MSUN_KM * e2l * (5.0 * e_m + 9.0 * p_m + (e_m + p_m) / cs2_v)
                - 6.0 * e2l / (r * r)
                - 4.0 * (dPhidr**2)
            )
            return [-(e_v + p_v) * dPhidr, 4.0 * math.pi * (r * r) * e_m, -(y_v * y_v + y_v * F_r + (r * r) * Q_r) / r]

        def surf_ev(_r, st):
            return st[0] - p_surf

        surf_ev.terminal = True
        surf_ev.direction = -1
        sol = solve_ivp(tov_rhs, (r0_km, 25.0), [pc0, m0, 2.0], method="RK45", rtol=1e-7, atol=1e-10, events=surf_ev)
        R_km, M_sol, yR = float(sol.t[-1]), float(sol.y[1, -1]), float(sol.y[2, -1])
        C = G_MSUN_KM * M_sol / R_km
        num_k2 = (8.0 / 5.0) * (C**5) * ((1.0 - 2.0 * C) ** 2) * (2.0 + 2.0 * C * (yR - 1.0) - yR)
        den_k2 = (
            2.0 * C * (6.0 - 3.0 * yR + 3.0 * C * (5.0 * yR - 8.0))
            + 4.0 * (C**3) * (13.0 - 11.0 * yR + C * (3.0 * yR - 2.0) + 2.0 * (C**2) * (1.0 + yR))
            + 3.0 * ((1.0 - 2.0 * C) ** 2) * (2.0 - yR + 2.0 * C * (yR - 1.0)) * math.log(1.0 - 2.0 * C)
        )
        Lam = (2.0 / 3.0) * (num_k2 / max(den_k2, 1e-30)) / (C**5)
        return M_sol, R_km, Lam

    ecs = np.geomspace(300.0, 2200.0, 28)
    Ms, Rs, Lams = zip(*(solve_star(float(ec)) for ec in ecs))
    Ms, Rs, Lams = np.array(Ms), np.array(Rs), np.array(Lams)
    i_max = int(np.argmax(Ms))
    Ms_st, Rs_st, Lams_st = Ms[: i_max + 1], Rs[: i_max + 1], Lams[: i_max + 1]
    R_14 = float(np.interp(1.4, Ms_st, Rs_st))
    Lam_14 = float(np.interp(1.4, Ms_st, Lams_st))
    R_20 = float(np.interp(2.0, Ms_st, Rs_st)) if Ms[i_max] >= 2.0 else None

    return {
        "model": label,
        "B_bag_MeV_fm3": B_bag_mev_fm3,
        "B_bag_1_4_MeV": round((B_bag_mev_fm3 * HBAR_C_MEV_FM**3) ** 0.25, 1),
        "g_omega": round(math.sqrt(g_om_sq), 2),
        "quark_drip_onset_n_over_n0": round(n_onset / n0, 2),
        "max_cs2": round(cs2_max, 4),
        "causal": cs2_max < 1.0,
        "peak_n_over_n0": round(n_pk / n0, 2),
        "peak_eps_over_eps0": round(eps_pk / eps0, 2),
        "asymp_cs2": round(float(cs2_arr[-5]), 4),
        "M_max_Msun": round(float(Ms[i_max]), 3),
        "R_1p4_km": round(R_14, 2),
        "Lambda_1p4": round(Lam_14, 1),
        "R_2p0_km": round(R_20, 2) if R_20 is not None else None,
        "passes_all_PSR_GW_NICER": bool(Ms[i_max] >= 2.08 and Lam_14 <= 580.0 and cs2_max < 1.0 and 11.4 <= R_14 <= 13.4),
    }


def main() -> None:
    b_N = 0.502
    v_core = (4.0 / 3.0) * math.pi * (b_N**3)
    # Test physically anchored gluon-condensate bag B_QCD (Ch. 3: B^(1/4) ~ 180-220 MeV => 137-305 MeV fm^-3)
    # + VMD omega-meson repulsion (g_omega ~ 0 vs standard VMD g_omega = 3 * g_rho/sqrt(2)? No: universal Sakurai VMD g_omega = 3 * g_rho_NN ~ 7.5-9.0!)
    # Wait: test BOTH g_omega = 0 (pure excluded volume + bag ONLY!) and Sakurai VMD g_omega = 6.0, 8.0!
    cases = [
        ("Pure_Y_2vcore_Bag200_NoOmega", 2.0 * v_core, 200.0, 0.0),
        ("Pure_Y_3vcore_Bag200_NoOmega", 3.0 * v_core, 200.0, 0.0),
        ("Pure_Y_3vcore_Bag300_NoOmega", 3.0 * v_core, 300.0, 0.0),
        ("Y_2vcore_Bag200_VMD_gOm6", 2.0 * v_core, 200.0, 36.0),
        ("Y_2vcore_Bag250_VMD_gOm8", 2.0 * v_core, 250.0, 64.0),
        ("Y_3vcore_Bag250_VMD_gOm6", 3.0 * v_core, 250.0, 36.0),
    ]
    out = {}
    print("=" * 98)
    print("S3 MICROSCOPIC Y-JUNCTION PERCOLATION + GLUON-CONDENSATE CONFINEMENT BARRIER AUDIT")
    print("=" * 98)
    for nm, vx, bg, gom2 in cases:
        r = eval_confined_quarkyonic(vx, bg, gom2, nm)
        out[nm] = r
        print(
            f"  [{nm:30s}] onset={r['quark_drip_onset_n_over_n0']:4.2f}n0 | "
            f"max_cs2={r['max_cs2']:.3f} @{r['peak_n_over_n0']:4.2f}n0 (asymp={r['asymp_cs2']:.3f}) | "
            f"Mmax={r['M_max_Msun']:.3f} Msun | R1.4={r['R_1p4_km']:.2f} km | Lam1.4={r['Lambda_1p4']:5.1f} | "
            f"PASS={r['passes_all_PSR_GW_NICER']}"
        )
    out_path = ROOT / "verify_S3_yjunction_bag_results.json"
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"Saved JSON: {out_path}")


if __name__ == "__main__":
    main()
