#!/usr/bin/env python3
"""Self-contained verification suite for upd_formulas.py (Second Edition Formula Library)."""

from __future__ import annotations

import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import upd_formulas as uf


def main() -> None:
    # 1. Fundamental monograph UV scales
    assert abs(uf.S_MIN - 5.4423e-72) / 5.4423e-72 < 1e-4
    assert abs(uf.R0_FLOOR - 3.2325e-35) / 3.2325e-35 < 1e-4
    assert abs(uf.MU_FLOOR_GEV - 6.1045e18) / 6.1045e18 < 1e-4
    assert abs(uf.M_UV_GEV - 8.4586e19) / 8.4586e19 < 1e-4
    assert abs(uf.shielding_margin() - uf.SHIELD_MARGIN) < 1e-12
    assert abs(uf.SHIELD_MARGIN - 8.0 * math.sqrt(3.0)) < 1e-12
    assert abs(uf.induced_newton_G() - uf.G_NEWTON) / uf.G_NEWTON < 1e-12

    # 2. Regulator moments & regularized Newton core
    assert abs(uf.gaussian_quartic_moment(0) - 0.5 * math.sqrt(math.pi)) < 1e-14
    assert abs(uf.gaussian_quartic_moment(1) - 0.5) < 1e-14
    assert abs(uf.schwinger_regulator(0.0) - 1.0) < 1e-15
    assert abs(uf.clock_rate(0.0, 0.0) - 1.0) < 1e-15
    v0 = uf.regularized_newton_core_limit(1.0, 1.0)
    v_tiny = uf.regularized_newton_potential(1e-42, 1.0, 1.0)
    assert abs(v_tiny - v0) / abs(v0) < 1e-4

    # 3. Hadronic & Yang-Mills helpers
    assert abs(uf.glueball_flux_loop_mass(1.0) - 2.0 * math.sqrt(math.pi)) < 1e-12
    assert abs(uf.strong_coupling_plaquette_2nd(2.0) - 7.0 / 54.0) < 1e-14
    assert abs(uf.jacobi_y_junction_cm_coeff() - math.sqrt(24.0 / math.pi)) < 1e-14
    assert abs(uf.foldy_neutron_radius_sq(-1.91304273) - (-0.126619)) < 1e-4

    # 4. Model F, MOND, QUMOND & Early Universe
    assert abs(uf.a0_critical() - 1.0457e-10) / 1.0457e-10 < 5e-4
    assert abs(uf.unruh_temperature(uf.A0_CANON) - uf.horizon_loop_temperature()) / uf.horizon_loop_temperature() < 1e-12
    assert abs(uf.rar_nu(1.0) - 1.0 / (1.0 - math.exp(-1.0))) < 1e-14
    assert abs(uf.qumond_phantom_Q(1.0) - 0.89922075210) < 1e-10
    assert abs(uf.qumond_phantom_Q(1e8) - 4.0 * (math.pi ** 4) / 15.0) < 1e-10
    s_test = 2.0
    h = 1e-6
    dq_num = (uf.qumond_phantom_Q(s_test + h) - uf.qumond_phantom_Q(s_test - h)) / (2.0 * h)
    assert abs(dq_num - uf.rar_nu_tilde(math.sqrt(s_test))) < 1e-8
    assert abs(uf.linear_y_nogo_ratio(1e-8) - 1.0) < 1e-7
    assert abs(uf.starobinsky_slow_roll_approx(55.0)[0] - (1.0 - 2.0 / 55.0)) < 1e-14
    assert abs(uf.tsallis_q_upd_from_hou(1.075) - 0.925) < 1e-12

    # 5. Black Holes & SM
    assert uf.desitter_core_density() > 0.0 and uf.desitter_core_kretschmann() > 0.0
    for r in uf.sm_anomaly_residuals(1.0 / 6.0, -2.0 / 3.0, 1.0 / 3.0, -0.5, 1.0, 0.0):
        assert abs(r) < 1e-14
    assert abs(uf.slater_3d_overlap(0.0) - 1.0) < 1e-15
    assert abs(uf.muon_g2_uv_shift_estimate()) < 1e-80

    # 6. EC1 & Bell
    s_bell = uf.chsh_parameter(0.0, math.pi / 2.0, math.pi / 4.0, 3.0 * math.pi / 4.0)
    assert abs(s_bell - 2.0 * math.sqrt(2.0)) < 1e-12
    m_hall, v_tv = uf.hall_measurement_dependence_bound()
    assert abs(m_hall - (2.0 * math.sqrt(2.0) - 2.0) / 3.0) < 1e-14
    assert abs(v_tv - 0.5 * m_hall) < 1e-15
    assert abs(uf.ec1_3d_self_energy_joules(1.0, 1.0, 1.0e9) - 1.2 * uf.G_NEWTON) / uf.G_NEWTON < 1e-6

    print("[FORMULA LIBRARY TEST PASS] All Second Edition equation & constant checks passed.")


if __name__ == "__main__":
    main()
