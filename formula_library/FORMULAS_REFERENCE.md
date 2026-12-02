# Formula Library — Unified Phase Dynamics of Feynman Path Contours (Second Edition)

- **Author:** H. Pavliuk (Hryhorii Pavliuk, ORCID `0009-0000-0899-3463`), Independent Researcher
- **License:** Creative Commons Attribution 4.0 International (`CC-BY-4.0`)
- **Python module:** `formula_library/upd_formulas.py` (tested by `formula_library/test_formulas.py`)

## Core Constants Anchored to the Single UV Input $s_{\min}$

| Symbol | Python Constant | Nominal Value | Units | Epistemic Tag |
|---|---|---|---|---|
| $s_{\min} = \ell_P^2 / 48$ | `S_MIN` | $5.4423 \times 10^{-72}$ | $\mathrm{m}^2$ | `[INPUT]` (sole dimensional scale via $G$) |
| $r_0 = 2\ell_P$ | `R0_FLOOR` | $3.2325 \times 10^{-35}$ | $\mathrm{m}$ | `[MODEL]` (depletion floor / BH core) |
| $\mu_{\mathrm{floor}} = \hbar c / r_0$ | `MU_FLOOR_GEV` | $6.1045 \times 10^{18}$ | $\mathrm{GeV}$ | `[DERIVED]` |
| $M_{\mathrm{UV}} = \hbar c / \sqrt{s_{\min}}$ | `M_UV_GEV` | $8.4586 \times 10^{19}$ | $\mathrm{GeV}$ | `[DERIVED]` |
| $M_{\mathrm{UV}}/\mu_{\mathrm{floor}} = 8\sqrt{3}$ | `SHIELD_MARGIN` | $13.8564$ | dimensionless | `[DERIVED]` |
| $H_0$ (canonical background) | `H0_CANON_KMS_MPC` | $67.627$ | $\mathrm{km\,s^{-1}\,Mpc^{-1}}$ | `[MODEL]` |
| $a_0 = c H_0 / (2\pi)$ | `A0_CANON` | $1.0457 \times 10^{-10}$ | $\mathrm{m\,s^{-2}}$ | `[DERIVED]` (from `T_loop` `[POSTULATE]`) |

## Core Equation Families (Parts I–V and Appendix A)

| ID | Location | Title | Epistemic Tag | Python Function(s) |
|---|---|---|---|---|
| `EQ-01` | Ch. 1 | Master Functional and Quartic Schwinger UV Regulator | `[AXIOM]` | `schwinger_regulator` |
| `EQ-02` | Ch. 1 & App. A | Gaussian-Quartic Regulator Moments | `[DERIVED]` | `gaussian_quartic_moment` |
| `EQ-03` | Ch. 1–2 | Induced Newton Constant and Shielding Margin | `[DERIVED]` | `induced_newton_G, shielding_margin` |
| `EQ-04` | Ch. 1–2 | Relational Weak-Field Clock Rate | `[CONSISTENCY]` | `clock_rate` |
| `EQ-05` | Ch. 2 | Double-Quartic Regularized Gravitational Potential | `[DERIVED]` | `regularized_newton_potential` |
| `EQ-06` | Ch. 3 | SU(3) Flux-Loop Ground State and Strong-Coupling Expansion | `[MODEL] / [INPUT]` | `glueball_flux_loop_mass, strong_coupling_plaquette_2nd` |
| `EQ-07` | Ch. 4 | Jacobi Three-Body Coefficient and Foldy Neutron Radius | `[DERIVED] / [OPEN]` | `jacobi_y_junction_cm_coeff, foldy_neutron_radius_sq` |
| `EQ-08` | Ch. 5 | Horizon Traversal Temperature and MOND Acceleration Scale | `[POSTULATE] / [DERIVED]` | `horizon_loop_temperature, unruh_temperature, a0_critical` |
| `EQ-09` | Ch. 5 | Covariant Model F Interpolating Function and Phantom QUMOND Potential | `[POSTULATE] / [DERIVED]` | `rar_nu, rar_nu_tilde, qumond_phantom_Q` |
| `EQ-10` | Ch. 5 | Asymptotic BTFR and Linear-y Thermal No-Go | `[DERIVED] / [NO-GO]` | `btfr_velocity, linear_y_nogo_ratio` |
| `EQ-11` | Ch. 5 | Galactic External-Field Solar Screening Radius | `[MODEL]` | `solar_screening_radius_kau` |
| `EQ-12` | Ch. 7 | Critical-Boundary Inflation Potential and Slow-Roll Observables | `[DERIVED]` | `starobinsky_potential, starobinsky_slow_roll_approx` |
| `EQ-13` | Ch. 7 | Tsallis Non-Extensive Convention Map and Mode-2 Relaxation No-Go | `[NO-GO]` | `tsallis_q_upd_from_hou, mode2_relaxation_pressure` |
| `EQ-14` | Ch. 8 | Regular Black Hole de Sitter Core Density, Kretschmann Scalar & WKB QNM | `[MODEL] / [DERIVED]` | `desitter_core_density, desitter_core_kretschmann, wkb_first_order_omega_sq` |
| `EQ-15` | Ch. 9 & App. A | Six-Anomaly Standard Model Hypercharge Quantization | `[DERIVED]` | `sm_anomaly_residuals` |
| `EQ-16` | Ch. 9 & App. A | Exact 3D Slater Vortex Overlap and UV g-2 Suppression Scale | `[DERIVED]` | `slater_3d_overlap, muon_g2_uv_shift_estimate` |
| `EQ-17` | Ch. 10 | Exact 3D Uniform-Sphere Penrose-Diosi Self-Energy Reference | `[INPUT]` | `ec1_3d_self_energy_joules` |
| `EQ-18` | Ch. 10 | Two-Boundary Singlet Correlator, CHSH Bound and Hall Saturation | `[DERIVED]` | `chsh_correlator, chsh_parameter, hall_measurement_dependence_bound` |

## Detailed Mathematical Expressions

### EQ-01 — Master Functional and Quartic Schwinger UV Regulator (Ch. 1)
- **Status:** `[AXIOM]` | **Dimensions:** `Dimensionless functional; [s_min]=L^2` | **Python:** `schwinger_regulator`

$$
\mathbf{\Psi}[\Sigma] = \sum_{\Sigma}\exp\!\left(\frac{i}{\hbar}\!\int_\Sigma (p_\mu + B_\mu)\,dx^\mu\right),\quad \mathcal{E}(\Box)=\exp(-s_{\min}^2\Box^2)
$$

### EQ-02 — Gaussian-Quartic Regulator Moments (Ch. 1 & App. A)
- **Status:** `[DERIVED]` | **Dimensions:** `Dimensionless` | **Python:** `gaussian_quartic_moment`

$$
I_n \equiv \int_0^\infty u^n e^{-u^2}\,du = \frac{1}{2}\Gamma\!\left(\frac{n+1}{2}\right),\quad \int_0^\infty \frac{dx}{(1+x^2)^2}=\frac{\pi}{4}
$$

### EQ-03 — Induced Newton Constant and Shielding Margin (Ch. 1–2)
- **Status:** `[DERIVED]` | **Dimensions:** `[G]=L^3 M^-1 T^-2; [s_min]=L^2` | **Python:** `induced_newton_G, shielding_margin`

$$
G = \frac{N_G c^3 s_{\min}}{\hbar A_1},\quad N_G = 48,\quad A_1 = 4+45-48 = +1,\quad \frac{M_{\mathrm{UV}}}{\mu_{\mathrm{floor}}} = 8\sqrt{3}
$$

### EQ-04 — Relational Weak-Field Clock Rate (Ch. 1–2)
- **Status:** `[CONSISTENCY]` | **Dimensions:** `Dimensionless ratio` | **Python:** `clock_rate`

$$
\frac{d\tau}{dt} = \left(1 + \frac{\Phi}{c^2}\right)\sqrt{1 - \frac{v^2}{c^2}}
$$

### EQ-05 — Double-Quartic Regularized Gravitational Potential (Ch. 2)
- **Status:** `[DERIVED]` | **Dimensions:** `[V]=M L^2 T^-2 (J)` | **Python:** `regularized_newton_potential`

$$
V_{\mathrm{LW}}^{(2)}(r) = -\frac{G m_1 m_2}{r}\!\left[1 - e^{-x}\!\left(\cos x + \frac{x}{4}(\cos x + \sin x)\right)\right],\quad x=\frac{M_{\mathrm{UV}} c\, r}{\sqrt{2}\hbar}
$$

### EQ-06 — SU(3) Flux-Loop Ground State and Strong-Coupling Expansion (Ch. 3)
- **Status:** `[MODEL] / [INPUT]` | **Dimensions:** `[m]=GeV; <P> dimensionless` | **Python:** `glueball_flux_loop_mass, strong_coupling_plaquette_2nd`

$$
m_{0^{++}} \approx 2\sqrt{\pi}\sqrt{\sigma},\qquad \langle P\rangle_{\mathrm{SC}}(\beta) = \frac{\beta}{18} + \frac{\beta^2}{216}
$$

### EQ-07 — Jacobi Three-Body Coefficient and Foldy Neutron Radius (Ch. 4)
- **Status:** `[DERIVED] / [OPEN]` | **Dimensions:** `[r_E^2]=fm^2` | **Python:** `jacobi_y_junction_cm_coeff, foldy_neutron_radius_sq`

$$
c_{\mathrm{CM}} = \sqrt{\frac{24}{\pi}},\qquad \langle r_E^2\rangle_n^{\mathrm{Foldy}} = \frac{3}{2}\mu_n\!\left(\frac{\hbar c}{m_n}\right)^2
$$

### EQ-08 — Horizon Traversal Temperature and MOND Acceleration Scale (Ch. 5)
- **Status:** `[POSTULATE] / [DERIVED]` | **Dimensions:** `[T]=K; [a_0]=L T^-2` | **Python:** `horizon_loop_temperature, unruh_temperature, a0_critical`

$$
T_{\mathrm{loop}} = \frac{\hbar H_0}{4\pi^2 k_B},\qquad T_U(a_0) = T_{\mathrm{loop}} \;\Longrightarrow\; a_0 = \frac{c H_0}{2\pi}
$$

### EQ-09 — Covariant Model F Interpolating Function and Phantom QUMOND Potential (Ch. 5)
- **Status:** `[POSTULATE] / [DERIVED]` | **Dimensions:** `Dimensionless (u=s^{1/4}=sqrt(y))` | **Python:** `rar_nu, rar_nu_tilde, qumond_phantom_Q`

$$
\nu(y) = \frac{1}{1-e^{-\sqrt{y}}},\quad \mathcal{Q}(s)=\frac{4\pi^4}{15}+4u^3\ln(1-e^{-u})-12u^2\mathrm{Li}_2(e^{-u})-24u\mathrm{Li}_3(e^{-u})-24\mathrm{Li}_4(e^{-u})
$$

### EQ-10 — Asymptotic BTFR and Linear-y Thermal No-Go (Ch. 5)
- **Status:** `[DERIVED] / [NO-GO]` | **Dimensions:** `[V_f]=L T^-1` | **Python:** `btfr_velocity, linear_y_nogo_ratio`

$$
V_f^4 = G M_b a_0,\qquad \frac{g_{\mathrm{tot}}}{a_0} = y\!\left(1+\frac{1}{e^y-1}\right) \xrightarrow{y\to 0^+} 1\ \text{[NO-GO]}
$$

### EQ-11 — Galactic External-Field Solar Screening Radius (Ch. 5)
- **Status:** `[MODEL]` | **Dimensions:** `[R_scr]=kAU` | **Python:** `solar_screening_radius_kau`

$$
R_{\mathrm{scr}}(M) \approx 16.28\,\mathrm{kAU}\left(\frac{M}{M_\odot}\right)^{1/3}
$$

### EQ-12 — Critical-Boundary Inflation Potential and Slow-Roll Observables (Ch. 7)
- **Status:** `[DERIVED]` | **Dimensions:** `Dimensionless (n_s, r)` | **Python:** `starobinsky_potential, starobinsky_slow_roll_approx`

$$
U(\phi) = M_{\mathrm{infl}}^4\!\left(1 - e^{-\sqrt{2/3}\,\phi/M_{\mathrm{Pl,red}}}\right)^2,\quad n_s \simeq 1-\frac{2}{N},\quad r \simeq \frac{12}{N^2}
$$

### EQ-13 — Tsallis Non-Extensive Convention Map and Mode-2 Relaxation No-Go (Ch. 7)
- **Status:** `[NO-GO]` | **Dimensions:** `Dimensionless; [Pi]=M L^-1 T^-2` | **Python:** `tsallis_q_upd_from_hou, mode2_relaxation_pressure`

$$
q_{\mathrm{UPD}} = 2 - q_{\mathrm{Hou}},\qquad \Pi(H) = -\frac{3\zeta_0 H}{1 + (H/H_{a0})^2}\ \text{[NO-GO]}
$$

### EQ-14 — Regular Black Hole de Sitter Core Density, Kretschmann Scalar & WKB QNM (Ch. 8)
- **Status:** `[MODEL] / [DERIVED]` | **Dimensions:** `[rho_0]=kg m^-3; [K_0]=m^-4` | **Python:** `desitter_core_density, desitter_core_kretschmann, wkb_first_order_omega_sq`

$$
\rho_0 = \frac{3 c^2}{8\pi G r_0^2},\quad K_0 = \frac{24}{r_0^4},\quad \omega^2 = V_0 - i\!\left(n+\tfrac{1}{2}\right)\!\sqrt{-2V_0''}\,[1+\Lambda_2+\Lambda_3]
$$

### EQ-15 — Six-Anomaly Standard Model Hypercharge Quantization (Ch. 9 & App. A)
- **Status:** `[DERIVED]` | **Dimensions:** `Dimensionless hypercharges` | **Python:** `sm_anomaly_residuals`

$$
2Y_Q+Y_u+Y_d=0,\quad 3Y_Q+Y_L=0,\quad 6Y_Q+3Y_u+3Y_d+2Y_L+Y_e+Y_\nu=0,\quad \sum_{\mathrm{gen}} Y^3=0
$$

### EQ-16 — Exact 3D Slater Vortex Overlap and UV g-2 Suppression Scale (Ch. 9 & App. A)
- **Status:** `[DERIVED]` | **Dimensions:** `Dimensionless` | **Python:** `slater_3d_overlap, muon_g2_uv_shift_estimate`

$$
S(s) = \left(1 + s + \frac{s^2}{3}\right)e^{-s},\qquad \delta a_\mu^{\mathrm{UV}} \sim \left(\frac{m_\mu}{M_{\mathrm{UV}}}\right)^4
$$

### EQ-17 — Exact 3D Uniform-Sphere Penrose-Diosi Self-Energy Reference (Ch. 10)
- **Status:** `[INPUT]` | **Dimensions:** `[Delta E_G]=J` | **Python:** `ec1_3d_self_energy_joules`

$$
\Delta E_G(M,R,d) = \frac{G M^2}{R}\,f(\xi),\quad \xi=\frac{d}{2R},\quad f(\xi)=\begin{cases}2\xi^2-\tfrac{3}{2}\xi^3+\tfrac{1}{5}\xi^5 & (\xi\le 1)\\ \tfrac{6}{5}-\tfrac{1}{2\xi} & (\xi>1)\end{cases}
$$

### EQ-18 — Two-Boundary Singlet Correlator, CHSH Bound and Hall Saturation (Ch. 10)
- **Status:** `[DERIVED]` | **Dimensions:** `Dimensionless` | **Python:** `chsh_correlator, chsh_parameter, hall_measurement_dependence_bound`

$$
E(a,b)=-\cos(a-b),\quad S_{\max}=2\sqrt{2},\quad M_{\mathrm{Hall}}=\frac{2\sqrt{2}-2}{3},\quad V_{\mathrm{TV}}=\frac{M_{\mathrm{Hall}}}{2}
$$
