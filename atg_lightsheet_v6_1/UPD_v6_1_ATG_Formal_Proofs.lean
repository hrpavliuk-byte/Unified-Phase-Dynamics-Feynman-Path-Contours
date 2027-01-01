/-
================================================================================
UPD v6.1 TECHNICAL NOTE — ARITHMETIC TENSOR GEOMETRY & LIGHT-SHEET CHANNELS
FORMAL LEAN 4.36.0 VERIFICATION SUITE
================================================================================
Author:       H. Pavliuk (Hryhorii Pavliuk, ORCID: 0009-0000-0899-3463)
Verification Standard:
  * Pure Lean 4.36.0 core (`import Std`, ZERO external dependencies).
  * Compiles standalone via: `lean UPD_v6_1_ATG_Formal_Proofs.lean`
  * ZERO `sorry`, ZERO warnings, ZERO custom `axiom` declarations.

Scope (5 Universal Theorems):
  ATG.1: Local path-density capacity rescaling d_eff = C^-1 * d_0 preserves
         triangle inequality and strictly lengthens spatial traversal for 0 < C < 1.
  ATG.2: Additive local-wire area cost vs. global single-index perimeter cost:
         ratio = R / ell > 1 for every patch radius R > ell > 0.
  ATG.3: Exact sharp multipartite crossover d = 25 between 3-party GHZ D_{123}(d)
         and Coppersmith-Winograd U upper bound (24^3 < 27*23^2, 25^3 > 27*24^2).
  ATG.4: Exact CAT(0) midpoint obstruction on spherical black-hole horizons S^2(R_H):
         equatorial deficit = +(1/4) * R_H^2 * phi^2 > 0 for all R_H > 0, phi > 0.
  ATG.5: Strict 13.40% gap between planar half-perimeter tensor cost (3/2) L and
         classical Steiner Y-junction length sqrt(3) L (ratio = sqrt(3)/2 < 1).
================================================================================
-/

import Std

namespace UPDv61ATGLightSheet

section OrderedFieldHelpers

variable {F : Type}
  [Lean.Grind.Field F] [LE F] [LT F]
  [Std.IsLinearOrder F] [Std.LawfulOrderLT F] [Lean.Grind.OrderedRing F]

omit [Std.LawfulOrderLT F] in
theorem mul_pos_of_pos {a b : F} (ha : 0 < a) (hb : 0 < b) : 0 < a * b := by
  have h := Lean.Grind.OrderedRing.mul_lt_mul_of_pos_left hb ha
  grind

theorem inv_pos_of_pos {a : F} (ha : 0 < a) : 0 < a⁻¹ := by
  have hne : a ≠ 0 := by grind
  have htot := Std.IsLinearPreorder.le_total (0 : F) a⁻¹
  cases htot with
  | inl h =>
    by_cases hz : a⁻¹ = 0
    · have h1 : a * a⁻¹ = 1 := Lean.Grind.Field.mul_inv_cancel hne
      grind
    · grind
  | inr h =>
    have hm : (0 : F) ≤ a * (-a⁻¹) := by
      by_cases h0 : -a⁻¹ = 0
      · rw [h0]; grind
      · have hp : 0 < -a⁻¹ := by grind
        have hpos := mul_pos_of_pos ha hp
        grind
    have h1 : a * a⁻¹ = 1 := Lean.Grind.Field.mul_inv_cancel hne
    grind

theorem div_pos_of_pos {a b : F} (ha : 0 < a) (hb : 0 < b) : 0 < a / b := by
  have hinv := inv_pos_of_pos hb
  have hm := mul_pos_of_pos ha hinv
  have hdiv : a / b = a * b⁻¹ := Lean.Grind.Field.div_eq_mul_inv a b
  grind

end OrderedFieldHelpers

-- ============================================================================
-- ATG.1: LOCAL PATH-DENSITY WIRE METRIC RESCALING (d_eff = C^-1 * d_0)
-- ============================================================================

/-- Theorem ATG.1 (Local Spectral Wire Metric Rescaling):
    For any capacity 0 < C < 1 and flat distances d_xy > 0, d_yz >= 0, d_xz >= 0
    obeying d_xz <= d_xy + d_yz, the rescaled wire metric d_eff = C^-1 * d_0
    strictly lengthens distances (d_xy < C^-1 * d_xy) and preserves the
    triangle inequality C^-1 * d_xz <= C^-1 * d_xy + C^-1 * d_yz. -/
theorem atg_v61_local_capacity_wire_metric_scaling
    {F : Type} [Lean.Grind.Field F] [LE F] [LT F]
    [Std.IsLinearOrder F] [Std.LawfulOrderLT F] [Lean.Grind.OrderedRing F]
    (C d_xy d_yz d_xz : F)
    (hC0 : 0 < C) (hC1 : C < 1) (hdxy : 0 < d_xy)
    (htri : d_xz ≤ d_xy + d_yz) :
    d_xy < C⁻¹ * d_xy ∧
    C⁻¹ * d_xz ≤ C⁻¹ * d_xy + C⁻¹ * d_yz := by
  have hinv : 0 < C⁻¹ := inv_pos_of_pos hC0
  have h1mC : 0 < 1 - C := by grind
  have hc1 : C * C⁻¹ = 1 := Lean.Grind.Field.mul_inv_cancel (by grind)
  have hinv_gt1 : 1 < C⁻¹ := by
    have hprod : 0 < (1 - C) * C⁻¹ := mul_pos_of_pos h1mC hinv
    have hexp : (1 - C) * C⁻¹ = C⁻¹ - 1 := by grind
    grind
  have hgt : d_xy < C⁻¹ * d_xy := by
    have hdiff : 0 < C⁻¹ - 1 := by grind
    have hp := mul_pos_of_pos hdiff hdxy
    grind
  have htri_scaled : C⁻¹ * d_xz ≤ C⁻¹ * d_xy + C⁻¹ * d_yz := by
    by_cases he : d_xz = d_xy + d_yz
    · rw [he]; grind
    · have hlt : d_xz < d_xy + d_yz := by grind
      have hmul := Lean.Grind.OrderedRing.mul_lt_mul_of_pos_left hlt hinv
      grind
  exact ⟨hgt, htri_scaled⟩

-- ============================================================================
-- ATG.2: ADDITIVE LOCAL-WIRE AREA LAW VS. SINGLE-INDEX PERIMETER LAW
-- ============================================================================

/-- Theorem ATG.2 (Area-to-Perimeter Ratio on a Local 2D Light-Sheet):
    For disk radius R > ell > 0, pi > 0, and channel entropy log_q > 0,
    w_local = (pi * R^2 / ell) * log_q exceeds w_global = pi * R * log_q
    by the exact factor R / ell > 1. -/
theorem atg_v61_area_vs_perimeter_ratio
    {F : Type} [Lean.Grind.Field F] [LE F] [LT F]
    [Std.IsLinearOrder F] [Std.LawfulOrderLT F] [Lean.Grind.OrderedRing F]
    (pi R ell log_q : F)
    (hpi : 0 < pi) (hell : 0 < ell) (hRgt : ell < R) (hlq : 0 < log_q) :
    let w_global := pi * R * log_q
    let w_local := ((pi * (R * R)) / ell) * log_q
    w_local / w_global = R / ell ∧
    1 < R / ell ∧
    w_global < w_local := by
  intro w_global w_local
  have hR : 0 < R := by grind
  have hwg_pos : 0 < w_global := mul_pos_of_pos (mul_pos_of_pos hpi hR) hlq
  have hwg_ne : w_global ≠ 0 := by grind
  have hell_ne : ell ≠ 0 := by grind
  have hrat : w_local / w_global = R / ell := by
    have d1 : w_local / w_global = w_local * w_global⁻¹ := Lean.Grind.Field.div_eq_mul_inv _ _
    have d2 : (pi * (R * R)) / ell = (pi * (R * R)) * ell⁻¹ := Lean.Grind.Field.div_eq_mul_inv _ _
    have d3 : R / ell = R * ell⁻¹ := Lean.Grind.Field.div_eq_mul_inv _ _
    have cwg : w_global * w_global⁻¹ = 1 := Lean.Grind.Field.mul_inv_cancel hwg_ne
    have hfac : w_local = (R * ell⁻¹) * w_global := by
      simp only [w_local, w_global, d2]
      grind
    rw [d1, hfac, d3]
    grind
  have hdiff : 0 < R - ell := by grind
  have hdiv_pos : 0 < (R - ell) / ell := div_pos_of_pos hdiff hell
  have hgt1 : 1 < R / ell := by
    have d1 : (R - ell) / ell = (R - ell) * ell⁻¹ := Lean.Grind.Field.div_eq_mul_inv _ _
    have d2 : R / ell = R * ell⁻¹ := Lean.Grind.Field.div_eq_mul_inv _ _
    have ce : ell * ell⁻¹ = 1 := Lean.Grind.Field.mul_inv_cancel hell_ne
    have heq : (R - ell) / ell = R / ell - 1 := by rw [d1, d2]; grind
    grind
  have hwlt : w_global < w_local := by
    have h1 : 0 < (R / ell - 1) * w_global := mul_pos_of_pos (by grind) hwg_pos
    have d1 : w_local / w_global = w_local * w_global⁻¹ := Lean.Grind.Field.div_eq_mul_inv _ _
    have cwg : w_global * w_global⁻¹ = 1 := Lean.Grind.Field.mul_inv_cancel hwg_ne
    have hwl : (R / ell) * w_global = w_local := by rw [← hrat, d1]; grind
    grind
  exact ⟨hrat, hgt1, hwlt⟩

-- ============================================================================
-- ATG.3: EXACT SHARP MULTIPARTITE CROSSOVER d = 25 (PURE ZERO-AXIOM KERNEL)
-- ============================================================================

/-- Theorem ATG.3 (Exact Multipartite Crossover Beyond Bipartite Cut Ranks):
    Pure kernel proof (literally ZERO axioms) that d^3 > 27 * (d - 1)^2 fails at
    d = 24 (13824 < 14283) and holds strictly at d = 25 (15625 > 15552). -/
theorem atg_v61_multipartite_crossover_d25 :
    (24 : Nat) ^ 3 < 27 * (23 ^ 2) ∧
    27 * (24 ^ 2) < (25 : Nat) ^ 3 := by
  decide

-- ============================================================================
-- ATG.4: EXACT CAT(0) CURVATURE OBSTRUCTION ON BLACK-HOLE HORIZONS S^2(R_H)
-- ============================================================================

/-- Theorem ATG.4 (Global CAT(0) Curvature Obstruction on Spherical Horizons S^2(R_H)):
    For any horizon radius R_H > 0, pi > 0, and equatorial separation phi > 0,
    an equatorial geodesic triangle with apex z at the north pole
    (d_zx = d_zy = d_zm = (pi/2) * R_H, d_xy = R_H * phi) violates ATG Theorem 3.4's
    CAT(0) midpoint inequality by the exact positive deficit +(1/4) * R_H^2 * phi^2 > 0. -/
theorem atg_v61_cat0_s2_horizon_obstruction
    {F : Type} [Lean.Grind.Field F] [LE F] [LT F]
    [Std.IsLinearOrder F] [Std.LawfulOrderLT F] [Lean.Grind.OrderedRing F]
    (R_H pi phi : F) (hR : 0 < R_H) (hphi : 0 < phi) :
    let dzx := (pi / 2) * R_H
    let dzy := (pi / 2) * R_H
    let dzm := (pi / 2) * R_H
    let dxy := R_H * phi
    let deficit := (dzm ^ 2) - (((1 : F) / 2) * (dzx ^ 2) + ((1 : F) / 2) * (dzy ^ 2) - ((1 : F) / 4) * (dxy ^ 2))
    deficit = ((1 : F) / 4) * (R_H ^ 2) * (phi ^ 2) ∧
    0 < deficit := by
  intro dzx dzy dzm dxy deficit
  have heq : deficit = ((1 : F) / 4) * (R_H ^ 2) * (phi ^ 2) := by
    simp only [deficit, dzx, dzy, dzm, dxy]
    have h2 : ((1 : F) / 2) + ((1 : F) / 2) = 1 := by
      have d2 : (1 : F) / 2 = 1 * (2 : F)⁻¹ := Lean.Grind.Field.div_eq_mul_inv 1 2
      have c2 : (2 : F) * (2 : F)⁻¹ = 1 := Lean.Grind.Field.mul_inv_cancel (by grind)
      rw [d2]; grind
    grind
  have hR2 : 0 < R_H ^ 2 := by have := mul_pos_of_pos hR hR; grind
  have hp2 : 0 < phi ^ 2 := by have := mul_pos_of_pos hphi hphi; grind
  have hq4 : (0 : F) < (1 : F) / 4 := div_pos_of_pos (by grind) (by grind)
  have hpos : 0 < deficit := by
    rw [heq]
    exact mul_pos_of_pos (mul_pos_of_pos hq4 hR2) hp2
  exact ⟨heq, hpos⟩

-- ============================================================================
-- ATG.5: STRICT HALF-PERIMETER VS. STEINER Y-JUNCTION GAP (3/2 < sqrt(3))
-- ============================================================================

/-- Theorem ATG.5 (Planar Half-Perimeter Strictly Below Classical Steiner Y-Junction):
    Over any ordered field F with s3 > 0, s3^2 = 3, and triangle side L > 0:
    (a) ((3/2) * L) < s3 * L (strictly below Steiner length sqrt(3) * L);
    (b) exact geometric ratio ((3/2) * L) / (s3 * L) = s3 / 2. -/
theorem atg_v61_half_perimeter_strictly_below_steiner
    {F : Type} [Lean.Grind.Field F] [LE F] [LT F]
    [Std.IsLinearOrder F] [Std.LawfulOrderLT F] [Lean.Grind.OrderedRing F]
    (s3 L : F) (hs3_pos : 0 < s3) (hs3_sq : s3 * s3 = 3) (hL : 0 < L) :
    ((3 : F) / 2) * L < s3 * L ∧
    (((3 : F) / 2) * L) / (s3 * L) = s3 / 2 := by
  have h2_pos : (0 : F) < 2 := by grind
  have h3_lt_2s3 : (3 : F) < 2 * s3 := by
    have hsq_lt : (3 : F) * 3 < (2 * s3) * (2 * s3) := by
      have h4s : (2 * s3) * (2 * s3) = 4 * (s3 * s3) := by grind
      rw [h4s, hs3_sq]; grind
    have htot := Std.IsLinearPreorder.le_total (2 * s3) (3 : F)
    cases htot with
    | inl hle =>
      have h2s_pos : 0 < 2 * s3 := mul_pos_of_pos h2_pos hs3_pos
      have hle_sq : (2 * s3) * (2 * s3) ≤ (3 : F) * 3 := by
        by_cases he : 2 * s3 = 3
        · rw [he]; grind
        · have hlt : 2 * s3 < 3 := by grind
          have m1 := Lean.Grind.OrderedRing.mul_lt_mul_of_pos_left hlt h2s_pos
          have m2 := Lean.Grind.OrderedRing.mul_lt_mul_of_pos_right hlt (by grind : (0 : F) < 3)
          grind
      grind
    | inr hge =>
      by_cases he : 2 * s3 = 3
      · rw [he] at hsq_lt; grind
      · grind
  have hhalf_lt : (3 : F) / 2 < s3 := by
    have d3 : (3 : F) / 2 = 3 * (2 : F)⁻¹ := Lean.Grind.Field.div_eq_mul_inv 3 2
    have c2 : (2 : F) * (2 : F)⁻¹ = 1 := Lean.Grind.Field.mul_inv_cancel (by grind)
    have hinv2 : (0 : F) < (2 : F)⁻¹ := inv_pos_of_pos h2_pos
    have hdiff : 0 < 2 * s3 - 3 := by grind
    have hm := mul_pos_of_pos hdiff hinv2
    have hexp : (2 * s3 - 3) * (2 : F)⁻¹ = s3 - (3 : F) / 2 := by rw [d3]; grind
    grind
  have hlt_L : ((3 : F) / 2) * L < s3 * L :=
    Lean.Grind.OrderedRing.mul_lt_mul_of_pos_right hhalf_lt hL
  have hrat : (((3 : F) / 2) * L) / (s3 * L) = s3 / 2 := by
    have hs3L_ne : s3 * L ≠ 0 := by have := mul_pos_of_pos hs3_pos hL; grind
    have d1 : (((3 : F) / 2) * L) / (s3 * L) = (((3 : F) / 2) * L) * (s3 * L)⁻¹ :=
      Lean.Grind.Field.div_eq_mul_inv _ _
    have d3 : (3 : F) / 2 = 3 * (2 : F)⁻¹ := Lean.Grind.Field.div_eq_mul_inv 3 2
    have ds : s3 / 2 = s3 * (2 : F)⁻¹ := Lean.Grind.Field.div_eq_mul_inv s3 2
    have csl : (s3 * L) * (s3 * L)⁻¹ = 1 := Lean.Grind.Field.mul_inv_cancel hs3L_ne
    have hnum : ((3 : F) / 2) * L = (s3 / 2) * (s3 * L) := by
      rw [d3, ds, ← hs3_sq]; grind
    rw [d1, hnum]; grind
  exact ⟨hlt_L, hrat⟩

end UPDv61ATGLightSheet

-- ============================================================================
-- KERNEL AXIOM AUDIT: ZERO `sorryAx`, ZERO CUSTOM AXIOMS!
-- ============================================================================
#print axioms UPDv61ATGLightSheet.atg_v61_local_capacity_wire_metric_scaling
#print axioms UPDv61ATGLightSheet.atg_v61_area_vs_perimeter_ratio
#print axioms UPDv61ATGLightSheet.atg_v61_multipartite_crossover_d25
#print axioms UPDv61ATGLightSheet.atg_v61_cat0_s2_horizon_obstruction
#print axioms UPDv61ATGLightSheet.atg_v61_half_perimeter_strictly_below_steiner
