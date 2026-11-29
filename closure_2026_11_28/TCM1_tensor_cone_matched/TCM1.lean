/-
TCM1 algebra certificate. Lane: door H9, a tensor cone matched to the photon cone,
folder closure_2026_11_28/TCM1_tensor_cone_matched.
Written on 2026-11-29, after the lane landed, for a deposit (disclosed). It certifies only algebraic steps the lane
uses (tcm1_derive.py items S1-S6 and MT2 / MT3, and the closed forms in tcm1_numbers.py); not the physics, and no
number, label or verdict.
Not covered: the Euler-Lagrange step S4b-S4d (a statement about a functional derivative, not real algebra), the
static-shear step S6b (a time derivative of a static function), and every numerical integral of the delay. In S5 the
factor A^2 = exp(-2 eps Phi_f) is entered by its first-order form 1 - 2 eps Phi_f, which is what the lane's
first-order series uses; the theorem gives the exact second-order remainder of that polynomial.
  S1_photon_cone: on g~ = A^2 g + B n n with g = diag(-N^2, h), the null condition holds iff v^2 = 1 - B/A^2.
  S2_tensor_speed: the plane-wave dispersion (1 + alpha) w^2 h = k^2 N^2 gives c_T^2 = 1/(1 + alpha).
  S3_match_identity: with alpha = B/(A^2 - B), 1/(1 + alpha) = 1 - B/A^2 exactly (c_T^2 = c_gamma^2).
  S3_match_forced: conversely c_T^2 = c_gamma^2 (cross-multiplied) forces alpha = B/(A^2 - B): the relation is imposed.
  MT2_second_order_remainder: at A = 1, alpha = B misses the match by B^2/(1 - B) in alpha and leaves
     c_T^2 - c_gamma^2 = B^2/(1 + B) > 0 for B /= 0: a nonzero second-order remainder.
  S5_teves_pair_first_order: with A^2 = 1 - 2 eps Phi_f and B = -4 eps Phi_f, Phi~ = eps (Phi + Phi_f) + O(eps^2),
     Psi~ = eps (Psi + Phi_f) + O(eps^2) (remainders exact); at A = 1 (MT3) the first-order slip is 2 eps Phi_f.
  S6a_keyless_double_count: F + 0 = L and F + L = L force F = 0 and L = 0 (no cone or alpha enters).
  GW_lag: matched speeds (c_T^2 = c_gamma^2, both positive) give lag 1/c_gamma - 1/c_T = 0; the unmatched DEC1 lag
     1/sqrt(1 - B) - 1 is positive for 0 < B < 1.
  supply_radius_and_bookkeeping: x_s^2 = S^2 + S gives X_law(x_s) = (sqrt(1 + 4 x_s^2) - 1)/2 = S; beyond it the
     charge min(X, S) plus the field part max(X - S, 0) is the law X: the field part is carried, not supplied as charge.
  edge_demand_closed_form: (1 + S) x^2/(x^2 + 1 + S) - S = 1 - (1 + S)^2/(x^2 + 1 + S), which is below 1, and
     positive exactly when x^2 > S^2 + S (beyond the supply radius): the C1 edge demand stays.
kappa = 1/2 FITTED; not theory closed. Adopts nothing.
Cold dark energy is a gravitating field component, never a particle.
-/
import Mathlib

namespace TCM1

theorem S1_photon_cone (A B N v : ℝ) (hA : A ≠ 0) (hN : N ≠ 0) :
    A ^ 2 * (-N ^ 2 + v ^ 2 * N ^ 2) + B * N ^ 2 = 0 ↔ v ^ 2 = 1 - B / A ^ 2 := by
  have key : A ^ 2 * (-N ^ 2 + v ^ 2 * N ^ 2) + B * N ^ 2 = N ^ 2 * A ^ 2 * (v ^ 2 - (1 - B / A ^ 2)) := by
    field_simp
    ring
  rw [key]
  have h0 : N ^ 2 * A ^ 2 ≠ 0 := mul_ne_zero (pow_ne_zero 2 hN) (pow_ne_zero 2 hA)
  constructor
  · intro h
    have := (mul_eq_zero.mp h).resolve_left h0
    linarith
  · intro h
    rw [h]
    ring

theorem S2_tensor_speed (al w k N h : ℝ) (hk : k ≠ 0) (hN : N ≠ 0) (ha : 1 + al ≠ 0)
    (hdisp : (1 + al) * w ^ 2 * h = k ^ 2 * N ^ 2) : w ^ 2 * h / (k ^ 2 * N ^ 2) = 1 / (1 + al) := by
  have hden : k ^ 2 * N ^ 2 ≠ 0 := mul_ne_zero (pow_ne_zero 2 hk) (pow_ne_zero 2 hN)
  rw [div_eq_div_iff hden ha]
  linear_combination hdisp

theorem S3_match_identity (A B : ℝ) (hA : A ≠ 0) (hAB : A ^ 2 - B ≠ 0) :
    1 / (1 + B / (A ^ 2 - B)) = 1 - B / A ^ 2 := by
  have h1 : 1 + B / (A ^ 2 - B) = A ^ 2 / (A ^ 2 - B) := by
    field_simp
    ring
  rw [h1, one_div_div]
  field_simp

theorem S3_match_forced (A B al : ℝ) (hAB : A ^ 2 - B ≠ 0)
    (h : A ^ 2 = (1 + al) * (A ^ 2 - B)) : al = B / (A ^ 2 - B) := by
  rw [eq_div_iff hAB]
  linear_combination -1 * h

theorem MT2_second_order_remainder (B : ℝ) (hB0 : B ≠ 0) (hB1 : 0 < 1 + B) (hB2 : 1 - B ≠ 0) :
    B / (1 - B) - B = B ^ 2 / (1 - B) ∧ 1 / (1 + B) - (1 - B) = B ^ 2 / (1 + B) ∧
      0 < B ^ 2 / (1 + B) := by
  have hne : 1 + B ≠ 0 := ne_of_gt hB1
  have hsq : 0 < B ^ 2 := lt_of_le_of_ne (sq_nonneg B) (Ne.symm (pow_ne_zero 2 hB0))
  refine ⟨?_, ?_, div_pos hsq hB1⟩
  · field_simp
    ring
  · field_simp
    ring

theorem S5_teves_pair_first_order (e Ph Ps Pf : ℝ) :
    -((1 - 2 * e * Pf) * (-(1 + 2 * e * Ph)) + (-4 * e * Pf) * (1 + 2 * e * Ph) + 1) / 2
        = e * (Ph + Pf) + 2 * e ^ 2 * Pf * Ph ∧
      -((1 - 2 * e * Pf) * (1 - 2 * e * Ps) - 1) / 2 = e * (Ps + Pf) - 2 * e ^ 2 * Pf * Ps ∧
      -((-(1 + 2 * e * Ph)) + (-4 * e * Pf) * (1 + 2 * e * Ph) + 1) / 2
        - (-((1 - 2 * e * Ph) - 1) / 2) = 2 * e * Pf + 4 * e ^ 2 * Pf * Ph := by
  refine ⟨?_, ?_, ?_⟩ <;> ring

theorem S6a_keyless_double_count (F L : ℝ) (h1 : F + 0 = L) (h2 : F + L = L) : F = 0 ∧ L = 0 := by
  constructor <;> linarith

theorem GW_lag (cg cT B : ℝ) (hg : 0 < cg) (hT : 0 < cT) (h : cT ^ 2 = cg ^ 2) (hB0 : 0 < B)
    (hB1 : B < 1) : 1 / cg - 1 / cT = 0 ∧ 0 < 1 / Real.sqrt (1 - B) - 1 := by
  have e : cT = cg := by nlinarith [h, hg, hT]
  have hp : 0 < Real.sqrt (1 - B) := Real.sqrt_pos.mpr (by linarith)
  have hs : Real.sqrt (1 - B) < 1 := by
    rw [Real.sqrt_lt' one_pos]
    linarith
  have h1 : 1 < 1 / Real.sqrt (1 - B) := (one_lt_div hp).mpr hs
  refine ⟨?_, by linarith⟩
  rw [e, sub_self]

theorem supply_radius_and_bookkeeping (S x X : ℝ) (hS : 0 ≤ S) (hx : x ^ 2 = S ^ 2 + S) (hX : S ≤ X) :
    (Real.sqrt (1 + 4 * x ^ 2) - 1) / 2 = S ∧ 1 + min X S + max (X - S) 0 = 1 + X := by
  have hsq : 1 + 4 * x ^ 2 = (2 * S + 1) ^ 2 := by
    rw [hx]
    ring
  refine ⟨?_, ?_⟩
  · rw [hsq, Real.sqrt_sq (by linarith)]
    ring
  · rw [min_eq_right hX, max_eq_left (by linarith)]
    ring

theorem edge_demand_closed_form (S x : ℝ) (hS : 0 ≤ S) :
    (1 + S) * x ^ 2 / (x ^ 2 + 1 + S) - S = 1 - (1 + S) ^ 2 / (x ^ 2 + 1 + S) ∧
      (1 + S) * x ^ 2 / (x ^ 2 + 1 + S) - S < 1 ∧
      (S ^ 2 + S < x ^ 2 → 0 < (1 + S) * x ^ 2 / (x ^ 2 + 1 + S) - S) := by
  have hD : 0 < x ^ 2 + 1 + S := by positivity
  have h1 : (1 + S) * x ^ 2 / (x ^ 2 + 1 + S) - S = 1 - (1 + S) ^ 2 / (x ^ 2 + 1 + S) := by
    field_simp
    ring
  have hq : 0 < (1 + S) ^ 2 / (x ^ 2 + 1 + S) := by positivity
  refine ⟨h1, by linarith, ?_⟩
  intro hx
  rw [h1, sub_pos, div_lt_one hD]
  nlinarith

end TCM1
