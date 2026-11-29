/-
TCM1 MUTATE twin (must FAIL to compile). Lane: door H9, a tensor cone matched to the photon cone,
folder closure_2026_11_28/TCM1_tensor_cone_matched.
Written on 2026-11-29, after the lane landed, for a deposit (disclosed). Same theorems and the same proof attempts as
TCM1.lean, with one thing made false in each; it certifies nothing and states no number, label or verdict.
  S1_photon_cone: sign of B flipped (v^2 = 1 + B/A^2).
  S2_tensor_speed: c_T^2 = 1/(1 - alpha) (sign of alpha flipped).
  S3_match_identity: right side 1 + B/A^2 (sign flipped).
  S3_match_forced: alpha = -B/(A^2 - B) (sign flipped).
  MT2_second_order_remainder: alpha remainder -B^2/(1 - B) (sign flipped).
  S5_teves_pair_first_order: Phi~ first order with 2 Phi_f (factor doubled).
  S6a_keyless_double_count: L = 1 claimed (value changed).
  GW_lag: unmatched lag claimed negative (inequality reversed).
  supply_radius_and_bookkeeping: X_law(x_s) = 2 S (factor doubled).
  edge_demand_closed_form: positivity claimed for x^2 < S^2 + S (condition reversed).
kappa = 1/2 FITTED; not theory closed. Adopts nothing.
-/
import Mathlib

namespace TCM1_MUTATE

theorem S1_photon_cone (A B N v : ℝ) (hA : A ≠ 0) (hN : N ≠ 0) :
    A ^ 2 * (-N ^ 2 + v ^ 2 * N ^ 2) + B * N ^ 2 = 0 ↔ v ^ 2 = 1 + B / A ^ 2 := by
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
    (hdisp : (1 + al) * w ^ 2 * h = k ^ 2 * N ^ 2) : w ^ 2 * h / (k ^ 2 * N ^ 2) = 1 / (1 - al) := by
  have hden : k ^ 2 * N ^ 2 ≠ 0 := mul_ne_zero (pow_ne_zero 2 hk) (pow_ne_zero 2 hN)
  rw [div_eq_div_iff hden ha]
  linear_combination hdisp

theorem S3_match_identity (A B : ℝ) (hA : A ≠ 0) (hAB : A ^ 2 - B ≠ 0) :
    1 / (1 + B / (A ^ 2 - B)) = 1 + B / A ^ 2 := by
  have h1 : 1 + B / (A ^ 2 - B) = A ^ 2 / (A ^ 2 - B) := by
    field_simp
    ring
  rw [h1, one_div_div]
  field_simp

theorem S3_match_forced (A B al : ℝ) (hAB : A ^ 2 - B ≠ 0)
    (h : A ^ 2 = (1 + al) * (A ^ 2 - B)) : al = -B / (A ^ 2 - B) := by
  rw [eq_div_iff hAB]
  linear_combination -1 * h

theorem MT2_second_order_remainder (B : ℝ) (hB0 : B ≠ 0) (hB1 : 0 < 1 + B) (hB2 : 1 - B ≠ 0) :
    B / (1 - B) - B = -B ^ 2 / (1 - B) ∧ 1 / (1 + B) - (1 - B) = B ^ 2 / (1 + B) ∧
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
        = e * (Ph + 2 * Pf) + 2 * e ^ 2 * Pf * Ph ∧
      -((1 - 2 * e * Pf) * (1 - 2 * e * Ps) - 1) / 2 = e * (Ps + Pf) - 2 * e ^ 2 * Pf * Ps ∧
      -((-(1 + 2 * e * Ph)) + (-4 * e * Pf) * (1 + 2 * e * Ph) + 1) / 2
        - (-((1 - 2 * e * Ph) - 1) / 2) = 2 * e * Pf + 4 * e ^ 2 * Pf * Ph := by
  refine ⟨?_, ?_, ?_⟩ <;> ring

theorem S6a_keyless_double_count (F L : ℝ) (h1 : F + 0 = L) (h2 : F + L = L) : F = 0 ∧ L = 1 := by
  constructor <;> linarith

theorem GW_lag (cg cT B : ℝ) (hg : 0 < cg) (hT : 0 < cT) (h : cT ^ 2 = cg ^ 2) (hB0 : 0 < B)
    (hB1 : B < 1) : 1 / cg - 1 / cT = 0 ∧ 1 / Real.sqrt (1 - B) - 1 < 0 := by
  have e : cT = cg := by nlinarith [h, hg, hT]
  have hp : 0 < Real.sqrt (1 - B) := Real.sqrt_pos.mpr (by linarith)
  have hs : Real.sqrt (1 - B) < 1 := by
    rw [Real.sqrt_lt' one_pos]
    linarith
  have h1 : 1 < 1 / Real.sqrt (1 - B) := (one_lt_div hp).mpr hs
  refine ⟨?_, by linarith⟩
  rw [e, sub_self]

theorem supply_radius_and_bookkeeping (S x X : ℝ) (hS : 0 ≤ S) (hx : x ^ 2 = S ^ 2 + S) (hX : S ≤ X) :
    (Real.sqrt (1 + 4 * x ^ 2) - 1) / 2 = 2 * S ∧ 1 + min X S + max (X - S) 0 = 1 + X := by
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
      (x ^ 2 < S ^ 2 + S → 0 < (1 + S) * x ^ 2 / (x ^ 2 + 1 + S) - S) := by
  have hD : 0 < x ^ 2 + 1 + S := by positivity
  have h1 : (1 + S) * x ^ 2 / (x ^ 2 + 1 + S) - S = 1 - (1 + S) ^ 2 / (x ^ 2 + 1 + S) := by
    field_simp
    ring
  have hq : 0 < (1 + S) ^ 2 / (x ^ 2 + 1 + S) := by positivity
  refine ⟨h1, by linarith, ?_⟩
  intro hx
  rw [h1, sub_pos, div_lt_one hD]
  nlinarith

end TCM1_MUTATE
