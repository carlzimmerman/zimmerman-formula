/-
RGE1: Lean statements for the algebra of lane RGE1_euclid_lens_rows_adopted_rule
(closure_2026_11_29/RGE1_euclid_lens_rows_adopted_rule: rge1_layout.py, rge1_run.py, rge1_euc13.py, FROZEN_CRITERIA.md)
and of the parts of XJ1's layout it executes read-only (xj1_lens3.py's profile_E, SRH1's Mph; not touched). They certify
the algebra, not the physics, and no number or label of the lane. The arithmetic statements on G8's margins only check
the multiplications its word rule does on the printed q (rounded up) and the committed least predictions. Radii x in
r_M = sqrt(G M_b / a0), masses in M_b. TEST lane; adopts nothing.

  d_zero_inside       : D = M3 - Mph is 0 wherever M3 = min(Mph, X) and 0 <= x <= x_t = sqrt(X (X + 1)), so D = 0
                        inside min(R_3, x_t r_M) (criteria section 1).
  junction_total_cont : with t = (X - C_in) / (X - C_R(R_3)) the outside piece equals C_in at R_3 and X where C_R = X.
  beyond_ta_constant  : C_R is evaluated at min(x, x_ta), so beyond r_ta the layout is constant (no mass beyond r_ta).
  projector_linear    : the projector's sum is linear: P[C1 - C2] = P[C1] - P[C2] (so P[D] = P[M3] - P[Mph]).
  projector_sign      : P[-C] = -P[C] (the wrong twin's flipped sign of D flips the added mass).
  weight_unit         : the projector's weight 1 - sqrt(max(1 - q^2, 0)) lies in [0, 1] for every q.
  sis_known_answer    : C(u) + G(1) - G(u) = u arccos u + 1 - sqrt(1 - u^2) for the cut isothermal sphere (KA3).
  table_identity      : M_b (P[D] / u^2) u^2 s = M_b P[D] s for u != 0 (the tabulated Q times u^2 in M2D).
  trilinear_weights   : interp3's eight weights (1-a or a)(1-b or b)(1-c or c) are >= 0 for a, b, c in [0, 1] and sum
                        to 1.
  f25_word_rule       : CEILING BROKEN (f25_lo >= 0.25) holds at f25_lo = 0.25 exactly (the tie G3 Q2 alt reports),
                        and with f25_lo <= f25_hi it cannot be read together with CEILING HOLDS (f25_hi <= 0.10).
  lens_gate_exclusive : with b_lo <= b_hi, LENS GATE HOLDS (b_hi <= 0.15) and LENS GATE FAILS (b_lo >= 0.25) exclude
                        each other.
  g8_factors          : for 0 <= q < 1/2, 0 < 1 - 2q <= 1 <= 1 + 2q and 0 < (1 - 2q)^2 <= 1 <= (1 + 2q)^2.
  g8_ends_monotone    : with P >= 0 and f1 <= f2, EXCLUDED at the lower factor (lim < P f1) gives it at the upper one,
                        and NO POWER at the upper factor (P f2 < s) gives it at the lower one.
  g8_margins_canonical: for q <= 0.1835 (printed q 0.1834): 3.83 + 2 x 1.47 < 21.6 (1 - 2q) and < 98.2 (1 - 2q);
                        1.21 (1 + 2q) < 3 x 1.47; 5.89 < 141.7 (1 - 2q)^2; 7.0 < 26.0 (1 - 2q)^2.
  g8_margins_alt      : for q <= 0.1426 (printed q 0.1425): 3.83 + 2 x 1.47 < 18.6 (1 - 2q) and < 82.2 (1 - 2q);
                        1.07 (1 + 2q) < 3 x 1.47; 5.89 < 121.3 (1 - 2q)^2; 6.9 < 22.3 (1 - 2q)^2.
  rM_shift            : a layout-mass bracket of delta dex moves r_M by delta/2 dex:
                        sqrt(G (M_b 10^delta) / a0) = 10^(delta/2) sqrt(G M_b / a0).

kappa = 1/2 FITTED; footings never pooled; not theory closed. Adopts nothing.
-/
import Mathlib

namespace RGE1

theorem d_zero_inside (X x M3 : ℝ) (hX : 0 ≤ X) (hx : 0 ≤ x) (hxt : x ≤ Real.sqrt (X * (X + 1)))
    (hM3 : M3 = min (Real.sqrt (1 / 4 + x ^ 2) - 1 / 2) X) : M3 - (Real.sqrt (1 / 4 + x ^ 2) - 1 / 2) = 0 := by
  have hp : 0 ≤ X * (X + 1) := by positivity
  have h2 : x ^ 2 ≤ X * (X + 1) := by
    have := pow_le_pow_left₀ hx hxt 2
    rwa [Real.sq_sqrt hp] at this
  have h3 : Real.sqrt (1 / 4 + x ^ 2) ≤ X + 1 / 2 := by
    rw [Real.sqrt_le_left (by linarith)]
    nlinarith
  rw [hM3, min_eq_left (by linarith)]
  ring

theorem junction_total_cont (X Cin CRs CRta : ℝ) (h : X - CRs ≠ 0) (hta : CRta = X) :
    Cin + (X - Cin) / (X - CRs) * (CRs - CRs) = Cin ∧ Cin + (X - Cin) / (X - CRs) * (CRta - CRs) = X := by
  constructor
  · ring
  · rw [hta, div_mul_cancel₀ _ h]; ring

theorem beyond_ta_constant (CR : ℝ → ℝ) (Cin t CRs x xta : ℝ) (h : xta ≤ x) :
    Cin + t * (CR (min x xta) - CRs) = Cin + t * (CR xta - CRs) := by
  rw [min_eq_right h]

theorem projector_linear (n : ℕ) (c1 c2 w : ℕ → ℝ) :
    (c1 0 - c2 0) + ∑ i ∈ Finset.range n, w i * ((c1 (i + 1) - c2 (i + 1)) - (c1 i - c2 i)) =
      (c1 0 + ∑ i ∈ Finset.range n, w i * (c1 (i + 1) - c1 i)) -
        (c2 0 + ∑ i ∈ Finset.range n, w i * (c2 (i + 1) - c2 i)) := by
  have e : ∀ i, w i * ((c1 (i + 1) - c2 (i + 1)) - (c1 i - c2 i)) =
      w i * (c1 (i + 1) - c1 i) - w i * (c2 (i + 1) - c2 i) := fun i => by ring
  rw [Finset.sum_congr rfl (fun i _ => e i), Finset.sum_sub_distrib]
  ring

theorem projector_sign (n : ℕ) (c w : ℕ → ℝ) :
    -c 0 + ∑ i ∈ Finset.range n, w i * (-c (i + 1) - -c i) =
      -(c 0 + ∑ i ∈ Finset.range n, w i * (c (i + 1) - c i)) := by
  have e : ∀ i, w i * (-c (i + 1) - -c i) = -(w i * (c (i + 1) - c i)) := fun i => by ring
  rw [Finset.sum_congr rfl (fun i _ => e i), Finset.sum_neg_distrib]
  ring

theorem weight_unit (q : ℝ) :
    0 ≤ 1 - Real.sqrt (max (1 - q ^ 2) 0) ∧ 1 - Real.sqrt (max (1 - q ^ 2) 0) ≤ 1 := by
  have h1 : max (1 - q ^ 2) 0 ≤ 1 := max_le (by nlinarith [sq_nonneg q]) (by norm_num)
  have s1 := Real.sqrt_le_sqrt h1
  rw [Real.sqrt_one] at s1
  constructor <;> linarith [Real.sqrt_nonneg (max (1 - q ^ 2) 0)]

theorem sis_known_answer (u : ℝ) (hu : 0 < u) (hu1 : u < 1) :
    min u 1 + ((1 - Real.sqrt (1 ^ 2 - u ^ 2) + u * Real.arccos (u / 1)) -
      (u - Real.sqrt (u ^ 2 - u ^ 2) + u * Real.arccos (u / u))) =
      u * Real.arccos u + 1 - Real.sqrt (1 - u ^ 2) := by
  rw [min_eq_left hu1.le, div_one, div_self hu.ne', Real.arccos_one, sub_self, Real.sqrt_zero, one_pow]
  ring

theorem table_identity (Mb P u s : ℝ) (hu : u ≠ 0) : Mb * (P / u ^ 2) * u ^ 2 * s = Mb * P * s := by
  field_simp

theorem trilinear_weights (a b c : ℝ) (ha0 : 0 ≤ a) (ha1 : a ≤ 1) (hb0 : 0 ≤ b) (hb1 : b ≤ 1) (hc0 : 0 ≤ c)
    (hc1 : c ≤ 1) :
    (1 - a) * (1 - b) * (1 - c) + (1 - a) * (1 - b) * c + (1 - a) * b * (1 - c) + (1 - a) * b * c +
      a * (1 - b) * (1 - c) + a * (1 - b) * c + a * b * (1 - c) + a * b * c = 1 ∧
    0 ≤ (1 - a) * (1 - b) * (1 - c) ∧ 0 ≤ (1 - a) * (1 - b) * c ∧ 0 ≤ (1 - a) * b * (1 - c) ∧
    0 ≤ (1 - a) * b * c ∧ 0 ≤ a * (1 - b) * (1 - c) ∧ 0 ≤ a * (1 - b) * c ∧ 0 ≤ a * b * (1 - c) ∧
    0 ≤ a * b * c := by
  have a' : 0 ≤ 1 - a := by linarith
  have b' : 0 ≤ 1 - b := by linarith
  have c' : 0 ≤ 1 - c := by linarith
  refine ⟨by ring, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_⟩ <;> (apply mul_nonneg <;> try apply mul_nonneg) <;> assumption

theorem f25_word_rule (lo hi : ℝ) (hlh : lo ≤ hi) :
    (lo = 1 / 4 → 1 / 4 ≤ lo) ∧ ¬ (1 / 4 ≤ lo ∧ hi ≤ 1 / 10) := by
  refine ⟨fun h => le_of_eq h.symm, fun h => ?_⟩
  obtain ⟨h1, h2⟩ := h
  linarith

theorem lens_gate_exclusive (lo hi : ℝ) (hlh : lo ≤ hi) : ¬ (hi ≤ 15 / 100 ∧ 1 / 4 ≤ lo) := by
  intro h
  obtain ⟨h1, h2⟩ := h
  linarith

theorem g8_factors (q : ℝ) (hq0 : 0 ≤ q) (hq : q < 1 / 2) :
    0 < 1 - 2 * q ∧ 1 - 2 * q ≤ 1 ∧ 1 ≤ 1 + 2 * q ∧ 0 < (1 - 2 * q) ^ 2 ∧ (1 - 2 * q) ^ 2 ≤ 1 ∧
      1 ≤ (1 + 2 * q) ^ 2 := by
  have h : 0 < 1 - 2 * q := by linarith
  refine ⟨h, by linarith, by linarith, pow_pos h 2, by nlinarith, by nlinarith⟩

theorem g8_ends_monotone (P f1 f2 lim s : ℝ) (hP : 0 ≤ P) (hf : f1 ≤ f2) :
    (lim < P * f1 → lim < P * f2) ∧ (P * f2 < s → P * f1 < s) := by
  have h : P * f1 ≤ P * f2 := mul_le_mul_of_nonneg_left hf hP
  constructor
  · intro h1; linarith
  · intro h1; linarith

theorem g8_margins_canonical (q : ℝ) (hq : q ≤ 1835 / 10000) :
    383 / 100 + 2 * (147 / 100) < 216 / 10 * (1 - 2 * q) ∧ 383 / 100 + 2 * (147 / 100) < 982 / 10 * (1 - 2 * q) ∧
      121 / 100 * (1 + 2 * q) < 3 * (147 / 100) ∧ 589 / 100 < 1417 / 10 * (1 - 2 * q) ^ 2 ∧
      7 < 26 * (1 - 2 * q) ^ 2 := by
  have h1 : 633 / 1000 ≤ 1 - 2 * q := by linarith
  have h2 : (633 / 1000 : ℝ) ^ 2 ≤ (1 - 2 * q) ^ 2 := pow_le_pow_left₀ (by norm_num) h1 2
  refine ⟨by linarith, by linarith, by linarith, by nlinarith, by nlinarith⟩

theorem g8_margins_alt (q : ℝ) (hq : q ≤ 1426 / 10000) :
    383 / 100 + 2 * (147 / 100) < 186 / 10 * (1 - 2 * q) ∧ 383 / 100 + 2 * (147 / 100) < 822 / 10 * (1 - 2 * q) ∧
      107 / 100 * (1 + 2 * q) < 3 * (147 / 100) ∧ 589 / 100 < 1213 / 10 * (1 - 2 * q) ^ 2 ∧
      69 / 10 < 223 / 10 * (1 - 2 * q) ^ 2 := by
  have h1 : 7148 / 10000 ≤ 1 - 2 * q := by linarith
  have h2 : (7148 / 10000 : ℝ) ^ 2 ≤ (1 - 2 * q) ^ 2 := pow_le_pow_left₀ (by norm_num) h1 2
  refine ⟨by linarith, by linarith, by linarith, by nlinarith, by nlinarith⟩

theorem rM_shift (G Mb a0 δ : ℝ) :
    Real.sqrt (G * (Mb * (10 : ℝ) ^ δ) / a0) = (10 : ℝ) ^ (δ / 2) * Real.sqrt (G * Mb / a0) := by
  rw [show G * (Mb * (10 : ℝ) ^ δ) / a0 = (10 : ℝ) ^ δ * (G * Mb / a0) by ring,
    Real.sqrt_mul (by positivity), Real.sqrt_eq_rpow ((10 : ℝ) ^ δ), ← Real.rpow_mul (by norm_num),
    show δ * (1 / 2) = δ / 2 by ring]

end RGE1

-- kappa = 1/2 FITTED; footings never pooled; not theory closed. Adopts nothing.
