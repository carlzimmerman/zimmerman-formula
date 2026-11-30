/-
RGE1 MUTATE twin: the statements of RGE1.lean, each with one false change (a sign, a factor, a constant or an
inequality direction) and the same proof script. Every theorem is false and must fail (expected: exit 1, an error
inside every theorem). TEST lane; adopts nothing. The change in each:

  d_zero_inside_mut       : constant: D = X in place of 0.
  junction_total_cont_mut : constant: the total at turnaround X + C_in.
  beyond_ta_constant_mut  : constant: C_R(x) in place of C_R(x_ta) beyond r_ta.
  projector_linear_mut    : sign: c1_0 + c2_0 in the first term.
  projector_sign_mut      : sign: P[-C] = +P[C].
  weight_unit_mut         : constant: upper bound 1/2.
  sis_known_answer_mut    : sign: + sqrt(1 - u^2).
  table_identity_mut      : factor: an extra u.
  trilinear_weights_mut   : constant: weights sum to 2.
  f25_word_rule_mut       : inequality: strict, so the tie would not break the ceiling.
  lens_gate_exclusive_mut : constant: HOLDS line 0.30 in place of 0.15.
  g8_factors_mut          : inequality direction reversed for (1 - 2q)^2.
  g8_ends_monotone_mut    : direction: NO POWER carried from the lower factor to the upper one.
  g8_margins_canonical_mut: constant: EXR2 limit 11 in place of 7.0.
  g8_margins_alt_mut      : constant: EXR2 limit 12 in place of 6.9.
  rM_shift_mut            : constant: exponent delta/3.

kappa = 1/2 FITTED; footings never pooled; not theory closed. Adopts nothing.
-/
import Mathlib

namespace RGE1_MUTATE

theorem d_zero_inside_mut (X x M3 : ℝ) (hX : 0 ≤ X) (hx : 0 ≤ x) (hxt : x ≤ Real.sqrt (X * (X + 1)))
    (hM3 : M3 = min (Real.sqrt (1 / 4 + x ^ 2) - 1 / 2) X) : M3 - (Real.sqrt (1 / 4 + x ^ 2) - 1 / 2) = X := by
  have hp : 0 ≤ X * (X + 1) := by positivity
  have h2 : x ^ 2 ≤ X * (X + 1) := by
    have := pow_le_pow_left₀ hx hxt 2
    rwa [Real.sq_sqrt hp] at this
  have h3 : Real.sqrt (1 / 4 + x ^ 2) ≤ X + 1 / 2 := by
    rw [Real.sqrt_le_left (by linarith)]
    nlinarith
  rw [hM3, min_eq_left (by linarith)]
  ring

theorem junction_total_cont_mut (X Cin CRs CRta : ℝ) (h : X - CRs ≠ 0) (hta : CRta = X) :
    Cin + (X - Cin) / (X - CRs) * (CRs - CRs) = Cin ∧ Cin + (X - Cin) / (X - CRs) * (CRta - CRs) = X + Cin := by
  constructor
  · ring
  · rw [hta, div_mul_cancel₀ _ h]; ring

theorem beyond_ta_constant_mut (CR : ℝ → ℝ) (Cin t CRs x xta : ℝ) (h : xta ≤ x) :
    Cin + t * (CR (min x xta) - CRs) = Cin + t * (CR x - CRs) := by
  rw [min_eq_right h]

theorem projector_linear_mut (n : ℕ) (c1 c2 w : ℕ → ℝ) :
    (c1 0 + c2 0) + ∑ i ∈ Finset.range n, w i * ((c1 (i + 1) - c2 (i + 1)) - (c1 i - c2 i)) =
      (c1 0 + ∑ i ∈ Finset.range n, w i * (c1 (i + 1) - c1 i)) -
        (c2 0 + ∑ i ∈ Finset.range n, w i * (c2 (i + 1) - c2 i)) := by
  have e : ∀ i, w i * ((c1 (i + 1) - c2 (i + 1)) - (c1 i - c2 i)) =
      w i * (c1 (i + 1) - c1 i) - w i * (c2 (i + 1) - c2 i) := fun i => by ring
  rw [Finset.sum_congr rfl (fun i _ => e i), Finset.sum_sub_distrib]
  ring

theorem projector_sign_mut (n : ℕ) (c w : ℕ → ℝ) :
    -c 0 + ∑ i ∈ Finset.range n, w i * (-c (i + 1) - -c i) =
      (c 0 + ∑ i ∈ Finset.range n, w i * (c (i + 1) - c i)) := by
  have e : ∀ i, w i * (-c (i + 1) - -c i) = -(w i * (c (i + 1) - c i)) := fun i => by ring
  rw [Finset.sum_congr rfl (fun i _ => e i), Finset.sum_neg_distrib]
  ring

theorem weight_unit_mut (q : ℝ) :
    0 ≤ 1 - Real.sqrt (max (1 - q ^ 2) 0) ∧ 1 - Real.sqrt (max (1 - q ^ 2) 0) ≤ 1 / 2 := by
  have h1 : max (1 - q ^ 2) 0 ≤ 1 := max_le (by nlinarith [sq_nonneg q]) (by norm_num)
  have s1 := Real.sqrt_le_sqrt h1
  rw [Real.sqrt_one] at s1
  constructor <;> linarith [Real.sqrt_nonneg (max (1 - q ^ 2) 0)]

theorem sis_known_answer_mut (u : ℝ) (hu : 0 < u) (hu1 : u < 1) :
    min u 1 + ((1 - Real.sqrt (1 ^ 2 - u ^ 2) + u * Real.arccos (u / 1)) -
      (u - Real.sqrt (u ^ 2 - u ^ 2) + u * Real.arccos (u / u))) =
      u * Real.arccos u + 1 + Real.sqrt (1 - u ^ 2) := by
  rw [min_eq_left hu1.le, div_one, div_self hu.ne', Real.arccos_one, sub_self, Real.sqrt_zero, one_pow]
  ring

theorem table_identity_mut (Mb P u s : ℝ) (hu : u ≠ 0) : Mb * (P / u ^ 2) * u ^ 2 * s = Mb * P * s * u := by
  field_simp

theorem trilinear_weights_mut (a b c : ℝ) (ha0 : 0 ≤ a) (ha1 : a ≤ 1) (hb0 : 0 ≤ b) (hb1 : b ≤ 1) (hc0 : 0 ≤ c)
    (hc1 : c ≤ 1) :
    (1 - a) * (1 - b) * (1 - c) + (1 - a) * (1 - b) * c + (1 - a) * b * (1 - c) + (1 - a) * b * c +
      a * (1 - b) * (1 - c) + a * (1 - b) * c + a * b * (1 - c) + a * b * c = 2 ∧
    0 ≤ (1 - a) * (1 - b) * (1 - c) ∧ 0 ≤ (1 - a) * (1 - b) * c ∧ 0 ≤ (1 - a) * b * (1 - c) ∧
    0 ≤ (1 - a) * b * c ∧ 0 ≤ a * (1 - b) * (1 - c) ∧ 0 ≤ a * (1 - b) * c ∧ 0 ≤ a * b * (1 - c) ∧
    0 ≤ a * b * c := by
  have a' : 0 ≤ 1 - a := by linarith
  have b' : 0 ≤ 1 - b := by linarith
  have c' : 0 ≤ 1 - c := by linarith
  refine ⟨by ring, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_⟩ <;> (apply mul_nonneg <;> try apply mul_nonneg) <;> assumption

theorem f25_word_rule_mut (lo hi : ℝ) (hlh : lo ≤ hi) :
    (lo = 1 / 4 → 1 / 4 < lo) ∧ ¬ (1 / 4 ≤ lo ∧ hi ≤ 1 / 10) := by
  refine ⟨fun h => le_of_eq h.symm, fun h => ?_⟩
  obtain ⟨h1, h2⟩ := h
  linarith

theorem lens_gate_exclusive_mut (lo hi : ℝ) (hlh : lo ≤ hi) : ¬ (hi ≤ 3 / 10 ∧ 1 / 4 ≤ lo) := by
  intro h
  obtain ⟨h1, h2⟩ := h
  linarith

theorem g8_factors_mut (q : ℝ) (hq0 : 0 ≤ q) (hq : q < 1 / 2) :
    0 < 1 - 2 * q ∧ 1 - 2 * q ≤ 1 ∧ 1 ≤ 1 + 2 * q ∧ 0 < (1 - 2 * q) ^ 2 ∧ 1 ≤ (1 - 2 * q) ^ 2 ∧
      1 ≤ (1 + 2 * q) ^ 2 := by
  have h : 0 < 1 - 2 * q := by linarith
  refine ⟨h, by linarith, by linarith, pow_pos h 2, by nlinarith, by nlinarith⟩

theorem g8_ends_monotone_mut (P f1 f2 lim s : ℝ) (hP : 0 ≤ P) (hf : f1 ≤ f2) :
    (lim < P * f1 → lim < P * f2) ∧ (P * f1 < s → P * f2 < s) := by
  have h : P * f1 ≤ P * f2 := mul_le_mul_of_nonneg_left hf hP
  constructor
  · intro h1; linarith
  · intro h1; linarith

theorem g8_margins_canonical_mut (q : ℝ) (hq : q ≤ 1835 / 10000) :
    383 / 100 + 2 * (147 / 100) < 216 / 10 * (1 - 2 * q) ∧ 383 / 100 + 2 * (147 / 100) < 982 / 10 * (1 - 2 * q) ∧
      121 / 100 * (1 + 2 * q) < 3 * (147 / 100) ∧ 589 / 100 < 1417 / 10 * (1 - 2 * q) ^ 2 ∧
      11 < 26 * (1 - 2 * q) ^ 2 := by
  have h1 : 633 / 1000 ≤ 1 - 2 * q := by linarith
  have h2 : (633 / 1000 : ℝ) ^ 2 ≤ (1 - 2 * q) ^ 2 := pow_le_pow_left₀ (by norm_num) h1 2
  refine ⟨by linarith, by linarith, by linarith, by nlinarith, by nlinarith⟩

theorem g8_margins_alt_mut (q : ℝ) (hq : q ≤ 1426 / 10000) :
    383 / 100 + 2 * (147 / 100) < 186 / 10 * (1 - 2 * q) ∧ 383 / 100 + 2 * (147 / 100) < 822 / 10 * (1 - 2 * q) ∧
      107 / 100 * (1 + 2 * q) < 3 * (147 / 100) ∧ 589 / 100 < 1213 / 10 * (1 - 2 * q) ^ 2 ∧
      12 < 223 / 10 * (1 - 2 * q) ^ 2 := by
  have h1 : 7148 / 10000 ≤ 1 - 2 * q := by linarith
  have h2 : (7148 / 10000 : ℝ) ^ 2 ≤ (1 - 2 * q) ^ 2 := pow_le_pow_left₀ (by norm_num) h1 2
  refine ⟨by linarith, by linarith, by linarith, by nlinarith, by nlinarith⟩

theorem rM_shift_mut (G Mb a0 δ : ℝ) :
    Real.sqrt (G * (Mb * (10 : ℝ) ^ δ) / a0) = (10 : ℝ) ^ (δ / 3) * Real.sqrt (G * Mb / a0) := by
  rw [show G * (Mb * (10 : ℝ) ^ δ) / a0 = (10 : ℝ) ^ δ * (G * Mb / a0) by ring,
    Real.sqrt_mul (by positivity), Real.sqrt_eq_rpow ((10 : ℝ) ^ δ), ← Real.rpow_mul (by norm_num),
    show δ * (1 / 2) = δ / 2 by ring]

end RGE1_MUTATE

-- kappa = 1/2 FITTED; footings never pooled; not theory closed. Adopts nothing.
