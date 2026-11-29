/-
RRG1 algebra certificate (2026-11-21). Lane closure_2026_11_21/RRG1_rearrangement_budget (script rrg1_budget.py).

kappa = 1/2 FITTED; not theory closed. Adopts nothing.

Certifies only the closed forms and bookkeeping identities the lane uses. It certifies no number, word or label of
the lane: no phi, no D_k, no key-screen statistic, no REARRANGEMENT ALLOWED / NEEDS NEW CHARGE word. The reference
layout's shape m (m_nfw in the script) is left abstract: only m(x_ta / x_s) != 0 is assumed.

CONTENTS (10 theorems, two definitions halo and CR, and one private helper lemma: sq_lt_imp)
  R1  X(x) = (sqrt(1 + 4 x^2) - 1) / 2 satisfies X^2 + X = x^2                       (Xlaw, Mph; criteria section 1)
  R2  X(x) > 0 for x > 0
  R3  X is strictly increasing on x >= 0
  R4  for x, Xs > 0: X(x) = Xs iff x^2 = Xs (1 + Xs)                                      (KA2's share and radius)
  R5  the reference charge C_R(<x) = Xs m(min(x, x_ta) / x_s) / m(x_ta / x_s) reaches Xs at x_ta
  R6  and stays Xs beyond x_ta
  R7  KA5 as definitional algebra: A_ta + C_R(<x_k) = Xs, with A_ta = C_R(<x_ta) - C_R(<x_k)
  R8  for A > 0, phi = D / A has the sign of D (positive, negative, zero)
  R9  for A > 0: 0 <= phi <= 1 iff 0 <= D <= A (the REARRANGEMENT ALLOWED condition in charge terms)
  R10 key (b) = 1 / x^2 is key (a) = 1 / x squared: log10 (b) = 2 log10 (a) (so the fitted p halves)
-/
import Mathlib

open Real

namespace RRG1

private theorem sq_lt_imp {s t : ℝ} (ht : 0 ≤ t) (h : s ^ 2 < t ^ 2) : s < t := by
  by_contra hlt
  have hlt' : t ≤ s := not_lt.mp hlt
  nlinarith [mul_nonneg (sub_nonneg.mpr hlt') (by linarith : (0:ℝ) ≤ s + t)]

/-- The law's halo function (Xlaw / Mph in rrg1_budget.py). -/
noncomputable def halo (x : ℝ) : ℝ := (sqrt (1 + 4 * x ^ 2) - 1) / 2

/-- The reference cold charge, FZS1's layout as the lane writes it, with the shape m left abstract. -/
noncomputable def CR (m : ℝ → ℝ) (Xs xs xta x : ℝ) : ℝ := Xs * m (min x xta / xs) / m (xta / xs)

/-- R1. The halo quadratic. -/
theorem R1_halo_quadratic (x : ℝ) : halo x ^ 2 + halo x = x ^ 2 := by
  have hs : sqrt (1 + 4 * x ^ 2) ^ 2 = 1 + 4 * x ^ 2 := sq_sqrt (by positivity)
  unfold halo
  linear_combination (1 / 4) * hs

/-- R2. The halo is positive away from the centre. -/
theorem R2_halo_pos (x : ℝ) (hx : 0 < x) : 0 < halo x := by
  have hs : sqrt (1 + 4 * x ^ 2) ^ 2 = 1 + 4 * x ^ 2 := sq_sqrt (by positivity)
  have h1 : 1 < sqrt (1 + 4 * x ^ 2) := by
    apply sq_lt_imp (sqrt_nonneg _)
    rw [hs]
    nlinarith [mul_pos hx hx]
  unfold halo
  linarith

/-- R3. The halo grows strictly with radius. -/
theorem R3_halo_strictMonoOn : StrictMonoOn halo (Set.Ici 0) := by
  intro x hx y _ hxy
  have hx0 : (0:ℝ) ≤ x := hx
  have h : 1 + 4 * x ^ 2 < 1 + 4 * y ^ 2 := by nlinarith
  have h2 : sqrt (1 + 4 * x ^ 2) < sqrt (1 + 4 * y ^ 2) := Real.sqrt_lt_sqrt (by positivity) h
  unfold halo
  linarith

/-- R4. The radius where the law's demand reaches the share Xs. -/
theorem R4_halo_eq_iff (x Xs : ℝ) (hx : 0 < x) (hXs : 0 < Xs) :
    halo x = Xs ↔ x ^ 2 = Xs * (1 + Xs) := by
  have hq := R1_halo_quadratic x
  have hp := R2_halo_pos x hx
  constructor
  · intro h
    rw [← h]
    linarith
  · intro h
    have hprod : (halo x - Xs) * (halo x + Xs + 1) = 0 := by
      linear_combination hq + h
    have hpos : 0 < halo x + Xs + 1 := by linarith
    have := (mul_eq_zero.mp hprod).resolve_right hpos.ne'
    linarith

/-- R5. The reference charge reaches the share at the turnaround radius. -/
theorem R5_CR_at_ta (m : ℝ → ℝ) (Xs xs xta : ℝ) (hm : m (xta / xs) ≠ 0) :
    CR m Xs xs xta xta = Xs := by
  unfold CR
  rw [min_self, mul_div_assoc, div_self hm, mul_one]

/-- R6. Beyond the turnaround radius the reference charge stays at the share. -/
theorem R6_CR_flat (m : ℝ → ℝ) (Xs xs xta x : ℝ) (hm : m (xta / xs) ≠ 0) (hx : xta ≤ x) :
    CR m Xs xs xta x = Xs := by
  unfold CR
  rw [min_eq_right hx, mul_div_assoc, div_self hm, mul_one]

/-- R7. KA5: the gathered charge outside R_k and inside r_ta, plus the charge inside R_k, is the share. -/
theorem R7_ka5 (m : ℝ → ℝ) (Xs xs xta xk : ℝ) (hm : m (xta / xs) ≠ 0) :
    (CR m Xs xs xta xta - CR m Xs xs xta xk) + CR m Xs xs xta xk = Xs := by
  rw [sub_add_cancel]
  exact R5_CR_at_ta m Xs xs xta hm

/-- R8. With A > 0, phi = D / A carries the sign of D. -/
theorem R8_phi_sign (D A : ℝ) (hA : 0 < A) :
    (0 < D / A ↔ 0 < D) ∧ (D / A < 0 ↔ D < 0) ∧ (D / A = 0 ↔ D = 0) := by
  refine ⟨⟨fun h => ?_, fun h => div_pos h hA⟩, ⟨fun h => ?_, fun h => div_neg_of_neg_of_pos h hA⟩, ?_⟩
  · have := mul_pos h hA
    rwa [div_mul_cancel₀ _ hA.ne'] at this
  · have := mul_neg_of_neg_of_pos h hA
    rwa [div_mul_cancel₀ _ hA.ne'] at this
  · rw [div_eq_zero_iff]
    constructor
    · rintro (h | h)
      · exact h
      · exact absurd h hA.ne'
    · intro h
      exact Or.inl h

/-- R9. With A > 0, 0 <= phi <= 1 says the needed inflow is non-negative and no more than the gathered charge. -/
theorem R9_phi_window (D A : ℝ) (hA : 0 < A) :
    (0 ≤ D / A ∧ D / A ≤ 1) ↔ (0 ≤ D ∧ D ≤ A) := by
  rw [le_div_iff₀ hA, div_le_one hA, zero_mul]

/-- R10. Key (b) is key (a) squared, so a power-law fit in key (b) has half the exponent. -/
theorem R10_key_b_is_a_squared (x : ℝ) :
    logb 10 (1 / x ^ 2) = 2 * logb 10 (1 / x) := by
  rw [show (1:ℝ) / x ^ 2 = (1 / x) ^ 2 by ring, Real.logb_pow]
  push_cast
  ring

/-! ## MUTANTS. Each must fail. The text above this line is RRG1.lean up to `end RRG1`, unchanged. -/

/-- MUTANT of sq_lt_imp: `) : s < t ` becomes `) : t < s `. Same proof. Must fail. -/
theorem M_sq_lt_imp {s t : ℝ} (ht : 0 ≤ t) (h : s ^ 2 < t ^ 2) : t < s := by
  by_contra hlt
  have hlt' : t ≤ s := not_lt.mp hlt
  nlinarith [mul_nonneg (sub_nonneg.mpr hlt') (by linarith : (0:ℝ) ≤ s + t)]

/-- MUTANT of R1_halo_quadratic: `halo x ^ 2 + halo x = x ^ 2` becomes `halo x ^ 2 - halo x = x ^ 2`. Same proof. Must fail. -/
theorem M_R1_halo_quadratic (x : ℝ) : halo x ^ 2 - halo x = x ^ 2 := by
  have hs : sqrt (1 + 4 * x ^ 2) ^ 2 = 1 + 4 * x ^ 2 := sq_sqrt (by positivity)
  unfold halo
  linear_combination (1 / 4) * hs

/-- MUTANT of R2_halo_pos: `: 0 < halo x` becomes `: 1 < halo x`. Same proof. Must fail. -/
theorem M_R2_halo_pos (x : ℝ) (hx : 0 < x) : 1 < halo x := by
  have hs : sqrt (1 + 4 * x ^ 2) ^ 2 = 1 + 4 * x ^ 2 := sq_sqrt (by positivity)
  have h1 : 1 < sqrt (1 + 4 * x ^ 2) := by
    apply sq_lt_imp (sqrt_nonneg _)
    rw [hs]
    nlinarith [mul_pos hx hx]
  unfold halo
  linarith

/-- MUTANT of R3_halo_strictMonoOn: `StrictMonoOn` becomes `StrictAntiOn`. Same proof. Must fail. -/
theorem M_R3_halo_strictMonoOn : StrictAntiOn halo (Set.Ici 0) := by
  intro x hx y _ hxy
  have hx0 : (0:ℝ) ≤ x := hx
  have h : 1 + 4 * x ^ 2 < 1 + 4 * y ^ 2 := by nlinarith
  have h2 : sqrt (1 + 4 * x ^ 2) < sqrt (1 + 4 * y ^ 2) := Real.sqrt_lt_sqrt (by positivity) h
  unfold halo
  linarith

/-- MUTANT of R4_halo_eq_iff: `Xs * (1 + Xs)` becomes `Xs * (2 + Xs)`. Same proof. Must fail. -/
theorem M_R4_halo_eq_iff (x Xs : ℝ) (hx : 0 < x) (hXs : 0 < Xs) :
    halo x = Xs ↔ x ^ 2 = Xs * (2 + Xs) := by
  have hq := R1_halo_quadratic x
  have hp := R2_halo_pos x hx
  constructor
  · intro h
    rw [← h]
    linarith
  · intro h
    have hprod : (halo x - Xs) * (halo x + Xs + 1) = 0 := by
      linear_combination hq + h
    have hpos : 0 < halo x + Xs + 1 := by linarith
    have := (mul_eq_zero.mp hprod).resolve_right hpos.ne'
    linarith

/-- MUTANT of R5_CR_at_ta: `xta xta = Xs` becomes `xta xta = 2 * Xs`. Same proof. Must fail. -/
theorem M_R5_CR_at_ta (m : ℝ → ℝ) (Xs xs xta : ℝ) (hm : m (xta / xs) ≠ 0) :
    CR m Xs xs xta xta = 2 * Xs := by
  unfold CR
  rw [min_self, mul_div_assoc, div_self hm, mul_one]

/-- MUTANT of R6_CR_flat: `(hx : xta ≤ x)` becomes `(hx : x ≤ xta)`. Same proof. Must fail. -/
theorem M_R6_CR_flat (m : ℝ → ℝ) (Xs xs xta x : ℝ) (hm : m (xta / xs) ≠ 0) (hx : x ≤ xta) :
    CR m Xs xs xta x = Xs := by
  unfold CR
  rw [min_eq_right hx, mul_div_assoc, div_self hm, mul_one]

/-- MUTANT of R7_ka5: `+ CR m Xs xs xta xk = Xs` becomes `- CR m Xs xs xta xk = Xs`. Same proof. Must fail. -/
theorem M_R7_ka5 (m : ℝ → ℝ) (Xs xs xta xk : ℝ) (hm : m (xta / xs) ≠ 0) :
    (CR m Xs xs xta xta - CR m Xs xs xta xk) - CR m Xs xs xta xk = Xs := by
  rw [sub_add_cancel]
  exact R5_CR_at_ta m Xs xs xta hm

/-- MUTANT of R8_phi_sign: `(0 < D / A ↔ 0 < D)` becomes `(0 < D / A ↔ D < 0)`. Same proof. Must fail. -/
theorem M_R8_phi_sign (D A : ℝ) (hA : 0 < A) :
    (0 < D / A ↔ D < 0) ∧ (D / A < 0 ↔ D < 0) ∧ (D / A = 0 ↔ D = 0) := by
  refine ⟨⟨fun h => ?_, fun h => div_pos h hA⟩, ⟨fun h => ?_, fun h => div_neg_of_neg_of_pos h hA⟩, ?_⟩
  · have := mul_pos h hA
    rwa [div_mul_cancel₀ _ hA.ne'] at this
  · have := mul_neg_of_neg_of_pos h hA
    rwa [div_mul_cancel₀ _ hA.ne'] at this
  · rw [div_eq_zero_iff]
    constructor
    · rintro (h | h)
      · exact h
      · exact absurd h hA.ne'
    · intro h
      exact Or.inl h

/-- MUTANT of R9_phi_window: `(0 ≤ D ∧ D ≤ A)` becomes `(0 ≤ D ∧ D ≤ 1)`. Same proof. Must fail. -/
theorem M_R9_phi_window (D A : ℝ) (hA : 0 < A) :
    (0 ≤ D / A ∧ D / A ≤ 1) ↔ (0 ≤ D ∧ D ≤ 1) := by
  rw [le_div_iff₀ hA, div_le_one hA, zero_mul]

/-- MUTANT of R10_key_b_is_a_squared: `= 2 * logb 10 (1 / x)` becomes `= 3 * logb 10 (1 / x)`. Same proof. Must fail. -/
theorem M_R10_key_b_is_a_squared (x : ℝ) :
    logb 10 (1 / x ^ 2) = 3 * logb 10 (1 / x) := by
  rw [show (1:ℝ) / x ^ 2 = (1 / x) ^ 2 by ring, Real.logb_pow]
  push_cast
  ring

end RRG1
