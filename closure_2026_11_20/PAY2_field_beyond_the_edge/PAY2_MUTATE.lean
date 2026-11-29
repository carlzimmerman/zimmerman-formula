/-
PAY2 certificate (2026-11-20). Lane closure_2026_11_20/PAY2_field_beyond_the_edge.

kappa = 1/2 FITTED; not theory closed. Adopts nothing.

Certifies the pointwise inequality behind "the Gauss field is the minimum of the support energy at fixed charge".
It does not certify the integral step (a radial gradient integrates to zero against a divergence-free field) nor
any number of the lane. f(w) = - w - log(1 - w) is the support energy density (times 4 pi, units of a0^2 / K);
its derivative is w / (1 - w).

CONTENTS (4 theorems)
  T1 tangent line: f(n) >= f(p) + p / (1 - p) * (n - p) for 0 <= p < 1, n < 1
  T2 strict: the same with > when n != p
  T3 the vector step: n = sqrt((a + br)^2 + bt^2) >= a + br, so f(n) >= f(a) + a / (1 - a) * br
  T4 equality forces no perturbation: f(n) = f(a) + a / (1 - a) * br with n as in T3 only if br = 0 and bt = 0
-/
import Mathlib

open Real

namespace PAY2

/-- T1. The support energy lies above its tangent line. -/
theorem T1_tangent (p n : ℝ) (_hp0 : 0 ≤ p) (hp1 : p < 1) (hn : n < 1) :
    -p - log (1 - p) + p / (1 - p) * (n - p) ≤ -n - log (1 - n) := by
  have hq : 0 < 1 - p := by linarith
  have hr : 0 < 1 - n := by linarith
  have ht : 0 < (1 - n) / (1 - p) := div_pos hr hq
  have hl := Real.log_le_sub_one_of_pos ht
  rw [Real.log_div hr.ne' hq.ne'] at hl
  have e : p / (1 - p) * (n - p) = (n - p) / (1 - p) - (n - p) := by
    field_simp
    ring
  have e2 : (1 - n) / (1 - p) - 1 = -((n - p) / (1 - p)) := by
    field_simp
    ring
  rw [e2] at hl
  rw [e]
  linarith

/-- T2. Strictly above, away from the touching point. -/
theorem T2_tangent_strict (p n : ℝ) (_hp0 : 0 ≤ p) (hp1 : p < 1) (hn : n < 1) (hne : n ≠ p) :
    -p - log (1 - p) + p / (1 - p) * (n - p) < -n - log (1 - n) := by
  have hq : 0 < 1 - p := by linarith
  have hr : 0 < 1 - n := by linarith
  have ht : 0 < (1 - n) / (1 - p) := div_pos hr hq
  have ht1 : (1 - n) / (1 - p) ≠ 1 := by
    intro h
    rw [div_eq_one_iff_eq hq.ne'] at h
    exact hne (by linarith)
  have hl := Real.log_lt_sub_one_of_pos ht ht1
  rw [Real.log_div hr.ne' hq.ne'] at hl
  have e : p / (1 - p) * (n - p) = (n - p) / (1 - p) - (n - p) := by
    field_simp
    ring
  have e2 : (1 - n) / (1 - p) - 1 = -((n - p) / (1 - p)) := by
    field_simp
    ring
  rw [e2] at hl
  rw [e]
  linarith

/-- T3. With P = (a + br, bt) (radial and transverse parts, a = |P_G|): f(|P|) >= f(a) + f'(a) br. -/
theorem T3_vector_step (a br bt : ℝ) (ha0 : 0 ≤ a) (ha1 : a < 1)
    (hn : sqrt ((a + br) ^ 2 + bt ^ 2) < 1) :
    -a - log (1 - a) + a / (1 - a) * br
      ≤ -sqrt ((a + br) ^ 2 + bt ^ 2) - log (1 - sqrt ((a + br) ^ 2 + bt ^ 2)) := by
  set n := sqrt ((a + br) ^ 2 + bt ^ 2) with hndef
  have hge : a + br ≤ n := by
    have h1 : a + br ≤ |a + br| := le_abs_self _
    have h2 : |a + br| = sqrt ((a + br) ^ 2) := (sqrt_sq_eq_abs _).symm
    have h3 : sqrt ((a + br) ^ 2) ≤ n := sqrt_le_sqrt (by nlinarith [sq_nonneg bt])
    linarith
  have hd : 0 ≤ a / (1 - a) := div_nonneg ha0 (by linarith)
  have ht := T1_tangent a n ha0 ha1 hn
  nlinarith [mul_le_mul_of_nonneg_left (by linarith : br ≤ n - a) hd]

/-- T4. Equality in T3 needs br = 0 and bt = 0 when a > 0: the Gauss field is the unique pointwise touching. -/
theorem T4_equality (a br bt : ℝ) (ha0 : 0 < a) (ha1 : a < 1)
    (hn : sqrt ((a + br) ^ 2 + bt ^ 2) < 1)
    (heq : -a - log (1 - a) + a / (1 - a) * br
      = -sqrt ((a + br) ^ 2 + bt ^ 2) - log (1 - sqrt ((a + br) ^ 2 + bt ^ 2))) :
    br = 0 ∧ bt = 0 := by
  set n := sqrt ((a + br) ^ 2 + bt ^ 2) with hndef
  have hn0 : 0 ≤ n := sqrt_nonneg _
  have hge : a + br ≤ n := by
    have h1 : a + br ≤ |a + br| := le_abs_self _
    have h2 : |a + br| = sqrt ((a + br) ^ 2) := (sqrt_sq_eq_abs _).symm
    have h3 : sqrt ((a + br) ^ 2) ≤ n := sqrt_le_sqrt (by nlinarith [sq_nonneg bt])
    linarith
  have hd : 0 < a / (1 - a) := div_pos ha0 (by linarith)
  have hnp : n = a := by
    by_contra hne
    have ht := T2_tangent_strict a n ha0.le ha1 hn hne
    nlinarith [mul_le_mul_of_nonneg_left (by linarith : br ≤ n - a) hd.le]
  have hbr : br = n - a := by
    by_contra hb
    have hlt : br < n - a := lt_of_le_of_ne (by linarith) hb
    have := T1_tangent a n ha0.le ha1 hn
    nlinarith [mul_lt_mul_of_pos_left hlt hd]
  have hbr0 : br = 0 := by rw [hbr, hnp]; ring
  have hsq : n ^ 2 = (a + br) ^ 2 + bt ^ 2 := sq_sqrt (by positivity)
  refine ⟨hbr0, ?_⟩
  rw [hnp, hbr0] at hsq
  nlinarith [sq_nonneg bt]

/-! ## MUTANTS. Each must fail. The text above this line is PAY2.lean, unchanged. -/

/-- MUTANT of T1_tangent: `+ p / (1 - p) * (n - p) ≤` becomes `+ 2 * p / (1 - p) * (n - p) ≤`. Same proof. Must fail. -/
theorem M_T1_tangent (p n : ℝ) (_hp0 : 0 ≤ p) (hp1 : p < 1) (hn : n < 1) :
    -p - log (1 - p) + 2 * p / (1 - p) * (n - p) ≤ -n - log (1 - n) := by
  have hq : 0 < 1 - p := by linarith
  have hr : 0 < 1 - n := by linarith
  have ht : 0 < (1 - n) / (1 - p) := div_pos hr hq
  have hl := Real.log_le_sub_one_of_pos ht
  rw [Real.log_div hr.ne' hq.ne'] at hl
  have e : p / (1 - p) * (n - p) = (n - p) / (1 - p) - (n - p) := by
    field_simp
    ring
  have e2 : (1 - n) / (1 - p) - 1 = -((n - p) / (1 - p)) := by
    field_simp
    ring
  rw [e2] at hl
  rw [e]
  linarith

/-- MUTANT of T2_tangent_strict: `(hne : n ≠ p) :     -p - log (1 - p) + p / (1 - p) * (n - p) <` becomes `(hne : n ≠ p) :     -p - log (1 - p) + p / (1 - p) * (n - p) + 1 <`. Same proof. Must fail. -/
theorem M_T2_tangent_strict (p n : ℝ) (_hp0 : 0 ≤ p) (hp1 : p < 1) (hn : n < 1) (hne : n ≠ p) :
    -p - log (1 - p) + p / (1 - p) * (n - p) + 1 < -n - log (1 - n) := by
  have hq : 0 < 1 - p := by linarith
  have hr : 0 < 1 - n := by linarith
  have ht : 0 < (1 - n) / (1 - p) := div_pos hr hq
  have ht1 : (1 - n) / (1 - p) ≠ 1 := by
    intro h
    rw [div_eq_one_iff_eq hq.ne'] at h
    exact hne (by linarith)
  have hl := Real.log_lt_sub_one_of_pos ht ht1
  rw [Real.log_div hr.ne' hq.ne'] at hl
  have e : p / (1 - p) * (n - p) = (n - p) / (1 - p) - (n - p) := by
    field_simp
    ring
  have e2 : (1 - n) / (1 - p) - 1 = -((n - p) / (1 - p)) := by
    field_simp
    ring
  rw [e2] at hl
  rw [e]
  linarith

/-- MUTANT of T3_vector_step: `+ a / (1 - a) * br       ≤` becomes `+ a / (1 - a) * (br + bt)       ≤`. Same proof. Must fail. -/
theorem M_T3_vector_step (a br bt : ℝ) (ha0 : 0 ≤ a) (ha1 : a < 1)
    (hn : sqrt ((a + br) ^ 2 + bt ^ 2) < 1) :
    -a - log (1 - a) + a / (1 - a) * (br + bt)
      ≤ -sqrt ((a + br) ^ 2 + bt ^ 2) - log (1 - sqrt ((a + br) ^ 2 + bt ^ 2)) := by
  set n := sqrt ((a + br) ^ 2 + bt ^ 2) with hndef
  have hge : a + br ≤ n := by
    have h1 : a + br ≤ |a + br| := le_abs_self _
    have h2 : |a + br| = sqrt ((a + br) ^ 2) := (sqrt_sq_eq_abs _).symm
    have h3 : sqrt ((a + br) ^ 2) ≤ n := sqrt_le_sqrt (by nlinarith [sq_nonneg bt])
    linarith
  have hd : 0 ≤ a / (1 - a) := div_nonneg ha0 (by linarith)
  have ht := T1_tangent a n ha0 ha1 hn
  nlinarith [mul_le_mul_of_nonneg_left (by linarith : br ≤ n - a) hd]

/-- MUTANT of T4_equality: `br = 0 ∧ bt = 0` becomes `br = 0 ∧ bt = 1`. Same proof. Must fail. -/
theorem M_T4_equality (a br bt : ℝ) (ha0 : 0 < a) (ha1 : a < 1)
    (hn : sqrt ((a + br) ^ 2 + bt ^ 2) < 1)
    (heq : -a - log (1 - a) + a / (1 - a) * br
      = -sqrt ((a + br) ^ 2 + bt ^ 2) - log (1 - sqrt ((a + br) ^ 2 + bt ^ 2))) :
    br = 0 ∧ bt = 1 := by
  set n := sqrt ((a + br) ^ 2 + bt ^ 2) with hndef
  have hn0 : 0 ≤ n := sqrt_nonneg _
  have hge : a + br ≤ n := by
    have h1 : a + br ≤ |a + br| := le_abs_self _
    have h2 : |a + br| = sqrt ((a + br) ^ 2) := (sqrt_sq_eq_abs _).symm
    have h3 : sqrt ((a + br) ^ 2) ≤ n := sqrt_le_sqrt (by nlinarith [sq_nonneg bt])
    linarith
  have hd : 0 < a / (1 - a) := div_pos ha0 (by linarith)
  have hnp : n = a := by
    by_contra hne
    have ht := T2_tangent_strict a n ha0.le ha1 hn hne
    nlinarith [mul_le_mul_of_nonneg_left (by linarith : br ≤ n - a) hd.le]
  have hbr : br = n - a := by
    by_contra hb
    have hlt : br < n - a := lt_of_le_of_ne (by linarith) hb
    have := T1_tangent a n ha0.le ha1 hn
    nlinarith [mul_lt_mul_of_pos_left hlt hd]
  have hbr0 : br = 0 := by rw [hbr, hnp]; ring
  have hsq : n ^ 2 = (a + br) ^ 2 + bt ^ 2 := sq_sqrt (by positivity)
  refine ⟨hbr0, ?_⟩
  rw [hnp, hbr0] at hsq
  nlinarith [sq_nonneg bt]

end PAY2
