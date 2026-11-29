/-
GLR1 MUTATION TWIN (2026-11-22): GLR1.lean followed by one mutant per theorem and helper (ten in all); this file must FAIL to compile.
GLR1 algebra certificate (2026-11-22). Lane closure_2026_11_21/GLR1_held_charge_gas_loss_response (glr1_derive.py, D4 and D6).

kappa = 1/2 FITTED; not theory closed. Adopts nothing. Cold dark energy is a gravitating field component, never a particle.

Certifies only the closed forms of the static balance and of the slow-loss response that the note quotes. It certifies no
number, word or label of the lane: no shell run, no gate, no PUFF / NO VERDICT word. Newtonian, spherical, point-mass baryons,
mu_in -> 0, as in the lane.

CONTENTS (8 theorems, one definition req2, one private helper lemma: sq_lt_imp)
  G1  for M, a0, G, X > 0 and r^2 = G M X (1 + X) / a0: g^2 = gN (g + a0), gN = G M / r^2, g = G M (1 + X) / r^2   (the law)
  G2  the push balances the field: for s < 1, s / (1 - s) = y + s  iff  s^2 + s y - y = 0          (D4, units a0 = 1)
  G3  for a root s of s^2 + s y - y = 0, g = y + s solves g^2 = y (g + 1)                         (D4, row 4.1)
  G4  for y > 0, s^2 + s y - y = 0 has exactly one positive root                                    (D4, uniqueness)
  G5  r_eq^2 (f M, Q) / r_eq^2 (M, Q) = (X + f) / (f (1 + X)), X = Q / M, charge Q fixed              (D6)
  G6  for 0 < f <= 1, X > 0: that ratio is >= 1 (every shell moves out or stays)                   (D6)
  G7  for 0 < f < 1, X > 0: the ratio is > 1 (strictly out)                                        (D6)
  G8  for 0 < f <= 1 the ratio is <= 1 / f (the outer edge moves out by at most 1 / sqrt f)                       (D6, X -> oo limit)
-/
import Mathlib

open Real

namespace GLR1

private theorem sq_lt_imp {s t : ℝ} (ht : 0 ≤ t) (h : s ^ 2 < t ^ 2) : s < t := by
  by_contra hlt
  have hlt' : t ≤ s := not_lt.mp hlt
  nlinarith [mul_nonneg (sub_nonneg.mpr hlt') (by linarith : (0:ℝ) ≤ s + t)]

/-- The squared equilibrium radius of a held shell around point-mass baryons M with held charge Q inside it:
r_eq^2 = (G / a0) M X (1 + X), X = Q / M (glr1_derive.py D4). -/
noncomputable def req2 (G a0 M Q : ℝ) : ℝ := G / a0 * M * (Q / M) * (1 + Q / M)

/-- G1. At r^2 = G M X (1 + X) / a0 the field g = G M (1 + X) / r^2 obeys the law g^2 = gN (g + a0). -/
theorem G1_law_holds (G M a0 X r : ℝ) (hG : 0 < G) (hM : 0 < M) (ha : 0 < a0) (hX : 0 < X)
    (hr : r ^ 2 = G * M * X * (1 + X) / a0) :
    (G * M * (1 + X) / r ^ 2) ^ 2 = (G * M / r ^ 2) * (G * M * (1 + X) / r ^ 2 + a0) := by
  have h1 : (0:ℝ) < 1 + X := by linarith
  rw [hr]
  field_simp

/-- G2. The clock's push s / (1 - s) equals the total field y + s exactly when s^2 + s y - y = 0. -/
theorem G2_push_balance (s y : ℝ) (hs : s < 1) :
    s / (1 - s) = y + s ↔ s ^ 2 + s * y - y = 0 := by
  have h1 : (1:ℝ) - s ≠ 0 := by linarith
  rw [div_eq_iff h1]
  constructor
  · intro h
    linear_combination h
  · intro h
    linear_combination h

/-- G3. A root s gives g = y + s on the law g^2 = y (g + 1). -/
theorem G3_root_is_law (s y : ℝ) (h : s ^ 2 + s * y - y = 0) :
    (y + s) ^ 2 = y * ((y + s) + 1) := by
  linear_combination h

/-- G4. For y > 0 the balance has exactly one positive root. -/
theorem G4_unique_positive_root (y : ℝ) (hy : 0 < y) :
    ∃! s : ℝ, 0 < s ∧ s ^ 2 + s * y - y = 0 := by
  have hS : sqrt (y ^ 2 + 4 * y) ^ 2 = y ^ 2 + 4 * y := sq_sqrt (by positivity)
  have hgt : y < sqrt (y ^ 2 + 4 * y) := by
    apply sq_lt_imp (sqrt_nonneg _)
    rw [hS]
    linarith
  refine ⟨(sqrt (y ^ 2 + 4 * y) - y) / 2, ⟨by linarith, by linear_combination (1 / 4) * hS⟩, ?_⟩
  rintro t ⟨ht, hteq⟩
  have hs0 : ((sqrt (y ^ 2 + 4 * y) - y) / 2) ^ 2 + ((sqrt (y ^ 2 + 4 * y) - y) / 2) * y - y = 0 := by
    linear_combination (1 / 4) * hS
  have hprod : (t - (sqrt (y ^ 2 + 4 * y) - y) / 2) * (t + (sqrt (y ^ 2 + 4 * y) - y) / 2 + y) = 0 := by
    linear_combination hteq - hs0
  have hpos : 0 < t + (sqrt (y ^ 2 + 4 * y) - y) / 2 + y := by linarith
  have := (mul_eq_zero.mp hprod).resolve_right hpos.ne'
  linarith

/-- G5. Losing baryons M -> f M at fixed held charge Q = X M moves the shell to r'^2 / r^2 = (X + f) / (f (1 + X)). -/
theorem G5_ratio (G a0 M X f : ℝ) (hG : 0 < G) (ha : 0 < a0) (hM : 0 < M) (hX : 0 < X) (hf : 0 < f) :
    req2 G a0 (f * M) (X * M) / req2 G a0 M (X * M) = (X + f) / (f * (1 + X)) := by
  have h1 : (0:ℝ) < 1 + X := by linarith
  unfold req2
  field_simp
  ring

/-- G6. For 0 < f <= 1 the ratio is at least 1: the edge moves out (or stays, f = 1). -/
theorem G6_ratio_ge_one (X f : ℝ) (hX : 0 < X) (hf : 0 < f) (hf1 : f ≤ 1) :
    1 ≤ (X + f) / (f * (1 + X)) := by
  have hd : 0 < f * (1 + X) := mul_pos hf (by linarith)
  rw [le_div_iff₀ hd]
  nlinarith

/-- G7. For 0 < f < 1 the ratio is strictly above 1. -/
theorem G7_ratio_gt_one (X f : ℝ) (hX : 0 < X) (hf : 0 < f) (hf1 : f < 1) :
    1 < (X + f) / (f * (1 + X)) := by
  have hd : 0 < f * (1 + X) := mul_pos hf (by linarith)
  rw [lt_div_iff₀ hd]
  nlinarith

/-- G8. For f <= 1 the ratio never exceeds 1 / f (the X -> oo edge, 1 / sqrt f in radius). -/
theorem G8_ratio_le_inv_f (X f : ℝ) (hX : 0 < X) (hf : 0 < f) (hf1 : f ≤ 1) :
    (X + f) / (f * (1 + X)) ≤ 1 / f := by
  have hd : 0 < f * (1 + X) := mul_pos hf (by linarith)
  rw [div_le_div_iff₀ hd hf]
  nlinarith

/-! ## MUTANTS. Each must fail. The text above this line is GLR1.lean up to `end GLR1`, unchanged. -/

/-- MUTANT of sq_lt_imp: `) : s < t ` becomes `) : t < s `. Same proof. Must fail. -/
theorem M_sq_lt_imp {s t : ℝ} (ht : 0 ≤ t) (h : s ^ 2 < t ^ 2) : t < s := by
  by_contra hlt
  have hlt' : t ≤ s := not_lt.mp hlt
  nlinarith [mul_nonneg (sub_nonneg.mpr hlt') (by linarith : (0:ℝ) ≤ s + t)]

/-- MUTANT of G1_law_holds: `(g + a0)` becomes `(g - a0)`. Same proof. Must fail. -/
theorem M_G1_law_holds (G M a0 X r : ℝ) (hG : 0 < G) (hM : 0 < M) (ha : 0 < a0) (hX : 0 < X)
    (hr : r ^ 2 = G * M * X * (1 + X) / a0) :
    (G * M * (1 + X) / r ^ 2) ^ 2 = (G * M / r ^ 2) * (G * M * (1 + X) / r ^ 2 - a0) := by
  have h1 : (0:ℝ) < 1 + X := by linarith
  rw [hr]
  field_simp

/-- MUTANT of G2_push_balance: `s ^ 2 + s * y - y` becomes `s ^ 2 - s * y - y`. Same proof. Must fail. -/
theorem M_G2_push_balance (s y : ℝ) (hs : s < 1) :
    s / (1 - s) = y + s ↔ s ^ 2 - s * y - y = 0 := by
  have h1 : (1:ℝ) - s ≠ 0 := by linarith
  rw [div_eq_iff h1]
  constructor
  · intro h
    linear_combination h
  · intro h
    linear_combination h

/-- MUTANT of G3_root_is_law: `((y + s) + 1)` becomes `((y + s) - 1)`. Same proof. Must fail. -/
theorem M_G3_root_is_law (s y : ℝ) (h : s ^ 2 + s * y - y = 0) :
    (y + s) ^ 2 = y * ((y + s) - 1) := by
  linear_combination h

/-- MUTANT of G4_unique_positive_root: `s ^ 2 + s * y - y` becomes `s ^ 2 + s * y + y`. Same proof. Must fail. -/
theorem M_G4_unique_positive_root (y : ℝ) (hy : 0 < y) :
    ∃! s : ℝ, 0 < s ∧ s ^ 2 + s * y + y = 0 := by
  have hS : sqrt (y ^ 2 + 4 * y) ^ 2 = y ^ 2 + 4 * y := sq_sqrt (by positivity)
  have hgt : y < sqrt (y ^ 2 + 4 * y) := by
    apply sq_lt_imp (sqrt_nonneg _)
    rw [hS]
    linarith
  refine ⟨(sqrt (y ^ 2 + 4 * y) - y) / 2, ⟨by linarith, by linear_combination (1 / 4) * hS⟩, ?_⟩
  rintro t ⟨ht, hteq⟩
  have hs0 : ((sqrt (y ^ 2 + 4 * y) - y) / 2) ^ 2 + ((sqrt (y ^ 2 + 4 * y) - y) / 2) * y - y = 0 := by
    linear_combination (1 / 4) * hS
  have hprod : (t - (sqrt (y ^ 2 + 4 * y) - y) / 2) * (t + (sqrt (y ^ 2 + 4 * y) - y) / 2 + y) = 0 := by
    linear_combination hteq - hs0
  have hpos : 0 < t + (sqrt (y ^ 2 + 4 * y) - y) / 2 + y := by linarith
  have := (mul_eq_zero.mp hprod).resolve_right hpos.ne'
  linarith

/-- MUTANT of G5_ratio (ratio inverted): `(X + f) / (f * (1 + X))` becomes `(1 + X) / (X + f)`. Same proof. Must fail. -/
theorem M_G5_ratio_inverted (G a0 M X f : ℝ) (hG : 0 < G) (ha : 0 < a0) (hM : 0 < M) (hX : 0 < X) (hf : 0 < f) :
    req2 G a0 (f * M) (X * M) / req2 G a0 M (X * M) = (1 + X) / (X + f) := by
  have h1 : (0:ℝ) < 1 + X := by linarith
  unfold req2
  field_simp
  ring

/-- MUTANT of G5_ratio (M_in): `req2 G a0 (f * M)` becomes `req2 G a0 M` (the baryons before the loss). Same proof. Must fail. -/
theorem M_G5_ratio_M_in (G a0 M X f : ℝ) (hG : 0 < G) (ha : 0 < a0) (hM : 0 < M) (hX : 0 < X) (hf : 0 < f) :
    req2 G a0 M (X * M) / req2 G a0 M (X * M) = (X + f) / (f * (1 + X)) := by
  have h1 : (0:ℝ) < 1 + X := by linarith
  unfold req2
  field_simp
  ring

/-- MUTANT of G6_ratio_ge_one: `(hf1 : f ≤ 1)` becomes `(hf1 : 1 ≤ f)`. Same proof. Must fail. -/
theorem M_G6_ratio_ge_one (X f : ℝ) (hX : 0 < X) (hf : 0 < f) (hf1 : 1 ≤ f) :
    1 ≤ (X + f) / (f * (1 + X)) := by
  have hd : 0 < f * (1 + X) := mul_pos hf (by linarith)
  rw [le_div_iff₀ hd]
  nlinarith

/-- MUTANT of G7_ratio_gt_one: `(hf1 : f < 1)` becomes `(hf1 : f ≤ 1)`. Same proof. Must fail. -/
theorem M_G7_ratio_gt_one (X f : ℝ) (hX : 0 < X) (hf : 0 < f) (hf1 : f ≤ 1) :
    1 < (X + f) / (f * (1 + X)) := by
  have hd : 0 < f * (1 + X) := mul_pos hf (by linarith)
  rw [lt_div_iff₀ hd]
  nlinarith

/-- MUTANT of G8_ratio_le_inv_f: `≤ 1 / f` becomes `≤ 1`. Same proof. Must fail. -/
theorem M_G8_ratio_le_inv_f (X f : ℝ) (hX : 0 < X) (hf : 0 < f) (hf1 : f ≤ 1) :
    (X + f) / (f * (1 + X)) ≤ 1 := by
  have hd : 0 < f * (1 + X) := mul_pos hf (by linarith)
  rw [div_le_div_iff₀ hd hf]
  nlinarith

end GLR1
