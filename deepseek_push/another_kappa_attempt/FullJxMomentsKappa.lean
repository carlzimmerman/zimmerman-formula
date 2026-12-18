/-
  FULLJX_MOMENTS_KAPPA — K17 Lean measure-theoretic certification of the K9 exact J_x
  one-point moments.

  Lane `deepseek_push/another_kappa_attempt`.  Charter FROZEN_CRITERIA_K17.md (committed alone
  before this file and before any K17 script/number).

  K9's full-J_x one-point law is
      p(y) = y^2 (1 + y)^3 exp(-3 y) / Z,     y = R/a0 > 0,
  with
      Z   = ∫_0^∞ y^2 (1 + y)^3 exp(-3 y) dy = 184/243,
      I_1 = ∫_0^∞ y^3 (1 + y)^3 exp(-3 y) dy = 290/243,
      I_2 = ∫_0^∞ y^4 (1 + y)^3 exp(-3 y) dy = 1712/729,
  so m1 = <y> = I_1/Z = 145/92 and m2 = <y^2> = I_2/Z = 214/69.

  This file formalises the three integrals over Set.Ioi 0 as exact rationals using Mathlib's
  Gamma integral and the four monomial sums (three private helpers), and derives the two
  normalised moments.  It does not change any K9 number or gate word.

  Scope: mathematical evaluation of the K9 integrals.  The identification of this law with the
  frozen v3s scalar remains the K9 derivation; TVP COMPLETION kappa = 1/2 DERIVED given TVP-1,
  TVP-T and the TVP-3 reading; frozen v3s kappa = 1/2 FITTED unchanged; no v3s gate word moves;
  footings never pooled.
-/
import Mathlib.Analysis.SpecialFunctions.Gamma.Basic
import Mathlib.Analysis.SpecialFunctions.Gaussian.GaussianIntegral
import Mathlib.Tactic

open Real
open MeasureTheory

private lemma integral_monomial_exp_neg_three (n : ℕ) :
    ∫ y : ℝ in Set.Ioi 0, y ^ n * Real.exp (-3 * y) =
      (n.factorial : ℝ) / 3 ^ (n + 1) := by
  have h := Real.integral_rpow_mul_exp_neg_mul_Ioi (a := (n : ℝ) + 1) (r := 3)
    (by positivity) (by norm_num : (0 : ℝ) < 3)
  have hcongr : (fun y : ℝ => y ^ n * Real.exp (-3 * y)) =
      (fun t : ℝ => t ^ (((n : ℝ) + 1) - 1) * Real.exp (-(3 * t))) := by
    funext t
    rw [show ((n : ℝ) + 1) - 1 = (n : ℝ) by ring, Real.rpow_natCast]
    ring_nf
  rw [hcongr, h, Real.Gamma_nat_eq_factorial n]
  have hpow : (1 / 3 : ℝ) ^ ((n : ℝ) + 1) = (1 / 3 : ℝ) ^ (n + 1) := by
    rw [← Real.rpow_natCast (1 / 3 : ℝ) (n + 1)]
    congr 1
    push_cast
    ring
  rw [hpow, div_pow]
  norm_num
  ring

private lemma integrable_monomial_exp_neg_three (n : ℕ) :
    IntegrableOn (fun y : ℝ => y ^ n * Real.exp (-3 * y)) (Set.Ioi 0) := by
  have h := integrableOn_rpow_mul_exp_neg_mul_rpow (p := 1) (s := (n : ℝ)) (b := 3)
    (by have hn : (0 : ℝ) ≤ n := Nat.cast_nonneg n; linarith : (-1 : ℝ) < (n : ℝ))
    (by norm_num : (0 : ℝ) < 1) (by norm_num : (0 : ℝ) < 3)
  simpa [Real.rpow_natCast, Real.rpow_one] using h

private lemma integral_Z_raw :
    ∫ y : ℝ in Set.Ioi 0, y ^ 2 * (1 + y) ^ 3 * Real.exp (-3 * y) = (184 : ℝ) / 243 := by
  have hpoly : (fun y : ℝ => y ^ 2 * (1 + y) ^ 3 * Real.exp (-3 * y)) =
      (fun y : ℝ => y ^ 2 * Real.exp (-3 * y) + 3 * (y ^ 3 * Real.exp (-3 * y))
        + 3 * (y ^ 4 * Real.exp (-3 * y)) + y ^ 5 * Real.exp (-3 * y)) := by
    funext y
    ring
  rw [hpoly]
  have hsplit : (fun y : ℝ => y ^ 2 * Real.exp (-3 * y) + 3 * (y ^ 3 * Real.exp (-3 * y))
        + 3 * (y ^ 4 * Real.exp (-3 * y)) + y ^ 5 * Real.exp (-3 * y)) =
      fun y : ℝ => (y ^ 2 * Real.exp (-3 * y) + 3 * (y ^ 3 * Real.exp (-3 * y)))
        + (3 * (y ^ 4 * Real.exp (-3 * y)) + y ^ 5 * Real.exp (-3 * y)) := by
    funext y; ring
  rw [hsplit]
  have iA : Integrable (fun y : ℝ => y ^ 2 * Real.exp (-3 * y) + 3 * (y ^ 3 * Real.exp (-3 * y)))
      (volume.restrict (Set.Ioi 0)) :=
    (integrable_monomial_exp_neg_three 2).add ((integrable_monomial_exp_neg_three 3).const_mul 3)
  have iB : Integrable (fun y : ℝ => 3 * (y ^ 4 * Real.exp (-3 * y)) + y ^ 5 * Real.exp (-3 * y))
      (volume.restrict (Set.Ioi 0)) :=
    ((integrable_monomial_exp_neg_three 4).const_mul 3).add (integrable_monomial_exp_neg_three 5)
  let f : ℝ → ℝ := fun y => y ^ 2 * Real.exp (-3 * y) + 3 * (y ^ 3 * Real.exp (-3 * y))
  let g : ℝ → ℝ := fun y => 3 * (y ^ 4 * Real.exp (-3 * y)) + y ^ 5 * Real.exp (-3 * y)
  have hFG : (∫ y : ℝ in Set.Ioi 0, (y ^ 2 * Real.exp (-3 * y) + 3 * (y ^ 3 * Real.exp (-3 * y))
        + (3 * (y ^ 4 * Real.exp (-3 * y)) + y ^ 5 * Real.exp (-3 * y))))
      = ∫ y : ℝ in Set.Ioi 0, (f y + g y) := by rfl
  rw [hFG]
  have hInt := integral_add (f := f) (g := g) iA iB
  rw [hInt]
  have hf : f = fun y => y ^ 2 * Real.exp (-3 * y) + 3 * (y ^ 3 * Real.exp (-3 * y)) := rfl
  have hg : g = fun y => 3 * (y ^ 4 * Real.exp (-3 * y)) + y ^ 5 * Real.exp (-3 * y) := rfl
  have hf2 : (fun y : ℝ => y ^ 2 * Real.exp (-3 * y) + 3 * (y ^ 3 * Real.exp (-3 * y)))
      = fun y => (fun y => y ^ 2 * Real.exp (-3 * y)) y + (fun y => 3 * (y ^ 3 * Real.exp (-3 * y))) y := by
    funext y; rfl
  have hg2 : (fun y : ℝ => 3 * (y ^ 4 * Real.exp (-3 * y)) + y ^ 5 * Real.exp (-3 * y))
      = fun y => (fun y => 3 * (y ^ 4 * Real.exp (-3 * y))) y + (fun y => y ^ 5 * Real.exp (-3 * y)) y := by
    funext y; rfl
  dsimp [f, g]
  rw [hf2, hg2, integral_add (integrable_monomial_exp_neg_three 2) ((integrable_monomial_exp_neg_three 3).const_mul 3)]
  rw [integral_add ((integrable_monomial_exp_neg_three 4).const_mul 3) (integrable_monomial_exp_neg_three 5)]
  rw [integral_const_mul, integral_const_mul]
  rw [integral_monomial_exp_neg_three, integral_monomial_exp_neg_three,
      integral_monomial_exp_neg_three, integral_monomial_exp_neg_three]
  norm_num

private lemma integral_m1_raw :
    ∫ y : ℝ in Set.Ioi 0, y ^ 3 * (1 + y) ^ 3 * Real.exp (-3 * y) = (290 : ℝ) / 243 := by
  have hpoly : (fun y : ℝ => y ^ 3 * (1 + y) ^ 3 * Real.exp (-3 * y)) =
      (fun y : ℝ => y ^ 3 * Real.exp (-3 * y) + 3 * (y ^ 4 * Real.exp (-3 * y))
        + 3 * (y ^ 5 * Real.exp (-3 * y)) + y ^ 6 * Real.exp (-3 * y)) := by
    funext y
    ring
  rw [hpoly]
  have hsplit : (fun y : ℝ => y ^ 3 * Real.exp (-3 * y) + 3 * (y ^ 4 * Real.exp (-3 * y))
        + 3 * (y ^ 5 * Real.exp (-3 * y)) + y ^ 6 * Real.exp (-3 * y)) =
      fun y : ℝ => (y ^ 3 * Real.exp (-3 * y) + 3 * (y ^ 4 * Real.exp (-3 * y)))
        + (3 * (y ^ 5 * Real.exp (-3 * y)) + y ^ 6 * Real.exp (-3 * y)) := by
    funext y; ring
  rw [hsplit]
  have iA : Integrable (fun y : ℝ => y ^ 3 * Real.exp (-3 * y) + 3 * (y ^ 4 * Real.exp (-3 * y)))
      (volume.restrict (Set.Ioi 0)) :=
    (integrable_monomial_exp_neg_three 3).add ((integrable_monomial_exp_neg_three 4).const_mul 3)
  have iB : Integrable (fun y : ℝ => 3 * (y ^ 5 * Real.exp (-3 * y)) + y ^ 6 * Real.exp (-3 * y))
      (volume.restrict (Set.Ioi 0)) :=
    ((integrable_monomial_exp_neg_three 5).const_mul 3).add (integrable_monomial_exp_neg_three 6)
  let f : ℝ → ℝ := fun y => y ^ 3 * Real.exp (-3 * y) + 3 * (y ^ 4 * Real.exp (-3 * y))
  let g : ℝ → ℝ := fun y => 3 * (y ^ 5 * Real.exp (-3 * y)) + y ^ 6 * Real.exp (-3 * y)
  have hFG : (∫ y : ℝ in Set.Ioi 0, (y ^ 3 * Real.exp (-3 * y) + 3 * (y ^ 4 * Real.exp (-3 * y))
        + (3 * (y ^ 5 * Real.exp (-3 * y)) + y ^ 6 * Real.exp (-3 * y))))
      = ∫ y : ℝ in Set.Ioi 0, (f y + g y) := by rfl
  rw [hFG]
  have hInt := integral_add (f := f) (g := g) iA iB
  rw [hInt]
  have hf2 : (fun y : ℝ => y ^ 3 * Real.exp (-3 * y) + 3 * (y ^ 4 * Real.exp (-3 * y)))
      = fun y => (fun y => y ^ 3 * Real.exp (-3 * y)) y + (fun y => 3 * (y ^ 4 * Real.exp (-3 * y))) y := by
    funext y; rfl
  have hg2 : (fun y : ℝ => 3 * (y ^ 5 * Real.exp (-3 * y)) + y ^ 6 * Real.exp (-3 * y))
      = fun y => (fun y => 3 * (y ^ 5 * Real.exp (-3 * y))) y + (fun y => y ^ 6 * Real.exp (-3 * y)) y := by
    funext y; rfl
  dsimp [f, g]
  rw [hf2, hg2, integral_add (integrable_monomial_exp_neg_three 3) ((integrable_monomial_exp_neg_three 4).const_mul 3)]
  rw [integral_add ((integrable_monomial_exp_neg_three 5).const_mul 3) (integrable_monomial_exp_neg_three 6)]
  rw [integral_const_mul, integral_const_mul]
  rw [integral_monomial_exp_neg_three, integral_monomial_exp_neg_three,
      integral_monomial_exp_neg_three, integral_monomial_exp_neg_three]
  norm_num

private lemma integral_m2_raw :
    ∫ y : ℝ in Set.Ioi 0, y ^ 4 * (1 + y) ^ 3 * Real.exp (-3 * y) = (1712 : ℝ) / 729 := by
  have hpoly : (fun y : ℝ => y ^ 4 * (1 + y) ^ 3 * Real.exp (-3 * y)) =
      (fun y : ℝ => y ^ 4 * Real.exp (-3 * y) + 3 * (y ^ 5 * Real.exp (-3 * y))
        + 3 * (y ^ 6 * Real.exp (-3 * y)) + y ^ 7 * Real.exp (-3 * y)) := by
    funext y
    ring
  rw [hpoly]
  have hsplit : (fun y : ℝ => y ^ 4 * Real.exp (-3 * y) + 3 * (y ^ 5 * Real.exp (-3 * y))
        + 3 * (y ^ 6 * Real.exp (-3 * y)) + y ^ 7 * Real.exp (-3 * y)) =
      fun y : ℝ => (y ^ 4 * Real.exp (-3 * y) + 3 * (y ^ 5 * Real.exp (-3 * y)))
        + (3 * (y ^ 6 * Real.exp (-3 * y)) + y ^ 7 * Real.exp (-3 * y)) := by
    funext y; ring
  rw [hsplit]
  have iA : Integrable (fun y : ℝ => y ^ 4 * Real.exp (-3 * y) + 3 * (y ^ 5 * Real.exp (-3 * y)))
      (volume.restrict (Set.Ioi 0)) :=
    (integrable_monomial_exp_neg_three 4).add ((integrable_monomial_exp_neg_three 5).const_mul 3)
  have iB : Integrable (fun y : ℝ => 3 * (y ^ 6 * Real.exp (-3 * y)) + y ^ 7 * Real.exp (-3 * y))
      (volume.restrict (Set.Ioi 0)) :=
    ((integrable_monomial_exp_neg_three 6).const_mul 3).add (integrable_monomial_exp_neg_three 7)
  let f : ℝ → ℝ := fun y => y ^ 4 * Real.exp (-3 * y) + 3 * (y ^ 5 * Real.exp (-3 * y))
  let g : ℝ → ℝ := fun y => 3 * (y ^ 6 * Real.exp (-3 * y)) + y ^ 7 * Real.exp (-3 * y)
  have hFG : (∫ y : ℝ in Set.Ioi 0, (y ^ 4 * Real.exp (-3 * y) + 3 * (y ^ 5 * Real.exp (-3 * y))
        + (3 * (y ^ 6 * Real.exp (-3 * y)) + y ^ 7 * Real.exp (-3 * y))))
      = ∫ y : ℝ in Set.Ioi 0, (f y + g y) := by rfl
  rw [hFG]
  have hInt := integral_add (f := f) (g := g) iA iB
  rw [hInt]
  have hf2 : (fun y : ℝ => y ^ 4 * Real.exp (-3 * y) + 3 * (y ^ 5 * Real.exp (-3 * y)))
      = fun y => (fun y => y ^ 4 * Real.exp (-3 * y)) y + (fun y => 3 * (y ^ 5 * Real.exp (-3 * y))) y := by
    funext y; rfl
  have hg2 : (fun y : ℝ => 3 * (y ^ 6 * Real.exp (-3 * y)) + y ^ 7 * Real.exp (-3 * y))
      = fun y => (fun y => 3 * (y ^ 6 * Real.exp (-3 * y))) y + (fun y => y ^ 7 * Real.exp (-3 * y)) y := by
    funext y; rfl
  dsimp [f, g]
  rw [hf2, hg2, integral_add (integrable_monomial_exp_neg_three 4) ((integrable_monomial_exp_neg_three 5).const_mul 3)]
  rw [integral_add ((integrable_monomial_exp_neg_three 6).const_mul 3) (integrable_monomial_exp_neg_three 7)]
  rw [integral_const_mul, integral_const_mul]
  rw [integral_monomial_exp_neg_three, integral_monomial_exp_neg_three,
      integral_monomial_exp_neg_three, integral_monomial_exp_neg_three]
  norm_num



lemma full_jx_Z_eq :
    ∫ y : ℝ in Set.Ioi 0, y ^ 2 * (1 + y) ^ 3 * Real.exp (-3 * y) = (184 : ℝ) / 243 :=
  integral_Z_raw

lemma full_jx_m1_raw_eq :
    ∫ y : ℝ in Set.Ioi 0, y ^ 3 * (1 + y) ^ 3 * Real.exp (-3 * y) = (290 : ℝ) / 243 :=
  integral_m1_raw

lemma full_jx_m2_raw_eq :
    ∫ y : ℝ in Set.Ioi 0, y ^ 4 * (1 + y) ^ 3 * Real.exp (-3 * y) = (1712 : ℝ) / 729 :=
  integral_m2_raw

lemma full_jx_m1_eq :
    (∫ y : ℝ in Set.Ioi 0, y ^ 3 * (1 + y) ^ 3 * Real.exp (-3 * y)) /
      (∫ y : ℝ in Set.Ioi 0, y ^ 2 * (1 + y) ^ 3 * Real.exp (-3 * y)) = (145 : ℝ) / 92 := by
  rw [full_jx_m1_raw_eq, full_jx_Z_eq]
  norm_num

lemma full_jx_m2_eq :
    (∫ y : ℝ in Set.Ioi 0, y ^ 4 * (1 + y) ^ 3 * Real.exp (-3 * y)) /
      (∫ y : ℝ in Set.Ioi 0, y ^ 2 * (1 + y) ^ 3 * Real.exp (-3 * y)) = (214 : ℝ) / 69 := by
  rw [full_jx_m2_raw_eq, full_jx_Z_eq]
  norm_num

#print axioms full_jx_Z_eq
#print axioms full_jx_m1_raw_eq
#print axioms full_jx_m2_raw_eq
#print axioms full_jx_m1_eq
#print axioms full_jx_m2_eq
