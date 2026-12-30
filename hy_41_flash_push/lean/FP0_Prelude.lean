-- FP0_Prelude.lean : shared notation and standard-axiom check for the certified chain.
-- Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 FITTED;
-- footings never pooled. All postulates are named in FP1_Principles.lean.

import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Tactic

namespace FirstPrinciples

/-- The positive root of `x^2 + b*x = a*b` for `a > 0`, `b >= 0`.
    This is the calm charge's own pull `g_c` solving the stationarity of the
    cubic free energy (see FP2_StaticLaw). -/
noncomputable def calmPull (a b : ℝ) : ℝ :=
  (Real.sqrt (b ^ 2 + 4 * a * b) - b) / 2

/-- The total pull `g = g_N + g_c`. -/
noncomputable def totalPull (a b : ℝ) : ℝ :=
  (Real.sqrt (b ^ 2 + 4 * a * b) + b) / 2

lemma calmPull_nonneg {a b : ℝ} (ha : 0 < a) (hb : 0 ≤ b) : 0 ≤ calmPull a b := by
  unfold calmPull
  have hrad : b ^ 2 ≤ b ^ 2 + 4 * a * b := by nlinarith
  have hsqrt : b ≤ Real.sqrt (b ^ 2 + 4 * a * b) :=
    (Real.le_sqrt hb (by nlinarith)).2 hrad
  linarith

lemma totalPull_pos {a b : ℝ} (ha : 0 < a) (hb : 0 < b) : 0 < totalPull a b := by
  unfold totalPull
  have hsq : 0 < Real.sqrt (b ^ 2 + 4 * a * b) := Real.sqrt_pos.2 (by nlinarith)
  linarith

lemma calmPull_sq_add (a b : ℝ) (ha : 0 < a) (hb : 0 ≤ b) :
    calmPull a b ^ 2 + b * calmPull a b = a * b := by
  unfold calmPull
  set R := Real.sqrt (b ^ 2 + 4 * a * b)
  have hR2 : R ^ 2 = b ^ 2 + 4 * a * b := by
    exact Real.sq_sqrt (by nlinarith)
  nlinarith

lemma totalPull_eq_sum (a b : ℝ) : totalPull a b = b + calmPull a b := by
  unfold totalPull calmPull
  ring

end FirstPrinciples

#print axioms FirstPrinciples.calmPull_nonneg
#print axioms FirstPrinciples.calmPull_sq_add
#print axioms FirstPrinciples.totalPull_eq_sum
