/-
PUZZLE_MUTATE.lean -- the mutant twin of PUZZLE.lean.

One expectation is flipped: the single-crossing lemma is asserted with the
conclusion reversed (`bp x2 < bp x3` where the clean file proves `bp x2 > bp x3`).
The proof is the clean proof, so it cannot close the flipped goal: Lean must
report an error and exit 1.  A mutant that compiles would mean the clean
certificate does not bite.

Compile: lake env lean PUZZLE_MUTATE.lean   (expected: exit 1, error)
-/
import Mathlib

noncomputable section

noncomputable def bp (a b x : ℝ) : ℝ := (x / (a + x)) * (b / (b + x))

noncomputable def bandpass (q1 q2 : ℝ) (n : ℕ) (q : ℝ) : ℝ :=
  (q ^ n / (q1 ^ n + q ^ n)) * (q2 ^ n / (q2 ^ n + q ^ n))

lemma bp_diff (a b x1 x2 : ℝ) (ha : 0 < a) (hb : 0 < b) (hx1 : 0 < x1) (hx2 : 0 < x2) :
    bp a b x2 - bp a b x1
      = b * (x2 - x1) * (a * b - x1 * x2) / ((a + x1) * (a + x2) * (b + x1) * (b + x2)) := by
  unfold bp
  field_simp
  ring

/-- MUTANT: the conclusion is reversed.  This is false. -/
lemma mutant_single_crossing (a b x1 x2 x3 : ℝ) (ha : 0 < a) (hb : 0 < b)
    (hx1 : 0 < x1) (hx2 : 0 < x2) (hx3 : 0 < x3)
    (h12 : x1 < x2) (h23 : x2 < x3) (hS : bp a b x1 > bp a b x2) :
    bp a b x2 < bp a b x3 := by
  have hden1 : 0 < (a + x1) * (a + x2) * (b + x1) * (b + x2) := by positivity
  have hdiff1 : bp a b x2 - bp a b x1 < 0 := by linarith
  rw [bp_diff a b x1 x2 ha hb hx1 hx2] at hdiff1
  have hnum1 : b * (x2 - x1) * (a * b - x1 * x2) < 0 := by
    by_contra h
    have hle : 0 ≤ b * (x2 - x1) * (a * b - x1 * x2) := le_of_not_gt h
    have hnn : 0 ≤ b * (x2 - x1) * (a * b - x1 * x2) /
        ((a + x1) * (a + x2) * (b + x1) * (b + x2)) :=
      div_nonneg hle (le_of_lt hden1)
    linarith
  have hbpos : 0 < b := hb
  have hdx : 0 < x2 - x1 := by linarith
  have hprod : 0 < b * (x2 - x1) := mul_pos hbpos hdx
  have hcross : a * b - x1 * x2 < 0 := by
    by_contra h
    have hle : 0 ≤ a * b - x1 * x2 := le_of_not_gt h
    have hz : 0 ≤ b * (x2 - x1) * (a * b - x1 * x2) := mul_nonneg (le_of_lt hprod) hle
    linarith
  have hab : a * b < x1 * x2 := by linarith
  have hx1x2_lt : x1 * x2 < x2 * x3 := by
    have h1 : x1 * x2 < x1 * x3 := mul_lt_mul_of_pos_left h23 hx1
    have h2 : x1 * x3 < x2 * x3 := mul_lt_mul_of_pos_right h12 hx3
    linarith
  have hcross2 : a * b - x2 * x3 < 0 := by linarith
  have hden2 : 0 < (a + x2) * (a + x3) * (b + x2) * (b + x3) := by positivity
  have hnum2 : b * (x3 - x2) * (a * b - x2 * x3) < 0 := by
    have h1 : 0 < b * (x3 - x2) := mul_pos hb (by linarith)
    exact mul_neg_of_pos_of_neg h1 hcross2
  have hdiff2 : bp a b x3 - bp a b x2 < 0 := by
    rw [bp_diff a b x2 x3 ha hb hx2 hx3]
    exact div_neg_of_neg_of_pos hnum2 hden2
  -- the clean proof closes `bp x2 > bp x3` here; the flipped goal does not follow
  linarith

/-- A second mutant reading: the 105 sits outside the parent's (0.16, 4, 8) window.
    False: the committed q(105) = 1.728 is inside it, S = 0.9988. -/
example : bandpass (16 / 100) 4 8 (1728 / 1000) < 1 / 100 := by
  norm_num [bandpass]

end
