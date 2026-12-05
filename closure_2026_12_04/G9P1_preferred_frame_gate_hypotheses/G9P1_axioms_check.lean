/-
G9P1 (closure_2026_12_04/G9P1_preferred_frame_gate_hypotheses): the final algebraic comparisons of gate G9.
Inputs: the direct derivation's read-off (g9p1_direct.out: a = -4, b = 1, gamma = 1 for form B moving at v != 0,
beta = 0, linear order, stationary) and the published bounds as web-read (WEB_LOOKUP.md, PROVISIONAL):
alpha-hat1 = -0.4 (+3.7 / -3.1) e-5 (95 %), LLR alpha1 = (-0.7 +- 1.8) e-4 (95 %), |alpha2| < 2.4e-7 (and 4.8e-7
under the Nordtvedt-normalisation reading), |alpha-hat2| < 1.6e-9 (95 %). The values are a0-free; the canonical and
alt theorems carry the same numbers and are kept separate (footings never pooled).
A theorem here certifies the arithmetic under its stated inputs; it certifies nothing about the inputs themselves.
kappa = 1/2 and 5.41 FITTED. Adopts nothing.
-/
import Mathlib

/-- PPN read-off (frozen criteria): alpha1 = -2a - 4 - 4 gamma, alpha2 = b - 1; with a = -4, b = 1, gamma = 1. -/
def alpha1_of (a g : ℚ) : ℚ := -2 * a - 4 - 4 * g
def alpha2_of (b : ℚ) : ℚ := b - 1

theorem G9P1_readoff : alpha1_of (-4) 1 = 0 ∧ alpha2_of 1 = 0 := by
  unfold alpha1_of alpha2_of; norm_num

/-- KA1 known answer, arithmetic check at one point (alpha = 1/10, lambda = 1/5): the read-off of the khronometric
formulas a = 2 alpha - 4, gamma = 1 gives alpha1 = -4 alpha. -/
theorem G9P1_KA1_point : alpha1_of (2 * (1/10) - 4) 1 = -4 * (1/10 : ℚ) := by
  unfold alpha1_of; norm_num

/-- G9 canonical: the directly derived alpha1 = 0 lies strictly inside the pulsar interval (-0.4-3.1, -0.4+3.7) e-5
and the LLR 95 % interval (-0.7 -+ 1.8) e-4. -/
theorem G9P1_alpha1_canonical :
    ((-4 : ℚ) / 10 ^ 6 - 31 / 10 ^ 6) < alpha1_of (-4) 1 ∧ alpha1_of (-4) 1 < ((-4 : ℚ) / 10 ^ 6 + 37 / 10 ^ 6) ∧
    ((-7 : ℚ) / 10 ^ 5 - 18 / 10 ^ 5) < alpha1_of (-4) 1 ∧ alpha1_of (-4) 1 < ((-7 : ℚ) / 10 ^ 5 + 18 / 10 ^ 5) := by
  unfold alpha1_of; norm_num

/-- G9 canonical: |alpha2| = 0 below 2.4e-7, below 4.8e-7, and below the strong-field 1.6e-9. -/
theorem G9P1_alpha2_canonical :
    |alpha2_of 1| < (24 : ℚ) / 10 ^ 8 ∧ |alpha2_of 1| < (48 : ℚ) / 10 ^ 8 ∧ |alpha2_of 1| < (16 : ℚ) / 10 ^ 10 := by
  unfold alpha2_of; norm_num

/-- G9 canonical: the record's derived value widened by its residual 3.6e-10 stays inside the web-read intervals. -/
theorem G9P1_record_resid_canonical :
    ((-4 : ℚ) / 10 ^ 6 - 31 / 10 ^ 6) < 0 - 36 / 10 ^ 11 ∧ (0 : ℚ) + 36 / 10 ^ 11 < ((-4 : ℚ) / 10 ^ 6 + 37 / 10 ^ 6) ∧
    ((-7 : ℚ) / 10 ^ 5 - 18 / 10 ^ 5) < 0 - 36 / 10 ^ 11 ∧ (0 : ℚ) + 36 / 10 ^ 11 < ((-7 : ℚ) / 10 ^ 5 + 18 / 10 ^ 5) ∧
    (36 : ℚ) / 10 ^ 11 < 24 / 10 ^ 8 := by
  norm_num

/-- G9 alt: the directly derived alpha1 = 0 lies strictly inside the pulsar interval (-0.4-3.1, -0.4+3.7) e-5
and the LLR 95 % interval (-0.7 -+ 1.8) e-4. -/
theorem G9P1_alpha1_alt :
    ((-4 : ℚ) / 10 ^ 6 - 31 / 10 ^ 6) < alpha1_of (-4) 1 ∧ alpha1_of (-4) 1 < ((-4 : ℚ) / 10 ^ 6 + 37 / 10 ^ 6) ∧
    ((-7 : ℚ) / 10 ^ 5 - 18 / 10 ^ 5) < alpha1_of (-4) 1 ∧ alpha1_of (-4) 1 < ((-7 : ℚ) / 10 ^ 5 + 18 / 10 ^ 5) := by
  unfold alpha1_of; norm_num

/-- G9 alt: |alpha2| = 0 below 2.4e-7, below 4.8e-7, and below the strong-field 1.6e-9. -/
theorem G9P1_alpha2_alt :
    |alpha2_of 1| < (24 : ℚ) / 10 ^ 8 ∧ |alpha2_of 1| < (48 : ℚ) / 10 ^ 8 ∧ |alpha2_of 1| < (16 : ℚ) / 10 ^ 10 := by
  unfold alpha2_of; norm_num

/-- G9 alt: the record's derived value widened by its residual 3.6e-10 stays inside the web-read intervals. -/
theorem G9P1_record_resid_alt :
    ((-4 : ℚ) / 10 ^ 6 - 31 / 10 ^ 6) < 0 - 36 / 10 ^ 11 ∧ (0 : ℚ) + 36 / 10 ^ 11 < ((-4 : ℚ) / 10 ^ 6 + 37 / 10 ^ 6) ∧
    ((-7 : ℚ) / 10 ^ 5 - 18 / 10 ^ 5) < 0 - 36 / 10 ^ 11 ∧ (0 : ℚ) + 36 / 10 ^ 11 < ((-7 : ℚ) / 10 ^ 5 + 18 / 10 ^ 5) ∧
    (36 : ℚ) / 10 ^ 11 < 24 / 10 ^ 8 := by
  norm_num


#print axioms G9P1_alpha1_canonical
#print axioms G9P1_alpha1_alt
#print axioms G9P1_alpha2_canonical
#print axioms G9P1_alpha2_alt
#print axioms G9P1_record_resid_canonical
#print axioms G9P1_readoff
#print axioms G9P1_KA1_point
