/-
G9P1 (closure_2026_12_04/G9P1_preferred_frame_gate_hypotheses): MUTATE twins: each declaration must FAIL.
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


/-- TW-A: the unscreened khronometric value alpha1 = -4 * 2 = -8 (beta > 0, s = 0) inside the pulsar interval: false. -/
theorem TWA : ((-4 : ℚ) / 10 ^ 6 - 31 / 10 ^ 6) < -8 := by norm_num

/-- TW-B: a planted alpha2 = 3e-7 below 2.4e-7: false. -/
theorem TWB : (3 : ℚ) / 10 ^ 7 < 24 / 10 ^ 8 := by norm_num

/-- TW-C: LLR misread as (-0.7 +- 0.18) e-4: alpha1 = 0 inside it: false. -/
theorem TWC : alpha1_of (-4) 1 < ((-7 : ℚ) / 10 ^ 5 + 18 / 10 ^ 6) := by unfold alpha1_of; norm_num

/-- TW-D: a planted alpha2 = 2e-9 below the strong-field 1.6e-9: false. -/
theorem TWD : (2 : ℚ) / 10 ^ 9 < 16 / 10 ^ 10 := by norm_num

/-- TW-E: pulsar interval with the centre's sign flipped and widths swapped wrongly, (0.4-3.7, 0.4-3.1)... upper edge
below 0: alpha1 = 0 inside (-3.3e-5, -2.7e-5): false. -/
theorem TWE : alpha1_of (-4) 1 < ((4 : ℚ) / 10 ^ 6 - 31 / 10 ^ 6) := by unfold alpha1_of; norm_num

/-- TW-F: a wrong read-off a = -7/2 (PPN gauge step skipped) gives alpha1 = 0: false. -/
theorem TWF : alpha1_of (-7/2) 1 = 0 := by unfold alpha1_of; norm_num
