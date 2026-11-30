/-
KPE1 algebra certificate. Lane: a premise engine for kappa (closure_2026_11_30/KPE1_kappa_premise_engine).
It certifies the rational facts the words rest on: the D-dimensional coupling ratios as identities in D, their values
at D = 4 and D = 5, the Tangherlini factor, and that every pi-free ratio giving 1/2 (or 1/4 under a square root) at
D = 4 moves off it at D = 5 (D-TUNED). Claims that a nonzero power of pi is irrational are cited (Lindemann 1882).
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
-/
import Mathlib

open Real

noncomputable section

-- couplings with Einstein's 8 pi (criteria section 1)
def c1 (D : ℝ) : ℝ := 8 * π * (D - 3) / (D - 2)
def c2 (D : ℝ) : ℝ := 16 * π / ((D - 1) * (D - 2))
def c3 (D : ℝ) : ℝ := 8 * π * (D - 3) / ((D - 1) * (D - 2))
def c4 (_D : ℝ) : ℝ := 8 * π
def c5 (D : ℝ) : ℝ := 16 * π * D / (D - 2)

lemma hD1 {D : ℝ} (h : 4 ≤ D) : D - 1 ≠ 0 := by linarith
lemma hD2 {D : ℝ} (h : 4 ≤ D) : D - 2 ≠ 0 := by linarith
lemma hD0 {D : ℝ} (h : 4 ≤ D) : D ≠ 0 := by linarith

-- ratio identities (pi cancels: every ratio is a rational function of D)
theorem r14 (D : ℝ) (h : 4 ≤ D) : c1 D / c4 D = (D - 3) / (D - 2) := by
  have := hD2 h; unfold c1 c4; field_simp
theorem r32 (D : ℝ) (h : 4 ≤ D) : c3 D / c2 D = (D - 3) / 2 := by
  have := hD1 h; have := hD2 h; unfold c3 c2; field_simp; ring
theorem r45 (D : ℝ) (h : 4 ≤ D) : c4 D / c5 D = (D - 2) / (2 * D) := by
  have := hD2 h; have := hD0 h; unfold c4 c5; field_simp; ring
theorem r24 (D : ℝ) (h : 4 ≤ D) : c2 D / c4 D = 2 / ((D - 1) * (D - 2)) := by
  have := hD1 h; have := hD2 h; unfold c2 c4; field_simp; ring
theorem r12 (D : ℝ) (h : 4 ≤ D) : c1 D / c2 D = (D - 1) * (D - 3) / 2 := by
  have := hD1 h; have := hD2 h; unfold c1 c2; field_simp; ring

-- the values at D = 4 that make the pi-free 1/2 (KA3 and the D = 4 coincidences)
theorem tangherlini4 : ((4 : ℝ) - 3) / 2 = 1 / 2 := by norm_num
theorem r14_at4 : ((4 : ℝ) - 3) / (4 - 2) = 1 / 2 := by norm_num
theorem r32_at4 : ((4 : ℝ) - 3) / 2 = 1 / 2 := by norm_num
theorem r45_at4 : ((4 : ℝ) - 2) / (2 * 4) = 1 / 4 := by norm_num

-- ... and at D = 5 they move (D-TUNED)
theorem tangherlini5 : ((5 : ℝ) - 3) / 2 ≠ 1 / 2 := by norm_num
theorem r14_at5 : ((5 : ℝ) - 3) / (5 - 2) ≠ 1 / 2 := by norm_num
theorem r32_at5 : ((5 : ℝ) - 3) / 2 ≠ 1 / 2 := by norm_num
theorem r45_at5 : ((5 : ℝ) - 2) / (2 * 5) ≠ 1 / 4 := by norm_num

-- no pi-free ratio of these couplings is D-independent and equal to 1/2 or 1/4:
-- each D-dependent ratio takes different values at D = 4 and D = 5
theorem r24_moves : (2 : ℝ) / ((4 - 1) * (4 - 2)) ≠ 2 / ((5 - 1) * (5 - 2)) := by norm_num
theorem r12_moves : ((4 : ℝ) - 1) * (4 - 3) / 2 ≠ (5 - 1) * (5 - 3) / 2 := by norm_num
theorem r14_moves : ((4 : ℝ) - 3) / (4 - 2) ≠ (5 - 3) / (5 - 2) := by norm_num
theorem r45_moves : ((4 : ℝ) - 2) / (2 * 4) ≠ (5 - 2) / (2 * 5) := by norm_num

-- the force-law coupling equals bare G at D = 4: 8 pi (1/2) / (4 pi) = 1
theorem force_law_at4 : 8 * π * (4 - 3) / ((4 - 2) * (4 * π)) = 1 := by
  have : π ≠ 0 := Real.pi_ne_zero
  field_simp; ring

-- c0.V2 (premise A + Tangherlini surface gravity): kappa(D) = (D-3)/2, 1/2 only at D = 4
theorem posit_unique (D : ℝ) (h : (D - 3) / 2 = 1 / 2) : D = 4 := by linarith

end
