import Mathlib

/-! Altered twin of `ACW1.lean`: `m1` drops "the cold density is nowhere below zero". It is false (`m1_false`), and its proof must fail. -/

namespace ACW1
open Finset

variable {ι κ β : Type*} [Fintype ι] [Fintype κ] [Fintype β]

/-- one wave of light's map -/
def wave (A : κ → ι → ℝ) (F C : ι → ℝ) (k : κ) : ℝ := ∑ i, A k i * (F i + C i)

/-- light's power in bin `b` -/
def power (w : β → κ → ℝ) (A : κ → ι → ℝ) (F C : ι → ℝ) (b : β) : ℝ := ∑ k, w b k * wave A F C k ^ 2

/-- slope of the summed penalty with respect to the cold density in cell `i` -/
def slope (w : β → κ → ℝ) (A : κ → ι → ℝ) (F C : ι → ℝ) (d : β → ℝ) (i : ι) : ℝ :=
  ∑ b, d b * ∑ k, w b k * (2 * wave A F C k * A k i)

theorem m1 (J : (ι → ℝ) → ℝ) (g C C' : ι → ℝ) (m S : ℝ)
    (tangent : J C' ≥ J C + ∑ i, g i * (C' i - C i)) (low : ∀ i, m ≤ g i) (tot : ∑ i, C' i = S) :
    J C' ≥ J C - (∑ i, g i * C i - m * S) := by
  have h1 : m * S ≤ ∑ i, g i * C' i := by
    rw [← tot, mul_sum]; exact sum_le_sum fun i _ => mul_le_mul_of_nonneg_right (low i) (by positivity)
  have h2 : ∑ i, g i * (C' i - C i) = ∑ i, g i * C' i - ∑ i, g i * C i := by
    rw [← sum_sub_distrib]; exact sum_congr rfl fun i _ => by ring
  linarith

/-- the statement of `m1` fails for two cells: slopes 0 and 1, cold density 1 and -1 -/
theorem m1_false : ¬ ∀ (J : (Fin 2 → ℝ) → ℝ) (g C C' : Fin 2 → ℝ) (m S : ℝ), J C' ≥ J C + ∑ i, g i * (C' i - C i) →
    (∀ i, m ≤ g i) → ∑ i, C' i = S → J C' ≥ J C - (∑ i, g i * C i - m * S) := by
  intro h
  have := h (fun X => X 1) ![0, 1] ![0, 0] ![1, -1] 0 0 (by simp [Fin.sum_univ_two]) (by intro i; fin_cases i <;> simp) (by simp [Fin.sum_univ_two])
  simp [Fin.sum_univ_two] at this
  linarith

end ACW1

#print axioms ACW1.m1
#print axioms ACW1.m1_false
