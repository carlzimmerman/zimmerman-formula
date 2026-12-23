import FEX5_Statement

/-! FEX5, two tests of the pointwise inequality: its constant 4/5 is reached at a stiffness ratio of two, and it fails at a ratio of four.
The other constants of FEX5 are not tested here; 289/400 and 17/20 are known not to be sharp. -/
noncomputable section
open MeasureTheory Metric
open scoped ContDiff
namespace FEX5.Tw
open Astra63.Gap (Space)

/-- the symmetric matrix with ones at (0,1) and (1,0) -/
def s : Mat := fun i => if i = 0 then e 1 else if i = 1 then e 0 else 0

lemma s_symm (i j : Fin 3) : s i j = s j i := by fin_cases i <;> fin_cases j <;> simp [s, e]

lemma flux (τ : ℝ) : hs (fun i => (1 : ℝ) • s i + (τ * inner ℝ (s i) (e 1)) • e 1) = 1 + (1 + τ) ^ 2 ∧
    tr2 (fun i => (1 : ℝ) • s i + (τ * inner ℝ (s i) (e 1)) • e 1) = 2 * (1 + τ) := by
  constructor
  · simp [hs, s, e, Fin.sum_univ_three, EuclideanSpace.norm_sq_eq, EuclideanSpace.inner_single_right]; ring
  · simp [tr2, s, e, Fin.sum_univ_three, EuclideanSpace.inner_single_right]; ring

/-- 4/5 cannot be raised: at a stiffness ratio of two it is reached -/
theorem low_sharp : ∃ (p : Mat), (∃ (q : Mat) (n : Space) (m τ : ℝ), (∀ i j, q i j = q j i) ∧ ‖n‖ = 1 ∧ 0 ≤ τ ∧ τ ≤ m ∧ p = fun i => m • q i + (τ * inner ℝ (q i) n) • n) ∧
    0 < hs p ∧ tr2 p = 4 / 5 * hs p := by
  refine ⟨_, ⟨s, e 1, 1, 1, s_symm, by simp [e], by norm_num, le_rfl, rfl⟩, ?_, ?_⟩
  · rw [(flux 1).1]; norm_num
  · rw [(flux 1).1, (flux 1).2]; norm_num

/-- the bound on the stiffness ratio is needed: at a ratio of four the matrix is no longer good -/
theorem ratio_needed : ¬ ∀ (q : Mat) (n : Space) (m τ : ℝ), (∀ i j, q i j = q j i) → ‖n‖ = 1 → 0 ≤ τ → τ ≤ 3 * m →
    Good fun i => m • q i + (τ * inner ℝ (q i) n) • n := by
  intro h
  have h1 := (h s (e 1) 1 3 s_symm (by simp [e]) (by norm_num) (by norm_num)).low
  rw [(flux 3).1, (flux 3).2] at h1; norm_num at h1
end FEX5.Tw
#print axioms FEX5.Tw.low_sharp
#print axioms FEX5.Tw.ratio_needed
