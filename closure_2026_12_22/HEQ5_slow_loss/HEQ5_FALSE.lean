import HEQ5
/-! Two of the altered statements are false. -/
namespace HEQ5
open Finset
theorem feeds_false : ¬ ∀ (m v : Fin 2 → ℝ) (tau : ℝ), ∑ i ∈ univ, m i ≠ 0 →
    ∑ i ∈ univ, m i * v i * (-(v i - common univ m v) / tau) = (∑ i ∈ univ, m i * (v i - common univ m v) ^ 2) / tau := by
  intro H
  have h := H ![1, 1] ![1, -1] 1 (by norm_num [Fin.sum_univ_two])
  norm_num [Fin.sum_univ_two, common] at h
theorem stand_still_false : ¬ ∀ (m v : Fin 1 → ℝ), (∀ i ∈ univ, 0 < m i) →
    (∑ i ∈ univ, m i * (v i - common univ m v) ^ 2 = 0 ↔ ∀ i ∈ univ, v i = 0) := by
  intro H
  have h := (H (fun _ => 1) (fun _ => 1) (by simp)).1 (by simp [common]) 0 (mem_univ 0)
  norm_num at h
end HEQ5
#print axioms HEQ5.feeds_false
#print axioms HEQ5.stand_still_false
