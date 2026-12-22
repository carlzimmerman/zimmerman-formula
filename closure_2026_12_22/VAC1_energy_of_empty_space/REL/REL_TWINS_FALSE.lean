import Mathlib
/-! Altered copies of REL.lean, each proved false. -/
open Real
namespace RELT
theorem t1 : ¬ ∀ q a G : ℝ, 0 < a → 0 < G → (3 * (q * a) ^ 2 / (8 * π * G)) / (a ^ 2 / (8 * π * G)) = q ^ 2 := by
  intro h
  have h1 := h 1 1 1 one_pos one_pos
  have := pi_pos
  field_simp at h1
  norm_num at h1
theorem t2 : ¬ ∀ q : ℝ, 8 * π / (3 * q ^ 2) ≠ 1 / 4 := by
  intro h
  apply h (sqrt (32 * π / 3))
  have := pi_pos
  rw [sq_sqrt (by positivity)]
  field_simp
  norm_num
theorem t3 : ¬ ∀ q : ℝ, 0 < q → q ≤ 6 → (0.562 : ℝ) ^ 2 < 8 * π / (3 * q ^ 2) := by
  intro h
  have h1 := h 6 (by norm_num) le_rfl
  rw [lt_div_iff₀ (by norm_num)] at h1
  nlinarith [pi_lt_d2]
theorem t4 : ¬ ∀ a G D : ℝ, 0 < a → 0 < G → 6 * π * G * (a * D / (4 * π * G)) ^ 2 / (a ^ 2 / (8 * π * G)) = 12 * D ^ 2 := by
  intro h
  have h1 := h 1 1 1 one_pos one_pos
  have := pi_pos
  field_simp at h1
  norm_num at h1
theorem t5 : ¬ ∀ H a G : ℝ, 0 < H → 0 < G → (3 * H * (a / (4 * π * G)) = 3 * H ^ 2 / (8 * π * G) ↔ H = a) := by
  intro h
  have h1 := (h 1 1 1 one_pos one_pos).2 rfl
  have := pi_pos
  field_simp at h1
  norm_num at h1
theorem t6 : ¬ ∀ h : ℝ, 0 < h → h < 1 → 1 / 5 < 1 / (6 * (1 - h)) := by
  intro h
  have h1 := h (1 / 100) (by norm_num) (by norm_num)
  norm_num at h1
theorem t7 : ¬ ∀ u u0 : ℝ, 0 < u0 → u ≤ u0 → 1 + 1 / u ≤ 1 + 1 / u0 := by
  intro h
  have h1 := h 1 2 (by norm_num) (by norm_num)
  norm_num at h1
theorem t8 : ¬ ∀ xi q : ℝ, 0 < q → 12 * xi * q ^ 2 = 1 → 8 * π / (3 * q ^ 2) = 1 / 4 → xi = 1 / 6 := by
  intro h
  have hp := pi_gt_three
  have hs : (sqrt (32 * π / 3)) ^ 2 = 32 * π / 3 := sq_sqrt (by positivity)
  have h1 := h (1 / (128 * π)) (sqrt (32 * π / 3)) (by positivity)
    (by rw [hs]; field_simp; norm_num) (by rw [hs]; field_simp; norm_num)
  field_simp at h1
  linarith
end RELT
#print axioms RELT.t1
#print axioms RELT.t2
#print axioms RELT.t3
#print axioms RELT.t4
#print axioms RELT.t5
#print axioms RELT.t6
#print axioms RELT.t7
#print axioms RELT.t8
