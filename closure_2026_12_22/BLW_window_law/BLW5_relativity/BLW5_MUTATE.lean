import Mathlib
/-! Twin of BLW5.lean: altered statements, each must fail. -/
namespace BLW5M
/-- M1: total stiffness 1 + E >= 0 in place of E >= 0 -/
theorem m1 {ι : Type*} (s : Finset ι) (E d : ι → ℝ) (h : ∀ i ∈ s, 0 ≤ 1 + E i) : 0 ≤ ∑ i ∈ s, E i * d i ^ 2 :=
  Finset.sum_nonneg fun i hi => mul_nonneg (h i hi) (sq_nonneg _)
/-- M2: negative S called stable -/
theorem m2 (S k w2 : ℝ) (hk : k ≠ 0) (hw : 3 * S * w2 = k ^ 2) (hS : S < 0) : 0 < w2 := by
  have := pow_pos (abs_pos.mpr hk) 2; rw [sq_abs] at this; by_contra h; push_neg at h; nlinarith [mul_nonneg_of_nonpos_of_nonpos h hS.le]
/-- M3: the cold component also feels the law -/
theorem m3 (S b c p e a z : ℝ) (lapse : z - e = b + c) (curv : z = a) (aux : e = S * p) (law : a - e - p = c) : a - e = (1 + S) * b + c := by
  have h1 : a - e = b + c := by linarith
  have h2 : p = b := by linarith
  subst h2; linarith
end BLW5M
/-! The altered statements are false, not only unproved: these must pass. -/
theorem m1_false : ¬ ∀ (E d : Unit → ℝ), (∀ i, 0 ≤ 1 + E i) → 0 ≤ ∑ i, E i * d i ^ 2 := by
  intro h; have := h (fun _ => -1 / 2) (fun _ => 1) (by intro _; norm_num); norm_num at this
theorem m2_false : ¬ ∀ S k w2 : ℝ, k ≠ 0 → 3 * S * w2 = k ^ 2 → S < 0 → 0 < w2 := by
  intro h; have := h (-1 / 3) 1 (-1) (by norm_num) (by norm_num) (by norm_num); norm_num at this
theorem m3_false : ¬ ∀ S b c p e a z : ℝ, z - e = b + c → z = a → e = S * p → a - e - p = c → a - e = (1 + S) * b + c := by
  intro h; have := h 1 1 0 1 1 2 2 (by norm_num) rfl (by norm_num) (by norm_num); norm_num at this
