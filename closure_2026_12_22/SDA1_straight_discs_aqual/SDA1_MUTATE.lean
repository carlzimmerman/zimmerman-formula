/- SDA1_MUTATE: false variants; every one must FAIL. -/
import Mathlib
theorem m1 (w T : ℝ) (hw : 0 < w) (hT : 0 < T) : (w ^ 2 / (w ^ 2 - 1 / T ^ 2)) * (1 / T ^ 2) + w ^ 2 * (w ^ 2 / (w ^ 2 - 1 / T ^ 2)) = w ^ 2 := by
  have h : w ^ 2 - 1 / T ^ 2 ≠ 0 := by positivity
  field_simp
  ring
theorem m2 (w T : ℝ) (hw : 0 < w) (hT : 0 < T) : 1 < w ^ 2 / (w ^ 2 + 1 / T ^ 2) := by
  have h : 0 < w ^ 2 + 1 / T ^ 2 := by positivity
  rw [lt_div_iff₀ h]
  have : 0 < 1 / T ^ 2 := by positivity
  linarith
theorem m3 {ι : Type*} (s : Finset ι) (c r : ι → ℝ) (h1 : ∑ i ∈ s, c i = 1) (hhi : ∀ i ∈ s, r i ≤ 1) : ∑ i ∈ s, c i * r i ≤ 1 := by
  calc ∑ i ∈ s, c i * r i ≤ ∑ i ∈ s, c i * 1 := Finset.sum_le_sum fun i hi => mul_le_mul_of_nonneg_left (hhi i hi) (by positivity)
    _ = 1 := by simp [h1]
theorem m4 (g p Mb Mt : ℝ) (hp : 0 < p) (hb : 0 < Mb) (ht : 0 < Mt) : g - p * Mt / (Mb + Mt) = g := by simp
theorem m5 (x : ℝ) (hx : 0 < x) : HasDerivAt (fun t : ℝ => t * (t / (1 + t))) (x / (1 + x) * (1 - 1 / (1 + x))) x := by
  have h : (1 + x) ≠ 0 := by positivity
  have h1 : HasDerivAt (fun t : ℝ => 1 + t) 1 x := by simpa using (hasDerivAt_id x).const_add 1
  have h2 := (hasDerivAt_id x).mul ((hasDerivAt_id x).div h1 h)
  refine h2.congr_deriv ?_
  simp only [id, Pi.div_apply]
  field_simp
  ring
theorem m6 (mu L : ℝ) (hm : 0 < mu) (hL : 0 < L) : mu * (1 + L) < mu := by nlinarith
theorem m7 (a b c : ℝ) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (h : c ^ 2 = a ^ 2 + b ^ 2) : c ^ 3 < a ^ 3 + b ^ 3 := by nlinarith [pow_pos ha 3, pow_pos hb 3, pow_pos hc 3]
