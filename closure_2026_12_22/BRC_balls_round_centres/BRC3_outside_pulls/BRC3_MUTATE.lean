import Mathlib

/-!
# BRC3: exact statements behind "what neighbours do under balls round the centre"
Lean certifies that conclusions follow from premises, not the premises. Information only; kappa = 1/2, 5.41 and L* are FITTED.
-/
namespace BRC3
open Real

/-- A pull that is the same on the disc and on every layer of its halo bends nothing: the push on the disc against the mass mean of its halo is zero. -/
theorem even_pull {ι : Type*} (s : Finset ι) (w a : ι → ℝ) (ab : ℝ) (hw : ∑ i ∈ s, w i = 1) (ha : ∀ i ∈ s, a i = ab) :
    ab + ∑ i ∈ s, w i * a i = 0 := by
  have h : ∑ i ∈ s, w i * a i = ab := by
    calc ∑ i ∈ s, w i * a i = ∑ i ∈ s, w i * ab := Finset.sum_congr rfl (fun i hi => by rw [ha i hi])
      _ = ab := by rw [← Finset.sum_mul, hw, one_mul]
  rw [h]; ring

/-- An uneven pull: the push is at most the largest difference between the disc and a layer. -/
theorem uneven_pull {ι : Type*} (s : Finset ι) (w a : ι → ℝ) (ab δ : ℝ) (hp : ∀ i ∈ s, 0 ≤ w i) (hw : ∑ i ∈ s, w i = 1) (ha : ∀ i ∈ s, |ab - a i| ≤ δ) :
    |ab - ∑ i ∈ s, w i * a i| ≤ δ / 2 := by
  have h : ab - ∑ i ∈ s, w i * a i = ∑ i ∈ s, w i * (ab - a i) := by
    simp only [mul_sub, Finset.sum_sub_distrib, ← Finset.sum_mul, hw, one_mul]
  rw [h]
  calc |∑ i ∈ s, w i * (ab - a i)| ≤ ∑ i ∈ s, |w i * (ab - a i)| := Finset.abs_sum_le_sum_abs _ _
    _ ≤ ∑ i ∈ s, w i * δ := Finset.sum_le_sum (fun i hi => by
        rw [abs_mul, abs_of_nonneg (hp i hi)]; exact mul_le_mul_of_nonneg_left (ha i hi) (hp i hi))
    _ = δ := by rw [← Finset.sum_mul, hw, one_mul]

/-- Two equal lumps a distance d apart, seen with the blur s = r^2/3 at r = d: the middle is a peak of the sum (curvature (d/2)^2/s - 1 below zero), so the ball round one of them has already gone when it would reach the other. -/
theorem equal_lumps_merged (d : ℝ) (hd : 0 < d) : (d / 2) ^ 2 / (d ^ 2 / 5) - 1 < 0 := by
  have h : (d / 2) ^ 2 / (d ^ 2 / 3) = 3 / 4 := by field_simp; norm_num
  rw [h]; norm_num

/-- They merge when r = (sqrt 3 / 2) d: before the ball reaches the other lump. -/
theorem merge_radius (d r : ℝ) (hd : 0 < d) (hr : 0 < r) (h : (d / 2) ^ 2 = r ^ 2 / 5) : r < d := by
  nlinarith [sq_nonneg (r - d), sq_nonneg (r + d)]

/-- Deep, scale-free regime: the pull on each of two equal galaxies is (2/3)(2 sqrt 2 - 2) = 0.552 of the pull that a weightless speck would feel. -/
theorem equal_pair_share : 0.553 < (2 / 3 : ℝ) * (2 * √2 - 2) ∧ (2 / 3 : ℝ) * (2 * √2 - 2) < 0.5524 := by
  have h1 : (1.41421 : ℝ) < √2 := by rw [Real.lt_sqrt (by norm_num)]; norm_num
  have h2 : √2 < (1.41422 : ℝ) := by rw [Real.sqrt_lt' (by norm_num)]; norm_num
  constructor <;> nlinarith

/-- Fall of a companion against light. N = Newton, l and t = extra pull on light and on the companion. If they differ by at most eps N and light is not pushed outward, the fall is at least 1 - eps of light's. -/
theorem fall_bound (N l t ε : ℝ) (hN : 0 < N) (hl : 0 ≤ l) (hd : l - t ≤ ε * N) (hε : 0 ≤ ε) : 1 - ε / 2 ≤ (N + t) / (N + l) := by
  rw [le_div_iff₀ (by linarith)]; nlinarith [mul_nonneg hε hl]

end BRC3
