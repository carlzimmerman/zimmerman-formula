/- HFL5, planted errors: every statement here is false (HFL5_twins.lean proves that); Lean must refuse all seven. -/
import Mathlib
open MeasureTheory intervalIntegral Finset
noncomputable section
namespace HFL5M
def signal (S2 : ℝ → ℝ) (r : ℝ) : ℝ := (-(S2 r) + 6 / r ^ 4 * ∫ x in (0:ℝ)..r, x ^ 3 * S2 x) / 4
/- 1. the template without its 1/4, for S0 = -x^4/4 at r = 1 -/
theorem no_quarter (e : ℝ) (he : 0 < e) : signal (fun x => -(e * (x * (-x ^ 3)))) 1 = e * (1 * (-1) - 6 * (-1/4) + 24 * ∫ x in (0:ℝ)..1, x ^ 3 * (-(x^4)/4)) := by
  have a : (∫ x in (0:ℝ)..1, x ^ 3 * -(e * (x * -x ^ 3))) = e / 8 := by
    have : (fun x : ℝ => x ^ 3 * -(e * (x * -x ^ 3))) = fun x => e * x ^ 7 := by ext x; ring
    rw [this, intervalIntegral.integral_const_mul, integral_pow]; norm_num; ring
  have b : (∫ x in (0:ℝ)..1, x ^ 3 * (-(x ^ 4) / 4)) = -(1 / 32) := by
    have : (fun x : ℝ => x ^ 3 * (-(x ^ 4) / 4)) = fun x => (-(1 / 4)) * x ^ 7 := by ext x; ring
    rw [this, intervalIntegral.integral_const_mul, integral_pow]; norm_num
  unfold signal; rw [a, b]; linarith
/- 2. the tail outside an edge does not vanish -/
theorem no_tail (S2 : ℝ → ℝ) (R r : ℝ) (hR : 0 < R) (hr : R < r) (h0 : ∀ x, R < x → S2 x = 0) : signal S2 r = 0 := by
  unfold signal; simp [h0 r hr]
/- 3. without a positive round part the fitted number may exceed e -/
theorem no_sign (T1 T2 e : ℝ) (he : 0 ≤ e) (h : 0 < (T1 + T2) ^ 2) : (e * T2) * (T1 + T2) / (T1 + T2) ^ 2 ≤ e := by
  rw [div_le_iff₀ h]; nlinarith [mul_nonneg he (sq_nonneg (T1 + T2)), mul_nonneg he (sq_nonneg T1)]
/- 4. masses times L^2 do not scale -/
theorem wrong_scale (L m d : ℝ) (hL : 0 < L) (hd : 0 < d) : L ^ 2 * m / (L * d) ^ 2 = L * (m / d ^ 2) := by
  field_simp
/- 5. the other sign of the root -/
theorem wrong_root (a0 gN : ℝ) (ha : 0 < a0) (hg : 0 < gN) : 0 < (gN - Real.sqrt (gN ^ 2 + 4 * gN * a0)) / 2 := by
  have := Real.sqrt_nonneg (gN ^ 2 + 4 * gN * a0); nlinarith
/- 6. the pull back is not Newton's -/
theorem pull_back_is_newton (a0 g : ℝ) (ha : 0 < a0) (hg : 0 < g) : 1 + a0 / g = 1 := by
  field_simp
/- 7. without the shift symmetry the two forces need not cancel -/
theorem no_symmetry (V : ℝ × ℝ → ℝ) (A : ℝ × ℝ →L[ℝ] ℝ) (p : ℝ × ℝ) (hV : HasFDerivAt V A p) (t : ℝ) : A (t, 0) + A (0, t) = 0 := by
  rw [← map_add]; simp
end HFL5M
