import Mathlib

namespace ClockFocus
open Set

/-- In the first spherical cell the physical spacing used for the pressure
gradient is at least r/2. A bounded DBI enthalpy then gives |A| r ≤ 4H. -/
theorem bounded_face_acceleration (h₁ h₂ H r d : ℝ)
    (hb₁ : |h₁| ≤ H) (hb₂ : |h₂| ≤ H) (hr : 0 < r) (hd : r/2 ≤ d) :
    |(h₁-h₂)/d| * r ≤ 4*H := by
  have hH : 0 ≤ H := (abs_nonneg _).trans hb₁
  have hdiff : |h₁-h₂| ≤ 2*H := (abs_sub _ _).trans (by linarith)
  have hdpos : 0 < d := by linarith
  rw [abs_div, abs_of_pos hdpos, div_mul_eq_mul_div, div_le_iff₀ hdpos]
  calc
    |h₁-h₂| * r ≤ (2*H)*r := mul_le_mul_of_nonneg_right hdiff hr.le
    _ ≤ 4*H*d := by nlinarith [mul_nonneg hH (sub_nonneg.mpr hd)]

/-- The measured margin at R gives strictly inward acceleration at all
smaller positive radii. M denotes G times the mass of the first cold face. -/
theorem inward_inside_threshold (r R M H Λ acc : ℝ)
    (hr : 0 < r) (hR : r ≤ R) (hM : 0 < M) (hH : 0 ≤ H) (hΛ : 0 ≤ Λ)
    (hmargin : 4*H*R + Λ*R^3 < M/2)
    (hforce : r^2*acc ≤ -M + Λ*r^3 + 4*H*r) :
    acc < 0 := by
  have hmon : 4*H*r + Λ*r^3 ≤ 4*H*R + Λ*R^3 := by gcongr
  have hn : r^2*acc < 0 := by linarith
  exact neg_of_mul_neg_right hn (sq_nonneg _)

/-- A radial face with nonpositive acceleration until its tangent-line
deadline cannot remain at a positive radius there. Physical time starts at 0. -/
theorem tangent_deadline (r v : ℝ → ℝ) (a : ℝ → ℝ) (T : ℝ) (hT : 0 ≤ T)
    (hr : ∀ t ∈ Icc 0 T, HasDerivAt r (v t) t)
    (hv : ∀ t ∈ Icc 0 T, HasDerivAt v (a t) t)
    (ha : ∀ t ∈ Icc 0 T, a t ≤ 0)
    (hdeadline : r 0 + v 0*T ≤ 0) : r T ≤ 0 := by
  have vm : AntitoneOn v (Icc 0 T) := by
    apply antitoneOn_of_deriv_nonpos (convex_Icc _ _)
    · intro t ht
      exact (hv t ht).continuousAt.continuousWithinAt
    · intro t ht
      exact (hv t (interior_subset ht)).differentiableAt.differentiableWithinAt
    · intro t ht
      rw [(hv t (interior_subset ht)).deriv]
      exact ha t (interior_subset ht)
  have hz : (0 : ℝ) ∈ Icc 0 T := ⟨le_rfl,hT⟩
  have htEnd : T ∈ Icc 0 T := ⟨hT,le_rfl⟩
  have hd (t) (ht : t ∈ Icc 0 T) :
      HasDerivAt (fun u => r u - (v 0)*u) (v t - v 0) t := by
    simpa only [Pi.sub_def, id_eq, mul_one] using
      (hr t ht).sub ((hasDerivAt_id t).const_mul (v 0))
  have rm : AntitoneOn (fun u => r u - v 0*u) (Icc 0 T) := by
    apply antitoneOn_of_deriv_nonpos (convex_Icc _ _)
    · intro t ht
      exact (hd t ht).continuousAt.continuousWithinAt
    · intro t ht
      exact (hd t (interior_subset ht)).differentiableAt.differentiableWithinAt
    · intro t ht
      rw [(hd t (interior_subset ht)).deriv]
      exact sub_nonpos.mpr (vm hz (interior_subset ht) (interior_subset ht).1)
  have bound := rm hz htEnd hT
  dsimp at bound
  linarith

#print axioms bounded_face_acceleration
#print axioms inward_inside_threshold
#print axioms tangent_deadline

end ClockFocus
