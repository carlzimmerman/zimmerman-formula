import LCC28_Setting

/-!
# LCC28, part 10: second slopes: of round functions, and at a lowest place

1. A round function is written as `h(r²)`. Its slope at x is `2 h' x`, its second slopes are `2 h' δ_ij + 4 h'' x_i x_j`. From this follows what
   the equation of an even slice in flat space reads for it.
2. At a lowest place the slope is nil and no second slope is negative. Weighed with numbers `A` that are positive semidefinite, the second slopes
   then add up to nothing negative.
Information only; adopts nothing; moves no gate word.
-/

open Set Filter Topology Metric
open scoped Gradient InnerProductSpace MatrixOrder

namespace LCC28

noncomputable section

/-- the product with the step along axis i is the i-th number -/
theorem inner_axis (x : Space) (i : Fin 3) : ⟪x, axis i⟫_ℝ = x i := by
  rw [axis, EuclideanSpace.inner_single_right]; simp

/-- the axes are at right angles and of length one -/
theorem inner_axis_axis (i j : Fin 3) : ⟪axis i, axis j⟫_ℝ = if i = j then 1 else 0 := by
  rw [inner_axis, axis, PiLp.single_apply]
  simp only [eq_comm]

/-! ## Round functions -/

/-- the slope of a round function -/
theorem round_slope {h : ℝ → ℝ} {h1 : ℝ} {x : Space} (hh : HasDerivAt h h1 (‖x‖ ^ 2)) :
    HasFDerivAt (fun y : Space => h (‖y‖ ^ 2)) ((2 * h1) • innerSL ℝ x) x := by
  have e := hh.comp_hasFDerivAt x (hasStrictFDerivAt_norm_sq x).hasFDerivAt
  refine e.congr_fderiv ?_
  ext y; simp; ring

/-- the product of Euclid, as a linear map from places to slopes -/
def inn : Space →L[ℝ] Space →L[ℝ] ℝ := innerSL ℝ

/-- and as a number -/
theorem inn_apply (x y : Space) : inn x y = ⟪x, y⟫_ℝ := rfl

/-- the slope of a round function, as an arrow: `2 h'` times x -/
theorem round_grad {h : ℝ → ℝ} {h1 : ℝ} {x : Space} (hh : HasDerivAt h h1 (‖x‖ ^ 2)) :
    ∇ (fun y : Space => h (‖y‖ ^ 2)) x = (2 * h1) • x := by
  refine HasGradientAt.gradient ?_
  rw [hasGradientAt_iff_hasFDerivAt]
  refine (round_slope hh).congr_fderiv ?_
  ext y; simp

/-- the second slope of a round function exists and is `2 h' <v,w> + 4 h'' <x,v> <x,w>` -/
theorem round_second {h h1 : ℝ → ℝ} {h2 : ℝ} {x : Space} (hh : ∀ᶠ y in 𝓝 (‖x‖ ^ 2), HasDerivAt h (h1 y) y)
    (hh1 : HasDerivAt h1 h2 (‖x‖ ^ 2)) :
    HasFDerivAt (fderiv ℝ fun y : Space => h (‖y‖ ^ 2))
      ((2 * h1 (‖x‖ ^ 2)) • inn + ((2 * (2 * h2)) • inn x).smulRight (inn x)) x := by
  have hc : Tendsto (fun y : Space => ‖y‖ ^ 2) (𝓝 x) (𝓝 (‖x‖ ^ 2)) := (by fun_prop : Continuous fun y : Space => ‖y‖ ^ 2).tendsto x
  have e1 : (fderiv ℝ fun y : Space => h (‖y‖ ^ 2)) =ᶠ[𝓝 x] fun y => (2 * h1 (‖y‖ ^ 2)) • inn y :=
    (hc.eventually hh).mono fun y hy => (round_slope hy).fderiv
  refine HasFDerivAt.congr_of_eventuallyEq ?_ e1
  have e2 : HasFDerivAt (fun y : Space => 2 * h1 (‖y‖ ^ 2)) ((2 * (2 * h2)) • inn x) x := by
    refine ((round_slope hh1).const_mul 2).congr_fderiv ?_
    rw [smul_smul]; rfl
  have e3 : HasFDerivAt (fun y : Space => inn y) inn x := inn.hasFDerivAt
  exact e2.smul e3

/-- the second slopes of a round function, number by number -/
theorem round_slope2 {h h1 : ℝ → ℝ} {h2 : ℝ} {x : Space} (hh : ∀ᶠ y in 𝓝 (‖x‖ ^ 2), HasDerivAt h (h1 y) y)
    (hh1 : HasDerivAt h1 h2 (‖x‖ ^ 2)) (i j : Fin 3) :
    slope2 (fun y : Space => h (‖y‖ ^ 2)) x i j = (if i = j then 2 * h1 (‖x‖ ^ 2) else 0) + 4 * h2 * (x i * x j) := by
  rw [slope2, (round_second hh hh1).fderiv]
  simp only [add_apply, smul_apply, ContinuousLinearMap.smulRight_apply,
    inn_apply, inner_axis_axis, smul_eq_mul]
  simp only [inner_axis]
  split_ifs <;> ring

/-- Euclid's length squared, in the three numbers -/
theorem norm_sq_three (x : Space) : ‖x‖ ^ 2 = x 0 ^ 2 + x 1 ^ 2 + x 2 ^ 2 := by
  rw [EuclideanSpace.real_norm_sq_eq, Fin.sum_univ_three]

/-- **What the equation of an even slice in flat space reads for a round function:** with the slope `2 k x` and the second slopes
`2 k δ_ij + 4 l x_i x_j`, `y = r²` and `s = 4 k² y` (the slope squared), `Σ A0_ij d_i d_j = 6 k + 4 l y + s/(1-s) (2 k + 4 l y)`. -/
theorem round_equation {x : Space} {k l : ℝ} (hs : 4 * k ^ 2 * ‖x‖ ^ 2 ≠ 1) :
    ∑ i, ∑ j, A0 ((2 * k) • x) i j * ((if i = j then 2 * k else 0) + 4 * l * (x i * x j))
      = 6 * k + 4 * l * ‖x‖ ^ 2 + 4 * k ^ 2 * ‖x‖ ^ 2 / (1 - 4 * k ^ 2 * ‖x‖ ^ 2) * (2 * k + 4 * l * ‖x‖ ^ 2) := by
  have hn : ‖(2 * k) • x‖ ^ 2 = 4 * k ^ 2 * ‖x‖ ^ 2 := by
    rw [norm_smul, mul_pow, Real.norm_eq_abs, sq_abs]; ring
  have h1 : (1 : ℝ) - 4 * k ^ 2 * ‖x‖ ^ 2 ≠ 0 := sub_ne_zero.mpr (Ne.symm hs)
  simp only [A0, hn, Fin.sum_univ_three, PiLp.smul_apply, smul_eq_mul]
  rw [norm_sq_three] at h1 ⊢
  simp only [Fin.isValue, reduceIte, show (0 : Fin 3) ≠ 1 by decide, show (0 : Fin 3) ≠ 2 by decide, show (1 : Fin 3) ≠ 0 by decide,
    show (1 : Fin 3) ≠ 2 by decide, show (2 : Fin 3) ≠ 0 by decide, show (2 : Fin 3) ≠ 1 by decide]
  field_simp
  ring

/-! ## At a lowest place -/

/-- along a line through a lowest place the second slope is not negative -/
theorem lowest_line {φ : ℝ → ℝ} {a : ℝ} (hm : IsLocalMin φ 0) (hd : HasDerivAt (deriv φ) a 0) (hc : ContinuousAt φ 0) : 0 ≤ a := by
  by_contra h
  have h1 : IsLocalMax φ 0 := isLocalMax_of_deriv_deriv_neg (by rw [hd.deriv]; exact not_le.mp h) hm.deriv_eq_zero hc
  have h2 : φ =ᶠ[𝓝 0] fun _ => φ 0 := by
    filter_upwards [hm, h1] with t ht1 ht2 using le_antisymm ht2 ht1
  have h3 : deriv φ =ᶠ[𝓝 0] fun _ => 0 := by
    filter_upwards [h2.eventuallyEq_nhds] with t ht
    rw [ht.deriv_eq, deriv_const]
  have h4 := h3.deriv_eq
  rw [hd.deriv, deriv_const] at h4
  exact h (le_of_eq h4.symm)

/-- at a lowest place no second slope is negative -/
theorem lowest_second {g : Space → ℝ} {x : Space} (hm : IsLocalMin g x) (hd : ∀ᶠ y in 𝓝 x, DifferentiableAt ℝ g y)
    (hd2 : DifferentiableAt ℝ (fderiv ℝ g) x) (v : Space) : 0 ≤ fderiv ℝ (fderiv ℝ g) x v v := by
  have hl : ContinuousAt (fun t : ℝ => x + t • v) 0 := by fun_prop
  have hx : x + (0 : ℝ) • v = x := by simp
  have hT : Tendsto (fun t : ℝ => x + t • v) (𝓝 0) (𝓝 x) := by
    have := hl.tendsto; rwa [hx] at this
  have hline : ∀ t : ℝ, HasDerivAt (fun t : ℝ => x + t • v) v t := fun t => by
    simpa using ((hasDerivAt_id t).smul_const v).const_add x
  have e1 : deriv (fun t : ℝ => g (x + t • v)) =ᶠ[𝓝 0] fun t => fderiv ℝ g (x + t • v) v := by
    filter_upwards [hT.eventually hd] with t ht
    exact (ht.hasFDerivAt.comp_hasDerivAt t (hline t)).deriv
  have e2 : HasDerivAt (fun t : ℝ => fderiv ℝ g (x + t • v) v) (fderiv ℝ (fderiv ℝ g) x v v) 0 := by
    have h1 : HasFDerivAt (fderiv ℝ g) (fderiv ℝ (fderiv ℝ g) x) (x + (0 : ℝ) • v) := by rw [hx]; exact hd2.hasFDerivAt
    have h2 := h1.comp_hasDerivAt (0 : ℝ) (hline 0)
    exact h2.clm_apply (hasDerivAt_const (0 : ℝ) v) |>.congr_deriv (by simp)
  refine lowest_line (φ := fun t : ℝ => g (x + t • v)) ?_ (e2.congr_of_eventuallyEq e1) ?_
  · have h1 := hT.eventually hm
    filter_upwards [h1] with t ht
    rw [hx]; exact ht
  · have h1 : ContinuousAt g (x + (0 : ℝ) • v) := by rw [hx]; exact hd.self_of_nhds.continuousAt
    exact ContinuousAt.comp (f := fun t : ℝ => x + t • v) h1 hl

/-- **Weighed with a positive semidefinite `A`, second slopes none of which is negative add up to nothing negative.** -/
theorem weighed {A : Matrix (Fin 3) (Fin 3) ℝ} (hA : A.PosSemidef) {H : Space →L[ℝ] Space →L[ℝ] ℝ} (hH : ∀ v, 0 ≤ H v v) :
    0 ≤ ∑ i, ∑ j, A i j * H (axis i) (axis j) := by
  obtain ⟨B, rfl⟩ := CStarAlgebra.nonneg_iff_eq_star_mul_self.mp hA.nonneg
  have e : ∑ i, ∑ j, (star B * B) i j * H (axis i) (axis j) = ∑ k, H (∑ i, B k i • axis i) (∑ j, B k j • axis j) := by
    simp only [Matrix.mul_apply, Matrix.star_apply, star_trivial, map_sum, map_smul, sum_apply,
      smul_apply, smul_eq_mul, Finset.sum_mul, Finset.mul_sum]
    rw [Finset.sum_comm]
    simp only [Fin.sum_univ_three]
    ring
  rw [e]
  exact Finset.sum_nonneg fun k _ => hH _

end

end LCC28
