import LCC24_Shape
import LCC24_Volume
import LCC24_Clock

/-!
# LCC24, beyond the brief: "now" as the slice of largest volume with its far end given

1. Flat space, any shape: for every far time T there is exactly one slice of largest volume, and it is the flat one. Nothing is said about
   even slices, tests or singular points.
2. What a pull does: if the singular point at x0 pulls on an even slice with the number c, then lifting the slice by a small eta around x0
   changes its volume by c eta at first order. For the round slice that hangs on p this is 4 pi C eta. So no slice on which a point pulls is
   the largest, and an even slice is the largest exactly when no point pulls on it: the rule.
3. In any space-time with an even clock there is exactly one slice of largest volume for each far time: the moment of the clock.
Information only; adopts nothing; moves no gate word.
-/

open MeasureTheory Set Filter Topology Metric
open scoped ContDiff NNReal Gradient InnerProductSpace

namespace LCC24

set_option linter.unusedSectionVars false

noncomputable section

section general

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E] [CompleteSpace E]
  [MeasurableSpace E] [BorelSpace E]

/-- f has the largest volume with its far end given: no slice g that never outruns light and agrees with f outside a bounded region has more.
excess f g is the volume of g less that of f, per unit of space. -/
def Largest (f : E → ℝ) : Prop := ∀ g : E → ℝ, LipschitzWith 1 g → HasCompactSupport (fun x => g x - f x) → ∫ x, excess f g x ≤ 0

theorem excess_meas (f g : E → ℝ) : Measurable (excess f g) := by
  have h : ∀ k : E → ℝ, Measurable fun x => √(1 - ‖∇ k x‖ ^ 2) := fun k => by
    simp only [norm_grad]
    exact (measurable_const.sub ((measurable_fderiv ℝ k).norm.pow_const 2)).sqrt
  exact (h g).sub (h f)

theorem root_le_one (a : ℝ) : √(1 - a ^ 2) ≤ 1 := by
  rw [show (1 : ℝ) = √1 from Real.sqrt_one.symm]
  exact Real.sqrt_le_sqrt (by rw [Real.sqrt_one]; nlinarith [sq_nonneg a])

theorem root_eq_one {a : ℝ} (h : √(1 - a ^ 2) = 1) : a = 0 := by
  have h1 : 0 < 1 - a ^ 2 := Real.sqrt_pos.mp (by rw [h]; exact one_pos)
  have h2 := Real.sq_sqrt h1.le
  rw [h] at h2
  exact pow_eq_zero_iff two_ne_zero |>.mp (by linarith)

/-- a slice without slope, but for a set of no volume, is the flat one with its far time -/
theorem flat_of_no_slope [Nontrivial E] {f : E → ℝ} {K : ℝ≥0} {T : ℝ} (lf : LipschitzWith K f) (far : Tendsto f (cocompact E) (𝓝 T))
    {ε : ℝ} (hε : 0 < ε) (h0 : ∀ᵐ x, ε ≤ |f x - T| → fderiv ℝ f x = 0) (x : E) : |f x - T| ≤ ε := by
  have l0 : LipschitzWith K fun x => f x - T := LipschitzWith.of_dist_le_mul fun x y => by rw [dist_sub_right]; exact lf.dist_le_mul x y
  have l1 : LipschitzWith K fun x => T - f x := LipschitzWith.of_dist_le_mul fun x y => by rw [dist_sub_left]; exact lf.dist_le_mul x y
  have far0 : Tendsto (fun x => f x - T) (cocompact E) (𝓝 0) := by simpa using far.sub_const T
  have far1 : Tendsto (fun x => T - f x) (cocompact E) (𝓝 0) := by simpa using far0.neg
  have h1 : cut ε (fun x => f x - T) = 0 := by
    refine zero_of_no_slope (cut_lipschitz l0 ε) (cut_compact far0 hε) ?_
    filter_upwards [h0] with y hy
    rw [cut_fderiv l0.continuous]
    split_ifs with h2
    · rw [fderiv_sub_const]; exact hy (h2.le.trans (le_abs_self _))
    · rfl
  have h2 : cut ε (fun x => T - f x) = 0 := by
    refine zero_of_no_slope (cut_lipschitz l1 ε) (cut_compact far1 hε) ?_
    filter_upwards [h0] with y hy
    rw [cut_fderiv l1.continuous]
    split_ifs with h3
    · rw [fderiv_const_sub, hy (h3.le.trans (by rw [abs_sub_comm]; exact le_abs_self _)), neg_zero]
    · rfl
  have h3 : f x - T - ε ≤ 0 := by rw [← show cut ε (fun x => f x - T) x = 0 from congrFun h1 x]; exact le_max_left _ _
  have h4 : T - f x - ε ≤ 0 := by rw [← show cut ε (fun x => T - f x) x = 0 from congrFun h2 x]; exact le_max_left _ _
  rw [abs_le]; constructor <;> linarith

/-- **The largest slice is flat.** f: any slice that never outruns light, with the time T far away. If no change within a bounded region gives it
more volume, then f = T. Proof: cut f off at T + eps and T - eps; the cut slice has no less volume, and more unless f had no slope there. -/
theorem largest_is_flat [Nontrivial E] {f : E → ℝ} {T : ℝ} (lf : LipschitzWith 1 f) (far : Tendsto f (cocompact E) (𝓝 T))
    (h : Largest f) : f = fun _ => T := by
  have key : ∀ ε : ℝ, 0 < ε → ∀ x, |f x - T| ≤ ε := fun ε hε => by
    set g : E → ℝ := fun x => max (min (f x) (T + ε)) (T - ε) with hg
    have lg : LipschitzWith 1 g := (lf.min_const (T + ε)).max_const (T - ε)
    have hin : ∀ x, |f x - T| < ε → g =ᶠ[𝓝 x] f := fun x hx => by
      have h1 : ∀ᶠ y in 𝓝 x, |f y - T| < ε :=
        ((continuous_abs.comp (lf.continuous.sub continuous_const)).continuousAt).eventually (gt_mem_nhds hx)
      filter_upwards [h1] with y hy
      have := abs_lt.mp hy
      rw [hg]; simp only
      rw [min_eq_left (by linarith), max_eq_left (by linarith)]
    have hout : ∀ x, ε ≤ |f x - T| → fderiv ℝ g x = 0 := fun x hx => by
      rcases le_abs.mp hx with h1 | h1
      · refine IsLocalMax.fderiv_eq_zero (Eventually.of_forall fun y => ?_)
        rw [hg]; simp only
        rw [min_eq_right (by linarith : T + ε ≤ f x), max_eq_left (by linarith : T - ε ≤ T + ε)]
        exact max_le (min_le_right _ _) (by linarith)
      · refine IsLocalMin.fderiv_eq_zero (Eventually.of_forall fun y => ?_)
        rw [hg]; simp only
        rw [max_eq_right ((min_le_left _ _).trans (by linarith) : min (f x) (T + ε) ≤ T - ε)]
        exact le_max_right _ _
    have hc : HasCompactSupport fun x => g x - f x := by
      rw [hasCompactSupport_iff_eventuallyEq, coclosedCompact_eq_cocompact]
      have h1 : Tendsto (fun x => |f x - T|) (cocompact E) (𝓝 0) := by
        have := (far.sub_const T).abs; rwa [sub_self, abs_zero] at this
      filter_upwards [h1.eventually (gt_mem_nhds hε)] with x hx
      rw [(hin x hx).eq_of_nhds, sub_self]; rfl
    have hval : ∀ x, excess f g x = if ε ≤ |f x - T| then 1 - √(1 - ‖∇ f x‖ ^ 2) else 0 := fun x => by
      split_ifs with hx
      · rw [excess, norm_grad g, hout x hx, norm_zero]; norm_num
      · rw [excess, norm_grad g, (hin x (not_le.mp hx)).fderiv_eq, ← norm_grad, sub_self]
    have hnn : ∀ x, 0 ≤ excess f g x := fun x => by
      rw [hval]; split_ifs
      · linarith [root_le_one ‖∇ f x‖]
      · exact le_rfl
    have hint : Integrable (excess f g) := by
      have h1 : Integrable ((tsupport fun x => g x - f x).indicator fun _ => (1 : ℝ)) :=
        (integrable_indicator_iff (isClosed_tsupport _).measurableSet).mpr (integrableOn_const hc.measure_lt_top.ne)
      refine h1.mono' (excess_meas f g).aestronglyMeasurable (ae_of_all _ fun x => ?_)
      rw [Real.norm_of_nonneg (hnn x)]
      by_cases hx : x ∈ tsupport fun x => g x - f x
      · rw [indicator_of_mem hx, hval]
        split_ifs
        · linarith [Real.sqrt_nonneg (1 - ‖∇ f x‖ ^ 2)]
        · exact zero_le_one
      · rw [indicator_of_notMem hx, excess]
        have h2 : g =ᶠ[𝓝 x] f := by
          filter_upwards [notMem_tsupport_iff_eventuallyEq.mp hx] with y hy
          exact sub_eq_zero.mp hy
        rw [norm_grad g, h2.fderiv_eq, ← norm_grad, sub_self]
    have h0 := (integral_eq_zero_iff_of_nonneg hnn hint).mp (le_antisymm (h g lg hc) (integral_nonneg hnn))
    refine flat_of_no_slope lf far hε ?_
    filter_upwards [h0] with x hx h1
    have h2 : excess f g x = 0 := hx
    rw [hval, ite_eq_left h1] at h2
    have h3 := root_eq_one (by linarith : √(1 - ‖∇ f x‖ ^ 2) = 1)
    rw [norm_grad] at h3
    exact norm_eq_zero.mp h3
  funext x
  exact sub_eq_zero.mp (abs_eq_zero.mp (le_antisymm (le_of_forall_pos_le_add fun ε hε => by linarith [key ε hε x]) (abs_nonneg _)))

theorem flat_is_largest (T : ℝ) : Largest (fun _ : E => T) := fun g _ _ => by
  refine integral_nonpos fun x => ?_
  have h1 : ‖∇ (fun _ : E => T) x‖ = 0 := by rw [norm_grad, fderiv_const_apply, norm_zero]
  have h2 := root_le_one ‖∇ g x‖
  have h3 : √(1 - (0 : ℝ) ^ 2) = 1 := by norm_num
  simp only [excess, h1, h3, Pi.zero_apply]
  linarith

/-- **Now.** For every far time T there is exactly one slice of largest volume with its far end given. -/
theorem one_largest [Nontrivial E] (T : ℝ) :
    ∃! f : E → ℝ, LipschitzWith 1 f ∧ Tendsto f (cocompact E) (𝓝 T) ∧ Largest f :=
  ⟨fun _ => T, ⟨LipschitzWith.const' T, tendsto_const_nhds, flat_is_largest T⟩, fun _ h => largest_is_flat h.1 h.2.1 h.2.2⟩

/-! ## What a pull does to the volume -/

theorem root_along {a b : E} {η : ℝ} (h : ‖a + η • b‖ < 1) :
    HasDerivAt (fun η : ℝ => √(1 - ‖a + η • b‖ ^ 2)) (-⟪flux (a + η • b), b⟫_ℝ) η := by
  have h1 : HasDerivAt (fun η : ℝ => a + η • b) b η := by simpa using ((hasDerivAt_id η).smul_const b).const_add a
  have h0 := one_sub_sq_pos h
  refine ((h1.norm_sq.const_sub 1).sqrt h0.ne').congr_deriv ?_
  have := Real.sqrt_pos.mpr h0
  rw [flux, real_inner_smul_left]; field_simp

theorem flux_norm_le {v : E} {m : ℝ} (hm : m < 1) (h : ‖v‖ ≤ m) : ‖flux v‖ ≤ (√(1 - m ^ 2))⁻¹ := by
  have h0 := norm_nonneg v
  have hm2 : 0 < 1 - m ^ 2 := by nlinarith
  have h1 := Real.sqrt_pos.mpr hm2
  have h2 : √(1 - m ^ 2) ≤ √(1 - ‖v‖ ^ 2) := Real.sqrt_le_sqrt (by nlinarith)
  rw [flux, norm_smul, Real.norm_of_nonneg (inv_nonneg.mpr (Real.sqrt_nonneg _))]
  calc _ ≤ (√(1 - m ^ 2))⁻¹ * 1 := mul_le_mul (inv_anti₀ h1 h2) (by linarith) h0 (inv_nonneg.mpr h1.le)
    _ = _ := mul_one _

/-- **First order.** f: an even slice, twice smooth with K = 0 away from its singular places P, with the pulls c. phi: smooth, of bounded reach,
constant around each place in P. Then f + eta phi never outruns light for small eta, and the volume gained is (sum of c x phi(x)) eta at
first order. -/
theorem lift_rate {S : Set (E × ℝ)} {f : E → ℝ} (h : EvenSlice S f) {P : Finset E} (hP : ∀ x, (x, f x) ∈ S ↔ x ∈ P) {c : E → ℝ}
    (hc : Pulls P f c) {φ : E → ℝ} (h1 : ContDiff ℝ ∞ φ) (h2 : HasCompactSupport φ) (h3 : ∀ x ∈ P, φ =ᶠ[𝓝 x] fun _ => φ x) :
    (∃ δ : ℝ, 0 < δ ∧ ∀ η : ℝ, |η| < δ → LipschitzWith 1 fun x => f x + η * φ x) ∧
      HasDerivAt (fun η : ℝ => ∫ x, excess f (fun x => f x + η * φ x) x) (∑ x ∈ P, c x * φ x) 0 := by
  have hfin : {x | (x, f x) ∈ S}.Finite := P.finite_toSet.subset fun x hx => (hP x).mp hx
  have e := ((evenSlice_iff hfin).mp h).2.1
  have hS : ∀ x ∉ P, (x, f x) ∉ S := fun x hx h => hx ((hP x).mp h)
  have hφd : Differentiable ℝ φ := h1.differentiable (by simp)
  set K := tsupport fun x => fderiv ℝ φ x with hK
  have hKc : IsCompact K := h2.fderiv ℝ
  have hoff : ∀ x ∈ K, x ∉ P := fun x hx hxP => by
    refine notMem_tsupport_iff_eventuallyEq.mpr ?_ hx
    filter_upwards [(h3 x hxP).eventuallyEq_nhds] with y hy
    rw [hy.fderiv_eq, fderiv_const_apply]; rfl
  have hout : ∀ x ∉ K, ∇ φ x = 0 := fun x hx => by
    rw [← norm_eq_zero, norm_grad, show fderiv ℝ φ x = 0 from image_eq_zero_of_notMem_tsupport hx, norm_zero]
  obtain ⟨m, hm0, hm1, hm⟩ : ∃ m : ℝ, 0 ≤ m ∧ m < 1 ∧ ∀ x ∈ K, ‖∇ f x‖ ≤ m := by
    rcases K.eq_empty_or_nonempty with h0 | h0
    · exact ⟨0, le_rfl, one_pos, fun x hx => absurd hx (by rw [h0]; exact notMem_empty x)⟩
    · have hcont : ContinuousOn (fun x => ‖∇ f x‖) K := fun x hx =>
        ((grad_contDiffAt (h.smooth x (hS x (hoff x hx)))).continuousAt.norm).continuousWithinAt
      obtain ⟨x, hx, hmax⟩ := hKc.exists_isMaxOn h0 hcont
      exact ⟨‖∇ f x‖, norm_nonneg _, h.space x (hS x (hoff x hx)), fun y hy => hmax hy⟩
  obtain ⟨L, hL⟩ := (h1.continuous_fderiv (by simp)).bounded_above_of_compact_support (h2.fderiv ℝ)
  have hL0 : 0 ≤ L := (norm_nonneg _).trans (hL 0)
  have hLg : ∀ x, ‖∇ φ x‖ ≤ L := fun x => by rw [norm_grad]; exact hL x
  have hm2 : 0 < 1 - m := by linarith
  set δ := (1 - m) / (2 * (L + 1)) with hδ
  have hδ0 : 0 < δ := by positivity
  have hm'1 : (1 + m) / 2 < 1 := by linarith
  have hsmall : ∀ η : ℝ, |η| < δ → ∀ x ∈ K, ‖∇ f x + η • ∇ φ x‖ ≤ (1 + m) / 2 := fun η hη x hx => by
    have h5 : |η| * L ≤ δ * (L + 1) := mul_le_mul hη.le (by linarith) hL0 hδ0.le
    have h6 : δ * (L + 1) = (1 - m) / 2 := by rw [hδ]; field_simp
    have h7 : ‖η • ∇ φ x‖ ≤ |η| * L := by
      rw [norm_smul, Real.norm_eq_abs]; exact mul_le_mul_of_nonneg_left (hLg x) (abs_nonneg _)
    linarith [norm_add_le (∇ f x) (η • ∇ φ x), hm x hx]
  have hgrad : ∀ (η : ℝ) (x : E), ∇ (fun y => f y + η * φ y) x = ∇ f x + η • ∇ φ x := fun η x => by
    by_cases hx : x ∈ P
    · have h4 : (fun y => f y + η * φ y) =ᶠ[𝓝 x] fun y => f y + η * φ x := by
        filter_upwards [h3 x hx] with y hy
        rw [hy]
      rw [hout x fun h => hoff x h hx, smul_zero, add_zero]
      refine ext_inner_right ℝ fun v => ?_
      rw [inner_gradient_left, inner_gradient_left, h4.fderiv_eq, fderiv_add_const]
    · have h4 := ((h.smooth x (hS x hx)).differentiableAt (by norm_num)).hasFDerivAt.fun_add ((hφd x).hasFDerivAt.const_mul η)
      refine ext_inner_right ℝ fun v => ?_
      rw [inner_add_left, real_inner_smul_left, inner_gradient_left, inner_gradient_left, inner_gradient_left, h4.fderiv]
      rfl
  have hval : ∀ (η : ℝ) (x : E), excess f (fun y => f y + η * φ y) x
      = √(1 - ‖∇ f x + η • ∇ φ x‖ ^ 2) - √(1 - ‖∇ f x‖ ^ 2) := fun η x => by rw [excess, hgrad]
  constructor
  · refine ⟨δ, hδ0, fun η hη => ?_⟩
    have hs : Slice {q : E × ℝ | q.1 ∈ P} (fun x => f x + η * φ x) := by
      refine ⟨h.cont.add (continuous_const.mul h1.continuous), P.finite_toSet.countable, fun x hx => ?_, fun x hx => ?_⟩
      · exact ((h.smooth x (hS x hx)).differentiableAt (by norm_num)).add ((hφd x).const_mul η)
      · rw [hgrad]
        by_cases hxK : x ∈ K
        · exact (hsmall η hη x hxK).trans_lt hm'1
        · rw [hout x hxK, smul_zero, add_zero]; exact h.space x (hS x hx)
    exact hs.lipschitz
  · obtain ⟨K', hK'⟩ := h1.lipschitzWith_of_hasCompactSupport h2 (by simp)
    have hint : Integrable fun x => ⟪flux (∇ f x), ∇ φ x⟫_ℝ := by
      have h4 := test_integrable e.finite (locallyIntegrable_const (0 : ℝ)) hK' h2
      simpa only [inner_grad, zero_mul, add_zero] using h4
    have h4 := hasDerivAt_integral_of_dominated_loc_of_deriv_le (μ := (volume : Measure E)) (𝕜 := ℝ) (x₀ := (0 : ℝ))
      (F := fun η x => excess f (fun x => f x + η * φ x) x)
      (F' := fun η x => -⟪flux (∇ f x + η • ∇ φ x), ∇ φ x⟫_ℝ) (s := ball 0 δ)
      (bound := K.indicator fun _ => (√(1 - ((1 + m) / 2) ^ 2))⁻¹ * L) (ball_mem_nhds _ hδ0)
      (Eventually.of_forall fun η => (excess_meas _ _).aestronglyMeasurable) ?_ ?_ ?_ ?_ ?_
    · refine h4.2.congr_deriv ?_
      simp only [zero_smul, add_zero]
      rw [integral_neg, hc φ h1 h2, neg_neg]
    · refine (integrable_zero E ℝ volume).congr (ae_of_all _ fun x => ?_)
      change (0 : ℝ) = excess f (fun y => f y + 0 * φ y) x
      rw [hval, zero_smul, add_zero, sub_self]
    · simp only [zero_smul, add_zero]; exact hint.neg.aestronglyMeasurable
    · refine ae_of_all _ fun x η hη => ?_
      rw [mem_ball_zero_iff, Real.norm_eq_abs] at hη
      by_cases hx : x ∈ K
      · rw [indicator_of_mem hx, norm_neg]
        exact (norm_inner_le_norm _ _).trans (mul_le_mul (flux_norm_le hm'1 (hsmall η hη x hx)) (hLg x) (norm_nonneg _)
          (inv_nonneg.mpr (Real.sqrt_nonneg _)))
      · rw [indicator_of_notMem hx, hout x hx, inner_zero_right, neg_zero, norm_zero]
    · exact (integrable_indicator_iff hKc.measurableSet).mpr (integrableOn_const hKc.measure_lt_top.ne)
    · refine ae_of_all _ fun x η hη => ?_
      rw [mem_ball_zero_iff, Real.norm_eq_abs] at hη
      simp only [hval]
      by_cases hx : x ∈ K
      · exact (root_along ((hsmall η hη x hx).trans_lt hm'1)).sub_const _
      · simp only [hout x hx, smul_zero, add_zero, inner_zero_right, neg_zero]
        exact hasDerivAt_const _ _

/-- a smooth function that is one around x and zero around the other places, between zero and one -/
theorem lift_bump (P : Finset E) (x : E) : ∃ φ : E → ℝ, ContDiff ℝ ∞ φ ∧ HasCompactSupport φ ∧ (∀ y, 0 ≤ φ y) ∧
    φ =ᶠ[𝓝 x] (fun _ => 1) ∧ ∀ y ∈ P, y ≠ x → φ =ᶠ[𝓝 y] fun _ => 0 := by
  have h1 : ((P : Set E) \ {x})ᶜ ∈ 𝓝 x := (P.finite_toSet.sdiff).isClosed.isOpen_compl.mem_nhds fun h => h.2 rfl
  obtain ⟨δ, hδ, hb⟩ := Metric.mem_nhds_iff.mp h1
  let b : ContDiffBump x := ⟨δ / 4, δ / 2, by positivity, by linarith⟩
  refine ⟨b, b.contDiff, b.hasCompactSupport, fun _ => b.nonneg, b.eventuallyEq_one, fun y hy hne => ?_⟩
  refine notMem_tsupport_iff_eventuallyEq.mp fun h => ?_
  rw [b.tsupport_eq] at h
  exact hb (closedBall_subset_ball (by change δ / 2 < δ; linarith) h) ⟨hy, hne⟩

/-- **A slice on which a singular point pulls is never the largest.** If the pull of x0 is positive a small lift around x0, if it is negative a
small lowering, gives a slice with more volume, the same far away. -/
theorem pulled_not_largest {S : Set (E × ℝ)} {f : E → ℝ} (h : EvenSlice S f) {P : Finset E} (hP : ∀ x, (x, f x) ∈ S ↔ x ∈ P) {c : E → ℝ}
    (hc : Pulls P f c) {x₀ : E} (hx₀ : x₀ ∈ P) (hne : c x₀ ≠ 0) :
    ∃ (η : ℝ) (φ : E → ℝ), 0 < η * c x₀ ∧ ContDiff ℝ ∞ φ ∧ HasCompactSupport φ ∧ (∀ x, 0 ≤ φ x) ∧ φ x₀ = 1 ∧
      LipschitzWith 1 (fun x => f x + η * φ x) ∧ 0 < ∫ x, excess f (fun x => f x + η * φ x) x := by
  obtain ⟨φ, h1, h2, h3, h4, h5⟩ := lift_bump P x₀
  have h6 : φ x₀ = 1 := h4.eq_of_nhds
  have h7 : ∀ x ∈ P, φ =ᶠ[𝓝 x] fun _ => φ x := fun x hx => by
    rcases eq_or_ne x x₀ with rfl | hx1
    · rw [h6]; exact h4
    · rw [(h5 x hx hx1).eq_of_nhds]; exact h5 x hx hx1
  obtain ⟨⟨δ, hδ, hl⟩, hd⟩ := lift_rate h hP hc h1 h2 h7
  have h8 : ∑ x ∈ P, c x * φ x = c x₀ := by
    rw [Finset.sum_eq_single_of_mem x₀ hx₀ fun y hy hy1 => by rw [(h5 y hy hy1).eq_of_nhds, mul_zero], h6, mul_one]
  rw [h8] at hd
  have h9 := hasDerivAt_iff_tendsto_slope_zero.mp hd
  have h10 : ∫ x, excess f (fun x => f x + (0 : ℝ) * φ x) x = 0 := by
    refine integral_eq_zero_of_ae (ae_of_all _ fun x => ?_)
    have : (fun y => f y + (0 : ℝ) * φ y) = f := funext fun y => by rw [zero_mul, add_zero]
    rw [this, excess, sub_self]; rfl
  simp only [zero_add, h10, sub_zero, smul_eq_mul] at h9
  have h11 := (h9.mul_const (c x₀)).eventually (lt_mem_nhds (mul_self_pos.mpr hne))
  -- a small step in the direction of the pull
  have h12 : Tendsto (fun s : ℝ => s * c x₀) (𝓝[>] 0) (𝓝[≠] 0) := by
    refine tendsto_nhdsWithin_iff.mpr ⟨?_, ?_⟩
    · have : Tendsto (fun s : ℝ => s * c x₀) (𝓝 0) (𝓝 (0 * c x₀)) := tendsto_id.mul_const _
      rw [zero_mul] at this
      exact this.mono_left nhdsWithin_le_nhds
    · filter_upwards [self_mem_nhdsWithin] with s hs using mul_ne_zero (ne_of_gt hs) hne
  have h13 : ∀ᶠ t in 𝓝[≠] (0 : ℝ), |t| < δ := by
    filter_upwards [nhdsWithin_le_nhds (ball_mem_nhds (0 : ℝ) hδ)] with t ht
    rwa [mem_ball_zero_iff, Real.norm_eq_abs] at ht
  obtain ⟨s, ⟨hs1, hs2⟩, hs0⟩ := ((h12.eventually (h11.and h13)).and self_mem_nhdsWithin).exists
  have hs : (0 : ℝ) < s := hs0
  refine ⟨s * c x₀, φ, ?_, h1, h2, h3, h6, hl _ hs2, ?_⟩
  · rw [mul_assoc]; exact mul_pos hs (mul_self_pos.mpr hne)
  · have h14 : (s * c x₀)⁻¹ * (∫ x, excess f (fun x => f x + s * c x₀ * φ x) x) * c x₀
        = (∫ x, excess f (fun x => f x + s * c x₀ * φ x) x) / s := by field_simp
    rw [h14] at hs1
    exact (div_pos_iff_of_pos_right hs).mp hs1

/-- **The rule is: largest volume.** An even slice with a far time is the largest with its far end given exactly when no singular point pulls
on it, and then it is the flat one. -/
theorem largest_iff_no_pull [Nontrivial E] {S : Set (E × ℝ)} {f : E → ℝ} {T : ℝ} (h : EvenSlice S f) {P : Finset E}
    (hP : ∀ x, (x, f x) ∈ S ↔ x ∈ P) {c : E → ℝ} (hc : Pulls P f c) (far : Tendsto f (cocompact E) (𝓝 T)) :
    (Largest f ↔ ∀ x ∈ P, c x = 0) ∧ (Largest f ↔ f = fun _ => T) := by
  have hfin : {x | (x, f x) ∈ S}.Finite := P.finite_toSet.subset fun x hx => (hP x).mp hx
  have h5 := (evenSlice_iff hfin).mp h
  have h1 : (∀ x ∈ P, c x = 0) → f = fun _ => T := fun h0 => with_rule_flat h5.1 ((rule_iff_no_pulls hc h5.2.1.finite).mpr h0) far
  have h2 : Largest f → ∀ x ∈ P, c x = 0 := fun hL x hx => by
    by_contra hne
    obtain ⟨η, φ, -, -, h6, -, -, h7, h8⟩ := pulled_not_largest h hP hc hx hne
    have h10 : (fun x => f x + η * φ x - f x) = fun x => η * φ x := funext fun x => by ring
    have h9 := hL _ h7 (by rw [h10]; exact h6.mul_left (f := fun _ => η))
    linarith
  have h3 : (f = fun _ => T) → Largest f := fun h0 => h0 ▸ flat_is_largest T
  exact ⟨⟨h2, fun h0 => h3 (h1 h0)⟩, ⟨fun hL => h1 (h2 hL), h3⟩⟩

/-! ## Any space-time with an even clock

Nothing is asked here on how fast N and H change, so a point that forms in a collapse is not shut out. -/

variable {N : ℝ → E → ℝ} {H : ℝ → E → E →L[ℝ] E}

/-- at almost every place no slice has more volume than the moment T, and as much only where it has no slope -/
theorem place_by_place (h : EvenMoments N H) (f : E → ℝ) (T : ℝ) : ∀ᵐ x, 0 ≤ volAt N H (f x) x (∇ f x) ∧
    volAt N H (f x) x (∇ f x) ≤ dens H T x ∧ (volAt N H (f x) x (∇ f x) = dens H T x → fderiv ℝ f x = 0) := by
  filter_upwards [h.rate, h.pos, h.full, h.even] with x h1 h2 h3 h4
  have h5 : 0 < dens H T x := by rw [dens]; exact one_div_pos.mpr (Real.sqrt_pos.mpr (h3 _))
  have h7 := steep_nonneg (N := N) (h2 (f x)) (∇ f x)
  have h8 : √(1 - steep N H (f x) x (∇ f x)) ≤ 1 := by
    rw [Real.sqrt_le_left zero_le_one]; linarith
  have h9 : volAt N H (f x) x (∇ f x) = dens H T x * √(1 - steep N H (f x) x (∇ f x)) := by rw [volAt, h4 (f x) T]
  rw [h9]
  refine ⟨mul_nonneg h5.le (Real.sqrt_nonneg _), mul_le_of_le_one_right h5.le h8, fun h10 => ?_⟩
  have h11 : √(1 - steep N H (f x) x (∇ f x)) = 1 := mul_left_cancel₀ h5.ne' (by rw [h10, mul_one])
  have h12 : 0 < 1 - steep N H (f x) x (∇ f x) := Real.sqrt_pos.mp (by rw [h11]; exact one_pos)
  have h13 := Real.sq_sqrt h12.le
  rw [h11] at h13
  by_contra h14
  have h15 : ∇ f x ≠ 0 := fun h => h14 (by rw [← norm_eq_zero, ← norm_grad, h, norm_zero])
  have h16 : 0 < steep N H (f x) x (∇ f x) := mul_pos (pow_pos (h1 _) 2) (h2 _ _ h15)
  linarith

theorem volAt_flat (t : ℝ) (x : E) : volAt N H t x 0 = dens H t x := by
  rw [volAt, steep, map_zero, inner_zero_left, mul_zero, sub_zero, Real.sqrt_one, mul_one]

/-- **The moment of an even clock is the largest slice.** (N, H): a clock whose moments are even slices, any shape, any matter. f: any slice,
even or not, hanging on singular points or not, with the time T far away. Where its volume can be compared with that of the moment T it is
smaller, unless f is that moment. -/
theorem moment_is_largest [Nontrivial E] (h : EvenMoments N H) {f : E → ℝ} {K : ℝ≥0} {T : ℝ}
    (lf : LipschitzWith K f) (far : Tendsto f (cocompact E) (𝓝 T))
    (hD : Integrable fun x => volAt N H (f x) x (∇ f x) - volAt N H T x 0) :
    ∫ x, (volAt N H (f x) x (∇ f x) - volAt N H T x 0) ≤ 0 ∧
      (∫ x, (volAt N H (f x) x (∇ f x) - volAt N H T x 0) = 0 ↔ f = fun _ => T) := by
  simp only [volAt_flat] at hD ⊢
  have h0 := place_by_place h f T
  have hneg : ∫ x, (volAt N H (f x) x (∇ f x) - dens H T x) = -∫ x, (dens H T x - volAt N H (f x) x (∇ f x)) := by
    rw [← integral_neg]; refine integral_congr_ae (ae_of_all _ fun x => ?_); simp only; ring
  have hD' : Integrable fun x => dens H T x - volAt N H (f x) x (∇ f x) := by
    refine hD.neg.congr (ae_of_all _ fun x => ?_); simp only [Pi.neg_apply]; ring
  have h1 : ∀ᵐ x, 0 ≤ dens H T x - volAt N H (f x) x (∇ f x) := h0.mono fun x hx => sub_nonneg.mpr hx.2.1
  refine ⟨by rw [hneg]; exact neg_nonpos.mpr (integral_nonneg_of_ae h1), fun h2 => ?_, fun h2 => ?_⟩
  · rw [hneg, neg_eq_zero] at h2
    have h3 := (integral_eq_zero_iff_of_nonneg_ae h1 hD').mp h2
    have h4 : ∀ᵐ x, fderiv ℝ f x = 0 := by
      filter_upwards [h0, h3] with x h5 h6 using h5.2.2 (sub_eq_zero.mp h6).symm
    funext x
    refine sub_eq_zero.mp (abs_eq_zero.mp (le_antisymm (le_of_forall_pos_le_add fun ε hε => ?_) (abs_nonneg _)))
    rw [zero_add]
    exact flat_of_no_slope lf far hε (h4.mono fun x hx _ => hx) x
  · subst h2
    have h3 : ∀ x : E, ∇ (fun _ : E => T) x = 0 := fun x => by rw [← norm_eq_zero, norm_grad, fderiv_const_apply, norm_zero]
    simp only [h3, volAt_flat, sub_self, integral_zero]

/-- a slice t = f(x) of the space-time (N, H): of bounded slope over the clock's places, nowhere faster than light, with a volume -/
structure SliceIn (N : ℝ → E → ℝ) (H : ℝ → E → E →L[ℝ] E) (f : E → ℝ) : Prop where
  lip : ∃ K, LipschitzWith K f
  space : ∀ᵐ x, steep N H (f x) x (∇ f x) ≤ 1
  meas : AEStronglyMeasurable (fun x => volAt N H (f x) x (∇ f x)) volume

/-- f has the largest volume with its far end given: no slice that agrees with it outside a bounded region has more -/
def LargestIn (N : ℝ → E → ℝ) (H : ℝ → E → E →L[ℝ] E) (f : E → ℝ) : Prop := ∀ g : E → ℝ, SliceIn N H g →
  HasCompactSupport (fun x => g x - f x) → ∫ x, (volAt N H (g x) x (∇ g x) - volAt N H (f x) x (∇ f x)) ≤ 0

/-- a largest slice with the time T far away is the moment T of the clock -/
theorem largest_is_moment [Nontrivial E] (h : EvenMoments N H) {T : ℝ} (hd : LocallyIntegrable (dens H T) volume) {f : E → ℝ}
    (hf : SliceIn N H f) (far : Tendsto f (cocompact E) (𝓝 T)) (hL : LargestIn N H f) : f = fun _ => T := by
  obtain ⟨K, lf⟩ := hf.lip
  have key : ∀ ε : ℝ, 0 < ε → ∀ x, |f x - T| ≤ ε := fun ε hε => by
    set g : E → ℝ := fun x => max (min (f x) (T + ε)) (T - ε) with hg
    have lg : LipschitzWith K g := (lf.min_const (T + ε)).max_const (T - ε)
    have hin : ∀ x, |f x - T| < ε → g =ᶠ[𝓝 x] f := fun x hx => by
      have h1 : ∀ᶠ y in 𝓝 x, |f y - T| < ε :=
        ((continuous_abs.comp (lf.continuous.sub continuous_const)).continuousAt).eventually (gt_mem_nhds hx)
      filter_upwards [h1] with y hy
      have := abs_lt.mp hy
      rw [hg]; simp only
      rw [min_eq_left (by linarith), max_eq_left (by linarith)]
    have hout : ∀ x, ε ≤ |f x - T| → fderiv ℝ g x = 0 := fun x hx => by
      rcases le_abs.mp hx with h1 | h1
      · refine IsLocalMax.fderiv_eq_zero (Eventually.of_forall fun y => ?_)
        rw [hg]; simp only
        rw [min_eq_right (by linarith : T + ε ≤ f x), max_eq_left (by linarith : T - ε ≤ T + ε)]
        exact max_le (min_le_right _ _) (by linarith)
      · refine IsLocalMin.fderiv_eq_zero (Eventually.of_forall fun y => ?_)
        rw [hg]; simp only
        rw [max_eq_right ((min_le_left _ _).trans (by linarith) : min (f x) (T + ε) ≤ T - ε)]
        exact le_max_right _ _
    have hsame : ∀ x, g =ᶠ[𝓝 x] f → volAt N H (g x) x (∇ g x) = volAt N H (f x) x (∇ f x) := fun x hx => by
      have h1 : ∇ g x = ∇ f x := ext_inner_right ℝ fun v => by rw [inner_gradient_left, inner_gradient_left, hx.fderiv_eq]
      rw [hx.eq_of_nhds, h1]
    have hflat : ∀ x, ε ≤ |f x - T| → ∇ g x = 0 := fun x hx => by rw [← norm_eq_zero, norm_grad, hout x hx, norm_zero]
    have hc : HasCompactSupport fun x => g x - f x := by
      rw [hasCompactSupport_iff_eventuallyEq, coclosedCompact_eq_cocompact]
      have h1 : Tendsto (fun x => |f x - T|) (cocompact E) (𝓝 0) := by
        have := (far.sub_const T).abs; rwa [sub_self, abs_zero] at this
      filter_upwards [h1.eventually (gt_mem_nhds hε)] with x hx
      rw [(hin x hx).eq_of_nhds, sub_self]; rfl
    set A : Set E := {x | ε ≤ |f x - T|} with hA
    have hAm : MeasurableSet A := (isClosed_le continuous_const (continuous_abs.comp (lf.continuous.sub continuous_const))).measurableSet
    have hval : ∀ᵐ x, volAt N H (g x) x (∇ g x) = A.indicator (dens H T) x + Aᶜ.indicator (fun x => volAt N H (f x) x (∇ f x)) x := by
      filter_upwards [h.even] with x h1
      by_cases hx : x ∈ A
      · rw [indicator_of_mem hx, indicator_of_notMem (notMem_compl_iff.mpr hx), add_zero, hflat x hx, volAt_flat, h1 _ T]
      · rw [indicator_of_notMem hx, indicator_of_mem (mem_compl hx), zero_add, hsame x (hin x (not_le.mp hx))]
    have hs : SliceIn N H g := by
      refine ⟨⟨K, lg⟩, ?_, ?_⟩
      · filter_upwards [hf.space] with x h1
        by_cases hx : x ∈ A
        · rw [hflat x hx, steep, map_zero, inner_zero_left, mul_zero]; exact zero_le_one
        · have h2 := hin x (not_le.mp hx)
          have h3 : ∇ g x = ∇ f x := ext_inner_right ℝ fun v => by rw [inner_gradient_left, inner_gradient_left, h2.fderiv_eq]
          rw [h2.eq_of_nhds, h3]; exact h1
      · exact ((hd.aestronglyMeasurable.indicator hAm).add (hf.meas.indicator hAm.compl)).congr (hval.mono fun x hx => hx.symm)
    have h0 := place_by_place h f T
    have hdiff : ∀ᵐ x, volAt N H (g x) x (∇ g x) - volAt N H (f x) x (∇ f x)
        = A.indicator (fun x => dens H T x - volAt N H (f x) x (∇ f x)) x := by
      filter_upwards [hval] with x h1
      rw [h1]
      by_cases hx : x ∈ A
      · rw [indicator_of_mem hx, indicator_of_mem hx, indicator_of_notMem (notMem_compl_iff.mpr hx), add_zero]
      · rw [indicator_of_notMem hx, indicator_of_notMem hx, indicator_of_mem (mem_compl hx), zero_add, sub_self]
    have hnn : ∀ᵐ x, 0 ≤ volAt N H (g x) x (∇ g x) - volAt N H (f x) x (∇ f x) := by
      filter_upwards [hdiff, h0] with x h1 h2
      rw [h1]
      by_cases hx : x ∈ A
      · rw [indicator_of_mem hx]; linarith [h2.2.1]
      · rw [indicator_of_notMem hx]
    have hint : Integrable fun x => volAt N H (g x) x (∇ g x) - volAt N H (f x) x (∇ f x) := by
      have h1 : Integrable ((tsupport fun x => g x - f x).indicator (dens H T)) :=
        (integrable_indicator_iff (isClosed_tsupport _).measurableSet).mpr (hd.integrableOn_isCompact hc)
      refine h1.mono' (hs.meas.sub hf.meas) ?_
      filter_upwards [hnn, h0, place_by_place h g T] with x h2 h3 h4
      rw [Real.norm_of_nonneg h2]
      by_cases hx : x ∈ tsupport fun x => g x - f x
      · rw [indicator_of_mem hx]; linarith [h3.1, h4.2.1]
      · rw [indicator_of_notMem hx]
        have h5 : g =ᶠ[𝓝 x] f := by
          filter_upwards [notMem_tsupport_iff_eventuallyEq.mp hx] with y hy
          exact sub_eq_zero.mp hy
        rw [hsame x h5, sub_self]
    have h1 := (integral_eq_zero_iff_of_nonneg_ae hnn hint).mp (le_antisymm (hL g hs hc) (integral_nonneg_of_ae hnn))
    refine flat_of_no_slope lf far hε ?_
    filter_upwards [h1, hdiff, h0] with x h2 h3 h4 h5
    have h6 : volAt N H (g x) x (∇ g x) - volAt N H (f x) x (∇ f x) = 0 := h2
    rw [h3, indicator_of_mem (show x ∈ A from h5)] at h6
    exact h4.2.2 (sub_eq_zero.mp h6).symm
  funext x
  exact sub_eq_zero.mp (abs_eq_zero.mp (le_antisymm (le_of_forall_pos_le_add fun ε hε => by linarith [key ε hε x]) (abs_nonneg _)))

/-- **Now, in any space-time with an even clock.** "Now is the slice of largest volume with its far end given" picks exactly one slice for each
far time T: the moment T of the clock. Any shape, any matter, singular points at any places of no volume, no bound on how fast lengths and
rate change. Asked: each moment of the clock is an even slice, and the moment T has a finite volume in every bounded piece. -/
theorem one_largest_in [Nontrivial E] (h : EvenMoments N H) {T : ℝ} (hd : LocallyIntegrable (dens H T) volume) :
    ∃! f : E → ℝ, SliceIn N H f ∧ Tendsto f (cocompact E) (𝓝 T) ∧ LargestIn N H f := by
  have h0 : ∀ x : E, ∇ (fun _ : E => T) x = 0 := fun x => by rw [← norm_eq_zero, norm_grad, fderiv_const_apply, norm_zero]
  refine ⟨fun _ => T, ⟨⟨⟨0, LipschitzWith.const T⟩, ae_of_all _ fun x => ?_, ?_⟩, tendsto_const_nhds, fun g _ _ => ?_⟩,
    fun f hf => largest_is_moment h hd hf.1 hf.2.1 hf.2.2⟩
  · rw [h0, steep, map_zero, inner_zero_left, mul_zero]; exact zero_le_one
  · simp only [h0, volAt_flat]; exact hd.aestronglyMeasurable
  · refine integral_nonpos_of_ae ?_
    filter_upwards [place_by_place h g T] with x hx
    rw [h0, volAt_flat]
    exact sub_nonpos.mpr hx.2.1

end general

/-! ## The round slice that hangs on p -/

/-- **4 pi C eta.** The slice that hangs on p, with the far time T and the pull C = (T/A0)^2 (with the sign of T). phi: smooth, of bounded reach,
one around the centre. Lifted by eta phi the slice gains the volume 4 pi C eta at first order. -/
theorem lift_rate_hang {T : ℝ} {φ : Space → ℝ} (h1 : ContDiff ℝ ∞ φ) (h2 : HasCompactSupport φ) (h3 : φ =ᶠ[𝓝 0] fun _ => 1) :
    HasDerivAt (fun η : ℝ => ∫ x, excess (around (hang T)) (fun x => around (hang T) x + η * φ x) x)
      (4 * Real.pi * (T / A0 * |T / A0|)) 0 := by
  have hP : ∀ x : Space, (x, around (hang T) x) ∈ ({p} : Set (Space × ℝ)) ↔ x ∈ ({0} : Finset Space) := fun x => by
    rw [passes_p, Finset.mem_singleton]
    exact ⟨fun h => h.1, fun h => ⟨h, by rw [around, norm_zero, hang_centre]⟩⟩
  have h4 := (lift_rate (hang_evenSlice T) hP (hang_pulls T) h1 h2 fun x hx => by
    rw [Finset.mem_singleton.mp hx, h3.eq_of_nhds]; exact h3).2
  rw [Finset.sum_singleton, h3.eq_of_nhds, mul_one] at h4
  exact h4

end

end LCC24

#print axioms LCC24.excess_meas
#print axioms LCC24.root_le_one
#print axioms LCC24.root_eq_one
#print axioms LCC24.flat_of_no_slope
#print axioms LCC24.largest_is_flat
#print axioms LCC24.flat_is_largest
#print axioms LCC24.one_largest
#print axioms LCC24.root_along
#print axioms LCC24.flux_norm_le
#print axioms LCC24.lift_rate
#print axioms LCC24.lift_bump
#print axioms LCC24.pulled_not_largest
#print axioms LCC24.largest_iff_no_pull
#print axioms LCC24.place_by_place
#print axioms LCC24.volAt_flat
#print axioms LCC24.moment_is_largest
#print axioms LCC24.largest_is_moment
#print axioms LCC24.one_largest_in
#print axioms LCC24.lift_rate_hang
