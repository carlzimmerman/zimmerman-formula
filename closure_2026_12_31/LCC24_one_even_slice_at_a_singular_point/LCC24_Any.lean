import LCC24_Tools

/-!
# LCC24, part B: even slices of any shape in flat space-time, with any number of singular points

E is space: any real inner product space of finite dimension (three-dimensional space is `EuclideanSpace ℝ (Fin 3)`). `CompleteSpace E`
holds by itself in finite dimension; Lean wants it named. A slice is a graph t = f(x).
Information only; adopts nothing; moves no gate word.
-/

open MeasureTheory Set Filter Topology Metric
open scoped ContDiff NNReal Gradient InnerProductSpace

namespace LCC24

set_option linter.unusedSectionVars false

noncomputable section

/-! ## B1 and B2: the two inequalities -/

section algebra

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

/-- A(v) = v / sqrt(1 - v^2) -/
def flux (v : E) : E := (√(1 - ‖v‖ ^ 2))⁻¹ • v

theorem flux_zero : flux (0 : E) = 0 := by simp [flux]

/-- A is monotone, and by at least as much as the identity -/
theorem flux_strong {v w : E} (hv : ‖v‖ < 1) (hw : ‖w‖ < 1) : ‖v - w‖ ^ 2 ≤ ⟪flux v - flux w, v - w⟫_ℝ := by
  have hv1 : 0 < 1 - ‖v‖ ^ 2 := by nlinarith [norm_nonneg v]
  have hw1 : 0 < 1 - ‖w‖ ^ 2 := by nlinarith [norm_nonneg w]
  have hsv := Real.sqrt_pos.mpr hv1
  have hsw := Real.sqrt_pos.mpr hw1
  have ha : 1 ≤ (√(1 - ‖v‖ ^ 2))⁻¹ :=
    (one_le_inv₀ hsv).mpr (Real.sqrt_le_one.mpr (by nlinarith [sq_nonneg ‖v‖]))
  have hb : 1 ≤ (√(1 - ‖w‖ ^ 2))⁻¹ :=
    (one_le_inv₀ hsw).mpr (Real.sqrt_le_one.mpr (by nlinarith [sq_nonneg ‖w‖]))
  have hmono : 0 ≤ ((√(1 - ‖v‖ ^ 2))⁻¹ - (√(1 - ‖w‖ ^ 2))⁻¹) * (‖v‖ ^ 2 - ‖w‖ ^ 2) := by
    rcases le_total (‖v‖ ^ 2) (‖w‖ ^ 2) with h | h
    · exact mul_nonneg_of_nonpos_of_nonpos
        (sub_nonpos.mpr (inv_anti₀ hsw (Real.sqrt_le_sqrt (by linarith)))) (by linarith)
    · exact mul_nonneg (sub_nonneg.mpr (inv_anti₀ hsv (Real.sqrt_le_sqrt (by linarith)))) (by linarith)
  have e2 : ‖v - w‖ ^ 2 = ‖v‖ ^ 2 - 2 * ⟪v, w⟫_ℝ + ‖w‖ ^ 2 := norm_sub_sq_real v w
  have h1 : 0 ≤ ((√(1 - ‖v‖ ^ 2))⁻¹ + (√(1 - ‖w‖ ^ 2))⁻¹ - 2) * (‖v‖ ^ 2 - 2 * ⟪v, w⟫_ℝ + ‖w‖ ^ 2) :=
    mul_nonneg (by linarith) (e2 ▸ sq_nonneg _)
  have e : ⟪flux v - flux w, v - w⟫_ℝ = (√(1 - ‖v‖ ^ 2))⁻¹ * (‖v‖ ^ 2 - ⟪v, w⟫_ℝ)
      - (√(1 - ‖w‖ ^ 2))⁻¹ * (⟪v, w⟫_ℝ - ‖w‖ ^ 2) := by
    simp only [flux, inner_sub_left, inner_sub_right, real_inner_smul_left, real_inner_self_eq_norm_sq, real_inner_comm v w]
    ring
  rw [e, e2]
  nlinarith [h1, hmono]

/-- **B1.** A is strictly monotone on the open unit ball. -/
theorem flux_monotone {v w : E} (hv : ‖v‖ < 1) (hw : ‖w‖ < 1) (h : v ≠ w) : 0 < ⟪flux v - flux w, v - w⟫_ℝ :=
  lt_of_lt_of_le (by have := norm_pos_iff.mpr (sub_ne_zero.mpr h); positivity) (flux_strong hv hw)

/-- the tangent inequality with what it leaves over: half the square of the difference -/
theorem tangent_strong {v w : E} (hv : ‖v‖ < 1) (hw : ‖w‖ ≤ 1) :
    √(1 - ‖w‖ ^ 2) + ‖w - v‖ ^ 2 / 2 ≤ √(1 - ‖v‖ ^ 2) - ⟪flux v, w - v⟫_ℝ := by
  have hv1 : 0 < 1 - ‖v‖ ^ 2 := by nlinarith [norm_nonneg v]
  have hw1 : 0 ≤ 1 - ‖w‖ ^ 2 := by nlinarith [norm_nonneg w]
  have hc := Real.sqrt_pos.mpr hv1
  have hc2 := Real.sq_sqrt hv1.le
  have hd2 := Real.sq_sqrt hw1
  have hc1 : √(1 - ‖v‖ ^ 2) ≤ 1 := Real.sqrt_le_one.mpr (by nlinarith [sq_nonneg ‖v‖])
  have e2 : ‖w - v‖ ^ 2 = ‖w‖ ^ 2 - 2 * ⟪v, w⟫_ℝ + ‖v‖ ^ 2 := by rw [norm_sub_sq_real, real_inner_comm]
  have e : √(1 - ‖v‖ ^ 2) * ⟪flux v, w - v⟫_ℝ = ⟪v, w⟫_ℝ - ‖v‖ ^ 2 := by
    rw [flux, real_inner_smul_left, ← mul_assoc, mul_inv_cancel₀ hc.ne', one_mul, inner_sub_right, real_inner_self_eq_norm_sq]
  refine le_of_mul_le_mul_left ?_ hc
  have h1 : √(1 - ‖v‖ ^ 2) * ‖w - v‖ ^ 2 ≤ 1 * ‖w - v‖ ^ 2 := mul_le_mul_of_nonneg_right hc1 (sq_nonneg _)
  have h2 := sq_nonneg (√(1 - ‖v‖ ^ 2) - √(1 - ‖w‖ ^ 2))
  rw [mul_sub, e]
  nlinarith [h1, h2]

/-- **B2.** The volume function lies below its tangent: for abs v < 1 and abs w <= 1. -/
theorem tangent {v w : E} (hv : ‖v‖ < 1) (hw : ‖w‖ ≤ 1) : √(1 - ‖w‖ ^ 2) ≤ √(1 - ‖v‖ ^ 2) - ⟪flux v, w - v⟫_ℝ := by
  have := tangent_strong hv hw
  have := sq_nonneg ‖w - v‖
  linarith

/-- **B2, strict.** -/
theorem tangent_lt {v w : E} (hv : ‖v‖ < 1) (hw : ‖w‖ ≤ 1) (h : w ≠ v) :
    √(1 - ‖w‖ ^ 2) < √(1 - ‖v‖ ^ 2) - ⟪flux v, w - v⟫_ℝ := by
  have h1 := tangent_strong hv hw
  have h2 : 0 < ‖w - v‖ ^ 2 := by have := norm_pos_iff.mpr (sub_ne_zero.mpr h); positivity
  linarith

end algebra

/-! ## Slices, and the equation with and without the rule -/

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E] [CompleteSpace E]
  [MeasurableSpace E] [BorelSpace E]

/-- A slice t = f(x) in flat space-time in which the events of S (pairs of place and time) are singular. S may be any set: single events,
or whole lines of them for points that stay singular. The slice has no jump anywhere, passes through at most countably many events of S,
and has a slope of size below one wherever it does not pass through one. -/
structure Slice (S : Set (E × ℝ)) (f : E → ℝ) : Prop where
  cont : Continuous f
  few : {x | (x, f x) ∈ S}.Countable
  diff : ∀ x, (x, f x) ∉ S → DifferentiableAt ℝ f x
  space : ∀ x, (x, f x) ∉ S → ‖∇ f x‖ < 1

/-- **The equation of an even slice with the rule.** div A(grad f) = 0, tested with every smooth phi of bounded reach. phi need not be
zero at a singular event: each such event counts as part of the slice. That A(grad f) has a finite amount in every bounded piece is
asked so that the integrals mean something. -/
structure EvenWithRule (f : E → ℝ) : Prop where
  finite : LocallyIntegrable (fun x => flux (∇ f x)) volume
  tested : ∀ φ : E → ℝ, ContDiff ℝ ∞ φ → HasCompactSupport φ → ∫ x, ⟪flux (∇ f x), ∇ φ x⟫_ℝ = 0

/-- **The same without the rule.** Where the slice passes through a singular event, nothing is asked of a phi that is not zero there. -/
structure EvenWithoutRule (S : Set (E × ℝ)) (f : E → ℝ) : Prop where
  finite : LocallyIntegrable (fun x => flux (∇ f x)) volume
  tested : ∀ φ : E → ℝ, ContDiff ℝ ∞ φ → HasCompactSupport φ → (∀ x, (x, f x) ∈ S → φ x = 0) →
    ∫ x, ⟪flux (∇ f x), ∇ φ x⟫_ℝ = 0

theorem inner_grad (φ : E → ℝ) (x v : E) : ⟪v, ∇ φ x⟫_ℝ = fderiv ℝ φ x v := by
  rw [real_inner_comm, inner_gradient_left]

theorem norm_grad (φ : E → ℝ) (x : E) : ‖∇ φ x‖ = ‖fderiv ℝ φ x‖ := by
  unfold gradient; exact LinearIsometryEquiv.norm_map _ _

theorem grad_sub {f g : E → ℝ} {x : E} (hf : DifferentiableAt ℝ f x) (hg : DifferentiableAt ℝ g x) :
    ∇ (fun y => f y - g y) x = ∇ f x - ∇ g x := by
  unfold gradient; rw [fderiv_fun_sub hf hg, map_sub]

/-- what holds with the rule holds without it, whatever the singular events are -/
theorem EvenWithRule.without {f : E → ℝ} (e : EvenWithRule f) (S : Set (E × ℝ)) : EvenWithoutRule S f :=
  ⟨e.finite, fun φ h1 h2 _ => e.tested φ h1 h2⟩

/-- a slice that passes through no singular event needs no rule -/
theorem EvenWithoutRule.with {S : Set (E × ℝ)} {f : E → ℝ} (e : EvenWithoutRule S f) (h : ∀ x, (x, f x) ∉ S) : EvenWithRule f :=
  ⟨e.finite, fun φ h1 h2 => e.tested φ h1 h2 fun x hx => absurd hx (h x)⟩

/-- A slice never rises faster than light: its slope between any two places is at most one. -/
theorem Slice.lipschitz {S : Set (E × ℝ)} {f : E → ℝ} (h : Slice S f) : LipschitzWith 1 f := by
  refine LipschitzWith.of_dist_le_mul fun x y => ?_
  rw [NNReal.coe_one, one_mul, dist_comm (f x), dist_comm x, dist_eq_norm, dist_eq_norm]
  rcases eq_or_ne x y with rfl | hxy
  · simp
  have hinj : Function.Injective fun t : ℝ => x + t • (y - x) := fun s t hst => by
    have h1 : s • (y - x) = t • (y - x) := add_left_cancel hst
    exact smul_left_injective ℝ (sub_ne_zero.mpr hxy.symm) h1
  have hT : ((fun t : ℝ => x + t • (y - x)) ⁻¹' {x | (x, f x) ∈ S}).Countable := h.few.preimage hinj
  have hγ : ∀ t : ℝ, HasDerivAt (fun t : ℝ => x + t • (y - x)) (y - x) t := fun t => by
    simpa using ((hasDerivAt_id t).smul_const (y - x)).const_add x
  have hγc : Continuous fun t : ℝ => x + t • (y - x) := by fun_prop
  have hoff : ∀ t : ℝ, t ∉ ((fun t : ℝ => x + t • (y - x)) ⁻¹' {x | (x, f x) ∈ S}) →
      (x + t • (y - x), f (x + t • (y - x))) ∉ S := fun t ht hmem => ht hmem
  have hbound : ∀ᵐ t : ℝ, ‖fderiv ℝ f (x + t • (y - x)) (y - x)‖ ≤ ‖y - x‖ := by
    filter_upwards [measure_eq_zero_iff_ae_notMem.mp (hT.measure_zero volume)] with t ht
    have h1 := h.space _ (hoff t ht)
    rw [norm_grad] at h1
    calc _ ≤ ‖fderiv ℝ f (x + t • (y - x))‖ * ‖y - x‖ := ContinuousLinearMap.le_opNorm _ _
      _ ≤ 1 * ‖y - x‖ := mul_le_mul_of_nonneg_right h1.le (norm_nonneg _)
      _ = ‖y - x‖ := one_mul _
  have hi : IntervalIntegrable (fun t : ℝ => fderiv ℝ f (x + t • (y - x)) (y - x)) volume 0 1 := by
    rw [intervalIntegrable_iff, uIoc_of_le zero_le_one]
    refine Integrable.mono' (integrable_const ‖y - x‖) ?_ (ae_restrict_of_ae hbound)
    exact ((measurable_fderiv_apply_const ℝ f (y - x)).comp hγc.measurable).aestronglyMeasurable
  have h1 := integral_eq_of_hasDerivAt_off_countable_of_le (fun t : ℝ => f (x + t • (y - x)))
    (fun t : ℝ => fderiv ℝ f (x + t • (y - x)) (y - x)) zero_le_one hT (h.cont.comp hγc).continuousOn
    (fun t ht => (h.diff _ (hoff t ht.2)).hasFDerivAt.comp_hasDerivAt t (hγ t)) hi
  have h2 := intervalIntegral.norm_integral_le_of_norm_le_const_ae (a := (0 : ℝ)) (b := 1)
    (hbound.mono fun t ht _ => ht)
  rw [h1] at h2
  simpa using h2

theorem Slice.space_ae [Nontrivial E] {S : Set (E × ℝ)} {f : E → ℝ} (h : Slice S f) : ∀ᵐ x, ‖∇ f x‖ < 1 := by
  filter_upwards [measure_eq_zero_iff_ae_notMem.mp (h.few.measure_zero volume)] with x hx
  exact h.space x hx

/-- the equation also holds tested with Lipschitz functions of bounded reach, if they are zero around every singular event of the slice -/
theorem EvenWithoutRule.lip {S : Set (E × ℝ)} {f : E → ℝ} (e : EvenWithoutRule S f) {ψ : E → ℝ} {K : ℝ≥0}
    (hψ : LipschitzWith K ψ) (hc : HasCompactSupport ψ) {δ : ℝ} (hδ : 0 < δ)
    (hz : ∀ x, (x, f x) ∈ S → ∀ y ∈ ball x δ, ψ y = 0) :
    Integrable (fun x => fderiv ℝ ψ x (flux (∇ f x))) ∧ ∫ x, fderiv ℝ ψ x (flux (∇ f x)) = 0 := by
  have h0 : LocallyIntegrable (fun _ : E => (0 : ℝ)) volume := locallyIntegrable_const 0
  have h1 := test_integrable e.finite h0 hψ hc
  have h2 := test_of_smooth e.finite h0 hψ hc (by
    filter_upwards [(bumps_tendsto (E := E)).eventually (gt_mem_nhds hδ)] with n hn
    have := e.tested _ (smooth_contDiff (bumps n) hψ) (smooth_compact (bumps n) hc)
      fun x hx => smooth_zero_at (bumps n) hn.le (hz x hx)
    simpa only [inner_grad, zero_mul, add_zero] using this)
  simp only [zero_mul, add_zero] at h1 h2
  exact ⟨h1, h2⟩

/-! ## B3: with the rule there is one slice -/

/-- The comparison behind everything here, for slices in the weak sense (Lipschitz, with a slope below one almost everywhere). Two of
them that are even without the rule, pass through the same singular events and come together far away are ordered. -/
theorem below [Nontrivial E] {S : Set (E × ℝ)} {f g : E → ℝ} {K : ℝ≥0} (lf : LipschitzWith K f) (lg : LipschitzWith K g)
    (sf : ∀ᵐ x, ‖∇ f x‖ < 1) (sg : ∀ᵐ x, ‖∇ g x‖ < 1) (ef : EvenWithoutRule S f) (eg : EvenWithoutRule S g)
    (same : ∀ x, (x, f x) ∈ S ∨ (x, g x) ∈ S → f x = g x)
    (far : Tendsto (fun x => f x - g x) (cocompact E) (𝓝 0)) (x : E) : f x ≤ g x := by
  have lw : LipschitzWith (K + K) (fun x => f x - g x) := lf.sub lg
  have key : ∀ ε : ℝ, 0 < ε → cut ε (fun x => f x - g x) = 0 := fun ε hε => by
    have lc := cut_lipschitz lw ε
    have cc := cut_compact far hε
    have hδ : 0 < ε / ((K + K : ℝ≥0) + 1 : ℝ) := by positivity
    obtain ⟨If, hf⟩ := ef.lip lc cc hδ fun x hx => cut_zero_near lw ε (sub_eq_zero.mpr (same x (Or.inl hx)))
    obtain ⟨Ig, hg⟩ := eg.lip lc cc hδ fun x hx => cut_zero_near lw ε (sub_eq_zero.mpr (same x (Or.inr hx)))
    have hdiff : ∫ x, (fderiv ℝ (cut ε fun x => f x - g x) x (flux (∇ f x))
        - fderiv ℝ (cut ε fun x => f x - g x) x (flux (∇ g x))) = 0 := by
      rw [integral_sub If Ig, hf, hg, sub_zero]
    have hpt : ∀ᵐ x, ‖fderiv ℝ (cut ε fun x => f x - g x) x‖ ^ 2 ≤ fderiv ℝ (cut ε fun x => f x - g x) x (flux (∇ f x))
        - fderiv ℝ (cut ε fun x => f x - g x) x (flux (∇ g x)) := by
      filter_upwards [sf, sg, lf.ae_differentiableAt (μ := volume), lg.ae_differentiableAt (μ := volume)] with x h1 h2 h3 h4
      rw [cut_fderiv lw.continuous]
      split_ifs
      · rw [← map_sub, ← inner_grad, ← norm_grad, grad_sub h3 h4]
        exact flux_strong h1 h2
      · simp
    have hz := (integral_eq_zero_iff_of_nonneg_ae (hpt.mono fun x hx => (sq_nonneg _).trans hx) (If.sub Ig)).mp hdiff
    refine zero_of_no_slope lc cc ?_
    filter_upwards [hpt, hz] with x h1 h2
    rw [h2] at h1
    exact norm_eq_zero.mp (pow_eq_zero_iff two_ne_zero |>.mp (le_antisymm h1 (sq_nonneg _)))
  refine le_of_forall_pos_le_add fun ε hε => ?_
  have h1 := congrFun (key ε hε) x
  have h2 : f x - g x - ε ≤ 0 := by rw [← show cut ε (fun x => f x - g x) x = 0 from h1]; exact le_max_left _ _
  linarith

/-- **B3.** Two slices which both obey the equation with the rule and come together far away are one and the same, whatever the singular
events are. Each slice may pass through any finite or countable number of them. No rate at which they come together is asked. -/
theorem one_slice [Nontrivial E] {S : Set (E × ℝ)} {f g : E → ℝ} (hf : Slice S f) (hg : Slice S g)
    (ef : EvenWithRule f) (eg : EvenWithRule g) (far : Tendsto (fun x => f x - g x) (cocompact E) (𝓝 0)) : f = g := by
  have far' : Tendsto (fun x => g x - f x) (cocompact E) (𝓝 0) := by simpa using far.neg
  have no : ∀ q : E × ℝ, q ∉ (∅ : Set (E × ℝ)) := fun q => notMem_empty q
  funext x
  exact le_antisymm
    (below hf.lipschitz hg.lipschitz hf.space_ae hg.space_ae (ef.without ∅) (eg.without ∅)
      (fun x hx => absurd hx (not_or.mpr ⟨no _, no _⟩)) far x)
    (below hg.lipschitz hf.lipschitz hg.space_ae hf.space_ae (eg.without ∅) (ef.without ∅)
      (fun x hx => absurd hx (not_or.mpr ⟨no _, no _⟩)) far' x)

/-- the flat slice t = T -/
theorem flat_is_slice {S : Set (E × ℝ)} {T : ℝ} (hS : {x : E | (x, T) ∈ S}.Countable) : Slice S (fun _ : E => T) where
  cont := continuous_const
  few := hS
  diff _ _ := differentiableAt_const T
  space x _ := by rw [norm_grad, fderiv_const_apply]; simp

theorem flat_is_even (T : ℝ) : EvenWithRule (fun _ : E => T) := by
  have h : ∀ x : E, flux (∇ (fun _ : E => T) x) = 0 := fun x => by
    have : ∇ (fun _ : E => T) x = 0 := by rw [← norm_eq_zero, norm_grad, fderiv_const_apply, norm_zero]
    rw [this, flux_zero]
  refine ⟨?_, fun φ _ _ => ?_⟩
  · simp only [h]; exact locallyIntegrable_const 0
  · simp only [h, inner_zero_left, integral_zero]

/-- with the rule an even slice with the far time T is the flat one -/
theorem with_rule_flat [Nontrivial E] {S : Set (E × ℝ)} {T : ℝ} {f : E → ℝ} (h1 : Slice S f) (h2 : EvenWithRule f)
    (h3 : Tendsto f (cocompact E) (𝓝 T)) : f = fun _ => T := by
  have no : ∀ q : E × ℝ, q ∉ (∅ : Set (E × ℝ)) := fun q => notMem_empty q
  have h4 : Slice (∅ : Set (E × ℝ)) (fun _ : E => T) := flat_is_slice (by simp)
  have far : Tendsto (fun x => f x - T) (cocompact E) (𝓝 0) := by simpa using h3.sub_const T
  have far' : Tendsto (fun x => T - f x) (cocompact E) (𝓝 0) := by simpa using far.neg
  funext x
  exact le_antisymm
    (below h1.lipschitz h4.lipschitz h1.space_ae h4.space_ae (h2.without ∅) ((flat_is_even T).without ∅)
      (fun x hx => absurd hx (not_or.mpr ⟨no _, no _⟩)) far x)
    (below h4.lipschitz h1.lipschitz h4.space_ae h1.space_ae ((flat_is_even T).without ∅) (h2.without ∅)
      (fun x hx => absurd hx (not_or.mpr ⟨no _, no _⟩)) far' x)

/-- **B3, counted.** With the rule there is for every far time T exactly one even slice. S is any set of singular events that the flat slice
t = T meets in at most countably many places: finitely many points, or points that stay singular for ever. -/
theorem exactly_one_slice [Nontrivial E] {S : Set (E × ℝ)} {T : ℝ} (hS : {x : E | (x, T) ∈ S}.Countable) :
    ∃! f : E → ℝ, Slice S f ∧ EvenWithRule f ∧ Tendsto f (cocompact E) (𝓝 T) :=
  ⟨fun _ => T, ⟨flat_is_slice hS, flat_is_even T, tendsto_const_nhds⟩, fun _ h => with_rule_flat h.1 h.2.1 h.2.2⟩

/-- **Every event has one moment.** With the rule exactly one even slice with a far time passes through each event, singular or not. -/
theorem one_moment [Nontrivial E] {S : Set (E × ℝ)} (x : E) {t : ℝ} (hS : {x : E | (x, t) ∈ S}.Countable) :
    ∃! f : E → ℝ, Slice S f ∧ EvenWithRule f ∧ (∃ T, Tendsto f (cocompact E) (𝓝 T)) ∧ f x = t := by
  refine ⟨fun _ => t, ⟨flat_is_slice hS, flat_is_even t, ⟨t, tendsto_const_nhds⟩, rfl⟩, ?_⟩
  rintro f ⟨h1, h2, ⟨T, h3⟩, h4⟩
  have h5 := with_rule_flat h1 h2 h3
  rw [h5] at h4 ⊢
  exact funext fun _ => h4

/-! ## How large the gap is without the rule, for slices of any shape -/

/-- **Without the rule a slice is fixed by its far time and by the singular events it passes through.** -/
theorem one_slice_through [Nontrivial E] {S : Set (E × ℝ)} {f g : E → ℝ} (hf : Slice S f) (hg : Slice S g)
    (ef : EvenWithoutRule S f) (eg : EvenWithoutRule S g) (same : ∀ q ∈ S, f q.1 = q.2 ↔ g q.1 = q.2)
    (far : Tendsto (fun x => f x - g x) (cocompact E) (𝓝 0)) : f = g := by
  have far' : Tendsto (fun x => g x - f x) (cocompact E) (𝓝 0) := by simpa using far.neg
  have h1 : ∀ x, (x, f x) ∈ S ∨ (x, g x) ∈ S → f x = g x := fun x hx => by
    rcases hx with hx | hx
    · exact ((same _ hx).mp rfl).symm
    · exact (same _ hx).mpr rfl
  funext x
  exact le_antisymm (below hf.lipschitz hg.lipschitz hf.space_ae hg.space_ae ef eg h1 far x)
    (below hg.lipschitz hf.lipschitz hg.space_ae hf.space_ae eg ef (fun x hx => (h1 x hx.symm).symm) far' x)

/-- **At most 2^N.** With N singular events there are, without the rule, at each far time at most 2^N even slices of any shape. -/
theorem at_most_two_pow [Nontrivial E] {S : Set (E × ℝ)} (hS : S.Finite) (T : ℝ) :
    {f : E → ℝ | Slice S f ∧ EvenWithoutRule S f ∧ Tendsto f (cocompact E) (𝓝 T)}.Finite ∧
      {f : E → ℝ | Slice S f ∧ EvenWithoutRule S f ∧ Tendsto f (cocompact E) (𝓝 T)}.ncard ≤ 2 ^ S.ncard := by
  have hinj : InjOn (fun f : E → ℝ => {q ∈ S | f q.1 = q.2})
      {f : E → ℝ | Slice S f ∧ EvenWithoutRule S f ∧ Tendsto f (cocompact E) (𝓝 T)} := by
    rintro f ⟨f1, f2, f3⟩ g ⟨g1, g2, g3⟩ hfg
    refine one_slice_through f1 g1 f2 g2 (fun q hq => ?_) (by simpa using f3.sub g3)
    have h1 := Set.ext_iff.mp hfg q
    simpa [hq] using h1
  have hmaps : MapsTo (fun f : E → ℝ => {q ∈ S | f q.1 = q.2})
      {f : E → ℝ | Slice S f ∧ EvenWithoutRule S f ∧ Tendsto f (cocompact E) (𝓝 T)} (𝒫 S) := fun f _ => sep_subset _ _
  have hP : (𝒫 S).Finite := hS.powerset
  refine ⟨Finite.of_injOn hmaps hinj hP, ?_⟩
  have := ncard_le_ncard_of_injOn _ hmaps hinj hP
  rwa [ncard_powerset S hS] at this

end

end LCC24

#print axioms LCC24.flux_zero
#print axioms LCC24.flux_strong
#print axioms LCC24.flux_monotone
#print axioms LCC24.tangent_strong
#print axioms LCC24.tangent
#print axioms LCC24.tangent_lt
#print axioms LCC24.inner_grad
#print axioms LCC24.norm_grad
#print axioms LCC24.grad_sub
#print axioms LCC24.EvenWithRule.without
#print axioms LCC24.EvenWithoutRule.with
#print axioms LCC24.Slice.lipschitz
#print axioms LCC24.Slice.space_ae
#print axioms LCC24.EvenWithoutRule.lip
#print axioms LCC24.below
#print axioms LCC24.one_slice
#print axioms LCC24.flat_is_slice
#print axioms LCC24.flat_is_even
#print axioms LCC24.with_rule_flat
#print axioms LCC24.exactly_one_slice
#print axioms LCC24.one_moment
#print axioms LCC24.one_slice_through
#print axioms LCC24.at_most_two_pow
