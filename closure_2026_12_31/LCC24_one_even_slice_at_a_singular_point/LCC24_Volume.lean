import LCC24_Any

/-!
# LCC24, part B4: the even slice that obeys the rule has the largest volume

The volume over a piece U of space of the slice t = f(x) is Int_U sqrt(1 - (grad f)^2). Two slices are compared by the integral of the
difference. The competitor g may be any function with slopes of size at most one (`LipschitzWith 1`), so slices that hang on singular
events, and slices with lightlike parts, take part. Without the rule the same holds only among the competitors that pass through the
same singular events as f.
Information only; adopts nothing; moves no gate word.
-/

open MeasureTheory Set Filter Topology Metric
open scoped ContDiff NNReal Gradient InnerProductSpace

namespace LCC24

set_option linter.unusedSectionVars false

noncomputable section

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E] [CompleteSpace E]
  [MeasurableSpace E] [BorelSpace E]

/-- by how much the volume of g exceeds that of f, at the place x -/
def excess (f g : E → ℝ) (x : E) : ℝ := √(1 - ‖∇ g x‖ ^ 2) - √(1 - ‖∇ f x‖ ^ 2)

/-- the places where the two slices are more than eps apart -/
def apart (ε : ℝ) (f g : E → ℝ) : Set E := {x | ε < |g x - f x|}

theorem apart_measurable {f g : E → ℝ} (hf : Continuous f) (hg : Continuous g) (ε : ℝ) : MeasurableSet (apart ε f g) :=
  (isOpen_lt continuous_const (continuous_abs.comp (hg.sub hf))).measurableSet

theorem apart_finite {f g : E → ℝ} (far : Tendsto (fun x => g x - f x) (cocompact E) (𝓝 0)) {ε : ℝ} (hε : 0 < ε) :
    volume (apart ε f g) < ⊤ := by
  have h : ∀ᶠ x in cocompact E, |g x - f x| < ε := by
    have := far.abs; rw [abs_zero] at this
    exact this.eventually (gt_mem_nhds hε)
  obtain ⟨K, hK, hsub⟩ := mem_cocompact.mp h
  refine lt_of_le_of_lt (measure_mono fun x hx => ?_) hK.measure_lt_top
  by_contra hxK
  exact lt_asymm (show ε < |g x - f x| from hx) (show |g x - f x| < ε from hsub hxK)

theorem excess_measurable (f g : E → ℝ) : Measurable (excess f g) := by
  unfold excess
  simp only [norm_grad]
  exact ((measurable_const.sub ((measurable_fderiv ℝ g).norm.pow_const 2)).sqrt).sub
    ((measurable_const.sub ((measurable_fderiv ℝ f).norm.pow_const 2)).sqrt)

theorem excess_le_one (f g : E → ℝ) (x : E) : ‖excess f g x‖ ≤ 1 := by
  have h : ∀ v : E, 0 ≤ √(1 - ‖v‖ ^ 2) ∧ √(1 - ‖v‖ ^ 2) ≤ 1 := fun v =>
    ⟨Real.sqrt_nonneg _, Real.sqrt_le_one.mpr (by nlinarith [sq_nonneg ‖v‖])⟩
  rw [Real.norm_eq_abs, excess, abs_le]
  constructor <;> linarith [(h (∇ g x)).1, (h (∇ g x)).2, (h (∇ f x)).1, (h (∇ f x)).2]

/-- the equation tested with g - f cut off at the heights eps and -eps, for a g that passes through the same singular events as f -/
theorem tested_apart {S : Set (E × ℝ)} {f g : E → ℝ} (ef : EvenWithoutRule S f) (pass : ∀ x, (x, f x) ∈ S → g x = f x)
    {K : ℝ≥0} (lw : LipschitzWith K fun x => g x - f x) (far : Tendsto (fun x => g x - f x) (cocompact E) (𝓝 0)) (hf : Continuous f) (hg : Continuous g) {ε : ℝ} (hε : 0 < ε) :
    IntegrableOn (fun x => fderiv ℝ (fun y => g y - f y) x (flux (∇ f x))) (apart ε f g) ∧
      ∫ x in apart ε f g, fderiv ℝ (fun y => g y - f y) x (flux (∇ f x)) = 0 := by
  have ln : LipschitzWith K fun x => -(g x - f x) := lw.neg
  have farn : Tendsto (fun x => -(g x - f x)) (cocompact E) (𝓝 0) := by simpa using far.neg
  have hδ : 0 < ε / ((K : ℝ) + 1) := by positivity
  obtain ⟨I1, h1⟩ := ef.lip (cut_lipschitz lw ε) (cut_compact far hε) hδ fun x hx =>
    cut_zero_near lw ε (sub_eq_zero.mpr (pass x hx))
  obtain ⟨I2, h2⟩ := ef.lip (cut_lipschitz ln ε) (cut_compact farn hε) hδ fun x hx =>
    cut_zero_near ln ε (by rw [pass x hx, sub_self, neg_zero])
  have e : (apart ε f g).indicator (fun x => fderiv ℝ (fun y => g y - f y) x (flux (∇ f x))) = fun x =>
      fderiv ℝ (cut ε fun y => g y - f y) x (flux (∇ f x)) - fderiv ℝ (cut ε fun y => -(g y - f y)) x (flux (∇ f x)) := by
    funext x
    rw [cut_fderiv lw.continuous, cut_fderiv ln.continuous]
    by_cases hx : x ∈ apart ε f g
    · rw [indicator_of_mem hx]
      rcases lt_abs.mp (show ε < |g x - f x| from hx) with h | h
      · rw [ite_eq_left h, ite_eq_right (by linarith)]; simp
      · rw [ite_eq_right (by linarith), ite_eq_left h, fderiv_fun_neg]; simp
    · rw [indicator_of_notMem hx]
      have h3 := abs_le.mp (not_lt.mp (show ¬ ε < |g x - f x| from hx))
      rw [ite_eq_right (by linarith [h3.2]), ite_eq_right (by linarith [h3.1])]; simp
  have hm := apart_measurable hf hg ε
  constructor
  · rw [← integrable_indicator_iff hm, e]; exact I1.sub I2
  · rw [← integral_indicator hm, e, integral_sub I1 I2, h1, h2, sub_zero]

/-- **On every bounded piece.** f: a slice that is even but perhaps at the events of S' (none of them: with the rule). g: any competitor
that passes through the same events of S' as f and comes together with f far away. On the places where they are more than eps apart the
volume of g falls short of that of f by at least half the integral of (grad g - grad f)^2. Nothing is asked on integrals over all of
space. -/
theorem volume_piece [Nontrivial E] {S S' : Set (E × ℝ)} {f g : E → ℝ} (hf : Slice S f) (ef : EvenWithoutRule S' f)
    (hg : LipschitzWith 1 g) (pass : ∀ x, (x, f x) ∈ S' → g x = f x) (far : Tendsto (fun x => g x - f x) (cocompact E) (𝓝 0)) {ε : ℝ} (hε : 0 < ε) :
    ∫ x in apart ε f g, excess f g x ≤ -(1 / 2) * ∫ x in apart ε f g, ‖fderiv ℝ (fun y => g y - f y) x‖ ^ 2 := by
  have lf := hf.lipschitz
  have lw : LipschitzWith (1 + 1) fun x => g x - f x := hg.sub lf
  obtain ⟨I1, h1⟩ := tested_apart ef pass lw far hf.cont hg.continuous hε
  have hfin : IsFiniteMeasure (volume.restrict (apart ε f g)) := ⟨by
    rw [Measure.restrict_apply_univ]; exact apart_finite far hε⟩
  have I2 : IntegrableOn (excess f g) (apart ε f g) :=
    Integrable.mono' (integrable_const 1) (excess_measurable f g).aestronglyMeasurable (ae_of_all _ (excess_le_one f g))
  have I3 : IntegrableOn (fun x => ‖fderiv ℝ (fun y => g y - f y) x‖ ^ 2) (apart ε f g) := by
    refine Integrable.mono' (integrable_const (((1 + 1 : ℝ≥0) : ℝ) ^ 2))
      ((measurable_fderiv ℝ _).norm.pow_const 2).aestronglyMeasurable (ae_of_all _ fun x => ?_)
    rw [Real.norm_of_nonneg (sq_nonneg _)]
    exact pow_le_pow_left₀ (norm_nonneg _) (norm_fderiv_le_of_lipschitz ℝ lw) 2
  have hpt : ∀ᵐ x ∂(volume.restrict (apart ε f g)), excess f g x ≤
      -fderiv ℝ (fun y => g y - f y) x (flux (∇ f x)) - 1 / 2 * ‖fderiv ℝ (fun y => g y - f y) x‖ ^ 2 := by
    refine ae_restrict_of_ae ?_
    filter_upwards [hf.space_ae, lf.ae_differentiableAt (μ := volume), hg.ae_differentiableAt (μ := volume)] with x h2 h3 h4
    have h5 : ‖∇ g x‖ ≤ 1 := by rw [norm_grad]; exact_mod_cast norm_fderiv_le_of_lipschitz ℝ hg
    have h6 := tangent_strong h2 h5
    rw [← inner_grad, ← norm_grad, grad_sub h4 h3, excess]
    linarith
  have I4 : Integrable (fun x => -fderiv ℝ (fun y => g y - f y) x (flux (∇ f x))
      - 1 / 2 * ‖fderiv ℝ (fun y => g y - f y) x‖ ^ 2) (volume.restrict (apart ε f g)) :=
    (Integrable.neg I1).sub (Integrable.const_mul I3 (1 / 2))
  calc ∫ x in apart ε f g, excess f g x
      ≤ ∫ x in apart ε f g, (-fderiv ℝ (fun y => g y - f y) x (flux (∇ f x))
          - 1 / 2 * ‖fderiv ℝ (fun y => g y - f y) x‖ ^ 2) := integral_mono_ae I2 I4 hpt
    _ = -(1 / 2) * ∫ x in apart ε f g, ‖fderiv ℝ (fun y => g y - f y) x‖ ^ 2 := by
        have h7 := integral_sub (μ := volume.restrict (apart ε f g)) I1.neg (I3.const_mul (1 / 2))
        simp only [Pi.neg_apply] at h7
        rw [h7, integral_neg, h1, integral_const_mul]; ring

/-- where two slices touch they have the same slope, but for a set of no volume -/
theorem excess_zero_on_touch {f g : E → ℝ} {K : ℝ≥0} (lf : LipschitzWith K f) (lg : LipschitzWith K g) :
    ∀ᵐ x, g x - f x = 0 → excess f g x = 0 := by
  filter_upwards [no_slope_at_zeros (lg.sub lf), lf.ae_differentiableAt (μ := volume), lg.ae_differentiableAt (μ := volume)]
    with x h1 h2 h3 h4
  have h5 := h1 h4
  rw [← norm_eq_zero, ← norm_grad, grad_sub h3 h2, norm_eq_zero, sub_eq_zero] at h5
  rw [excess, h5, sub_self]

/-- the whole difference of volume, with what it leaves over -/
theorem volume_all [Nontrivial E] {S S' : Set (E × ℝ)} {f g : E → ℝ} (hf : Slice S f) (ef : EvenWithoutRule S' f)
    (hg : LipschitzWith 1 g) (pass : ∀ x, (x, f x) ∈ S' → g x = f x) (far : Tendsto (fun x => g x - f x) (cocompact E) (𝓝 0)) (hD : Integrable (excess f g))
    {ε : ℝ} (hε : 0 < ε) :
    ∫ x, excess f g x ≤ -(1 / 2) * ∫ x in apart ε f g, ‖fderiv ℝ (fun y => g y - f y) x‖ ^ 2 := by
  have lf := hf.lipschitz
  have lw : LipschitzWith (1 + 1) fun x => g x - f x := hg.sub lf
  have hmono : Monotone fun n : ℕ => apart (1 / ((n : ℝ) + 1)) f g := fun m n hmn x hx => by
    have : 1 / ((n : ℝ) + 1) ≤ 1 / ((m : ℝ) + 1) :=
      one_div_le_one_div_of_le (by positivity) (by have : (m : ℝ) ≤ n := by exact_mod_cast hmn
                                                   linarith)
    exact lt_of_le_of_lt this hx
  have hlim := tendsto_setIntegral_of_monotone (μ := (volume : Measure E)) (f := excess f g)
    (fun n : ℕ => apart_measurable hf.cont hg.continuous (1 / ((n : ℝ) + 1))) hmono hD.integrableOn
  have hall : ∫ x in ⋃ n : ℕ, apart (1 / ((n : ℝ) + 1)) f g, excess f g x = ∫ x, excess f g x := by
    refine setIntegral_eq_integral_of_ae_compl_eq_zero ?_
    filter_upwards [excess_zero_on_touch lf hg] with x hx hnot
    refine hx ?_
    by_contra hne
    obtain ⟨n, hn⟩ := exists_nat_one_div_lt (abs_pos.mpr hne)
    exact hnot (mem_iUnion.mpr ⟨n, hn⟩)
  rw [hall] at hlim
  refine le_of_tendsto hlim ?_
  filter_upwards [(tendsto_one_div_add_atTop_nhds_zero_nat (𝕜 := ℝ)).eventually (gt_mem_nhds hε)] with n hn
  have h1 := volume_piece hf ef hg pass far (show (0 : ℝ) < 1 / ((n : ℝ) + 1) by positivity)
  have hpos : (0 : ℝ) < 1 / ((n : ℝ) + 1) := by positivity
  have hfin : IsFiniteMeasure (volume.restrict (apart (1 / ((n : ℝ) + 1)) f g)) := ⟨by
    rw [Measure.restrict_apply_univ]; exact apart_finite far hpos⟩
  have h2 : ∫ x in apart ε f g, ‖fderiv ℝ (fun y => g y - f y) x‖ ^ 2
      ≤ ∫ x in apart (1 / ((n : ℝ) + 1)) f g, ‖fderiv ℝ (fun y => g y - f y) x‖ ^ 2 := by
    refine setIntegral_mono_set ?_ (ae_of_all _ fun x => sq_nonneg _) (ae_of_all _ fun x hx => lt_trans hn hx)
    refine Integrable.mono' (integrable_const (((1 + 1 : ℝ≥0) : ℝ) ^ 2))
      ((measurable_fderiv ℝ _).norm.pow_const 2).aestronglyMeasurable (ae_of_all _ fun x => ?_)
    rw [Real.norm_of_nonneg (sq_nonneg _)]
    exact pow_le_pow_left₀ (norm_nonneg _) (norm_fderiv_le_of_lipschitz ℝ lw) 2
  linarith

/-- B4 in its widest form: f is even but perhaps at the events of S', and g passes through the same events of S' as f. -/
theorem largest_volume_core [Nontrivial E] {S S' : Set (E × ℝ)} {f g : E → ℝ} (hf : Slice S f) (ef : EvenWithoutRule S' f)
    (hg : LipschitzWith 1 g) (pass : ∀ x, (x, f x) ∈ S' → g x = f x)
    (far : Tendsto (fun x => g x - f x) (cocompact E) (𝓝 0)) (hD : Integrable (excess f g)) :
    ∫ x, excess f g x ≤ 0 ∧ (∫ x, excess f g x = 0 ↔ g = f) := by
  have lf := hf.lipschitz
  have lw : LipschitzWith (1 + 1) fun x => g x - f x := hg.sub lf
  have ln : LipschitzWith (1 + 1) fun x => -(g x - f x) := lw.neg
  have farn : Tendsto (fun x => -(g x - f x)) (cocompact E) (𝓝 0) := by simpa using far.neg
  have key : ∀ ε : ℝ, 0 < ε → ∫ x, excess f g x ≤ -(1 / 2) * ∫ x in apart ε f g, ‖fderiv ℝ (fun y => g y - f y) x‖ ^ 2 :=
    fun ε hε => volume_all hf ef hg pass far hD hε
  have hpos : ∀ ε : ℝ, 0 ≤ ∫ x in apart ε f g, ‖fderiv ℝ (fun y => g y - f y) x‖ ^ 2 := fun ε =>
    integral_nonneg fun x => sq_nonneg _
  refine ⟨?_, fun h0 => ?_, ?_⟩
  · have h1 := key 1 one_pos
    have h2 := hpos 1
    linarith
  · have hslope : ∀ ε : ℝ, 0 < ε → ∀ᵐ x, x ∈ apart ε f g → fderiv ℝ (fun y => g y - f y) x = 0 := fun ε hε => by
      have h1 := key ε hε
      have h2 : ∫ x in apart ε f g, ‖fderiv ℝ (fun y => g y - f y) x‖ ^ 2 = 0 := by linarith [hpos ε]
      have hfin : IsFiniteMeasure (volume.restrict (apart ε f g)) := ⟨by
        rw [Measure.restrict_apply_univ]; exact apart_finite far hε⟩
      have I3 : IntegrableOn (fun x => ‖fderiv ℝ (fun y => g y - f y) x‖ ^ 2) (apart ε f g) := by
        refine Integrable.mono' (integrable_const (((1 + 1 : ℝ≥0) : ℝ) ^ 2))
          ((measurable_fderiv ℝ _).norm.pow_const 2).aestronglyMeasurable (ae_of_all _ fun x => ?_)
        rw [Real.norm_of_nonneg (sq_nonneg _)]
        exact pow_le_pow_left₀ (norm_nonneg _) (norm_fderiv_le_of_lipschitz ℝ lw) 2
      have h3 := (integral_eq_zero_iff_of_nonneg_ae (ae_of_all _ fun x => sq_nonneg _) I3).mp h2
      have h4 := (ae_restrict_iff' (apart_measurable hf.cont hg.continuous ε)).mp h3
      filter_upwards [h4] with x hx hmem
      exact norm_eq_zero.mp (pow_eq_zero_iff two_ne_zero |>.mp (hx hmem))
    have hcut1 : ∀ ε : ℝ, 0 < ε → cut ε (fun x => g x - f x) = 0 := fun ε hε => by
      refine zero_of_no_slope (cut_lipschitz lw ε) (cut_compact far hε) ?_
      filter_upwards [hslope ε hε] with x hx
      rw [cut_fderiv lw.continuous]
      split_ifs with h
      · exact hx (lt_of_lt_of_le h (le_abs_self _))
      · rfl
    have hcut2 : ∀ ε : ℝ, 0 < ε → cut ε (fun x => -(g x - f x)) = 0 := fun ε hε => by
      refine zero_of_no_slope (cut_lipschitz ln ε) (cut_compact farn hε) ?_
      filter_upwards [hslope ε hε] with x hx
      rw [cut_fderiv ln.continuous]
      split_ifs with h
      · rw [fderiv_fun_neg, hx (lt_of_lt_of_le h (neg_le_abs _)), neg_zero]
      · rfl
    funext x
    apply le_antisymm
    · refine le_of_forall_pos_le_add fun ε hε => ?_
      have h1 : cut ε (fun x => g x - f x) x = 0 := congrFun (hcut1 ε hε) x
      have h2 : g x - f x - ε ≤ 0 := by rw [← h1]; exact le_max_left _ _
      linarith
    · refine le_of_forall_pos_le_add fun ε hε => ?_
      have h1 : cut ε (fun x => -(g x - f x)) x = 0 := congrFun (hcut2 ε hε) x
      have h2 : -(g x - f x) - ε ≤ 0 := by rw [← h1]; exact le_max_left _ _
      linarith
  · rintro rfl
    simp [excess]

/-- **B4.** A slice f that obeys the equation with the rule has the largest volume among all competitors g with slopes of size at most one
that come together with f far away and whose difference in volume is a finite number. The largest volume belongs to f alone. -/
theorem largest_volume [Nontrivial E] {S : Set (E × ℝ)} {f g : E → ℝ} (hf : Slice S f) (ef : EvenWithRule f)
    (hg : LipschitzWith 1 g) (far : Tendsto (fun x => g x - f x) (cocompact E) (𝓝 0))
    (hD : Integrable fun x => √(1 - ‖∇ g x‖ ^ 2) - √(1 - ‖∇ f x‖ ^ 2)) :
    ∫ x, (√(1 - ‖∇ g x‖ ^ 2) - √(1 - ‖∇ f x‖ ^ 2)) ≤ 0 ∧
      (∫ x, (√(1 - ‖∇ g x‖ ^ 2) - √(1 - ‖∇ f x‖ ^ 2)) = 0 ↔ g = f) :=
  largest_volume_core hf (ef.without ∅) hg (fun _ hx => absurd hx (notMem_empty _)) far hD

/-- **Without the rule** f has the largest volume only among the competitors that pass through the same singular events as f. So the rule
says: nothing pins the slice. -/
theorem largest_volume_pinned [Nontrivial E] {S : Set (E × ℝ)} {f g : E → ℝ} (hf : Slice S f) (ef : EvenWithoutRule S f)
    (hg : LipschitzWith 1 g) (pass : ∀ x, (x, f x) ∈ S → g x = f x)
    (far : Tendsto (fun x => g x - f x) (cocompact E) (𝓝 0))
    (hD : Integrable fun x => √(1 - ‖∇ g x‖ ^ 2) - √(1 - ‖∇ f x‖ ^ 2)) :
    ∫ x, (√(1 - ‖∇ g x‖ ^ 2) - √(1 - ‖∇ f x‖ ^ 2)) ≤ 0 ∧
      (∫ x, (√(1 - ‖∇ g x‖ ^ 2) - √(1 - ‖∇ f x‖ ^ 2)) = 0 ↔ g = f) :=
  largest_volume_core hf ef hg pass far hD

end

end LCC24

#print axioms LCC24.apart_measurable
#print axioms LCC24.apart_finite
#print axioms LCC24.excess_measurable
#print axioms LCC24.excess_le_one
#print axioms LCC24.tested_apart
#print axioms LCC24.volume_piece
#print axioms LCC24.excess_zero_on_touch
#print axioms LCC24.volume_all
#print axioms LCC24.largest_volume_core
#print axioms LCC24.largest_volume
#print axioms LCC24.largest_volume_pinned
