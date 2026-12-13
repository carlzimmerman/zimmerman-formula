import QW4S2B_Alg
import S2b.FormB
import Mathlib.MeasureTheory.Function.L2Space
import Mathlib.MeasureTheory.Integral.Bochner.Set
import Mathlib.MeasureTheory.Integral.IntervalIntegral.Basic

/-!
# QW4S2B_Energy — the integrated estimates of S2b/WEAK_EXISTENCE.md

Part of lane QW4_S2B_WEAK (row S2b, qwen_4_push wave 2026-12-11). Information only: adopts
nothing, changes no gate word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

Frozen criteria T3–T7: Bregman growth control, the split at `|q| = a0`, the integrated
midpoint gap, the mass-Cauchy mechanism, and a.e. uniqueness. Every theorem consumes the
Lean-checked pointwise convexity estimates of `S2b/FormB.lean`
(`formB_bregman_lower`, `formB_midpoint_gap`, `formBBregman`). The function-space topology
(completed `X = L² + L³` quotient, compactness, weak-equation recovery) stays OPEN and is
named in the O-register; this file proves only the estimate level.
-/

open MeasureTheory Set Filter Topology

namespace QW4.S2bWeak

variable {α : Type*} [MeasurableSpace α] {μ : Measure α}
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

/-- If `c > 0`, `0 ≤ g`, `c g ≤ B` pointwise and `B` is integrable, then `g` is integrable
and `c ∫ g ≤ ∫ B`. This is the integration step shared by T3 and T5. -/
theorem integrable_of_pos_mul_le {g B : α → ℝ} {c : ℝ}
    (hc : 0 < c) (hg : AEMeasurable g μ) (hB : Integrable B μ)
    (hgnn : ∀ x, 0 ≤ g x) (hle : ∀ x, c * g x ≤ B x) :
    Integrable g μ ∧ c * ∫ x, g x ∂μ ≤ ∫ x, B x ∂μ := by
  have hBnn : ∀ x, 0 ≤ B x := fun x => (mul_nonneg hc.le (hgnn x)).trans (hle x)
  have hdom : Integrable (fun x => c⁻¹ * B x) μ := hB.const_mul c⁻¹
  have hgint : Integrable g μ := by
    refine hdom.mono' hg.aestronglyMeasurable ?_
    filter_upwards with x
    rw [Real.norm_eq_abs, abs_of_nonneg (hgnn x)]
    calc g x = c⁻¹ * (c * g x) := by field_simp
      _ ≤ c⁻¹ * B x := mul_le_mul_of_nonneg_left (hle x) (inv_nonneg.mpr hc.le)
  constructor
  · exact hgint
  · calc c * ∫ x, g x ∂μ = ∫ x, c * g x ∂μ := by rw [integral_const_mul]
      _ ≤ ∫ x, B x ∂μ := integral_mono (hgint.const_mul c) hB hle

omit [InnerProductSpace ℝ E] in
/-- Measurability of the mixed growth density `‖q‖³/(a0 + ‖q‖)`. -/
theorem aemeasurable_growthDen (K : SOB1.Coef) {q : α → E}
    (hq : AEStronglyMeasurable q μ) :
    AEMeasurable (fun x => ‖q x‖ ^ 3 / (K.a0 + ‖q x‖)) μ := by
  have hqn : AEMeasurable (fun x => ‖q x‖) μ := hq.norm.aemeasurable
  exact (hqn.pow_const 3).div (hqn.const_add K.a0)

omit [MeasurableSpace α] [InnerProductSpace ℝ E] in
/-- The mixed growth density is nonnegative. -/
theorem growthDen_nonneg (K : SOB1.Coef) (q : α → E) :
    ∀ x, 0 ≤ ‖q x‖ ^ 3 / (K.a0 + ‖q x‖) := by
  intro x
  refine div_nonneg (pow_nonneg (norm_nonneg _) 3) ?_
  have h := K.a0_pos
  positivity

/-- T3: the exact Bregman density controls the mixed cubic-cubic growth density, at the
integrated level. -/
theorem bregman_growth_control (K : SOB1.Coef) {p q : α → E}
    (_hp : AEStronglyMeasurable p μ) (hq : AEStronglyMeasurable q μ)
    (hB : Integrable (fun x => Spine4.S2b.formBBregman K (p x) (q x)) μ) :
    Integrable (fun x => ‖q x‖ ^ 3 / (K.a0 + ‖q x‖)) μ ∧
      (K.c / (8 * K.a0 ^ 2)) * ∫ x, ‖q x‖ ^ 3 / (K.a0 + ‖q x‖) ∂μ ≤
        ∫ x, Spine4.S2b.formBBregman K (p x) (q x) ∂μ := by
  have hcoef : (0 : ℝ) < K.c / (8 * K.a0 ^ 2) := by
    have hc := K.c_pos; have ha := K.a0_pos; positivity
  have hpt : ∀ x, (K.c / (8 * K.a0 ^ 2)) * (‖q x‖ ^ 3 / (K.a0 + ‖q x‖)) ≤
      Spine4.S2b.formBBregman K (p x) (q x) := by
    intro x
    have hlow := Spine4.S2b.formB_bregman_lower K (p x) (q x)
    have h8 := growth_half_eighth (a := K.a0) (t := ‖q x‖) K.a0_pos (norm_nonneg _)
    have hcoef2 : (0 : ℝ) ≤ K.c / K.a0 ^ 2 := by
      have hc := K.c_pos; have ha := K.a0_pos; positivity
    have hmul := mul_le_mul_of_nonneg_left h8 hcoef2
    have he : K.c / K.a0 ^ 2 * ((1 / 8) * (‖q x‖ ^ 3 / (K.a0 + ‖q x‖))) =
        (K.c / (8 * K.a0 ^ 2)) * (‖q x‖ ^ 3 / (K.a0 + ‖q x‖)) := by ring
    rw [← he]
    calc (K.c / K.a0 ^ 2) * ((1 / 8) * (‖q x‖ ^ 3 / (K.a0 + ‖q x‖)))
        = (K.c / K.a0 ^ 2) * ((1 / 8) * growthDen K.a0 ‖q x‖) := by rfl
      _ ≤ (K.c / K.a0 ^ 2) * growthDen K.a0 (‖q x‖ / 2) := hmul
      _ ≤ Spine4.S2b.formBBregman K (p x) (q x) := hlow
  exact integrable_of_pos_mul_le hcoef (aemeasurable_growthDen K hq) hB
    (growthDen_nonneg K q) hpt

omit [InnerProductSpace ℝ E] in
/-- T4: splitting at `|q| = a0`. On `{‖q‖ ≤ a0}` the cubic integral is controlled by
`2 a0 M(q)`; on `{‖q‖ > a0}` the quadratic integral is controlled by `2 M(q)`; the two
indicator pieces sum to `q`. -/
theorem split_bounds (K : SOB1.Coef) {q : α → E}
    (hq : AEStronglyMeasurable q μ)
    (hM : Integrable (fun x => ‖q x‖ ^ 3 / (K.a0 + ‖q x‖)) μ) :
    (∫ x in {x | ‖q x‖ ≤ K.a0}, ‖q x‖ ^ 3 ∂μ ≤
        2 * K.a0 * ∫ x, ‖q x‖ ^ 3 / (K.a0 + ‖q x‖) ∂μ) ∧
      (∫ x in {x | K.a0 < ‖q x‖}, ‖q x‖ ^ 2 ∂μ ≤
        2 * ∫ x, ‖q x‖ ^ 3 / (K.a0 + ‖q x‖) ∂μ) ∧
      (∀ x, {x | K.a0 < ‖q x‖}.indicator q x + {x | ‖q x‖ ≤ K.a0}.indicator q x = q x) ∧
      (∫ x, ‖{x | K.a0 < ‖q x‖}.indicator q x‖ ^ 2 ∂μ ≤
        2 * ∫ x, ‖q x‖ ^ 3 / (K.a0 + ‖q x‖) ∂μ) ∧
      (∫ x, ‖{x | ‖q x‖ ≤ K.a0}.indicator q x‖ ^ 3 ∂μ ≤
        2 * K.a0 * ∫ x, ‖q x‖ ^ 3 / (K.a0 + ‖q x‖) ∂μ) := by
  have hden_nn : ∀ x, 0 ≤ ‖q x‖ ^ 3 / (K.a0 + ‖q x‖) := fun x => by
    refine div_nonneg (pow_nonneg (norm_nonneg _) 3) ?_
    have h := K.a0_pos; positivity
  set den : α → ℝ := fun x => ‖q x‖ ^ 3 / (K.a0 + ‖q x‖) with hden
  have hsS : NullMeasurableSet {x | ‖q x‖ ≤ K.a0} μ :=
    nullMeasurableSet_le hq.norm.aemeasurable aemeasurable_const
  have hsL : NullMeasurableSet {x | K.a0 < ‖q x‖} μ :=
    nullMeasurableSet_lt aemeasurable_const hq.norm.aemeasurable
  -- pointwise bounds
  have hsmall_pt : ∀ x ∈ {x | ‖q x‖ ≤ K.a0}, ‖q x‖ ^ 3 ≤ 2 * K.a0 * den x := by
    intro x hx
    have hxA : ‖q x‖ ≤ K.a0 := hx
    have hd0 : 0 ≤ ‖q x‖ := norm_nonneg _
    have hden_pos : 0 < K.a0 + ‖q x‖ := by have h := K.a0_pos; positivity
    have h2A : K.a0 + ‖q x‖ ≤ 2 * K.a0 := by linarith
    have hfrac : 1 ≤ 2 * K.a0 / (K.a0 + ‖q x‖) := by
      have hd : (K.a0 + ‖q x‖) / (K.a0 + ‖q x‖) ≤ (2 * K.a0) / (K.a0 + ‖q x‖) :=
        div_le_div_of_nonneg_right h2A hden_pos.le
      rwa [div_self hden_pos.ne'] at hd
    calc ‖q x‖ ^ 3 = ‖q x‖ ^ 3 * 1 := by ring
      _ ≤ ‖q x‖ ^ 3 * (2 * K.a0 / (K.a0 + ‖q x‖)) :=
          mul_le_mul_of_nonneg_left hfrac (pow_nonneg hd0 3)
      _ = 2 * K.a0 * den x := by rw [hden]; field_simp
  have hlarge_pt : ∀ x ∈ {x | K.a0 < ‖q x‖}, ‖q x‖ ^ 2 ≤ 2 * den x := by
    intro x hx
    have hxA : K.a0 < ‖q x‖ := hx
    have hd0 : 0 ≤ ‖q x‖ := norm_nonneg _
    have hdpos : 0 < ‖q x‖ := lt_trans K.a0_pos hxA
    have hden_pos : 0 < K.a0 + ‖q x‖ := by have h := K.a0_pos; positivity
    have h2d : K.a0 + ‖q x‖ ≤ 2 * ‖q x‖ := by linarith
    have hfrac : ‖q x‖ ^ 3 / (2 * ‖q x‖) ≤ ‖q x‖ ^ 3 / (K.a0 + ‖q x‖) :=
      div_le_div_of_nonneg_left (pow_nonneg hd0 3) hden_pos h2d
    have he2 : ‖q x‖ ^ 2 = 2 * (‖q x‖ ^ 3 / (2 * ‖q x‖)) := by
      field_simp [hdpos.ne']
    calc ‖q x‖ ^ 2 = 2 * (‖q x‖ ^ 3 / (2 * ‖q x‖)) := he2
      _ ≤ 2 * den x := mul_le_mul_of_nonneg_left hfrac (by norm_num)
  -- set-integral bounds via indicator domination
  have hsmall_ind : Integrable ({x | ‖q x‖ ≤ K.a0}.indicator (fun x => ‖q x‖ ^ 3)) μ := by
    refine (hM.const_mul (2 * K.a0)).mono' ?_ ?_
    · exact (hq.norm.pow 3).indicator₀ hsS
    · filter_upwards with x
      by_cases hx : x ∈ {x | ‖q x‖ ≤ K.a0}
      · rw [Set.indicator_of_mem hx, Real.norm_eq_abs, abs_of_nonneg (pow_nonneg (norm_nonneg _) 3)]
        exact hsmall_pt x hx
      · rw [Set.indicator_of_notMem hx, norm_zero]
        exact mul_nonneg (by nlinarith [K.a0_pos]) (hden_nn x)
  have hsmall_bound : ∫ x in {x | ‖q x‖ ≤ K.a0}, ‖q x‖ ^ 3 ∂μ ≤
      2 * K.a0 * ∫ x, den x ∂μ := by
    have hmono : ∫ x, {x | ‖q x‖ ≤ K.a0}.indicator (fun x => ‖q x‖ ^ 3) x ∂μ ≤
        ∫ x, 2 * K.a0 * den x ∂μ := by
      refine integral_mono hsmall_ind ((hM.const_mul (2 * K.a0))) ?_
      intro x
      by_cases hx : x ∈ {x | ‖q x‖ ≤ K.a0}
      · rw [Set.indicator_of_mem hx]; exact hsmall_pt x hx
      · rw [Set.indicator_of_notMem hx]; exact mul_nonneg (by nlinarith [K.a0_pos]) (hden_nn x)
    rwa [integral_indicator₀ hsS, integral_const_mul] at hmono
  have hlarge_ind : Integrable ({x | K.a0 < ‖q x‖}.indicator (fun x => ‖q x‖ ^ 2)) μ := by
    refine (hM.const_mul 2).mono' ?_ ?_
    · exact (hq.norm.pow 2).indicator₀ hsL
    · filter_upwards with x
      by_cases hx : x ∈ {x | K.a0 < ‖q x‖}
      · rw [Set.indicator_of_mem hx, Real.norm_eq_abs, abs_of_nonneg (pow_nonneg (norm_nonneg _) 2)]
        exact hlarge_pt x hx
      · rw [Set.indicator_of_notMem hx, norm_zero]
        exact mul_nonneg (by norm_num) (hden_nn x)
  have hlarge_bound : ∫ x in {x | K.a0 < ‖q x‖}, ‖q x‖ ^ 2 ∂μ ≤
      2 * ∫ x, den x ∂μ := by
    have hmono : ∫ x, {x | K.a0 < ‖q x‖}.indicator (fun x => ‖q x‖ ^ 2) x ∂μ ≤
        ∫ x, 2 * den x ∂μ := by
      refine integral_mono hlarge_ind (hM.const_mul 2) ?_
      intro x
      by_cases hx : x ∈ {x | K.a0 < ‖q x‖}
      · rw [Set.indicator_of_mem hx]; exact hlarge_pt x hx
      · rw [Set.indicator_of_notMem hx]; exact mul_nonneg (by norm_num) (hden_nn x)
    rwa [integral_indicator₀ hsL, integral_const_mul] at hmono
  -- the decomposition and the component bounds
  have hdecomp : ∀ x, {x | K.a0 < ‖q x‖}.indicator q x +
      {x | ‖q x‖ ≤ K.a0}.indicator q x = q x := by
    intro x
    by_cases hx : x ∈ {x | K.a0 < ‖q x‖}
    · have hx' : x ∉ {x | ‖q x‖ ≤ K.a0} := by
        simpa only [mem_ofPred_eq] using not_le_of_gt hx
      rw [Set.indicator_of_mem hx, Set.indicator_of_notMem hx', add_zero]
    · have hx' : x ∈ {x | ‖q x‖ ≤ K.a0} := by
        simpa only [mem_ofPred_eq] using le_of_not_gt hx
      rw [Set.indicator_of_notMem hx, Set.indicator_of_mem hx', zero_add]
  have hcomp2 : ∫ x, ‖{x | K.a0 < ‖q x‖}.indicator q x‖ ^ 2 ∂μ ≤ 2 * ∫ x, den x ∂μ := by
    have he : (fun x => ‖{x | K.a0 < ‖q x‖}.indicator q x‖ ^ 2) =
        {x | K.a0 < ‖q x‖}.indicator (fun x => ‖q x‖ ^ 2) := by
      funext x
      by_cases hx : x ∈ {x | K.a0 < ‖q x‖}
      · simp only [Set.indicator_of_mem hx]
      · simp only [Set.indicator_of_notMem hx, norm_zero, zero_pow (by norm_num : (2:ℕ) ≠ 0)]
    rw [he, integral_indicator₀ hsL]
    exact hlarge_bound
  have hcomp3 : ∫ x, ‖{x | ‖q x‖ ≤ K.a0}.indicator q x‖ ^ 3 ∂μ ≤
      2 * K.a0 * ∫ x, den x ∂μ := by
    have he : (fun x => ‖{x | ‖q x‖ ≤ K.a0}.indicator q x‖ ^ 3) =
        {x | ‖q x‖ ≤ K.a0}.indicator (fun x => ‖q x‖ ^ 3) := by
      funext x
      by_cases hx : x ∈ {x | ‖q x‖ ≤ K.a0}
      · simp only [Set.indicator_of_mem hx]
      · simp only [Set.indicator_of_notMem hx, norm_zero, zero_pow (by norm_num : (3:ℕ) ≠ 0)]
    rw [he, integral_indicator₀ hsS]
    exact hsmall_bound
  refine ⟨?_, ?_, hdecomp, hcomp2, hcomp3⟩
  · simpa [hden] using hsmall_bound
  · simpa [hden] using hlarge_bound

/-- T5: the integrated midpoint gap controls the growth density of `q - r`. -/
theorem midpoint_integrated (K : SOB1.Coef) {p q r : α → E}
    (_hp : AEStronglyMeasurable p μ) (hq : AEStronglyMeasurable q μ)
    (hr : AEStronglyMeasurable r μ)
    (hBq : Integrable (fun x => Spine4.S2b.formBBregman K (p x) (q x)) μ)
    (hBr : Integrable (fun x => Spine4.S2b.formBBregman K (p x) (r x)) μ)
    (hBm : Integrable (fun x => Spine4.S2b.formBBregman K (p x)
      ((1 / 2 : ℝ) • (q x + r x))) μ) :
    (K.c / (64 * K.a0 ^ 2)) *
        ∫ x, ‖q x - r x‖ ^ 3 / (K.a0 + ‖q x - r x‖) ∂μ ≤
      ∫ x, ((Spine4.S2b.formBBregman K (p x) (q x) +
        Spine4.S2b.formBBregman K (p x) (r x)) / 2 -
        Spine4.S2b.formBBregman K (p x) ((1 / 2 : ℝ) • (q x + r x))) ∂μ := by
  have hcoef : (0 : ℝ) < K.c / (64 * K.a0 ^ 2) := by
    have hc := K.c_pos; have ha := K.a0_pos; positivity
  have hBmid : Integrable (fun x => (Spine4.S2b.formBBregman K (p x) (q x) +
      Spine4.S2b.formBBregman K (p x) (r x)) / 2 -
      Spine4.S2b.formBBregman K (p x) ((1 / 2 : ℝ) • (q x + r x))) μ :=
    ((hBq.add hBr).div_const 2).sub hBm
  have hqmr : AEStronglyMeasurable (fun x => q x - r x) μ := hq.sub hr
  have hpt : ∀ x, (K.c / (64 * K.a0 ^ 2)) *
      (‖q x - r x‖ ^ 3 / (K.a0 + ‖q x - r x‖)) ≤
      (Spine4.S2b.formBBregman K (p x) (q x) +
        Spine4.S2b.formBBregman K (p x) (r x)) / 2 -
        Spine4.S2b.formBBregman K (p x) ((1 / 2 : ℝ) • (q x + r x)) := by
    intro x
    have hgap := Spine4.S2b.formB_midpoint_gap K (p x) (q x) (r x)
    have h64 := growth_quarter_sixtyfourth (a := K.a0) (t := ‖q x - r x‖)
      K.a0_pos (norm_nonneg _)
    have hcoef2 : (0 : ℝ) ≤ K.c / K.a0 ^ 2 := by
      have hc := K.c_pos; have ha := K.a0_pos; positivity
    have hmul := mul_le_mul_of_nonneg_left h64 hcoef2
    have he : K.c / K.a0 ^ 2 * ((1 / 64) * (‖q x - r x‖ ^ 3 / (K.a0 + ‖q x - r x‖))) =
        (K.c / (64 * K.a0 ^ 2)) * (‖q x - r x‖ ^ 3 / (K.a0 + ‖q x - r x‖)) := by ring
    rw [← he]
    calc (K.c / K.a0 ^ 2) * ((1 / 64) * (‖q x - r x‖ ^ 3 / (K.a0 + ‖q x - r x‖)))
        = (K.c / K.a0 ^ 2) * ((1 / 64) * growthDen K.a0 ‖q x - r x‖) := by rfl
      _ ≤ (K.c / K.a0 ^ 2) * growthDen K.a0 (‖q x - r x‖ / 4) := hmul
      _ ≤ (Spine4.S2b.formBBregman K (p x) (q x) +
            Spine4.S2b.formBBregman K (p x) (r x)) / 2 -
            Spine4.S2b.formBBregman K (p x) ((1 / 2 : ℝ) • (q x + r x)) := by
          simpa [growthDen, div_eq_mul_inv] using hgap
  exact (integrable_of_pos_mul_le hcoef (aemeasurable_growthDen K hqmr) hBmid
    (growthDen_nonneg K (fun x => q x - r x)) hpt).2

/-- T6: the mass-Cauchy mechanism. A nonnegative mass sequence squeezed by the decreasing
midpoint deficit of a convergent energy sequence tends to zero along `atTop × atTop`. -/
theorem mass_cauchy {En : ℕ → ℝ} {Mid : ℕ → ℕ → ℝ} {Mnm : ℕ → ℕ → ℝ} {C i : ℝ}
    (hC : 0 < C)
    (hMnn : ∀ n m, 0 ≤ Mnm n m)
    (hineq : ∀ n m, C * Mnm n m ≤ (En n + En m) / 2 - Mid n m)
    (hMid : ∀ n m, i ≤ Mid n m)
    (hE : Tendsto En atTop (𝓝 i)) :
    Tendsto (fun p : ℕ × ℕ => Mnm p.1 p.2) (atTop ×ˢ atTop) (𝓝 0) := by
  have hF : Tendsto (fun p : ℕ × ℕ => (En p.1 + En p.2) / 2 - i)
      (atTop ×ˢ atTop) (𝓝 0) := by
    have h1 : Tendsto (fun p : ℕ × ℕ => En p.1) (atTop ×ˢ atTop) (𝓝 i) :=
      hE.comp tendsto_fst
    have h2 : Tendsto (fun p : ℕ × ℕ => En p.2) (atTop ×ˢ atTop) (𝓝 i) :=
      hE.comp tendsto_snd
    have h3 := (h1.add h2).div_const 2
    have h4 := h3.sub_const i
    simpa using h4
  have hupper : Tendsto (fun p : ℕ × ℕ => ((En p.1 + En p.2) / 2 - i) / C)
      (atTop ×ˢ atTop) (𝓝 0) := by
    have h := hF.div_const C
    simpa using h
  have hle : ∀ p : ℕ × ℕ, Mnm p.1 p.2 ≤ ((En p.1 + En p.2) / 2 - i) / C := by
    intro p
    have h1 := hineq p.1 p.2
    have h2 := hMid p.1 p.2
    have h3 : C * Mnm p.1 p.2 ≤ (En p.1 + En p.2) / 2 - i := by linarith
    exact (le_div_iff₀ hC).2 (by simpa [mul_comm] using h3)
  exact tendsto_of_tendsto_of_tendsto_of_le_of_le tendsto_const_nhds hupper
    (fun p => hMnn p.1 p.2) hle

omit [InnerProductSpace ℝ E] in
/-- T7: a.e. uniqueness of the minimiser. If the integrated midpoint gap controls a positive
multiple of the nonnegative mixed-growth density of `q1 - q2`, then that density vanishes
a.e. and `q1 = q2` a.e. This is the midpoint-route uniqueness of WEAK_EXISTENCE.md; it does
not need `DeepMONDDecay`. -/
theorem minimizer_unique_ae (K : SOB1.Coef) {q1 q2 : α → E}
    (_hq1 : AEStronglyMeasurable q1 μ) (_hq2 : AEStronglyMeasurable q2 μ)
    (hdens : Integrable (fun x => ‖q1 x - q2 x‖ ^ 3 / (K.a0 + ‖q1 x - q2 x‖)) μ)
    {C E1 E2 Emid : ℝ} (hC : 0 < C)
    (hgap : C * ∫ x, ‖q1 x - q2 x‖ ^ 3 / (K.a0 + ‖q1 x - q2 x‖) ∂μ ≤
      (E1 + E2) / 2 - Emid)
    (hmin : (E1 + E2) / 2 ≤ Emid) :
    (fun x => ‖q1 x - q2 x‖ ^ 3 / (K.a0 + ‖q1 x - q2 x‖)) =ᵐ[μ] 0 ∧
      q1 =ᵐ[μ] q2 := by
  have hnn : ∀ x, 0 ≤ ‖q1 x - q2 x‖ ^ 3 / (K.a0 + ‖q1 x - q2 x‖) := by
    intro x
    refine div_nonneg (pow_nonneg (norm_nonneg _) 3) ?_
    have h := K.a0_pos; positivity
  have hInt_nonneg : 0 ≤ ∫ x, ‖q1 x - q2 x‖ ^ 3 / (K.a0 + ‖q1 x - q2 x‖) ∂μ :=
    integral_nonneg hnn
  have hEmid : (E1 + E2) / 2 - Emid ≤ 0 := sub_nonpos.mpr hmin
  have hleft : C * ∫ x, ‖q1 x - q2 x‖ ^ 3 / (K.a0 + ‖q1 x - q2 x‖) ∂μ ≤ 0 :=
    le_trans hgap hEmid
  have hInt_le : ∫ x, ‖q1 x - q2 x‖ ^ 3 / (K.a0 + ‖q1 x - q2 x‖) ∂μ ≤ 0 := by
    have h0 : C * ∫ x, ‖q1 x - q2 x‖ ^ 3 / (K.a0 + ‖q1 x - q2 x‖) ∂μ ≤ C * 0 := by
      rwa [mul_zero]
    exact le_of_mul_le_mul_left h0 hC
  have hInt_zero : ∫ x, ‖q1 x - q2 x‖ ^ 3 / (K.a0 + ‖q1 x - q2 x‖) ∂μ = 0 :=
    le_antisymm hInt_le hInt_nonneg
  have hdae : (fun x => ‖q1 x - q2 x‖ ^ 3 / (K.a0 + ‖q1 x - q2 x‖)) =ᵐ[μ] 0 :=
    (integral_eq_zero_iff_of_nonneg hnn hdens).1 hInt_zero
  constructor
  · exact hdae
  · filter_upwards [hdae] with x hx
    have hdenpos : 0 < K.a0 + ‖q1 x - q2 x‖ := by
      have h := K.a0_pos; positivity
    have hzero : ‖q1 x - q2 x‖ ^ 3 = 0 := by
      rcases div_eq_zero_iff.mp hx with h1 | h2
      · exact h1
      · exact absurd h2 hdenpos.ne'
    have hnorm : ‖q1 x - q2 x‖ = 0 := eq_zero_of_pow_eq_zero hzero
    exact sub_eq_zero.mp (norm_eq_zero.mp hnorm)

end QW4.S2bWeak

/- qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
