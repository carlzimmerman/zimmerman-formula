import FEX6_Statement
import FEX2_M
import FEX2_U

/-! FEX6 part D: the balance of forces inside a solution with a C^1 potential.
The equation is tested with (difference quotient of u) * phi; convexity of the energy density gives one inequality, the opposite direction the other. -/
noncomputable section
open MeasureTheory Metric Filter Topology Convolution
open scoped ContDiff
namespace FEX6.D
open Astra63.Gap (Space)
open FEX1 (Test Potential Solves)

/-! ## small facts -/

lemma grad_inner (φ : Space → ℝ) (x v : Space) : inner ℝ (gradient φ x) v = fderiv ℝ φ x v := by
  simp [gradient]

lemma grad_cont {φ : Space → ℝ} (h : ContDiff ℝ 1 φ) : Continuous (gradient (𝕜 := ℝ) φ) :=
  (InnerProductSpace.toDual ℝ Space).symm.continuous.comp (h.continuous_fderiv (by simp))

lemma grad_supp {φ : Space → ℝ} (h : HasCompactSupport φ) : HasCompactSupport (gradient (𝕜 := ℝ) φ) :=
  (h.fderiv ℝ).comp_left (g := (InnerProductSpace.toDual ℝ Space).symm) (map_zero _)

lemma grad_mul {a b : Space → ℝ} (ha : ContDiff ℝ 1 a) (hb : ContDiff ℝ 1 b) (x : Space) :
    gradient (𝕜 := ℝ) (fun y => a y * b y) x = b x • gradient (𝕜 := ℝ) a x + a x • gradient (𝕜 := ℝ) b x := by
  refine ext_inner_right ℝ fun e => ?_
  rw [inner_add_left, real_inner_smul_left, real_inner_smul_left, grad_inner, grad_inner, grad_inner,
    fderiv_fun_mul (ha.differentiable (by simp) x) (hb.differentiable (by simp) x)]
  simp; ring

/-- a function of compact support is zero outside some ball -/
lemma out {E : Type*} [NormedAddCommGroup E] {k : Space → E} (h : HasCompactSupport k) : ∃ R : ℝ, 0 < R ∧ ∀ x, R ≤ ‖x‖ → k x = 0 := by
  obtain ⟨R, hR, hs⟩ := h.isCompact.isBounded.subset_ball_lt 0 (0 : Space)
  refine ⟨R, hR, fun x hx => image_eq_zero_of_notMem_tsupport fun hm => ?_⟩
  have := mem_ball_zero_iff.1 (hs hm)
  linarith

/-- bounded, measurable and zero outside a ball: integrable -/
lemma int_ball {k : Space → ℝ} (mk : AEStronglyMeasurable k volume) {m R : ℝ} (hb : ∀ x, |k x| ≤ m) (h0 : ∀ x, R ≤ ‖x‖ → k x = 0) :
    Integrable k volume := by
  have h1 : Integrable ((ball (0 : Space) R).indicator fun _ => m) volume :=
    (integrable_indicator_iff measurableSet_ball).2 (integrableOn_const (by exact measure_ball_lt_top.ne))
  refine h1.mono' mk (Eventually.of_forall fun x => ?_)
  by_cases hx : x ∈ ball (0 : Space) R
  · rw [Set.indicator_of_mem hx]; exact hb x
  · rw [Set.indicator_of_notMem hx, h0 x (by simpa using hx)]; simp

/-- matter times a continuous function of compact support is integrable -/
lemma fint {f k : Space → ℝ} (mf : Measurable f) {m : ℝ} (hf : ∀ x, |f x| ≤ m) (hk : Continuous k) (hs : HasCompactSupport k) :
    Integrable (fun x => f x * k x) volume := by
  refine Integrable.mono' ((hk.integrable_of_hasCompactSupport hs).norm.const_mul m) (mf.aestronglyMeasurable.mul hk.aestronglyMeasurable)
    (Eventually.of_forall fun x => ?_)
  rw [norm_mul]
  exact mul_le_mul_of_nonneg_right (hf x) (norm_nonneg _)

/-- continuous and zero wherever a function of compact support is zero: integrable -/
lemma int_of {E : Type*} [NormedAddCommGroup E] {k : Space → ℝ} {G : Space → E} (hk : Continuous k) (cG : HasCompactSupport G)
    (h : ∀ x, G x = 0 → k x = 0) : Integrable k volume :=
  hk.integrable_of_hasCompactSupport (cG.mono fun x hx h0 => hx (h x h0))

/-! ## 1. the equation may be tested with C^1 functions of compact support -/

/-- mollifying is uniformly close to the identity for a continuous function of compact support -/
lemma unif {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] [CompleteSpace E] {h : Space → E} (hc : Continuous h) (hs : HasCompactSupport h)
    {ε : ℝ} (hε : 0 < ε) : ∃ δ > 0, ∀ ρ : ContDiffBump (0 : Space), ρ.rOut < δ → ∀ x, ‖(∫ t, ρ.normed volume t • h (x - t)) - h x‖ ≤ ε := by
  obtain ⟨δ, hδ, H⟩ := Metric.uniformContinuous_iff.1 (hs.uniformContinuous_of_continuous hc) ε hε
  refine ⟨δ, hδ, fun ρ hρ x => ?_⟩
  have h1 : dist ((ρ.normed volume ⋆[ContinuousLinearMap.lsmul ℝ ℝ, volume] h : Space → E) x) (h x) ≤ ε :=
    ρ.dist_normed_convolution_le hc.aestronglyMeasurable fun y hy => (H (lt_trans (mem_ball.1 hy) hρ)).le
  rw [dist_eq_norm] at h1
  exact h1

/-- a C^1 function of compact support is a potential of its gradient -/
lemma pot {ψ : Space → ℝ} (h : ContDiff ℝ 1 ψ) (hs : HasCompactSupport ψ) : Potential ψ (gradient (𝕜 := ℝ) ψ) := by
  have hg := grad_cont h
  refine ⟨h.continuous.aestronglyMeasurable, hg.aestronglyMeasurable, fun R => ?_, fun R => ?_, fun χ hχ v => ?_⟩
  · exact ((h.continuous.pow 2).continuousOn.integrableOn_compact (isCompact_closedBall (0 : Space) R)).mono_set ball_subset_closedBall
  · exact ((hg.norm.pow 2).continuousOn.integrableOn_compact (isCompact_closedBall (0 : Space) R)).mono_set ball_subset_closedBall
  · have hχ1 : ContDiff ℝ 1 χ := hχ.1.of_le (by simp)
    have c1 : Continuous fun x => fderiv ℝ ψ x v := (h.continuous_fderiv (by simp)).clm_apply continuous_const
    have c2 : Continuous fun x => fderiv ℝ χ x v := (hχ1.continuous_fderiv (by simp)).clm_apply continuous_const
    have := integral_mul_fderiv_eq_neg_fderiv_mul_of_integrable (μ := (volume : Measure Space)) (𝕜 := ℝ) (f := ψ) (g := χ) (v := v)
      ((c1.mul hχ1.continuous).integrable_of_hasCompactSupport hχ.2.mul_left)
      ((h.continuous.mul c2).integrable_of_hasCompactSupport hs.mul_right)
      ((h.continuous.mul hχ1.continuous).integrable_of_hasCompactSupport hs.mul_right)
      (fun x _ => h.differentiable (by simp) x) (fun x _ => hχ1.differentiable (by simp) x)
    simp_rw [grad_inner]
    rw [this]
    simp_rw [mul_comm]

/-- smooth test functions close to a C^1 one, with gradients close too, all zero outside one ball -/
lemma smooth {ψ : Space → ℝ} (h : ContDiff ℝ 1 ψ) (hs : HasCompactSupport ψ) : ∃ R : ℝ, 0 < R ∧ ∀ ε : ℝ, 0 < ε → ∃ χ, Test χ ∧
    (∀ x, |χ x - ψ x| ≤ ε) ∧ (∀ x, ‖gradient (𝕜 := ℝ) χ x - gradient (𝕜 := ℝ) ψ x‖ ≤ ε) ∧
    ∀ x, R ≤ ‖x‖ → χ x - ψ x = 0 ∧ gradient (𝕜 := ℝ) χ x - gradient (𝕜 := ℝ) ψ x = 0 := by
  obtain ⟨R, hR, h0⟩ := out hs
  obtain ⟨R', hR', h0'⟩ := out (grad_supp hs)
  refine ⟨max R R' + 1, by positivity, fun ε hε => ?_⟩
  obtain ⟨δ1, d1, H1⟩ := unif h.continuous hs hε
  obtain ⟨δ2, d2, H2⟩ := unif (grad_cont h) (grad_supp hs) hε
  have hδ : 0 < min (min δ1 δ2) 1 := lt_min (lt_min d1 d2) one_pos
  let ρ : ContDiffBump (0 : Space) := ⟨min (min δ1 δ2) 1 / 4, min (min δ1 δ2) 1 / 2, by linarith, by linarith⟩
  have hρ : ρ.rOut < min (min δ1 δ2) 1 := by change min (min δ1 δ2) 1 / 2 < _; linarith
  have hl : LocallyIntegrable ψ volume := h.continuous.locallyIntegrable
  have hv : ∀ x, (ψ ⋆[ContinuousLinearMap.mul ℝ ℝ, volume] ρ.normed volume) x = ∫ t, ρ.normed volume t • ψ (x - t) := by
    intro x
    rw [convolution_def, ← integral_sub_left_eq_self _ volume x]
    simp [mul_comm]
  have hg := FEX2.M.gradMoll (pot h hs) hl (grad_cont h).locallyIntegrable ρ
  have far : ∀ x, max R R' + 1 ≤ ‖x‖ → ∀ t, ρ.normed volume t = 0 ∨ max R R' ≤ ‖x - t‖ := by
    intro x hx t
    by_cases ht : ρ.normed volume t = 0
    · exact Or.inl ht
    · right
      have h1 : t ∈ Function.support (ρ.normed volume) := ht
      rw [ρ.support_normed_eq] at h1
      have h2 := mem_ball_zero_iff.1 h1
      have h3 := hρ.trans_le (min_le_right _ _)
      have := norm_sub_norm_le x t
      linarith
  refine ⟨ψ ⋆[ContinuousLinearMap.mul ℝ ℝ, volume] ρ.normed volume,
    ⟨ρ.hasCompactSupport_normed.contDiff_convolution_right (n := ⊤) _ hl (ρ.contDiff_normed (n := ⊤)), hs.convolution _ ρ.hasCompactSupport_normed⟩,
    fun x => ?_, fun x => ?_, fun x hx => ⟨?_, ?_⟩⟩
  · rw [hv]; exact H1 ρ (hρ.trans_le ((min_le_left _ _).trans (min_le_left _ _))) x
  · rw [hg]; exact H2 ρ (hρ.trans_le ((min_le_left _ _).trans (min_le_right _ _))) x
  · rw [hv, h0 x (by linarith [le_max_left R R']), sub_zero]
    refine integral_eq_zero_of_ae (Eventually.of_forall fun t => ?_)
    rcases far x hx t with e | e
    · simp [e]
    · simp [h0 _ ((le_max_left _ _).trans e)]
  · rw [hg, h0' x (by linarith [le_max_right R R']), sub_zero]
    refine integral_eq_zero_of_ae (Eventually.of_forall fun t => ?_)
    rcases far x hx t with e | e
    · simp [e]
    · simp [h0' _ ((le_max_right _ _).trans e)]

/-- the equation, tested with a C^1 function of compact support -/
lemma test1 {K : SOB1.Coef} {f : Space → ℝ} {g : Space → Space} (mf : Measurable f) {m : ℝ} (hf : ∀ x, |f x| ≤ m) (hg : Continuous g)
    (hs : Solves K f g) {ψ : Space → ℝ} (hψ : ContDiff ℝ 1 ψ) (cψ : HasCompactSupport ψ) :
    (∫ x, inner ℝ (K.Df (g x)) (gradient (𝕜 := ℝ) ψ x)) = - ∫ x, f x * ψ x := by
  have hD : Continuous fun x => K.Df (g x) := K.Df_continuous.comp hg
  obtain ⟨R, hR, H⟩ := smooth hψ cψ
  set S := ball (0 : Space) R
  have i1 : Integrable (S.indicator fun x => ‖K.Df (g x)‖ + m) volume := by
    refine (integrable_indicator_iff measurableSet_ball).2 ?_
    exact ((hD.norm.add continuous_const).continuousOn.integrableOn_compact (isCompact_closedBall (0 : Space) R)).mono_set ball_subset_closedBall
  set C := ∫ x, S.indicator (fun x => ‖K.Df (g x)‖ + m) x
  have a1 : Integrable (fun x => inner ℝ (K.Df (g x)) (gradient (𝕜 := ℝ) ψ x)) volume :=
    int_of (hD.inner (grad_cont hψ)) (grad_supp cψ) fun x h0 => by simp only [h0, inner_zero_right]
  have a2 := fint mf hf hψ.continuous cψ
  have key : ∀ ε : ℝ, 0 < ε → |(∫ x, inner ℝ (K.Df (g x)) (gradient (𝕜 := ℝ) ψ x)) + ∫ x, f x * ψ x| ≤ ε * C := by
    intro ε hε
    obtain ⟨χ, hχ, b1, b2, b3⟩ := H ε hε
    obtain ⟨c1, c2⟩ := hs χ hχ
    have c3 := fint mf hf hχ.1.continuous hχ.2
    have e : (∫ x, inner ℝ (K.Df (g x)) (gradient (𝕜 := ℝ) ψ x)) + ∫ x, f x * ψ x =
        - ∫ x, (inner ℝ (K.Df (g x)) (gradient (𝕜 := ℝ) χ x - gradient (𝕜 := ℝ) ψ x) + f x * (χ x - ψ x)) := by
      have : (fun x => inner ℝ (K.Df (g x)) (gradient (𝕜 := ℝ) χ x - gradient (𝕜 := ℝ) ψ x) + f x * (χ x - ψ x)) = fun x =>
          (inner ℝ (K.Df (g x)) (gradient (𝕜 := ℝ) χ x) + f x * χ x) - (inner ℝ (K.Df (g x)) (gradient (𝕜 := ℝ) ψ x) + f x * ψ x) := by
        funext x; rw [inner_sub_right]; ring
      have s1 : (∫ x, ((inner ℝ (K.Df (g x)) (gradient (𝕜 := ℝ) χ x) + f x * χ x) - (inner ℝ (K.Df (g x)) (gradient (𝕜 := ℝ) ψ x) + f x * ψ x))) =
          (∫ x, (inner ℝ (K.Df (g x)) (gradient (𝕜 := ℝ) χ x) + f x * χ x)) - ∫ x, (inner ℝ (K.Df (g x)) (gradient (𝕜 := ℝ) ψ x) + f x * ψ x) :=
        integral_sub (c1.add c3) (a1.add a2)
      rw [this, s1, integral_add c1 c3, integral_add a1 a2, c2]; ring
    rw [e, abs_neg, ← integral_const_mul, ← Real.norm_eq_abs]
    refine norm_integral_le_of_norm_le (i1.const_mul ε) (Eventually.of_forall fun x => ?_)
    by_cases hx : x ∈ S
    · rw [Set.indicator_of_mem hx]
      have h1 := (norm_inner_le_norm (𝕜 := ℝ) (K.Df (g x)) (gradient (𝕜 := ℝ) χ x - gradient (𝕜 := ℝ) ψ x)).trans
        (mul_le_mul_of_nonneg_left (b2 x) (norm_nonneg _))
      have h2 : ‖f x * (χ x - ψ x)‖ ≤ m * ε := by
        rw [norm_mul]; exact mul_le_mul (hf x) (b1 x) (norm_nonneg _) ((abs_nonneg _).trans (hf x))
      refine (norm_add_le _ _).trans ?_
      linarith
    · rw [Set.indicator_of_notMem hx]
      obtain ⟨z1, z2⟩ := b3 x (by simpa [S] using hx)
      simp [z1, z2]
  have h0 : |(∫ x, inner ℝ (K.Df (g x)) (gradient (𝕜 := ℝ) ψ x)) + ∫ x, f x * ψ x| ≤ 0 := by
    have t1 : Tendsto (fun ε : ℝ => ε * C) (𝓝[>] 0) (𝓝 (0 * C)) := (tendsto_id.mul_const C).mono_left nhdsWithin_le_nhds
    rw [zero_mul] at t1
    exact ge_of_tendsto t1 (eventually_nhdsWithin_of_forall fun ε hε => key ε hε)
  have := abs_nonpos_iff.1 h0
  linarith

/-! ## 2. difference quotients -/

def h (n : ℕ) : ℝ := 1 / ((n : ℝ) + 1)
lemma h_pos (n : ℕ) : 0 < h n := by unfold h; positivity
lemma h_le (n : ℕ) : h n ≤ 1 := by
  unfold h; rw [div_le_one (by positivity)]; have : (0:ℝ) ≤ n := by positivity
  linarith
lemma h_lim : Tendsto h atTop (𝓝[≠] 0) :=
  tendsto_nhdsWithin_iff.2 ⟨tendsto_one_div_add_atTop_nhds_zero_nat, Eventually.of_forall fun n => (h_pos n).ne'⟩

/-- the difference quotient of w in the direction v with step h n -/
def dq (w : Space → ℝ) (v : Space) (n : ℕ) (x : Space) : ℝ := (h n)⁻¹ * (w (x + h n • v) - w x)

lemma shift_le (n : ℕ) (v : Space) : ‖h n • v‖ ≤ ‖v‖ := by
  rw [norm_smul, Real.norm_eq_abs, abs_of_pos (h_pos n)]
  exact mul_le_of_le_one_left (norm_nonneg _) (h_le n)

lemma dq_contDiff {w : Space → ℝ} (hw : ContDiff ℝ 1 w) (v : Space) (n : ℕ) : ContDiff ℝ 1 (dq w v n) :=
  contDiff_const.mul ((hw.comp (contDiff_id.add contDiff_const)).sub hw)

lemma dq_grad {w : Space → ℝ} (hw : ContDiff ℝ 1 w) (v : Space) (n : ℕ) (x : Space) :
    gradient (𝕜 := ℝ) (dq w v n) x = (h n)⁻¹ • (gradient (𝕜 := ℝ) w (x + h n • v) - gradient (𝕜 := ℝ) w x) := by
  have d := hw.differentiable (by simp)
  have h1 : HasFDerivAt (fun y => w (y + h n • v)) (fderiv ℝ w (x + h n • v)) x := (hasFDerivAt_comp_add_right _).2 (d _).hasFDerivAt
  have h2 : HasFDerivAt (dq w v n) ((h n)⁻¹ • (fderiv ℝ w (x + h n • v) - fderiv ℝ w x)) x := (h1.sub (d x).hasFDerivAt).const_mul _
  refine ext_inner_right ℝ fun e => ?_
  rw [grad_inner, h2.fderiv, real_inner_smul_left, inner_sub_left, grad_inner, grad_inner]
  simp

lemma dq_lim {w : Space → ℝ} (hw : ContDiff ℝ 1 w) (v x : Space) : Tendsto (fun n => dq w v n x) atTop (𝓝 (inner ℝ (gradient (𝕜 := ℝ) w x) v)) := by
  rw [grad_inner]
  exact ((hw.differentiable (by simp) x).hasFDerivAt.hasLineDerivAt v).tendsto_slope_zero.comp h_lim

lemma dq_bound {w : Space → ℝ} (hw : ContDiff ℝ 1 w) (v : Space) (R : ℝ) : ∃ C : ℝ, 0 ≤ C ∧ ∀ n, ∀ x, ‖x‖ < R → |dq w v n x| ≤ C := by
  obtain ⟨C, hC⟩ := (isCompact_closedBall (0 : Space) (R + ‖v‖)).exists_bound_of_continuousOn (hw.continuous_fderiv (by simp)).continuousOn
  refine ⟨max C 0 * ‖v‖, by positivity, fun n x hx => ?_⟩
  have m1 : x ∈ closedBall (0 : Space) (R + ‖v‖) := by rw [mem_closedBall_zero_iff]; linarith [norm_nonneg v]
  have m2 : x + h n • v ∈ closedBall (0 : Space) (R + ‖v‖) := by
    rw [mem_closedBall_zero_iff]; linarith [norm_add_le x (h n • v), shift_le n v]
  have := (convex_closedBall (0 : Space) (R + ‖v‖)).norm_image_sub_le_of_norm_fderiv_le (𝕜 := ℝ) (f := w)
    (fun y _ => hw.differentiable (by simp) y) (fun y hy => (hC y hy).trans (le_max_left C 0)) m1 m2
  rw [add_sub_cancel_left, norm_smul, Real.norm_eq_abs, Real.norm_eq_abs, abs_of_pos (h_pos n)] at this
  unfold dq
  rw [abs_mul, abs_of_pos (inv_pos.2 (h_pos n)), inv_mul_le_iff₀ (h_pos n)]
  linarith

/-- the integral of a bounded function of bounded support times a difference quotient tends to the integral with the slope -/
lemma lim {w : Space → ℝ} (hw : ContDiff ℝ 1 w) (v : Space) {A : Space → ℝ} (mA : AEStronglyMeasurable A volume) {m R : ℝ}
    (hA : ∀ x, |A x| ≤ m) (h0 : ∀ x, R ≤ ‖x‖ → A x = 0) :
    Tendsto (fun n => ∫ x, A x * dq w v n x) atTop (𝓝 (∫ x, A x * inner ℝ (gradient (𝕜 := ℝ) w x) v)) := by
  obtain ⟨C, hC, H⟩ := dq_bound hw v R
  refine tendsto_integral_of_dominated_convergence (fun x => |A x| * C) (fun n => mA.mul (dq_contDiff hw v n).continuous.aestronglyMeasurable)
    ((int_ball mA hA h0).norm.mul_const C) (fun n => Eventually.of_forall fun x => ?_) (Eventually.of_forall fun x => (dq_lim hw v x).const_mul _)
  rw [norm_mul]
  by_cases hx : ‖x‖ < R
  · exact mul_le_mul_of_nonneg_left (H n x hx) (norm_nonneg _)
  · simp [h0 x (not_lt.1 hx)]

lemma bdd {A : Space → ℝ} (hA : Continuous A) (cA : HasCompactSupport A) : ∃ m, ∀ x, |A x| ≤ m := hA.bounded_above_of_compact_support cA

/-! ## 3. one inequality for phi >= 0 -/

/-- the energy density is convex and its slope is the flux -/
lemma convex (K : SOB1.Coef) (p q : Space) : inner ℝ (K.Df p) (q - p) ≤ K.Pf q - K.Pf p := by
  have h1 := Spine4.S2b.formB_bregman_lower K p (q - p)
  have h2 : 0 ≤ K.c / K.a0 ^ 2 * ((‖q - p‖ / 2) ^ 3 / (K.a0 + ‖q - p‖ / 2)) := by
    have := K.c_pos; have := K.a0_pos; positivity
  rw [add_sub_cancel] at h1
  linarith

/-- before the limit: the equation tested with (difference quotient of u) * phi, and the shift moved to phi -/
lemma step {K : SOB1.Coef} {f u : Space → ℝ} {g : Space → Space} (mf : Measurable f) {m : ℝ} (hf : ∀ x, |f x| ≤ m) (hu : ContDiff ℝ 1 u)
    (hug : ∀ x, gradient (𝕜 := ℝ) u x = g x) (hg : Continuous g) (hs : Solves K f g) {φ : Space → ℝ} (hφ : ContDiff ℝ 1 φ) (cφ : HasCompactSupport φ)
    (h0 : ∀ x, 0 ≤ φ x) (v : Space) (n : ℕ) :
    - (∫ x, (f x * φ x) * dq u v n x) ≤ (∫ x, K.Pf (g x) * dq φ (-v) n x) + ∫ x, inner ℝ (K.Df (g x)) (gradient (𝕜 := ℝ) φ x) * dq u v n x := by
  have hD : Continuous fun x => K.Df (g x) := K.Df_continuous.comp hg
  have hP : Continuous fun x => K.Pf (g x) := K.Pf_continuous.comp hg
  have hq := dq_contDiff hu v n
  have t := test1 mf hf hg hs (hq.mul hφ) cφ.mul_left
  have e1 : ∀ x, gradient (𝕜 := ℝ) (fun y => dq u v n y * φ y) x = (φ x * (h n)⁻¹) • (g (x + h n • v) - g x) + dq u v n x • gradient (𝕜 := ℝ) φ x := by
    intro x; rw [grad_mul hq hφ, dq_grad hu, hug, hug, smul_smul]
  have cs : Continuous fun x : Space => x + h n • v := continuous_id.add continuous_const
  have i1 : Integrable (fun x => inner ℝ (K.Df (g x)) (gradient (𝕜 := ℝ) (fun y => dq u v n y * φ y) x)) volume :=
    int_of (G := gradient (𝕜 := ℝ) fun y => dq u v n y * φ y) (hD.inner (grad_cont (hq.mul hφ))) (grad_supp cφ.mul_left)
      fun x h0 => by simp only [h0, inner_zero_right]
  have i2 : Integrable (fun x => φ x * (h n)⁻¹ * K.Pf (g (x + h n • v))) volume :=
    ((hφ.continuous.mul continuous_const).mul (hP.comp cs)).integrable_of_hasCompactSupport (cφ.mul_right.mul_right)
  have i3 : Integrable (fun x => φ x * (h n)⁻¹ * K.Pf (g x)) volume :=
    ((hφ.continuous.mul continuous_const).mul hP).integrable_of_hasCompactSupport (cφ.mul_right.mul_right)
  have i4 : Integrable (fun x => inner ℝ (K.Df (g x)) (gradient (𝕜 := ℝ) φ x) * dq u v n x) volume :=
    int_of ((hD.inner (grad_cont hφ)).mul hq.continuous) (grad_supp cφ) fun x h0 => by simp only [h0, inner_zero_right, zero_mul]
  have le : (∫ x, inner ℝ (K.Df (g x)) (gradient (𝕜 := ℝ) (fun y => dq u v n y * φ y) x)) ≤
      ∫ x, ((φ x * (h n)⁻¹ * K.Pf (g (x + h n • v)) - φ x * (h n)⁻¹ * K.Pf (g x)) + inner ℝ (K.Df (g x)) (gradient (𝕜 := ℝ) φ x) * dq u v n x) := by
    refine integral_mono i1 ((i2.sub i3).add i4) fun x => ?_
    simp only [e1, inner_add_right, inner_smul_right]
    have := mul_le_mul_of_nonneg_left (convex K (g x) (g (x + h n • v))) (mul_nonneg (h0 x) (inv_pos.2 (h_pos n)).le)
    linarith
  have sh : (∫ x, φ x * (h n)⁻¹ * K.Pf (g (x + h n • v))) = ∫ x, φ (x + h n • (-v)) * (h n)⁻¹ * K.Pf (g x) := by
    rw [← integral_add_right_eq_self (fun x => φ (x + h n • (-v)) * (h n)⁻¹ * K.Pf (g x)) (h n • v)]
    simp
  have cs' : HasCompactSupport fun x => φ (x + h n • (-v)) := cφ.comp_homeomorph (Homeomorph.addRight (h n • (-v)))
  have i5 : Integrable (fun x => φ (x + h n • (-v)) * (h n)⁻¹ * K.Pf (g x)) volume :=
    (((hφ.continuous.comp (continuous_id.add continuous_const)).mul continuous_const).mul hP).integrable_of_hasCompactSupport (cs'.mul_right.mul_right)
  have e2 : (∫ x, K.Pf (g x) * dq φ (-v) n x) = (∫ x, φ x * (h n)⁻¹ * K.Pf (g (x + h n • v))) - ∫ x, φ x * (h n)⁻¹ * K.Pf (g x) := by
    rw [sh, ← integral_sub i5 i3]
    refine integral_congr_ae (Eventually.of_forall fun x => ?_)
    simp only [dq]; ring
  have s1 : (∫ x, ((φ x * (h n)⁻¹ * K.Pf (g (x + h n • v)) - φ x * (h n)⁻¹ * K.Pf (g x)) + inner ℝ (K.Df (g x)) (gradient (𝕜 := ℝ) φ x) * dq u v n x)) =
      (∫ x, (φ x * (h n)⁻¹ * K.Pf (g (x + h n • v)) - φ x * (h n)⁻¹ * K.Pf (g x))) + ∫ x, inner ℝ (K.Df (g x)) (gradient (𝕜 := ℝ) φ x) * dq u v n x :=
    integral_add (i2.sub i3) i4
  rw [s1, integral_sub i2 i3, ← e2, t] at le
  have e3 : (∫ x, f x * (dq u v n x * φ x)) = ∫ x, (f x * φ x) * dq u v n x := integral_congr_ae (Eventually.of_forall fun x => by ring)
  rw [e3] at le
  exact le

/-- after the limit -/
lemma ineq {K : SOB1.Coef} {f u : Space → ℝ} {g : Space → Space} (mf : Measurable f) {m : ℝ} (hf : ∀ x, |f x| ≤ m) (hu : ContDiff ℝ 1 u)
    (hug : ∀ x, gradient (𝕜 := ℝ) u x = g x) (hg : Continuous g) (hs : Solves K f g) {φ : Space → ℝ} (hφ : ContDiff ℝ 1 φ) (cφ : HasCompactSupport φ)
    (h0 : ∀ x, 0 ≤ φ x) (v : Space) :
    - (∫ x, (f x * φ x) * inner ℝ (g x) v) ≤ (∫ x, K.Pf (g x) * inner ℝ (gradient (𝕜 := ℝ) φ x) (-v)) +
      ∫ x, inner ℝ (K.Df (g x)) (gradient (𝕜 := ℝ) φ x) * inner ℝ (g x) v := by
  have hD : Continuous fun x => K.Df (g x) := K.Df_continuous.comp hg
  have hP : Continuous fun x => K.Pf (g x) := K.Pf_continuous.comp hg
  obtain ⟨R, hR, z⟩ := out cφ
  obtain ⟨R', hR', z'⟩ := out (grad_supp cφ)
  obtain ⟨M, hM⟩ := bdd hφ.continuous cφ
  have l1 := lim hu v (A := fun x => f x * φ x) (mf.aestronglyMeasurable.mul hφ.continuous.aestronglyMeasurable) (m := m * M) (R := R)
    (fun x => by rw [abs_mul]; exact mul_le_mul (hf x) (hM x) (abs_nonneg _) ((abs_nonneg _).trans (hf x))) (fun x hx => by simp [z x hx])
  have cB : Continuous fun x => inner ℝ (K.Df (g x)) (gradient (𝕜 := ℝ) φ x) := hD.inner (grad_cont hφ)
  obtain ⟨B, hB⟩ := bdd cB ((grad_supp cφ).mono fun x hx h0 => hx (by simp only [h0, inner_zero_right]))
  have l2 := lim hu v cB.aestronglyMeasurable hB (R := R') (fun x hx => by simp [z' x hx])
  set S := ball (0 : Space) (max R R' + ‖v‖) with hS
  obtain ⟨Q, hQ⟩ := (isCompact_closedBall (0 : Space) (max R R' + ‖v‖)).exists_bound_of_continuousOn hP.continuousOn
  have l3 := lim hφ (-v) (A := S.indicator fun x => K.Pf (g x)) (hP.aestronglyMeasurable.indicator measurableSet_ball) (m := max Q 0) (R := max R R' + ‖v‖)
    (fun x => by
      by_cases hx : x ∈ S
      · rw [Set.indicator_of_mem hx]; exact (hQ x (ball_subset_closedBall hx)).trans (le_max_left _ _)
      · rw [Set.indicator_of_notMem hx]; simp)
    (fun x hx => Set.indicator_of_notMem (by simpa [hS] using hx) _)
  have e1 : ∀ n, (∫ x, S.indicator (fun x => K.Pf (g x)) x * dq φ (-v) n x) = ∫ x, K.Pf (g x) * dq φ (-v) n x := by
    intro n
    refine integral_congr_ae (Eventually.of_forall fun x => ?_)
    by_cases hx : x ∈ S
    · simp only [Set.indicator_of_mem hx]
    · have hx' : max R R' + ‖v‖ ≤ ‖x‖ := by simpa [hS] using hx
      have r1 : φ x = 0 := z x (by linarith [le_max_left R R', norm_nonneg v])
      have r2 : φ (x + h n • (-v)) = 0 := by
        refine z _ ?_
        have := norm_sub_le (x + h n • (-v)) (h n • (-v))
        rw [add_sub_cancel_right] at this
        have k := shift_le n (-v)
        rw [norm_neg] at k
        linarith [le_max_left R R']
      have r3 : dq φ (-v) n x = 0 := by unfold dq; rw [r1, r2]; simp
      simp only [r3, mul_zero]
  have e2 : (∫ x, S.indicator (fun x => K.Pf (g x)) x * inner ℝ (gradient (𝕜 := ℝ) φ x) (-v)) = ∫ x, K.Pf (g x) * inner ℝ (gradient (𝕜 := ℝ) φ x) (-v) := by
    refine integral_congr_ae (Eventually.of_forall fun x => ?_)
    by_cases hx : x ∈ S
    · simp only [Set.indicator_of_mem hx]
    · have hx' : max R R' + ‖v‖ ≤ ‖x‖ := by simpa [hS] using hx
      simp [z' x (by linarith [le_max_right R R', norm_nonneg v])]
  simp only [e1, e2] at l3
  simp only [hug] at l1 l2
  exact le_of_tendsto_of_tendsto' l1.neg (l3.add l2) fun n => step mf hf hu hug hg hs hφ cφ h0 v n

/-- the balance for phi >= 0: both directions together -/
lemma nonneg {K : SOB1.Coef} {f u : Space → ℝ} {g : Space → Space} (mf : Measurable f) {m : ℝ} (hf : ∀ x, |f x| ≤ m) (hu : ContDiff ℝ 1 u)
    (hug : ∀ x, gradient (𝕜 := ℝ) u x = g x) (hg : Continuous g) (hs : Solves K f g) {φ : Space → ℝ} (hφ : ContDiff ℝ 1 φ) (cφ : HasCompactSupport φ)
    (h0 : ∀ x, 0 ≤ φ x) (v : Space) :
    (∫ x, f x * φ x * inner ℝ (g x) v) = (∫ x, K.Pf (g x) * inner ℝ (gradient (𝕜 := ℝ) φ x) v) -
      ∫ x, inner ℝ (g x) v * inner ℝ (K.Df (g x)) (gradient (𝕜 := ℝ) φ x) := by
  have a := ineq mf hf hu hug hg hs hφ cφ h0 v
  have b := ineq mf hf hu hug hg hs hφ cφ h0 (-v)
  simp only [inner_neg_right, mul_neg, integral_neg, neg_neg] at a b
  simp_rw [mul_comm (inner ℝ (g _) v) (inner ℝ (K.Df (g _)) _)]
  linarith

/-! ## 4. phi of any sign -/

lemma signed {K : SOB1.Coef} {f u : Space → ℝ} {g : Space → Space} (mf : Measurable f) {m : ℝ} (hf : ∀ x, |f x| ≤ m) (hu : ContDiff ℝ 1 u)
    (hug : ∀ x, gradient (𝕜 := ℝ) u x = g x) (hg : Continuous g) (hs : Solves K f g) {φ : Space → ℝ} (hφ : ContDiff ℝ 1 φ) (cφ : HasCompactSupport φ)
    (v : Space) :
    (∫ x, f x * φ x * inner ℝ (g x) v) = (∫ x, K.Pf (g x) * inner ℝ (gradient (𝕜 := ℝ) φ x) v) -
      ∫ x, inner ℝ (g x) v * inner ℝ (K.Df (g x)) (gradient (𝕜 := ℝ) φ x) := by
  have hD : Continuous fun x => K.Df (g x) := K.Df_continuous.comp hg
  have hP : Continuous fun x => K.Pf (g x) := K.Pf_continuous.comp hg
  have hv : Continuous fun x => inner ℝ (g x) v := hg.inner continuous_const
  obtain ⟨R, hR, z⟩ := out cφ
  obtain ⟨M, hM⟩ := bdd hφ.continuous cφ
  have hM0 : 0 ≤ M := (abs_nonneg _).trans (hM 0)
  obtain ⟨_, _, H⟩ := FEX2.U.cutoff
  obtain ⟨η, tη, n1, -, n3, -, -, -⟩ := H R hR
  have cη : ContDiff ℝ 1 η := tη.1.of_le (by simp)
  have cb : ContDiff ℝ 1 fun x => M * η x := contDiff_const.mul cη
  have sb : HasCompactSupport fun x => M * η x := tη.2.mul_left
  have ca : ContDiff ℝ 1 fun x => φ x + M * η x := hφ.add cb
  have sa : HasCompactSupport fun x => φ x + M * η x := cφ.add sb
  have p := nonneg mf hf hu hug hg hs ca sa (fun x => by
    by_cases hx : x ∈ ball (0 : Space) R
    · rw [n3 x hx]; linarith [(abs_le.1 (hM x)).1]
    · rw [z x (by simpa using hx), zero_add]; exact mul_nonneg hM0 (n1 x)) v
  have q := nonneg mf hf hu hug hg hs cb sb (fun x => mul_nonneg hM0 (n1 x)) v
  have gr : ∀ x, gradient (𝕜 := ℝ) (fun x => φ x + M * η x) x = gradient (𝕜 := ℝ) φ x + gradient (𝕜 := ℝ) (fun x => M * η x) x := by
    intro x
    refine ext_inner_right ℝ fun e => ?_
    rw [inner_add_left, grad_inner, grad_inner, grad_inner, fderiv_fun_add (hφ.differentiable (by simp) x) (cb.differentiable (by simp) x)]
    rfl
  have I1 : ∀ {χ : Space → ℝ}, ContDiff ℝ 1 χ → HasCompactSupport χ → Integrable (fun x => f x * χ x * inner ℝ (g x) v) volume := fun a b => by
    simp_rw [mul_assoc]; exact fint mf hf (a.continuous.mul hv) b.mul_right
  have I2 : ∀ {χ : Space → ℝ}, ContDiff ℝ 1 χ → HasCompactSupport χ → Integrable (fun x => K.Pf (g x) * inner ℝ (gradient (𝕜 := ℝ) χ x) v) volume := fun a b =>
    int_of (hP.mul ((grad_cont a).inner continuous_const)) (grad_supp b) fun x h0 => by simp only [h0, inner_zero_left, mul_zero]
  have I3 : ∀ {χ : Space → ℝ}, ContDiff ℝ 1 χ → HasCompactSupport χ →
      Integrable (fun x => inner ℝ (g x) v * inner ℝ (K.Df (g x)) (gradient (𝕜 := ℝ) χ x)) volume := fun a b =>
    int_of (hv.mul (hD.inner (grad_cont a))) (grad_supp b) fun x h0 => by simp only [h0, inner_zero_right, mul_zero]
  simp only [gr, inner_add_left, inner_add_right, mul_add, add_mul] at p
  rw [integral_add (I1 hφ cφ) (I1 cb sb), integral_add (I2 hφ cφ) (I2 cb sb), integral_add (I3 hφ cφ) (I3 cb sb)] at p
  linarith

end FEX6.D

/-- D1. the balance of forces inside a solution with a C^1 potential -/
theorem FEX6.stress (K : SOB1.Coef) : FEX6.Stress K := by
  intro f u g hb hu hug hg hs φ v hφ
  obtain ⟨mf, -, m, hf⟩ := hb
  exact FEX6.D.signed mf hf hu hug hg hs (hφ.1.of_le (by simp)) hφ.2 v

#print axioms FEX6.stress
