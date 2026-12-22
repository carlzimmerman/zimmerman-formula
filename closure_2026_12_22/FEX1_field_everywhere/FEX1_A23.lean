import FEX1_Statement
import Mathlib

noncomputable section
open MeasureTheory Metric Set Filter Topology
open scoped ContDiff
namespace FEX1.A23
open Astra63.Gap (Space)

/-! ## 1. The mean A(x) = ∫_0^1 s^2 f0(s x) ds -/

/-- the weighted mean of f along the ray to x -/
def A (f : Space → ℝ) (x : Space) : ℝ := ∫ s in (0:ℝ)..1, s ^ 2 * f (s • x)

theorem A_continuous {f : Space → ℝ} (hf : Continuous f) : Continuous (A f) := by
  unfold A
  refine intervalIntegral.continuous_parametric_intervalIntegral_of_continuous' ?_ 0 1
  fun_prop

theorem A_nonneg {f : Space → ℝ} (h0 : ∀ x, 0 ≤ f x) (x : Space) : 0 ≤ A f x :=
  intervalIntegral.integral_nonneg zero_le_one fun s _ => mul_nonneg (sq_nonneg s) (h0 _)

theorem A_round {f : Space → ℝ} (hr : ∀ x y, ‖x‖ = ‖y‖ → f x = f y) {x y : Space} (h : ‖x‖ = ‖y‖) :
    A f x = A f y := by
  unfold A
  congr 1; funext s
  rw [hr (s • x) (s • y) (by rw [norm_smul, norm_smul, h])]

theorem A_hasFDerivAt {f : Space → ℝ} (hf : ContDiff ℝ ∞ f) (hc : HasCompactSupport f) (x : Space) :
    HasFDerivAt (A f) (∫ s in (0:ℝ)..1, (s ^ 2 * s) • fderiv ℝ f (s • x)) x := by
  have hd : Continuous (fderiv ℝ f) := hf.continuous_fderiv (by simp)
  obtain ⟨C, hC⟩ := (hc.fderiv (𝕜 := ℝ)).exists_bound_of_continuous hd
  have hfc := hf.continuous
  refine intervalIntegral.hasFDerivAt_integral_of_dominated_of_fderiv_le (𝕜 := ℝ) (s := univ) (bound := fun _ => C)
    (F := fun x s => s ^ 2 * f (s • x)) (F' := fun x s => (s ^ 2 * s) • fderiv ℝ f (s • x))
    univ_mem ?_ ?_ ?_ ?_ ?_ ?_
  · exact Eventually.of_forall fun y => Continuous.aestronglyMeasurable (by fun_prop)
  · exact Continuous.intervalIntegrable (by fun_prop) _ _
  · exact Continuous.aestronglyMeasurable (by fun_prop)
  · refine Eventually.of_forall fun s hs y _ => ?_
    rw [uIoc_of_le zero_le_one] at hs
    rw [norm_smul, Real.norm_eq_abs, abs_of_nonneg (by have := hs.1; positivity)]
    have h1 : s ^ 2 * s ≤ 1 := by
      have := pow_le_one₀ (n := 3) hs.1.le hs.2
      nlinarith
    calc _ ≤ 1 * ‖fderiv ℝ f (s • y)‖ := mul_le_mul_of_nonneg_right h1 (norm_nonneg _)
      _ ≤ C := by rw [one_mul]; exact hC _
  · exact intervalIntegrable_const
  · refine Eventually.of_forall fun s _ y _ => ?_
    have h1 : HasFDerivAt (fun y : Space => s • y) (s • ContinuousLinearMap.id ℝ Space) y :=
      (hasFDerivAt_id y).const_smul s
    have h2 := ((hf.differentiable (by simp) (s • y)).hasFDerivAt.comp y h1).const_mul (s ^ 2)
    refine h2.congr_fderiv ?_
    ext v
    simp [mul_assoc]

theorem A_fderiv_continuous {f : Space → ℝ} (hf : ContDiff ℝ ∞ f) (hc : HasCompactSupport f) :
    Continuous (fderiv ℝ (A f)) := by
  have hd : Continuous (fderiv ℝ f) := hf.continuous_fderiv (by simp)
  rw [show fderiv ℝ (A f) = fun x => ∫ s in (0:ℝ)..1, (s ^ 2 * s) • fderiv ℝ f (s • x) from
    funext fun x => (A_hasFDerivAt hf hc x).fderiv]
  refine intervalIntegral.continuous_parametric_intervalIntegral_of_continuous' ?_ 0 1
  fun_prop

/-- t^3 A(t x) is the mass integral along the ray -/
theorem A_scale (f : Space → ℝ) (x : Space) (t : ℝ) :
    t ^ 3 * A f (t • x) = ∫ s in (0:ℝ)..t, s ^ 2 * f (s • x) := by
  have h := intervalIntegral.mul_integral_comp_mul_right (a := 0) (b := 1) (f := fun s => s ^ 2 * f (s • x)) t
  rw [zero_mul, one_mul] at h
  rw [← h]
  unfold A
  rw [show t ^ 3 = t * t ^ 2 by ring, mul_assoc, ← intervalIntegral.integral_const_mul]
  congr 2; funext s
  rw [smul_smul]; ring

/-- the divergence of A(x) x is f -/
theorem A_div {f : Space → ℝ} (hf : ContDiff ℝ ∞ f) (hc : HasCompactSupport f) (x : Space) :
    3 * A f x + fderiv ℝ (A f) x x = f x := by
  have hfc := hf.continuous
  have h1 : HasDerivAt (fun t : ℝ => ∫ s in (0:ℝ)..t, s ^ 2 * f (s • x)) (f x) 1 := by
    have hcc : Continuous fun s : ℝ => s ^ 2 * f (s • x) := by fun_prop
    have := intervalIntegral.integral_hasDerivAt_right (hcc.intervalIntegrable 0 1)
      (hcc.stronglyMeasurableAtFilter _ _) hcc.continuousAt
    simpa using this
  have h2 : HasDerivAt (fun t : ℝ => t • x) x 1 := by simpa using (hasDerivAt_id (1:ℝ)).smul_const x
  have h3 : HasFDerivAt (A f) (fderiv ℝ (A f) x) ((1:ℝ) • x) := by
    rw [one_smul]; exact (A_hasFDerivAt hf hc x).differentiableAt.hasFDerivAt
  have h4 := (hasDerivAt_pow 3 (1:ℝ)).mul (h3.comp_hasDerivAt 1 h2)
  have h5 : HasDerivAt (fun t : ℝ => t ^ 3 * A f (t • x)) (f x) 1 := by
    rw [show (fun t : ℝ => t ^ 3 * A f (t • x)) = _ from funext (A_scale f x)]; exact h1
  have := h4.unique h5
  simpa using this

/-! ## 2. The flux field A(x) x solves div F = f weakly -/

theorem flux_weak {f : Space → ℝ} (hf : ContDiff ℝ ∞ f) (hc : HasCompactSupport f) {φ : Space → ℝ} (hφ : Test φ) :
    Integrable (fun x => inner ℝ (A f x • x) (gradient φ x)) volume ∧
      (∫ x, inner ℝ (A f x • x) (gradient φ x)) = - ∫ x, f x * φ x := by
  obtain ⟨hφ1, hφc⟩ := hφ
  have hAc := A_continuous hf.continuous
  have hA'c := A_fderiv_continuous hf hc
  have hAd : Differentiable ℝ (A f) := fun x => (A_hasFDerivAt hf hc x).differentiableAt
  have hφd : Differentiable ℝ φ := hφ1.differentiable (by simp)
  have hφ'c : Continuous (fderiv ℝ φ) := hφ1.continuous_fderiv (by simp)
  have hφcc := hφ1.continuous
  let e : Fin 3 → Space := fun i => EuclideanSpace.single i 1
  let L : Fin 3 → Space →L[ℝ] ℝ := fun i => EuclideanSpace.proj i
  have hsum : ∀ x : Space, ∑ i, L i x • e i = x := by
    intro x; ext j
    simp [L, e, Finset.sum_apply, Pi.single_apply]
  have hin : ∀ x, inner ℝ (A f x • x) (gradient φ x) = ∑ i, (A f x * L i x) * fderiv ℝ φ x (e i) := by
    intro x
    rw [real_inner_comm, gradient, InnerProductSpace.toDual_symm_apply, map_smul, smul_eq_mul]
    conv_lhs => rw [← hsum x]
    rw [map_sum, Finset.mul_sum, hsum x]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [map_smul, smul_eq_mul]; ring
  have hI1 : ∀ i, Integrable (fun x => (A f x * L i x) * fderiv ℝ φ x (e i)) volume := fun i =>
    Continuous.integrable_of_hasCompactSupport (by fun_prop) ((hφc.fderiv_apply (𝕜 := ℝ) (e i)).mul_left)
  have hD : ∀ i x, HasFDerivAt (fun x => A f x * L i x) (A f x • L i + L i x • fderiv ℝ (A f) x) x := fun i x =>
    (hAd x).hasFDerivAt.mul (L i).hasFDerivAt
  have hD' : ∀ i x, fderiv ℝ (fun x => A f x * L i x) x (e i) = A f x + L i x * fderiv ℝ (A f) x (e i) := by
    intro i x; rw [(hD i x).fderiv]; simp [L, e]
  have hI2 : ∀ i, Integrable (fun x => (A f x + L i x * fderiv ℝ (A f) x (e i)) * φ x) volume := fun i =>
    Continuous.integrable_of_hasCompactSupport (by fun_prop) hφc.mul_left
  constructor
  · simp_rw [hin]; exact integrable_finsetSum _ fun i _ => hI1 i
  · simp_rw [hin]
    rw [integral_finsetSum _ fun i _ => hI1 i]
    have hp : ∀ i, ∫ x, (A f x * L i x) * fderiv ℝ φ x (e i) =
        - ∫ x, (A f x + L i x * fderiv ℝ (A f) x (e i)) * φ x := by
      intro i
      have := integral_mul_fderiv_eq_neg_fderiv_mul_of_integrable (μ := (volume : Measure Space)) (𝕜 := ℝ)
        (f := fun x => A f x * L i x) (g := φ) (v := e i) (by simp_rw [hD']; exact hI2 i) (hI1 i)
        (Continuous.integrable_of_hasCompactSupport (by fun_prop) hφc.mul_left)
        (fun x _ => (hD i x).differentiableAt) (fun x _ => hφd x)
      simp_rw [hD'] at this; exact this
    simp_rw [hp]
    rw [Finset.sum_neg_distrib, ← integral_finsetSum _ fun i _ => hI2 i]
    congr 2; funext x
    rw [← Finset.sum_mul, ← A_div hf hc x]
    congr 1
    have : fderiv ℝ (A f) x x = ∑ i, L i x * fderiv ℝ (A f) x (e i) := by
      conv_lhs => rw [← hsum x]
      rw [map_sum, hsum x]
      exact Finset.sum_congr rfl fun i _ => by rw [map_smul, smul_eq_mul]
    rw [Finset.sum_add_distrib, this]; simp

/-! ## 3. The mass inside r -/

theorem mass_inside {f : Space → ℝ} (hr : ∀ x y, ‖x‖ = ‖y‖ → f x = f y) {x : Space} (hx : x ≠ 0) :
    ∫ y in ball 0 ‖x‖, f y = 4 * Real.pi * ‖x‖ ^ 3 * A f x := by
  have hn : 0 < ‖x‖ := norm_pos_iff.2 hx
  set r := ‖x‖
  let e : Space := r⁻¹ • x
  have he : ‖e‖ = 1 := by
    simp only [e]; rw [norm_smul, norm_inv, norm_norm]; exact inv_mul_cancel₀ hn.ne'
  have hrad : ∀ y : Space, (ball (0:Space) r).indicator f y = (Iio r).indicator (fun s => f (s • e)) ‖y‖ := by
    intro y
    by_cases hy : ‖y‖ < r
    · rw [indicator_of_mem (by simpa using hy), indicator_of_mem (by simpa using hy)]
      exact hr _ _ (by rw [norm_smul, he, norm_norm, mul_one])
    · rw [indicator_of_notMem (by simpa using hy), indicator_of_notMem (by simpa using hy)]
  rw [← integral_indicator measurableSet_ball]
  simp_rw [hrad]
  rw [integral_fun_norm_addHaar (volume : Measure Space) ((Iio r).indicator fun s => f (s • e))]
  have hdim : Module.finrank ℝ Space = 3 := finrank_euclideanSpace_fin
  have hvol : (volume : Measure Space).real (ball 0 1) = 4 / 3 * Real.pi := by
    rw [Measure.real, InnerProductSpace.volume_ball_of_dim_odd (k := 1) (by rw [hdim]), hdim]
    rw [ENNReal.ofReal_one, one_pow, one_mul, ENNReal.toReal_ofReal (by positivity)]
    norm_num [Nat.doubleFactorial]; ring
  have hint : ∫ y in Ioi (0:ℝ), y ^ (3 - 1) • (Iio r).indicator (fun s => f (s • e)) y =
      ∫ s in (0:ℝ)..r, s ^ 2 * f (s • e) := by
    have h1 : (fun y : ℝ => y ^ (3 - 1) • (Iio r).indicator (fun s => f (s • e)) y) =
        (Iio r).indicator fun s => s ^ 2 * f (s • e) := by
      funext y; by_cases hy : y ∈ Iio r <;> simp [hy]
    rw [h1, setIntegral_indicator measurableSet_Iio, Ioi_inter_Iio, ← integral_Ioc_eq_integral_Ioo,
      intervalIntegral.integral_of_le hn.le]
  rw [hdim, hint, hvol, ← A_scale]
  have : r • e = x := by simp only [e]; rw [smul_smul, mul_inv_cancel₀ hn.ne', one_smul]
  rw [this, nsmul_eq_mul, smul_eq_mul]; push_cast; ring

/-! ## 4. The law solved for the pull -/

/-- the positive root t of d t^2 / (a0 + t) = y, d = 2 c / a0^2 -/
def T (K : SOB1.Coef) (y : ℝ) : ℝ := (y + √(y ^ 2 + 4 * K.a0 * (2 * K.c / K.a0 ^ 2) * y)) / (2 * (2 * K.c / K.a0 ^ 2))

theorem T_continuous (K : SOB1.Coef) : Continuous (T K) := by unfold T; fun_prop

theorem T_zero (K : SOB1.Coef) : T K 0 = 0 := by simp [T]

theorem T_nonneg (K : SOB1.Coef) {y : ℝ} (hy : 0 ≤ y) : 0 ≤ T K y := by
  have hc := K.c_pos; have ha := K.a0_pos
  unfold T; positivity

theorem T_law (K : SOB1.Coef) {y : ℝ} (hy : 0 ≤ y) :
    2 * K.c / K.a0 ^ 2 * (T K y ^ 2 / (K.a0 + T K y)) = y := by
  have ha := K.a0_pos
  have hd : 0 < 2 * K.c / K.a0 ^ 2 := by have := K.c_pos; positivity
  have hT := T_nonneg K hy
  have hs := Real.sq_sqrt (show 0 ≤ y ^ 2 + 4 * K.a0 * (2 * K.c / K.a0 ^ 2) * y by positivity)
  have hdef : 2 * (2 * K.c / K.a0 ^ 2) * T K y - y = √(y ^ 2 + 4 * K.a0 * (2 * K.c / K.a0 ^ 2) * y) := by
    unfold T; rw [mul_div_cancel₀ _ (by positivity)]; ring
  rw [← hdef] at hs
  generalize 2 * K.c / K.a0 ^ 2 = d at *
  rw [← mul_div_assoc, div_eq_iff (by positivity)]
  have : 4 * d * (d * T K y ^ 2 - y * (K.a0 + T K y)) = 0 := by linear_combination hs
  rcases mul_eq_zero.1 this with h | h
  · exact absurd h (by positivity)
  · linarith

theorem Df_eq (K : SOB1.Coef) (w : Space) : K.Df w = (2 * K.c / K.a0 ^ 2 * (‖w‖ / (K.a0 + ‖w‖))) • w := by
  have ha := K.a0_pos
  have := norm_nonneg w
  unfold SOB1.Coef.Df DRV1.muB
  rw [K.norm_scale]
  congr 2
  field_simp

/-! ## 5. The round field -/

/-- the field: along x, with the size that the law gives -/
def P (K : SOB1.Coef) (f : Space → ℝ) (x : Space) : Space := (T K (‖x‖ * A f x) / ‖x‖) • x

theorem P_norm (K : SOB1.Coef) {f : Space → ℝ} (h0 : ∀ x, 0 ≤ f x) (x : Space) : ‖P K f x‖ = T K (‖x‖ * A f x) := by
  have hT := T_nonneg K (mul_nonneg (norm_nonneg x) (A_nonneg h0 x))
  unfold P
  rw [norm_smul, Real.norm_eq_abs, abs_of_nonneg (by positivity)]
  by_cases hx : x = 0
  · subst hx; simp [T_zero]
  · exact div_mul_cancel₀ _ (norm_ne_zero_iff.2 hx)

theorem P_continuous (K : SOB1.Coef) {f : Space → ℝ} (hf : Continuous f) (h0 : ∀ x, 0 ≤ f x) : Continuous (P K f) := by
  have hA := A_continuous hf
  have hT : Continuous fun x : Space => T K (‖x‖ * A f x) := (T_continuous K).comp (continuous_norm.mul hA)
  refine continuous_iff_continuousAt.2 fun x => ?_
  by_cases hx : x = 0
  · subst hx
    have : P K f 0 = 0 := by simp [P]
    rw [ContinuousAt, this, tendsto_zero_iff_norm_tendsto_zero]
    simp_rw [P_norm K h0]
    simpa [T_zero] using hT.tendsto 0
  · exact (hT.continuousAt.div continuous_norm.continuousAt (norm_ne_zero_iff.2 hx)).smul continuousAt_id

theorem Df_P (K : SOB1.Coef) {f : Space → ℝ} (h0 : ∀ x, 0 ≤ f x) (x : Space) : K.Df (P K f x) = A f x • x := by
  by_cases hx : x = 0
  · subst hx; simp [P, Df_eq]
  have hn : 0 < ‖x‖ := norm_pos_iff.2 hx
  have hy := mul_nonneg hn.le (A_nonneg h0 x)
  have hl := T_law K hy
  have hT := T_nonneg K hy
  have ha := K.a0_pos
  rw [Df_eq, P_norm K h0, P, smul_smul]
  congr 1
  generalize T K (‖x‖ * A f x) = t at *
  have : 2 * K.c / K.a0 ^ 2 * (t / (K.a0 + t)) * (t / ‖x‖) = 2 * K.c / K.a0 ^ 2 * (t ^ 2 / (K.a0 + t)) / ‖x‖ := by ring
  rw [this, hl]; field_simp

theorem P_round (K : SOB1.Coef) {f : Space → ℝ} (hf : Continuous f) (h0 : ∀ x, 0 ≤ f x)
    (hr : ∀ x y, ‖x‖ = ‖y‖ → f x = f y) : Round K f (P K f) where
  cont := P_continuous K hf h0
  along x := ⟨_, div_nonneg (T_nonneg K (mul_nonneg (norm_nonneg x) (A_nonneg h0 x))) (norm_nonneg x), rfl⟩
  law x hx := by
    rw [mass_inside hr hx, P_norm K h0, mul_assoc, T_law K (mul_nonneg (norm_nonneg x) (A_nonneg h0 x))]; ring

/-! ## 6. The potential -/

/-- a unit vector -/
def e0 : Space := EuclideanSpace.single 0 1

theorem e0_norm : ‖e0‖ = 1 := by simp [e0]

/-- the potential: the integral of the pull along a ray -/
def U (K : SOB1.Coef) (f : Space → ℝ) (r : ℝ) : ℝ := ∫ s in (0:ℝ)..r, T K (s * A f (s • e0))

theorem U_deriv (K : SOB1.Coef) {f : Space → ℝ} (hf : Continuous f) (r : ℝ) :
    HasDerivAt (U K f) (T K (r * A f (r • e0))) r := by
  have hA := A_continuous hf
  have hcc : Continuous fun s : ℝ => T K (s * A f (s • e0)) := (T_continuous K).comp (by fun_prop)
  exact intervalIntegral.integral_hasDerivAt_right (hcc.intervalIntegrable 0 r)
    (hcc.stronglyMeasurableAtFilter _ _) hcc.continuousAt

theorem pot_deriv (K : SOB1.Coef) {f : Space → ℝ} (hf : Continuous f)
    (hr : ∀ x y, ‖x‖ = ‖y‖ → f x = f y) (x : Space) :
    HasFDerivAt (fun x : Space => U K f ‖x‖) (innerSL ℝ (P K f x)) x := by
  by_cases hx : x = 0
  · subst hx
    have h := (U_deriv K hf 0).hasFDerivAt.isLittleO
    have h2 : Tendsto (fun x : Space => ‖x‖) (𝓝 0) (𝓝 0) := by simpa using (continuous_norm (E := Space)).tendsto 0
    have h3 : (fun y : Space => U K f ‖y‖ - U K f 0 -
        (ContinuousLinearMap.toSpanSingleton ℝ (T K (0 * A f ((0:ℝ) • e0)))) (‖y‖ - 0)) =o[𝓝 0]
        fun y : Space => ‖y‖ - 0 := h.comp_tendsto h2
    refine HasFDerivAt.of_isLittleO ?_
    have h4 : P K f 0 = 0 := by simp [P]
    rw [h4]
    refine (h3.trans_isBigO (k := fun x : Space => x - 0) ?_).congr_left fun y => ?_
    · refine Asymptotics.IsBigO.of_bound 1 (Eventually.of_forall fun y => ?_)
      simp
    · simp [T_zero]
  · have h1 : HasFDerivAt (fun x : Space => ‖x‖) (‖x‖⁻¹ • innerSL ℝ x) x := by
      have h := (hasStrictFDerivAt_norm_sq x).hasFDerivAt.sqrt (by simpa using hx)
      simp only [Real.sqrt_sq (norm_nonneg _)] at h
      refine h.congr_fderiv ?_
      ext v; simp; ring
    refine ((U_deriv K hf ‖x‖).comp_hasFDerivAt x h1).congr_fderiv ?_
    rw [A_round hr (show ‖‖x‖ • e0‖ = ‖x‖ by rw [norm_smul, e0_norm, norm_norm, mul_one])]
    ext v
    simp [P]; ring

theorem P_potential (K : SOB1.Coef) {f : Space → ℝ} (hf : Continuous f) (h0 : ∀ x, 0 ≤ f x)
    (hr : ∀ x y, ‖x‖ = ‖y‖ → f x = f y) : Potential (fun x => U K f ‖x‖) (P K f) := by
  have hP := P_continuous K hf h0
  have hd := pot_deriv K hf hr
  have hU : Continuous fun x : Space => U K f ‖x‖ := continuous_iff_continuousAt.2 fun x => (hd x).continuousAt
  have hball : ∀ (g : Space → ℝ), Continuous g → ∀ R : ℝ, IntegrableOn g (ball 0 R) volume := fun g hg R =>
    (hg.continuousOn.integrableOn_compact (isCompact_closedBall 0 R)).mono_set ball_subset_closedBall
  refine ⟨hU.aestronglyMeasurable, hP.aestronglyMeasurable, hball _ (hU.pow 2), hball _ (hP.norm.pow 2), ?_⟩
  rintro ψ ⟨hψ, hψc⟩ v
  have hψ' : Continuous (fderiv ℝ ψ) := hψ.continuous_fderiv (by simp)
  have hψ0 := hψ.continuous
  have e1 : ∀ x, inner ℝ (gradient ψ x) v = fderiv ℝ ψ x v := fun x => by
    rw [gradient, InnerProductSpace.toDual_symm_apply]
  have e2 : ∀ x, fderiv ℝ (fun x : Space => U K f ‖x‖) x v = inner ℝ (P K f x) v := fun x => by
    rw [(hd x).fderiv]; rfl
  simp_rw [e1]
  have := integral_mul_fderiv_eq_neg_fderiv_mul_of_integrable (μ := (volume : Measure Space)) (𝕜 := ℝ)
    (f := fun x => U K f ‖x‖) (g := ψ) (v := v)
    (by simp_rw [e2]; exact Continuous.integrable_of_hasCompactSupport (by fun_prop) hψc.mul_left)
    (Continuous.integrable_of_hasCompactSupport (by fun_prop) ((hψc.fderiv_apply (𝕜 := ℝ) v).mul_left))
    (Continuous.integrable_of_hasCompactSupport (by fun_prop) hψc.mul_left)
    (fun x _ => (hd x).differentiableAt) (fun x _ => hψ.differentiable (by simp) x)
  rw [this]
  simp_rw [e2, mul_comm]

/-! ## 7. The two frozen statements -/

theorem roundGalaxy (K : SOB1.Coef) : FEX1.RoundGalaxy K := by
  intro f0 hf hc h0 hr
  refine ⟨fun x => U K f0 ‖x‖, P K f0, P_round K hf.continuous h0 hr, P_potential K hf.continuous h0 hr, fun φ hφ => ?_⟩
  simp_rw [Df_P K h0]
  exact flux_weak hf hc hφ

/-- a round smooth lump -/
def b (x : Space) : ℝ := Real.smoothTransition (2 - ‖x‖ ^ 2)

theorem b_smooth : ContDiff ℝ ∞ b :=
  Real.smoothTransition.contDiff.comp (contDiff_const.sub (contDiff_norm_sq ℝ))

theorem b_compact : HasCompactSupport b := by
  refine HasCompactSupport.intro (isCompact_closedBall (0:Space) 2) fun x hx => ?_
  have : 2 < ‖x‖ := by simpa using hx
  exact Real.smoothTransition.zero_of_nonpos (by nlinarith)

theorem b_nonneg (x : Space) : 0 ≤ b x := Real.smoothTransition.nonneg _

theorem b_int_pos : 0 < ∫ x, b x :=
  b_smooth.continuous.integral_pos_of_hasCompactSupport_nonneg_nonzero b_compact b_nonneg (x := 0)
    (by simp [b, Real.smoothTransition.one_of_one_le])

theorem roundReference (K : SOB1.Coef) : FEX1.RoundReference K := by
  intro M hM
  have hI := b_int_pos
  have h1 : ContDiff ℝ ∞ fun x => M / (∫ x, b x) * b x := contDiff_const.mul b_smooth
  have h2 : HasCompactSupport fun x => M / (∫ x, b x) * b x := b_compact.mul_left
  have h3 : ∀ x, 0 ≤ M / (∫ x, b x) * b x := fun x => mul_nonneg (div_nonneg hM hI.le) (b_nonneg x)
  have h4 : ∀ x y : Space, ‖x‖ = ‖y‖ → M / (∫ x, b x) * b x = M / (∫ x, b x) * b y := fun x y h => by
    unfold b; rw [h]
  obtain ⟨u0, p, hp⟩ := roundGalaxy K _ h1 h2 h3 h4
  exact ⟨_, u0, p, h1, h2, h3, h4, by rw [integral_const_mul, div_mul_cancel₀ _ hI.ne'], hp⟩

end FEX1.A23

#print axioms FEX1.A23.roundGalaxy
#print axioms FEX1.A23.roundReference
