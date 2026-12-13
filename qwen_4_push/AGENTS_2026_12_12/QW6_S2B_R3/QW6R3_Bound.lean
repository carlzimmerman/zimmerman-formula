import QW6R3_EL
import QWMD_PoincareD
import QWMD_Wseq
import SOB1.Glue

/-!
# QW6_S2B_R3 — E2: the renormalised uniform bound on growing balls

Lane QW6_S2B_R3, qwen_4_push wave 2026-12-12. Information only; adopts nothing; changes no gate
word.

The renormalisation is SOB1 A7/A9's: fix a background `G : H Omega` and a residual source flux
`R : L^2`, and consider the minimiser `u` of
`Qfun K v - <R, grad v> - <Df (grad G), grad v>` (a functional of the QW5_S2B_MULTID shape, so its
unique minimiser is the record's `existsUniqueMin`). With `w = u - G`, E1's weak equation tested
at `v = w` gives the **shifted energy identity**

  `∫ ⟪Df (grad u) - Df (grad G), grad u - grad G⟫ = ∫ ⟪R, grad u - grad G⟫`.

Form B's coercivity (`SOB1.RN.formB_lower`) and A9's pointwise inequality
(`SOB1.GL.bound3_pointwise`) then give the **uniform bound**

  `∫ wt kappa a0 (grad G) * ‖grad u - grad G‖² ≤ ∫ ‖R‖² / wt kappa a0 (grad G)`,

whose right side is a fixed integral over the ball: it contains no ball radius. On any region where
the background weight is bounded below this is the local bound E2 asks for.
-/

noncomputable section

open MeasureTheory Filter Topology
open scoped ContDiff ENNReal InnerProductSpace RealInnerProductSpace

namespace QW6.S2bR3

set_option maxHeartbeats 1600000

open QW5.S2bMulti

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]
  [MeasurableSpace E] [BorelSpace E]

variable {Ω : Set E}

/-- The flux normalisation `kappa = 2 c / a0^2` of form B. -/
noncomputable def kappa (K : SOB1.Coef) : ℝ := 2 * K.c / K.a0 ^ 2

theorem kappa_pos (K : SOB1.Coef) : 0 < kappa K := by
  have h1 := K.c_pos; have h2 := K.a0_pos
  unfold kappa; positivity

/-- The record's `Df` is `kappa • gB` with `gB` the SOB1 flux (`SOB1.Df_eq`). -/
theorem Df_eq_kappa (K : SOB1.Coef) (w : E) :
    K.Df w = kappa K • SOB1.gB K.a0 w :=
  SOB1.Df_eq K w

/-- The source flux functional `v |-> ∫ ⟪R, grad v⟫`. -/
def fluxFun (R : Lp E 2 (μΩ Ω)) : H Ω →L[ℝ] ℝ :=
  (innerSL ℝ R).comp (grad Ω)

theorem fluxFun_apply (R : Lp E 2 (μΩ Ω)) (v : H Ω) :
    fluxFun R v = ∫ x, ⟪R x, grad Ω v x⟫_ℝ ∂(μΩ Ω) := by
  rw [fluxFun]
  simp only [ContinuousLinearMap.comp_apply, innerSL_apply_apply, L2.inner_def]

/-- The subgradient functional evaluated at an arbitrary element, as an integral. -/
theorem subgradFun_eq_integral (K : SOB1.Coef) (y z : H Ω) :
    subgradFun K y z = ∫ x, ⟪K.Df (grad Ω y x), grad Ω z x⟫_ℝ ∂(μΩ Ω) := by
  rw [subgradFun_apply, L2.inner_def]
  refine integral_congr_ae ?_
  filter_upwards [DfLp_coeFn K y] with x hx
  rw [hx]

/-- `⟪Df a, b⟫` is integrable along any two `H Omega` gradients. -/
theorem integrable_inner_Df (K : SOB1.Coef) (y z : H Ω) :
    Integrable (fun x => ⟪K.Df (grad Ω y x), grad Ω z x⟫_ℝ) (μΩ Ω) := by
  have hy := Lp.memLp (grad Ω y)
  have hz := Lp.memLp (grad Ω z)
  have h2 : Integrable (fun x => ‖grad Ω y x‖ * ‖grad Ω z x‖) (μΩ Ω) :=
    hy.norm.integrable_mul hz.norm
  have hmeas : AEStronglyMeasurable
      (fun x => ⟪K.Df (grad Ω y x), grad Ω z x⟫_ℝ) (μΩ Ω) :=
    (K.Df_continuous.comp_aestronglyMeasurable hy.aestronglyMeasurable).inner
      hz.aestronglyMeasurable
  refine Integrable.mono' (h2.const_mul (2 * K.c / K.a0 ^ 2)) hmeas ?_
  filter_upwards with x
  have h := pf_line_bound K (grad Ω y x) (grad Ω z x)
  rw [Real.norm_eq_abs]
  calc |⟪K.Df (grad Ω y x), grad Ω z x⟫_ℝ|
      ≤ (2 * K.c / K.a0 ^ 2) * ‖grad Ω y x‖ * ‖grad Ω z x‖ := h
    _ = (2 * K.c / K.a0 ^ 2) * (‖grad Ω y x‖ * ‖grad Ω z x‖) := by ring

/-- The pointwise difference of two gradients is `L^2`. -/
theorem memLp_grad_sub (y z : H Ω) :
    MemLp (fun x => grad Ω y x - grad Ω z x) 2 (μΩ Ω) :=
  MemLp.ae_eq (grad_sub_coeFn y z) (Lp.memLp (grad Ω (y - z)))

/-- `⟪Df (grad y), grad z₁ - grad z₂⟫` is integrable. -/
theorem integrable_inner_Df_sub (K : SOB1.Coef) (y z₁ z₂ : H Ω) :
    Integrable (fun x => ⟪K.Df (grad Ω y x), grad Ω z₁ x - grad Ω z₂ x⟫_ℝ) (μΩ Ω) := by
  have hy := Lp.memLp (grad Ω y)
  have hz := memLp_grad_sub z₁ z₂
  have h2 : Integrable (fun x => ‖grad Ω y x‖ * ‖grad Ω z₁ x - grad Ω z₂ x‖) (μΩ Ω) :=
    hy.norm.integrable_mul hz.norm
  have hmeas : AEStronglyMeasurable
      (fun x => ⟪K.Df (grad Ω y x), grad Ω z₁ x - grad Ω z₂ x⟫_ℝ) (μΩ Ω) :=
    (K.Df_continuous.comp_aestronglyMeasurable hy.aestronglyMeasurable).inner
      hz.aestronglyMeasurable
  refine Integrable.mono' (h2.const_mul (2 * K.c / K.a0 ^ 2)) hmeas ?_
  filter_upwards with x
  have h := pf_line_bound K (grad Ω y x) (grad Ω z₁ x - grad Ω z₂ x)
  rw [Real.norm_eq_abs]
  calc |⟪K.Df (grad Ω y x), grad Ω z₁ x - grad Ω z₂ x⟫_ℝ|
      ≤ (2 * K.c / K.a0 ^ 2) * ‖grad Ω y x‖ * ‖grad Ω z₁ x - grad Ω z₂ x‖ := h
    _ = (2 * K.c / K.a0 ^ 2) * (‖grad Ω y x‖ * ‖grad Ω z₁ x - grad Ω z₂ x‖) := by ring

/-- The renormalised functional: `Qfun - <R, grad .> - <Df (grad G), grad .>`. -/
def renormFun (K : SOB1.Coef) (R : Lp E 2 (μΩ Ω)) (G : H Ω) (v : H Ω) : ℝ :=
  Jfun K (fluxFun R + subgradFun K G) v

/-- **The renormalised minimiser exists and is unique** on every bounded measurable domain: it is
the QW5_S2bMulti minimiser with `ell = fluxFun R + subgradFun K G`. -/
theorem existsUniqueMin_renorm (h2 : 2 ≤ Module.finrank ℝ E) (hΩm : MeasurableSet Ω)
    (hΩb : Bornology.IsBounded Ω) (K : SOB1.Coef) (R : Lp E 2 (μΩ Ω)) (G : H Ω) :
    ∃! u : H Ω, ∀ y : H Ω, renormFun K R G u ≤ renormFun K R G y := by
  obtain ⟨u, hu, huniq⟩ := existsUniqueMin_of_bounded h2 hΩm hΩb K (fluxFun R + subgradFun K G)
  exact ⟨u, hu, fun v hv => huniq v hv⟩

/-- **On the ball**: the renormalised minimiser exists on every `Metric.ball c r`. -/
theorem existsUniqueMin_renorm_ball (h2 : 2 ≤ Module.finrank ℝ E) (c : E) (r : ℝ)
    (K : SOB1.Coef) (R : Lp E 2 (μΩ (Metric.ball c r))) (G : H (Metric.ball c r)) :
    ∃! u : H (Metric.ball c r), ∀ y : H (Metric.ball c r),
      renormFun K R G u ≤ renormFun K R G y :=
  existsUniqueMin_renorm h2 measurableSet_ball Metric.isBounded_ball K R G

/-- **E1 at the renormalised minimiser**: the weak equation against every `v : H Omega`. -/
theorem el_renorm (K : SOB1.Coef) (R : Lp E 2 (μΩ Ω)) (G : H Ω) {u : H Ω}
    (hu : ∀ y : H Ω, renormFun K R G u ≤ renormFun K R G y) :
    ∀ v : H Ω, subgradFun K u v = fluxFun R v + subgradFun K G v :=
  el_of_min K (fluxFun R + subgradFun K G) hu

/-! ## The shifted energy identity -/

/-- `grad (u - G)` paired against an `L^2` field is the pairing against `grad u - grad G`. -/
theorem integral_inner_grad_sub {F : E → E} (y z : H Ω) :
    ∫ x, ⟪F x, grad Ω (y - z) x⟫_ℝ ∂(μΩ Ω)
      = ∫ x, ⟪F x, grad Ω y x - grad Ω z x⟫_ℝ ∂(μΩ Ω) := by
  refine integral_congr_ae ?_
  filter_upwards [grad_sub_coeFn y z] with x hx
  rw [hx]

/-- **The shifted energy identity of the renormalised minimiser** (test `v = u - G`):
`∫ ⟪Df (grad u) - Df (grad G), grad u - grad G⟫ = ∫ ⟪R, grad u - grad G⟫`. -/
theorem shift_energy (K : SOB1.Coef) (R : Lp E 2 (μΩ Ω)) (G : H Ω) {u : H Ω}
    (hu : ∀ y : H Ω, renormFun K R G u ≤ renormFun K R G y) :
    ∫ x, ⟪K.Df (grad Ω u x) - K.Df (grad Ω G x),
        grad Ω u x - grad Ω G x⟫_ℝ ∂(μΩ Ω)
      = ∫ x, ⟪R x, grad Ω u x - grad Ω G x⟫_ℝ ∂(μΩ Ω) := by
  have h := el_renorm K R G hu (u - G)
  rw [subgradFun_eq_integral, fluxFun_apply, subgradFun_eq_integral] at h
  rw [integral_inner_grad_sub (F := fun x => K.Df (grad Ω u x)) u G,
    integral_inner_grad_sub (F := fun x => R x) u G,
    integral_inner_grad_sub (F := fun x => K.Df (grad Ω G x)) u G] at h
  have h1 : ∫ x, ⟪K.Df (grad Ω u x) - K.Df (grad Ω G x),
        grad Ω u x - grad Ω G x⟫_ℝ ∂(μΩ Ω)
      = ∫ x, (⟪K.Df (grad Ω u x), grad Ω u x - grad Ω G x⟫_ℝ
          - ⟪K.Df (grad Ω G x), grad Ω u x - grad Ω G x⟫_ℝ) ∂(μΩ Ω) := by
    refine integral_congr_ae (Filter.Eventually.of_forall fun x => ?_)
    change ⟪K.Df (grad Ω u x) - K.Df (grad Ω G x), grad Ω u x - grad Ω G x⟫_ℝ
      = ⟪K.Df (grad Ω u x), grad Ω u x - grad Ω G x⟫_ℝ
        - ⟪K.Df (grad Ω G x), grad Ω u x - grad Ω G x⟫_ℝ
    rw [inner_sub_left]
  rw [h1, integral_sub (integrable_inner_Df_sub K u u G) (integrable_inner_Df_sub K G u G)]
  linarith [h]

/-! ## The pointwise coercivity with the background weight -/

/-- `wt` is the exact coercivity weight of form B's flux at background `a`. -/
theorem wt_coercive (K : SOB1.Coef) (a b : E) :
    SOB1.GL.wt (kappa K) K.a0 a * ‖b‖ ^ 2 ≤
      kappa K * ⟪SOB1.gB K.a0 (a + b) - SOB1.gB K.a0 a, b⟫_ℝ := by
  have h := SOB1.RN.formB_lower K.a0_pos a b
  have hden : (0 : ℝ) ≤ 8 * K.a0 := by linarith [K.a0_pos]
  have hmin : min (‖a‖ / (8 * K.a0)) (1 / 2 : ℝ) ≤
      min ((‖a‖ + ‖b‖) / (8 * K.a0)) (1 / 2 : ℝ) :=
    min_le_min (div_le_div_of_nonneg_right (by linarith [norm_nonneg b]) hden) le_rfl
  have hstep : (1 / 2 : ℝ) * min (‖a‖ / (8 * K.a0)) (1 / 2) * ‖b‖ ^ 2
      ≤ (1 / 2 : ℝ) * min ((‖a‖ + ‖b‖) / (8 * K.a0)) (1 / 2) * ‖b‖ ^ 2 :=
    mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left hmin (by norm_num))
      (sq_nonneg _)
  have h1 : (1 / 2 : ℝ) * min (‖a‖ / (8 * K.a0)) (1 / 2) * ‖b‖ ^ 2
      ≤ ⟪SOB1.gB K.a0 (a + b) - SOB1.gB K.a0 a, b⟫_ℝ := le_trans hstep h
  have e : SOB1.GL.wt (kappa K) K.a0 a * ‖b‖ ^ 2
      = kappa K * ((1 / 2 : ℝ) * min (‖a‖ / (8 * K.a0)) (1 / 2) * ‖b‖ ^ 2) := by
    unfold SOB1.GL.wt; ring
  rw [e]
  exact mul_le_mul_of_nonneg_left h1 (kappa_pos K).le


/-- `⟪R, grad y - grad z⟫` is integrable for an `L^2` flux `R`. -/
theorem integrable_inner_R_sub (R : Lp E 2 (μΩ Ω)) (y z : H Ω) :
    Integrable (fun x => ⟪R x, grad Ω y x - grad Ω z x⟫_ℝ) (μΩ Ω) := by
  have hR := Lp.memLp R
  have hz := memLp_grad_sub y z
  have h2 : Integrable (fun x => ‖R x‖ * ‖grad Ω y x - grad Ω z x‖) (μΩ Ω) :=
    hR.norm.integrable_mul hz.norm
  refine Integrable.mono' h2 (hR.aestronglyMeasurable.inner hz.aestronglyMeasurable) ?_
  filter_upwards with x
  rw [Real.norm_eq_abs]
  exact abs_real_inner_le_norm _ _

/-- The background weight composed with an `L^2` gradient field is a.e. strongly measurable. -/
theorem continuous_wt (K : SOB1.Coef) : Continuous fun a : E => SOB1.GL.wt (kappa K) K.a0 a := by
  unfold SOB1.GL.wt
  exact continuous_const.mul ((continuous_norm.div_const _).min continuous_const)

theorem aestronglyMeasurable_wt_comp {g : E → E} (hg : AEStronglyMeasurable g (μΩ Ω)) :
    AEStronglyMeasurable (fun x => SOB1.GL.wt (kappa K) K.a0 (g x)) (μΩ Ω) :=
  (continuous_wt K).comp_aestronglyMeasurable hg

/-- SOB1's flux is 1-Lipschitz (`formB_coco`). -/
theorem gB_lipschitz {a0 : ℝ} (ha : 0 < a0) (p q : E) :
    ‖SOB1.gB a0 p - SOB1.gB a0 q‖ ≤ ‖p - q‖ := by
  have h := SOB1.formB_coco (E := E) ha p q
  rw [one_mul] at h
  have h3 := h.trans (real_inner_le_norm _ _)
  rcases eq_or_lt_of_le (norm_nonneg (SOB1.gB a0 p - SOB1.gB a0 q)) with h0 | h0
  · rw [← h0]; exact norm_nonneg _
  · nlinarith

/-- `gB` is continuous. -/
theorem continuous_gB {a0 : ℝ} (ha : 0 < a0) : Continuous (SOB1.gB (E := E) a0) :=
  (LipschitzWith.of_dist_le_mul (fun p q => by
    rw [dist_eq_norm, dist_eq_norm, NNReal.coe_one, one_mul]; exact gB_lipschitz ha p q)).continuous

/-- **E2, the renormalised uniform bound.** The renormalised energy of the minimiser is at most
the weighted `L^2` norm of the residual source flux: the right side contains no ball radius. -/
theorem uniform_bound (K : SOB1.Coef) (R : Lp E 2 (μΩ Ω)) (G : H Ω) {u : H Ω}
    (hu : ∀ y : H Ω, renormFun K R G u ≤ renormFun K R G y)
    (hRw : Integrable
      (fun x => ‖R x‖ ^ 2 / SOB1.GL.wt (kappa K) K.a0 (grad Ω G x)) (μΩ Ω))
    (hw : ∀ᵐ x ∂(μΩ Ω), 0 < SOB1.GL.wt (kappa K) K.a0 (grad Ω G x)) :
    ∫ x, SOB1.GL.wt (kappa K) K.a0 (grad Ω G x)
        * ‖grad Ω u x - grad Ω G x‖ ^ 2 ∂(μΩ Ω)
      ≤ ∫ x, ‖R x‖ ^ 2 / SOB1.GL.wt (kappa K) K.a0 (grad Ω G x) ∂(μΩ Ω) := by
  set b : E → E := fun x => grad Ω u x - grad Ω G x with hb
  set a : E → E := fun x => grad Ω G x with ha
  have hbL : MemLp b 2 (μΩ Ω) := memLp_grad_sub u G
  have hae : AEStronglyMeasurable a (μΩ Ω) := by
    have := Lp.aestronglyMeasurable (grad Ω G)
    simpa only [ha] using this
  have hshift := shift_energy K R G hu
  have hE : ∫ x, kappa K * ⟪SOB1.gB K.a0 (a x + b x) - SOB1.gB K.a0 (a x), b x⟫_ℝ
        ∂(μΩ Ω) = ∫ x, ⟪R x, b x⟫_ℝ ∂(μΩ Ω) := by
    rw [← hshift]
    refine integral_congr_ae (Filter.Eventually.of_forall fun x => ?_)
    have hab : a x + b x = grad Ω u x := by simp only [ha, hb]; abel
    change kappa K * ⟪SOB1.gB K.a0 (a x + b x) - SOB1.gB K.a0 (a x), b x⟫_ℝ
      = ⟪K.Df (grad Ω u x) - K.Df (grad Ω G x), b x⟫_ℝ
    rw [hab, Df_eq_kappa K, Df_eq_kappa K, ← smul_sub, real_inner_smul_left]
  have hRb : Integrable (fun x => ⟪R x, b x⟫_ℝ) (μΩ Ω) := by
    have hR := Lp.memLp R
    have h2 : Integrable (fun x => ‖R x‖ * ‖b x‖) (μΩ Ω) :=
      hR.norm.integrable_mul hbL.norm
    refine Integrable.mono' h2 (hR.aestronglyMeasurable.inner hbL.aestronglyMeasurable) ?_
    filter_upwards with x
    rw [Real.norm_eq_abs]
    exact abs_real_inner_le_norm _ _
  have hD : Integrable
      (fun x => kappa K * ⟪SOB1.gB K.a0 (a x + b x) - SOB1.gB K.a0 (a x), b x⟫_ℝ) (μΩ Ω) := by
    have hmeasD : AEStronglyMeasurable
        (fun x => kappa K * ⟪SOB1.gB K.a0 (a x + b x) - SOB1.gB K.a0 (a x), b x⟫_ℝ) (μΩ Ω) := by
      have hga : AEStronglyMeasurable (fun x => a x + b x) (μΩ Ω) :=
        hae.add hbL.aestronglyMeasurable
      have hgB : AEStronglyMeasurable (fun x => SOB1.gB K.a0 (a x + b x)) (μΩ Ω) :=
        (continuous_gB K.a0_pos).comp_aestronglyMeasurable hga
      have hgA : AEStronglyMeasurable (fun x => SOB1.gB K.a0 (a x)) (μΩ Ω) :=
        (continuous_gB K.a0_pos).comp_aestronglyMeasurable hae
      exact aestronglyMeasurable_const.mul ((hgB.sub hgA).inner hbL.aestronglyMeasurable)
    refine Integrable.mono' ((hbL.integrable_norm_pow two_ne_zero).const_mul (kappa K)) hmeasD ?_
    filter_upwards with x
    have h1 : ‖SOB1.gB K.a0 (a x + b x) - SOB1.gB K.a0 (a x)‖ ≤ ‖b x‖ := by
      have := gB_lipschitz K.a0_pos (a x + b x) (a x)
      simpa using this
    rw [Real.norm_eq_abs, abs_mul, abs_of_pos (kappa_pos K)]
    calc kappa K * |⟪SOB1.gB K.a0 (a x + b x) - SOB1.gB K.a0 (a x), b x⟫_ℝ|
        ≤ kappa K * (‖SOB1.gB K.a0 (a x + b x) - SOB1.gB K.a0 (a x)‖ * ‖b x‖) := by
          refine mul_le_mul_of_nonneg_left (abs_real_inner_le_norm _ _) (kappa_pos K).le
      _ ≤ kappa K * (‖b x‖ * ‖b x‖) := by
          refine mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_right h1 (norm_nonneg _))
            (kappa_pos K).le
      _ = kappa K * ‖b x‖ ^ 2 := by ring
  have hbound := SOB1.GL.bound3 (E := E) (κ := kappa K) (a0 := K.a0) (kappa_pos K) K.a0_pos
    hD hRb hRw hE hw
  have hmeas : AEStronglyMeasurable
      (fun x => SOB1.GL.wt (kappa K) K.a0 (a x) * ‖b x‖ ^ 2) (μΩ Ω) :=
    (aestronglyMeasurable_wt_comp (K := K) (g := a) (by
      have := Lp.aestronglyMeasurable (grad Ω G)
      simpa only [ha] using this)).mul (hbL.aestronglyMeasurable.norm.pow 2)
  have hwtb : Integrable (fun x => SOB1.GL.wt (kappa K) K.a0 (a x) * ‖b x‖ ^ 2) (μΩ Ω) := by
    refine Integrable.mono' ((hbL.integrable_norm_pow two_ne_zero).const_mul (kappa K / 2))
      hmeas ?_
    filter_upwards with x
    have h0 : 0 ≤ SOB1.GL.wt (kappa K) K.a0 (a x) := by
      unfold SOB1.GL.wt
      refine mul_nonneg (by have := kappa_pos K; linarith) (le_min ?_ (by norm_num))
      exact div_nonneg (norm_nonneg _) (by linarith [K.a0_pos])
    have hle : SOB1.GL.wt (kappa K) K.a0 (a x) ≤ kappa K / 2 := by
      unfold SOB1.GL.wt
      have hmin : min (‖a x‖ / (8 * K.a0)) (1 / 2 : ℝ) ≤ 1 / 2 := min_le_right _ _
      nlinarith [kappa_pos K]
    rw [Real.norm_eq_abs, abs_of_nonneg (mul_nonneg h0 (sq_nonneg _))]
    exact mul_le_mul_of_nonneg_right hle (sq_nonneg _)
  have hcoer : ∫ x, SOB1.GL.wt (kappa K) K.a0 (a x) * ‖b x‖ ^ 2 ∂(μΩ Ω)
      ≤ ∫ x, kappa K * ⟪SOB1.gB K.a0 (a x + b x) - SOB1.gB K.a0 (a x), b x⟫_ℝ ∂(μΩ Ω) :=
    integral_mono hwtb hD (fun x => wt_coercive K (a x) (b x))
  linarith [hcoer, hbound]

/-- **E2, the local consequence.** On any measurable region where the background weight is
bounded below by `c > 0`, the gradient of the renormalised minimiser is bounded by the fixed
source integral, uniformly in the ball radius. -/
theorem local_bound (K : SOB1.Coef) (R : Lp E 2 (μΩ Ω)) (G : H Ω) {u : H Ω}
    (hu : ∀ y : H Ω, renormFun K R G u ≤ renormFun K R G y)
    {s : Set E} (hs : MeasurableSet s) {c : ℝ} (hc : 0 < c)
    (hge : ∀ᵐ x ∂(μΩ Ω), x ∈ s → c ≤ SOB1.GL.wt (kappa K) K.a0 (grad Ω G x))
    (hRw : Integrable
      (fun x => ‖R x‖ ^ 2 / SOB1.GL.wt (kappa K) K.a0 (grad Ω G x)) (μΩ Ω))
    (hw : ∀ᵐ x ∂(μΩ Ω), 0 < SOB1.GL.wt (kappa K) K.a0 (grad Ω G x)) :
    ∫ x in s, ‖grad Ω u x - grad Ω G x‖ ^ 2 ∂(μΩ Ω)
      ≤ (1 / c) * ∫ x, ‖R x‖ ^ 2 / SOB1.GL.wt (kappa K) K.a0 (grad Ω G x) ∂(μΩ Ω) := by
  have huB := uniform_bound K R G hu hRw hw
  set b : E → E := fun x => grad Ω u x - grad Ω G x with hb
  set W : E → ℝ := fun x => SOB1.GL.wt (kappa K) K.a0 (grad Ω G x) with hW
  have hbL : MemLp b 2 (μΩ Ω) := memLp_grad_sub u G
  have hb2 : Integrable (fun x => ‖b x‖ ^ 2) (μΩ Ω) := hbL.integrable_norm_pow two_ne_zero
  have hW0 : ∀ x, 0 ≤ W x := by
    intro x
    unfold W SOB1.GL.wt
    refine mul_nonneg (by have := kappa_pos K; linarith) (le_min ?_ (by norm_num))
    exact div_nonneg (norm_nonneg _) (by linarith [K.a0_pos])
  have hWle : ∀ x, W x ≤ kappa K / 2 := by
    intro x
    unfold W SOB1.GL.wt
    have hmin : min (‖grad Ω G x‖ / (8 * K.a0)) (1 / 2 : ℝ) ≤ 1 / 2 := min_le_right _ _
    nlinarith [kappa_pos K]
  have hWb : Integrable (fun x => W x * ‖b x‖ ^ 2) (μΩ Ω) := by
    have hmeas : AEStronglyMeasurable (fun x => W x * ‖b x‖ ^ 2) (μΩ Ω) := by
      have hWm : AEStronglyMeasurable (fun x => W x) (μΩ Ω) := by
        have := aestronglyMeasurable_wt_comp (K := K) (g := fun x => grad Ω G x)
          (Lp.aestronglyMeasurable (grad Ω G))
        simpa only [hW] using this
      exact hWm.mul (hbL.aestronglyMeasurable.norm.pow 2)
    refine Integrable.mono' (hb2.const_mul (kappa K / 2)) hmeas ?_
    filter_upwards with x
    have h0 : 0 ≤ W x := hW0 x
    rw [Real.norm_eq_abs, abs_of_nonneg (mul_nonneg h0 (sq_nonneg _))]
    exact mul_le_mul_of_nonneg_right (hWle x) (sq_nonneg _)
  have h1 : ∫ x in s, ‖b x‖ ^ 2 ∂(μΩ Ω)
      ≤ ∫ x in s, (1 / c) * (W x * ‖b x‖ ^ 2) ∂(μΩ Ω) := by
    refine setIntegral_mono_on_ae hb2.integrableOn (hWb.const_mul _).integrableOn hs ?_
    filter_upwards [hge] with x hWx hx
    have hWc : c ≤ W x := hWx hx
    calc ‖b x‖ ^ 2 = (1 / c) * c * ‖b x‖ ^ 2 := by field_simp
      _ ≤ (1 / c) * W x * ‖b x‖ ^ 2 := by
          refine mul_le_mul_of_nonneg_right ?_ (sq_nonneg _)
          exact mul_le_mul_of_nonneg_left hWc (by positivity)
      _ = (1 / c) * (W x * ‖b x‖ ^ 2) := by ring
  have h2 : ∫ x in s, (1 / c) * (W x * ‖b x‖ ^ 2) ∂(μΩ Ω)
      ≤ (1 / c) * ∫ x, W x * ‖b x‖ ^ 2 ∂(μΩ Ω) := by
    rw [← integral_const_mul]
    refine setIntegral_le_integral (hWb.const_mul _) ?_
    filter_upwards with x
    exact mul_nonneg (by positivity) (mul_nonneg (hW0 x) (sq_nonneg _))
  have huB' : ∫ x, W x * ‖b x‖ ^ 2 ∂(μΩ Ω) ≤ ∫ x, ‖R x‖ ^ 2 / W x ∂(μΩ Ω) := by
    simpa only [hW, hb] using huB
  have h3 : (1 / c) * ∫ x, W x * ‖b x‖ ^ 2 ∂(μΩ Ω)
      ≤ (1 / c) * ∫ x, ‖R x‖ ^ 2 / W x ∂(μΩ Ω) :=
    mul_le_mul_of_nonneg_left huB' (by positivity)
  linarith [h1, h2, h3]

end QW6.S2bR3

/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
