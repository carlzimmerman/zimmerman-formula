import Gap

/-! Compact variations of the shifted Form B objective. The background
need not have finite global energy. All domination uses only products
with the test field. -/
noncomputable section
open MeasureTheory Filter Topology Spine4.S2b
namespace Astra63.Gap

variable {X E : Type*} [MeasurableSpace X] [NormedAddCommGroup E] [InnerProductSpace ℝ E]
variable {μ : Measure X} (K : SOB1.Coef) {p q H z : X → E}

private def env (p q z : E) : ℝ :=
  (2 * K.c / K.a0 ^ 2) * ((‖p‖ * ‖z‖ + ‖q‖ * ‖z‖ + ‖z‖ ^ 2) + ‖p‖ * ‖z‖)

private lemma derivative_bound (p q z : E) {t : ℝ} (ht : ‖t‖ ≤ 1) :
    ‖inner ℝ (K.Df (p + (q + t • z)) - K.Df p) z‖ ≤ env K p q z := by
  have hs : ‖p + (q + t • z)‖ ≤ ‖p‖ + (‖q‖ + ‖z‖) := by
    have htz : ‖t • z‖ ≤ ‖z‖ := by
      rw [norm_smul]
      exact mul_le_of_le_one_left (norm_nonneg _) ht
    exact (norm_add_le _ _).trans (by gcongr; exact (norm_add_le _ _).trans (by gcongr))
  apply (norm_inner_le_norm _ _).trans
  apply (mul_le_mul_of_nonneg_right
    ((norm_sub_le _ _).trans (add_le_add (K.Df_bound _) (K.Df_bound _))) (norm_nonneg z)).trans
  have h := mul_le_mul_of_nonneg_right
    (mul_le_mul_of_nonneg_left hs (by positivity [K.c_pos,K.a0_pos] : 0 ≤ 2*K.c/K.a0^2))
    (norm_nonneg z)
  unfold env
  linarith only [h]

private lemma variation_bound (p q z : E) {t : ℝ} (ht : ‖t‖ ≤ 1) :
    ‖formBBregman K p (q + t • z)‖ ≤ formBBregman K p q + env K p q z := by
  have hd := derivative_bound K p q z ht
  have hp : 0 ≤ formBBregman K p (q + t • z) :=
    le_trans (by positivity [K.c_pos,K.a0_pos]) (formB_bregman_lower K p (q+t • z))
  rw [Real.norm_eq_abs, abs_of_nonneg hp]
  have hs := K.Pf_subgrad (p + (q + t • z)) (p + q)
  rw [show p + q - (p + (q + t • z)) = -(t • z) by abel, inner_neg_right,
    inner_smul_right] at hs
  have hmul := mul_le_of_le_one_left (norm_nonneg (inner ℝ
    (K.Df (p + (q + t • z)) - K.Df p) z)) ht
  have hv := le_trans (le_abs_self (t * inner ℝ (K.Df (p + (q + t • z)) - K.Df p) z))
    (by rw [abs_mul]; exact hmul.trans hd : _ ≤ env K p q z)
  rw [inner_sub_left] at hv
  unfold formBBregman
  rw [inner_add_right, inner_smul_right]
  linarith only [hs,hv]

private lemma line_deriv (p q H z : E) (t : ℝ) :
    HasDerivAt (fun s : ℝ => formBBregman K p (q + s • z) - inner ℝ H (q + s • z))
      (inner ℝ (K.Df (p + (q + t • z)) - K.Df p - H) z) t := by
  have di (w : E) : HasDerivAt (fun s : ℝ => inner ℝ w (q + s • z)) (inner ℝ w z) t := by
    simp_rw [inner_add_right,inner_smul_right]
    simpa using ((hasDerivAt_id' t).mul_const (inner ℝ w z)).const_add (inner ℝ w q)
  unfold formBBregman
  simp_rw [← add_assoc,inner_sub_left]
  exact (((K.Pf_line (p+q) z t).sub_const (K.Pf p)).sub (di (K.Df p))).sub (di H)

/-- Exact first variation against every test with the indicated product
bounds, including variations where the total gradient vanishes. -/
theorem weak_test (hp : AEStronglyMeasurable p μ) (hq : AEStronglyMeasurable q μ)
    (hh : AEStronglyMeasurable H μ) (hz : AEStronglyMeasurable z μ)
    (ie : Integrable (energy K p q) μ)
    (ih : Integrable (fun x => inner ℝ (H x) (q x)) μ)
    (ipz : Integrable (fun x => ‖p x‖ * ‖z x‖) μ)
    (iqz : Integrable (fun x => ‖q x‖ * ‖z x‖) μ)
    (ihz : Integrable (fun x => ‖H x‖ * ‖z x‖) μ)
    (izz : Integrable (fun x => ‖z x‖ ^ 2) μ)
    (hmin : ∀ t : ℝ, Integrable (energy K p (q + t • z)) μ →
      Integrable (fun x => inner ℝ (H x) ((q + t • z) x)) μ →
      (∫ x, energy K p q x ∂μ) - (∫ x, inner ℝ (H x) (q x) ∂μ) ≤
        (∫ x, energy K p (q + t • z) x ∂μ) - (∫ x, inner ℝ (H x) ((q + t • z) x) ∂μ)) :
    (∫ x, inner ℝ (K.Df (p x + q x) - K.Df (p x) - H x) (z x) ∂μ) = 0 := by
  let F := fun (t : ℝ) (x : X) =>
    energy K p (q + t • z) x - inner ℝ (H x) ((q + t • z) x)
  let G := fun (t : ℝ) (x : X) =>
    inner ℝ (K.Df (p x + (q x + t • z x)) - K.Df (p x) - H x) (z x)
  have h0 : F 0 = energy K p q - (fun x => inner ℝ (H x) (q x)) := by
    ext x
    simp [F]
  have hb : Integrable (fun x => env K (p x) (q x) (z x)) μ :=
    (((ipz.add iqz).add izz).add ipz).const_mul _
  have hE (t : ℝ) (ht : ‖t‖ ≤ 1) : Integrable (energy K p (q + t • z)) μ := by
    have hc : Continuous (fun w : E × E => formBBregman K w.1 w.2) :=
      ((K.Pf_continuous.comp (continuous_fst.add continuous_snd)).sub
        (K.Pf_continuous.comp continuous_fst)).sub ((K.Df_continuous.comp continuous_fst).inner continuous_snd)
    apply (ie.add hb).mono' (hc.comp_aestronglyMeasurable
      (hp.prodMk (hq.add (hz.const_smul t))))
    exact Eventually.of_forall fun x => variation_bound K (p x) (q x) (z x) ht
  have hH (t : ℝ) : Integrable (fun x => inner ℝ (H x) ((q + t • z) x)) μ := by
    have hi : Integrable (fun x => inner ℝ (H x) (z x)) μ :=
      ihz.mono' (hh.inner hz) (Eventually.of_forall fun x => norm_inner_le_norm _ _)
    simp only [Pi.add_apply,Pi.smul_apply,inner_add_right,inner_smul_right]
    exact ih.add (hi.const_mul t)
  have hnear : {t : ℝ | ‖t‖ ≤ 1} ∈ 𝓝 (0:ℝ) := by
    simpa [Metric.closedBall,dist_zero_right] using
      (Metric.closedBall_mem_nhds (0:ℝ) (by norm_num : (0:ℝ) < 1))
  have hder : HasDerivAt (fun t => ∫ x, F t x ∂μ) (∫ x, G 0 x ∂μ) 0 := by
    refine (hasDerivAt_integral_of_dominated_loc_of_deriv_le (F:=F) (F':=G) hnear ?_
      (by rw [h0]; exact ie.sub ih) ?_ ?_ (hb.add ihz) ?_).2
    · filter_upwards [hnear] with t ht using ((hE t ht).sub (hH t)).aestronglyMeasurable
    · simp only [G,zero_smul,add_zero]
      exact (((K.Df_continuous.comp_aestronglyMeasurable (hp.add hq)).sub
        (K.Df_continuous.comp_aestronglyMeasurable hp)).sub hh).inner hz
    · refine Eventually.of_forall fun x t ht => ?_
      unfold G
      rw [inner_sub_left]
      exact (norm_sub_le _ _).trans (add_le_add
        (derivative_bound K (p x) (q x) (z x) ht) (norm_inner_le_norm _ _))
    · exact Eventually.of_forall fun x t _ => line_deriv K (p x) (q x) (H x) (z x) t
  have hm : IsLocalMin (fun t => ∫ x, F t x ∂μ) 0 := by
    filter_upwards [hnear] with t ht
    change (∫ x, F 0 x ∂μ) ≤ ∫ x, F t x ∂μ
    simpa only [F,zero_smul,add_zero,integral_sub ie ih,integral_sub (hE t ht) (hH t)]
      using hmin t (hE t ht) (hH t)
  simpa only [G,zero_smul,add_zero] using hm.hasDerivAt_eq_zero hder

#print axioms weak_test
end Astra63.Gap
