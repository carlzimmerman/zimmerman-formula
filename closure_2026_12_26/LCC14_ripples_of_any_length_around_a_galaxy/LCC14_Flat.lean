import LCC11_Statement
/-! Tools: slopes of functions whose slopes may jump add up to nothing; functions that fade as 1/r^3 or faster. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace NNReal
namespace LCC14
open LCC1

section
variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] [FiniteDimensional ℝ E] {F : Type*} [NormedAddCommGroup F]
/-- what changes no faster than distance near every place, and is zero outside a bounded piece, does so everywhere with one number -/
lemma lips {H : E → F} (h : LocallyLipschitz H) (hc : HasCompactSupport H) : ∃ K, LipschitzWith K H := by
  have := FiniteDimensional.proper ℝ E
  obtain ⟨R, hR⟩ := hc.isBounded.subset_closedBall (0 : E)
  obtain ⟨K, hK⟩ := (h.locallyLipschitzOn (s := Metric.closedBall 0 (R + 1))).exists_lipschitzOnWith_of_compact (isCompact_closedBall 0 (R + 1))
  obtain ⟨M, hM⟩ := (isCompact_closedBall (0 : E) (R + 1)).exists_bound_of_continuousOn h.continuous.continuousOn
  have z : ∀ x, x ∉ Metric.closedBall (0 : E) R → H x = 0 := fun x hx => image_eq_zero_of_notMem_tsupport fun k => hx (hR k)
  have key : ∀ x y, x ∈ Metric.closedBall (0 : E) R → dist (H x) (H y) ≤ (K + max M 0) * dist x y := fun x y hx => by
    have x1 : x ∈ Metric.closedBall (0 : E) (R + 1) := Metric.closedBall_subset_closedBall (by linarith) hx
    have d0 : 0 ≤ dist x y := dist_nonneg
    have m0 : 0 ≤ max M 0 := le_max_right _ _
    by_cases hy : y ∈ Metric.closedBall (0 : E) (R + 1)
    · have k := hK.dist_le_mul x x1 y hy
      calc _ ≤ K * dist x y := k
        _ ≤ _ := by rw [add_mul]; exact le_add_of_nonneg_right (mul_nonneg m0 d0)
    · have y0 : H y = 0 := z y fun k => hy (Metric.closedBall_subset_closedBall (by linarith) k)
      have d1 : 1 ≤ dist x y := by
        rw [Metric.mem_closedBall] at hx; rw [Metric.mem_closedBall, not_le] at hy
        have := dist_triangle y x 0; rw [dist_comm y x] at this; linarith
      rw [y0, dist_zero_right]
      calc _ ≤ M := hM x x1
        _ ≤ max M 0 * 1 := by rw [mul_one]; exact le_max_left _ _
        _ ≤ max M 0 * dist x y := mul_le_mul_of_nonneg_left d1 m0
        _ ≤ _ := by rw [add_mul]; exact le_add_of_nonneg_left (mul_nonneg K.2 d0)
  refine ⟨K + (max M 0).toNNReal, LipschitzWith.of_dist_le_mul fun x y => ?_⟩
  rw [NNReal.coe_add, Real.coe_toNNReal _ (le_max_right M 0)]
  by_cases hx : x ∈ Metric.closedBall (0 : E) R
  · exact key x y hx
  by_cases hy : y ∈ Metric.closedBall (0 : E) R
  · rw [dist_comm (H x), dist_comm x]; exact key y x hy
  · rw [z x hx, z y hy, dist_self]; positivity

variable [MeasurableSpace E] [BorelSpace E] (μ : Measure E) [μ.IsAddHaarMeasure]
/-- slopes of such a function add up to nothing -/
lemma flat {H : E → ℝ} (h : LocallyLipschitz H) (hc : HasCompactSupport H) (v : E) : ∫ x, fderiv ℝ H x v ∂μ = 0 := by
  obtain ⟨K, hK⟩ := lips h hc
  have k := LipschitzWith.integral_lineDeriv_mul_eq (μ := μ) (LipschitzWith.const (1 : ℝ) : LipschitzWith 0 fun _ : E => (1 : ℝ)) hK hc (-v)
  have l0 : ∀ x : E, lineDeriv ℝ (fun _ : E => (1 : ℝ)) x (-v) = 0 := fun x => by simp [lineDeriv]
  simp only [l0, zero_mul, integral_zero, neg_neg, mul_one] at k
  rw [k]
  refine integral_congr_ae ?_
  filter_upwards [hK.ae_differentiableAt (μ := μ)] with x hx
  exact hx.lineDeriv_eq_fderiv.symm
end

/-! ### far away -/
/-- 1 within R, 0 beyond 2 R -/
noncomputable def cut0 : ContDiffBump (0 : Space) := ⟨1, 2, one_pos, by norm_num⟩
noncomputable def cut (R : ℝ) (x : Space) : ℝ := cut0 (R⁻¹ • x)
lemma cut_cd (R : ℝ) : ContDiff ℝ ∞ (cut R) := cut0.contDiff.comp (contDiff_const_smul R⁻¹)
lemma cut_01 (R : ℝ) (x : Space) : 0 ≤ cut R x ∧ cut R x ≤ 1 := ⟨cut0.nonneg, cut0.le_one⟩
lemma cut_out {R : ℝ} (h : 0 < R) {x : Space} (hx : 2 * R ≤ ‖x‖) : cut R x = 0 := cut0.zero_of_le_dist (by
  rw [dist_zero_right, norm_smul, norm_inv, Real.norm_of_nonneg h.le]; change (2 : ℝ) ≤ _; rw [inv_mul_eq_div, le_div_iff₀ h]; exact hx)
lemma cut_in {R : ℝ} (h : 0 < R) {x : Space} (hx : ‖x‖ ≤ R) : cut R x = 1 := cut0.one_of_mem_closedBall (by
  rw [Metric.mem_closedBall, dist_zero_right, norm_smul, norm_inv, Real.norm_of_nonneg h.le]; change _ ≤ (1 : ℝ); rw [inv_mul_eq_div, div_le_one h]; exact hx)
lemma cut_supp {R : ℝ} (h : 0 < R) : tsupport (cut R) ⊆ Metric.closedBall 0 (2 * R) := closure_minimal (fun x hx => by
  rw [Metric.mem_closedBall, dist_zero_right]; by_contra k; exact hx (cut_out h (not_le.1 k).le)) Metric.isClosed_closedBall
lemma cut_cs {R : ℝ} (h : 0 < R) : HasCompactSupport (cut R) := (isCompact_closedBall (0 : Space) (2 * R)).of_isClosed_subset (isClosed_tsupport _) (cut_supp h)
/-- its slope is at most a number over the distance, the same for all R above 1 -/
lemma cut_slope : ∃ B, 0 ≤ B ∧ ∀ R, 1 ≤ R → ∀ x, ‖fderiv ℝ (cut R) x‖ ≤ B / (1 + ‖x‖) := by
  have c1 : Continuous (fderiv ℝ (cut0 : Space → ℝ)) := (cut0.contDiff (n := 1)).continuous_fderiv (by simp)
  obtain ⟨M, hM⟩ := (cut0.hasCompactSupport.fderiv ℝ).exists_bound_of_continuous c1
  have M0 : 0 ≤ M := (norm_nonneg _).trans (hM 0)
  refine ⟨3 * M, by positivity, fun R hR x => ?_⟩
  have R0 : 0 < R := by linarith
  have d : fderiv ℝ (cut R) x = R⁻¹ • fderiv ℝ (cut0 : Space → ℝ) (R⁻¹ • x) := by
    unfold cut; exact fderiv_comp_smul (f := (cut0 : Space → ℝ)) (R⁻¹)
  by_cases hx : ‖x‖ ≤ 2 * R
  · rw [d, norm_smul, norm_inv, Real.norm_of_nonneg R0.le, le_div_iff₀ (by positivity), inv_mul_eq_div, div_mul_eq_mul_div, div_le_iff₀ R0]
    have := hM (R⁻¹ • x)
    calc _ ≤ M * (1 + ‖x‖) := by gcongr
      _ ≤ M * (3 * R) := by gcongr; linarith
      _ = _ := by ring
  · have : cut R =ᶠ[𝓝 x] fun _ => 0 := (continuous_norm.continuousAt.eventually_mem (Ioi_mem_nhds (not_le.1 hx))).mono fun y hy => cut_out R0 (le_of_lt hy)
    rw [this.fderiv_eq]; simp; positivity
lemma cut_one (x : Space) : ∀ᶠ R in atTop, cut R =ᶠ[𝓝 x] fun _ => 1 := by
  filter_upwards [eventually_gt_atTop ‖x‖] with R hR
  have R0 : 0 < R := (norm_nonneg x).trans_lt hR
  exact (continuous_norm.continuousAt.eventually_mem (Iio_mem_nhds hR)).mono fun y hy => cut_in R0 (le_of_lt hy)

/-- what fades as 1/r^4 has a sum -/
lemma far_int {F : Space → ℝ} (hF : AEStronglyMeasurable F) {B : ℝ} (h : ∀ᵐ x, |F x| ≤ B / (1 + ‖x‖) ^ 4) : Integrable F := by
  have k := (integrable_one_add_norm (E := Space) (μ := volume) (r := 4) (by simp; norm_num)).const_mul B
  refine k.mono' hF (h.mono fun x hx => ?_)
  rw [Real.norm_eq_abs]; refine hx.trans (le_of_eq ?_)
  have p : 0 < 1 + ‖x‖ := by positivity
  rw [Real.rpow_neg p.le, show (4 : ℝ) = ((4 : ℕ) : ℝ) by norm_num, Real.rpow_natCast]; rfl

/-- the same for functions that fade: no compact support -/
lemma flat_far {H : Space → ℝ} (h : LocallyLipschitz H) {B : ℝ} (hB : ∀ x, |H x| ≤ B / (1 + ‖x‖) ^ 3) (v : Space) (hi : Integrable fun x => fderiv ℝ H x v) : ∫ x, fderiv ℝ H x v = 0 := by
  obtain ⟨M, M0, hM⟩ := cut_slope
  have B0 : 0 ≤ B := by have := (abs_nonneg _).trans (hB 0); simpa using this
  have hd : ∀ᵐ x, DifferentiableAt ℝ H x := by
    -- near every place one number does
    have : ∀ n : ℕ, ∀ᵐ x, x ∈ Metric.ball (0 : Space) n → DifferentiableAt ℝ H x := fun n => by
      obtain ⟨K, hK⟩ := (h.locallyLipschitzOn (s := Metric.closedBall 0 (n : ℝ))).exists_lipschitzOnWith_of_compact (isCompact_closedBall 0 (n : ℝ))
      filter_upwards [(hK.mono Metric.ball_subset_closedBall).ae_differentiableWithinAt_of_mem (μ := volume)] with x hx mx
      exact (hx mx).differentiableAt (Metric.isOpen_ball.mem_nhds mx)
    filter_upwards [ae_all_iff.2 this] with x hx
    obtain ⟨n, hn⟩ := exists_nat_gt ‖x‖
    exact hx n (by simpa using hn)
  have zero : ∀ᶠ R : ℝ in atTop, ∫ x, (cut R x * fderiv ℝ H x v + H x * fderiv ℝ (cut R) x v) = 0 := by
    filter_upwards [eventually_ge_atTop 1] with R hR
    have R0 : 0 < R := by linarith
    have ll : LocallyLipschitz fun x => cut R x * H x := by
      have c1 : LocallyLipschitz (cut R) := ((cut_cd R).of_le (m := 1) (by simp)).locallyLipschitz
      exact (contDiff_mul (𝕜 := ℝ) (𝔸 := ℝ) (n := 1)).locallyLipschitz.comp (c1.prodMk h)
    rw [← flat volume ll ((cut_cs R0).mul_right) v]
    refine integral_congr_ae ?_
    filter_upwards [hd] with x hx
    rw [fderiv_fun_mul ((cut_cd R).differentiable (by simp) x) hx]
    simp
  have lim : Tendsto (fun R : ℝ => ∫ x, (cut R x * fderiv ℝ H x v + H x * fderiv ℝ (cut R) x v)) atTop (𝓝 (∫ x, fderiv ℝ H x v)) := by
    have dom := hi.norm.add ((integrable_one_add_norm (E := Space) (μ := volume) (r := 4) (by simp; norm_num)).const_mul (B * M * ‖v‖))
    refine tendsto_integral_filter_of_dominated_convergence _ ?_ ?_ dom ?_
    · refine .of_forall fun R => ?_
      refine ((cut_cd R).continuous.aestronglyMeasurable.mul hi.aestronglyMeasurable).add (h.continuous.aestronglyMeasurable.mul ?_)
      exact (((cut_cd R).continuous_fderiv (by simp)).clm_apply continuous_const).aestronglyMeasurable
    · filter_upwards [eventually_ge_atTop 1] with R hR
      refine ae_of_all _ fun x => (norm_add_le _ _).trans (add_le_add ?_ ?_)
      · rw [norm_mul, Real.norm_of_nonneg (cut_01 R x).1]; exact mul_le_of_le_one_left (norm_nonneg _) (cut_01 R x).2
      · have p : 0 < 1 + ‖x‖ := by positivity
        have e4 : (1 + ‖x‖) ^ (-(4 : ℝ)) = ((1 + ‖x‖) ^ 4)⁻¹ := by rw [Real.rpow_neg p.le, show (4 : ℝ) = ((4 : ℕ) : ℝ) by norm_num, Real.rpow_natCast]
        simp only [e4]; rw [norm_mul, Real.norm_eq_abs (H x)]
        calc _ ≤ B / (1 + ‖x‖) ^ 3 * (M / (1 + ‖x‖) * ‖v‖) := mul_le_mul (hB x) ((ContinuousLinearMap.le_opNorm _ _).trans (by gcongr; exact hM R hR x)) (norm_nonneg _) (by positivity)
          _ = _ := by field_simp
    · refine ae_of_all _ fun x => ?_
      refine tendsto_const_nhds.congr' ?_
      filter_upwards [cut_one x] with R hR
      rw [hR.self_of_nhds, hR.fderiv_eq]; simp
  exact (tendsto_nhds_unique (tendsto_const_nhds.congr' (zero.mono fun R hR => hR.symm)) lim).symm
end LCC14
