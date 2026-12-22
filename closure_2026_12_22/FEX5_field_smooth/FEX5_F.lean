import FEX5_Statement
import FEX2_M
import FEX2_P
import FEX2_U
import Mathlib

/-! FEX5, part F: a field with a weak derivative on an open set is approached by smooth fields on compact parts (mollify),
and two facts pass from smooth fields to such fields: tr P^2 - (div V)^2 is a divergence, and the Poincare inequality on balls. -/
noncomputable section
open MeasureTheory Metric Filter Topology Set
open scoped ContDiff ENNReal Convolution
namespace FEX5.F
open Astra63.Gap (Space)
open FEX1 (Test)

lemma sq_int {E : Type*} [NormedAddCommGroup E] {μ : Measure Space} {h : Space → E} (hh : MemLp h 2 μ) :
    Integrable (fun x => ‖h x‖ ^ 2) μ := (memLp_two_iff_integrable_sq_norm hh.1).1 hh

/-- continuous fields are square integrable on compact sets -/
lemma cont_memLp {E : Type*} [NormedAddCommGroup E] {h : Space → E} (hc : Continuous h) {A : Set Space} (hA : IsCompact A) :
    MemLp h 2 (volume.restrict A) :=
  (memLp_two_iff_integrable_sq_norm (hc.continuousOn.aestronglyMeasurable_of_isCompact hA hA.measurableSet)).2
    ((hc.norm.pow 2).continuousOn.integrableOn_compact hA)

lemma grad_comp (φ : Space → ℝ) (x : Space) (i : Fin 3) : (gradient φ x) i = fderiv ℝ φ x (e i) := by
  rw [← FEX2.U.grad_inner, e, EuclideanSpace.inner_single_right]
  generalize gradient φ x = v
  simp

/-- mollifying a square integrable field, on a compact set -/
lemma mollOn {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] [CompleteSpace E] {h : Space → E} (hh : MemLp h 2 volume)
    {A : Set Space} (hA : IsCompact A) {ε : ℝ} (hε : 0 < ε) :
    ∃ δ > 0, ∀ ρ : ContDiffBump (0:Space), ρ.rOut < δ →
      ∫ x in A, ‖(ρ.normed volume ⋆[ContinuousLinearMap.lsmul ℝ ℝ, volume] h) x - h x‖ ^ 2 < ε := by
  obtain ⟨R, hR⟩ := hA.isBounded.subset_ball 0
  obtain ⟨δ, hδ, H⟩ := FEX2.M.moll hh.1 (fun R => (sq_int hh).integrableOn) R hε
  refine ⟨δ, hδ, fun ρ hρ => lt_of_le_of_lt ?_ (H ρ hρ)⟩
  have hc : Continuous (ρ.normed volume ⋆[ContinuousLinearMap.lsmul ℝ ℝ, volume] h) :=
    (ρ.hasCompactSupport_normed.contDiff_convolution_left (n := 0) _ (ρ.contDiff_normed (n := 0))
      (hh.locallyIntegrable (by norm_num))).continuous
  have hi : MemLp (fun x => (ρ.normed volume ⋆[ContinuousLinearMap.lsmul ℝ ℝ, volume] h) x - h x) 2 (volume.restrict (ball 0 R)) :=
    ((cont_memLp hc (isCompact_closedBall 0 R)).mono_measure (Measure.restrict_mono ball_subset_closedBall le_rfl)).sub (hh.restrict _)
  exact setIntegral_mono_set (sq_int hi) (Eventually.of_forall fun x => by positivity) hR.eventuallyLE

/-- the derivative of the mollified field is the mollified weak derivative, away from the edge of U -/
lemma jacMoll {U : Set Space} {V : Space → Space} {P : Space → Mat} (hU : IsOpen U) (h : SobolevOn U V P) (ρ : ContDiffBump (0:Space))
    {x : Space} (hx : closedBall x ρ.rOut ⊆ U) (i : Fin 3) :
    jac (ρ.normed volume ⋆[ContinuousLinearMap.lsmul ℝ ℝ, volume] U.indicator V) x i =
      (ρ.normed volume ⋆[ContinuousLinearMap.lsmul ℝ ℝ, volume] U.indicator fun y => P y i) x := by
  have hV : LocallyIntegrable (U.indicator V) volume :=
    ((memLp_indicator_iff_restrict hU.measurableSet).2 h.memV).locallyIntegrable (by norm_num)
  set r := ρ.normed volume with hr
  have hrc : ContDiff ℝ ∞ r := ρ.contDiff_normed (n := ⊤)
  have hr1 : ContDiff ℝ 1 r := hrc.of_le (by simp)
  have hrs : HasCompactSupport r := ρ.hasCompactSupport_normed
  have hψ : Test fun y => r (x - y) :=
    ⟨hrc.comp (contDiff_const.sub contDiff_id), hrs.comp_homeomorph (Homeomorph.subLeft x)⟩
  have hout : ∀ y, y ∉ U → r (x - y) = 0 ∧ fderiv ℝ r (x - y) = 0 := by
    intro y hy
    have h1 : x - y ∉ tsupport r := by
      rw [hr, ρ.tsupport_normed_eq]
      intro h2
      refine hy (hx ?_)
      rw [mem_closedBall, dist_comm, dist_eq_norm]; simpa using h2
    exact ⟨image_eq_zero_of_notMem_tsupport h1, image_eq_zero_of_notMem_tsupport fun h2 => h1 (tsupport_fderiv_subset ℝ h2)⟩
  have hψs : tsupport (fun y => r (x - y)) ⊆ U := by
    refine subset_trans (closure_minimal (fun y hy => ?_) isClosed_closedBall) hx
    have h1 : x - y ∈ tsupport r := subset_tsupport _ hy
    rw [hr, ρ.tsupport_normed_eq] at h1
    rw [mem_closedBall, dist_comm, dist_eq_norm]; simpa using h1
  have hψd (y : Space) : fderiv ℝ (fun y => r (x - y)) y (e i) = - fderiv ℝ r (x - y) (e i) := by
    have h1 : HasFDerivAt (fun y => r (x - y)) ((fderiv ℝ r (x - y)).comp (-ContinuousLinearMap.id ℝ Space)) y :=
      ((hr1.differentiable (by simp)) (x - y)).hasFDerivAt.comp y ((hasFDerivAt_id y).const_sub x)
    rw [h1.fderiv]; simp
  have hwk := h.weak _ hψ hψs i
  simp only [hψd, neg_smul, integral_neg, neg_inj] at hwk
  have hex : ConvolutionExistsAt (fderiv ℝ r) (U.indicator V) x ((ContinuousLinearMap.lsmul ℝ ℝ : ℝ →L[ℝ] Space →L[ℝ] Space).precompL Space) volume :=
    (hrs.fderiv ℝ).convolutionExists_left _ (hr1.continuous_fderiv (by simp)) hV x
  rw [jac, (hrs.hasFDerivAt_convolution_left (ContinuousLinearMap.lsmul ℝ ℝ) hr1 hV x).fderiv, convolution_def,
    ContinuousLinearMap.integral_apply hex, convolution_def, ← integral_sub_left_eq_self _ volume x,
    ← integral_sub_left_eq_self (fun t => (ContinuousLinearMap.lsmul ℝ ℝ (r t)) (U.indicator (fun y => P y i) (x - t))) volume x]
  simp only [sub_sub_cancel, ContinuousLinearMap.precompL_apply, ContinuousLinearMap.lsmul_apply]
  refine Eq.trans (integral_congr_ae (Eventually.of_forall fun y => ?_)) (hwk.trans (integral_congr_ae (Eventually.of_forall fun y => ?_)))
  · by_cases hy : y ∈ U
    · simp [hy]
    · simp [hy, (hout y hy).2]
  · by_cases hy : y ∈ U
    · simp [hy]
    · simp [hy, (hout y hy).1]

theorem _root_.FEX5.smoothPair : FEX5.SmoothPair := by
  intro U V P hU h A hA hAU δ hδ
  have hV : MemLp (U.indicator V) 2 volume := (memLp_indicator_iff_restrict hU.measurableSet).2 h.memV
  have hP (i) : MemLp (U.indicator fun y => P y i) 2 volume := (memLp_indicator_iff_restrict hU.measurableSet).2 (h.memP i)
  obtain ⟨d, hd, hdU⟩ := hA.exists_cthickening_subset_open hU hAU
  obtain ⟨d0, h0, H0⟩ := mollOn hV hA hδ
  choose d1 h1 H1 using fun i => mollOn (hP i) hA hδ
  obtain ⟨s, hs, hs0, hsd, hs1⟩ : ∃ s : ℝ, 0 < s ∧ s < d0 ∧ s < d ∧ ∀ i, s < d1 i := by
    have : ∀ᶠ s in 𝓝[>] (0:ℝ), 0 < s ∧ s < d0 ∧ s < d ∧ ∀ i, s < d1 i := by
      have hh {c : ℝ} (hc : 0 < c) : ∀ᶠ s in 𝓝[>] (0:ℝ), s < c := nhdsWithin_le_nhds (Iio_mem_nhds hc)
      exact Eventually.and self_mem_nhdsWithin ((hh h0).and ((hh hd).and (eventually_all.2 fun i => hh (h1 i))))
    exact this.exists
  let ρ : ContDiffBump (0:Space) := ⟨s / 2, s, by linarith, by linarith⟩
  refine ⟨ρ.normed volume ⋆[ContinuousLinearMap.lsmul ℝ ℝ, volume] U.indicator V,
    ρ.hasCompactSupport_normed.contDiff_convolution_left (n := ⊤) _ (ρ.contDiff_normed (n := ⊤)) (hV.locallyIntegrable (by norm_num)), ?_, fun i => ?_⟩
  · refine lt_of_eq_of_lt (setIntegral_congr_fun hA.measurableSet fun x hx => ?_) (H0 ρ hs0)
    simp [hAU hx]
  · refine lt_of_eq_of_lt (setIntegral_congr_fun hA.measurableSet fun x hx => ?_) (H1 i ρ (hs1 i))
    have hb : closedBall x ρ.rOut ⊆ U :=
      (closedBall_subset_closedBall hsd.le).trans ((closedBall_subset_cthickening hx d).trans hdU)
    simp only [jacMoll hU h ρ hb i]
    simp [hAU hx]

/-- the mean value is the best constant in mean square -/
lemma mean_min {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [CompleteSpace E] {μ : Measure Space} [IsFiniteMeasure μ] [NeZero μ]
    {h : Space → E} (hh : MemLp h 2 μ) (c : E) : ∫ x, ‖h x - ⨍ y, h y ∂μ‖ ^ 2 ∂μ ≤ ∫ x, ‖h x - c‖ ^ 2 ∂μ := by
  set m := ⨍ y, h y ∂μ with hm
  have h1 : MemLp (fun x => h x - m) 2 μ := hh.sub (memLp_const m)
  have hI : Integrable (fun x => h x - m) μ := h1.integrable (by norm_num)
  have h0 : ∫ x, inner ℝ (m - c) (h x - m) ∂μ = 0 := by
    rw [integral_inner hI, hm, integral_sub_average, inner_zero_right]
  have h2 : ∀ x, ‖h x - c‖ ^ 2 = (‖h x - m‖ ^ 2 + 2 * inner ℝ (m - c) (h x - m)) + ‖m - c‖ ^ 2 := by
    intro x
    have : h x - c = (h x - m) + (m - c) := by abel
    rw [this, norm_add_sq_real, real_inner_comm]
  simp_rw [h2]
  have hJ : Integrable (fun x => 2 * inner ℝ (m - c) (h x - m)) μ := (hI.const_inner (m - c)).const_mul 2
  have hS : Integrable (fun x => ‖h x - m‖ ^ 2 + 2 * inner ℝ (m - c) (h x - m)) μ := (sq_int h1).add hJ
  rw [integral_add hS (integrable_const _), integral_add (sq_int h1) hJ, integral_const_mul, h0]
  have : 0 ≤ ∫ _x, ‖m - c‖ ^ 2 ∂μ := integral_nonneg fun x => by positivity
  linarith

lemma cont_int {f : Space → ℝ} (hf : Continuous f) (z : Space) (r : ℝ) : Integrable f (volume.restrict (ball z r)) :=
  (hf.continuousOn.integrableOn_compact (isCompact_closedBall z r)).mono_set ball_subset_closedBall

/-- the plain Poincare inequality: let the weight of the square in the modular one grow -/
lemma scalar0 : ∃ C : ℝ, 0 < C ∧ ∀ r : ℝ, 0 < r → ∀ φ : Space → ℝ, ContDiff ℝ 1 φ → ∃ m : ℝ,
    (∫ x in ball (0:Space) r, (φ x - m) ^ 2) ≤ C * r ^ 2 * ∫ x in ball (0:Space) r, ‖gradient φ x‖ ^ 2 := by
  obtain ⟨C, hC, H⟩ := FEX2.P.modularPoincare
  refine ⟨C, hC, fun r hr φ hφ => ?_⟩
  have hB : IsFiniteMeasure (volume.restrict (ball (0:Space) r)) := ⟨by rw [Measure.restrict_apply_univ]; exact measure_ball_lt_top⟩
  have hB0 : NeZero (volume.restrict (ball (0:Space) r)) := ⟨by
    rw [Ne, Measure.restrict_eq_zero]; exact (measure_ball_pos _ _ hr).ne'⟩
  have hφc := hφ.continuous
  have hgc : Continuous fun x => ‖gradient φ x‖ := by
    have : (fun x => ‖gradient φ x‖) = fun x => ‖fderiv ℝ φ x‖ := by funext x; simp [gradient]
    rw [this]; exact (hφ.continuous_fderiv (by simp)).norm
  have hNc {f : Space → ℝ} (hf : Continuous f) (h0 : ∀ x, 0 ≤ f x) : Continuous fun x => FEX2.N 1 (f x) := FEX2.U.N_cont one_pos hf h0
  refine ⟨⨍ y in ball (0:Space) r, φ y, ?_⟩
  set m := ⨍ y in ball (0:Space) r, φ y with hm
  set X := ∫ x in ball (0:Space) r, (φ x - m) ^ 2 with hX
  set Y := ∫ x in ball (0:Space) r, ‖gradient φ x‖ ^ 2 with hY
  set n := ∫ x in ball (0:Space) r, FEX2.N 1 ‖gradient φ x‖ with hn
  have hn0 : 0 ≤ n := integral_nonneg fun x => FEX2.U.N_nn one_pos (norm_nonneg _)
  have key : ∀ s : ℝ, 0 < s → s * (X / r ^ 2) ≤ C * (n + s * Y) := by
    intro s hs
    obtain ⟨c, hc⟩ := H 1 s r one_pos hs.le hr φ hφ
    have h1 : X ≤ ∫ x in ball (0:Space) r, (φ x - c) ^ 2 := by
      have := mean_min ((cont_memLp hφc (isCompact_closedBall 0 r)).mono_measure (Measure.restrict_mono ball_subset_closedBall le_rfl)) c
      simpa only [Real.norm_eq_abs, sq_abs] using this
    have h2 : s * ((∫ x in ball (0:Space) r, (φ x - c) ^ 2) / r ^ 2) ≤
        ∫ x in ball (0:Space) r, (FEX2.N 1 (|φ x - c| / r) + s * (|φ x - c| / r) ^ 2) := by
      rw [← integral_div, ← integral_const_mul]
      have hNc' := hNc (f := fun x => |φ x - c| / r) (by fun_prop) (fun x => by positivity)
      refine integral_mono (cont_int (by fun_prop) _ _) (cont_int (by fun_prop) _ _) fun x => ?_
      have : 0 ≤ FEX2.N 1 (|φ x - c| / r) := FEX2.U.N_nn one_pos (by positivity)
      simp only [div_pow, sq_abs]; linarith
    have h3 : ∫ x in ball (0:Space) r, (FEX2.N 1 ‖gradient φ x‖ + s * ‖gradient φ x‖ ^ 2) = n + s * Y := by
      rw [integral_add (cont_int (hNc hgc fun _ => norm_nonneg _) _ _) (cont_int (by fun_prop) _ _), integral_const_mul]
    rw [h3] at hc
    refine le_trans ?_ (h2.trans hc)
    gcongr
  have h4 : X / r ^ 2 ≤ C * Y := by
    by_contra hlt
    push Not at hlt
    have hd : 0 < X / r ^ 2 - C * Y := by linarith
    have h5 := key ((C * n + 1) / (X / r ^ 2 - C * Y)) (by positivity)
    have h6 : (C * n + 1) / (X / r ^ 2 - C * Y) * (X / r ^ 2 - C * Y) = C * n + 1 := div_mul_cancel₀ _ hd.ne'
    nlinarith
  rw [div_le_iff₀ (by positivity)] at h4
  linarith

lemma shift (f : Space → ℝ) (z : Space) (r : ℝ) : ∫ x in ball z r, f x = ∫ x in ball (0:Space) r, f (z + x) := by
  rw [← integral_indicator measurableSet_ball, ← integral_indicator measurableSet_ball, ← integral_add_left_eq_self _ z]
  congr 1; funext x
  simp [indicator, mem_ball, dist_eq_norm]

/-- hs of the derivative matrix, component by component -/
lemma hs_jac {V : Space → Space} (hV : ContDiff ℝ 1 V) (x : Space) : hs (jac V x) = ∑ j, ‖gradient (fun y => V y j) x‖ ^ 2 := by
  have h (j i : Fin 3) : (gradient (fun y => V y j) x) i = jac V x i j := by
    have h1 : HasFDerivAt (fun y => V y j) ((EuclideanSpace.proj j : Space →L[ℝ] ℝ).comp (fderiv ℝ V x)) x :=
      (EuclideanSpace.proj j : Space →L[ℝ] ℝ).hasFDerivAt.comp x (hV.differentiable (by simp) x).hasFDerivAt
    rw [grad_comp, h1.fderiv]; rfl
  simp only [hs, EuclideanSpace.real_norm_sq_eq, h]
  exact Finset.sum_comm

lemma vector : ∃ C : ℝ, 0 < C ∧ ∀ V : Space → Space, ContDiff ℝ 1 V → ∀ (z : Space) (r : ℝ), 0 < r → ∃ c : Space,
    (∫ x in ball z r, ‖V x - c‖ ^ 2) ≤ C * r ^ 2 * ∫ x in ball z r, hs (jac V x) := by
  obtain ⟨C, hC, H⟩ := scalar0
  refine ⟨C, hC, fun V hV z r hr => ?_⟩
  have hj (j : Fin 3) : ContDiff ℝ 1 fun y => V y j := (EuclideanSpace.proj j : Space →L[ℝ] ℝ).contDiff.comp hV
  have hg (j : Fin 3) : Continuous fun x => ‖gradient (fun y => V y j) x‖ ^ 2 := by
    have : (fun x => ‖gradient (fun y => V y j) x‖ ^ 2) = fun x => ‖fderiv ℝ (fun y => V y j) x‖ ^ 2 := by funext x; simp [gradient]
    rw [this]; exact ((hj j).continuous_fderiv (by simp)).norm.pow 2
  have h1 (j : Fin 3) : ∃ m : ℝ, (∫ x in ball z r, (V x j - m) ^ 2) ≤ C * r ^ 2 * ∫ x in ball z r, ‖gradient (fun y => V y j) x‖ ^ 2 := by
    obtain ⟨m, hm⟩ := H r hr (fun x => V (z + x) j) ((hj j).comp (contDiff_const.add contDiff_id))
    refine ⟨m, ?_⟩
    rw [shift, shift (fun x => ‖gradient (fun y => V y j) x‖ ^ 2)]
    have : ∀ x, gradient (fun x => V (z + x) j) x = gradient (fun y => V y j) (z + x) := fun x => by
      simp only [gradient]; rw [fderiv_comp_add_left (f := fun y => V y j)]
    simpa only [this] using hm
  choose m hm using h1
  refine ⟨WithLp.toLp 2 m, ?_⟩
  have hc (j : Fin 3) : Continuous fun x => (V x j - m j) ^ 2 := (((hj j).continuous).sub continuous_const).pow 2
  simp only [hs_jac hV, EuclideanSpace.real_norm_sq_eq (_ - _), PiLp.sub_apply]
  rw [integral_finsetSum _ fun j _ => cont_int (hc j) z r, integral_finsetSum _ fun j _ => cont_int (hg j) z r, Finset.mul_sum]
  exact Finset.sum_le_sum fun j _ => hm j

lemma sq_le_two {E : Type*} [NormedAddCommGroup E] (a b : E) : ‖a + b‖ ^ 2 ≤ 2 * ‖a‖ ^ 2 + 2 * ‖b‖ ^ 2 := by
  nlinarith [norm_add_le a b, norm_nonneg (a + b), sq_nonneg (‖a‖ - ‖b‖)]

theorem _root_.FEX5.ballPoincare : FEX5.BallPoincare := by
  obtain ⟨C, hC, H⟩ := vector
  refine ⟨4 * C, by positivity, fun U V P hU h z r hr hzU => ?_⟩
  have hB : IsFiniteMeasure (volume.restrict (ball z r)) := ⟨by rw [Measure.restrict_apply_univ]; exact measure_ball_lt_top⟩
  have hB0 : NeZero (volume.restrict (ball z r)) := ⟨by
    rw [Ne, Measure.restrict_eq_zero]; exact (measure_ball_pos _ _ hr).ne'⟩
  have hbU : volume.restrict (ball z r) ≤ volume.restrict U := Measure.restrict_mono (ball_subset_closedBall.trans hzU) le_rfl
  have hbA : volume.restrict (ball z r) ≤ volume.restrict (closedBall z r) := Measure.restrict_mono ball_subset_closedBall le_rfl
  have hAU : volume.restrict (closedBall z r) ≤ volume.restrict U := Measure.restrict_mono hzU le_rfl
  have hVb := h.memV.mono_measure hbU
  have hPb (i) := (h.memP i).mono_measure hbU
  refine ⟨⨍ y in ball z r, V y, ?_⟩
  set m := ⨍ y in ball z r, V y
  have key : ∀ δ : ℝ, 0 < δ → (∫ x in ball z r, ‖V x - m‖ ^ 2) ≤ 4 * C * r ^ 2 * (∫ x in ball z r, hs (P x)) + (2 + 12 * C * r ^ 2) * δ := by
    intro δ hδ
    obtain ⟨V', hV', h1, h2⟩ := FEX5.smoothPair U V P hU h (closedBall z r) (isCompact_closedBall z r) hzU δ hδ
    have hV1 : ContDiff ℝ 1 V' := hV'.of_le (by simp)
    obtain ⟨c, hc⟩ := H V' hV1 z r hr
    have hJc (i) : Continuous fun x => jac V' x i := (hV1.continuous_fderiv (by simp)).clm_apply continuous_const
    have a1 : MemLp (fun x => V' x - V x) 2 (volume.restrict (closedBall z r)) :=
      (cont_memLp hV'.continuous (isCompact_closedBall z r)).sub (h.memV.mono_measure hAU)
    have a2 (i) : MemLp (fun x => jac V' x i - P x i) 2 (volume.restrict (closedBall z r)) :=
      (cont_memLp (hJc i) (isCompact_closedBall z r)).sub ((h.memP i).mono_measure hAU)
    have b1 : ∫ x in ball z r, ‖V' x - V x‖ ^ 2 ≤ δ :=
      (integral_mono_measure hbA (Eventually.of_forall fun x => by positivity) (sq_int a1)).trans h1.le
    have b2 (i) : ∫ x in ball z r, ‖jac V' x i - P x i‖ ^ 2 ≤ δ :=
      (integral_mono_measure hbA (Eventually.of_forall fun x => by positivity) (sq_int (a2 i))).trans (h2 i).le
    have c1 := sq_int (a1.mono_measure hbA)
    have c2 (i) := sq_int ((a2 i).mono_measure hbA)
    have c3 : Integrable (fun x => ‖V' x - c‖ ^ 2) (volume.restrict (ball z r)) :=
      cont_int ((hV'.continuous.sub continuous_const).norm.pow 2) z r
    have d1 : ∫ x in ball z r, ‖V x - m‖ ^ 2 ≤ 2 * (∫ x in ball z r, ‖V' x - V x‖ ^ 2) + 2 * ∫ x in ball z r, ‖V' x - c‖ ^ 2 := by
      refine (mean_min hVb c).trans ?_
      rw [← integral_const_mul, ← integral_const_mul, ← integral_add (c1.const_mul 2) (c3.const_mul 2)]
      refine integral_mono (sq_int (hVb.sub (memLp_const c))) ((c1.const_mul 2).add (c3.const_mul 2)) fun x => ?_
      have := sq_le_two (V x - V' x) (V' x - c)
      rw [sub_add_sub_cancel, norm_sub_rev (V x) (V' x)] at this
      exact this
    have d2 : ∫ x in ball z r, hs (jac V' x) ≤ 2 * (3 * δ) + 2 * ∫ x in ball z r, hs (P x) := by
      have e1 : ∫ x in ball z r, hs (jac V' x) ≤ ∫ x in ball z r, ∑ i, (2 * ‖jac V' x i - P x i‖ ^ 2 + 2 * ‖P x i‖ ^ 2) := by
        refine integral_mono (integrable_finsetSum _ fun i _ => cont_int ((hJc i).norm.pow 2) z r)
          (integrable_finsetSum _ fun i _ => ((c2 i).const_mul 2).add ((sq_int (hPb i)).const_mul 2)) fun x => ?_
        refine Finset.sum_le_sum fun i _ => ?_
        have := sq_le_two (jac V' x i - P x i) (P x i)
        rwa [sub_add_cancel] at this
      refine e1.trans ?_
      have e2 : ∫ x in ball z r, hs (P x) = ∑ i, ∫ x in ball z r, ‖P x i‖ ^ 2 := integral_finsetSum _ fun i _ => sq_int (hPb i)
      have e3 (i) : Integrable (fun x => 2 * ‖jac V' x i - P x i‖ ^ 2 + 2 * ‖P x i‖ ^ 2) (volume.restrict (ball z r)) :=
        ((c2 i).const_mul 2).add ((sq_int (hPb i)).const_mul 2)
      rw [integral_finsetSum _ fun i _ => e3 i, e2]
      simp_rw [integral_add ((c2 _).const_mul 2) ((sq_int (hPb _)).const_mul 2), integral_const_mul]
      simp only [Fin.sum_univ_three]
      linarith [b2 0, b2 1, b2 2]
    have d3 := mul_le_mul_of_nonneg_left d2 (by positivity : 0 ≤ C * r ^ 2)
    nlinarith
  refine le_of_forall_pos_le_add fun ε hε => ?_
  have h0 : 0 < 2 + 12 * C * r ^ 2 := by positivity
  have := key (ε / (2 + 12 * C * r ^ 2)) (by positivity)
  rwa [mul_div_cancel₀ _ h0.ne'] at this

lemma norm_toLp_sq {μ : Measure Space} {f : Space → ℝ} (hf : MemLp f 2 μ) : ‖hf.toLp f‖ ^ 2 = ∫ x, f x ^ 2 ∂μ := by
  rw [← real_inner_self_eq_norm_sq, L2.inner_def]
  refine integral_congr_ae (hf.coeFn_toLp.mono fun x hx => ?_)
  simp only [hx]; simp [sq]

lemma toLp_lim {μ : Measure Space} {a : ℕ → Space → ℝ} {a0 : Space → ℝ} (ha : ∀ n, MemLp (a n) 2 μ) (ha0 : MemLp a0 2 μ)
    (h : Tendsto (fun n => ∫ x, (a n x - a0 x) ^ 2 ∂μ) atTop (𝓝 0)) : Tendsto (fun n => (ha n).toLp (a n)) atTop (𝓝 (ha0.toLp a0)) := by
  rw [tendsto_iff_norm_sub_tendsto_zero]
  have h1 : ∀ n, ‖(ha n).toLp (a n) - ha0.toLp a0‖ = √(∫ x, (a n x - a0 x) ^ 2 ∂μ) := fun n => by
    rw [← MemLp.toLp_sub, ← Real.sqrt_sq (norm_nonneg _), norm_toLp_sq]; rfl
  simp_rw [h1]
  have h2 := (Real.continuous_sqrt.tendsto 0).comp h
  rw [Real.sqrt_zero] at h2
  exact h2

/-- a bounded weight times a product passes to the limit in mean square -/
lemma lim2 {μ : Measure Space} {k : Space → ℝ} (hk : AEStronglyMeasurable k μ) {M : ℝ} (hM : ∀ x, |k x| ≤ M)
    {a b : ℕ → Space → ℝ} {a0 b0 : Space → ℝ} (ha : ∀ n, MemLp (a n) 2 μ) (ha0 : MemLp a0 2 μ) (hb : ∀ n, MemLp (b n) 2 μ) (hb0 : MemLp b0 2 μ)
    (h : Tendsto (fun n => ∫ x, (a n x - a0 x) ^ 2 ∂μ) atTop (𝓝 0)) (h' : Tendsto (fun n => ∫ x, (b n x - b0 x) ^ 2 ∂μ) atTop (𝓝 0)) :
    Integrable (fun x => k x * (a0 x * b0 x)) μ ∧ (∀ n, Integrable (fun x => k x * (a n x * b n x)) μ) ∧
    Tendsto (fun n => ∫ x, k x * (a n x * b n x) ∂μ) atTop (𝓝 (∫ x, k x * (a0 x * b0 x) ∂μ)) := by
  have hkm {f : Space → ℝ} (hf : MemLp f 2 μ) : MemLp (fun x => k x * f x) 2 μ :=
    hf.of_le_mul (c := M) (hk.mul hf.1) (Eventually.of_forall fun x => by
      rw [norm_mul]; exact mul_le_mul_of_nonneg_right (hM x) (norm_nonneg _))
  have hI {f g : Space → ℝ} (hf : MemLp f 2 μ) (hg : MemLp g 2 μ) : Integrable (fun x => k x * (f x * g x)) μ := by
    have := (hkm hf).integrable_mul hg
    refine this.congr (Eventually.of_forall fun x => ?_)
    simp [mul_assoc]
  refine ⟨hI ha0 hb0, fun n => hI (ha n) (hb n), ?_⟩
  have hin {f g : Space → ℝ} (hf : MemLp f 2 μ) (hg : MemLp g 2 μ) :
      ∫ x, k x * (f x * g x) ∂μ = inner ℝ ((hkm hf).toLp _) (hg.toLp g) := by
    rw [L2.inner_def]
    refine integral_congr_ae ?_
    filter_upwards [(hkm hf).coeFn_toLp, hg.coeFn_toLp] with x h1 h2
    rw [h1, h2]; simp; ring
  have h2 : Tendsto (fun n => ∫ x, (k x * a n x - k x * a0 x) ^ 2 ∂μ) atTop (𝓝 0) := by
    refine squeeze_zero (fun n => integral_nonneg fun x => sq_nonneg _) (fun n => ?_) (by simpa using h.const_mul (M ^ 2))
    rw [← integral_const_mul]
    refine integral_mono (by simpa using sq_int ((hkm (ha n)).sub (hkm ha0))) ((by simpa using sq_int ((ha n).sub ha0) : Integrable (fun x => (a n x - a0 x) ^ 2) μ).const_mul _) fun x => ?_
    have h3 : k x ^ 2 ≤ M ^ 2 := by rw [← sq_abs]; exact pow_le_pow_left₀ (abs_nonneg _) (hM x) 2
    have := mul_le_mul_of_nonneg_right h3 (sq_nonneg (a n x - a0 x))
    simp only; linarith [show (k x * a n x - k x * a0 x) ^ 2 = k x ^ 2 * (a n x - a0 x) ^ 2 by ring]
  rw [hin ha0 hb0]
  simp_rw [fun n => hin (ha n) (hb n)]
  exact (toLp_lim (fun n => hkm (ha n)) (hkm ha0) h2).inner (toLp_lim hb hb0 h')

/-- the difference of the two sides of the identity at one point, as a sum of products -/
def term (χ : Space → ℝ) (V : Space → Space) (P : Space → Mat) (i j : Fin 3) (x : Space) : ℝ :=
  χ x * (P x i j * P x j i) - χ x * (P x i i * P x j j) - fderiv ℝ χ x (e j) * (P x i i * V x j) + fderiv ℝ χ x (e j) * (V x i * P x i j)

lemma term_sum (χ : Space → ℝ) (V : Space → Space) (P : Space → Mat) (x : Space) :
    χ x * (tr2 (P x) - dv (P x) ^ 2) - (dv (P x) * inner ℝ (gradient χ x) (V x) - inner ℝ (gradient χ x) (along (P x) (V x))) =
      ∑ i, ∑ j, term χ V P i j x := by
  have hg (j : Fin 3) : (gradient χ x) j = fderiv ℝ χ x (e j) := grad_comp χ x j
  have ha (j : Fin 3) : (along (P x) (V x)) j = ∑ i, V x i * P x i j := by simp [along]
  simp only [PiLp.inner_apply, hg, ha, term, tr2, dv, Fin.sum_univ_three]
  simp; ring

lemma int_deriv {F : Space → ℝ} (hF : ContDiff ℝ 1 F) (hs : HasCompactSupport F) (v : Space) : ∫ x, fderiv ℝ F x v = 0 := by
  have hc : Continuous fun x => fderiv ℝ F x v := (hF.continuous_fderiv (by simp)).clm_apply continuous_const
  have := integral_mul_fderiv_eq_neg_fderiv_mul_of_integrable (μ := (volume : Measure Space)) (f := fun _ => (1:ℝ)) (g := F) (v := v)
    (by simp) (by simpa using hc.integrable_of_hasCompactSupport (hs.fderiv_apply ℝ v))
    (by simpa using hF.continuous.integrable_of_hasCompactSupport hs) (fun x _ => by fun_prop) (fun x _ => hF.differentiable (by simp) x)
  simpa using this

/-- the identity for smooth fields -/
lemma smoothFlux {V : Space → Space} (hV : ContDiff ℝ ∞ V) {χ : Space → ℝ} (hχ : Test χ) :
    ∫ x, ∑ i, ∑ j, term χ V (jac V) i j x = 0 := by
  have hD (i j : Fin 3) : ContDiff ℝ ∞ fun x => jac V x i j :=
    (EuclideanSpace.proj j : Space →L[ℝ] ℝ).contDiff.comp ((hV.fderiv_right (m := ∞) (by simp)).clm_apply contDiff_const)
  have hv (j : Fin 3) : ContDiff ℝ ∞ fun x => V x j := (EuclideanSpace.proj j : Space →L[ℝ] ℝ).contDiff.comp hV
  let F : Fin 3 → Fin 3 → Space → ℝ := fun i j x => χ x * (V x i * jac V x i j - V x j * jac V x i i)
  have hF (i j) : ContDiff ℝ ∞ (F i j) := hχ.1.mul (((hv i).mul (hD i j)).sub ((hv j).mul (hD i i)))
  have hFs (i j) : HasCompactSupport (F i j) := hχ.2.mul_right
  have hdv (i j : Fin 3) (x : Space) : fderiv ℝ (fun x => V x j) x (e i) = jac V x i j := by
    have h1 : HasFDerivAt (fun y => V y j) ((EuclideanSpace.proj j : Space →L[ℝ] ℝ).comp (fderiv ℝ V x)) x :=
      (EuclideanSpace.proj j : Space →L[ℝ] ℝ).hasFDerivAt.comp x (hV.differentiable (by simp) x).hasFDerivAt
    rw [h1.fderiv]; rfl
  have hdD (i j k : Fin 3) (x : Space) : fderiv ℝ (fun x => jac V x i j) x (e k) = (fderiv ℝ (fderiv ℝ V) x (e k) (e i)) j := by
    have h0 : HasFDerivAt (fderiv ℝ V) (fderiv ℝ (fderiv ℝ V) x) x :=
      ((hV.fderiv_right (m := ∞) (by simp)).differentiable (by simp) x).hasFDerivAt
    have h1 := (EuclideanSpace.proj j : Space →L[ℝ] ℝ).hasFDerivAt.comp x (h0.clm_apply (hasFDerivAt_const (e i) x))
    have h2 : (fun x => jac V x i j) = (EuclideanSpace.proj j : Space →L[ℝ] ℝ) ∘ fun y => fderiv ℝ V y (e i) := rfl
    rw [h2, h1.fderiv]; simp
  have hsym (x v w : Space) : fderiv ℝ (fderiv ℝ V) x v w = fderiv ℝ (fderiv ℝ V) x w v :=
    (hV.contDiffAt.isSymmSndFDerivAt (by simp)) v w
  have hdF (i j : Fin 3) (x : Space) : fderiv ℝ (F i j) x (e j) = fderiv ℝ χ x (e j) * (V x i * jac V x i j - V x j * jac V x i i) +
      χ x * (V x i * (fderiv ℝ (fderiv ℝ V) x (e j) (e i)) j + jac V x i j * jac V x j i
        - V x j * (fderiv ℝ (fderiv ℝ V) x (e j) (e i)) i - jac V x i i * jac V x j j) := by
    have d0 := (hχ.1.differentiable (by simp) x).hasFDerivAt
    have d1 (j) := ((hv j).differentiable (by simp) x).hasFDerivAt
    have d2 (i j) := ((hD i j).differentiable (by simp) x).hasFDerivAt
    have := d0.mul (((d1 i).mul (d2 i j)).sub ((d1 j).mul (d2 i i)))
    have t : fderiv ℝ (F i j) x = _ := HasFDerivAt.fderiv this
    rw [t]
    simp only [Pi.mul_apply, Pi.sub_apply, _root_.add_apply, _root_.sub_apply, _root_.smul_apply, smul_eq_mul, hdv, hdD]
    ring
  have hpt (x : Space) : ∑ i, ∑ j, term χ V (jac V) i j x = ∑ i, ∑ j, fderiv ℝ (F i j) x (e j) := by
    simp only [hdF, term, Fin.sum_univ_three]
    rw [hsym x (e 1) (e 0), hsym x (e 2) (e 0), hsym x (e 2) (e 1)]
    ring
  have hi (i j) : Integrable (fun x => fderiv ℝ (F i j) x (e j)) volume :=
    (((hF i j).continuous_fderiv (by simp)).clm_apply continuous_const).integrable_of_hasCompactSupport ((hFs i j).fderiv_apply ℝ (e j))
  simp_rw [hpt]
  rw [integral_finsetSum _ fun i _ => integrable_finsetSum _ fun j _ => hi i j]
  refine Finset.sum_eq_zero fun i _ => ?_
  rw [integral_finsetSum _ fun j _ => hi i j]
  exact Finset.sum_eq_zero fun j _ => int_deriv ((hF i j).of_le (by simp)) (hFs i j) _

lemma comp_le (y : Space) (j : Fin 3) : (y j) ^ 2 ≤ ‖y‖ ^ 2 := by
  rw [EuclideanSpace.real_norm_sq_eq]
  exact Finset.single_le_sum (f := fun j => (y j) ^ 2) (fun _ _ => sq_nonneg _) (Finset.mem_univ j)

lemma comp_memLp {μ : Measure Space} {f : Space → Space} (hf : MemLp f 2 μ) (j : Fin 3) : MemLp (fun x => f x j) 2 μ :=
  (EuclideanSpace.proj j : Space →L[ℝ] ℝ).comp_memLp' hf

lemma comp_lim {μ : Measure Space} {f : ℕ → Space → Space} {f0 : Space → Space} (hf : ∀ n, MemLp (f n) 2 μ) (hf0 : MemLp f0 2 μ)
    (h : ∀ n : ℕ, ∫ x, ‖f n x - f0 x‖ ^ 2 ∂μ < 1 / ((n:ℝ) + 1)) (j : Fin 3) :
    Tendsto (fun n => ∫ x, (f n x j - f0 x j) ^ 2 ∂μ) atTop (𝓝 0) := by
  refine squeeze_zero (fun n => integral_nonneg fun x => sq_nonneg _) (fun n => ?_) tendsto_one_div_add_atTop_nhds_zero_nat
  refine (integral_mono (by simpa using sq_int (comp_memLp ((hf n).sub hf0) j)) (sq_int ((hf n).sub hf0)) fun x => ?_).trans (h n).le
  exact comp_le (f n x - f0 x) j

theorem _root_.FEX5.fluxIdentity : FEX5.FluxIdentity := by
  intro U V P hU h χ hχ hχU
  set A := tsupport χ with hAd
  have hA : IsCompact A := hχ.2
  have hAU : volume.restrict A ≤ volume.restrict U := Measure.restrict_mono hχU le_rfl
  choose W hW hW1 hW2 using fun n : ℕ => FEX5.smoothPair U V P hU h A hA hχU (1 / ((n:ℝ) + 1)) (by positivity)
  have hVA := h.memV.mono_measure hAU
  have hPA (i) := (h.memP i).mono_measure hAU
  have hWA (n) : MemLp (W n) 2 (volume.restrict A) := cont_memLp (hW n).continuous hA
  have hJA (i) (n) : MemLp (fun x => jac (W n) x i) 2 (volume.restrict A) :=
    cont_memLp (((hW n).continuous_fderiv (by simp)).clm_apply continuous_const) hA
  have lV := comp_lim hWA hVA hW1
  have lP (i) := comp_lim (hJA i) (hPA i) fun n => hW2 n i
  have hdc (j : Fin 3) : Continuous fun x => fderiv ℝ χ x (e j) := (hχ.1.continuous_fderiv (by simp)).clm_apply continuous_const
  obtain ⟨M0, hM0⟩ := hχ.1.continuous.bounded_above_of_compact_support hχ.2
  choose M1 hM1 using fun j => (hdc j).bounded_above_of_compact_support (hχ.2.fderiv_apply ℝ (e j))
  have hoff (V : Space → Space) (P : Space → Mat) (i j : Fin 3) (x : Space) (hx : x ∉ A) : term χ V P i j x = 0 := by
    have h1 : χ x = 0 := image_eq_zero_of_notMem_tsupport hx
    have h2 : fderiv ℝ χ x = 0 := image_eq_zero_of_notMem_tsupport fun h2 => hx (tsupport_fderiv_subset ℝ h2)
    simp [term, h1, h2]
  have hlim (i j : Fin 3) : Integrable (term χ V P i j) (volume.restrict A) ∧ (∀ n, Integrable (term χ (W n) (jac (W n)) i j) (volume.restrict A)) ∧
      Tendsto (fun n => ∫ x in A, term χ (W n) (jac (W n)) i j x) atTop (𝓝 (∫ x in A, term χ V P i j x)) := by
    have c (i j) := comp_memLp (hPA i) j
    have c' (i j) := fun n => comp_memLp (hJA i n) j
    obtain ⟨p1, q1, r1⟩ := lim2 hχ.1.continuous.aestronglyMeasurable hM0 (c' i j) (c i j) (c' j i) (c j i) (lP i j) (lP j i)
    obtain ⟨p2, q2, r2⟩ := lim2 hχ.1.continuous.aestronglyMeasurable hM0 (c' i i) (c i i) (c' j j) (c j j) (lP i i) (lP j j)
    obtain ⟨p3, q3, r3⟩ := lim2 (hdc j).aestronglyMeasurable (hM1 j) (c' i i) (c i i) (fun n => comp_memLp (hWA n) j) (comp_memLp hVA j) (lP i i) (lV j)
    obtain ⟨p4, q4, r4⟩ := lim2 (hdc j).aestronglyMeasurable (hM1 j) (fun n => comp_memLp (hWA n) i) (comp_memLp hVA i) (c' i j) (c i j) (lV i) (lP i j)
    refine ⟨((p1.sub p2).sub p3).add p4, fun n => (((q1 n).sub (q2 n)).sub (q3 n)).add (q4 n), ?_⟩
    have s0 : ∫ x in A, term χ V P i j x = _ := (integral_add ((p1.sub p2).sub p3) p4).trans
      (congrArg (· + _) ((integral_sub (p1.sub p2) p3).trans (congrArg (· - _) (integral_sub p1 p2))))
    have s1 (n) : ∫ x in A, term χ (W n) (jac (W n)) i j x = _ := (integral_add (((q1 n).sub (q2 n)).sub (q3 n)) (q4 n)).trans
      (congrArg (· + _) ((integral_sub ((q1 n).sub (q2 n)) (q3 n)).trans (congrArg (· - _) (integral_sub (q1 n) (q2 n)))))
    rw [s0]; simp_rw [s1]
    exact ((r1.sub r2).sub r3).add r4
  have hsum : ∫ x in A, ∑ i, ∑ j, term χ V P i j x = 0 := by
    have h1 : Tendsto (fun n => ∫ x in A, ∑ i, ∑ j, term χ (W n) (jac (W n)) i j x) atTop (𝓝 (∫ x in A, ∑ i, ∑ j, term χ V P i j x)) := by
      have e0 : ∫ x in A, ∑ i, ∑ j, term χ V P i j x = ∑ i, ∑ j, ∫ x in A, term χ V P i j x := by
        rw [integral_finsetSum _ fun i _ => integrable_finsetSum _ fun j _ => (hlim i j).1]
        exact Finset.sum_congr rfl fun i _ => integral_finsetSum _ fun j _ => (hlim i j).1
      have e1 (n) : ∫ x in A, ∑ i, ∑ j, term χ (W n) (jac (W n)) i j x = ∑ i, ∑ j, ∫ x in A, term χ (W n) (jac (W n)) i j x := by
        rw [integral_finsetSum _ fun i _ => integrable_finsetSum _ fun j _ => (hlim i j).2.1 n]
        exact Finset.sum_congr rfl fun i _ => integral_finsetSum _ fun j _ => (hlim i j).2.1 n
      rw [e0]; simp_rw [e1]
      exact tendsto_finsetSum _ fun i _ => tendsto_finsetSum _ fun j _ => (hlim i j).2.2
    have h2 (n) : ∫ x in A, ∑ i, ∑ j, term χ (W n) (jac (W n)) i j x = 0 := by
      rw [setIntegral_eq_integral_of_forall_compl_eq_zero fun x hx => Finset.sum_eq_zero fun i _ => Finset.sum_eq_zero fun j _ => hoff _ _ i j x hx]
      exact smoothFlux (hW n) hχ
    simp_rw [h2] at h1
    exact (tendsto_nhds_unique h1 tendsto_const_nhds)
  rw [setIntegral_eq_integral_of_forall_compl_eq_zero fun x hx => Finset.sum_eq_zero fun i _ => Finset.sum_eq_zero fun j _ => hoff _ _ i j x hx] at hsum
  simp_rw [← term_sum] at hsum
  have iL : Integrable (fun x => χ x * (tr2 (P x) - dv (P x) ^ 2)) volume := by
    have h1 : IntegrableOn (fun x => ∑ i, ∑ j, (χ x * (P x i j * P x j i) - χ x * (P x i i * P x j j))) A volume := by
      refine integrable_finsetSum _ fun i _ => integrable_finsetSum _ fun j _ => ?_
      have c (i j) := comp_memLp (hPA i) j
      exact (lim2 hχ.1.continuous.aestronglyMeasurable hM0 (fun _ => c i j) (c i j) (fun _ => c j i) (c j i) (by simp) (by simp)).1.sub
        (lim2 hχ.1.continuous.aestronglyMeasurable hM0 (fun _ => c i i) (c i i) (fun _ => c j j) (c j j) (by simp) (by simp)).1
    have h2 : (fun x => ∑ i, ∑ j, (χ x * (P x i j * P x j i) - χ x * (P x i i * P x j j))) = fun x => χ x * (tr2 (P x) - dv (P x) ^ 2) := by
      funext x; simp only [tr2, dv, Fin.sum_univ_three]; ring
    rw [h2] at h1
    refine (integrableOn_iff_integrable_of_support_subset fun x hx => ?_).1 h1
    by_contra hn
    exact hx (by simp [image_eq_zero_of_notMem_tsupport hn])
  have iT : Integrable (fun x => χ x * (tr2 (P x) - dv (P x) ^ 2) - (dv (P x) * inner ℝ (gradient χ x) (V x) - inner ℝ (gradient χ x) (along (P x) (V x)))) volume := by
    have h1 : IntegrableOn (fun x => ∑ i, ∑ j, term χ V P i j x) A volume :=
      integrable_finsetSum _ fun i _ => integrable_finsetSum _ fun j _ => (hlim i j).1
    simp_rw [term_sum]
    refine (integrableOn_iff_integrable_of_support_subset fun x hx => ?_).1 h1
    by_contra hn
    exact hx (Finset.sum_eq_zero fun i _ => Finset.sum_eq_zero fun j _ => hoff _ _ i j x hn)
  have iR := iL.sub iT
  simp only [Pi.sub_def, sub_sub_cancel] at iR
  rw [integral_sub iL iR] at hsum
  linarith

end FEX5.F

#print axioms FEX5.smoothPair
#print axioms FEX5.fluxIdentity
#print axioms FEX5.ballPoincare
