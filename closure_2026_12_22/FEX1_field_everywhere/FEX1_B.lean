import FEX1_Statement
import Mathlib

noncomputable section
open MeasureTheory Metric Filter Topology Set
open scoped ContDiff ENNReal

/-! FEX1, part B: every square integrable (on balls) field in the closure of the test gradients has a potential.
Route: Poincare-Wirtinger on balls by integration along segments, completeness of L2 on balls, gluing, passage to the limit. -/
namespace FEX1.B
open Astra63.Gap (Space gradients Adherent)

/-! ### Poincaré-Wirtinger on balls, by integration along segments -/

lemma sq_eLp {α F : Type*} [MeasurableSpace α] [NormedAddCommGroup F] {μ : Measure α} (f : α → F) :
    eLpNorm f 2 μ ^ 2 = ∫⁻ x, ‖f x‖ₑ ^ 2 ∂μ := by
  have h := eLpNorm_nnreal_pow_eq_lintegral (f := f) (μ := μ) (p := 2) (by norm_num)
  simpa using h

/-- Jensen for the square on a probability space -/
lemma jensen {α F : Type*} [MeasurableSpace α] [NormedAddCommGroup F] {ν : Measure α} [IsProbabilityMeasure ν]
    {f : α → F} (hf : AEStronglyMeasurable f ν) : (∫⁻ x, ‖f x‖ₑ ∂ν) ^ 2 ≤ ∫⁻ x, ‖f x‖ₑ ^ 2 ∂ν := by
  rw [← eLpNorm_one_eq_lintegral_enorm, ← sq_eLp]
  exact pow_le_pow_left' (eLpNorm_le_eLpNorm_of_exponent_le (by norm_num) hf) 2

lemma seg {φ : Space → ℝ} (hφ : ContDiff ℝ 1 φ) (x y : Space) :
    ‖φ x - φ y‖ₑ ^ 2 ≤ ‖x - y‖ₑ ^ 2 * ∫⁻ t in Icc (0:ℝ) 1, ‖fderiv ℝ φ ((1 - t) • y + t • x)‖ₑ ^ 2 := by
  have hc : Continuous fun t : ℝ => fderiv ℝ φ ((1 - t) • y + t • x) :=
    (hφ.continuous_fderiv (by simp)).comp (by fun_prop)
  have hd (t : ℝ) : HasDerivAt (fun t : ℝ => φ ((1 - t) • y + t • x))
      (fderiv ℝ φ ((1 - t) • y + t • x) (x - y)) t := by
    have h1 : HasDerivAt (fun t : ℝ => (1 - t) • y + t • x) (x - y) t := by
      have := (((hasDerivAt_id t).const_sub 1).smul_const y).add ((hasDerivAt_id t).smul_const x)
      exact this.congr_deriv (by rw [neg_one_smul, one_smul]; abel)
    exact ((hφ.differentiable (by simp)) _).hasFDerivAt.comp_hasDerivAt t h1
  have hF := intervalIntegral.integral_eq_sub_of_hasDerivAt (a := 0) (b := 1) (fun t _ => hd t)
    ((hc.clm_apply continuous_const).intervalIntegrable _ _)
  simp only [sub_self, zero_smul, one_smul, zero_add, sub_zero, add_zero] at hF
  rw [intervalIntegral.integral_of_le zero_le_one, ← integral_Icc_eq_integral_Ioc] at hF
  have : IsProbabilityMeasure (volume.restrict (Icc (0:ℝ) 1)) := ⟨by simp⟩
  rw [← hF]
  calc _ ≤ (∫⁻ t in Icc (0:ℝ) 1, ‖fderiv ℝ φ ((1 - t) • y + t • x)‖ₑ * ‖x - y‖ₑ) ^ 2 := by
        apply pow_le_pow_left'
        exact (enorm_integral_le_lintegral_enorm _).trans
          (lintegral_mono fun t => ContinuousLinearMap.le_opENorm _ _)
    _ = ‖x - y‖ₑ ^ 2 * (∫⁻ t in Icc (0:ℝ) 1, ‖fderiv ℝ φ ((1 - t) • y + t • x)‖ₑ) ^ 2 := by
        rw [lintegral_mul_const _ hc.enorm.measurable, mul_pow, mul_comm]
    _ ≤ _ := mul_le_mul_right (jensen hc.aestronglyMeasurable) _

lemma half {G : Space → ℝ≥0∞} (hG : Measurable G) {R s : ℝ} (hs : 1/2 ≤ s) (hs1 : s ≤ 1) {a : Space}
    (ha : a ∈ ball (0:Space) R) :
    ∫⁻ x in ball (0:Space) R, G ((1 - s) • a + s • x) ≤ 8 * ∫⁻ z in ball (0:Space) R, G z := by
  have h0 : s ≠ 0 := by linarith
  have hI : Measurable ((ball (0:Space) R).indicator G) := hG.indicator measurableSet_ball
  calc _ ≤ ∫⁻ x, (ball (0:Space) R).indicator G ((1 - s) • a + s • x) := by
        rw [← lintegral_indicator measurableSet_ball]
        apply lintegral_mono
        intro x
        by_cases hx : x ∈ ball (0:Space) R
        · have := (convex_ball (0:Space) R) ha hx (by linarith : 0 ≤ 1 - s) (by linarith : 0 ≤ s) (by ring)
          simp only [indicator_of_mem hx, indicator_of_mem this, le_refl]
        · simp only [indicator_of_notMem hx, zero_le]
    _ = ∫⁻ z, (ball (0:Space) R).indicator G ((1 - s) • a + z) ∂(Measure.map (s • ·) volume) :=
        (lintegral_map (hI.comp (measurable_const_add _)) (measurable_const_smul s)).symm
    _ = ENNReal.ofReal |(s ^ 3)⁻¹| * ∫⁻ z in ball (0:Space) R, G z := by
        rw [Measure.map_addHaar_smul _ h0, lintegral_smul_measure,
          lintegral_add_left_eq_self (fun z => (ball (0:Space) R).indicator G z),
          lintegral_indicator measurableSet_ball]
        simp
    _ ≤ _ := by
        apply mul_le_mul_left
        rw [show (8:ℝ≥0∞) = ENNReal.ofReal 8 by simp]
        apply ENNReal.ofReal_le_ofReal
        have h8 : 1/8 ≤ s ^ 3 := by
          have := pow_le_pow_left₀ (by norm_num) hs 3
          norm_num at this ⊢; exact this
        rw [abs_of_nonneg (by positivity)]
        calc _ ≤ (1/8 : ℝ)⁻¹ := inv_anti₀ (by norm_num) h8
          _ = 8 := by norm_num

lemma dbl {φ : Space → ℝ} (hφ : ContDiff ℝ 1 φ) (R : ℝ) :
    ∫⁻ x in ball (0:Space) R, ∫⁻ y in ball (0:Space) R, ‖φ x - φ y‖ₑ ^ 2 ≤
      ENNReal.ofReal (2 * R) ^ 2 * (8 * (∫⁻ z in ball (0:Space) R, ‖fderiv ℝ φ z‖ₑ ^ 2) * volume (ball (0:Space) R)) := by
  set B := ball (0:Space) R
  set D : Space → ℝ≥0∞ := fun z => ‖fderiv ℝ φ z‖ₑ ^ 2 with hD
  have hDc : Continuous D := (ENNReal.continuous_pow 2).comp (hφ.continuous_fderiv (by simp)).enorm
  have hJ (t : ℝ) (ht : t ∈ Icc (0:ℝ) 1) :
      ∫⁻ x in B, ∫⁻ y in B, D ((1 - t) • y + t • x) ≤ 8 * (∫⁻ z in B, D z) * volume B := by
    rcases le_total (1/2) t with h | h
    · rw [lintegral_lintegral_swap (by
        apply Measurable.aemeasurable
        exact (hDc.comp (by fun_prop : Continuous fun p : Space × Space => (1 - t) • p.2 + t • p.1)).measurable)]
      refine (setLIntegral_mono measurable_const fun y hy => half hDc.measurable h ht.2 hy).trans ?_
      rw [setLIntegral_const]
    · refine (setLIntegral_mono measurable_const fun x hx => (?_ : _ ≤ 8 * ∫⁻ z in B, D z)).trans ?_
      · have := half hDc.measurable (by linarith : 1/2 ≤ 1 - t) (by linarith [ht.1]) hx
        simpa only [sub_sub_cancel, add_comm] using this
      · rw [setLIntegral_const]
  have hm3 : Continuous fun p : Space × (Space × ℝ) => D ((1 - p.2.2) • p.2.1 + p.2.2 • p.1) :=
    hDc.comp (by fun_prop)
  calc _ ≤ ∫⁻ x in B, ∫⁻ y in B, ENNReal.ofReal (2 * R) ^ 2 * ∫⁻ t in Icc (0:ℝ) 1, D ((1 - t) • y + t • x) := by
        refine setLIntegral_mono' measurableSet_ball fun x hx => setLIntegral_mono' measurableSet_ball fun y hy => ?_
        refine (seg hφ x y).trans (mul_le_mul_left (pow_le_pow_left' ?_ 2) _)
        rw [← ofReal_norm]
        apply ENNReal.ofReal_le_ofReal
        have h1 := mem_ball_zero_iff.1 hx
        have h2 := mem_ball_zero_iff.1 hy
        linarith [norm_sub_le x y]
    _ = ENNReal.ofReal (2 * R) ^ 2 * ∫⁻ x in B, ∫⁻ y in B, ∫⁻ t in Icc (0:ℝ) 1, D ((1 - t) • y + t • x) := by
        have hf : ENNReal.ofReal (2 * R) ^ 2 ≠ ⊤ := by finiteness
        simp_rw [lintegral_const_mul' _ _ hf]
    _ = ENNReal.ofReal (2 * R) ^ 2 * ∫⁻ t in Icc (0:ℝ) 1, ∫⁻ x in B, ∫⁻ y in B, D ((1 - t) • y + t • x) := by
        congr 1
        have h1 (x : Space) : ∫⁻ y in B, ∫⁻ t in Icc (0:ℝ) 1, D ((1 - t) • y + t • x) =
            ∫⁻ t in Icc (0:ℝ) 1, ∫⁻ y in B, D ((1 - t) • y + t • x) :=
          lintegral_lintegral_swap (hm3.comp (by fun_prop : Continuous fun p : Space × ℝ => (x, p))).measurable.aemeasurable
        simp_rw [h1]
        apply lintegral_lintegral_swap
        apply Measurable.aemeasurable
        exact Measurable.lintegral_prod_right'
          (f := fun p : (Space × ℝ) × Space => D ((1 - p.1.2) • p.2 + p.1.2 • p.1.1))
          (hDc.comp (by fun_prop)).measurable
    _ ≤ _ := by
        apply mul_le_mul_right
        refine (setLIntegral_mono' measurableSet_Icc hJ).trans ?_
        rw [setLIntegral_const]; simp

/-- the average over the unit ball -/
def avg (φ : Space → ℝ) : ℝ := ∫ x, φ x ∂(ProbabilityTheory.cond volume (ball (0:Space) 1))

lemma vol1 : volume (ball (0:Space) 1) ≠ 0 := (measure_ball_pos _ _ one_pos).ne'
instance : IsProbabilityMeasure (ProbabilityTheory.cond volume (ball (0:Space) 1)) :=
  ProbabilityTheory.cond_isProbabilityMeasure_of_finite vol1 measure_ball_lt_top.ne

lemma avg_int {φ : Space → ℝ} (hφ : Continuous φ) :
    Integrable φ (ProbabilityTheory.cond volume (ball (0:Space) 1)) := by
  refine Integrable.smul_measure ?_ (ENNReal.inv_ne_top.2 vol1)
  exact ((hφ.continuousOn.integrableOn_compact (isCompact_closedBall 0 1)).mono_set ball_subset_closedBall)

theorem poincare {R : ℝ} (hR : 1 ≤ R) : ∃ C : ℝ≥0∞, C ≠ ⊤ ∧ ∀ φ : Space → ℝ, ContDiff ℝ 1 φ →
    eLpNorm (fun x => φ x - avg φ) 2 (volume.restrict (ball (0:Space) R)) ≤
      C * eLpNorm (fun x => fderiv ℝ φ x) 2 (volume.restrict (ball (0:Space) R)) := by
  set V := volume (ball (0:Space) 1)
  set C0 : ℝ≥0∞ := V⁻¹ * (ENNReal.ofReal (2 * R) ^ 2 * (8 * volume (ball (0:Space) R))) with hC0
  have hf0 : C0 ≠ ⊤ := by
    have h1 : V⁻¹ ≠ ⊤ := ENNReal.inv_ne_top.2 vol1
    have h2 : volume (ball (0:Space) R) ≠ ⊤ := measure_ball_lt_top.ne
    finiteness
  refine ⟨C0 + 1, by finiteness, fun φ hφ => ?_⟩
  have key : ∫⁻ x in ball (0:Space) R, ‖φ x - avg φ‖ₑ ^ 2 ≤ C0 * ∫⁻ x in ball (0:Space) R, ‖fderiv ℝ φ x‖ₑ ^ 2 := by
    calc _ ≤ ∫⁻ x in ball (0:Space) R, V⁻¹ * ∫⁻ y in ball (0:Space) R, ‖φ x - φ y‖ₑ ^ 2 := by
          apply lintegral_mono
          intro x
          have hi := avg_int hφ.continuous
          have h1 : φ x - avg φ = ∫ y, (φ x - φ y) ∂(ProbabilityTheory.cond volume (ball (0:Space) 1)) := by
            rw [integral_sub (integrable_const _) hi]; simp [avg]
          show ‖φ x - avg φ‖ₑ ^ 2 ≤ _
          rw [h1]
          refine (pow_le_pow_left' (enorm_integral_le_lintegral_enorm _) 2).trans ?_
          refine (jensen ((integrable_const _).sub hi).aestronglyMeasurable).trans ?_
          rw [ProbabilityTheory.cond, lintegral_smul_measure]
          exact mul_le_mul_right (lintegral_mono_set (ball_subset_ball hR)) _
      _ = V⁻¹ * ∫⁻ x in ball (0:Space) R, ∫⁻ y in ball (0:Space) R, ‖φ x - φ y‖ₑ ^ 2 :=
          lintegral_const_mul' _ _ (ENNReal.inv_ne_top.2 vol1)
      _ ≤ _ := by
          refine (mul_le_mul_right (dbl hφ R) _).trans (le_of_eq ?_)
          rw [hC0]; ring
  rw [← sq_eLp, ← sq_eLp] at key
  have h2 : C0 ≤ (C0 + 1) ^ 2 := by
    calc C0 ≤ C0 + 1 := le_self_add
      _ = (C0 + 1) * 1 := (mul_one _).symm
      _ ≤ (C0 + 1) * (C0 + 1) := mul_le_mul_right le_add_self _
      _ = _ := (sq _).symm
  refine (ENNReal.pow_right_strictMono two_ne_zero).le_iff_le.1 ?_
  beta_reduce
  rw [mul_pow]
  exact key.trans (mul_le_mul_left h2 _)

/-! ### Limits -/

lemma pair {μ : Measure Space} {u : ℕ → Space → ℝ} {w h : Space → ℝ} (hu : ∀ n, MemLp (u n) 2 μ)
    (hw : MemLp w 2 μ) (hh : MemLp h 2 μ) (ht : Tendsto (fun n => eLpNorm (u n - w) 2 μ) atTop (𝓝 0)) :
    Tendsto (fun n => ∫ x, u n x * h x ∂μ) atTop (𝓝 (∫ x, w x * h x ∂μ)) := by
  apply tendsto_integral_of_L1' _ (hw.1.mul hh.1) (Eventually.of_forall fun n => (hu n).integrable_mul hh)
  have hb := ENNReal.Tendsto.mul_const ht (Or.inr hh.eLpNorm_ne_top)
  rw [zero_mul] at hb
  refine tendsto_of_tendsto_of_tendsto_of_le_of_le tendsto_const_nhds hb (fun _ => zero_le) fun n => ?_
  have h1 : (fun x => u n x * h x) - (fun x => w x * h x) = (u n - w) • h := by
    ext x; simp [sub_mul]
  show eLpNorm ((fun x => u n x * h x) - (fun x => w x * h x)) 1 μ ≤ _
  rw [h1]
  exact eLpNorm_smul_le_mul_eLpNorm hh.1 ((hu n).1.sub hw.1)

lemma complete {μ : Measure Space} {u : ℕ → Space → ℝ} (hu : ∀ n, MemLp (u n) 2 μ)
    (hc : Tendsto (fun p : ℕ × ℕ => eLpNorm (u p.1 - u p.2) 2 μ) atTop (𝓝 0)) :
    ∃ w, MemLp w 2 μ ∧ Tendsto (fun n => eLpNorm (u n - w) 2 μ) atTop (𝓝 0) := by
  have h : CauchySeq fun n => (hu n).toLp (u n) := by
    rw [Lp.cauchySeq_Lp_iff_cauchySeq_eLpNorm]
    refine hc.congr fun p => eLpNorm_congr_ae ?_
    exact ((hu p.1).coeFn_toLp.sub (hu p.2).coeFn_toLp).symm
  obtain ⟨w, hw⟩ := cauchySeq_tendsto_of_complete h
  refine ⟨w, Lp.memLp w, ?_⟩
  rw [Lp.tendsto_Lp_iff_tendsto_eLpNorm'] at hw
  refine hw.congr fun n => eLpNorm_congr_ae ?_
  exact (hu n).coeFn_toLp.sub (ae_eq_refl _)

/-- limits on an increasing sequence of balls are the restrictions of one function -/
lemma glue {u : ℕ → Space → ℝ} (hu : ∀ n (k : ℕ), MemLp (u n) 2 (volume.restrict (ball (0:Space) k)))
    (h : ∀ k : ℕ, ∃ w, MemLp w 2 (volume.restrict (ball (0:Space) k)) ∧
      Tendsto (fun n => eLpNorm (u n - w) 2 (volume.restrict (ball (0:Space) k))) atTop (𝓝 0)) :
    ∃ v : Space → ℝ, AEStronglyMeasurable v volume ∧ ∀ k : ℕ, MemLp v 2 (volume.restrict (ball (0:Space) k)) ∧
      Tendsto (fun n => eLpNorm (u n - v) 2 (volume.restrict (ball (0:Space) k))) atTop (𝓝 0) := by
  choose w hw ht using h
  have hag (k m : ℕ) (hkm : k ≤ m) : w k =ᵐ[volume.restrict (ball (0:Space) k)] w m := by
    have hs : volume.restrict (ball (0:Space) k) ≤ volume.restrict (ball (0:Space) m) :=
      Measure.restrict_mono (ball_subset_ball (by exact_mod_cast hkm)) le_rfl
    have hm := (hw m).mono_measure hs
    have h0 : eLpNorm (w k - w m) 2 (volume.restrict (ball (0:Space) k)) = 0 := by
      apply le_antisymm _ zero_le
      have h2 := (ht k).add (ht m)
      rw [add_zero] at h2
      refine ge_of_tendsto' h2 fun n => ?_
      have he : w k - w m = (u n - w m) - (u n - w k) := by abel
      rw [he, add_comm]
      refine (eLpNorm_sub_le ((hu n k).1.sub hm.1) ((hu n k).1.sub (hw k).1) (by norm_num)).trans ?_
      exact add_le_add (eLpNorm_mono_measure _ hs) le_rfl
    rw [eLpNorm_eq_zero_iff ((hw k).1.sub hm.1) (by norm_num)] at h0
    filter_upwards [h0] with x hx
    exact sub_eq_zero.1 hx
  let v : Space → ℝ := fun x => w (⌊‖x‖⌋₊ + 1) x
  have hv (k : ℕ) : w k =ᵐ[volume.restrict (ball (0:Space) k)] v := by
    have hall : ∀ᵐ x ∂(volume : Measure Space), ∀ i j : ℕ, i ≤ j → x ∈ ball (0:Space) i → w i x = w j x := by
      rw [ae_all_iff]; intro i
      rw [ae_all_iff]; intro j
      by_cases hij : i ≤ j
      · filter_upwards [(ae_restrict_iff' measurableSet_ball).1 (hag i j hij)] with x hx _ hm using hx hm
      · exact Eventually.of_forall fun x h => absurd h hij
    rw [Filter.EventuallyEq, ae_restrict_iff' measurableSet_ball]
    filter_upwards [hall] with x hx hk
    have h1 : x ∈ ball (0:Space) ((⌊‖x‖⌋₊ + 1 : ℕ) : ℝ) := by
      rw [mem_ball_zero_iff]; push_cast; exact Nat.lt_floor_add_one _
    rcases le_total k (⌊‖x‖⌋₊ + 1) with h | h
    · exact hx _ _ h hk
    · exact (hx _ _ h h1).symm
  refine ⟨v, ?_, fun k => ⟨(memLp_congr_ae (hv k)).1 (hw k), ?_⟩⟩
  · have hU : (⋃ k : ℕ, ball (0:Space) k) = univ := iUnion_ball_nat 0
    rw [← Measure.restrict_univ (μ := (volume : Measure Space)), ← hU, aestronglyMeasurable_iUnion_iff]
    exact fun k => (hw k).1.congr (hv k)
  · refine (ht k).congr fun n => eLpNorm_congr_ae ?_
    filter_upwards [hv k] with x hx
    simp [hx]

lemma grad_inner {φ : Space → ℝ} (x v : Space) : inner ℝ (gradient φ x) v = fderiv ℝ φ x v := by
  simp [gradient]

lemma parts {φ ψ : Space → ℝ} (hφ : ContDiff ℝ ∞ φ) (hψ : Test ψ) (c : ℝ) (v : Space) :
    (∫ x, (φ x - c) * inner ℝ (gradient ψ x) v) = - ∫ x, inner ℝ (gradient φ x) v * ψ x := by
  simp_rw [grad_inner]
  have hw : ContDiff ℝ ∞ fun x => φ x - c := hφ.sub contDiff_const
  have hf (x : Space) : fderiv ℝ (fun x => φ x - c) x = fderiv ℝ φ x := fderiv_sub_const _
  have hdφ : Continuous fun x => fderiv ℝ φ x v := (hφ.continuous_fderiv (by simp)).clm_apply continuous_const
  have hdψ : Continuous fun x => fderiv ℝ ψ x v := (hψ.1.continuous_fderiv (by simp)).clm_apply continuous_const
  have hsψ : HasCompactSupport fun x => fderiv ℝ ψ x v := hψ.2.fderiv_apply ℝ v
  have := integral_mul_fderiv_eq_neg_fderiv_mul_of_integrable (μ := (volume : Measure Space))
    (f := fun x => φ x - c) (g := ψ) (v := v)
    (by simp_rw [hf]; exact (hdφ.mul hψ.1.continuous).integrable_of_hasCompactSupport hψ.2.mul_left)
    ((hw.continuous.mul hdψ).integrable_of_hasCompactSupport hsψ.mul_left)
    ((hw.continuous.mul hψ.1.continuous).integrable_of_hasCompactSupport hψ.2.mul_left)
    (fun x _ => hw.differentiable (by simp) x) (fun x _ => hψ.1.differentiable (by simp) x)
  simpa only [hf] using this

lemma memLp_ball {F : Type*} [NormedAddCommGroup F] {f : Space → F} (hf : Continuous f) (R : ℝ) :
    MemLp f 2 (volume.restrict (ball (0:Space) R)) := by
  obtain ⟨C, hC⟩ := (isCompact_closedBall (0:Space) R).exists_bound_of_continuousOn hf.continuousOn
  have : IsFiniteMeasure (volume.restrict (ball (0:Space) R)) := ⟨by rw [Measure.restrict_apply_univ]; exact measure_ball_lt_top⟩
  refine MemLp.of_bound hf.aestronglyMeasurable C ?_
  filter_upwards [ae_restrict_mem measurableSet_ball] with x hx using hC x (ball_subset_closedBall hx)

/-! ### The theorem -/

lemma approx {K : SOB1.Coef} {q : Space → Space} (hq : AEStronglyMeasurable q volume)
    (ha : Adherent K volume gradients q) : ∃ φ : ℕ → Space → ℝ, (∀ n, Test (φ n)) ∧ ∀ R : ℝ,
      Tendsto (fun n => eLpNorm (gradient (φ n) - q) 2 (volume.restrict (ball (0:Space) R))) atTop (𝓝 0) := by
  have h (n : ℕ) := ha (1 / ((n:ℝ) + 1)) (by positivity)
  choose z hz hi hl using h
  have hz' := hz
  choose φ h1 h2 h3 using hz'
  refine ⟨φ, fun n => ⟨h1 n, h2 n⟩, fun R => ?_⟩
  have hm (n : ℕ) : AEStronglyMeasurable (z n) volume := (Astra63.Gap.grad_reg _ (hz n)).1.aestronglyMeasurable
  have hs : volume (ball (0:Space) R) < ⊤ := measure_ball_lt_top
  have ht : Tendsto (fun n => ∫ x, Astra63.Gap.distanceCost K (z n) q x) atTop (𝓝 0) := by
    refine tendsto_of_tendsto_of_tendsto_of_le_of_le tendsto_const_nhds
      (tendsto_one_div_add_atTop_nhds_zero_nat (𝕜 := ℝ)) (fun n => ?_) (fun n => (hl n).le)
    exact integral_nonneg fun x => le_min (by have := K.a0_pos; positivity) (sq_nonneg _)
  have hL := Astra63.Gap.local_L2_limit K hs hq hm hi ht
  have hsq (n : ℕ) : eLpNorm (gradient (φ n) - q) 2 (volume.restrict (ball (0:Space) R)) =
      ENNReal.ofReal (∫ x in ball (0:Space) R, ‖z n x - q x‖ ^ 2) ^ (1/2 : ℝ) := by
    have hij := (Astra63.Gap.finite_L2_bound K hs (hm n) hq (hi n) one_pos).1
    rw [ofReal_integral_eq_lintegral_ofReal hij (Eventually.of_forall fun x => sq_nonneg _)]
    have he : ∫⁻ x in ball (0:Space) R, ENNReal.ofReal (‖z n x - q x‖ ^ 2) =
        eLpNorm (gradient (φ n) - q) 2 (volume.restrict (ball (0:Space) R)) ^ 2 := by
      rw [sq_eLp]
      refine lintegral_congr fun x => ?_
      rw [ENNReal.ofReal_pow (norm_nonneg _), ofReal_norm, ← h3 n, Pi.sub_apply]
    rw [he, ← ENNReal.rpow_natCast, ← ENNReal.rpow_mul]
    norm_num
  simp_rw [hsq]
  have := ((ENNReal.continuous_rpow_const (y := (1/2:ℝ))).tendsto _).comp (ENNReal.tendsto_ofReal hL)
  simpa using! this

theorem hasPotential (K : SOB1.Coef) : FEX1.HasPotential K := by
  intro q hq ha hq2
  obtain ⟨φ, hφ, hL⟩ := approx hq ha
  have hgc (n : ℕ) : Continuous (gradient (φ n)) := (Astra63.Gap.grad_reg _ ⟨φ n, (hφ n).1, (hφ n).2, rfl⟩).1
  have hqL (R : ℝ) : MemLp q 2 (volume.restrict (ball (0:Space) R)) :=
    (memLp_two_iff_integrable_sq_norm hq.restrict).2 (hq2 R)
  let u : ℕ → Space → ℝ := fun n x => φ n x - avg (φ n)
  have huc (n : ℕ) : Continuous (u n) := (hφ n).1.continuous.sub continuous_const
  have hu (n k : ℕ) : MemLp (u n) 2 (volume.restrict (ball (0:Space) k)) := memLp_ball (huc n) _
  have hc1 (k : ℕ) : Tendsto (fun p : ℕ × ℕ => eLpNorm (u p.1 - u p.2) 2 (volume.restrict (ball (0:Space) ((k:ℝ) + 1))))
      atTop (𝓝 0) := by
    obtain ⟨C, hC, hP⟩ := poincare (R := (k:ℝ) + 1) (by linarith [(Nat.cast_nonneg k : (0:ℝ) ≤ k)])
    set μ := volume.restrict (ball (0:Space) ((k:ℝ) + 1))
    have hb : Tendsto (fun p : ℕ × ℕ => C * (eLpNorm (gradient (φ p.1) - q) 2 μ + eLpNorm (gradient (φ p.2) - q) 2 μ))
        atTop (𝓝 0) := by
      have h1 := (hL ((k:ℝ) + 1)).comp (tendsto_fst (f := (atTop : Filter ℕ)) (g := (atTop : Filter ℕ)))
      have h2 := (hL ((k:ℝ) + 1)).comp (tendsto_snd (f := (atTop : Filter ℕ)) (g := (atTop : Filter ℕ)))
      rw [prod_atTop_atTop_eq] at h1 h2
      have := ENNReal.Tendsto.const_mul (h1.add h2) (Or.inr hC)
      simpa using! this
    refine tendsto_of_tendsto_of_tendsto_of_le_of_le tendsto_const_nhds hb (fun _ => zero_le) fun p => ?_
    have hd : ContDiff ℝ 1 fun x => φ p.1 x - φ p.2 x := ((hφ p.1).1.sub (hφ p.2).1).of_le (by simp)
    have h1 := hP _ hd
    have h2 : (fun x => (φ p.1 x - φ p.2 x) - avg (fun x => φ p.1 x - φ p.2 x)) = u p.1 - u p.2 := by
      have : avg (fun x => φ p.1 x - φ p.2 x) = avg (φ p.1) - avg (φ p.2) :=
        integral_sub (avg_int (hφ p.1).1.continuous) (avg_int (hφ p.2).1.continuous)
      ext x; rw [this]; simp only [u, Pi.sub_apply]; ring
    rw [h2] at h1
    refine h1.trans (mul_le_mul_right ?_ _)
    have h3 : eLpNorm (fun x => fderiv ℝ (fun x => φ p.1 x - φ p.2 x) x) 2 μ =
        eLpNorm (gradient (φ p.1) - gradient (φ p.2)) 2 μ := by
      apply eLpNorm_congr_norm_ae
      refine Eventually.of_forall fun x => ?_
      have : fderiv ℝ (fun x => φ p.1 x - φ p.2 x) x = fderiv ℝ (φ p.1) x - fderiv ℝ (φ p.2) x :=
        fderiv_fun_sub ((hφ p.1).1.differentiable (by simp) x) ((hφ p.2).1.differentiable (by simp) x)
      rw [this, Pi.sub_apply, gradient, gradient, ← map_sub, LinearIsometryEquiv.norm_map]
    rw [h3, show gradient (φ p.1) - gradient (φ p.2) = (gradient (φ p.1) - q) - (gradient (φ p.2) - q) by abel]
    exact eLpNorm_sub_le ((hgc _).aestronglyMeasurable.sub hq.restrict)
      ((hgc _).aestronglyMeasurable.sub hq.restrict) (by norm_num)
  have hc (k : ℕ) : Tendsto (fun p : ℕ × ℕ => eLpNorm (u p.1 - u p.2) 2 (volume.restrict (ball (0:Space) k)))
      atTop (𝓝 0) :=
    tendsto_of_tendsto_of_tendsto_of_le_of_le tendsto_const_nhds (hc1 k) (fun _ => zero_le) fun p =>
      eLpNorm_mono_measure _ (Measure.restrict_mono (ball_subset_ball (by linarith)) le_rfl)
  obtain ⟨v, hvm, hv⟩ := glue hu fun k => complete (fun n => hu n k) (hc k)
  refine ⟨v, hvm, hq, fun R => ?_, hq2, fun ψ hψ e => ?_⟩
  · obtain ⟨k, hk⟩ := exists_nat_ge R
    exact IntegrableOn.mono_set ((memLp_two_iff_integrable_sq (hv k).1.1).1 (hv k).1) (ball_subset_ball hk)
  obtain ⟨R, hR⟩ := hψ.2.isBounded.subset_ball (0:Space)
  obtain ⟨k, hk⟩ := exists_nat_ge R
  have hsub : tsupport ψ ⊆ ball (0:Space) k := hR.trans (ball_subset_ball hk)
  have hψ0 (x : Space) (hx : x ∉ ball (0:Space) k) : ψ x = 0 := image_eq_zero_of_notMem_tsupport fun h => hx (hsub h)
  have hψ1 (x : Space) (hx : x ∉ ball (0:Space) k) : inner ℝ (gradient ψ x) e = 0 := by
    rw [grad_inner, image_eq_zero_of_notMem_tsupport (f := fderiv ℝ ψ) fun h => hx (hsub (tsupport_fderiv_subset ℝ h))]
    rfl
  have hψc : Continuous fun x => inner ℝ (gradient ψ x) e :=
    (Astra63.Gap.grad_reg _ ⟨ψ, hψ.1, hψ.2, rfl⟩).1.inner continuous_const
  have l1 := pair (fun n => hu n k) (hv k).1 (memLp_ball hψc k) (hv k).2
  have l2 := pair (u := fun n x => inner ℝ (gradient (φ n) x) e) (w := fun x => inner ℝ (q x) e) (h := ψ)
    (fun n => memLp_ball ((hgc n).inner continuous_const) k) ((hqL k).inner_const e) (memLp_ball hψ.1.continuous k) (by
      have hb := ENNReal.Tendsto.const_mul (hL k) (Or.inr (ENNReal.ofReal_ne_top (r := ‖e‖)))
      rw [mul_zero] at hb
      refine tendsto_of_tendsto_of_tendsto_of_le_of_le tendsto_const_nhds hb (fun _ => zero_le) fun n => ?_
      refine eLpNorm_le_mul_eLpNorm_of_ae_le_mul (Eventually.of_forall fun x => ?_) _
      rw [Pi.sub_apply, ← inner_sub_left, mul_comm]
      exact norm_inner_le_norm _ _)
  have e1 (n : ℕ) : ∫ x in ball (0:Space) k, u n x * inner ℝ (gradient ψ x) e =
      - ∫ x in ball (0:Space) k, inner ℝ (gradient (φ n) x) e * ψ x := by
    rw [setIntegral_eq_integral_of_forall_compl_eq_zero fun x hx => by rw [hψ1 x hx, mul_zero],
      setIntegral_eq_integral_of_forall_compl_eq_zero fun x hx => by rw [hψ0 x hx, mul_zero]]
    exact parts (hφ n).1 hψ _ e
  simp_rw [e1] at l1
  have := tendsto_nhds_unique l1 l2.neg
  rw [setIntegral_eq_integral_of_forall_compl_eq_zero fun x hx => by rw [hψ1 x hx, mul_zero],
    setIntegral_eq_integral_of_forall_compl_eq_zero fun x hx => by rw [hψ0 x hx, mul_zero]] at this
  rw [this]
  simp_rw [mul_comm (ψ _)]

#print axioms hasPotential
end FEX1.B
