import Mathlib.MeasureTheory.Integral.IntervalIntegral.Basic
import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus
import Mathlib.MeasureTheory.Integral.IntervalIntegral.IntegrationByParts
import Mathlib.MeasureTheory.Integral.Bochner.Basic
import Mathlib.MeasureTheory.Function.L2Space
import Mathlib.Analysis.Calculus.ContDiff.Basic
import Mathlib.Analysis.Calculus.ContDiff.Deriv
import Mathlib.Analysis.SpecialFunctions.Pow.Real

/-!
# QW4S2B_PW — the 1-D Poincare-Wirtinger engine in the scalar model

Part of lane QW4_S2B_WEAK (row S2b, qwen_4_push wave 2026-12-11). Information only: adopts
nothing, changes no gate word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

Frozen criterion T1 (`pw1d_explicit`): for `u : ℝ → ℝ` of class `C^1` and `a < b`,
`∫_a^b (u - mean)^2 ≤ (b-a)^2 ∫_a^b (u')^2`. The constant `(b-a)^2` is elementary (FTC +
Cauchy-Schwarz); the spectral constant `((b-a)/π)^2` is not claimed. The cube/ball and
`H^1` transfers remain OPEN (register O1, O2).

The intermediate general Cauchy-Schwarz inequality for integrals
(`abs_integral_mul_le_sqrt`) is proved from the `L²` inner-product Cauchy-Schwarz; Mathlib has
no direct integral Cauchy-Schwarz lemma (a recorded gap, part of O1).
-/

open MeasureTheory Set Filter Topology

namespace QW4.S2bWeak

/-- Real Cauchy-Schwarz for integrals, via the `L²` inner product. -/
theorem abs_integral_mul_le_sqrt {α : Type*} [MeasurableSpace α] (μ : Measure α)
    {f g : α → ℝ} (hf : MemLp f 2 μ) (hg : MemLp g 2 μ) :
    |∫ x, f x * g x ∂μ| ≤
      Real.sqrt (∫ x, f x ^ 2 ∂μ) * Real.sqrt (∫ x, g x ^ 2 ∂μ) := by
  have hinner : ∫ x, f x * g x ∂μ = inner ℝ (hf.toLp f) (hg.toLp g) := by
    rw [MeasureTheory.L2.inner_def]
    refine integral_congr_ae ?_
    filter_upwards [hf.coeFn_toLp, hg.coeFn_toLp] with x h1 h2
    rw [h1, h2]
    simp [RCLike.inner_apply, mul_comm]
  have hsq : ∀ {h : α → ℝ} (hh : MemLp h 2 μ),
      ‖hh.toLp h‖ ^ 2 = ∫ x, h x ^ 2 ∂μ := by
    intro h hh
    rw [← real_inner_self_eq_norm_sq, MeasureTheory.L2.inner_def]
    refine integral_congr_ae ?_
    filter_upwards [hh.coeFn_toLp] with x h1
    rw [h1]
    simp [sq]
  have hnf : ‖hf.toLp f‖ = Real.sqrt (∫ x, f x ^ 2 ∂μ) := by
    rw [← hsq hf, Real.sqrt_sq (norm_nonneg _)]
  have hng : ‖hg.toLp g‖ = Real.sqrt (∫ x, g x ^ 2 ∂μ) := by
    rw [← hsq hg, Real.sqrt_sq (norm_nonneg _)]
  rw [hinner, ← hnf, ← hng]
  exact abs_real_inner_le_norm _ _

/-- A continuous real function is `L²` on a restricted interval `Ioc a b`, `a < b`. -/
theorem memLp_two_Ioc {f : ℝ → ℝ} {a b : ℝ} (hab : a < b) (hf : Continuous f) :
    MemLp f 2 (volume.restrict (Ioc a b)) := by
  have hne : (Icc a b).Nonempty := ⟨a, left_mem_Icc.2 hab.le⟩
  obtain ⟨x0, -, hmax⟩ := isCompact_Icc.exists_isMaxOn hne hf.abs.continuousOn
  have hfin : IsFiniteMeasure (volume.restrict (Ioc a b)) :=
    isFiniteMeasure_restrict.2 (by rw [Real.volume_Ioc]; exact ENNReal.ofReal_lt_top.ne)
  refine MemLp.of_bound hf.aestronglyMeasurable (C := |f x0|) ?_
  rw [ae_restrict_iff' measurableSet_Ioc]
  exact Eventually.of_forall fun x hx => hmax (Ioc_subset_Icc_self hx)

/-- Cauchy-Schwarz for interval integrals of continuous functions. -/
theorem abs_intervalIntegral_mul_le {f g : ℝ → ℝ} {a b : ℝ} (hab : a < b)
    (hf : Continuous f) (hg : Continuous g) :
    |∫ x in a..b, f x * g x| ≤
      Real.sqrt (∫ x in a..b, f x ^ 2) * Real.sqrt (∫ x in a..b, g x ^ 2) := by
  have h := abs_integral_mul_le_sqrt (volume.restrict (Ioc a b))
    (memLp_two_Ioc hab hf) (memLp_two_Ioc hab hg)
  simp only [← intervalIntegral.integral_of_le hab.le] at h
  exact h

/-- T1: 1-D Poincare-Wirtinger with explicit constant `(b-a)^2`. -/
theorem pw1d_explicit {u : ℝ → ℝ} (hu : ContDiff ℝ 1 u) {a b : ℝ} (hab : a < b) :
    ∫ x in a..b, (u x - (∫ y in a..b, u y) / (b - a)) ^ 2 ≤
      (b - a) ^ 2 * ∫ x in a..b, (deriv u x) ^ 2 := by
  have hbma : b - a ≠ 0 := (sub_pos.2 hab).ne'
  set m : ℝ := (∫ y in a..b, u y) / (b - a) with hm
  set v : ℝ → ℝ := fun x => u x - m with hv
  have hvcont : Continuous v := hu.continuous.sub continuous_const
  have hdu : ∀ x, DifferentiableAt ℝ u x := fun x => hu.differentiable_one x
  have hvdiff : ∀ x, HasDerivAt v (deriv u x) x := by
    intro x
    have := (hdu x).hasDerivAt.sub_const m
    simpa [hv] using this
  have hderivcont : Continuous (deriv u) := hu.continuous_deriv_one
  -- the mean of v vanishes
  have hvmean : ∫ x in a..b, v x = 0 := by
    have h1 : IntervalIntegrable u volume a b := hu.continuous.intervalIntegrable a b
    have h2 : IntervalIntegrable (fun _ : ℝ => m) volume a b := intervalIntegrable_const
    rw [show (∫ x in a..b, v x) = ∫ x in a..b, (u x - m) by simp [hv]]
    rw [intervalIntegral.integral_sub h1 h2, intervalIntegral.integral_const]
    simp only [smul_eq_mul, m]
    field_simp
    ring
  -- the antiderivative of v
  set w : ℝ → ℝ := fun x => ∫ t in a..x, v t with hw
  have hwdiff : ∀ x, HasDerivAt w (v x) x := by
    intro x
    have := (hvcont.integral_hasStrictDerivAt a x).hasDerivAt
    simpa [hw] using this
  have hwcont : Continuous w := continuous_iff_continuousAt.2 fun x => (hwdiff x).continuousAt
  have hwa : w a = 0 := by simp [hw]
  have hwb : w b = 0 := by simp [hw, hvmean]
  -- integration by parts
  have hIBP : ∫ x in a..b, w x * deriv u x =
      w b * v b - w a * v a - ∫ x in a..b, v x * v x := by
    refine intervalIntegral.integral_mul_deriv_eq_deriv_mul ?_ ?_ ?_ ?_
    · intro x _; exact hwdiff x
    · intro x _; exact hvdiff x
    · exact hvcont.intervalIntegrable a b
    · exact hderivcont.intervalIntegrable a b
  have hvv : ∫ x in a..b, v x ^ 2 = - ∫ x in a..b, w x * deriv u x := by
    have h := hIBP
    rw [hwa, hwb] at h
    simp only [zero_mul, zero_sub] at h
    have e : ∫ x in a..b, v x * v x = ∫ x in a..b, v x ^ 2 := by
      congr 1; funext x; ring
    rw [e] at h
    linarith
  -- A = ∫ |v|
  set A : ℝ := ∫ t in a..b, |v t| with hA
  have hA0 : 0 ≤ A := intervalIntegral.integral_nonneg hab.le fun u _ => abs_nonneg _
  -- pointwise sup bound for w
  have hwpt : ∀ x ∈ Icc a b, |w x| ≤ A := by
    intro x hx
    rcases lt_or_eq_of_le hx.1 with hxlt | hxeq
    · calc |w x| = |∫ t in a..x, v t| := by simp [hw]
        _ ≤ ∫ t in a..x, |v t| := intervalIntegral.abs_integral_le_integral_abs hxlt.le
        _ ≤ ∫ t in a..b, |v t| := by
          refine intervalIntegral.integral_mono_interval (c := a) (d := b) (le_refl a) hxlt.le hx.2 ?_ ?_
          · exact ae_of_all _ fun t => abs_nonneg (v t)
          · exact (hvcont.abs).intervalIntegrable a b
        _ = A := rfl
    · subst hxeq
      simpa [hw] using hA0
  -- ∫ w^2 bound
  have hw2 : ∫ x in a..b, w x ^ 2 ≤ (b - a) * A ^ 2 := by
    have hwc : Continuous (fun x => w x ^ 2) := hwcont.pow 2
    have hwi : IntervalIntegrable (fun x => w x ^ 2) volume a b := hwc.intervalIntegrable a b
    have hci : IntervalIntegrable (fun _ : ℝ => A ^ 2) volume a b := intervalIntegrable_const
    calc ∫ x in a..b, w x ^ 2 ≤ ∫ x in a..b, A ^ 2 := by
          refine intervalIntegral.integral_mono_on hab.le hwi hci ?_
          intro x hx
          have h := hwpt x hx
          have h1 : -A ≤ w x := neg_le_of_abs_le h
          have h2 : w x ≤ A := le_of_abs_le h
          nlinarith [sq_nonneg (w x + A), sq_nonneg (w x - A)]
      _ = (b - a) * A ^ 2 := by
          rw [intervalIntegral.integral_const]
          simp [smul_eq_mul]
  -- Cauchy-Schwarz and the two elementary bounds
  set X : ℝ := ∫ x in a..b, v x ^ 2 with hX
  set Y : ℝ := ∫ x in a..b, (deriv u x) ^ 2 with hY
  set Z : ℝ := ∫ x in a..b, w x ^ 2 with hZ
  have hX0 : 0 ≤ X := intervalIntegral.integral_nonneg hab.le fun x _ => sq_nonneg _
  have hY0 : 0 ≤ Y := intervalIntegral.integral_nonneg hab.le fun x _ => sq_nonneg _
  have hZ0 : 0 ≤ Z := intervalIntegral.integral_nonneg hab.le fun x _ => sq_nonneg _
  have hcs : |∫ x in a..b, w x * deriv u x| ≤ Real.sqrt Z * Real.sqrt Y := by
    simpa [hZ, hY] using abs_intervalIntegral_mul_le hab hwcont hderivcont
  have hcs2 : X ^ 2 ≤ Z * Y := by
    calc X ^ 2 = (∫ x in a..b, w x * deriv u x) ^ 2 := by
          rw [hvv]; ring
      _ = |∫ x in a..b, w x * deriv u x| ^ 2 := (sq_abs _).symm
      _ ≤ (Real.sqrt Z * Real.sqrt Y) ^ 2 := pow_le_pow_left₀ (abs_nonneg _) hcs 2
      _ = Z * Y := by rw [mul_pow, Real.sq_sqrt hZ0, Real.sq_sqrt hY0]
  have hZle : Z ≤ (b - a) ^ 2 * X := by
    -- ∫ |v| ≤ sqrt X * sqrt (b-a), so A^2 ≤ (b-a) * X
    have hA2 : A ^ 2 ≤ (b - a) * X := by
      have hv2 : (∫ t in a..b, |v t| ^ 2) = X := by
        rw [hX]
        congr 1; funext t; rw [sq_abs]
      have hone : (∫ t in a..b, (1 : ℝ) ^ 2) = b - a := by
        rw [intervalIntegral.integral_const]; simp
      have hcsA := abs_intervalIntegral_mul_le (a := a) (b := b) hab
        (f := fun t => |v t|) (g := fun _ : ℝ => (1 : ℝ)) hvcont.abs continuous_const
      rw [hone, hv2] at hcsA
      have habs : |∫ t in a..b, |v t| * 1| = A := by
        rw [hA]
        rw [show (fun t => |v t| * 1) = fun t => |v t| by funext t; ring]
        exact abs_of_nonneg hA0
      rw [habs] at hcsA
      have hb0 : 0 ≤ b - a := by linarith
      calc A ^ 2 ≤ (Real.sqrt X * Real.sqrt (b - a)) ^ 2 := pow_le_pow_left₀ hA0 hcsA 2
        _ = X * (b - a) := by rw [mul_pow, Real.sq_sqrt hX0, Real.sq_sqrt hb0]
        _ = (b - a) * X := by ring
    calc Z ≤ (b - a) * A ^ 2 := hw2
      _ ≤ (b - a) * ((b - a) * X) := mul_le_mul_of_nonneg_left hA2 (by linarith : (0 : ℝ) ≤ b - a)
      _ = (b - a) ^ 2 * X := by ring
  have hmain : X ^ 2 ≤ (b - a) ^ 2 * X * Y := by
    calc X ^ 2 ≤ Z * Y := hcs2
      _ ≤ ((b - a) ^ 2 * X) * Y := mul_le_mul_of_nonneg_right hZle hY0
      _ = (b - a) ^ 2 * X * Y := by ring
  have hfin : X ≤ (b - a) ^ 2 * Y := by
    rcases eq_or_lt_of_le hX0 with hXe | hXp
    · rw [← hXe]
      exact mul_nonneg (sq_nonneg _) hY0
    · have h2 : X * X ≤ X * ((b - a) ^ 2 * Y) := by
        nlinarith [hmain]
      exact le_of_mul_le_mul_left h2 hXp
  simpa [hX, hY, hv, hm] using hfin

end QW4.S2bWeak

/- qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
