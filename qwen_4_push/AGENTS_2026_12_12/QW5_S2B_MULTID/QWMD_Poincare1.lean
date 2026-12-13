import QWMD_Poincare

/-!
# QW5_S2B_MULTID — `PoincareTest` for `d = 1` (`E = R`, `Omega = Ioo a b`), with the record constant

At `E = R` the lane's vector gradient is the record's `deriv` (`grd_eq_deriv`), and `Omega` is the
record's interval. The 1-D Poincare inequality of the record (`QW5S2B_Poincare`,
`QW5C_Poincare`) is re-derived here inside the multi-dimensional framework:

* `abs_le_integral_grd`: for a test function on `(a,b)`, `|u x| <= integral |u'|` at every `x`
  (fundamental theorem of calculus plus `u = 0` at the left endpoint);
* `cauchy_schwarz_interval`: `(integral |u'|)^2 <= (b-a) * integral |u'|^2` in `L^2`;
* `poincareTest_interval`: `PoincareTest (b-a)^2 (Ioo a b)` — `integral u^2 <= (b-a)^2 integral |u'|^2`.

This is the dimension class `d = 1` of the frozen question: with it, `GradInj`, `StrictConvexQ`,
`WeakSeqCompact` and `ExistsUniqueMin` all close unconditionally on the interval class.
-/

noncomputable section

open MeasureTheory
open scoped ContDiff ENNReal InnerProductSpace RealInnerProductSpace

namespace QW5.S2bMulti

variable {a b : ℝ}

/-- For a test function on `(a,b)`, `|u x| <= integral_Omega |u'|` for every `x` in `Omega`. -/
theorem abs_le_integral_grd (u : SmoothCC (Set.Ioo a b)) {x : ℝ} (hx : x ∈ Set.Ioo a b) :
    |u.1 x| ≤ ∫ t in Set.Ioo a b, |grd u.1 t| := by
  have hle : a ≤ x := le_of_lt hx.1
  have hderiv : ∀ t ∈ Set.uIcc a x, DifferentiableAt ℝ u.1 t := fun t _ =>
    u.differentiableAt t
  have hcont : Continuous (deriv u.1) := u.contDiff.continuous_deriv (by simp)
  have hint : IntervalIntegrable (deriv u.1) volume a x := hcont.intervalIntegrable _ _
  have hFTC : ∫ t in a..x, deriv u.1 t = u.1 x := by
    rw [intervalIntegral.integral_deriv_eq_sub hderiv hint]
    have hva : u.1 a = 0 :=
      image_eq_zero_of_notMem_tsupport (fun h => absurd (u.tsupport_subset h).1 (lt_irrefl a))
    rw [hva, sub_zero]
  have hstep1 : |u.1 x| = |∫ t in Set.Ioo a x, deriv u.1 t| := by
    rw [← hFTC, intervalIntegral.integral_of_le hle, integral_Ioc_eq_integral_Ioo]
  have hstep2 : |∫ t in Set.Ioo a x, deriv u.1 t| ≤ ∫ t in Set.Ioo a x, |deriv u.1 t| :=
    abs_integral_le_integral_abs
  have hstep3 : (∫ t in Set.Ioo a x, |deriv u.1 t|) ≤ ∫ t in Set.Ioo a b, |grd u.1 t| := by
    rw [show (∫ t in Set.Ioo a b, |grd u.1 t|) = ∫ t in Set.Ioo a b, |deriv u.1 t| from by
      simp only [grd_eq_deriv]]
    refine setIntegral_mono_set ?_ (Filter.Eventually.of_forall fun t => abs_nonneg _) ?_
    · exact (hcont.abs.integrable_of_hasCompactSupport
        (u.hasCompactSupport.deriv.comp_left (g := fun x : ℝ => |x|) (by simp))).mono_measure
        Measure.restrict_le_self
    · exact Filter.Eventually.of_forall (fun t ht => ⟨ht.1, lt_trans ht.2 hx.2⟩)
  calc |u.1 x| = |∫ t in Set.Ioo a x, deriv u.1 t| := hstep1
    _ ≤ ∫ t in Set.Ioo a x, |deriv u.1 t| := hstep2
    _ ≤ ∫ t in Set.Ioo a b, |grd u.1 t| := hstep3

/-- `(a,b)` carries a finite measure. -/
instance isFiniteMeasure_μΩ_interval (a b : ℝ) : IsFiniteMeasure (μΩ (Set.Ioo a b) : Measure ℝ) := by
  constructor
  rw [Measure.restrict_apply_univ, Real.volume_Ioo]
  exact ENNReal.ofReal_lt_top

/-- Cauchy-Schwarz in `L^2` on the interval, in the one form the 1-D Poincare step needs. -/
theorem cauchy_schwarz_interval (u : SmoothCC (Set.Ioo a b)) (hab : a < b) :
    (∫ t in Set.Ioo a b, |grd u.1 t|) ^ 2 ≤
      (b - a) * ∫ t in Set.Ioo a b, |grd u.1 t| ^ 2 := by
  have hvol : (μΩ (Set.Ioo a b) : Measure ℝ).real Set.univ = b - a := by
    rw [Measure.real, Measure.restrict_apply_univ, Real.volume_Ioo,
      ENNReal.toReal_ofReal (by linarith)]
  have hF : MemLp (fun _ : ℝ => (1 : ℝ)) 2 (μΩ (Set.Ioo a b) : Measure ℝ) := memLp_const 1
  have hG : MemLp (fun t => |grd u.1 t|) 2 (μΩ (Set.Ioo a b) : Measure ℝ) :=
    u.memLp_grd.abs
  set F : Lp ℝ 2 (μΩ (Set.Ioo a b) : Measure ℝ) := hF.toLp (fun _ : ℝ => (1 : ℝ)) with hFdef
  set G : Lp ℝ 2 (μΩ (Set.Ioo a b) : Measure ℝ) := hG.toLp (fun t => |grd u.1 t|) with hGdef
  have hFcoe : (F : ℝ → ℝ) =ᵐ[(μΩ (Set.Ioo a b) : Measure ℝ)] fun _ => (1 : ℝ) := by
    rw [hFdef]; exact MemLp.coeFn_toLp hF
  have hGcoe : (G : ℝ → ℝ) =ᵐ[(μΩ (Set.Ioo a b) : Measure ℝ)] fun t => |grd u.1 t| := by
    rw [hGdef]; exact MemLp.coeFn_toLp hG
  have hinner : inner ℝ F G = ∫ t in Set.Ioo a b, |grd u.1 t| := by
    rw [L2.inner_def]
    refine integral_congr_ae ?_
    filter_upwards [hFcoe, hGcoe] with t h1 h2
    rw [Real.inner_apply, h1, h2, one_mul]
  have hnormF : ‖F‖ ^ 2 = b - a := by
    have hcongr : ∀ᵐ t ∂(μΩ (Set.Ioo a b) : Measure ℝ), ‖F t‖ ^ 2 = (1 : ℝ) := by
      filter_upwards [hFcoe] with t h1
      rw [h1]
      simp
    calc ‖F‖ ^ 2 = ∫ t, ‖F t‖ ^ 2 ∂(μΩ (Set.Ioo a b) : Measure ℝ) := lp_norm_sq F
      _ = ∫ t, (1 : ℝ) ∂(μΩ (Set.Ioo a b) : Measure ℝ) := integral_congr_ae hcongr
      _ = b - a := by rw [integral_const, hvol, smul_eq_mul, mul_one]
  have hnormG : ‖G‖ ^ 2 = ∫ t in Set.Ioo a b, |grd u.1 t| ^ 2 := by
    have hcongr : ∀ᵐ t ∂(μΩ (Set.Ioo a b) : Measure ℝ), ‖G t‖ ^ 2 = |grd u.1 t| ^ 2 := by
      filter_upwards [hGcoe] with t h1
      rw [h1, Real.norm_eq_abs, sq_abs]
    calc ‖G‖ ^ 2 = ∫ t, ‖G t‖ ^ 2 ∂(μΩ (Set.Ioo a b) : Measure ℝ) := lp_norm_sq G
      _ = ∫ t, |grd u.1 t| ^ 2 ∂(μΩ (Set.Ioo a b) : Measure ℝ) := integral_congr_ae hcongr
  have hCS := abs_real_inner_le_norm F G
  have hsq : (inner ℝ F G) ^ 2 ≤ (‖F‖ * ‖G‖) ^ 2 := by
    rw [← sq_abs (inner ℝ F G)]
    exact pow_le_pow_left₀ (abs_nonneg _) hCS 2
  have hmul : (‖F‖ * ‖G‖) ^ 2 = ‖F‖ ^ 2 * ‖G‖ ^ 2 := by ring
  have hI0 : 0 ≤ ∫ t in Set.Ioo a b, |grd u.1 t| := integral_nonneg fun t => abs_nonneg _
  nlinarith [hsq, hmul, hinner, hnormF, hnormG, hI0]

/-- **`PoincareTest` for `d = 1`**, with the record's exact constant `(b-a)^2`. -/
theorem poincareTest_interval (a b : ℝ) :
    PoincareTest (E := ℝ) ((b - a) ^ 2) (Set.Ioo a b) := by
  intro u
  by_cases hab : a < b
  · have hvol : (μΩ (Set.Ioo a b) : Measure ℝ).real Set.univ = b - a := by
      rw [Measure.real, Measure.restrict_apply_univ, Real.volume_Ioo,
        ENNReal.toReal_ofReal (by linarith)]
    set I : ℝ := ∫ t in Set.Ioo a b, |grd u.1 t| with hI
    have hI0 : 0 ≤ I := integral_nonneg fun t => abs_nonneg _
    have hpt : ∀ᵐ x ∂(μΩ (Set.Ioo a b) : Measure ℝ), u.1 x ^ 2 ≤ I ^ 2 := by
      filter_upwards [ae_restrict_mem measurableSet_Ioo] with x hx
      have h := abs_le_integral_grd u hx
      rw [show u.1 x ^ 2 = |u.1 x| ^ 2 by rw [sq_abs]]
      exact pow_le_pow_left₀ (abs_nonneg _) h 2
    have hu2 : Integrable (fun x => u.1 x ^ 2) (μΩ (Set.Ioo a b) : Measure ℝ) := by
      simpa only [Real.norm_eq_abs, sq_abs] using u.memLp.integrable_norm_pow two_ne_zero
    have hstep2 : ∫ x, u.1 x ^ 2 ∂(μΩ (Set.Ioo a b) : Measure ℝ) ≤
        ∫ x, I ^ 2 ∂(μΩ (Set.Ioo a b) : Measure ℝ) :=
      integral_mono_ae hu2 (integrable_const _) hpt
    have hconst : ∫ x, I ^ 2 ∂(μΩ (Set.Ioo a b) : Measure ℝ) = I ^ 2 * (b - a) := by
      rw [integral_const, hvol, smul_eq_mul]
      ring
    have hCS : I ^ 2 ≤ (b - a) * ∫ t, |grd u.1 t| ^ 2 ∂(μΩ (Set.Ioo a b) : Measure ℝ) :=
      cauchy_schwarz_interval u hab
    have hsq : ∫ t, |grd u.1 t| ^ 2 ∂(μΩ (Set.Ioo a b) : Measure ℝ) =
        ∫ t, ‖grd u.1 t‖ ^ 2 ∂(μΩ (Set.Ioo a b) : Measure ℝ) :=
      integral_congr_ae (Filter.Eventually.of_forall fun t => by
        simp only [Real.norm_eq_abs, sq_abs])
    have hba : 0 ≤ b - a := by linarith
    have hstep3 : I ^ 2 * (b - a) ≤
        (b - a) ^ 2 * ∫ t, ‖grd u.1 t‖ ^ 2 ∂(μΩ (Set.Ioo a b) : Measure ℝ) := by
      calc I ^ 2 * (b - a)
          ≤ ((b - a) * ∫ t, |grd u.1 t| ^ 2 ∂(μΩ (Set.Ioo a b) : Measure ℝ)) * (b - a) :=
            mul_le_mul_of_nonneg_right hCS hba
        _ = (b - a) ^ 2 * ∫ t, ‖grd u.1 t‖ ^ 2 ∂(μΩ (Set.Ioo a b) : Measure ℝ) := by
            rw [hsq]; ring
    linarith [hstep2, hconst]
  · have hempty : Set.Ioo a b = ∅ := Set.Ioo_eq_empty hab
    have hzero : (μΩ (Set.Ioo a b) : Measure ℝ) = 0 := by
      rw [μΩ, hempty, Measure.restrict_empty]
    rw [hzero]
    simp

/-- The Poincare constant of the interval class is non-negative. -/
theorem poincareConst_interval_nonneg (a b : ℝ) : (0 : ℝ) ≤ (b - a) ^ 2 := sq_nonneg _

end QW5.S2bMulti
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
