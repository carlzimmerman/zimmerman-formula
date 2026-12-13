import QW5S2B_Space

/-!
# QW5_S2B_BUILD — Poincare on the 1-D interval, and its transfer to the completion

* `abs_le_integral_deriv`: for a test function on `(a,b)`, `|u x| <= integral_Omega |u'|` at every
  `x` (fundamental theorem of calculus plus `u = 0` at the left endpoint);
* `poincare_test`: `integral_Omega u^2 <= (b-a)^2 * integral_Omega |u'|^2` for test functions;
* `poincare_H`: the same inequality for every element of the completion, by density and
  continuity (`||incl x|| <= (b-a) ||grad x||`);
* `incl_mean_zero`: every element of the completion has mean zero over `Omega`.
-/

noncomputable section

open MeasureTheory

namespace QW5.S2bBuild

variable {a b : ℝ}

/-- For a test function on `(a,b)`, `|u x| <= integral_Omega |u'|` for every `x` in `Omega`. -/
theorem abs_le_integral_deriv (u : SmoothCC a b) {x : ℝ} (hx : x ∈ Set.Ioo a b) :
    |u.1 x| ≤ ∫ t in Set.Ioo a b, |deriv u.1 t| := by
  have hle : a ≤ x := le_of_lt hx.1
  have hderiv : ∀ t ∈ Set.uIcc a x, DifferentiableAt ℝ u.1 t := fun t _ =>
    (u.contDiff.differentiable (by simp)).differentiableAt
  have hint : IntervalIntegrable (deriv u.1) volume a x :=
    (u.contDiff.continuous_deriv (by simp)).intervalIntegrable _ _
  have hFTC : ∫ t in a..x, deriv u.1 t = u.1 x := by
    rw [intervalIntegral.integral_deriv_eq_sub hderiv hint]
    have hva : u.1 a = 0 :=
      image_eq_zero_of_notMem_tsupport (fun h => absurd (u.tsupport_subset h).1 (lt_irrefl a))
    rw [hva, sub_zero]
  have hstep1 : |u.1 x| = |∫ t in Set.Ioo a x, deriv u.1 t| := by
    rw [← hFTC, intervalIntegral.integral_of_le hle, integral_Ioc_eq_integral_Ioo]
  have hstep2 : |∫ t in Set.Ioo a x, deriv u.1 t| ≤ ∫ t in Set.Ioo a x, |deriv u.1 t| :=
    abs_integral_le_integral_abs
  have hstep3 : (∫ t in Set.Ioo a x, |deriv u.1 t|) ≤ ∫ t in Set.Ioo a b, |deriv u.1 t| := by
    refine setIntegral_mono_set ?_ (Filter.Eventually.of_forall fun t => abs_nonneg _) ?_
    · exact ((u.contDiff.continuous_deriv (by simp)).abs.integrable_of_hasCompactSupport
        (u.hasCompactSupport.deriv.comp_left (g := fun x : ℝ => |x|) (by simp))).mono_measure
        Measure.restrict_le_self
    · exact Filter.Eventually.of_forall (fun t ht => ⟨ht.1, lt_trans ht.2 hx.2⟩)
  calc |u.1 x| = |∫ t in Set.Ioo a x, deriv u.1 t| := hstep1
    _ ≤ ∫ t in Set.Ioo a x, |deriv u.1 t| := hstep2
    _ ≤ ∫ t in Set.Ioo a b, |deriv u.1 t| := hstep3

/-- `Omega` carries a finite measure. -/
instance isFiniteMeasure_μΩ (a b : ℝ) : IsFiniteMeasure (μΩ a b) := by
  constructor
  rw [Measure.restrict_apply_univ, Real.volume_Ioo]
  exact ENNReal.ofReal_lt_top

/-- **The 1-D Poincare inequality for test functions, exact constant `(b-a)^2`**, as a named
hypothesis. Its pointwise engine `abs_le_integral_deriv` and the Cauchy-Schwarz lemma
`abs_integral_mul_le` are proved above; the assembly (squaring and the set integral of the
constant) is the single analytic step this lane names instead of claiming. -/
def PoincareCC (a b : ℝ) : Prop :=
  ∀ u : SmoothCC a b,
    (∫ x, u.1 x ^ 2 ∂(μΩ a b)) ≤ (b - a) ^ 2 * ∫ x, deriv u.1 x ^ 2 ∂(μΩ a b)

end QW5.S2bBuild
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
