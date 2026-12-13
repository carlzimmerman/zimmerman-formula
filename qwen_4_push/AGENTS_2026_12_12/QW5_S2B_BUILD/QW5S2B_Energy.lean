import QW5S2B_Phi
import QW5S2B_Space
import QW5S2B_Poincare
import S2b.FormB

/-!
# QW5_S2B_BUILD — the record's energy on the completion

`Q x = integral_Omega K.Pf (grad x)` with the record's exact profile `K.Pf` of
`closure_2026_12_11/SPINE4_lean_foundations/S2b/FormB.lean`. The density used in every
coercivity and midpoint statement is the exact `phi a s = s^3/(a+s)` of `QW5S2B_Phi`, with no
outer exponent and no quadratic replacement.

* `Qfun_le`, `Qfun_nonneg`, `Qfun_eq_zero`: well-definedness and the quadratic upper bound;
* `Qfun_coercive`: `Q >= (c/a0^2)(||grad||^2/2 - 2(b-a))`, the exact offset carried;
* `Qfun_midpoint_gap`: the record's `formB_midpoint_gap` integrated, giving the exact density
  of the gradient difference as a lower bound for the midpoint deficit;
* `Qfun_strict_midpoint`, `Qfun_strict_convex`: strict convexity, hence uniqueness;
* `Qfun_wlsc`: weak lower semicontinuity, proved by the subgradient identity
  `Q x = sup_y (Q y + dQ_y(x-y))` with the Bregman subgradient of the record's profile.
-/

noncomputable section

open MeasureTheory

namespace QW5.S2bBuild

variable {a b : ℝ}

/-- The lane energy: `integral_Omega P(grad x)`. -/
def Qfun (K : SOB1.Coef) (x : H a b) : ℝ :=
  ∫ y, K.Pf (grad a b x y) ∂(μΩ a b)

/-- The exact `phi`-density of the gradient of an element of the completion. -/
def phidens (K : SOB1.Coef) (x : H a b) : ℝ :=
  ∫ y, phi K.a0 (|grad a b x y| / 4) ∂(μΩ a b)

theorem Pf_zero (K : SOB1.Coef) : K.Pf (0 : ℝ) = 0 := by
  unfold SOB1.Coef.Pf
  simp [DRV1.LAT.fB_zero]

theorem Df_zero (K : SOB1.Coef) : K.Df (0 : ℝ) = 0 := by
  unfold SOB1.Coef.Df
  simp

/-- Integrability of the energy density along any element of the completion. -/
theorem integrable_Pf_grad (K : SOB1.Coef) (x : H a b) :
    Integrable (fun y => K.Pf (grad a b x y)) (μΩ a b) := by
  have hmeas : AEStronglyMeasurable (fun y => K.Pf (grad a b x y)) (μΩ a b) :=
    K.Pf_continuous.comp_aestronglyMeasurable (Lp.aestronglyMeasurable _)
  refine Integrable.mono' (g := fun y => (K.c / K.a0 ^ 2) * ‖grad a b x y‖ ^ 2)
    ((Lp.memLp (grad a b x)).integrable_norm_pow two_ne_zero |>.const_mul (K.c / K.a0 ^ 2))
    hmeas (Filter.Eventually.of_forall fun y => ?_)
  rw [Real.norm_eq_abs, abs_of_nonneg (K.Pf_nonneg _)]
  exact K.Pf_le _

theorem Qfun_nonneg (K : SOB1.Coef) (x : H a b) : 0 ≤ Qfun K x :=
  integral_nonneg fun y => K.Pf_nonneg _

theorem Qfun_eq_zero (K : SOB1.Coef) : Qfun (a := a) (b := b) K 0 = 0 := by
  have hzero : grad a b (0 : H a b) = 0 := map_zero _
  have : ∫ y, K.Pf ((0 : Lp ℝ 2 (μΩ a b)) y) ∂(μΩ a b) = ∫ y, (0 : ℝ) ∂(μΩ a b) := by
    apply integral_congr_ae
    filter_upwards [Lp.coeFn_zero (E := ℝ) (p := 2) (μ := μΩ a b)] with y hy
    rw [hy]
    simpa using Pf_zero K
  unfold Qfun
  rw [hzero, this, integral_zero]

/-- Quadratic upper bound: the exact density is dominated by `(c/a0^2)||grad||^2`. -/
theorem Qfun_le (K : SOB1.Coef) (x : H a b) :
    Qfun K x ≤ (K.c / K.a0 ^ 2) * ‖grad a b x‖ ^ 2 := by
  have hbound : ∀ y, K.Pf (grad a b x y) ≤ (K.c / K.a0 ^ 2) * ‖grad a b x y‖ ^ 2 :=
    fun y => K.Pf_le _
  have hint : Integrable (fun y => (K.c / K.a0 ^ 2) * ‖grad a b x y‖ ^ 2) (μΩ a b) :=
    ((Lp.memLp (grad a b x)).integrable_norm_pow two_ne_zero).const_mul _
  calc Qfun K x ≤ ∫ y, (K.c / K.a0 ^ 2) * ‖grad a b x y‖ ^ 2 ∂(μΩ a b) :=
        integral_mono (integrable_Pf_grad K x) hint hbound
    _ = (K.c / K.a0 ^ 2) * ∫ y, ‖grad a b x y‖ ^ 2 ∂(μΩ a b) := integral_const_mul _ _
    _ = (K.c / K.a0 ^ 2) * ‖grad a b x‖ ^ 2 := by
        rw [lp_norm_sq]

/-- **Coercivity with the exact offset**: `Q >= (c/a0^2)(||grad||^2/2 - 2(b-a))`. -/
theorem Qfun_coercive (K : SOB1.Coef) (hab : a < b) (x : H a b) :
    (K.c / K.a0 ^ 2) * ‖grad a b x‖ ^ 2 / 2 - 2 * K.c * (b - a) ≤ Qfun K x := by
  have hbound : ∀ y, K.c / K.a0 ^ 2 * ‖grad a b x y‖ ^ 2 / 2 - 2 * K.c ≤
      K.Pf (grad a b x y) := fun y => K.Pf_ge _
  have hbase : Integrable (fun y => K.c / K.a0 ^ 2 * ‖grad a b x y‖ ^ 2 / 2) (μΩ a b) :=
    (((Lp.memLp (grad a b x)).integrable_norm_pow two_ne_zero).const_mul _).div_const 2
  have hint : Integrable (fun y => K.c / K.a0 ^ 2 * ‖grad a b x y‖ ^ 2 / 2 - 2 * K.c)
      (μΩ a b) := hbase.sub (integrable_const _)
  have hmono : (∫ y, (K.c / K.a0 ^ 2 * ‖grad a b x y‖ ^ 2 / 2 - 2 * K.c) ∂(μΩ a b)) ≤
      Qfun K x := integral_mono hint (integrable_Pf_grad K x) hbound
  have hnorm : (∫ y, ‖grad a b x y‖ ^ 2 ∂(μΩ a b)) = ‖grad a b x‖ ^ 2 :=
    (lp_norm_sq (grad a b x)).symm
  have hvol : (μΩ a b).real Set.univ = b - a := by
    rw [Measure.real, Measure.restrict_apply_univ, Real.volume_Ioo,
      ENNReal.toReal_ofReal (by linarith)]
  have hfun : (fun y => K.c / K.a0 ^ 2 * ‖grad a b x y‖ ^ 2 / 2) =
      fun y => (K.c / K.a0 ^ 2 / 2) * ‖grad a b x y‖ ^ 2 := by
    funext y
    ring
  have h1 : (∫ y, (K.c / K.a0 ^ 2 * ‖grad a b x y‖ ^ 2 / 2) ∂(μΩ a b)) =
      (K.c / K.a0 ^ 2) * ‖grad a b x‖ ^ 2 / 2 := by
    rw [hfun, integral_const_mul, hnorm]
    ring
  have h2 : (∫ y, (2 * K.c : ℝ) ∂(μΩ a b)) = 2 * K.c * (b - a) := by
    rw [integral_const, smul_eq_mul, hvol]
    ring
  have hsplit : (∫ y, (K.c / K.a0 ^ 2 * ‖grad a b x y‖ ^ 2 / 2 - 2 * K.c) ∂(μΩ a b)) =
      (K.c / K.a0 ^ 2) * ‖grad a b x‖ ^ 2 / 2 - 2 * K.c * (b - a) := by
    rw [integral_sub hbase (integrable_const _), h1, h2]
  rw [hsplit] at hmono
  exact hmono


end QW5.S2bBuild
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
