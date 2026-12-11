import SOB1.Unique
import Mathlib.Analysis.Normed.Module.DoubleDual

/-!
# SOB1.Renorm — A7: existence for S2b on R^3 by the renormalised route; the finite-dimensional and 1-D steps

Criteria FROZEN_CRITERIA_A7.md (committed alone first). Inputs (Neon's proposal, DeepSeek SPINE3) read as data.

* `radial_identity` (R1): for A(p) = h(|p|) p on any real inner-product space, x = |a|, y = |a+b|:
  <A(a+b) - A(a), b> = (h x + h y)|b|^2/2 + (h y - h x)(y^2 - x^2)/2.
* `radial_lower` (R2): h >= 0 nondecreasing => <A(a+b) - A(a), b> >= (h x + h y)|b|^2/2.
* `neon_ineq`, `neon_tenth` (R3): (|a+b|(a+b) - |a|a).b >= (1/4)(|a|+|b|)|b|^2, hence Neon's 1/10.
* `deepMOND_strong`, `deepMOND_sharp` (R4): for 2|p|p the modulus is |b|^3, attained at a = -b/2.
* `formB_lower` (R5): <gB(a+b) - gB(a), b> >= (1/2) min((|a|+|b|)/(8 a0), 1/2) |b|^2.
* `formB_quadratic`, `formB_no_cubic` (R6): <gB b, b> <= |b|^2; no cubic lower bound at high gradient.
* `monopole_grad` (R7): |D Phi_0 x| = k|x|/(R0^2 + |x|^2) for Phi_0 = (k/2) log(R0^2 + |x|^2); 0 at the origin.
* `hardy_1d` (R8): v(0) = 0 => int_0^T v^2/(1+t)^2 <= 4 int_0^T v'^2.
* `sphere_gap` (R9): the S^2 eigenvalue step l(l+1) >= 2 for l >= 1 (the expansion itself is not in Mathlib).
* `coercive_integral` (R10): R5 integrated.
* `BrowderMinty`: a `Prop`, NOT an axiom, not used. Intended locator: Zeidler, Nonlinear Functional Analysis and its
  Applications II/B (1990), Theorem 26.A. UNREAD.
-/

open MeasureTheory Real Set Filter Topology

namespace SOB1.RN

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

/-- a radial flux -/
noncomputable def radF (h : ℝ → ℝ) (p : E) : E := h ‖p‖ • p

/-- R1 -/
theorem radial_identity (h : ℝ → ℝ) (a b : E) :
    inner ℝ (radF h (a + b) - radF h a) b =
      (h ‖a‖ + h ‖a + b‖) * ‖b‖ ^ 2 / 2 + (h ‖a + b‖ - h ‖a‖) * (‖a + b‖ ^ 2 - ‖a‖ ^ 2) / 2 := by
  have e1 := norm_add_sq_real a b
  simp only [radF, inner_sub_left, real_inner_smul_left, inner_add_left, real_inner_self_eq_norm_sq]
  rw [e1]; ring

/-- R2 -/
theorem radial_lower {h : ℝ → ℝ} (hm : MonotoneOn h (Ici 0)) (a b : E) :
    (h ‖a‖ + h ‖a + b‖) * ‖b‖ ^ 2 / 2 ≤ inner ℝ (radF h (a + b) - radF h a) b := by
  rw [radial_identity]
  have hx := norm_nonneg a
  have hy := norm_nonneg (a + b)
  have : 0 ≤ (h ‖a + b‖ - h ‖a‖) * (‖a + b‖ ^ 2 - ‖a‖ ^ 2) := by
    rcases le_total ‖a‖ ‖a + b‖ with hle | hle
    · exact mul_nonneg (sub_nonneg.2 (hm hx hy hle)) (by nlinarith)
    · exact mul_nonneg_of_nonpos_of_nonpos (sub_nonpos.2 (hm hy hx hle)) (by nlinarith)
  linarith

theorem norm_b_le (a b : E) : ‖b‖ ≤ ‖a‖ + ‖a + b‖ := by
  have := norm_sub_le (a + b) a
  rw [add_sub_cancel_left] at this; linarith

/-- R3: Neon's vector inequality, with 1/4 -/
theorem neon_ineq (a b : E) :
    1 / 4 * (‖a‖ + ‖b‖) * ‖b‖ ^ 2 ≤ inner ℝ (‖a + b‖ • (a + b) - ‖a‖ • a) b := by
  have := radial_lower (h := id) (fun _ _ _ _ h => h) a b
  simp only [radF, id] at this
  have hb := norm_b_le a b
  have hy := norm_nonneg (a + b)
  nlinarith [sq_nonneg ‖b‖]

theorem neon_tenth (a b : E) :
    1 / 10 * (‖a‖ + ‖b‖) * ‖b‖ ^ 2 ≤ inner ℝ (‖a + b‖ • (a + b) - ‖a‖ • a) b := by
  refine le_trans ?_ (neon_ineq a b)
  have : 0 ≤ (‖a‖ + ‖b‖) * ‖b‖ ^ 2 := by positivity
  nlinarith

/-- R4: the deep-MOND flux 2|p|p has modulus |b|^3 -/
theorem deepMOND_strong (a b : E) :
    ‖b‖ ^ 3 ≤ inner ℝ ((2 * ‖a + b‖) • (a + b) - (2 * ‖a‖) • a) b := by
  have := radial_lower (h := fun s => 2 * s) (fun _ _ _ _ h => by linarith) a b
  simp only [radF] at this
  have hb := norm_b_le a b
  nlinarith [sq_nonneg ‖b‖, norm_nonneg b]

theorem deepMOND_sharp (b : E) :
    inner ℝ ((2 * ‖-(1 / 2 : ℝ) • b + b‖) • (-(1 / 2 : ℝ) • b + b) - (2 * ‖-(1 / 2 : ℝ) • b‖) • (-(1 / 2 : ℝ) • b)) b
      = ‖b‖ ^ 3 := by
  have h1 : -(1 / 2 : ℝ) • b + b = (1 / 2 : ℝ) • b := by module
  rw [h1, norm_smul, norm_smul]
  simp only [inner_sub_left, real_inner_smul_left, real_inner_self_eq_norm_sq, Real.norm_eq_abs]
  norm_num; ring

/-! ## Form B -/

theorem muB_lower {a0 s : ℝ} (ha : 0 < a0) (hs : 0 ≤ s) : min (s / (2 * a0)) (1 / 2) ≤ DRV1.muB (s / a0) := by
  have e : DRV1.muB (s / a0) = s / (a0 + s) := by unfold DRV1.muB; field_simp
  rw [e]
  rcases le_total s a0 with h | h
  · refine (min_le_left _ _).trans ?_
    rw [div_le_div_iff₀ (by positivity) (by positivity)]; nlinarith
  · refine (min_le_right _ _).trans ?_
    rw [le_div_iff₀ (by positivity)]; linarith

/-- R5 -/
theorem formB_lower {a0 : ℝ} (ha : 0 < a0) (a b : E) :
    1 / 2 * min ((‖a‖ + ‖b‖) / (8 * a0)) (1 / 2) * ‖b‖ ^ 2 ≤ inner ℝ (SOB1.gB a0 (a + b) - SOB1.gB a0 a) b := by
  set h : ℝ → ℝ := fun s => DRV1.muB (s / a0)
  have hm : MonotoneOn h (Ici 0) := fun x hx y hy hxy =>
    SOB1.muB_mono (div_nonneg hx ha.le) (div_nonneg hy ha.le) (div_le_div_of_nonneg_right hxy ha.le)
  have hl := radial_lower hm a b
  have hg : ∀ p : E, SOB1.gB a0 p = radF h p := fun p => rfl
  rw [hg, hg]
  have hx := norm_nonneg a
  have hy := norm_nonneg (a + b)
  have hb := norm_b_le a b
  set s0 := (‖a‖ + ‖b‖) / 4
  have hs0 : 0 ≤ s0 := by positivity
  have hmax : s0 ≤ max ‖a‖ ‖a + b‖ := by
    have := le_max_left ‖a‖ ‖a + b‖
    have := le_max_right ‖a‖ ‖a + b‖
    simp only [s0]; linarith
  have hhm : h s0 ≤ h ‖a‖ + h ‖a + b‖ := by
    have h1 := hm hs0 (le_trans hs0 hmax) hmax
    have n1 : 0 ≤ h ‖a‖ := SOB1.muB_nonneg' (div_nonneg hx ha.le)
    have n2 : 0 ≤ h ‖a + b‖ := SOB1.muB_nonneg' (div_nonneg hy ha.le)
    rcases le_total ‖a‖ ‖a + b‖ with hle | hle
    · rw [max_eq_right hle] at h1; linarith
    · rw [max_eq_left hle] at h1; linarith
  have hlow : min ((‖a‖ + ‖b‖) / (8 * a0)) (1 / 2) ≤ h s0 := by
    have := muB_lower ha hs0
    have e : s0 / (2 * a0) = (‖a‖ + ‖b‖) / (8 * a0) := by simp only [s0]; field_simp; ring
    rw [e] at this; exact this
  have hb2 := sq_nonneg ‖b‖
  nlinarith [mul_le_mul_of_nonneg_right (hlow.trans hhm) hb2]

/-- R6: the high-gradient modulus is quadratic -/
theorem formB_quadratic {a0 : ℝ} (ha : 0 < a0) (b : E) : inner ℝ (SOB1.gB a0 b) b ≤ ‖b‖ ^ 2 := by
  simp only [SOB1.gB, real_inner_smul_left, real_inner_self_eq_norm_sq]
  have := SOB1.muB_le_one' (div_nonneg (norm_nonneg b) ha.le)
  nlinarith [sq_nonneg ‖b‖]

theorem formB_no_cubic {a0 κ : ℝ} (ha : 0 < a0) (hκ : 0 < κ) :
    ∃ b : SOB1.R3.E3, inner ℝ (SOB1.gB a0 b) b < κ * ‖b‖ ^ 3 := by
  obtain ⟨b, hb⟩ := exists_norm_eq SOB1.R3.E3 (show 0 ≤ 2 / κ by positivity)
  refine ⟨b, (formB_quadratic ha b).trans_lt ?_⟩
  rw [hb]; field_simp; nlinarith

/-! ## The smoothed monopole -/

/-- R7 -/
theorem monopole_grad {k R0 : ℝ} (hk : 0 ≤ k) (hR0 : 0 < R0) (x : SOB1.R3.E3) :
    ‖fderiv ℝ (fun y : SOB1.R3.E3 => k / 2 * Real.log (R0 ^ 2 + ‖y‖ ^ 2)) x‖ = k * ‖x‖ / (R0 ^ 2 + ‖x‖ ^ 2) := by
  have hp : 0 < R0 ^ 2 + ‖x‖ ^ 2 := by positivity
  have hg := (((hasStrictFDerivAt_norm_sq x).hasFDerivAt.const_add (R0 ^ 2)).log hp.ne').const_mul (k / 2)
  have hv : HasFDerivAt (fun y : SOB1.R3.E3 => k / 2 * Real.log (R0 ^ 2 + ‖y‖ ^ 2))
      ((k * (R0 ^ 2 + ‖x‖ ^ 2)⁻¹) • innerSL ℝ x) x := by
    refine hg.congr_fderiv ?_
    ext y; simp [smul_eq_mul]; ring
  rw [hv.fderiv, norm_smul, innerSL_apply_norm, Real.norm_eq_abs,
    abs_of_nonneg (by positivity : (0 : ℝ) ≤ k * (R0 ^ 2 + ‖x‖ ^ 2)⁻¹)]
  field_simp

theorem monopole_grad_origin {k R0 : ℝ} (hk : 0 ≤ k) (hR0 : 0 < R0) :
    fderiv ℝ (fun y : SOB1.R3.E3 => k / 2 * Real.log (R0 ^ 2 + ‖y‖ ^ 2)) 0 = 0 := by
  have := monopole_grad hk hR0 0
  rw [norm_zero, mul_zero, zero_div] at this
  exact norm_eq_zero.1 this

/-! ## 1-D Hardy and the S^2 gap -/

/-- R8 -/
theorem hardy_1d {v v' : ℝ → ℝ} (hv : ∀ t, HasDerivAt v (v' t) t) (hc : Continuous v') (h0 : v 0 = 0)
    {T : ℝ} (hT : 0 ≤ T) :
    ∫ t in (0 : ℝ)..T, v t ^ 2 / (1 + t) ^ 2 ≤ 4 * ∫ t in (0 : ℝ)..T, v' t ^ 2 := by
  have hvc : Continuous v := continuous_iff_continuousAt.2 fun t => (hv t).continuousAt
  have hI : uIcc 0 T = Icc 0 T := uIcc_of_le hT
  have hpos : ∀ t ∈ Icc (0 : ℝ) T, 0 < 1 + t := fun t ht => by linarith [ht.1]
  have hden : ContinuousOn (fun t : ℝ => 1 + t) (Icc 0 T) := (continuous_const.add continuous_id).continuousOn
  have cg : ContinuousOn (fun t => v t ^ 2 / (1 + t) ^ 2) (Icc 0 T) :=
    (hvc.pow 2).continuousOn.div (hden.pow 2) fun t ht => by have := hpos t ht; positivity
  have cq : ContinuousOn (fun t => 2 * v t * v' t / (1 + t)) (Icc 0 T) :=
    ((continuous_const.mul hvc).mul hc).continuousOn.div hden fun t ht => (hpos t ht).ne'
  have cJ : Continuous fun t => v' t ^ 2 := hc.pow 2
  have iG : IntervalIntegrable (fun t => v t ^ 2 / (1 + t) ^ 2) volume 0 T := by
    rw [intervalIntegrable_iff_integrableOn_Icc_of_le hT]; exact cg.integrableOn_Icc
  have iQ : IntervalIntegrable (fun t => 2 * v t * v' t / (1 + t)) volume 0 T := by
    rw [intervalIntegrable_iff_integrableOn_Icc_of_le hT]; exact cq.integrableOn_Icc
  have iJ : IntervalIntegrable (fun t => v' t ^ 2) volume 0 T := cJ.intervalIntegrable _ _
  have hd : ∀ t ∈ uIcc 0 T, HasDerivAt (fun t => v t ^ 2 / (1 + t))
      (2 * v t * v' t / (1 + t) - v t ^ 2 / (1 + t) ^ 2) t := by
    intro t ht
    rw [hI] at ht
    have hp := hpos t ht
    have h1 := ((hv t).mul (hv t)).div ((hasDerivAt_id' t).const_add 1) hp.ne'
    have e : (fun x => v x ^ 2 / (1 + x)) = fun x => v x * v x / (1 + x) := by funext x; ring
    rw [e]; exact h1.congr_deriv (by simp only [Pi.mul_apply]; field_simp; ring)
  have hftc := intervalIntegral.integral_eq_sub_of_hasDerivAt hd (iQ.sub iG)
  rw [intervalIntegral.integral_sub iQ iG, h0] at hftc
  have hT0 : 0 ≤ v T ^ 2 / (1 + T) := by have := hpos T ⟨hT, le_rfl⟩; positivity
  have hmono : ∫ t in (0 : ℝ)..T, 2 * v t * v' t / (1 + t) ≤
      ∫ t in (0 : ℝ)..T, (1 / 2 * (v t ^ 2 / (1 + t) ^ 2) + 2 * v' t ^ 2) := by
    refine intervalIntegral.integral_mono_on hT iQ ((iG.const_mul _).add (iJ.const_mul _)) fun t ht => ?_
    have hp := hpos t ht
    have e1 : 2 * v t * v' t / (1 + t) = 2 * (v t / (1 + t)) * v' t := by field_simp
    have e2 : v t ^ 2 / (1 + t) ^ 2 = (v t / (1 + t)) ^ 2 := by rw [div_pow]
    rw [e1, e2]
    nlinarith [sq_nonneg (v t / (1 + t) - 2 * v' t)]
  rw [intervalIntegral.integral_add (iG.const_mul _) (iJ.const_mul _), intervalIntegral.integral_const_mul,
    intervalIntegral.integral_const_mul] at hmono
  simp only [zero_pow two_ne_zero, add_zero, zero_div, sub_zero] at hftc
  linarith

/-- R9: the S^2 eigenvalue step -/
theorem sphere_gap (s : Finset ℕ) (c : ℕ → ℝ) (hc : ∀ l, 0 ≤ c l) (hs : ∀ l ∈ s, 1 ≤ l) :
    2 * ∑ l ∈ s, c l ≤ ∑ l ∈ s, ((l : ℝ) * (l + 1)) * c l := by
  rw [Finset.mul_sum]
  refine Finset.sum_le_sum fun l hl => mul_le_mul_of_nonneg_right ?_ (hc l)
  have : (1 : ℝ) ≤ l := by exact_mod_cast hs l hl
  nlinarith

/-- R10: R5 integrated -/
theorem coercive_integral {α : Type*} [MeasurableSpace α] {μ : Measure α} {a0 : ℝ} (ha : 0 < a0)
    (g0 gv : α → E)
    (hI : Integrable (fun x => inner ℝ (SOB1.gB a0 (g0 x + gv x) - SOB1.gB a0 (g0 x)) (gv x)) μ)
    (hJ : Integrable (fun x => 1 / 2 * min ((‖g0 x‖ + ‖gv x‖) / (8 * a0)) (1 / 2) * ‖gv x‖ ^ 2) μ) :
    ∫ x, 1 / 2 * min ((‖g0 x‖ + ‖gv x‖) / (8 * a0)) (1 / 2) * ‖gv x‖ ^ 2 ∂μ ≤
      ∫ x, inner ℝ (SOB1.gB a0 (g0 x + gv x) - SOB1.gB a0 (g0 x)) (gv x) ∂μ :=
  integral_mono hJ hI fun x => formB_lower ha (g0 x) (gv x)

/-! ## The named theorem (a Prop, not an axiom; not used) -/

/-- Browder-Minty on a real separable reflexive Banach space: monotone, hemicontinuous, coercive T : X -> X* is
onto. Intended locator: Zeidler, Nonlinear Functional Analysis and its Applications II/B (1990), Theorem 26.A.
UNREAD. -/
def BrowderMinty : Prop :=
  ∀ (X : Type) [NormedAddCommGroup X] [NormedSpace ℝ X] [CompleteSpace X] [TopologicalSpace.SeparableSpace X],
    Function.Surjective (NormedSpace.inclusionInDoubleDual ℝ X) →
    ∀ T : X → StrongDual ℝ X,
      (∀ u v, 0 ≤ (T u - T v) (u - v)) →
      (∀ u v w, Continuous fun t : ℝ => T (u + t • v) w) →
      (∀ C : ℝ, ∃ R : ℝ, ∀ u, R ≤ ‖u‖ → C * ‖u‖ ≤ T u u) →
      Function.Surjective T

end SOB1.RN
