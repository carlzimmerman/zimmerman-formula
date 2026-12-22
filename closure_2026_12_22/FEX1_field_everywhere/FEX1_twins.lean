import FEX1_Statement
import Mathlib

/-! FEX1 controls: three altered statements, each proved FALSE. They show that the hypotheses in the frozen statements carry weight.
1. A1 without "zero total mass". 2. C with the sign of the matter reversed
for the body and for the round lump (it fails because a round lump's field points outward; the body's own equation is tested in FEX3_U.lean, `signMatters`). 3. B without "in the closure of the test gradients". -/
noncomputable section
open MeasureTheory Metric Filter Topology
open scoped ContDiff
namespace FEX1.Twins
open Astra63.Gap (Space gradients Minimizer Adherent)

lemma bump (R : ℝ) (hR : 0 < R) : ∃ φ : Space → ℝ, Test φ ∧ (∀ x ∈ ball (0 : Space) R, φ x = 1) ∧ (∀ x ∈ ball (0 : Space) R, gradient φ x = 0) ∧ ∀ x, 0 ≤ φ x := by
  let b : ContDiffBump (0 : Space) := ⟨R, R + 1, hR, by linarith⟩
  refine ⟨b, ⟨b.contDiff, b.hasCompactSupport⟩, fun x hx => b.one_of_mem_closedBall (ball_subset_closedBall hx), fun x hx => ?_, fun x => b.nonneg⟩
  have he : (b : Space → ℝ) =ᶠ[nhds x] fun _ => (1 : ℝ) := by
    filter_upwards [isOpen_ball.mem_nhds hx] with y hy using b.one_of_mem_closedBall (ball_subset_closedBall hy)
  have : fderiv ℝ (b : Space → ℝ) x = 0 := by rw [he.fderiv_eq]; simp
  simp [gradient, this]

/-- twin 1: A1 without "zero total mass" is false -/
def VectorSourceAnyMass : Prop := ∀ h : Space → ℝ, Continuous h → HasCompactSupport h →
  ∃ H : Space → Space, Continuous H ∧ HasCompactSupport H ∧
    ∀ φ, Test φ → (∫ x, inner ℝ (H x) (gradient φ x)) = - ∫ x, h x * φ x

theorem twin1 : ¬ VectorSourceAnyMass := by
  intro h
  obtain ⟨f, ⟨fs, fc⟩, f1, -, f0⟩ := bump 1 one_pos
  obtain ⟨H, -, Hs, Hw⟩ := h f fs.continuous fc
  obtain ⟨R, hR⟩ := ((Hs.isCompact.union fc.isCompact).isBounded).subset_ball (0 : Space)
  obtain ⟨φ, hφ, p1, pg, -⟩ := bump (max R 1) (by positivity)
  have hs : ball (0 : Space) R ⊆ ball 0 (max R 1) := ball_subset_ball (le_max_left _ _)
  have e1 : (fun x => inner ℝ (H x) (gradient φ x)) = fun _ => (0 : ℝ) := by
    funext x
    by_cases hx : x ∈ tsupport H
    · rw [pg x (hs (hR (Or.inl hx))), inner_zero_right]
    · rw [image_eq_zero_of_notMem_tsupport hx, inner_zero_left]
  have e2 : (fun x => f x * φ x) = f := by
    funext x
    by_cases hx : x ∈ tsupport f
    · rw [p1 x (hs (hR (Or.inr hx))), mul_one]
    · rw [image_eq_zero_of_notMem_tsupport hx, zero_mul]
  have hw := Hw φ hφ
  rw [e1, e2, integral_zero] at hw
  have hpos : 0 < ∫ x, f x := by
    apply (fs.continuous.integral_pos_of_hasCompactSupport_nonneg_nonzero fc f0 (x := 0))
    rw [f1 0 (mem_ball_self one_pos)]; exact one_ne_zero
  linarith

lemma grad_inner (φ : Space → ℝ) (x v : Space) : inner ℝ (gradient φ x) v = fderiv ℝ φ x v := by
  simp [gradient]

/-- a test function that is 1 up to radius R and falls outward -/
def fall (R : ℝ) (x : Space) : ℝ := Real.smoothTransition (R ^ 2 + 1 - ‖x‖ ^ 2)

lemma fall_test (R : ℝ) : Test (fall R) := by
  refine ⟨Real.smoothTransition.contDiff.comp (contDiff_const.sub (contDiff_norm_sq ℝ)), ?_⟩
  apply HasCompactSupport.of_support_subset_isCompact (isCompact_closedBall (0 : Space) (|R| + 1))
  intro x hx
  rw [mem_closedBall_zero_iff]
  by_contra h
  push Not at h
  apply hx
  apply Real.smoothTransition.zero_of_nonpos
  nlinarith [abs_nonneg R, sq_abs R]

lemma fall_down (R : ℝ) (x : Space) : inner ℝ (gradient (fall R) x) x ≤ 0 := by
  rw [grad_inner]
  have h1 : HasFDerivAt (fun y : Space => R ^ 2 + 1 - ‖y‖ ^ 2) (-(2 • innerSL ℝ x)) x := by
    simpa using (hasStrictFDerivAt_norm_sq x).hasFDerivAt.const_sub (R ^ 2 + 1)
  have h2 : HasDerivAt Real.smoothTransition (deriv Real.smoothTransition (R ^ 2 + 1 - ‖x‖ ^ 2)) (R ^ 2 + 1 - ‖x‖ ^ 2) :=
    ((Real.smoothTransition.contDiff (n := 1)).differentiable (by norm_num) _).hasDerivAt
  have h3 := h2.comp_hasFDerivAt x h1
  have e : fderiv ℝ (fall R) x = deriv Real.smoothTransition (R ^ 2 + 1 - ‖x‖ ^ 2) • (-(2 • innerSL ℝ x)) := h3.fderiv
  rw [e]
  have h4 : 0 ≤ deriv Real.smoothTransition (R ^ 2 + 1 - ‖x‖ ^ 2) := Real.smoothTransition.monotone.deriv_nonneg
  have h5 : (0 : ℝ) ≤ inner ℝ x x := real_inner_self_nonneg
  simp only [smul_apply, neg_apply, innerSL_apply_apply, smul_eq_mul, nsmul_eq_mul, Nat.cast_ofNat]
  nlinarith

/-- the law's equation with the sign of the matter reversed -/
def SolvesNeg (K : SOB1.Coef) (f : Space → ℝ) (g : Space → Space) : Prop :=
  ∀ φ, Test φ → Integrable (fun x => inner ℝ (K.Df (g x)) (gradient φ x)) volume ∧
    (∫ x, inner ℝ (K.Df (g x)) (gradient φ x)) = ∫ x, f x * φ x

/-- twin 2: the main statement with the sign of the matter reversed -/
def FieldEverywhereNeg (K : SOB1.Coef) : Prop := ∀ f : Space → ℝ, Continuous f → HasCompactSupport f → (∀ x, 0 ≤ f x) →
  ∃ (u : Space → ℝ) (g : Space → Space) (f0 : Space → ℝ) (p H : Space → Space),
    Potential u g ∧ SolvesNeg K f g ∧
    (∫ x, f0 x) = (∫ x, f x) ∧ Round K f0 p ∧ SolvesNeg K f0 p ∧
    Minimizer K volume gradients p H (fun x => g x - p x) ∧
    (∀ r, Minimizer K volume gradients p H r → (fun x => g x - p x) =ᵐ[volume] r) ∧
    Integrable (fun x => ‖g x - p x‖ ^ 3 / (K.a0 + ‖g x - p x‖)) volume

theorem twin2 (K : SOB1.Coef) : ¬ FieldEverywhereNeg K := by
  intro h
  have fc := (fall_test 1)
  have f0' : ∀ x, 0 ≤ fall 1 x := fun x => Real.smoothTransition.nonneg _
  obtain ⟨-, -, f0, p, -, -, -, hM, hR, hS, -⟩ := h (fall 1) fc.1.continuous fc.2 f0'
  have hpos : 0 < ∫ x, fall 1 x := by
    apply (fc.1.continuous.integral_pos_of_hasCompactSupport_nonneg_nonzero fc.2 f0' (x := 0))
    have : fall 1 0 = 1 := Real.smoothTransition.one_of_one_le (by simp)
    rw [this]; exact one_ne_zero
  have hi : Integrable f0 volume := by
    by_contra hn
    rw [integral_undef hn] at hM; linarith
  have hle : ∀ n : ℕ, (∫ x, f0 x * fall n x) ≤ 0 := by
    intro n
    rw [← (hS _ (fall_test n)).2]
    apply integral_nonpos
    intro x
    obtain ⟨k, hk, hp⟩ := hR.along x
    show inner ℝ (K.Df (p x)) (gradient (fall n) x) ≤ 0
    have : K.Df (p x) = (2 * K.c / K.a0 ^ 2 * DRV1.muB ‖K.a0⁻¹ • p x‖ * k) • x := by
      unfold SOB1.Coef.Df; conv_lhs => rw [show (p x) = k • x from hp]
      rw [hp, smul_smul]
    rw [this, real_inner_smul_left, real_inner_comm]
    have hm : 0 ≤ DRV1.muB ‖K.a0⁻¹ • p x‖ := by unfold DRV1.muB; positivity
    exact mul_nonpos_of_nonneg_of_nonpos (by positivity [K.c_pos, K.a0_pos]) (fall_down n x)
  have ht : Tendsto (fun n : ℕ => ∫ x, f0 x * fall n x) atTop (𝓝 (∫ x, f0 x)) := by
    apply tendsto_integral_of_dominated_convergence (fun x => ‖f0 x‖)
    · exact fun n => hi.aestronglyMeasurable.mul (fall_test n).1.continuous.aestronglyMeasurable
    · exact hi.norm
    · intro n
      refine Eventually.of_forall fun x => ?_
      rw [norm_mul]
      have h1 : ‖fall n x‖ ≤ 1 := by
        rw [Real.norm_eq_abs, abs_of_nonneg (show 0 ≤ fall n x from Real.smoothTransition.nonneg _)]; exact Real.smoothTransition.le_one _
      nlinarith [norm_nonneg (f0 x)]
    · refine Eventually.of_forall fun x => ?_
      obtain ⟨N, hN⟩ := exists_nat_ge ‖x‖
      apply tendsto_const_nhds.congr'
      filter_upwards [eventually_ge_atTop N] with n hn
      have : fall n x = 1 := by
        apply Real.smoothTransition.one_of_one_le
        have : ‖x‖ ≤ (n : ℝ) := hN.trans (by exact_mod_cast hn)
        nlinarith [norm_nonneg x]
      rw [this, mul_one]
  have := le_of_tendsto' ht hle
  linarith

lemma grad_inner' (φ : Space → ℝ) (x v : Space) : inner ℝ (gradient φ x) v = fderiv ℝ φ x v := by
  simp [gradient]

abbrev e (i : Fin 3) : Space := EuclideanSpace.single i 1

/-- a field that turns round an axis -/
def swirl (x : Space) : Space := x 0 • e 1 - x 1 • e 0

lemma swirl_cont : Continuous swirl := by unfold swirl; fun_prop

lemma ibp (ψ : Space → ℝ) (h : Test ψ) (i : Fin 3) : (∫ x, x i * fderiv ℝ ψ x (e i)) = - ∫ x, ψ x := by
  let L : Space →L[ℝ] ℝ := EuclideanSpace.proj i
  have hL : ∀ x : Space, x i = L x := fun x => rfl
  have hc : Continuous fun x => fderiv ℝ ψ x (e i) := (h.1.continuous_fderiv (by simp)).clm_apply continuous_const
  have hs : HasCompactSupport fun x => fderiv ℝ ψ x (e i) := h.2.fderiv_apply ℝ (e i)
  have hd : ∀ x, fderiv ℝ (fun y : Space => L y) x (e i) = 1 := by
    intro x; rw [show (fun y : Space => L y) = ⇑L from rfl, L.fderiv]; simp [L, e]
  have := integral_mul_fderiv_eq_neg_fderiv_mul_of_integrable (μ := (volume : Measure Space)) (f := fun x : Space => L x) (g := ψ) (v := e i)
    (by simp only [hd, one_mul]; exact h.1.continuous.integrable_of_hasCompactSupport h.2)
    ((L.continuous.mul hc).integrable_of_hasCompactSupport hs.mul_left)
    ((L.continuous.mul h.1.continuous).integrable_of_hasCompactSupport h.2.mul_left)
    (fun x _ => L.differentiableAt) (fun x _ => (h.1.differentiable (by simp)) x)
  simp only [hd, one_mul] at this
  exact this

/-- twin 3: B without "in the closure of the test gradients" is false: the swirl has no potential -/
def EveryFieldHasPotential : Prop := ∀ q : Space → Space, AEStronglyMeasurable q volume →
  (∀ R : ℝ, IntegrableOn (fun x => ‖q x‖ ^ 2) (ball 0 R) volume) → ∃ v, Potential v q

lemma test_deriv (ψ : Space → ℝ) (h : Test ψ) (w : Space) : Test (fun x => fderiv ℝ ψ x w) :=
  ⟨(h.1.fderiv_right (m := ∞) (by simp)).clm_apply contDiff_const, h.2.fderiv_apply ℝ w⟩

theorem twin3 : ¬ EveryFieldHasPotential := by
  intro h
  obtain ⟨u, hu⟩ := h swirl swirl_cont.aestronglyMeasurable fun R =>
    ((swirl_cont.norm.pow 2).continuousOn.integrableOn_compact (isCompact_closedBall (0 : Space) R)).mono_set ball_subset_closedBall
  let b : ContDiffBump (0 : Space) := ⟨1, 2, one_pos, by norm_num⟩
  have hb : Test (b : Space → ℝ) := ⟨b.contDiff, b.hasCompactSupport⟩
  have hsym : ∀ x, fderiv ℝ (fun y => fderiv ℝ (b : Space → ℝ) y (e 1)) x (e 0) = fderiv ℝ (fun y => fderiv ℝ (b : Space → ℝ) y (e 0)) x (e 1) := by
    intro x
    have hdd : DifferentiableAt ℝ (fderiv ℝ (b : Space → ℝ)) x := ((hb.1.fderiv_right (m := ∞) (by simp)).differentiable (by simp)) x
    have key : ∀ v w : Space, fderiv ℝ (fun y => fderiv ℝ (b : Space → ℝ) y v) x w = fderiv ℝ (fderiv ℝ (b : Space → ℝ)) x w v := by
      intro v w
      rw [fderiv_clm_apply hdd (differentiableAt_const v)]; simp
    rw [key, key]
    exact second_derivative_symmetric (f := (b : Space → ℝ)) (fun y => ((hb.1.differentiable (by simp)) y).hasFDerivAt) hdd.hasFDerivAt (e 0) (e 1)
  have h1 := hu.weak _ (test_deriv _ hb (e 1)) (e 0)
  have h2 := hu.weak _ (test_deriv _ hb (e 0)) (e 1)
  simp only [grad_inner'] at h1 h2
  rw [show (fun x => u x * fderiv ℝ (fun y => fderiv ℝ (b : Space → ℝ) y (e 1)) x (e 0)) = fun x => u x * fderiv ℝ (fun y => fderiv ℝ (b : Space → ℝ) y (e 0)) x (e 1) from
    funext fun x => by rw [hsym x], h2] at h1
  have s0 : ∀ x : Space, inner ℝ (swirl x) (e 0) = - x 1 := by intro x; simp [swirl, e, inner_sub_left, EuclideanSpace.inner_single_right]
  have s1 : ∀ x : Space, inner ℝ (swirl x) (e 1) = x 0 := by intro x; simp [swirl, e, inner_sub_left, EuclideanSpace.inner_single_right]
  simp only [s0, s1] at h1
  have i0 := ibp _ hb 0
  have i1 := ibp _ hb 1
  have c0 : (∫ x : Space, fderiv ℝ (b : Space → ℝ) x (e 0) * x 0) = - ∫ x, b x := by rw [← i0]; congr 1; funext x; ring
  have c1 : (∫ x : Space, fderiv ℝ (b : Space → ℝ) x (e 1) * - x 1) = ∫ x, b x := by
    rw [← neg_neg (∫ x, b x), ← i1, ← integral_neg]; congr 1; funext x; ring
  rw [c0, c1] at h1
  have := b.integral_pos (μ := (volume : Measure Space))
  linarith
end FEX1.Twins

#print axioms FEX1.Twins.twin1
#print axioms FEX1.Twins.twin2
#print axioms FEX1.Twins.twin3
