import Mathlib

/-!
# OPR11, T1: the clock with a threshold is healthy and switches itself on
Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* are FITTED.

Flux at push s: max(D0, s/(1+s)), D0 = y0/(1+y0). The energy F is its integral from 0. A state `x` lives in any real vector
space, `L i x` is its gradient at place i with weight `w i`, `q x` pairs it with the cold charge. J is what the state minimises.
Finitely many places: a grid of any fineness. The step to the continuum is not proved here.
-/

noncomputable section
namespace OPR11
open intervalIntegral Set

/-- flux at push t. `|t|` only makes it a function on the whole line; t is never negative in use. -/
def flux (D0 t : ℝ) : ℝ := max D0 (t / (1 + |t|))

/-- energy at push s. -/
def F (D0 s : ℝ) : ℝ := ∫ t in (0:ℝ)..s, flux D0 t

lemma den_pos (t : ℝ) : 0 < 1 + |t| := by positivity

lemma flux_cont (D0 : ℝ) : Continuous (flux D0) :=
  continuous_const.max (continuous_id.div (continuous_const.add continuous_abs) fun t => (den_pos t).ne')

lemma ratio_mono : Monotone fun t : ℝ => t / (1 + |t|) := by
  intro a b h
  show a / (1 + |a|) ≤ b / (1 + |b|)
  rw [div_le_div_iff₀ (den_pos a) (den_pos b)]
  rcases abs_cases a with ⟨ha, _⟩ | ⟨ha, _⟩ <;> rcases abs_cases b with ⟨hb, _⟩ | ⟨hb, _⟩ <;> rw [ha, hb] <;> nlinarith

lemma flux_mono (D0 : ℝ) : Monotone (flux D0) := fun _ _ h => max_le_max le_rfl (ratio_mono h)

lemma F_deriv (D0 s : ℝ) : HasDerivAt (F D0) (flux D0 s) s :=
  integral_hasDerivAt_right ((flux_cont D0).intervalIntegrable _ _) ((flux_cont D0).stronglyMeasurableAtFilter _ _) (flux_cont D0).continuousAt

lemma F_zero (D0 : ℝ) : F D0 0 = 0 := by simp [F]

/-- **the energy is convex.** -/
theorem F_convex (D0 : ℝ) : ConvexOn ℝ univ (F D0) := by
  have hd : deriv (F D0) = flux D0 := funext fun s => (F_deriv D0 s).deriv
  exact Monotone.convexOn_univ_of_deriv (fun s => (F_deriv D0 s).differentiableAt) (hd ▸ flux_mono D0)

lemma F_mono {D0 : ℝ} (h : 0 ≤ D0) : Monotone (F D0) := by
  apply monotone_of_deriv_nonneg fun s => (F_deriv D0 s).differentiableAt
  intro s; rw [(F_deriv D0 s).deriv]; exact h.trans (le_max_left _ _)

/-- the energy is never below the threshold's straight line. -/
lemma F_ge {D0 s : ℝ} (hs : 0 ≤ s) : D0 * s ≤ F D0 s := by
  have : ∫ _t in (0:ℝ)..s, D0 ≤ ∫ t in (0:ℝ)..s, flux D0 t :=
    integral_mono_on hs (by simp) ((flux_cont D0).intervalIntegrable _ _) fun t _ => le_max_left _ _
  simpa [F, mul_comm] using this

/-- and is that line up to the push y0. -/
lemma F_eq {y0 s : ℝ} (hy : 0 ≤ y0) (hs : 0 ≤ s) (h : s ≤ y0) : F (y0 / (1 + y0)) s = y0 / (1 + y0) * s := by
  have e : ∫ t in (0:ℝ)..s, flux (y0 / (1 + y0)) t = ∫ _t in (0:ℝ)..s, y0 / (1 + y0) := by
    apply integral_congr
    intro t ht
    rw [uIcc_of_le hs] at ht
    have := ratio_mono (ht.2.trans h)
    simp only [abs_of_nonneg hy] at this
    exact max_eq_left this
  unfold F; rw [e, integral_const, sub_zero, smul_eq_mul, mul_comm]

variable {ι X E : Type*} [Fintype ι] [AddCommGroup X] [Module ℝ X] [NormedAddCommGroup E] [NormedSpace ℝ E]

/-- what a state minimises at given charge. -/
def J (D0 : ℝ) (w : ι → ℝ) (L : ι → X →ₗ[ℝ] E) (q : X →ₗ[ℝ] ℝ) (x : X) : ℝ := ∑ i, w i * F D0 ‖L i x‖ - q x

/-- **(a) J is convex at any charge.** -/
theorem J_convex {D0 : ℝ} (h : 0 ≤ D0) {w : ι → ℝ} (hw : ∀ i, 0 ≤ w i) (L : ι → X →ₗ[ℝ] E) (q : X →ₗ[ℝ] ℝ) :
    ConvexOn ℝ univ (J D0 w L q) := by
  refine ⟨convex_univ, fun x _ y _ a b ha hb hab => ?_⟩
  have key : ∀ i, F D0 ‖L i (a • x + b • y)‖ ≤ a * F D0 ‖L i x‖ + b * F D0 ‖L i y‖ := by
    intro i
    have h1 : ‖L i (a • x + b • y)‖ ≤ a * ‖L i x‖ + b * ‖L i y‖ := by
      rw [map_add, map_smul, map_smul]
      refine (norm_add_le _ _).trans ?_
      rw [norm_smul, norm_smul, Real.norm_of_nonneg ha, Real.norm_of_nonneg hb]
    have h2 := (F_convex D0).2 (mem_univ ‖L i x‖) (mem_univ ‖L i y‖) ha hb hab
    simp only [smul_eq_mul] at h2
    exact (F_mono h h1).trans h2
  have hs : ∑ i, w i * F D0 ‖L i (a • x + b • y)‖ ≤ a * ∑ i, w i * F D0 ‖L i x‖ + b * ∑ i, w i * F D0 ‖L i y‖ := by
    rw [Finset.mul_sum, Finset.mul_sum, ← Finset.sum_add_distrib]
    refine Finset.sum_le_sum fun i _ => ?_
    have := mul_le_mul_of_nonneg_left (key i) (hw i)
    linarith
  have hq : q (a • x + b • y) = a * q x + b * q y := by simp
  unfold J
  rw [hq, smul_eq_mul, smul_eq_mul]
  linarith

/-- **a state that no small change lowers is the lowest state:** from any other place that is lower, the straight way there
goes down at once. -/
theorem lowering_starts_at_once {D0 : ℝ} (h : 0 ≤ D0) {w : ι → ℝ} (hw : ∀ i, 0 ≤ w i) (L : ι → X →ₗ[ℝ] E) (q : X →ₗ[ℝ] ℝ)
    {x y : X} (hy : J D0 w L q y < J D0 w L q x) {t : ℝ} (h0 : 0 < t) (h1 : t ≤ 1) :
    J D0 w L q ((1 - t) • x + t • y) < J D0 w L q x := by
  have := (J_convex h hw L q).2 (mem_univ x) (mem_univ y) (sub_nonneg.mpr h1) h0.le (by ring)
  simp only [smul_eq_mul] at this
  nlinarith

/-- **(b) and (c), exactly:** no push is the lowest state if and only if every trial state meets less charge than the threshold
times its total slope. With a trial state that is 1 in a ball and falls to 0 in a thin layer, the right side is D0 times the
ball's surface: a ball that holds more charge than that cannot be without push. -/
theorem no_push_iff {y0 : ℝ} (hy : 0 < y0) {w : ι → ℝ} (hw : ∀ i, 0 ≤ w i) (L : ι → X →ₗ[ℝ] E) (q : X →ₗ[ℝ] ℝ) :
    (∀ x, J (y0 / (1 + y0)) w L q 0 ≤ J (y0 / (1 + y0)) w L q x) ↔ ∀ x, q x ≤ y0 / (1 + y0) * ∑ i, w i * ‖L i x‖ := by
  have z : J (y0 / (1 + y0)) w L q 0 = 0 := by simp [J, F_zero]
  rw [z]
  constructor
  · intro h x
    by_contra hc
    rw [not_le] at hc
    set S := ∑ i, ‖L i x‖ with hS
    have hS0 : 0 ≤ S := Finset.sum_nonneg fun i _ => norm_nonneg _
    have he : 0 < y0 / (1 + S) := by positivity
    have hx := h ((y0 / (1 + S)) • x)
    have hb : ∀ i, ‖L i ((y0 / (1 + S)) • x)‖ = y0 / (1 + S) * ‖L i x‖ := fun i => by
      rw [map_smul, norm_smul, Real.norm_of_nonneg he.le]
    have hl : ∀ i, y0 / (1 + S) * ‖L i x‖ ≤ y0 := fun i => by
      have : ‖L i x‖ ≤ S := Finset.single_le_sum (f := fun i => ‖L i x‖) (fun j _ => norm_nonneg _) (Finset.mem_univ i)
      rw [div_mul_eq_mul_div, div_le_iff₀ (by positivity)]
      nlinarith
    have hJ : J (y0 / (1 + y0)) w L q ((y0 / (1 + S)) • x) =
        y0 / (1 + S) * (y0 / (1 + y0) * ∑ i, w i * ‖L i x‖ - q x) := by
      unfold J
      have : ∀ i, w i * F (y0 / (1 + y0)) ‖L i ((y0 / (1 + S)) • x)‖ = y0 / (1 + S) * (y0 / (1 + y0) * (w i * ‖L i x‖)) := fun i => by
        rw [hb, F_eq hy.le (by positivity) (hl i)]; ring
      rw [Finset.sum_congr rfl fun i _ => this i, ← Finset.mul_sum, ← Finset.mul_sum, map_smul, smul_eq_mul]; ring
    rw [hJ] at hx
    nlinarith
  · intro h x
    have : y0 / (1 + y0) * ∑ i, w i * ‖L i x‖ ≤ ∑ i, w i * F (y0 / (1 + y0)) ‖L i x‖ := by
      rw [Finset.mul_sum]
      refine Finset.sum_le_sum fun i _ => ?_
      have := mul_le_mul_of_nonneg_left (F_ge (D0 := y0 / (1 + y0)) (norm_nonneg (L i x))) (hw i)
      linarith
    have := h x
    unfold J
    linarith

/-- **the loophole in OPR10 is real:** a flux that stays within the threshold, so that nothing is pushed, whose charge is
uneven. Plane layers: flux D0 sin x, charge D0 cos x. -/
theorem uneven_charge_without_push {D0 : ℝ} (h : 0 < D0) :
    ∃ D rho : ℝ → ℝ, (∀ x, |D x| ≤ D0) ∧ (∀ x, HasDerivAt D (rho x) x) ∧ rho 0 ≠ rho Real.pi := by
  refine ⟨fun x => D0 * Real.sin x, fun x => D0 * Real.cos x, fun x => ?_, fun x => (Real.hasDerivAt_sin x).const_mul D0, ?_⟩
  · rw [abs_mul, abs_of_pos h]; nlinarith [Real.abs_sin_le_one x]
  · simp; linarith

/-- with a flux inside the threshold nothing is pushed, whatever its charge. -/
theorem small_flux_no_push {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V] {y0 : ℝ} (hy : 0 < y0) {w : ι → ℝ}
    (hw : ∀ i, 0 ≤ w i) (L : ι → X →ₗ[ℝ] V) (q : X →ₗ[ℝ] ℝ) (D : ι → V) (hD : ∀ i, ‖D i‖ ≤ y0 / (1 + y0))
    (hq : ∀ x, q x = ∑ i, w i * inner ℝ (D i) (L i x)) (x : X) :
    J (y0 / (1 + y0)) w L q 0 ≤ J (y0 / (1 + y0)) w L q x := by
  refine (no_push_iff hy hw L q).mpr (fun x => ?_) x
  rw [hq, Finset.mul_sum]
  refine Finset.sum_le_sum fun i _ => ?_
  have h1 := (real_inner_le_norm (D i) (L i x)).trans (mul_le_mul_of_nonneg_right (hD i) (norm_nonneg _))
  have := mul_le_mul_of_nonneg_left h1 (hw i)
  linarith

end OPR11
end

#print axioms OPR11.F_convex
#print axioms OPR11.J_convex
#print axioms OPR11.lowering_starts_at_once
#print axioms OPR11.no_push_iff
#print axioms OPR11.uneven_charge_without_push
#print axioms OPR11.small_flux_no_push
