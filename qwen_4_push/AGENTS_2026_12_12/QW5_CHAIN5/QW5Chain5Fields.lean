import QW5Chain5Core

/-!
# QW5Chain5Fields — A4 (the constraint solved in u) and A5 (the s <-> u dictionary)

Lane QW5_CHAIN5, qwen_4_push wave 2026-12-12. Information only; adopts nothing; changes no gate
word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled.

A4. THEORY.md's M4, `C_rr - 2 C_r/r = -mu^2 (Q-C)/(1-|p|)`, is in u = r/r_M the ODE
`C_uu - 2 C_u/u = f` with `f = -eta^2 (Q-C)/(1-|p|)`. It is an ODE in u, not a boundary-value
solvability condition: for every source continuous at positive u and every Cauchy data
`(C(u1), C_u(u1))` there is exactly one solution on `[u1,u2]`, and it is the Green formula
`C_u u = u^2 (C_u(u1)/u1^2 + int_{u1}^{u} f s / s^2 ds)`. So the constraint block of the moving
system contributes no existence obstruction of its own; only the coupled transport/force system can.

A5. The certificate's variables are s = 1 - r/R with r = r_M x (1 - s), i.e. u = x (1 - s). Under
that substitution `C_ss = x^2 C_uu`, `C_s = -x C_u`, `1 - s = u/x`, so
`C_ss + 2 C_s/(1-s) = x^2 (C_uu - 2 C_u/u)`: the refined constraint is exactly H3 with
`b = eta x`. (The printed `+2` would give `x^2 (C_uu + 2 C_u/u)`, which is not H3.)
-/

noncomputable section

namespace QW5Chain5

open Set Filter MeasureTheory
open scoped Topology

/-! ## A4 · the constraint as an ODE in u -/

/-- The affine substitution `y |-> x * (1 - y)` has derivative `-x` at every `s`. -/
theorem hasDerivAt_affine (x s : ℝ) : HasDerivAt (fun y : ℝ => x * (1 - y)) (-x) s := by
  have h0 : HasDerivAt (fun y : ℝ => 1 - y) (-1) s := (hasDerivAt_id s).const_sub 1
  have h1 : HasDerivAt (fun y : ℝ => x * (1 - y)) (x * (-1)) s := h0.const_mul x
  convert h1 using 1
  ring

/-- FTC-1 on the positive half-line: for a source continuous at every positive point, the primitive
from a positive base point has derivative equal to the source. -/
theorem hasDerivAt_primitive_pos {g : ℝ → ℝ} (hg : ∀ u, 0 < u → ContinuousAt g u) {a : ℝ}
    (ha : 0 < a) {u : ℝ} (hu : 0 < u) :
    HasDerivAt (fun v => ∫ s in a..v, g s) (g u) u := by
  have hsub : uIcc a u ⊆ Ioi (0 : ℝ) := by
    intro y hy
    rcases mem_uIcc.mp hy with ⟨h1, h2⟩ | ⟨h1, h2⟩
    · exact lt_of_lt_of_le ha h1
    · exact lt_of_lt_of_le hu h1
  have hcont : ContinuousOn g (uIcc a u) := fun y hy => (hg y (hsub hy)).continuousWithinAt
  have hsm : StronglyMeasurableAtFilter g (𝓝 u) volume :=
    ContinuousAt.stronglyMeasurableAtFilter isOpen_Ioi (fun x hx => hg x hx) u (mem_Ioi.mpr hu)
  exact intervalIntegral.integral_hasDerivAt_right hcont.intervalIntegrable hsm (hg u hu)

/-- **A4, uniqueness.** Any C^2 solution of `C_uu - 2 C_u/u = f` on `[u1,u2]` with Cauchy data at
`u1` is the Green formula. (The ODE is written `C_uu = f + 2 C_u/u`.) -/
theorem constraint_green {u1 u2 : ℝ} (hu1 : 0 < u1) {f C : ℝ → ℝ}
    (hC : ∀ u ∈ Icc u1 u2, HasDerivAt (deriv C) (f u + 2 * deriv C u / u) u)
    (hf : ∀ u, 0 < u → ContinuousAt f u) {u : ℝ} (hu : u ∈ Icc u1 u2) :
    deriv C u = u ^ 2 * (deriv C u1 / u1 ^ 2 + ∫ s in u1..u, f s / s ^ 2) := by
  have hmem : ∀ y ∈ uIcc u1 u, y ∈ Icc u1 u2 := by
    intro y hy
    rcases mem_uIcc.mp hy with ⟨h1, h2⟩ | ⟨h1, h2⟩
    · exact ⟨h1, le_trans h2 hu.2⟩
    · exact ⟨le_trans hu.1 h1, le_trans (le_trans h2 hu.1) hu.2⟩
  have hpos : ∀ y ∈ uIcc u1 u, 0 < y := fun y hy => lt_of_lt_of_le hu1 (hmem y hy).1
  have hg : ∀ y, 0 < y → ContinuousAt (fun s : ℝ => f s / s ^ 2) y := by
    intro y hy
    exact (hf y hy).div (continuousAt_id.pow 2) (pow_ne_zero 2 hy.ne')
  have key : ∀ y ∈ uIcc u1 u,
      HasDerivAt (fun z : ℝ => deriv C z / z ^ 2) (f y / y ^ 2) y := by
    intro y hy
    have hd := hC y (hmem y hy)
    have hsq : HasDerivAt (fun z : ℝ => z ^ 2) (2 * y) y := by
      simpa using hasDerivAt_pow 2 y
    have hyn : y ≠ 0 := (hpos y hy).ne'
    have hdiv := hd.div hsq (pow_ne_zero 2 hyn)
    refine hdiv.congr_deriv ?_
    field_simp
    ring
  have hcont : ContinuousOn (fun s => f s / s ^ 2) (uIcc u1 u) :=
    fun y hy => (hg y (hpos y hy)).continuousWithinAt
  have h := intervalIntegral.integral_eq_sub_of_hasDerivAt key hcont.intervalIntegrable
  rw [h]
  have hu0 : u ≠ 0 := (hpos u (right_mem_uIcc)).ne'
  have h10 : u1 ≠ 0 := hu1.ne'
  field_simp
  ring

/-- **A4, existence.** For every source continuous at positive `u` and every Cauchy data there is a
C^2 solution of `C_uu - 2 C_u/u = f` on `[u1,u2]` with `C(u1) = c1` and `C_u(u1) = e1`. The
constraint block has no solvability obstruction. -/
theorem constraint_exists {u1 u2 : ℝ} (hu1 : 0 < u1) {f : ℝ → ℝ}
    (hf : ∀ u, 0 < u → ContinuousAt f u) (c1 e1 : ℝ) :
    ∃ C : ℝ → ℝ, C u1 = c1 ∧ deriv C u1 = e1 ∧
      ∀ u ∈ Icc u1 u2, HasDerivAt (deriv C) (f u + 2 * deriv C u / u) u := by
  have hpos : ∀ u ∈ Icc u1 u2, 0 < u := fun u hu => lt_of_lt_of_le hu1 hu.1
  set g : ℝ → ℝ := fun s => f s / s ^ 2 with hg
  have hgcont : ∀ u, 0 < u → ContinuousAt g u := by
    intro u hu
    exact (hf u hu).div (continuousAt_id.pow 2) (pow_ne_zero 2 hu.ne')
  set A : ℝ → ℝ := fun u => e1 / u1 ^ 2 + ∫ s in u1..u, g s with hA
  set D : ℝ → ℝ := fun u => u ^ 2 * A u with hD
  have hAderiv : ∀ u, 0 < u → HasDerivAt A (g u) u := by
    intro u hu
    exact (hasDerivAt_primitive_pos hgcont hu1 hu).const_add _
  have hDderiv : ∀ u, 0 < u → HasDerivAt D (2 * u * A u + u ^ 2 * g u) u := by
    intro u hu
    have h1 : HasDerivAt (fun v : ℝ => v ^ 2) (2 * u) u := by
      simpa using hasDerivAt_pow 2 u
    exact h1.mul (hAderiv u hu)
  have hDcont : ∀ u, 0 < u → ContinuousAt D u := fun u hu => (hDderiv u hu).continuousAt
  have hD1 : D u1 = e1 := by
    simp only [hD, hA, intervalIntegral.integral_same, add_zero]
    field_simp
  have hCderiv : ∀ u, 0 < u → HasDerivAt (fun v => c1 + ∫ s in u1..v, D s) (D u) u := by
    intro u hu
    exact (hasDerivAt_primitive_pos hDcont hu1 hu).const_add c1
  refine ⟨fun u => c1 + ∫ s in u1..u, D s, ?_, ?_, ?_⟩
  · simp
  · have h := hCderiv u1 hu1
    rw [← hD1]
    exact h.deriv
  · intro u hu
    have hprim := hCderiv u (hpos u hu)
    have heq : (fun y => deriv (fun v => c1 + ∫ s in u1..v, D s) y) =ᶠ[𝓝 u] D := by
      filter_upwards [isOpen_Ioi.mem_nhds (hpos u hu)] with y hy
      exact (hCderiv y hy).deriv
    have hu0 : u ≠ 0 := (hpos u hu).ne'
    have hgoal : f u + 2 * deriv (fun v => c1 + ∫ s in u1..v, D s) u / u
        = 2 * u * A u + u ^ 2 * g u := by
      rw [hprim.deriv]
      simp only [hg, hD]
      field_simp
      ring
    rw [hgoal]
    exact (hDderiv u (hpos u hu)).congr_of_eventuallyEq heq

/-! ## A5 · the s <-> u dictionary -/

/-- First derivative under `s |-> C (x * (1 - s))`. -/
theorem deriv_reflect (C : ℝ → ℝ) (x : ℝ) (hd : ∀ y, DifferentiableAt ℝ C y) (s : ℝ) :
    deriv (fun y => C (x * (1 - y))) s = -x * deriv C (x * (1 - s)) := by
  have h2 : HasDerivAt (fun y : ℝ => x * (1 - y)) (-x) s := hasDerivAt_affine x s
  have h3 : HasDerivAt (fun y : ℝ => C (x * (1 - y))) (deriv C (x * (1 - s)) * (-x)) s :=
    (hd _).hasDerivAt.comp s h2
  rw [h3.deriv]
  ring

/-- Second derivative under `s |-> C (x * (1 - s))`. -/
theorem deriv2_reflect (C : ℝ → ℝ) (x : ℝ) (hd : ∀ y, DifferentiableAt ℝ C y)
    (hd2 : ∀ y, DifferentiableAt ℝ (deriv C) y) (s : ℝ) :
    deriv (deriv (fun y => C (x * (1 - y)))) s = x ^ 2 * deriv (deriv C) (x * (1 - s)) := by
  have hfun : deriv (fun y => C (x * (1 - y))) = fun y => -x * deriv C (x * (1 - y)) := by
    funext y
    exact deriv_reflect C x hd y
  rw [hfun]
  have h2 : HasDerivAt (fun y : ℝ => x * (1 - y)) (-x) s := hasDerivAt_affine x s
  have h3 : HasDerivAt (fun y : ℝ => deriv C (x * (1 - y)))
      (deriv (deriv C) (x * (1 - s)) * (-x)) s :=
    (hd2 _).hasDerivAt.comp s h2
  have h4 : HasDerivAt (fun y => -x * deriv C (x * (1 - y)))
      (-x * (deriv (deriv C) (x * (1 - s)) * (-x))) s := h3.const_mul (-x)
  rw [h4.deriv]
  ring

/-- **A5 (H3 at every tau).** If `C` solves the refined constraint at `u = x (1 - s)` and `b = eta x`,
then `s |-> C (x (1 - s))` satisfies the certificate's H3 at `s`. -/
theorem h3_at_s {C Q : ℝ → ℝ} {eta b x : ℝ} (hx : x ≠ 0)
    (hd : ∀ y, DifferentiableAt ℝ C y) (hd2 : ∀ y, DifferentiableAt ℝ (deriv C) y)
    (hb : b = eta * x) (s : ℝ) (hs : 1 - s ≠ 0)
    (hCu : deriv (deriv C) (x * (1 - s)) - 2 * deriv C (x * (1 - s)) / (x * (1 - s))
      = -eta ^ 2 * (Q (x * (1 - s)) - C (x * (1 - s)))
          / (1 - |(Q (x * (1 - s)) - C (x * (1 - s))) / (x * (1 - s)) ^ 2|)) :
    deriv (deriv (fun y => C (x * (1 - y)))) s
        + 2 * deriv (fun y => C (x * (1 - y))) s / (1 - s)
      = -b ^ 2 * (Q (x * (1 - s)) - C (x * (1 - s)))
          / (1 - |(Q (x * (1 - s)) - C (x * (1 - s))) / (x * (1 - s)) ^ 2|) := by
  have hu : x * (1 - s) ≠ 0 := mul_ne_zero hx hs
  have hCu' : deriv (deriv C) (x * (1 - s))
      = -eta ^ 2 * (Q (x * (1 - s)) - C (x * (1 - s)))
          / (1 - |(Q (x * (1 - s)) - C (x * (1 - s))) / (x * (1 - s)) ^ 2|)
        + 2 * deriv C (x * (1 - s)) / (x * (1 - s)) := by
    linear_combination hCu
  have hcancel : x ^ 2 * (2 * deriv C (x * (1 - s)) / (x * (1 - s)))
      + 2 * (-x * deriv C (x * (1 - s))) / (1 - s) = 0 := by
    field_simp
    ring
  rw [deriv2_reflect C x hd hd2 s, deriv_reflect C x hd s, hCu', hb]
  linear_combination hcancel

#print axioms hasDerivAt_affine
#print axioms hasDerivAt_primitive_pos
#print axioms constraint_green
#print axioms constraint_exists
#print axioms deriv_reflect
#print axioms deriv2_reflect
#print axioms h3_at_s

end QW5Chain5

/-!
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
-/
