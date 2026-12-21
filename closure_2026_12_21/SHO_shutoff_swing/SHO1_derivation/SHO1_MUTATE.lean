/-
SHO1 MUTATED twin of SHO1.lean. Every theorem named *_MUT has one wrong factor, sign or number and MUST fail.
The unmutated theorems are kept so that each twin has the same tools. Original header follows.

SHO1 certificate: action -> static field equation -> mu -> vacuum energy -> kappa(Delta) -> where the law ends.

Lean certifies that the conclusions follow from the premises. It does not certify the premises.
Physical premises appear only as explicit hypotheses, tagged in comments:
  [A]  the static weak-field Lagrangian density  -(1/8 pi G) (|grad Phi|^2 + c^4 J(|grad Phi|^2/c^4))
  [E]  the Einstein (Friedmann) reading of a constant term:  Lambda c^2 = 8 pi G rho
  [K]  the definition of kappa:  a0 = kappa c sqrt(G rho),  a = a0/c^2
  [P1] J = 0 where gravity is Newtonian (new postulate, not in the adopted action)
  [P2] J at zero field is the dark energy
kappa = 1/2 is FITTED. Nothing here derives it.

Build: (cd fable_independent_2026/lean_2026 && lake env lean ../../closure_2026_12_21/SHO_shutoff_swing/SHO1_derivation/SHO1_MUTATE.lean)
-/
import Mathlib

open Real MeasureTheory Set Filter Topology

namespace SHO1

/-! ## Definitions (mathematics only) -/

/-- The adopted interpolating function, x = g/a0. -/
noncomputable def mu (x : ℝ) : ℝ := x / (1 + x)

/-- The adopted function of the action, written in u = sqrt(Y)/a. -/
noncomputable def Jlaw (Λ a u : ℝ) : ℝ := Λ - 2 * a ^ 2 * (u - log (1 + u))

/-- The shape functional up to X:  Delta(X) = 2 Int_0^X x (1 - m(x)) dx, for any m. -/
noncomputable def Delta (m : ℝ → ℝ) (X : ℝ) : ℝ := 2 * ∫ x in (0:ℝ)..X, x * (1 - m x)

/-- A law that ends sharply at x = X: Newtonian (m = 1) from X on. -/
noncomputable def cut (m : ℝ → ℝ) (X x : ℝ) : ℝ := if x < X then m x else 1

/-- Premise [A] as a function of the field gradient p. -/
noncomputable def lag {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    (G c : ℝ) (J : ℝ → ℝ) (p : E) : ℝ :=
  -(1 / (8 * π * G)) * (‖p‖ ^ 2 + c ^ 4 * J (‖p‖ ^ 2 / c ^ 4))

/-! ## Step 1: the static field equation from the Lagrangian -/

section field
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

/-- S1. The first variation of [A] along q is -(1/4 pi G) (1 + J'(Y)) <p, q>. So the field equation is
div[(1 + J_Y) grad Phi] = 4 pi G rho, that is mu = 1 + J_Y. -/
theorem first_variation (G c : ℝ) (J : ℝ → ℝ) (J' : ℝ) (p q : E) (hG : G ≠ 0) (hc : c ≠ 0)
    (hJ : HasDerivAt J J' (‖p‖ ^ 2 / c ^ 4)) :
    HasDerivAt (fun t : ℝ => lag G c J (p + t • q))
      (-(1 / (4 * π * G)) * (1 + J') * inner ℝ p q) 0 := by
  have hline : HasDerivAt (fun t : ℝ => p + t • q) q 0 := by
    simpa using ((hasDerivAt_id (0:ℝ)).smul_const q).const_add p
  have hn : HasDerivAt (fun t : ℝ => ‖p + t • q‖ ^ 2) (2 * inner ℝ p q) 0 := by
    simpa using hline.norm_sq
  have hY : HasDerivAt (fun t : ℝ => ‖p + t • q‖ ^ 2 / c ^ 4) (2 * inner ℝ p q / c ^ 4) 0 :=
    hn.div_const _
  have hJ0 : HasDerivAt J J' ((fun t : ℝ => ‖p + t • q‖ ^ 2 / c ^ 4) 0) := by simpa using hJ
  have h := ((hn.add ((hJ0.comp (0:ℝ) hY).const_mul (c ^ 4))).const_mul (-(1 / (8 * π * G))))
  have hπ := Real.pi_ne_zero
  refine h.congr_deriv ?_
  field_simp
  ring

/-- MUTATED: must fail. -/
theorem first_variation_MUT (G c : ℝ) (J : ℝ → ℝ) (J' : ℝ) (p q : E) (hG : G ≠ 0) (hc : c ≠ 0)
    (hJ : HasDerivAt J J' (‖p‖ ^ 2 / c ^ 4)) :
    HasDerivAt (fun t : ℝ => lag G c J (p + t • q))
      (-(1 / (8 * π * G)) * (1 + J') * inner ℝ p q) 0 := by
  have hline : HasDerivAt (fun t : ℝ => p + t • q) q 0 := by
    simpa using ((hasDerivAt_id (0:ℝ)).smul_const q).const_add p
  have hn : HasDerivAt (fun t : ℝ => ‖p + t • q‖ ^ 2) (2 * inner ℝ p q) 0 := by
    simpa using hline.norm_sq
  have hY : HasDerivAt (fun t : ℝ => ‖p + t • q‖ ^ 2 / c ^ 4) (2 * inner ℝ p q / c ^ 4) 0 :=
    hn.div_const _
  have hJ0 : HasDerivAt J J' ((fun t : ℝ => ‖p + t • q‖ ^ 2 / c ^ 4) 0) := by simpa using hJ
  have h := ((hn.add ((hJ0.comp (0:ℝ) hY).const_mul (c ^ 4))).const_mul (-(1 / (8 * π * G))))
  have hπ := Real.pi_ne_zero
  refine h.congr_deriv ?_
  field_simp
  ring

/-- S2. A constant added to J does not change the first variation (the zero mode). -/
theorem zero_mode (G c C : ℝ) (J : ℝ → ℝ) (J' : ℝ) (p q : E) (hG : G ≠ 0) (hc : c ≠ 0)
    (hJ : HasDerivAt J J' (‖p‖ ^ 2 / c ^ 4)) :
    deriv (fun t : ℝ => lag G c (fun Y => J Y + C) (p + t • q)) 0
      = deriv (fun t : ℝ => lag G c J (p + t • q)) 0 := by
  rw [(first_variation G c J J' p q hG hc hJ).deriv,
    (first_variation G c (fun Y => J Y + C) J' p q hG hc (hJ.add_const C)).deriv]

/-- MUTATED: must fail. -/
theorem zero_mode_MUT (G c C : ℝ) (J : ℝ → ℝ) (J' : ℝ) (p q : E) (hG : G ≠ 0) (hc : c ≠ 0)
    (hJ : HasDerivAt J J' (‖p‖ ^ 2 / c ^ 4)) :
    deriv (fun t : ℝ => lag G c (fun Y => J Y + C * Y) (p + t • q)) 0
      = deriv (fun t : ℝ => lag G c J (p + t • q)) 0 := by
  rw [(first_variation G c J J' p q hG hc hJ).deriv,
    (first_variation G c (fun Y => J Y + C) J' p q hG hc (hJ.add_const C)).deriv]

end field

/-- S3. No rule that reads only J_Y (all the static equation contains) returns J(0).
So [P1] is a real extra premise. -/
theorem no_rule_from_field_equation : ¬ ∃ R : (ℝ → ℝ) → ℝ, ∀ J : ℝ → ℝ, Differentiable ℝ J → R (deriv J) = J 0 := by
  rintro ⟨R, h⟩
  have h0 := h (fun _ => 0) (differentiable_const _)
  have h1 := h (fun _ => 1) (differentiable_const _)
  simp only [deriv_const'] at h0 h1
  linarith

/-- MUTATED: must fail. -/
theorem no_rule_from_field_equation_MUT : ¬ ∃ R : (ℝ → ℝ) → ℝ, ∀ J : ℝ → ℝ, Differentiable ℝ J → R (deriv J) = J 1 - J 0 := by
  rintro ⟨R, h⟩
  have h0 := h (fun _ => 0) (differentiable_const _)
  have h1 := h (fun _ => 1) (differentiable_const _)
  simp only [deriv_const'] at h0 h1
  linarith

/-! ## Step 2: the adopted J gives the adopted mu -/

/-- S4. dJ/du = -2 a^2 u (1 - mu(u)) for the adopted J. -/
theorem Jlaw_deriv_u (Λ a u : ℝ) (hu : 0 < 1 + u) :
    HasDerivAt (Jlaw Λ a) (-2 * a ^ 2 * (u * (1 - mu u))) u := by
  have h1 : HasDerivAt (fun u : ℝ => 1 + u) 1 u := by simpa using (hasDerivAt_id u).const_add 1
  have h2 := h1.log hu.ne'
  have h3 := (((hasDerivAt_id u).sub h2).const_mul (2 * a ^ 2)).const_sub Λ
  refine h3.congr_deriv ?_
  unfold mu
  field_simp
  ring

/-- MUTATED: must fail. -/
theorem Jlaw_deriv_u_MUT (Λ a u : ℝ) (hu : 0 < 1 + u) :
    HasDerivAt (Jlaw Λ a) (2 * a ^ 2 * (u * (1 - mu u))) u := by
  have h1 : HasDerivAt (fun u : ℝ => 1 + u) 1 u := by simpa using (hasDerivAt_id u).const_add 1
  have h2 := h1.log hu.ne'
  have h3 := (((hasDerivAt_id u).sub h2).const_mul (2 * a ^ 2)).const_sub Λ
  refine h3.congr_deriv ?_
  unfold mu
  field_simp
  ring

/-- The change of variable u = sqrt(Y)/a. -/
theorem u_deriv (a Y : ℝ) (hY : 0 < Y) :
    HasDerivAt (fun Y => √Y / a) (1 / (2 * √Y) / a) Y :=
  (Real.hasDerivAt_sqrt hY.ne').div_const a

/-- S5. In the action's own variable: J_Y = -(1 - mu), so 1 + J_Y = mu = u/(1+u). -/
theorem Jlaw_deriv_Y (Λ a Y : ℝ) (ha : 0 < a) (hY : 0 < Y) :
    HasDerivAt (fun Y => Jlaw Λ a (√Y / a)) (-(1 - mu (√Y / a))) Y := by
  have hs := Real.sqrt_pos.mpr hY
  have hu : 0 < 1 + √Y / a := by positivity
  refine ((Jlaw_deriv_u Λ a (√Y / a) hu).comp Y (u_deriv a Y hY)).congr_deriv ?_
  field_simp

/-- MUTATED: must fail. -/
theorem Jlaw_deriv_Y_MUT (Λ a Y : ℝ) (ha : 0 < a) (hY : 0 < Y) :
    HasDerivAt (fun Y => Jlaw Λ a (√Y / a)) ((1 - mu (√Y / a))) Y := by
  have hs := Real.sqrt_pos.mpr hY
  have hu : 0 < 1 + √Y / a := by positivity
  refine ((Jlaw_deriv_u Λ a (√Y / a) hu).comp Y (u_deriv a Y hY)).congr_deriv ?_
  field_simp

/-- S5b. S1 and S5 together: for the adopted J the first variation is -(1/4 pi G) mu(|grad Phi|/a0) <p, q>. -/
theorem adopted_flux {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    (Λ G c a a0 : ℝ) (p q : E) (hG : G ≠ 0) (hc : 0 < c) (h0 : 0 < a0) (ha : a = a0 / c ^ 2) (hp : p ≠ 0) :
    HasDerivAt (fun t : ℝ => lag G c (fun Y => Jlaw Λ a (√Y / a)) (p + t • q))
      (-(1 / (4 * π * G)) * mu (‖p‖ / a0) * inner ℝ p q) 0 := by
  have hn : 0 < ‖p‖ := norm_pos_iff.mpr hp
  have hapos : 0 < a := by rw [ha]; positivity
  have hY : 0 < ‖p‖ ^ 2 / c ^ 4 := by positivity
  have hu : √(‖p‖ ^ 2 / c ^ 4) / a = ‖p‖ / a0 := by
    rw [show ‖p‖ ^ 2 / c ^ 4 = (‖p‖ / c ^ 2) ^ 2 by ring, Real.sqrt_sq (by positivity), ha]
    field_simp
  have h := Jlaw_deriv_Y Λ a _ hapos hY
  rw [hu] at h
  refine (first_variation G c _ _ p q hG hc.ne' h).congr_deriv ?_
  ring

/-- MUTATED: must fail. -/
theorem adopted_flux_MUT {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    (Λ G c a a0 : ℝ) (p q : E) (hG : G ≠ 0) (hc : 0 < c) (h0 : 0 < a0) (ha : a = a0 / c ^ 2) (hp : p ≠ 0) :
    HasDerivAt (fun t : ℝ => lag G c (fun Y => Jlaw Λ a (√Y / a)) (p + t • q))
      (-(1 / (2 * π * G)) * mu (‖p‖ / a0) * inner ℝ p q) 0 := by
  have hn : 0 < ‖p‖ := norm_pos_iff.mpr hp
  have hapos : 0 < a := by rw [ha]; positivity
  have hY : 0 < ‖p‖ ^ 2 / c ^ 4 := by positivity
  have hu : √(‖p‖ ^ 2 / c ^ 4) / a = ‖p‖ / a0 := by
    rw [show ‖p‖ ^ 2 / c ^ 4 = (‖p‖ / c ^ 2) ^ 2 by ring, Real.sqrt_sq (by positivity), ha]
    field_simp
  have h := Jlaw_deriv_Y Λ a _ hapos hY
  rw [hu] at h
  refine (first_variation G c _ _ p q hG hc.ne' h).congr_deriv ?_
  ring

/-- S6. The adopted static equation in one line: mu(g/a0) g = gN is g^2 = gN (g + a0). -/
theorem static_law (g gN a0 : ℝ) (hg : 0 < g) (h0 : 0 < a0) :
    mu (g / a0) * g = gN ↔ g ^ 2 = gN * (g + a0) := by
  have h : mu (g / a0) * g = g ^ 2 / (g + a0) := by
    unfold mu
    field_simp
    ring
  rw [h, div_eq_iff (by positivity)]

/-- MUTATED: must fail. -/
theorem static_law_MUT (g gN a0 : ℝ) (hg : 0 < g) (h0 : 0 < a0) :
    mu (g / a0) * g = gN ↔ g ^ 2 = gN * (g - a0) := by
  have h : mu (g / a0) * g = g ^ 2 / (g + a0) := by
    unfold mu
    field_simp
    ring
  rw [h, div_eq_iff (by positivity)]

/-! ## Step 3: from the field equation back to the vacuum energy -/

/-- S7. For ANY m: if 1 + J_Y = m below the end X and J is continuous, then
J(0) - J(end) = a^2 Delta(X). Fundamental theorem of calculus; m may jump at X. -/
theorem vacuum_difference (m J : ℝ → ℝ) (a X : ℝ) (ha : 0 < a) (hX : 0 ≤ X)
    (hcont : ContinuousOn J (Icc 0 (a ^ 2 * X ^ 2)))
    (hfield : ∀ Y ∈ Ioo 0 (a ^ 2 * X ^ 2), HasDerivAt J (m (√Y / a) - 1) Y)
    (hint : IntervalIntegrable (fun x => x * (1 - m x)) volume 0 X) :
    J 0 - J (a ^ 2 * X ^ 2) = a ^ 2 * Delta m X := by
  have hmaps : MapsTo (fun x : ℝ => a ^ 2 * x ^ 2) (Icc 0 X) (Icc 0 (a ^ 2 * X ^ 2)) := by
    intro x hx
    refine ⟨by positivity, ?_⟩
    have : x ^ 2 ≤ X ^ 2 := pow_le_pow_left₀ hx.1 hx.2 2
    exact mul_le_mul_of_nonneg_left this (by positivity)
  have hc : ContinuousOn (fun x : ℝ => J (a ^ 2 * x ^ 2)) (Icc 0 X) :=
    hcont.comp (by fun_prop) hmaps
  have hd : ∀ x ∈ Ioo 0 X, HasDerivAt (fun x : ℝ => J (a ^ 2 * x ^ 2))
      (-(2 * a ^ 2) * (x * (1 - m x))) x := by
    intro x hx
    have hx0 : 0 < x := hx.1
    have hlt : x ^ 2 < X ^ 2 := pow_lt_pow_left₀ hx.2 hx0.le two_ne_zero
    have hmem : a ^ 2 * x ^ 2 ∈ Ioo 0 (a ^ 2 * X ^ 2) :=
      ⟨by positivity, mul_lt_mul_of_pos_left hlt (by positivity)⟩
    have hroot : √(a ^ 2 * x ^ 2) / a = x := by
      rw [← mul_pow, Real.sqrt_sq (by positivity)]
      field_simp
    have h1 := hfield _ hmem
    rw [hroot] at h1
    have h2 : HasDerivAt (fun x : ℝ => a ^ 2 * x ^ 2) (a ^ 2 * (2 * x)) x := by
      simpa using (hasDerivAt_pow 2 x).const_mul (a ^ 2)
    refine (h1.comp x h2).congr_deriv ?_
    ring
  have key := intervalIntegral.integral_eq_sub_of_hasDerivAt_of_le hX hc hd (hint.const_mul _)
  rw [intervalIntegral.integral_const_mul] at key
  have e : J (a ^ 2 * (0:ℝ) ^ 2) = J 0 := by simp
  simp only [e] at key
  unfold Delta
  linarith

/-- MUTATED: must fail. -/
theorem vacuum_difference_MUT (m J : ℝ → ℝ) (a X : ℝ) (ha : 0 < a) (hX : 0 ≤ X)
    (hcont : ContinuousOn J (Icc 0 (a ^ 2 * X ^ 2)))
    (hfield : ∀ Y ∈ Ioo 0 (a ^ 2 * X ^ 2), HasDerivAt J (m (√Y / a) - 1) Y)
    (hint : IntervalIntegrable (fun x => x * (1 - m x)) volume 0 X) :
    J 0 - J (a ^ 2 * X ^ 2) = 2 * a ^ 2 * Delta m X := by
  have hmaps : MapsTo (fun x : ℝ => a ^ 2 * x ^ 2) (Icc 0 X) (Icc 0 (a ^ 2 * X ^ 2)) := by
    intro x hx
    refine ⟨by positivity, ?_⟩
    have : x ^ 2 ≤ X ^ 2 := pow_le_pow_left₀ hx.1 hx.2 2
    exact mul_le_mul_of_nonneg_left this (by positivity)
  have hc : ContinuousOn (fun x : ℝ => J (a ^ 2 * x ^ 2)) (Icc 0 X) :=
    hcont.comp (by fun_prop) hmaps
  have hd : ∀ x ∈ Ioo 0 X, HasDerivAt (fun x : ℝ => J (a ^ 2 * x ^ 2))
      (-(2 * a ^ 2) * (x * (1 - m x))) x := by
    intro x hx
    have hx0 : 0 < x := hx.1
    have hlt : x ^ 2 < X ^ 2 := pow_lt_pow_left₀ hx.2 hx0.le two_ne_zero
    have hmem : a ^ 2 * x ^ 2 ∈ Ioo 0 (a ^ 2 * X ^ 2) :=
      ⟨by positivity, mul_lt_mul_of_pos_left hlt (by positivity)⟩
    have hroot : √(a ^ 2 * x ^ 2) / a = x := by
      rw [← mul_pow, Real.sqrt_sq (by positivity)]
      field_simp
    have h1 := hfield _ hmem
    rw [hroot] at h1
    have h2 : HasDerivAt (fun x : ℝ => a ^ 2 * x ^ 2) (a ^ 2 * (2 * x)) x := by
      simpa using (hasDerivAt_pow 2 x).const_mul (a ^ 2)
    refine (h1.comp x h2).congr_deriv ?_
    ring
  have key := intervalIntegral.integral_eq_sub_of_hasDerivAt_of_le hX hc hd (hint.const_mul _)
  rw [intervalIntegral.integral_const_mul] at key
  have e : J (a ^ 2 * (0:ℝ) ^ 2) = J 0 := by simp
  simp only [e] at key
  unfold Delta
  linarith

/-- S8. Ending the law sharply at X freezes the shape functional at Delta(X): beyond the end nothing is added. -/
theorem Delta_cut (m : ℝ → ℝ) (X Z : ℝ) (hX : 0 ≤ X) (hZ : X ≤ Z)
    (hint : IntervalIntegrable (fun x => x * (1 - m x)) volume 0 X) :
    Delta (cut m X) Z = Delta m X := by
  have e1 : EqOn (fun x => x * (1 - m x)) (fun x => x * (1 - cut m X x)) (Ioo 0 X) := by
    intro x hx
    simp [cut, hx.2]
  have e2 : EqOn (fun _ : ℝ => (0:ℝ)) (fun x => x * (1 - cut m X x)) (uIcc X Z) := by
    intro x hx
    rw [uIcc_of_le hZ] at hx
    simp [cut, not_lt.mpr hx.1]
  have ae1 : (fun x => x * (1 - m x)) =ᵐ[volume.restrict (uIoc 0 X)] (fun x => x * (1 - cut m X x)) := by
    rw [uIoc_of_le hX, ← restrict_Ioo_eq_restrict_Ioc]
    exact (ae_restrict_iff' measurableSet_Ioo).mpr (Eventually.of_forall e1)
  have i1 : IntervalIntegrable (fun x => x * (1 - cut m X x)) volume 0 X := hint.congr_ae ae1
  have i2 : IntervalIntegrable (fun x => x * (1 - cut m X x)) volume X Z :=
    (intervalIntegrable_const (c := (0:ℝ))).congr (e2.mono uIoc_subset_uIcc)
  have h2 : ∫ x in X..Z, x * (1 - cut m X x) = 0 := by
    rw [← intervalIntegral.integral_congr e2]
    simp
  have h1 : ∫ x in (0:ℝ)..X, x * (1 - cut m X x) = ∫ x in (0:ℝ)..X, x * (1 - m x) := by
    rw [intervalIntegral.integral_of_le hX, intervalIntegral.integral_of_le hX,
      ← restrict_Ioo_eq_restrict_Ioc]
    exact (setIntegral_congr_fun measurableSet_Ioo e1).symm
  unfold Delta
  rw [← intervalIntegral.integral_add_adjacent_intervals i1 i2, h1, h2, add_zero]

/-- MUTATED: must fail. -/
theorem Delta_cut_MUT (m : ℝ → ℝ) (X Z : ℝ) (hX : 0 ≤ X) (hZ : X ≤ Z)
    (hint : IntervalIntegrable (fun x => x * (1 - m x)) volume 0 X) :
    Delta (cut m X) Z = Delta m Z := by
  have e1 : EqOn (fun x => x * (1 - m x)) (fun x => x * (1 - cut m X x)) (Ioo 0 X) := by
    intro x hx
    simp [cut, hx.2]
  have e2 : EqOn (fun _ : ℝ => (0:ℝ)) (fun x => x * (1 - cut m X x)) (uIcc X Z) := by
    intro x hx
    rw [uIcc_of_le hZ] at hx
    simp [cut, not_lt.mpr hx.1]
  have ae1 : (fun x => x * (1 - m x)) =ᵐ[volume.restrict (uIoc 0 X)] (fun x => x * (1 - cut m X x)) := by
    rw [uIoc_of_le hX, ← restrict_Ioo_eq_restrict_Ioc]
    exact (ae_restrict_iff' measurableSet_Ioo).mpr (Eventually.of_forall e1)
  have i1 : IntervalIntegrable (fun x => x * (1 - cut m X x)) volume 0 X := hint.congr_ae ae1
  have i2 : IntervalIntegrable (fun x => x * (1 - cut m X x)) volume X Z :=
    (intervalIntegrable_const (c := (0:ℝ))).congr (e2.mono uIoc_subset_uIcc)
  have h2 : ∫ x in X..Z, x * (1 - cut m X x) = 0 := by
    rw [← intervalIntegral.integral_congr e2]
    simp
  have h1 : ∫ x in (0:ℝ)..X, x * (1 - cut m X x) = ∫ x in (0:ℝ)..X, x * (1 - m x) := by
    rw [intervalIntegral.integral_of_le hX, intervalIntegral.integral_of_le hX,
      ← restrict_Ioo_eq_restrict_Ioc]
    exact (setIntegral_congr_fun measurableSet_Ioo e1).symm
  unfold Delta
  rw [← intervalIntegral.integral_add_adjacent_intervals i1 i2, h1, h2, add_zero]

/-- S9. The sign: if m < 1 below the end, the zero-field state lies ABOVE the Newtonian state. -/
theorem Delta_pos (m : ℝ → ℝ) (X : ℝ) (hX : 0 < X) (hm : ∀ x ∈ Ioo 0 X, m x < 1)
    (hint : IntervalIntegrable (fun x => x * (1 - m x)) volume 0 X) : 0 < Delta m X := by
  have := intervalIntegral.intervalIntegral_pos_of_pos_on hint
    (fun x hx => mul_pos hx.1 (sub_pos.mpr (hm x hx))) hX
  unfold Delta
  linarith

/-- MUTATED: must fail. -/
theorem Delta_pos_MUT (m : ℝ → ℝ) (X : ℝ) (hX : 0 < X) (hm : ∀ x ∈ Ioo 0 X, m x < 1)
    (hint : IntervalIntegrable (fun x => x * (1 - m x)) volume 0 X) : Delta m X < 0 := by
  have := intervalIntegral.intervalIntegral_pos_of_pos_on hint
    (fun x hx => mul_pos hx.1 (sub_pos.mpr (hm x hx))) hX
  unfold Delta
  linarith

/-! ## Step 4: kappa from the shape -/

/-- The bookkeeping of [E], [K]: if the zero-field value is a^2 D then kappa^2 D = 8 pi. -/
theorem kappa_bookkeeping (c G ρ a a0 κ J0 D : ℝ) (hc : 0 < c) (hG : 0 < G) (hρ : 0 < ρ)
    (hE : J0 * c ^ 2 = 8 * π * G * ρ)            -- [E] with [P2]
    (hK : a0 = κ * c * √(G * ρ)) (ha : a = a0 / c ^ 2)   -- [K]
    (hJ : J0 = a ^ 2 * D) : κ ^ 2 * D = 8 * π := by
  have hs : √(G * ρ) ^ 2 = G * ρ := Real.sq_sqrt (by positivity)
  have h : a ^ 2 * c ^ 2 = κ ^ 2 * (G * ρ) := by
    have h1 : a ^ 2 * c ^ 2 = κ ^ 2 * √(G * ρ) ^ 2 := by
      rw [ha, hK]
      field_simp
    rw [h1, hs]
  have h2 : κ ^ 2 * D * (G * ρ) = 8 * π * (G * ρ) := by
    calc κ ^ 2 * D * (G * ρ) = (a ^ 2 * c ^ 2) * D := by rw [h]; ring
      _ = J0 * c ^ 2 := by rw [hJ]; ring
      _ = 8 * π * (G * ρ) := by rw [hE]; ring
  exact mul_right_cancel₀ (by positivity) h2

/-- MUTATED: must fail. -/
theorem kappa_bookkeeping_MUT (c G ρ a a0 κ J0 D : ℝ) (hc : 0 < c) (hG : 0 < G) (hρ : 0 < ρ)
    (hE : J0 * c ^ 2 = 8 * π * G * ρ)            -- [E] with [P2]
    (hK : a0 = κ * c * √(G * ρ)) (ha : a = a0 / c ^ 2)   -- [K]
    (hJ : J0 = a ^ 2 * D) : κ ^ 2 * D = 4 * π := by
  have hs : √(G * ρ) ^ 2 = G * ρ := Real.sq_sqrt (by positivity)
  have h : a ^ 2 * c ^ 2 = κ ^ 2 * (G * ρ) := by
    have h1 : a ^ 2 * c ^ 2 = κ ^ 2 * √(G * ρ) ^ 2 := by
      rw [ha, hK]
      field_simp
    rw [h1, hs]
  have h2 : κ ^ 2 * D * (G * ρ) = 8 * π * (G * ρ) := by
    calc κ ^ 2 * D * (G * ρ) = (a ^ 2 * c ^ 2) * D := by rw [h]; ring
      _ = J0 * c ^ 2 := by rw [hJ]; ring
      _ = 8 * π * (G * ρ) := by rw [hE]; ring
  exact mul_right_cancel₀ (by positivity) h2

/-- S10. MAIN CHAIN, law ending at X. Field equation + [P1] + [P2] + [E] + [K] give kappa^2 = 8 pi / Delta(X). -/
theorem kappa_from_action (m J : ℝ → ℝ) (c G ρ a a0 κ X : ℝ)
    (hc : 0 < c) (hG : 0 < G) (hρ : 0 < ρ) (hκ : 0 < κ) (hX : 0 ≤ X)
    (hcont : ContinuousOn J (Icc 0 (a ^ 2 * X ^ 2)))
    (hfield : ∀ Y ∈ Ioo 0 (a ^ 2 * X ^ 2), HasDerivAt J (m (√Y / a) - 1) Y)   -- mu = 1 + J_Y, from S1
    (hint : IntervalIntegrable (fun x => x * (1 - m x)) volume 0 X)
    (hP1 : J (a ^ 2 * X ^ 2) = 0)                 -- [P1]
    (hP2 : J 0 * c ^ 2 = 8 * π * G * ρ)           -- [P2] with [E]
    (hK : a0 = κ * c * √(G * ρ)) (ha : a = a0 / c ^ 2) :   -- [K]
    κ ^ 2 = 8 * π / Delta m X := by
  have hs : 0 < √(G * ρ) := Real.sqrt_pos.mpr (by positivity)
  have hapos : 0 < a := by rw [ha, hK]; positivity
  have hd := vacuum_difference m J a X hapos hX hcont hfield hint
  rw [hP1, sub_zero] at hd
  have hb := kappa_bookkeeping c G ρ a a0 κ (J 0) (Delta m X) hc hG hρ hP2 hK ha hd
  have hne : Delta m X ≠ 0 := by
    intro h0
    rw [h0, mul_zero] at hb
    linarith [Real.pi_pos]
  rw [eq_div_iff hne, hb]

/-- MUTATED: must fail. -/
theorem kappa_from_action_MUT (m J : ℝ → ℝ) (c G ρ a a0 κ X : ℝ)
    (hc : 0 < c) (hG : 0 < G) (hρ : 0 < ρ) (hκ : 0 < κ) (hX : 0 ≤ X)
    (hcont : ContinuousOn J (Icc 0 (a ^ 2 * X ^ 2)))
    (hfield : ∀ Y ∈ Ioo 0 (a ^ 2 * X ^ 2), HasDerivAt J (m (√Y / a) - 1) Y)   -- mu = 1 + J_Y, from S1
    (hint : IntervalIntegrable (fun x => x * (1 - m x)) volume 0 X)
    (hP1 : J (a ^ 2 * X ^ 2) = 0)                 -- [P1]
    (hP2 : J 0 * c ^ 2 = 8 * π * G * ρ)           -- [P2] with [E]
    (hK : a0 = κ * c * √(G * ρ)) (ha : a = a0 / c ^ 2) :   -- [K]
    κ ^ 2 = 4 * π / Delta m X := by
  have hs : 0 < √(G * ρ) := Real.sqrt_pos.mpr (by positivity)
  have hapos : 0 < a := by rw [ha, hK]; positivity
  have hd := vacuum_difference m J a X hapos hX hcont hfield hint
  rw [hP1, sub_zero] at hd
  have hb := kappa_bookkeeping c G ρ a a0 κ (J 0) (Delta m X) hc hG hρ hP2 hK ha hd
  have hne : Delta m X ≠ 0 := by
    intro h0
    rw [h0, mul_zero] at hb
    linarith [Real.pi_pos]
  rw [eq_div_iff hne, hb]

/-- S11. MAIN CHAIN, law without an end: the same with J -> 0 at large field and Delta(X) -> D. -/
theorem kappa_from_action_tail (m J : ℝ → ℝ) (c G ρ a a0 κ D : ℝ)
    (hc : 0 < c) (hG : 0 < G) (hρ : 0 < ρ) (hκ : 0 < κ)
    (hcont : ContinuousOn J (Ici 0))
    (hfield : ∀ Y, 0 < Y → HasDerivAt J (m (√Y / a) - 1) Y)
    (hint : ∀ X, 0 ≤ X → IntervalIntegrable (fun x => x * (1 - m x)) volume 0 X)
    (hD : Tendsto (Delta m) atTop (𝓝 D))          -- the shape functional is finite
    (hP1 : Tendsto J atTop (𝓝 0))                 -- [P1]
    (hP2 : J 0 * c ^ 2 = 8 * π * G * ρ)           -- [P2] with [E]
    (hK : a0 = κ * c * √(G * ρ)) (ha : a = a0 / c ^ 2) :   -- [K]
    κ ^ 2 = 8 * π / D := by
  have hs : 0 < √(G * ρ) := Real.sqrt_pos.mpr (by positivity)
  have hapos : 0 < a := by rw [ha, hK]; positivity
  have hsq : Tendsto (fun X : ℝ => a ^ 2 * X ^ 2) atTop atTop :=
    (tendsto_pow_atTop two_ne_zero).const_mul_atTop (by positivity)
  have hl : Tendsto (fun X : ℝ => J 0 - J (a ^ 2 * X ^ 2)) atTop (𝓝 (J 0 - 0)) :=
    tendsto_const_nhds.sub (hP1.comp hsq)
  have hr : Tendsto (fun X : ℝ => a ^ 2 * Delta m X) atTop (𝓝 (a ^ 2 * D)) := hD.const_mul _
  have heq : (fun X : ℝ => J 0 - J (a ^ 2 * X ^ 2)) =ᶠ[atTop] fun X => a ^ 2 * Delta m X := by
    filter_upwards [eventually_ge_atTop (0:ℝ)] with X hX
    exact vacuum_difference m J a X hapos hX (hcont.mono Icc_subset_Ici_self)
      (fun Y hY => hfield Y hY.1) (hint X hX)
  have hd : J 0 = a ^ 2 * D := by
    have := tendsto_nhds_unique (hl.congr' heq) hr
    simpa using this
  have hb := kappa_bookkeeping c G ρ a a0 κ (J 0) D hc hG hρ hP2 hK ha hd
  have hne : D ≠ 0 := by
    intro h0
    rw [h0, mul_zero] at hb
    linarith [Real.pi_pos]
  rw [eq_div_iff hne, hb]

/-- MUTATED: must fail. -/
theorem kappa_from_action_tail_MUT (m J : ℝ → ℝ) (c G ρ a a0 κ D : ℝ)
    (hc : 0 < c) (hG : 0 < G) (hρ : 0 < ρ) (hκ : 0 < κ)
    (hcont : ContinuousOn J (Ici 0))
    (hfield : ∀ Y, 0 < Y → HasDerivAt J (m (√Y / a) - 1) Y)
    (hint : ∀ X, 0 ≤ X → IntervalIntegrable (fun x => x * (1 - m x)) volume 0 X)
    (hD : Tendsto (Delta m) atTop (𝓝 D))          -- the shape functional is finite
    (hP1 : Tendsto J atTop (𝓝 0))                 -- [P1]
    (hP2 : J 0 * c ^ 2 = 8 * π * G * ρ)           -- [P2] with [E]
    (hK : a0 = κ * c * √(G * ρ)) (ha : a = a0 / c ^ 2) :   -- [K]
    κ ^ 2 = 4 * π / D := by
  have hs : 0 < √(G * ρ) := Real.sqrt_pos.mpr (by positivity)
  have hapos : 0 < a := by rw [ha, hK]; positivity
  have hsq : Tendsto (fun X : ℝ => a ^ 2 * X ^ 2) atTop atTop :=
    (tendsto_pow_atTop two_ne_zero).const_mul_atTop (by positivity)
  have hl : Tendsto (fun X : ℝ => J 0 - J (a ^ 2 * X ^ 2)) atTop (𝓝 (J 0 - 0)) :=
    tendsto_const_nhds.sub (hP1.comp hsq)
  have hr : Tendsto (fun X : ℝ => a ^ 2 * Delta m X) atTop (𝓝 (a ^ 2 * D)) := hD.const_mul _
  have heq : (fun X : ℝ => J 0 - J (a ^ 2 * X ^ 2)) =ᶠ[atTop] fun X => a ^ 2 * Delta m X := by
    filter_upwards [eventually_ge_atTop (0:ℝ)] with X hX
    exact vacuum_difference m J a X hapos hX (hcont.mono Icc_subset_Ici_self)
      (fun Y hY => hfield Y hY.1) (hint X hX)
  have hd : J 0 = a ^ 2 * D := by
    have := tendsto_nhds_unique (hl.congr' heq) hr
    simpa using this
  have hb := kappa_bookkeeping c G ρ a a0 κ (J 0) D hc hG hρ hP2 hK ha hd
  have hne : D ≠ 0 := by
    intro h0
    rw [h0, mul_zero] at hb
    linarith [Real.pi_pos]
  rw [eq_div_iff hne, hb]

/-- S12. kappa = 1/2 is the same statement as Delta = 32 pi. -/
theorem kappa_half_iff (κ D : ℝ) (hκ : 0 < κ) (h : κ ^ 2 * D = 8 * π) : κ = 1 / 2 ↔ D = 32 * π := by
  constructor
  · intro hk
    rw [hk] at h
    linarith
  · intro hD
    rw [hD] at h
    have hπ := Real.pi_pos
    have h2 : (κ - 1 / 2) * (κ + 1 / 2) = 0 := by
      have : (κ ^ 2 - 1 / 4) * (32 * π) = 0 := by linarith
      rcases mul_eq_zero.mp this with h3 | h3
      · linarith [h3, show (κ - 1 / 2) * (κ + 1 / 2) = κ ^ 2 - 1 / 4 by ring]
      · linarith
    rcases mul_eq_zero.mp h2 with h3 | h3 <;> linarith

/-- MUTATED: must fail. -/
theorem kappa_half_iff_MUT (κ D : ℝ) (hκ : 0 < κ) (h : κ ^ 2 * D = 8 * π) : κ = 1 / 2 ↔ D = 16 * π := by
  constructor
  · intro hk
    rw [hk] at h
    linarith
  · intro hD
    rw [hD] at h
    have hπ := Real.pi_pos
    have h2 : (κ - 1 / 2) * (κ + 1 / 2) = 0 := by
      have : (κ ^ 2 - 1 / 4) * (32 * π) = 0 := by linarith
      rcases mul_eq_zero.mp this with h3 | h3
      · linarith [h3, show (κ - 1 / 2) * (κ + 1 / 2) = κ ^ 2 - 1 / 4 by ring]
      · linarith
    rcases mul_eq_zero.mp h2 with h3 | h3 <;> linarith

/-! ## Step 5: the adopted function, and where it must end -/

theorem mu_integrable (X : ℝ) (hX : 0 ≤ X) :
    IntervalIntegrable (fun x => x * (1 - mu x)) volume 0 X := by
  apply ContinuousOn.intervalIntegrable
  rw [uIcc_of_le hX]
  intro x hx
  have : (1 + x) ≠ 0 := by linarith [hx.1]
  unfold mu
  exact ContinuousAt.continuousWithinAt (by fun_prop (disch := assumption))

/-- S13. Delta(X) = 2 (X - ln(1+X)) for the adopted function. -/
theorem Delta_mu (X : ℝ) (hX : 0 ≤ X) : Delta mu X = 2 * (X - log (1 + X)) := by
  have hd : ∀ x ∈ uIcc 0 X, HasDerivAt (Jlaw 0 1) (-2 * 1 ^ 2 * (x * (1 - mu x))) x := by
    intro x hx
    rw [uIcc_of_le hX] at hx
    exact Jlaw_deriv_u 0 1 x (by linarith [hx.1])
  have h := intervalIntegral.integral_eq_sub_of_hasDerivAt hd ((mu_integrable X hX).const_mul _)
  rw [intervalIntegral.integral_const_mul] at h
  unfold Jlaw at h
  simp only [add_zero, log_one] at h
  unfold Delta
  linarith

/-- MUTATED: must fail. -/
theorem Delta_mu_MUT (X : ℝ) (hX : 0 ≤ X) : Delta mu X = 2 * (X + log (1 + X)) := by
  have hd : ∀ x ∈ uIcc 0 X, HasDerivAt (Jlaw 0 1) (-2 * 1 ^ 2 * (x * (1 - mu x))) x := by
    intro x hx
    rw [uIcc_of_le hX] at hx
    exact Jlaw_deriv_u 0 1 x (by linarith [hx.1])
  have h := intervalIntegral.integral_eq_sub_of_hasDerivAt hd ((mu_integrable X hX).const_mul _)
  rw [intervalIntegral.integral_const_mul] at h
  unfold Jlaw at h
  simp only [add_zero, log_one] at h
  unfold Delta
  linarith

/-- The end function f(X) = X - ln(1+X) is strictly increasing on X >= 0. -/
theorem f_strictMono : StrictMonoOn (fun X : ℝ => X - log (1 + X)) (Ici 0) := by
  intro x hx y hy hxy
  have hx0 : (0:ℝ) ≤ x := hx
  have h1 : 0 < 1 + x := by linarith
  have h2 : 0 < 1 + y := by linarith
  have hne : (1 + y) / (1 + x) ≠ 1 := by
    intro h
    rw [div_eq_one_iff_eq h1.ne'] at h
    linarith
  have h := Real.log_lt_sub_one_of_pos (div_pos h2 h1) hne
  rw [Real.log_div h2.ne' h1.ne'] at h
  have h3 : (1 + y) / (1 + x) - 1 ≤ y - x := by
    rw [div_sub_one h1.ne', div_le_iff₀ h1]
    nlinarith
  simp only
  linarith

/-- MUTATED: must fail. -/
theorem f_strictMono_MUT : StrictAntiOn (fun X : ℝ => X - log (1 + X)) (Ici 0) := by
  intro x hx y hy hxy
  have hx0 : (0:ℝ) ≤ x := hx
  have h1 : 0 < 1 + x := by linarith
  have h2 : 0 < 1 + y := by linarith
  have hne : (1 + y) / (1 + x) ≠ 1 := by
    intro h
    rw [div_eq_one_iff_eq h1.ne'] at h
    linarith
  have h := Real.log_lt_sub_one_of_pos (div_pos h2 h1) hne
  rw [Real.log_div h2.ne' h1.ne'] at h
  have h3 : (1 + y) / (1 + x) - 1 ≤ y - x := by
    rw [div_sub_one h1.ne', div_le_iff₀ h1]
    nlinarith
  simp only
  linarith

/-- ln(1+X) <= X/2 + 1, a crude bound used for the limits. -/
theorem f_lower (X : ℝ) (hX : 0 ≤ X) : X / 2 - 1 ≤ X - log (1 + X) := by
  have h := Real.log_le_sub_one_of_pos (show (0:ℝ) < (1 + X) / 2 by linarith)
  rw [Real.log_div (by linarith) two_ne_zero] at h
  linarith [Real.log_two_lt_d9]

/-- S14. Delta(X) -> infinity: the uncut adopted law has an infinite shape functional. -/
theorem Delta_mu_unbounded : Tendsto (Delta mu) atTop atTop := by
  have h1 : Tendsto (fun X : ℝ => X - 2) atTop atTop := tendsto_atTop_add_const_right _ _ tendsto_id
  refine tendsto_atTop_mono' _ ?_ h1
  filter_upwards [eventually_ge_atTop (0:ℝ)] with X hX
  rw [Delta_mu X hX]
  linarith [f_lower X hX]

/-- MUTATED: must fail. -/
theorem Delta_mu_unbounded_MUT : Tendsto (Delta mu) atTop atBot := by
  have h1 : Tendsto (fun X : ℝ => X - 2) atTop atTop := tendsto_atTop_add_const_right _ _ tendsto_id
  refine tendsto_atTop_mono' _ ?_ h1
  filter_upwards [eventually_ge_atTop (0:ℝ)] with X hX
  rw [Delta_mu X hX]
  linarith [f_lower X hX]

/-- S15. For the uncut adopted J no choice of the constant makes J finite at the Newtonian end:
[P1] cannot hold without an end. -/
theorem uncut_has_no_vacuum (Λ a : ℝ) (ha : 0 < a) : ¬ ∃ L, Tendsto (Jlaw Λ a) atTop (𝓝 L) := by
  rintro ⟨L, hL⟩
  have h1 : Tendsto (fun X => a ^ 2 * Delta mu X) atTop atTop :=
    Delta_mu_unbounded.const_mul_atTop (by positivity)
  have h2 : Tendsto (fun X => Λ - Jlaw Λ a X) atTop (𝓝 (Λ - L)) := tendsto_const_nhds.sub hL
  refine not_tendsto_nhds_of_tendsto_atTop h1 (Λ - L) (h2.congr' ?_)
  filter_upwards [eventually_ge_atTop (0:ℝ)] with X hX
  rw [Delta_mu X hX]
  unfold Jlaw
  ring

/-- MUTATED: must fail. -/
theorem uncut_has_no_vacuum_MUT (Λ a : ℝ) (ha : 0 < a) : ∃ L, Tendsto (Jlaw Λ a) atTop (𝓝 L) := by
  rintro ⟨L, hL⟩
  have h1 : Tendsto (fun X => a ^ 2 * Delta mu X) atTop atTop :=
    Delta_mu_unbounded.const_mul_atTop (by positivity)
  have h2 : Tendsto (fun X => Λ - Jlaw Λ a X) atTop (𝓝 (Λ - L)) := tendsto_const_nhds.sub hL
  refine not_tendsto_nhds_of_tendsto_atTop h1 (Λ - L) (h2.congr' ?_)
  filter_upwards [eventually_ge_atTop (0:ℝ)] with X hX
  rw [Delta_mu X hX]
  unfold Jlaw
  ring

/-- S16. THE TRADE. For every kappa > 0 there is exactly one end X > 0. -/
theorem every_kappa_one_end (κ : ℝ) (hκ : 0 < κ) : ∃! X : ℝ, 0 < X ∧ κ ^ 2 * Delta mu X = 8 * π := by
  have hπ := Real.pi_pos
  set T : ℝ := 4 * π / κ ^ 2 with hT
  have hTpos : 0 < T := by positivity
  have hiff : ∀ X : ℝ, 0 ≤ X → (κ ^ 2 * Delta mu X = 8 * π ↔ X - log (1 + X) = T) := by
    intro X hX
    rw [Delta_mu X hX, hT, eq_div_iff (by positivity)]
    constructor <;> intro h <;> linarith
  have hcont : ContinuousOn (fun X : ℝ => X - log (1 + X)) (Icc 0 (2 * T + 2)) := by
    intro x hx
    have : (1 + x) ≠ 0 := by linarith [hx.1]
    exact ContinuousAt.continuousWithinAt (by fun_prop (disch := assumption))
  have hB : (0:ℝ) ≤ 2 * T + 2 := by linarith
  have hmem : T ∈ Icc ((fun X : ℝ => X - log (1 + X)) 0) ((fun X : ℝ => X - log (1 + X)) (2 * T + 2)) := by
    refine ⟨by simpa using hTpos.le, ?_⟩
    have := f_lower (2 * T + 2) hB
    simp only
    linarith
  obtain ⟨X, hX, hfX⟩ := intermediate_value_Icc hB hcont hmem
  have hXpos : 0 < X := by
    rcases hX.1.lt_or_eq with h | h
    · exact h
    · rw [← h] at hfX
      simp at hfX
      linarith
  refine ⟨X, ⟨hXpos, (hiff X hXpos.le).mpr hfX⟩, ?_⟩
  rintro Z ⟨hZ, hfZ⟩
  exact f_strictMono.injOn (show Z ∈ Ici (0:ℝ) from hZ.le) (show X ∈ Ici (0:ℝ) from hXpos.le)
    (((hiff Z hZ.le).mp hfZ).trans hfX.symm)

/-- MUTATED: must fail. -/
theorem every_kappa_one_end_MUT (κ : ℝ) (hκ : 0 < κ) : ∃! X : ℝ, 1 < X ∧ κ ^ 2 * Delta mu X = 8 * π := by
  have hπ := Real.pi_pos
  set T : ℝ := 4 * π / κ ^ 2 with hT
  have hTpos : 0 < T := by positivity
  have hiff : ∀ X : ℝ, 0 ≤ X → (κ ^ 2 * Delta mu X = 8 * π ↔ X - log (1 + X) = T) := by
    intro X hX
    rw [Delta_mu X hX, hT, eq_div_iff (by positivity)]
    constructor <;> intro h <;> linarith
  have hcont : ContinuousOn (fun X : ℝ => X - log (1 + X)) (Icc 0 (2 * T + 2)) := by
    intro x hx
    have : (1 + x) ≠ 0 := by linarith [hx.1]
    exact ContinuousAt.continuousWithinAt (by fun_prop (disch := assumption))
  have hB : (0:ℝ) ≤ 2 * T + 2 := by linarith
  have hmem : T ∈ Icc ((fun X : ℝ => X - log (1 + X)) 0) ((fun X : ℝ => X - log (1 + X)) (2 * T + 2)) := by
    refine ⟨by simpa using hTpos.le, ?_⟩
    have := f_lower (2 * T + 2) hB
    simp only
    linarith
  obtain ⟨X, hX, hfX⟩ := intermediate_value_Icc hB hcont hmem
  have hXpos : 0 < X := by
    rcases hX.1.lt_or_eq with h | h
    · exact h
    · rw [← h] at hfX
      simp at hfX
      linarith
  refine ⟨X, ⟨hXpos, (hiff X hXpos.le).mpr hfX⟩, ?_⟩
  rintro Z ⟨hZ, hfZ⟩
  exact f_strictMono.injOn (show Z ∈ Ici (0:ℝ) from hZ.le) (show X ∈ Ici (0:ℝ) from hXpos.le)
    (((hiff Z hZ.le).mp hfZ).trans hfX.symm)

/-- S17. NO SELECTION, at the level of the premises. For every kappa > 0 and all c, G, rho > 0 there is an end X
and a J that satisfy every premise of S10 with the adopted mu. So the premises do not fix kappa. -/
theorem premises_select_nothing (κ c G ρ : ℝ) (hκ : 0 < κ) (hc : 0 < c) (hG : 0 < G) (hρ : 0 < ρ) :
    ∃ (X a a0 : ℝ) (J : ℝ → ℝ), 0 < X ∧ 0 < a ∧ a0 = κ * c * √(G * ρ) ∧ a = a0 / c ^ 2 ∧
      ContinuousOn J (Icc 0 (a ^ 2 * X ^ 2)) ∧
      (∀ Y ∈ Ioo 0 (a ^ 2 * X ^ 2), HasDerivAt J (mu (√Y / a) - 1) Y) ∧
      J (a ^ 2 * X ^ 2) = 0 ∧ J 0 * c ^ 2 = 8 * π * G * ρ := by
  obtain ⟨X, ⟨hX, hk⟩, -⟩ := every_kappa_one_end κ hκ
  have hs : 0 < √(G * ρ) := Real.sqrt_pos.mpr (by positivity)
  have hs2 : √(G * ρ) ^ 2 = G * ρ := Real.sq_sqrt (by positivity)
  set a : ℝ := κ * c * √(G * ρ) / c ^ 2 with ha
  have hapos : 0 < a := by positivity
  have hD := Delta_mu X hX.le
  have hroot : √(a ^ 2 * X ^ 2) / a = X := by
    rw [← mul_pow, Real.sqrt_sq (by positivity)]
    field_simp
  refine ⟨X, a, _, fun Y => Jlaw (a ^ 2 * Delta mu X) a (√Y / a), hX, hapos, rfl, ha, ?_, ?_, ?_, ?_⟩
  · intro Y hY
    have h1 : (1 + √Y / a) ≠ 0 := by positivity
    unfold Jlaw
    exact ContinuousAt.continuousWithinAt (by fun_prop (disch := assumption))
  · intro Y hY
    refine (Jlaw_deriv_Y (a ^ 2 * Delta mu X) a Y hapos hY.1).congr_deriv ?_
    ring
  · simp only [hroot]
    unfold Jlaw
    rw [hD]
    ring
  · have h0 : Jlaw (a ^ 2 * Delta mu X) a (√0 / a) = a ^ 2 * Delta mu X := by simp [Jlaw]
    simp only [h0]
    have h2 : a ^ 2 * c ^ 2 = κ ^ 2 * (G * ρ) := by
      have h1 : a ^ 2 * c ^ 2 = κ ^ 2 * √(G * ρ) ^ 2 := by
        rw [ha]
        field_simp
      rw [h1, hs2]
    calc a ^ 2 * Delta mu X * c ^ 2 = (a ^ 2 * c ^ 2) * Delta mu X := by ring
      _ = (κ ^ 2 * Delta mu X) * (G * ρ) := by rw [h2]; ring
      _ = 8 * π * G * ρ := by rw [hk]; ring

/-- MUTATED: must fail. -/
theorem premises_select_nothing_MUT (κ c G ρ : ℝ) (hκ : 0 < κ) (hc : 0 < c) (hG : 0 < G) (hρ : 0 < ρ) :
    ∃ (X a a0 : ℝ) (J : ℝ → ℝ), 0 < X ∧ 0 < a ∧ a0 = κ * c * √(G * ρ) ∧ a = a0 / c ^ 2 ∧
      ContinuousOn J (Icc 0 (a ^ 2 * X ^ 2)) ∧
      (∀ Y ∈ Ioo 0 (a ^ 2 * X ^ 2), HasDerivAt J (mu (√Y / a) - 1) Y) ∧
      J (a ^ 2 * X ^ 2) = 0 ∧ J 0 * c ^ 2 = 4 * π * G * ρ := by
  obtain ⟨X, ⟨hX, hk⟩, -⟩ := every_kappa_one_end κ hκ
  have hs : 0 < √(G * ρ) := Real.sqrt_pos.mpr (by positivity)
  have hs2 : √(G * ρ) ^ 2 = G * ρ := Real.sq_sqrt (by positivity)
  set a : ℝ := κ * c * √(G * ρ) / c ^ 2 with ha
  have hapos : 0 < a := by positivity
  have hD := Delta_mu X hX.le
  have hroot : √(a ^ 2 * X ^ 2) / a = X := by
    rw [← mul_pow, Real.sqrt_sq (by positivity)]
    field_simp
  refine ⟨X, a, _, fun Y => Jlaw (a ^ 2 * Delta mu X) a (√Y / a), hX, hapos, rfl, ha, ?_, ?_, ?_, ?_⟩
  · intro Y hY
    have h1 : (1 + √Y / a) ≠ 0 := by positivity
    unfold Jlaw
    exact ContinuousAt.continuousWithinAt (by fun_prop (disch := assumption))
  · intro Y hY
    refine (Jlaw_deriv_Y (a ^ 2 * Delta mu X) a Y hapos hY.1).congr_deriv ?_
    ring
  · simp only [hroot]
    unfold Jlaw
    rw [hD]
    ring
  · have h0 : Jlaw (a ^ 2 * Delta mu X) a (√0 / a) = a ^ 2 * Delta mu X := by simp [Jlaw]
    simp only [h0]
    have h2 : a ^ 2 * c ^ 2 = κ ^ 2 * (G * ρ) := by
      have h1 : a ^ 2 * c ^ 2 = κ ^ 2 * √(G * ρ) ^ 2 := by
        rw [ha]
        field_simp
      rw [h1, hs2]
    calc a ^ 2 * Delta mu X * c ^ 2 = (a ^ 2 * c ^ 2) * Delta mu X := by ring
      _ = (κ ^ 2 * Delta mu X) * (G * ρ) := by rw [h2]; ring
      _ = 8 * π * G * ρ := by rw [hk]; ring

/-! ## Step 6: numbers -/

theorem exp_nat_bounds (n : ℕ) : (2.7182818283 : ℝ) ^ n ≤ exp n ∧ exp n ≤ (2.7182818286 : ℝ) ^ n := by
  have h : exp (n : ℝ) = exp 1 ^ n := by rw [← Real.exp_nat_mul, mul_one]
  rw [h]
  exact ⟨pow_le_pow_left₀ (by norm_num) Real.exp_one_gt_d9.le n,
    pow_le_pow_left₀ (exp_pos 1).le Real.exp_one_lt_d9.le n⟩

/-- S18. kappa = 1/2 puts the end at 54.27 < X < 54.29. -/
theorem end_at_half (X : ℝ) (hX : 0 < X) (h : (1 / 2 : ℝ) ^ 2 * Delta mu X = 8 * π) :
    54.27 < X ∧ X < 54.29 := by
  rw [Delta_mu X hX.le] at h
  have hf : X - log (1 + X) = 16 * π := by linarith
  have hp1 := Real.pi_gt_d6
  have hp2 := Real.pi_lt_d6
  have e4 := exp_nat_bounds 4
  have L1 : (4.005 : ℝ) < log (1 + 54.27) := by
    rw [Real.lt_log_iff_exp_lt (by norm_num)]
    have h1 : exp (4.005 : ℝ) = exp (4 : ℕ) * exp 0.005 := by rw [← exp_add]; norm_num
    have h2 : exp (0.005 : ℝ) ≤ 1 / (1 - 0.005) := Real.exp_bound_div_one_sub_of_interval (by norm_num) (by norm_num)
    rw [h1]
    calc exp (4 : ℕ) * exp 0.005 ≤ (2.7182818286 : ℝ) ^ 4 * (1 / (1 - 0.005)) :=
          mul_le_mul e4.2 h2 (exp_pos _).le (by positivity)
      _ < 1 + 54.27 := by norm_num
  have L2 : log (1 + 54.29) < (4.024 : ℝ) := by
    rw [Real.log_lt_iff_lt_exp (by norm_num)]
    have h1 : exp (4.024 : ℝ) = exp (4 : ℕ) * exp 0.024 := by rw [← exp_add]; norm_num
    have h2 : (0.024 : ℝ) + 1 ≤ exp 0.024 := Real.add_one_le_exp _
    rw [h1]
    calc (1 + 54.29 : ℝ) < (2.7182818283 : ℝ) ^ 4 * (0.024 + 1) := by norm_num
      _ ≤ exp (4 : ℕ) * exp 0.024 := mul_le_mul e4.1 h2 (by norm_num) (exp_pos _).le
  constructor
  · rw [← f_strictMono.lt_iff_lt (show (54.27 : ℝ) ∈ Ici 0 by norm_num [mem_Ici]) (show X ∈ Ici (0:ℝ) from hX.le)]
    linarith
  · rw [← f_strictMono.lt_iff_lt (show X ∈ Ici (0:ℝ) from hX.le) (show (54.29 : ℝ) ∈ Ici 0 by norm_num [mem_Ici])]
    linarith

/-- MUTATED: must fail. -/
theorem end_at_half_MUT (X : ℝ) (hX : 0 < X) (h : (1 / 2 : ℝ) ^ 2 * Delta mu X = 8 * π) :
    54.28 < X ∧ X < 54.29 := by
  rw [Delta_mu X hX.le] at h
  have hf : X - log (1 + X) = 16 * π := by linarith
  have hp1 := Real.pi_gt_d6
  have hp2 := Real.pi_lt_d6
  have e4 := exp_nat_bounds 4
  have L1 : (4.005 : ℝ) < log (1 + 54.27) := by
    rw [Real.lt_log_iff_exp_lt (by norm_num)]
    have h1 : exp (4.005 : ℝ) = exp (4 : ℕ) * exp 0.005 := by rw [← exp_add]; norm_num
    have h2 : exp (0.005 : ℝ) ≤ 1 / (1 - 0.005) := Real.exp_bound_div_one_sub_of_interval (by norm_num) (by norm_num)
    rw [h1]
    calc exp (4 : ℕ) * exp 0.005 ≤ (2.7182818286 : ℝ) ^ 4 * (1 / (1 - 0.005)) :=
          mul_le_mul e4.2 h2 (exp_pos _).le (by positivity)
      _ < 1 + 54.27 := by norm_num
  have L2 : log (1 + 54.29) < (4.024 : ℝ) := by
    rw [Real.log_lt_iff_lt_exp (by norm_num)]
    have h1 : exp (4.024 : ℝ) = exp (4 : ℕ) * exp 0.024 := by rw [← exp_add]; norm_num
    have h2 : (0.024 : ℝ) + 1 ≤ exp 0.024 := Real.add_one_le_exp _
    rw [h1]
    calc (1 + 54.29 : ℝ) < (2.7182818283 : ℝ) ^ 4 * (0.024 + 1) := by norm_num
      _ ≤ exp (4 : ℕ) * exp 0.024 := mul_le_mul e4.1 h2 (by norm_num) (exp_pos _).le
  constructor
  · rw [← f_strictMono.lt_iff_lt (show (54.27 : ℝ) ∈ Ici 0 by norm_num [mem_Ici]) (show X ∈ Ici (0:ℝ) from hX.le)]
    linarith
  · rw [← f_strictMono.lt_iff_lt (show X ∈ Ici (0:ℝ) from hX.le) (show (54.29 : ℝ) ∈ Ici 0 by norm_num [mem_Ici])]
    linarith

/-- S19. The measured window 0.47 <= kappa <= 0.71 puts the end at 28 < X < 62. -/
theorem end_window (κ X : ℝ) (hX : 0 < X) (h1 : 0.47 ≤ κ) (h2 : κ ≤ 0.71)
    (h : κ ^ 2 * Delta mu X = 8 * π) : 28 < X ∧ X < 62 := by
  rw [Delta_mu X hX.le] at h
  have hp1 := Real.pi_gt_d6
  have hp2 := Real.pi_lt_d6
  have hf : κ ^ 2 * (X - log (1 + X)) = 4 * π := by linarith
  have k1 : (0.2209 : ℝ) ≤ κ ^ 2 := by nlinarith
  have k2 : κ ^ 2 ≤ (0.5041 : ℝ) := by nlinarith
  have hfpos : 0 < X - log (1 + X) := by
    have := f_strictMono (show (0:ℝ) ∈ Ici 0 by simp) (show X ∈ Ici (0:ℝ) from hX.le) hX
    simpa using this
  have F1 : (24.9 : ℝ) < X - log (1 + X) := by nlinarith
  have F2 : X - log (1 + X) < (56.9 : ℝ) := by nlinarith
  have L1 : (3.2 : ℝ) < log (1 + 28) := by
    rw [Real.lt_log_iff_exp_lt (by norm_num)]
    have h1 : exp (3.2 : ℝ) = exp (3 : ℕ) * exp 0.2 := by rw [← exp_add]; norm_num
    have h2 : exp (0.2 : ℝ) ≤ 1 / (1 - 0.2) := Real.exp_bound_div_one_sub_of_interval (by norm_num) (by norm_num)
    rw [h1]
    calc exp (3 : ℕ) * exp 0.2 ≤ (2.7182818286 : ℝ) ^ 3 * (1 / (1 - 0.2)) :=
          mul_le_mul (exp_nat_bounds 3).2 h2 (exp_pos _).le (by positivity)
      _ < 1 + 28 := by norm_num
  have L2 : log (1 + 62) < (5 : ℝ) := by
    rw [Real.log_lt_iff_lt_exp (by norm_num)]
    calc (1 + 62 : ℝ) < (2.7182818283 : ℝ) ^ 5 := by norm_num
      _ ≤ exp (5 : ℕ) := (exp_nat_bounds 5).1
      _ = exp 5 := by norm_num
  have key : (28 : ℝ) - log (1 + 28) < X - log (1 + X) := by
    generalize log (1 + 28) = l at L1 ⊢
    generalize X - log (1 + X) = f at F1 ⊢
    linarith
  constructor
  · rw [← f_strictMono.lt_iff_lt (show (28 : ℝ) ∈ Ici 0 by norm_num [mem_Ici]) (show X ∈ Ici (0:ℝ) from hX.le)]
    exact key
  · rw [← f_strictMono.lt_iff_lt (show X ∈ Ici (0:ℝ) from hX.le) (show (62 : ℝ) ∈ Ici 0 by norm_num [mem_Ici])]
    linarith

/-- MUTATED: must fail. -/
theorem end_window_MUT (κ X : ℝ) (hX : 0 < X) (h1 : 0.47 ≤ κ) (h2 : κ ≤ 0.71)
    (h : κ ^ 2 * Delta mu X = 8 * π) : 29 < X ∧ X < 62 := by
  rw [Delta_mu X hX.le] at h
  have hp1 := Real.pi_gt_d6
  have hp2 := Real.pi_lt_d6
  have hf : κ ^ 2 * (X - log (1 + X)) = 4 * π := by linarith
  have k1 : (0.2209 : ℝ) ≤ κ ^ 2 := by nlinarith
  have k2 : κ ^ 2 ≤ (0.5041 : ℝ) := by nlinarith
  have hfpos : 0 < X - log (1 + X) := by
    have := f_strictMono (show (0:ℝ) ∈ Ici 0 by simp) (show X ∈ Ici (0:ℝ) from hX.le) hX
    simpa using this
  have F1 : (24.9 : ℝ) < X - log (1 + X) := by nlinarith
  have F2 : X - log (1 + X) < (56.9 : ℝ) := by nlinarith
  have L1 : (3.2 : ℝ) < log (1 + 28) := by
    rw [Real.lt_log_iff_exp_lt (by norm_num)]
    have h1 : exp (3.2 : ℝ) = exp (3 : ℕ) * exp 0.2 := by rw [← exp_add]; norm_num
    have h2 : exp (0.2 : ℝ) ≤ 1 / (1 - 0.2) := Real.exp_bound_div_one_sub_of_interval (by norm_num) (by norm_num)
    rw [h1]
    calc exp (3 : ℕ) * exp 0.2 ≤ (2.7182818286 : ℝ) ^ 3 * (1 / (1 - 0.2)) :=
          mul_le_mul (exp_nat_bounds 3).2 h2 (exp_pos _).le (by positivity)
      _ < 1 + 28 := by norm_num
  have L2 : log (1 + 62) < (5 : ℝ) := by
    rw [Real.log_lt_iff_lt_exp (by norm_num)]
    calc (1 + 62 : ℝ) < (2.7182818283 : ℝ) ^ 5 := by norm_num
      _ ≤ exp (5 : ℕ) := (exp_nat_bounds 5).1
      _ = exp 5 := by norm_num
  have key : (28 : ℝ) - log (1 + 28) < X - log (1 + X) := by
    generalize log (1 + 28) = l at L1 ⊢
    generalize X - log (1 + X) = f at F1 ⊢
    linarith
  constructor
  · rw [← f_strictMono.lt_iff_lt (show (28 : ℝ) ∈ Ici 0 by norm_num [mem_Ici]) (show X ∈ Ici (0:ℝ) from hX.le)]
    exact key
  · rw [← f_strictMono.lt_iff_lt (show X ∈ Ici (0:ℝ) from hX.le) (show (62 : ℝ) ∈ Ici 0 by norm_num [mem_Ici])]
    linarith

/-! ## Step 7: other shapes -/

/-- S20. m = 1 - e^{-x}:  Delta(X) = 2 (1 - (1+X) e^{-X}). -/
theorem Delta_exp (X : ℝ) : Delta (fun x => 1 - exp (-x)) X = 2 * (1 - (1 + X) * exp (-X)) := by
  have hd : ∀ x ∈ uIcc 0 X, HasDerivAt (fun x : ℝ => -((1 + x) * exp (-x))) (x * (1 - (1 - exp (-x)))) x := by
    intro x _
    have h1 : HasDerivAt (fun x : ℝ => 1 + x) 1 x := by simpa using (hasDerivAt_id x).const_add 1
    have h2 : HasDerivAt (fun x : ℝ => exp (-x)) (exp (-x) * -1) x := (hasDerivAt_neg x).exp
    refine (h1.mul h2).neg.congr_deriv ?_
    ring
  have h := intervalIntegral.integral_eq_sub_of_hasDerivAt hd
    (Continuous.intervalIntegrable (by fun_prop) _ _)
  unfold Delta
  rw [h]
  simp
  ring

/-- MUTATED: must fail. -/
theorem Delta_exp_MUT (X : ℝ) : Delta (fun x => 1 - exp (-x)) X = 2 * (1 - (1 - X) * exp (-X)) := by
  have hd : ∀ x ∈ uIcc 0 X, HasDerivAt (fun x : ℝ => -((1 + x) * exp (-x))) (x * (1 - (1 - exp (-x)))) x := by
    intro x _
    have h1 : HasDerivAt (fun x : ℝ => 1 + x) 1 x := by simpa using (hasDerivAt_id x).const_add 1
    have h2 : HasDerivAt (fun x : ℝ => exp (-x)) (exp (-x) * -1) x := (hasDerivAt_neg x).exp
    refine (h1.mul h2).neg.congr_deriv ?_
    ring
  have h := intervalIntegral.integral_eq_sub_of_hasDerivAt hd
    (Continuous.intervalIntegrable (by fun_prop) _ _)
  unfold Delta
  rw [h]
  simp
  ring

/-- S21. The exponential shape has Delta = 2 without any end. -/
theorem Delta_exp_limit : Tendsto (Delta (fun x => 1 - exp (-x))) atTop (𝓝 2) := by
  have h1 : Tendsto (fun X : ℝ => X ^ 1 * exp (-X)) atTop (𝓝 0) := Real.tendsto_pow_mul_exp_neg_atTop_nhds_zero 1
  have h0 : Tendsto (fun X : ℝ => exp (-X)) atTop (𝓝 0) := Real.tendsto_exp_neg_atTop_nhds_zero
  have h : Tendsto (fun X : ℝ => 2 * (1 - (exp (-X) + X ^ 1 * exp (-X)))) atTop (𝓝 (2 * (1 - (0 + 0)))) :=
    ((h0.add h1).const_sub 1).const_mul 2
  have e : (2 * (1 - (0 + 0)) : ℝ) = 2 := by norm_num
  rw [e] at h
  refine h.congr fun X => ?_
  rw [Delta_exp X]
  ring

/-- MUTATED: must fail. -/
theorem Delta_exp_limit_MUT : Tendsto (Delta (fun x => 1 - exp (-x))) atTop (𝓝 1) := by
  have h1 : Tendsto (fun X : ℝ => X ^ 1 * exp (-X)) atTop (𝓝 0) := Real.tendsto_pow_mul_exp_neg_atTop_nhds_zero 1
  have h0 : Tendsto (fun X : ℝ => exp (-X)) atTop (𝓝 0) := Real.tendsto_exp_neg_atTop_nhds_zero
  have h : Tendsto (fun X : ℝ => 2 * (1 - (exp (-X) + X ^ 1 * exp (-X)))) atTop (𝓝 (2 * (1 - (0 + 0)))) :=
    ((h0.add h1).const_sub 1).const_mul 2
  have e : (2 * (1 - (0 + 0)) : ℝ) = 2 := by norm_num
  rw [e] at h
  refine h.congr fun X => ?_
  rw [Delta_exp X]
  ring

/-- S22. Delta = 2 means kappa^2 = 4 pi, so kappa > 3.5: far outside the window. -/
theorem kappa_exp (κ : ℝ) (hκ : 0 < κ) (h : κ ^ 2 = 8 * π / 2) : κ ^ 2 = 4 * π ∧ 3.5 < κ := by
  have hp1 := Real.pi_gt_d6
  refine ⟨by linarith, ?_⟩
  nlinarith

/-- MUTATED: must fail. -/
theorem kappa_exp_MUT (κ : ℝ) (hκ : 0 < κ) (h : κ ^ 2 = 8 * π / 2) : κ ^ 2 = 2 * π ∧ 3.5 < κ := by
  have hp1 := Real.pi_gt_d6
  refine ⟨by linarith, ?_⟩
  nlinarith

/-! ## Step 7b: the RAR kernel, g = gN/(1 - e^{-sqrt(gN/a0)}).
With s = sqrt(gN/a0): x = g/a0 = s^2/(1 - e^{-s}) and mu = gN/g = 1 - e^{-s}. -/

/-- x = g/a0 of the RAR kernel as a function of s = sqrt(gN/a0). -/
noncomputable def xr (s : ℝ) : ℝ := s ^ 2 / (1 - exp (-s))

/-- Its derivative. -/
noncomputable def xr' (s : ℝ) : ℝ :=
  (2 * s * (1 - exp (-s)) - s ^ 2 * exp (-s)) / (1 - exp (-s)) ^ 2

/-- The RAR interpolating function as a function of x = g/a0 (inverse branch on s > 0). -/
noncomputable def muRAR (x : ℝ) : ℝ := 1 - exp (-(Function.invFunOn xr (Ioi 0) x))

theorem one_sub_exp_pos {s : ℝ} (hs : 0 < s) : 0 < 1 - exp (-s) := by
  have : exp (-s) < 1 := Real.exp_lt_one_iff.mpr (by linarith)
  linarith

/-- 1 - e^{-s} >= s/(1+s). -/
theorem one_sub_exp_lower {s : ℝ} (_hs : 0 < s) : s ≤ (1 + s) * (1 - exp (-s)) := by
  have h1 : s + 1 ≤ exp s := Real.add_one_le_exp s
  have h2 : exp s * exp (-s) = 1 := by rw [← exp_add]; simp
  have h3 := mul_le_mul_of_nonneg_right h1 (exp_pos (-s)).le
  nlinarith

theorem xr_hasDeriv {s : ℝ} (hs : 0 < s) : HasDerivAt xr (xr' s) s := by
  have h2 : HasDerivAt (fun x : ℝ => 1 - exp (-x)) (-(exp (-s) * -1)) s := ((hasDerivAt_neg s).exp).const_sub 1
  have h1 : HasDerivAt (fun x : ℝ => x ^ 2) (2 * s) s := by simpa using hasDerivAt_pow 2 s
  refine (h1.div h2 (one_sub_exp_pos hs).ne').congr_deriv ?_
  unfold xr'
  ring

theorem xr'_pos {s : ℝ} (hs : 0 < s) : 0 < xr' s := by
  have h1 := one_sub_exp_pos hs
  have h2 : s * exp (-s) ≤ 1 - exp (-s) := by
    have h3 : s + 1 ≤ exp s := Real.add_one_le_exp s
    have h4 : exp s * exp (-s) = 1 := by rw [← exp_add]; simp
    nlinarith [mul_le_mul_of_nonneg_right h3 (exp_pos (-s)).le]
  unfold xr'
  apply div_pos _ (by positivity)
  nlinarith [mul_pos hs h1, mul_le_mul_of_nonneg_left h2 hs.le]

theorem xr_pos {s : ℝ} (hs : 0 < s) : 0 < xr s := div_pos (by positivity) (one_sub_exp_pos hs)

theorem xr_le {s : ℝ} (hs : 0 < s) : xr s ≤ s * (1 + s) := by
  unfold xr
  rw [div_le_iff₀ (one_sub_exp_pos hs)]
  nlinarith [mul_le_mul_of_nonneg_left (one_sub_exp_lower hs) hs.le]

theorem xr_ge {s : ℝ} (hs : 0 < s) : s ^ 2 ≤ xr s := by
  unfold xr
  rw [le_div_iff₀ (one_sub_exp_pos hs)]
  nlinarith [exp_pos (-s), sq_nonneg s, mul_nonneg (sq_nonneg s) (exp_pos (-s)).le]

theorem xr_strictMono : StrictMonoOn xr (Ioi 0) := by
  apply strictMonoOn_of_deriv_pos (convex_Ioi 0)
  · exact fun s hs => (xr_hasDeriv hs).continuousAt.continuousWithinAt
  · intro s hs
    rw [interior_Ioi] at hs
    rw [(xr_hasDeriv hs).deriv]
    exact xr'_pos hs

theorem xr_image : xr '' Ioi 0 = Ioi 0 := by
  ext x
  constructor
  · rintro ⟨s, hs, rfl⟩
    exact xr_pos hs
  · intro hx
    have hx0 : (0:ℝ) < x := hx
    -- lower point: s1 = x/(1+x), upper point: s2 = 1 + x
    have hs1 : 0 < x / (2 * (1 + x)) := by positivity
    have hle1 : xr (x / (2 * (1 + x))) ≤ x := by
      refine (xr_le hs1).trans ?_
      have h1 : x / (2 * (1 + x)) ≤ 1 := by rw [div_le_one (by positivity)]; linarith
      have h2 : x / (2 * (1 + x)) ≤ x / 2 := by
        apply div_le_div_of_nonneg_left hx0.le (by norm_num) (by linarith)
      nlinarith
    have hs2 : (0:ℝ) < 1 + x := by linarith
    have hle2 : x ≤ xr (1 + x) := le_trans (by nlinarith) (xr_ge hs2)
    have hle : x / (2 * (1 + x)) ≤ 1 + x := by
      have h1 : x / (2 * (1 + x)) ≤ 1 := by rw [div_le_one (by positivity)]; linarith
      linarith
    have hc : ContinuousOn xr (Icc (x / (2 * (1 + x))) (1 + x)) := fun s hs =>
      (xr_hasDeriv (lt_of_lt_of_le hs1 hs.1)).continuousAt.continuousWithinAt
    obtain ⟨s, hs, h⟩ := intermediate_value_Icc hle hc ⟨hle1, hle2⟩
    exact ⟨s, lt_of_lt_of_le hs1 hs.1, h⟩

/-- S23. muRAR is the RAR kernel: at x = s^2/(1 - e^{-s}) it equals 1 - e^{-s}. -/
theorem muRAR_spec {s : ℝ} (hs : 0 < s) : muRAR (xr s) = 1 - exp (-s) := by
  have h := xr_strictMono.injOn.leftInvOn_invFunOn (show s ∈ Ioi (0:ℝ) from hs)
  unfold muRAR
  rw [h]

/-- MUTATED: must fail. -/
theorem muRAR_spec_MUT {s : ℝ} (hs : 0 < s) : muRAR (xr s) = 1 - exp (-2 * s) := by
  have h := xr_strictMono.injOn.leftInvOn_invFunOn (show s ∈ Ioi (0:ℝ) from hs)
  unfold muRAR
  rw [h]

theorem moment (n : ℕ) (hn : 0 < n) :
    ∫ s in Ioi (0:ℝ), s ^ 4 * ((n:ℝ) * exp (-s) ^ n) = 24 * (1 / (n:ℝ) ^ 4) := by
  have hn' : (0:ℝ) < n := by exact_mod_cast hn
  have h := Real.integral_rpow_mul_exp_neg_mul_Ioi (a := 5) (r := n) (by norm_num) hn'
  have hG : Real.Gamma 5 = 24 := by
    rw [show (5:ℝ) = ((4:ℕ):ℝ) + 1 by norm_num, Real.Gamma_nat_eq_factorial]
    norm_num [Nat.factorial]
  rw [hG] at h
  have e : ∀ s : ℝ, s ^ 4 * ((n:ℝ) * exp (-s) ^ n) = n * (s ^ ((5:ℝ) - 1) * exp (-(n * s))) := by
    intro s
    have h1 : s ^ ((5:ℝ) - 1) = s ^ 4 := by
      rw [show ((5:ℝ) - 1) = ((4:ℕ):ℝ) by norm_num, Real.rpow_natCast]
    rw [h1, ← Real.exp_nat_mul, mul_neg]
    ring
  simp_rw [e]
  rw [integral_const_mul, h, show ((5:ℝ)) = ((5:ℕ):ℝ) by norm_num, Real.rpow_natCast]
  field_simp

theorem term_integrable (n : ℕ) :
    IntegrableOn (fun s : ℝ => s ^ 4 * ((n:ℝ) * exp (-s) ^ n)) (Ioi 0) := by
  rcases Nat.eq_zero_or_pos n with h | h
  · subst h
    simp
  · by_contra hc
    have h0 := integral_undef hc
    rw [moment n h] at h0
    have : (0:ℝ) < 24 * (1 / (n:ℝ) ^ 4) := by positivity
    linarith

/-- S24. Int_0^inf x(s)^2 e^{-s} ds = 24 zeta(4) = 4 pi^4/15. -/
theorem rar_moment : ∫ s in Ioi (0:ℝ), xr s ^ 2 * exp (-s) = 4 * π ^ 4 / 15 := by
  have hval : ∀ n : ℕ, ∫ s in Ioi (0:ℝ), s ^ 4 * ((n:ℝ) * exp (-s) ^ n) = 24 * (1 / (n:ℝ) ^ 4) := by
    intro n
    rcases Nat.eq_zero_or_pos n with h | h
    · subst h
      simp
    · exact moment n h
  have hnorm : ∀ n : ℕ, ∫ s in Ioi (0:ℝ), ‖s ^ 4 * ((n:ℝ) * exp (-s) ^ n)‖ = 24 * (1 / (n:ℝ) ^ 4) := by
    intro n
    rw [← hval n]
    congr 1
    ext s
    exact Real.norm_of_nonneg (by positivity)
  have hz := hasSum_zeta_four.mul_left (24:ℝ)
  have h := hasSum_integral_of_summable_integral_norm
    (F := fun (n : ℕ) (s : ℝ) => s ^ 4 * ((n:ℝ) * exp (-s) ^ n)) (μ := volume.restrict (Ioi (0:ℝ)))
    term_integrable (by simp_rw [hnorm]; exact hz.summable)
  simp_rw [hval] at h
  have h1 := h.unique hz
  have h2 : ∫ s in Ioi (0:ℝ), xr s ^ 2 * exp (-s)
      = ∫ s in Ioi (0:ℝ), ∑' n : ℕ, s ^ 4 * ((n:ℝ) * exp (-s) ^ n) := by
    refine setIntegral_congr_fun measurableSet_Ioi fun s hs => ?_
    have hs0 : (0:ℝ) < s := hs
    have hr : ‖exp (-s)‖ < 1 := by
      rw [Real.norm_of_nonneg (exp_pos _).le]
      linarith [one_sub_exp_pos hs0]
    have hg := (hasSum_coe_mul_geometric_of_norm_lt_one hr).mul_left (s ^ 4)
    rw [hg.tsum_eq]
    unfold xr
    have := (one_sub_exp_pos hs0).ne'
    field_simp
  rw [h2, h1]
  ring

/-- MUTATED: must fail. -/
theorem rar_moment_MUT : ∫ s in Ioi (0:ℝ), xr s ^ 2 * exp (-s) = 2 * π ^ 4 / 15 := by
  have hval : ∀ n : ℕ, ∫ s in Ioi (0:ℝ), s ^ 4 * ((n:ℝ) * exp (-s) ^ n) = 24 * (1 / (n:ℝ) ^ 4) := by
    intro n
    rcases Nat.eq_zero_or_pos n with h | h
    · subst h
      simp
    · exact moment n h
  have hnorm : ∀ n : ℕ, ∫ s in Ioi (0:ℝ), ‖s ^ 4 * ((n:ℝ) * exp (-s) ^ n)‖ = 24 * (1 / (n:ℝ) ^ 4) := by
    intro n
    rw [← hval n]
    congr 1
    ext s
    exact Real.norm_of_nonneg (by positivity)
  have hz := hasSum_zeta_four.mul_left (24:ℝ)
  have h := hasSum_integral_of_summable_integral_norm
    (F := fun (n : ℕ) (s : ℝ) => s ^ 4 * ((n:ℝ) * exp (-s) ^ n)) (μ := volume.restrict (Ioi (0:ℝ)))
    term_integrable (by simp_rw [hnorm]; exact hz.summable)
  simp_rw [hval] at h
  have h1 := h.unique hz
  have h2 : ∫ s in Ioi (0:ℝ), xr s ^ 2 * exp (-s)
      = ∫ s in Ioi (0:ℝ), ∑' n : ℕ, s ^ 4 * ((n:ℝ) * exp (-s) ^ n) := by
    refine setIntegral_congr_fun measurableSet_Ioi fun s hs => ?_
    have hs0 : (0:ℝ) < s := hs
    have hr : ‖exp (-s)‖ < 1 := by
      rw [Real.norm_of_nonneg (exp_pos _).le]
      linarith [one_sub_exp_pos hs0]
    have hg := (hasSum_coe_mul_geometric_of_norm_lt_one hr).mul_left (s ^ 4)
    rw [hg.tsum_eq]
    unfold xr
    have := (one_sub_exp_pos hs0).ne'
    field_simp
  rw [h2, h1]
  ring

theorem poly_exp_integrable (p : ℝ → ℝ) (hp : Continuous p) (hO : p =O[atTop] fun s : ℝ => s ^ 4) :
    IntegrableOn (fun s : ℝ => p s * exp (-s)) (Ioi 0) := by
  refine integrable_of_isBigO_exp_neg (b := 1 / 2) (by norm_num) (by fun_prop) ?_
  have h1 : (fun s : ℝ => s ^ 4) =O[atTop] fun s : ℝ => exp (1 / 2 * s) :=
    (isLittleO_pow_exp_pos_mul_atTop (k := 4) (by norm_num : (0:ℝ) < 1 / 2)).isBigO
  refine ((hO.trans h1).mul (Asymptotics.isBigO_refl (fun s : ℝ => exp (-s)) atTop)).congr_right ?_
  intro s
  rw [← exp_add]
  ring_nf

/-- The dominating function s^2 (1+s)^2 e^{-s} goes to 0 at both ends. -/
theorem boundary (s : ℝ) (hs : 0 < s) : xr s ^ 2 * exp (-s) ≤ (s * (1 + s)) ^ 2 * exp (-s) :=
  mul_le_mul_of_nonneg_right (pow_le_pow_left₀ (xr_pos hs).le (xr_le hs) 2) (exp_pos _).le

theorem bigO4 : (fun s : ℝ => (s * (1 + s)) ^ 2) =O[atTop] fun s : ℝ => s ^ 4 := by
  refine Asymptotics.IsBigO.of_bound 4 ?_
  filter_upwards [eventually_ge_atTop (1:ℝ)] with s hs
  rw [Real.norm_of_nonneg (by positivity), Real.norm_of_nonneg (by positivity)]
  have h : s * (1 + s) ≤ 2 * s ^ 2 := by nlinarith
  calc (s * (1 + s)) ^ 2 ≤ (2 * s ^ 2) ^ 2 := pow_le_pow_left₀ (by positivity) h 2
    _ = 4 * s ^ 4 := by ring

theorem B_integrable : IntegrableOn (fun s => xr s ^ 2 * exp (-s)) (Ioi 0) := by
  by_contra hc
  have h0 := integral_undef hc
  rw [rar_moment] at h0
  have : 0 < 4 * π ^ 4 / 15 := by positivity
  linarith

theorem xr'_continuousOn : ContinuousOn xr' (Ioi 0) := by
  intro s hs
  have : (1 - exp (-s)) ^ 2 ≠ 0 := pow_ne_zero 2 (one_sub_exp_pos hs).ne'
  unfold xr'
  exact ContinuousAt.continuousWithinAt (by fun_prop (disch := assumption))

theorem P_integrable : IntegrableOn (fun s => xr' s * (2 * xr s * exp (-s))) (Ioi 0) := by
  have hdom : IntegrableOn (fun s : ℝ => (4 * (s * (1 + s) ^ 2)) * exp (-s)) (Ioi 0) := by
    refine poly_exp_integrable _ (by fun_prop) (Asymptotics.IsBigO.of_bound 16 ?_)
    filter_upwards [eventually_ge_atTop (1:ℝ)] with s hs
    rw [Real.norm_of_nonneg (by positivity), Real.norm_of_nonneg (by positivity)]
    have h : (1 + s) ^ 2 ≤ (2 * s) ^ 2 := pow_le_pow_left₀ (by positivity) (by linarith) 2
    have h3 : s ^ 3 ≤ s ^ 4 := pow_le_pow_right₀ hs (by norm_num)
    nlinarith [mul_le_mul_of_nonneg_left h (show (0:ℝ) ≤ s by linarith)]
  refine hdom.mono' ?_ ?_
  · refine ContinuousOn.aestronglyMeasurable ?_ measurableSet_Ioi
    have hx : ContinuousOn xr (Ioi 0) := fun s hs => (xr_hasDeriv hs).continuousAt.continuousWithinAt
    exact xr'_continuousOn.mul ((continuousOn_const.mul hx).mul (by fun_prop))
  · refine (ae_restrict_iff' measurableSet_Ioi).mpr (Eventually.of_forall fun s hs => ?_)
    have hs0 : (0:ℝ) < s := hs
    have h1 := one_sub_exp_pos hs0
    have hp := xr'_pos hs0
    have hx := xr_pos hs0
    rw [Real.norm_of_nonneg (by positivity)]
    -- xr' <= 2 s/(1-e^{-s}) <= 2 (1+s)
    have h2 : xr' s ≤ 2 * (1 + s) := by
      unfold xr'
      rw [div_le_iff₀ (by positivity)]
      have h3 := one_sub_exp_lower hs0
      nlinarith [mul_le_mul_of_nonneg_right h3 h1.le, mul_nonneg (sq_nonneg s) (exp_pos (-s)).le]
    have h4 := xr_le hs0
    have h5 : xr' s * xr s ≤ 2 * (1 + s) * (s * (1 + s)) := mul_le_mul h2 h4 hx.le (by positivity)
    calc xr' s * (2 * xr s * exp (-s)) = (2 * (xr' s * xr s)) * exp (-s) := by ring
      _ ≤ (2 * (2 * (1 + s) * (s * (1 + s)))) * exp (-s) :=
          mul_le_mul_of_nonneg_right (by linarith) (exp_pos _).le
      _ = _ := by ring

/-- S25. The same number as Int (1 - mu) d(x^2), by parts; both boundary terms vanish. -/
theorem rar_by_parts : ∫ s in Ioi (0:ℝ), xr' s * (2 * xr s * exp (-s)) = 4 * π ^ 4 / 15 := by
  have hd : ∀ s ∈ Ioi (0:ℝ), HasDerivAt (fun s => xr s ^ 2 * exp (-s))
      (xr' s * (2 * xr s * exp (-s)) - xr s ^ 2 * exp (-s)) s := by
    intro s hs
    have h1 := (xr_hasDeriv hs).pow 2
    have h2 : HasDerivAt (fun x : ℝ => exp (-x)) (exp (-s) * -1) s := (hasDerivAt_neg s).exp
    refine (h1.mul h2).congr_deriv ?_
    simp
    ring
  have hlow : Tendsto (fun s => xr s ^ 2 * exp (-s)) (𝓝[>] 0) (𝓝 0) := by
    have hu : Tendsto (fun s : ℝ => (s * (1 + s)) ^ 2 * exp (-s)) (𝓝[>] 0) (𝓝 0) := by
      have : Continuous (fun s : ℝ => (s * (1 + s)) ^ 2 * exp (-s)) := by fun_prop
      have h := (this.tendsto 0).mono_left (nhdsWithin_le_nhds (s := Ioi 0))
      simpa using h
    refine tendsto_of_tendsto_of_tendsto_of_le_of_le' tendsto_const_nhds hu ?_ ?_
    · filter_upwards with s
      positivity
    · filter_upwards [self_mem_nhdsWithin] with s hs
      exact boundary s hs
  have hhigh : Tendsto (fun s => xr s ^ 2 * exp (-s)) atTop (𝓝 0) := by
    have hu : Tendsto (fun s : ℝ => 4 * (s ^ 4 * exp (-s))) atTop (𝓝 0) := by
      simpa using (Real.tendsto_pow_mul_exp_neg_atTop_nhds_zero 4).const_mul 4
    refine tendsto_of_tendsto_of_tendsto_of_le_of_le' tendsto_const_nhds hu ?_ ?_
    · filter_upwards with s
      positivity
    · filter_upwards [eventually_ge_atTop (1:ℝ)] with s hs
      refine (boundary s (by linarith)).trans ?_
      have h : s * (1 + s) ≤ 2 * s ^ 2 := by nlinarith
      have h2 : (s * (1 + s)) ^ 2 ≤ (2 * s ^ 2) ^ 2 := pow_le_pow_left₀ (by positivity) h 2
      calc (s * (1 + s)) ^ 2 * exp (-s) ≤ (2 * s ^ 2) ^ 2 * exp (-s) :=
            mul_le_mul_of_nonneg_right h2 (exp_pos _).le
        _ = _ := by ring
  have h0 : xr 0 ^ 2 * exp (-(0:ℝ)) = 0 := by simp [xr]
  have hc : ContinuousWithinAt (fun s => xr s ^ 2 * exp (-s)) (Ici 0) 0 := by
    rw [← continuousWithinAt_Ioi_iff_Ici]
    have e : (fun s => xr s ^ 2 * exp (-s)) 0 = 0 := h0
    unfold ContinuousWithinAt
    rw [e]
    exact hlow
  have h := integral_Ioi_of_hasDerivAt_of_tendsto hc hd (P_integrable.sub B_integrable) hhigh
  rw [integral_sub P_integrable B_integrable, rar_moment, h0] at h
  linarith

/-- MUTATED: must fail. -/
theorem rar_by_parts_MUT : ∫ s in Ioi (0:ℝ), xr' s * (2 * xr s * exp (-s)) = 2 * π ^ 4 / 15 := by
  have hd : ∀ s ∈ Ioi (0:ℝ), HasDerivAt (fun s => xr s ^ 2 * exp (-s))
      (xr' s * (2 * xr s * exp (-s)) - xr s ^ 2 * exp (-s)) s := by
    intro s hs
    have h1 := (xr_hasDeriv hs).pow 2
    have h2 : HasDerivAt (fun x : ℝ => exp (-x)) (exp (-s) * -1) s := (hasDerivAt_neg s).exp
    refine (h1.mul h2).congr_deriv ?_
    simp
    ring
  have hlow : Tendsto (fun s => xr s ^ 2 * exp (-s)) (𝓝[>] 0) (𝓝 0) := by
    have hu : Tendsto (fun s : ℝ => (s * (1 + s)) ^ 2 * exp (-s)) (𝓝[>] 0) (𝓝 0) := by
      have : Continuous (fun s : ℝ => (s * (1 + s)) ^ 2 * exp (-s)) := by fun_prop
      have h := (this.tendsto 0).mono_left (nhdsWithin_le_nhds (s := Ioi 0))
      simpa using h
    refine tendsto_of_tendsto_of_tendsto_of_le_of_le' tendsto_const_nhds hu ?_ ?_
    · filter_upwards with s
      positivity
    · filter_upwards [self_mem_nhdsWithin] with s hs
      exact boundary s hs
  have hhigh : Tendsto (fun s => xr s ^ 2 * exp (-s)) atTop (𝓝 0) := by
    have hu : Tendsto (fun s : ℝ => 4 * (s ^ 4 * exp (-s))) atTop (𝓝 0) := by
      simpa using (Real.tendsto_pow_mul_exp_neg_atTop_nhds_zero 4).const_mul 4
    refine tendsto_of_tendsto_of_tendsto_of_le_of_le' tendsto_const_nhds hu ?_ ?_
    · filter_upwards with s
      positivity
    · filter_upwards [eventually_ge_atTop (1:ℝ)] with s hs
      refine (boundary s (by linarith)).trans ?_
      have h : s * (1 + s) ≤ 2 * s ^ 2 := by nlinarith
      have h2 : (s * (1 + s)) ^ 2 ≤ (2 * s ^ 2) ^ 2 := pow_le_pow_left₀ (by positivity) h 2
      calc (s * (1 + s)) ^ 2 * exp (-s) ≤ (2 * s ^ 2) ^ 2 * exp (-s) :=
            mul_le_mul_of_nonneg_right h2 (exp_pos _).le
        _ = _ := by ring
  have h0 : xr 0 ^ 2 * exp (-(0:ℝ)) = 0 := by simp [xr]
  have hc : ContinuousWithinAt (fun s => xr s ^ 2 * exp (-s)) (Ici 0) 0 := by
    rw [← continuousWithinAt_Ioi_iff_Ici]
    have e : (fun s => xr s ^ 2 * exp (-s)) 0 = 0 := h0
    unfold ContinuousWithinAt
    rw [e]
    exact hlow
  have h := integral_Ioi_of_hasDerivAt_of_tendsto hc hd (P_integrable.sub B_integrable) hhigh
  rw [integral_sub P_integrable B_integrable, rar_moment, h0] at h
  linarith

/-- S26. The RAR kernel: Delta(X) -> 4 pi^4/15 without any end. -/
theorem Delta_RAR : Tendsto (Delta muRAR) atTop (𝓝 (4 * π ^ 4 / 15)) := by
  have hder : ∀ s ∈ Ioi (0:ℝ), HasDerivWithinAt xr (xr' s) (Ioi 0) s := fun s hs => (xr_hasDeriv hs).hasDerivWithinAt
  have hinj := xr_strictMono.injOn
  have hEq : EqOn (fun s => |xr' s| • (xr s * (1 - muRAR (xr s))))
      (fun s => (1 / 2) * (xr' s * (2 * xr s * exp (-s)))) (Ioi 0) := by
    intro s hs
    simp only [smul_eq_mul]
    rw [abs_of_pos (xr'_pos hs), muRAR_spec hs]
    ring
  have hint : IntegrableOn (fun x => x * (1 - muRAR x)) (Ioi 0) := by
    rw [← xr_image, integrableOn_image_iff_integrableOn_abs_deriv_smul measurableSet_Ioi hder hinj]
    exact IntegrableOn.congr_fun (P_integrable.const_mul (1 / 2)) hEq.symm measurableSet_Ioi
  have hval : ∫ x in Ioi (0:ℝ), x * (1 - muRAR x) = 2 * π ^ 4 / 15 := by
    rw [← xr_image, integral_image_eq_integral_abs_deriv_smul measurableSet_Ioi hder hinj,
      setIntegral_congr_fun measurableSet_Ioi hEq, integral_const_mul, rar_by_parts]
    ring
  have h := (intervalIntegral_tendsto_integral_Ioi 0 hint tendsto_id).const_mul 2
  rw [hval, show 2 * (2 * π ^ 4 / 15) = 4 * π ^ 4 / 15 by ring] at h
  exact h

/-- MUTATED: must fail. -/
theorem Delta_RAR_MUT : Tendsto (Delta muRAR) atTop (𝓝 (2 * π ^ 4 / 15)) := by
  have hder : ∀ s ∈ Ioi (0:ℝ), HasDerivWithinAt xr (xr' s) (Ioi 0) s := fun s hs => (xr_hasDeriv hs).hasDerivWithinAt
  have hinj := xr_strictMono.injOn
  have hEq : EqOn (fun s => |xr' s| • (xr s * (1 - muRAR (xr s))))
      (fun s => (1 / 2) * (xr' s * (2 * xr s * exp (-s)))) (Ioi 0) := by
    intro s hs
    simp only [smul_eq_mul]
    rw [abs_of_pos (xr'_pos hs), muRAR_spec hs]
    ring
  have hint : IntegrableOn (fun x => x * (1 - muRAR x)) (Ioi 0) := by
    rw [← xr_image, integrableOn_image_iff_integrableOn_abs_deriv_smul measurableSet_Ioi hder hinj]
    exact IntegrableOn.congr_fun (P_integrable.const_mul (1 / 2)) hEq.symm measurableSet_Ioi
  have hval : ∫ x in Ioi (0:ℝ), x * (1 - muRAR x) = 2 * π ^ 4 / 15 := by
    rw [← xr_image, integral_image_eq_integral_abs_deriv_smul measurableSet_Ioi hder hinj,
      setIntegral_congr_fun measurableSet_Ioi hEq, integral_const_mul, rar_by_parts]
    ring
  have h := (intervalIntegral_tendsto_integral_Ioi 0 hint tendsto_id).const_mul 2
  rw [hval, show 2 * (2 * π ^ 4 / 15) = 4 * π ^ 4 / 15 by ring] at h
  exact h

/-- S27. RAR kernel: kappa^2 = 30/pi^3 and 0.98 < kappa < 0.99, outside the window. -/
theorem kappa_RAR (κ : ℝ) (hκ : 0 < κ) (h : κ ^ 2 = 8 * π / (4 * π ^ 4 / 15)) :
    κ ^ 2 = 30 / π ^ 3 ∧ 0.98 < κ ∧ κ < 0.99 := by
  have hπ := Real.pi_pos
  have e : κ ^ 2 = 30 / π ^ 3 := by
    rw [h]
    field_simp
    ring
  have h1 : (3.1415 : ℝ) ^ 3 < π ^ 3 := pow_lt_pow_left₀ Real.pi_gt_d4 (by norm_num) (by norm_num)
  have h2 : π ^ 3 < (3.1416 : ℝ) ^ 3 := pow_lt_pow_left₀ Real.pi_lt_d4 hπ.le (by norm_num)
  have h3 : κ ^ 2 * π ^ 3 = 30 := by rw [e]; field_simp
  refine ⟨e, ?_, ?_⟩
  · by_contra hc
    push Not at hc
    have h4 : κ ^ 2 ≤ 0.98 ^ 2 := pow_le_pow_left₀ hκ.le hc 2
    have h5 : κ ^ 2 * π ^ 3 ≤ 0.98 ^ 2 * π ^ 3 := mul_le_mul_of_nonneg_right h4 (by positivity)
    norm_num at h1 h2 h5
    linarith
  · by_contra hc
    push Not at hc
    have h4 : (0.99:ℝ) ^ 2 ≤ κ ^ 2 := pow_le_pow_left₀ (by norm_num) hc 2
    have h5 : 0.99 ^ 2 * π ^ 3 ≤ κ ^ 2 * π ^ 3 := mul_le_mul_of_nonneg_right h4 (by positivity)
    norm_num at h1 h2 h5
    linarith

/-- MUTATED: must fail. -/
theorem kappa_RAR_MUT (κ : ℝ) (hκ : 0 < κ) (h : κ ^ 2 = 8 * π / (4 * π ^ 4 / 15)) :
    κ ^ 2 = 15 / π ^ 3 ∧ 0.98 < κ ∧ κ < 0.99 := by
  have hπ := Real.pi_pos
  have e : κ ^ 2 = 30 / π ^ 3 := by
    rw [h]
    field_simp
    ring
  have h1 : (3.1415 : ℝ) ^ 3 < π ^ 3 := pow_lt_pow_left₀ Real.pi_gt_d4 (by norm_num) (by norm_num)
  have h2 : π ^ 3 < (3.1416 : ℝ) ^ 3 := pow_lt_pow_left₀ Real.pi_lt_d4 hπ.le (by norm_num)
  have h3 : κ ^ 2 * π ^ 3 = 30 := by rw [e]; field_simp
  refine ⟨e, ?_, ?_⟩
  · by_contra hc
    push Not at hc
    have h4 : κ ^ 2 ≤ 0.98 ^ 2 := pow_le_pow_left₀ hκ.le hc 2
    have h5 : κ ^ 2 * π ^ 3 ≤ 0.98 ^ 2 * π ^ 3 := mul_le_mul_of_nonneg_right h4 (by positivity)
    norm_num at h1 h2 h5
    linarith
  · by_contra hc
    push Not at hc
    have h4 : (0.99:ℝ) ^ 2 ≤ κ ^ 2 := pow_le_pow_left₀ (by norm_num) hc 2
    have h5 : 0.99 ^ 2 * π ^ 3 ≤ κ ^ 2 * π ^ 3 := mul_le_mul_of_nonneg_right h4 (by positivity)
    norm_num at h1 h2 h5
    linarith

end SHO1
