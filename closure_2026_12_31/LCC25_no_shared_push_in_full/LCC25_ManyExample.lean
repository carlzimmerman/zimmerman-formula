import LCC25_BlindNumbering

/-! LCC25, part 19: which couplings let go, and the settings with two fluxes are not empty. -/
namespace LCC25
open Finset MeasureTheory Set Filter Topology

section even
variable {ι : Type*} [Fintype ι] [DecidableEq ι]

/-- **A coupling may stay if it is even.** If the energy does not notice when the satellite's flux is
turned round, its slope in that flux is nil at flux nil, and the host's push drops out
(`host_push_gone_iff`). Separate terms are one way to get this, not the only one. -/
theorem even_lets_go {Ψ : (ι → V) → ℝ} {Q0 : ι → V} {k : ι} (hΨ : DifferentiableAt ℝ Ψ Q0) (h0 : Q0 k = 0)
    (even : ∀ v, Ψ (Function.update Q0 k (-v)) = Ψ (Function.update Q0 k v)) (i : Fin 3) : Dk k i Ψ Q0 = 0 := by
  have e (t : ℝ) : Q0 + t • (Pi.single k (Pi.single i 1) : ι → V) = Function.update Q0 k (t • Pi.single i 1) := by
    funext l
    by_cases hl : l = k
    · subst hl; simp [h0]
    · simp [Function.update_of_ne hl, Pi.single_eq_of_ne hl]
  have h1 : HasDerivAt (fun t : ℝ => Ψ (Q0 + t • (Pi.single k (Pi.single i 1) : ι → V))) (Dk k i Ψ Q0) 0 := by
    have a1 : HasDerivAt (fun t : ℝ => Q0 + t • (Pi.single k (Pi.single i 1) : ι → V)) (Pi.single k (Pi.single i 1)) 0 := by
      simpa using ((hasDerivAt_id (0 : ℝ)).smul_const (Pi.single k (Pi.single i 1) : ι → V)).const_add Q0
    have a2 : HasFDerivAt Ψ (fderiv ℝ Ψ Q0) (Q0 + (0 : ℝ) • (Pi.single k (Pi.single i 1) : ι → V)) := by
      simpa using hΨ.hasFDerivAt
    exact a2.comp_hasDerivAt (0 : ℝ) a1
  have h2 : HasDerivAt (fun t : ℝ => Ψ (Q0 + (-t) • (Pi.single k (Pi.single i 1) : ι → V))) (-Dk k i Ψ Q0) 0 := by
    have a1 : HasDerivAt (fun t : ℝ => Ψ (Q0 + t • (Pi.single k (Pi.single i 1) : ι → V))) (Dk k i Ψ Q0) (-(0 : ℝ)) := by
      rw [neg_zero]; exact h1
    have a3 := a1.scomp (0 : ℝ) (hasDerivAt_neg (0 : ℝ))
    rw [neg_one_smul] at a3
    exact a3
  have h3 : (fun t : ℝ => Ψ (Q0 + (-t) • (Pi.single k (Pi.single i 1) : ι → V)))
      = fun t : ℝ => Ψ (Q0 + t • (Pi.single k (Pi.single i 1) : ι → V)) := by
    funext t; rw [e, e, neg_smul, even]
  rw [h3] at h2
  linarith [h1.unique h2]

end even

/-- two triples, seen by the square of their inner product: a coupling that is no sum of separate terms,
and yet the host's push drops out for every host's flux -/
theorem a_coupling_that_lets_go :
    ∃ Ψ : (Fin 2 → V) → ℝ, Differentiable ℝ Ψ ∧ (∀ P0 i, Dk 1 i Ψ ![P0, 0] = 0) ∧
      ¬ ∃ (f : V → ℝ) (g : (Fin 2 → V) → ℝ), ∀ Q, Ψ Q = f (Q 1) + g (Function.update Q 1 0) := by
  have hd : Differentiable ℝ fun Q : Fin 2 → V => dot (Q 0) (Q 1) ^ 2 := by unfold dot; fun_prop
  refine ⟨fun Q => dot (Q 0) (Q 1) ^ 2, hd, fun P0 i => even_lets_go (k := 1) (hd _) rfl (fun v => ?_) i, ?_⟩
  · simp [dot]
  · rintro ⟨f, g, h⟩
    have e (a b : ℝ) : Function.update (![Pi.single 0 a, Pi.single 0 b] : Fin 2 → V) 1 0 = ![Pi.single 0 a, 0] := by
      funext l; fin_cases l <;> simp
    have k (a b : ℝ) : (a * b) ^ 2 = f (Pi.single 0 b) + g ![Pi.single 0 a, 0] := by
      have := h ![Pi.single 0 a, Pi.single 0 b]
      rw [e] at this
      simpa [dot, Fin.sum_univ_three] using this
    have k11 := k 1 1; have k10 := k 1 0; have k01 := k 0 1; have k00 := k 0 0
    linarith

/-! ### the settings with two fluxes are not empty -/

/-- the host's even flux and the satellite's own, each with its label -/
noncomputable def twoFluxes (Q : ℝ) (P0 : V) (x : V) : Fin 2 → V := ![P0, roundFlux Q 0 x]

/-- the host has no charge here (its charge is far away), the satellite's is smooth and positive -/
noncomputable def twoCharges (Q : ℝ) : Fin 2 → V → ℝ := ![fun _ => 0, roundCharge Q]

theorem roundFlux_eq_add (Q : ℝ) (P0 x : V) (i : Fin 3) : roundFlux Q P0 x i = P0 i + roundFlux Q 0 x i := by
  simp [roundFlux]

/-- what does not depend on the energy -/
theorem setting_two {Ψ : (Fin 2 → V) → ℝ} (hΨ : ContDiff ℝ 1 Ψ) (Q : ℝ) (P0 : V)
    (pushes : ∀ k, Differentiable ℝ fun x i => Dk k i Ψ (twoFluxes Q P0 x))
    (no_curl : ∀ k x i j, D j (fun z => Dk k i Ψ (twoFluxes Q P0 z)) x = D i (fun z => Dk k j Ψ (twoFluxes Q P0 z)) x) :
    ManySetting Ψ univ (twoFluxes Q P0) (twoCharges Q) ![P0, 0] |Q| where
  open_U := isOpen_univ
  energy := hΨ.contDiffOn
  values _ := trivial
  value0 := trivial
  flux := differentiable_pi.2 fun k => by
    fin_cases k
    · exact differentiable_const P0
    · exact (setting_round Q 0).flux
  pushes := pushes
  source k x := by
    fin_cases k
    · simp [twoFluxes, twoCharges, D]
    · exact (setting_round Q 0).source x
  no_curl := no_curl
  far x hx := by
    have h := (setting_round Q 0).far x hx
    refine (pi_norm_le_iff_of_nonneg ((norm_nonneg _).trans h)).2 fun k => ?_
    fin_cases k
    · simpa [twoFluxes] using (norm_nonneg _).trans h
    · simpa [twoFluxes] using h
  charge k := by
    fin_cases k
    · exact integrable_zero _ _ _
    · exact (setting_round Q 0).charge

theorem Dk_sum_E2 (k : Fin 2) (i : Fin 3) (R : Fin 2 → V) : Dk k i (fun R => ∑ l, E2 (R l)) R = R k i := by
  rw [Dk_separate (W := fun _ => E2) (fun l => (contDiff_E2.differentiable (by norm_num)) _), D_E2]

/-- **T6 is not empty, labels that work:** for the sum of separate terms `|P₁|²/2 + |P₂|²/2` the round
satellite in the host's flux `P0` meets all lines, and the host's push on it is nil. -/
theorem setting_separate (Q : ℝ) (P0 : V) :
    ManySetting (fun R : Fin 2 → V => ∑ l, E2 (R l)) univ (twoFluxes Q P0) (twoCharges Q) ![P0, 0] |Q| ∧
      ∀ i, ∫ x, twoCharges Q 1 x * Dk 1 i (fun R => ∑ l, E2 (R l)) (twoFluxes Q P0 x) = 0 := by
  have hc : ContDiff ℝ 1 fun R : Fin 2 → V => ∑ l, E2 (R l) :=
    ContDiff.sum fun l _ => (contDiff_E2.of_le (by norm_num)).comp (contDiff_apply ℝ V l)
  have h := setting_two hc Q P0
    (fun k => by
      simp only [Dk_sum_E2]
      fin_cases k
      · exact differentiable_const P0
      · exact (setting_round Q 0).flux)
    (fun k x i j => by
      simp only [Dk_sum_E2]
      fin_cases k
      · simp [twoFluxes, D]
      · have := (setting_round Q 0).no_curl x i j
        rwa [push_E2] at this)
  refine ⟨h, fun i => separate_terms_let_go (W := fun _ => E2)
    (fun _ => contDiff_E2.differentiable (by norm_num)) h (fun l hl x => ?_) rfl (fun i => by rw [D_E2]; rfl) i⟩
  have : l = 0 := by fin_cases l; rfl; exact absurd rfl hl
  rw [this]; rfl

theorem Dk_E2_sum (k : Fin 2) (i : Fin 3) (R : Fin 2 → V) : Dk k i (fun R => E2 (R 0 + R 1)) R = R 0 i + R 1 i := by
  have h1 : HasFDerivAt (fun R : Fin 2 → V => R 0 + R 1)
      ((ContinuousLinearMap.proj 0 : (Fin 2 → V) →L[ℝ] V) + ContinuousLinearMap.proj 1) R :=
    (ContinuousLinearMap.proj 0 : (Fin 2 → V) →L[ℝ] V).hasFDerivAt.fun_add
      (ContinuousLinearMap.proj 1 : (Fin 2 → V) →L[ℝ] V).hasFDerivAt
  have h2 := HasFDerivAt.comp (g := E2) R
    ((contDiff_E2.differentiable (by norm_num)) (R 0 + R 1)).hasFDerivAt h1
  have h3 : Dk k i (fun R => E2 (R 0 + R 1)) R = D i E2 (R 0 + R 1) := by
    unfold Dk D
    rw [show (fun R : Fin 2 → V => E2 (R 0 + R 1)) = E2 ∘ fun R : Fin 2 → V => R 0 + R 1 from rfl, h2.fderiv]
    fin_cases k <;> simp
  rw [h3, D_E2]; rfl

/-- **`no_push_by_labels_alone` is not empty:** the energy `|P₁ + P₂|²/2` counts only the sum, and for every
host's flux `P0 ≠ 0` the round satellite meets all its hypotheses. -/
theorem no_push_by_labels_alone_not_empty {P0 : V} (hP : P0 ≠ 0) :
    ∃ (g0 : V) (Ψ : (Fin 2 → V) → ℝ) (U : Set (Fin 2 → V)) (Q : V → Fin 2 → V) (ρ : Fin 2 → V → ℝ) (K : ℝ),
      P0 ≠ 0 ∧
      (∀ A B A' B' : V, dot A A = dot A' A' → dot A B = dot A' B' → dot B B = dot B' B' →
        Ψ ![A, B] = Ψ ![A', B']) ∧
      (∃ u : ℝ → ℝ, ∀ a b, 0 ≤ a → 0 ≤ b → Ψ ![a • P0, b • P0] = u (a + b)) ∧
      ManySetting Ψ U Q ρ ![P0, 0] K ∧ (∀ x, ρ 0 x = 0) ∧ (0 < ∫ x, ρ 1 x) ∧
      (∀ i, g0 i + Dk 0 i Ψ ![P0, 0] = 0) := by
  refine ⟨-P0, fun R => E2 (R 0 + R 1), univ, twoFluxes 1 P0, twoCharges 1, |1|, hP, ?_, ?_, ?_, fun _ => rfl, ?_, ?_⟩
  · intro A B A' B' h1 h2 h3
    have e (A B : V) : E2 (A + B) = (dot A A + 2 * dot A B + dot B B) / 2 := by
      simp only [E2, dot, Pi.add_apply, Fin.sum_univ_three]; ring
    simp only [Matrix.cons_val_zero, Matrix.cons_val_one, e, h1, h2, h3]
  · refine ⟨fun s => s ^ 2 * E2 P0, fun a b _ _ => ?_⟩
    simp only [Matrix.cons_val_zero, Matrix.cons_val_one, E2, Pi.add_apply, Pi.smul_apply, smul_eq_mul,
      Fin.sum_univ_three]
    ring
  · have hp (k : Fin 2) (i : Fin 3) (x : V) :
        Dk k i (fun R => E2 (R 0 + R 1)) (twoFluxes 1 P0 x) = roundFlux 1 P0 x i := by
      rw [Dk_E2_sum, roundFlux_eq_add]; rfl
    have hc : ContDiff ℝ 1 fun R : Fin 2 → V => E2 (R 0 + R 1) :=
      (contDiff_E2.of_le (by norm_num)).comp
        ((contDiff_apply ℝ V (0 : Fin 2)).add (contDiff_apply ℝ V (1 : Fin 2)))
    refine setting_two hc 1 P0 (fun k => ?_) (fun k x i j => ?_)
    · simp only [hp]; exact (setting_round 1 P0).flux
    · simp only [hp]
      have := (setting_round 1 P0).no_curl x i j
      rwa [push_E2] at this
  · exact integral_pos_of_pos (setting_round 1 P0).charge (roundCharge_pos one_pos)
  · intro i; rw [Dk_E2_sum]; simp

end LCC25
#print axioms LCC25.even_lets_go
#print axioms LCC25.a_coupling_that_lets_go
#print axioms LCC25.setting_two
#print axioms LCC25.setting_separate
#print axioms LCC25.no_push_by_labels_alone_not_empty
