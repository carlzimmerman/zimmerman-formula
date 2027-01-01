import LCC25_ManyFluxes

/-! LCC25, part 8: two fluxes, host and satellite, and an energy that is blind to the numbering: if both
fluxes point the same way, only their sum counts. Then the label buys nothing: the satellite gets the
host's whole push. This is claim 1 of `VN6_matrix_action.md`, for every such energy with a slope. -/
namespace LCC25
open Finset MeasureTheory Set Filter Topology

/-- the inner product of two triples -/
def dot (v w : V) : ℝ := ∑ k, v k * w k

/-- the half turn about the axis `n` -/
noncomputable def turn (n v : V) : V := fun i => 2 * (dot n v / dot n n) * n i - v i

theorem dot_self_pos {n : V} (hn : n ≠ 0) : 0 < dot n n := by
  obtain ⟨i, hi⟩ := Function.ne_iff.1 hn
  exact sum_pos' (fun k _ => mul_self_nonneg (n k)) ⟨i, mem_univ i, mul_self_pos.2 hi⟩

theorem dot_turn {n : V} (hn : n ≠ 0) (v : V) : dot n (turn n v) = dot n v := by
  have h := (dot_self_pos hn).ne'
  have e : dot n (turn n v) = 2 * (dot n v / dot n n) * dot n n - dot n v := by
    simp only [dot, turn, Fin.sum_univ_three]; ring
  rw [e, mul_assoc, div_mul_cancel₀ _ h]; ring

theorem turn_dot_turn {n : V} (hn : n ≠ 0) (v : V) : dot (turn n v) (turn n v) = dot v v := by
  have h := (dot_self_pos hn).ne'
  have e : dot (turn n v) (turn n v)
      = 4 * (dot n v / dot n n) * ((dot n v / dot n n) * dot n n) - 4 * (dot n v / dot n n) * dot n v + dot v v := by
    simp only [dot, turn, Fin.sum_univ_three]; ring
  rw [e, div_mul_cancel₀ _ h]; ring

theorem turn_axis {n : V} (hn : n ≠ 0) : turn n n = n := by
  have h := (dot_self_pos hn).ne'
  funext i; simp only [turn, div_self h]; ring

theorem turn_zero (n : V) : turn n 0 = 0 := by funext i; simp [turn, dot]

theorem isLinear_turn (n : V) : IsLinearMap ℝ (turn n) where
  map_add v w := by funext i; simp only [turn, dot, Fin.sum_univ_three, Pi.add_apply]; ring
  map_smul c v := by funext i; simp only [turn, dot, Fin.sum_univ_three, Pi.smul_apply, smul_eq_mul]; ring

/-- the half turn as a continuous linear map -/
noncomputable def turnL (n : V) : V →L[ℝ] V := LinearMap.toContinuousLinearMap (isLinear_turn n).mk'

theorem turnL_apply (n v : V) : turnL n v = turn n v := rfl

/-- a slope that does not change under the half turn about `n` points along `n` -/
theorem slope_along {n : V} (A : V →L[ℝ] ℝ) (h : A.comp (turnL n) = A) (v : V) :
    A v = dot n v / dot n n * A n := by
  have h1 : A (turn n v) = A v := by rw [← turnL_apply, ← ContinuousLinearMap.comp_apply, h]
  have h2 : turn n v = (2 * (dot n v / dot n n)) • n - v := by funext i; simp [turn]
  rw [h2, map_sub, map_smul, smul_eq_mul] at h1
  linarith

/-- a function that does not change under the half turn has such a slope at every place on the axis -/
theorem slope_of_even {n x : V} {f : V → ℝ} (hf : DifferentiableAt ℝ f x) (hx : turn n x = x)
    (h : ∀ v, f (turn n v) = f v) : (fderiv ℝ f x).comp (turnL n) = fderiv ℝ f x := by
  have h1 : HasFDerivAt (fun v => f (turn n v)) ((fderiv ℝ f x).comp (turnL n)) x := by
    have h2 : HasFDerivAt (fun v => turn n v) (turnL n) x := (turnL n).hasFDerivAt
    exact HasFDerivAt.comp (g := f) x (by rw [hx]; exact hf.hasFDerivAt) h2
  have h3 : (fun v => f (turn n v)) = f := funext h
  rw [h3] at h1
  exact h1.fderiv.symm

/-- **Blind to the numbering.** Let an energy of two fluxes (i) know them only by their lengths and the
angle between them, (ii) count only the sum of two fluxes that point the same way, and (iii) have a slope
at the host's flux `P0 ≠ 0` with no second flux. Then the push on charge of the second label is the host's
own push, whole. -/
theorem whole_push_if_numbering_is_blind {Ψ : (Fin 2 → V) → ℝ} {P0 : V} (hP : P0 ≠ 0)
    (inv : ∀ A B A' B' : V, dot A A = dot A' A' → dot A B = dot A' B' → dot B B = dot B' B' →
      Ψ ![A, B] = Ψ ![A', B'])
    (blind : ∃ u : ℝ → ℝ, ∀ a b, 0 ≤ a → 0 ≤ b → Ψ ![a • P0, b • P0] = u (a + b))
    (hΨ : DifferentiableAt ℝ Ψ ![P0, 0]) (i : Fin 3) : Dk 1 i Ψ ![P0, 0] = Dk 0 i Ψ ![P0, 0] := by
  obtain ⟨u, hu⟩ := blind
  -- the energy as a function of one flux, the other held
  have e0 : HasFDerivAt (fun v : V => (![v, 0] : Fin 2 → V)) (ContinuousLinearMap.single ℝ (fun _ : Fin 2 => V) 0) P0 := by
    have h : (fun v : V => (![v, 0] : Fin 2 → V)) = ⇑(ContinuousLinearMap.single ℝ (fun _ : Fin 2 => V) 0) := by
      funext v k; fin_cases k <;> simp
    rw [h]; exact ContinuousLinearMap.hasFDerivAt _
  have e1 : HasFDerivAt (fun v : V => (![P0, v] : Fin 2 → V)) (ContinuousLinearMap.single ℝ (fun _ : Fin 2 => V) 1) 0 := by
    have h : (fun v : V => (![P0, v] : Fin 2 → V))
        = fun v => ![P0, 0] + ContinuousLinearMap.single ℝ (fun _ : Fin 2 => V) 1 v := by
      funext v k; fin_cases k <;> simp
    rw [h]; exact (ContinuousLinearMap.hasFDerivAt _).const_add _
  have d0 := hΨ.hasFDerivAt.comp P0 e0
  have d1 := HasFDerivAt.comp (g := Ψ) (0 : V) hΨ.hasFDerivAt e1
  have s0 : Dk 0 i Ψ ![P0, 0] = fderiv ℝ (fun v : V => Ψ ![v, 0]) P0 (Pi.single i 1) := by
    rw [show (fun v : V => Ψ ![v, 0]) = Ψ ∘ fun v : V => (![v, 0] : Fin 2 → V) from rfl, d0.fderiv]; rfl
  have s1 : Dk 1 i Ψ ![P0, 0] = fderiv ℝ (fun v : V => Ψ ![P0, v]) 0 (Pi.single i 1) := by
    rw [show (fun v : V => Ψ ![P0, v]) = Ψ ∘ fun v : V => (![P0, v] : Fin 2 → V) from rfl, d1.fderiv]; rfl
  have c0 := slope_along _ (slope_of_even (n := P0) (f := fun v : V => Ψ ![v, 0]) d0.differentiableAt (turn_axis hP)
    fun v => inv _ _ _ _ (turn_dot_turn hP v) (by simp [dot]) rfl)
  have c1 := slope_along _ (slope_of_even (n := P0) (f := fun v : V => Ψ ![P0, v]) d1.differentiableAt (turn_zero P0)
    fun v => inv _ _ _ _ rfl (dot_turn hP v) (turn_dot_turn hP v))
  -- along the ray both energies are `u (1 + t)`
  have r0 : HasDerivAt (fun t : ℝ => Ψ ![P0 + t • P0, 0]) (fderiv ℝ (fun v : V => Ψ ![v, 0]) P0 P0) 0 := by
    have h1 : HasDerivAt (fun t : ℝ => P0 + t • P0) P0 0 := by
      simpa using ((hasDerivAt_id (0 : ℝ)).smul_const P0).const_add P0
    have h2 : HasFDerivAt (fun v : V => Ψ ![v, 0]) (fderiv ℝ (fun v : V => Ψ ![v, 0]) P0) (P0 + (0 : ℝ) • P0) := by
      rw [zero_smul, add_zero]
      exact (show DifferentiableAt ℝ (fun v : V => Ψ ![v, 0]) P0 from d0.differentiableAt).hasFDerivAt
    exact h2.comp_hasDerivAt (0 : ℝ) h1
  have r1 : HasDerivAt (fun t : ℝ => Ψ ![P0, t • P0]) (fderiv ℝ (fun v : V => Ψ ![P0, v]) 0 P0) 0 := by
    have h1 : HasDerivAt (fun t : ℝ => t • P0) P0 0 := by
      simpa using (hasDerivAt_id (0 : ℝ)).smul_const P0
    have h2 : HasFDerivAt (fun v : V => Ψ ![P0, v]) (fderiv ℝ (fun v : V => Ψ ![P0, v]) 0) ((0 : ℝ) • P0) := by
      rw [zero_smul]
      exact (show DifferentiableAt ℝ (fun v : V => Ψ ![P0, v]) 0 from d1.differentiableAt).hasFDerivAt
    exact h2.comp_hasDerivAt (0 : ℝ) h1
  have same : ∀ t ∈ Ici (0 : ℝ), Ψ ![P0, t • P0] = Ψ ![P0 + t • P0, 0] := by
    intro t ht
    have h1 := hu 1 t zero_le_one ht
    have h2 := hu (1 + t) 0 (by have : (0 : ℝ) ≤ t := ht; linarith) le_rfl
    rw [one_smul] at h1
    rw [add_smul, one_smul, zero_smul, add_zero] at h2
    rw [h1, h2]
  have key : fderiv ℝ (fun v : V => Ψ ![P0, v]) 0 P0 = fderiv ℝ (fun v : V => Ψ ![v, 0]) P0 P0 :=
    (uniqueDiffWithinAt_Ici (0 : ℝ)).eq_deriv _ r1.hasDerivWithinAt
      (r0.hasDerivWithinAt.congr same (same 0 (mem_Ici.2 le_rfl)))
  rw [s0, s1, c0, c1, key]

/-- **No shared push, two labels.** Host and satellite each have their own flux, but the energy is blind to
the numbering. Then the host's pull and the push on the satellite's cold part add up to nothing again,
and everything of `no_shared_push` follows. -/
theorem no_push_by_labels_alone (g0 : V) :
    ∀ (Ψ : (Fin 2 → V) → ℝ) (U : Set (Fin 2 → V)) (Q : V → Fin 2 → V) (ρ : Fin 2 → V → ℝ) (P0 : V) (K : ℝ),
      P0 ≠ 0 →
      (∀ A B A' B' : V, dot A A = dot A' A' → dot A B = dot A' B' → dot B B = dot B' B' →
        Ψ ![A, B] = Ψ ![A', B']) →
      (∃ u : ℝ → ℝ, ∀ a b, 0 ≤ a → 0 ≤ b → Ψ ![a • P0, b • P0] = u (a + b)) →
      ManySetting Ψ U Q ρ ![P0, 0] K → (∀ x, ρ 0 x = 0) → 0 < ∫ x, ρ 1 x →
      (∀ i, g0 i + Dk 0 i Ψ ![P0, 0] = 0) →
      (∀ i, ∫ x, ρ 1 x * (g0 i + Dk 1 i Ψ (Q x)) = 0) ∧
      ∀ (m : ℝ) (F : V), 0 < m →
        let q := ∫ x, ρ 1 x
        let stars : V := fun i => (m * g0 i + F i) / m
        let cold : V := fun i => ((∫ x, ρ 1 x * (g0 i + Dk 1 i Ψ (Q x))) - F i) / q
        (stars = cold ↔ ∀ i, F i / m = -(g0 i * (q / (m + q)))) ∧
        (len F / m < len g0 * (q / (m + q)) → stars ≠ cold) ∧
        (stars = cold → ∀ i, stars i = g0 i * (m / (m + q))) ∧
        ∀ i, m * stars i + q * cold i = m * g0 i := by
  intro Ψ U Q ρ P0 K hP inv blind h only hq rest
  have nil (i : Fin 3) : ∫ x, ρ 1 x * (g0 i + Dk 1 i Ψ (Q x)) = 0 := by
    have h1 : ∫ x, ρ 1 x * (g0 i + Dk 1 i Ψ (Q x)) = (∫ x, ρ 1 x * g0 i) + ∫ x, ρ 1 x * Dk 1 i Ψ (Q x) := by
      rw [← integral_add ((h.charge 1).mul_const _) (h.integrable_push 1 i)]
      exact integral_congr_ae (ae_of_all _ fun x => by simp only []; ring)
    have hl : ∀ l, l ≠ (1 : Fin 2) → ∀ x, ρ l x = 0 := by
      intro l hl x
      have : l = 0 := by fin_cases l; rfl; exact absurd rfl hl
      rw [this]; exact only x
    rw [h1, net_push_one_label h hl i, integral_mul_const,
      whole_push_if_numbering_is_blind hP inv blind (h.diff h.value0) i]
    linear_combination (∫ x, ρ 1 x) * rest i
  exact ⟨nil, fun m F hm => falls (N := fun i => ∫ x, ρ 1 x * (g0 i + Dk 1 i Ψ (Q x))) hm hq F nil⟩

end LCC25
#print axioms LCC25.slope_along
#print axioms LCC25.slope_of_even
#print axioms LCC25.whole_push_if_numbering_is_blind
#print axioms LCC25.no_push_by_labels_alone
