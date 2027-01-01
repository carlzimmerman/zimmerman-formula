import LCC25_Finite

/-! LCC25, part 23: the finite cube, exactly. What the push on the charge in a cube misses of charge times
host's push is the leftover stress that passes through the surface: nothing is thrown away, nothing has to
be small, and the host's field may be as uneven as it likes. -/
namespace LCC25
open Finset MeasureTheory Set

/-- what flows out of the cube of half width `L` of a row `R`: over each pair of faces, what passes at `+L`
less what passes at `-L` -/
noncomputable def outflow (L : ℝ) (R : Fin 3 → V → ℝ) : ℝ :=
  ∑ j : Fin 3, ((∫ y in Icc ((fun _ => -L : V) ∘ j.succAbove) ((fun _ => L : V) ∘ j.succAbove), R j (j.insertNth L y))
    - ∫ y in Icc ((fun _ => -L : V) ∘ j.succAbove) ((fun _ => L : V) ∘ j.succAbove), R j (j.insertNth (-L) y))

/-- **T8 (a), exact.** For any cube and any value `P0` at which the energy has a slope, as the host's flux at
the satellite: the whole push on the calm charge in the cube is that charge times the push at `P0`, plus the
leftover stress `rest` (second order in `P - P0`) that passes through the surface. -/
theorem net_push_exact {Ψ : V → ℝ} {P : V → V} {ρ : V → ℝ} (P0 : V) {L : ℝ} (hL : 0 ≤ L)
    (energy : ∀ x ∈ cube L, DifferentiableAt ℝ Ψ (P x)) (flux : ∀ x ∈ cube L, DifferentiableAt ℝ P x)
    (pushes : ∀ x ∈ cube L, DifferentiableAt ℝ (push Ψ P) x)
    (source : ∀ x ∈ cube L, ∑ j, D j (fun z => P z j) x = ρ x)
    (no_curl : ∀ x ∈ cube L, ∀ i j, D j (fun z => push Ψ P z i) x = D i (fun z => push Ψ P z j) x)
    (charge : IntegrableOn ρ (cube L)) (i : Fin 3) :
    ∫ x in cube L, ρ x * push Ψ P x i
      = D i Ψ P0 * (∫ x in cube L, ρ x) + outflow L fun j x => rest Ψ P0 (P x) i j := by
  set T : Fin 3 → V → ℝ := fun j z => fam (fun _ : Unit => fun z => P z - P0)
    (fun _ => fun z k => push Ψ P z k - D k Ψ P0) (beside Ψ P P0) z i j with hT
  have hp (x : V) (hx : x ∈ cube L) : ∀ _ : Unit, DifferentiableAt ℝ (fun z => P z - P0) x :=
    fun _ => (flux x hx).sub_const P0
  have hη (x : V) (hx : x ∈ cube L) : ∀ _ : Unit, DifferentiableAt ℝ (fun z k => push Ψ P z k - D k Ψ P0) x :=
    fun _ => differentiableAt_pi.2 fun k => (differentiableAt_pi.1 (pushes x hx) k).sub_const _
  have he (x : V) (hx : x ∈ cube L) : HasFDerivAt (beside Ψ P P0)
      (∑ _ : Unit, ∑ l, (P x - P0) l • fderiv ℝ (fun z => push Ψ P z l - D l Ψ P0) x) x := by
    simpa using hasFDerivAt_beside P0 (energy x hx) (flux x hx) (pushes x hx)
  have hR (j : Fin 3) (x : V) (hx : x ∈ cube L) : DifferentiableAt ℝ (T j) x :=
    (hasFDerivAt_fam (hp x hx) (hη x hx) (he x hx) i j).differentiableAt
  have dv (x : V) (hx : x ∈ cube L) : ∑ j, D j (T j) x = ρ x * (push Ψ P x i - D i Ψ P0) := by
    have h0 := div_fam (hp x hx) (hη x hx) (he x hx) i
    have h1 : ∑ j, D j (fun z => (P z - P0) j) x = ρ x := by
      rw [← source x hx]; exact sum_congr rfl fun j _ => by simp [D, fderiv_sub_const]
    have h2 (j : Fin 3) : D j (fun z => push Ψ P z i - D i Ψ P0) x - D i (fun z => push Ψ P z j - D j Ψ P0) x = 0 := by
      have := no_curl x hx i j
      simp only [D, fderiv_sub_const] at this ⊢
      rw [this, sub_self]
    simp only [Finset.univ_unique, sum_singleton] at h0
    rw [hT, h0, h1]; simp [h2]
  have hc : ContinuousOn (fun x => push Ψ P x i - D i Ψ P0) (cube L) := fun x hx =>
    ((continuousAt_pi.1 (pushes x hx).continuousAt i).sub continuousAt_const).continuousWithinAt
  obtain ⟨B, hB⟩ := (isCompact_cube L).exists_bound_of_continuousOn hc
  have i1 : IntegrableOn (fun x => ρ x * (push Ψ P x i - D i Ψ P0)) (cube L) :=
    Integrable.mul_bdd charge (hc.aestronglyMeasurable (measurableSet_cube L))
      ((ae_restrict_iff' (measurableSet_cube L)).2 (ae_of_all _ hB))
  have i2 : IntegrableOn (fun x => ρ x * D i Ψ P0) (cube L) := charge.mul_const _
  have i3 : IntegrableOn (fun x => ρ x * push Ψ P x i) (cube L) := by
    refine (i1.add i2).congr (ae_of_all _ fun x => ?_)
    simp only [Pi.add_apply]; ring
  have hi : IntegrableOn (fun x => ∑ j, D j (T j) x) (cube L) :=
    i1.congr_fun (fun x hx => (dv x hx).symm) (measurableSet_cube L)
  have gauss : ∫ x in cube L, ∑ j, D j (T j) x = outflow L T :=
    integral_divergence_of_hasFDerivAt_off_countable' (fun _ => -L : V) (fun _ => L)
      (fun i => by simp; linarith) T (fun j x => fderiv ℝ (T j) x) ∅ countable_empty
      (fun j x hx => (hR j x hx).continuousAt.continuousWithinAt)
      (fun x hx j => (hR j x ⟨fun i => (hx.1 i trivial).1.le, fun i => (hx.1 i trivial).2.le⟩).hasFDerivAt) hi
  rw [setIntegral_congr_fun (measurableSet_cube L) dv] at gauss
  have face (j : Fin 3) {c : ℝ} (hc' : |c| = L) :
      ∫ y in Icc ((fun _ => -L : V) ∘ j.succAbove) ((fun _ => L : V) ∘ j.succAbove), T j (j.insertNth c y)
        = ∫ y in Icc ((fun _ => -L : V) ∘ j.succAbove) ((fun _ => L : V) ∘ j.succAbove),
            rest Ψ P0 (P (j.insertNth c y)) i j := by
    refine setIntegral_congr_fun measurableSet_Icc fun y hy => ?_
    have hx : (j.insertNth c y : V) ∈ cube L := by
      rw [cube_eq_closedBall hL, mem_closedBall_zero_iff]; exact (norm_face hL hc' j hy).le
    exact fam_beside (energy _ hx) i j
  have same : outflow L T = outflow L fun j x => rest Ψ P0 (P x) i j := by
    unfold outflow
    exact sum_congr rfl fun j _ => by
      rw [face j (abs_of_nonneg hL), face j (show |(-L)| = L by rw [abs_neg, abs_of_nonneg hL])]
  have h3 : ∫ x in cube L, ρ x * (push Ψ P x i - D i Ψ P0)
      = (∫ x in cube L, ρ x * push Ψ P x i) - D i Ψ P0 * ∫ x in cube L, ρ x := by
    rw [mul_comm (D i Ψ P0), ← integral_mul_const, ← integral_sub i3 i2]
    exact integral_congr_ae (ae_of_all _ fun x => by simp only []; ring)
  rw [h3, same] at gauss
  linarith

/-- **No shared push, exact.** With the host at rest at `P0`, its pull and the push on the calm charge in the
cube add up to the surface term and no more. -/
theorem no_shared_push_exact {Ψ : V → ℝ} {P : V → V} {ρ : V → ℝ} {P0 g0 : V} {L : ℝ} (hL : 0 ≤ L)
    (energy : ∀ x ∈ cube L, DifferentiableAt ℝ Ψ (P x)) (flux : ∀ x ∈ cube L, DifferentiableAt ℝ P x)
    (pushes : ∀ x ∈ cube L, DifferentiableAt ℝ (push Ψ P) x)
    (source : ∀ x ∈ cube L, ∑ j, D j (fun z => P z j) x = ρ x)
    (no_curl : ∀ x ∈ cube L, ∀ i j, D j (fun z => push Ψ P z i) x = D i (fun z => push Ψ P z j) x)
    (charge : IntegrableOn ρ (cube L)) (still : ∀ i, g0 i + D i Ψ P0 = 0) (i : Fin 3) :
    g0 i * (∫ x in cube L, ρ x) + ∫ x in cube L, ρ x * push Ψ P x i
      = outflow L fun j x => rest Ψ P0 (P x) i j := by
  rw [net_push_exact P0 hL energy flux pushes source no_curl charge i]
  linear_combination (∫ x in cube L, ρ x) * still i

end LCC25
#print axioms LCC25.net_push_exact
#print axioms LCC25.no_shared_push_exact
