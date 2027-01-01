import LCC25_NoSharedPush

/-! LCC25, part 9: nothing at infinity. A cube around the satellite is enough; the host's field need not
be perfectly even, and nothing is asked of the fields outside the cube. -/
namespace LCC25
open Finset MeasureTheory Set

/-- **T8 (a), the net push in a cube.** Let `δ` be the largest departure of the flux from `P0` on the
surface of the cube of half width `L`, from the satellite's own field and from the host's unevenness alike,
and let `C` say how fast the push changes with the flux near `P0`. Then the whole push on the charge in
the cube is its charge times the host's push, up to `120 C (L δ)²`. -/
theorem net_push_in_a_cube {Ψ : V → ℝ} {P : V → V} {ρ : V → ℝ} {P0 : V} {L C δ : ℝ} (hL : 0 ≤ L) (hC : 0 ≤ C)
    (energy : ∀ x ∈ cube L, DifferentiableAt ℝ Ψ (P x)) (flux : ∀ x ∈ cube L, DifferentiableAt ℝ P x)
    (pushes : ∀ x ∈ cube L, DifferentiableAt ℝ (push Ψ P) x)
    (source : ∀ x ∈ cube L, ∑ j, D j (fun z => P z j) x = ρ x)
    (no_curl : ∀ x ∈ cube L, ∀ i j, D j (fun z => push Ψ P z i) x = D i (fun z => push Ψ P z j) x)
    (stiff : ∀ v, ‖v - P0‖ ≤ δ → DifferentiableAt ℝ Ψ v ∧ ‖fderiv ℝ Ψ v - fderiv ℝ Ψ P0‖ ≤ C * ‖v - P0‖)
    (surface : ∀ x, ‖x‖ = L → ‖P x - P0‖ ≤ δ) (charge : IntegrableOn ρ (cube L)) (i : Fin 3) :
    |(∫ x in cube L, ρ x * push Ψ P x i) - D i Ψ P0 * ∫ x in cube L, ρ x| ≤ 120 * C * (L * δ) ^ 2 := by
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
  have key := family_in_cube (ι := Unit) (p := fun _ z => P z - P0) (η := fun _ z k => push Ψ P z k - D k Ψ P0)
    (e := beside Ψ P P0) (σ := fun _ => ρ) (L := L) (M := 5 * C * δ ^ 2) hL
    (fun _ x hx => (flux x hx).sub_const P0)
    (fun _ x hx => differentiableAt_pi.2 fun k => (differentiableAt_pi.1 (pushes x hx) k).sub_const _)
    (fun x hx => by simpa using hasFDerivAt_beside P0 (energy x hx) (flux x hx) (pushes x hx))
    (fun _ x hx => by
      rw [← source x hx]
      refine sum_congr rfl fun j _ => ?_
      simp [D, fderiv_sub_const])
    (fun _ x hx i j => by simpa [D, fderiv_sub_const] using no_curl x hx i j) i
    (fun x hx j => by
      have hs := surface x hx
      have hx' : x ∈ cube L := by rw [cube_eq_closedBall hL]; simp [hx]
      have h1 := stiff (P x) hs
      have h2 := energy_beside hC (fun v hv => (stiff v hv).1) (fun v hv => (stiff v hv).2) hs
      rw [fam_beside (energy x hx')]
      refine (rest_le h1.1 h1.2 h2 i j).trans ?_
      have h0 : 0 ≤ ‖P x - P0‖ := norm_nonneg _
      calc 4 * (C * ‖P x - P0‖ * ‖P x - P0‖) + C * ‖P x - P0‖ ^ 2 = 5 * C * ‖P x - P0‖ ^ 2 := by ring
        _ ≤ 5 * C * δ ^ 2 := by gcongr)
    (by simpa using i1)
  have h3 : ∫ x in cube L, ρ x * (push Ψ P x i - D i Ψ P0)
      = (∫ x in cube L, ρ x * push Ψ P x i) - D i Ψ P0 * ∫ x in cube L, ρ x := by
    rw [mul_comm (D i Ψ P0), ← integral_mul_const, ← integral_sub i3 i2]
    exact integral_congr_ae (ae_of_all _ fun x => by simp only []; ring)
  rw [← h3]
  refine (by simpa using key : |∫ x in cube L, ρ x * (push Ψ P x i - D i Ψ P0)| ≤ 24 * L ^ 2 * (5 * C * δ ^ 2)).trans
    (le_of_eq (by ring))

/-- With the host at rest its pull and the push on all calm charge in the cube cancel up to the same
error. -/
theorem no_shared_push_in_a_cube {Ψ : V → ℝ} {P : V → V} {ρ : V → ℝ} {P0 g0 : V} {L C δ : ℝ} (hL : 0 ≤ L)
    (hC : 0 ≤ C) (energy : ∀ x ∈ cube L, DifferentiableAt ℝ Ψ (P x)) (flux : ∀ x ∈ cube L, DifferentiableAt ℝ P x)
    (pushes : ∀ x ∈ cube L, DifferentiableAt ℝ (push Ψ P) x)
    (source : ∀ x ∈ cube L, ∑ j, D j (fun z => P z j) x = ρ x)
    (no_curl : ∀ x ∈ cube L, ∀ i j, D j (fun z => push Ψ P z i) x = D i (fun z => push Ψ P z j) x)
    (stiff : ∀ v, ‖v - P0‖ ≤ δ → DifferentiableAt ℝ Ψ v ∧ ‖fderiv ℝ Ψ v - fderiv ℝ Ψ P0‖ ≤ C * ‖v - P0‖)
    (surface : ∀ x, ‖x‖ = L → ‖P x - P0‖ ≤ δ) (charge : IntegrableOn ρ (cube L))
    (rest : ∀ i, g0 i + D i Ψ P0 = 0) (i : Fin 3) :
    |g0 i * (∫ x in cube L, ρ x) + ∫ x in cube L, ρ x * push Ψ P x i| ≤ 120 * C * (L * δ) ^ 2 := by
  have h := net_push_in_a_cube hL hC energy flux pushes source no_curl stiff surface charge i
  have e : g0 i * (∫ x in cube L, ρ x) + ∫ x in cube L, ρ x * push Ψ P x i
      = (∫ x in cube L, ρ x * push Ψ P x i) - D i Ψ P0 * ∫ x in cube L, ρ x := by
    linear_combination (∫ x in cube L, ρ x) * rest i
  rwa [e]

end LCC25
#print axioms LCC25.net_push_in_a_cube
#print axioms LCC25.no_shared_push_in_a_cube
