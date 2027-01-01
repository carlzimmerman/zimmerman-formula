import LCC25_Remainder

/-! LCC25, part 3: the divergence theorem on a cube (Mathlib's) and how little can go through its surface. -/
namespace LCC25
open Finset MeasureTheory Set

/-- the cube `[-L, L]^3` -/
def cube (L : ℝ) : Set V := Icc (fun _ => -L) (fun _ => L)

/-- the size `‖x‖` of a triple is its largest coordinate, so the cube is a ball of this size -/
theorem cube_eq_closedBall {L : ℝ} (hL : 0 ≤ L) : cube L = Metric.closedBall (0 : V) L := by
  ext x
  simp only [cube, mem_closedBall_zero_iff, pi_norm_le_iff_of_nonneg hL, Real.norm_eq_abs, abs_le,
    Set.mem_Icc]
  exact ⟨fun h i => ⟨h.1 i, h.2 i⟩, fun h => ⟨fun i => (h i).1, fun i => (h i).2⟩⟩

theorem measurableSet_cube (L : ℝ) : MeasurableSet (cube L) := measurableSet_Icc

theorem isCompact_cube (L : ℝ) : IsCompact (cube L) := isCompact_Icc

/-- a point of a face of the cube has size `L` -/
theorem norm_face {L c : ℝ} (hL : 0 ≤ L) (hc : |c| = L) (j : Fin 3) {y : Fin 2 → ℝ}
    (hy : y ∈ Icc ((fun _ => -L : V) ∘ j.succAbove) ((fun _ => L : V) ∘ j.succAbove)) :
    ‖(j.insertNth c y : V)‖ = L := by
  apply le_antisymm
  · rw [pi_norm_le_iff_of_nonneg hL]
    rw [Fin.forall_iff_succAbove j]
    refine ⟨by simp [hc], fun i => ?_⟩
    rw [Fin.insertNth_apply_succAbove, Real.norm_eq_abs, abs_le]
    exact ⟨hy.1 i, hy.2 i⟩
  · have h := norm_le_pi_norm (j.insertNth c y : V) j
    rwa [Fin.insertNth_apply_same, Real.norm_eq_abs, hc] at h

/-- the area of a face is `(2L)^2` -/
theorem area_face {L : ℝ} (hL : 0 ≤ L) (j : Fin 3) :
    (volume : Measure (Fin 2 → ℝ)).real (Icc ((fun _ => -L : V) ∘ j.succAbove) ((fun _ => L : V) ∘ j.succAbove))
      = 4 * L ^ 2 := by
  rw [measureReal_def, Real.volume_Icc_pi_toReal (fun i => by simp; linarith)]
  simp; ring

/-- the integral over a face is at most area times the largest value -/
theorem face_le {L M c : ℝ} (hL : 0 ≤ L) (hc : |c| = L) {f : V → ℝ} (hM : ∀ x, ‖x‖ = L → |f x| ≤ M)
    (j : Fin 3) :
    |∫ y in Icc ((fun _ => -L : V) ∘ j.succAbove) ((fun _ => L : V) ∘ j.succAbove), f (j.insertNth c y)|
      ≤ M * (4 * L ^ 2) := by
  rw [← area_face hL j, ← Real.norm_eq_abs]
  refine norm_setIntegral_le_of_norm_le_const ?_ fun y hy => hM _ (norm_face hL hc j hy)
  exact isCompact_Icc.measure_lt_top

/-- **Gauss on the cube.** The divergence of a row `R_j`, summed over the cube, is at most
`24 L^2` (six faces of area `4 L^2`) times the largest `|R_j|` on the surface. -/
theorem cube_surface {L M : ℝ} (hL : 0 ≤ L) {R : Fin 3 → V → ℝ}
    (hR : ∀ j, ∀ x ∈ cube L, DifferentiableAt ℝ (R j) x) (hM : ∀ j x, ‖x‖ = L → |R j x| ≤ M)
    (hi : IntegrableOn (fun x => ∑ j, D j (R j) x) (cube L)) :
    |∫ x in cube L, ∑ j, D j (R j) x| ≤ 24 * L ^ 2 * M := by
  have h := integral_divergence_of_hasFDerivAt_off_countable' (fun _ => -L : V) (fun _ => L)
    (fun i => by simp; linarith) R (fun j x => fderiv ℝ (R j) x) ∅ countable_empty
    (fun j x hx => (hR j x hx).continuousAt.continuousWithinAt)
    (fun x hx j => (hR j x ⟨fun i => (hx.1 i trivial).1.le, fun i => (hx.1 i trivial).2.le⟩).hasFDerivAt) hi
  have hL' : |(-L)| = L := by rw [abs_neg, abs_of_nonneg hL]
  have h2 : ∫ x in cube L, ∑ j, D j (R j) x = _ := h
  rw [h2]
  refine (abs_sum_le_sum_abs _ _).trans ?_
  have h3 (j : Fin 3) := (abs_sub _ _).trans (add_le_add
    (face_le (c := L) hL (abs_of_nonneg hL) (hM j) j) (face_le (c := -L) hL hL' (hM j) j))
  refine (sum_le_sum fun j _ => h3 j).trans (le_of_eq ?_)
  simp; ring

end LCC25
#print axioms LCC25.cube_eq_closedBall
#print axioms LCC25.norm_face
#print axioms LCC25.area_face
#print axioms LCC25.face_le
#print axioms LCC25.cube_surface
