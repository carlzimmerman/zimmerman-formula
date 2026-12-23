/- GWP1: a push that never exceeds a limit c. Units of a0: D the flux of the cold charge, b the ordinary pull, so the whole pull is b + D.
   P is any push that does not fall when the flux grows (form B's, or the threshold clock's); min (P D) c is the push that gives way.
   Information only; adopts nothing; kappa = 1/2, 5.41 and L* are FITTED. -/
import Mathlib

open Set

namespace GWP1

/-- The capped push still does not fall when the flux grows: that is the condition for a convex energy. -/
theorem capped_monotone {P : ℝ → ℝ} (hP : Monotone P) (c : ℝ) : Monotone fun D => min (P D) c :=
  fun _ _ h => min_le_min (hP h) le_rfl

/-- An energy whose slope is the capped push is convex. -/
theorem capped_energy_convex {P W : ℝ → ℝ} (hP : Monotone P) (c : ℝ) (hW : ∀ D, HasDerivAt W (min (P D) c) D) :
    ConvexOn ℝ univ W := by
  have hd : deriv W = fun D => min (P D) c := funext fun D => (hW D).deriv
  exact Monotone.convexOn_univ_of_deriv (fun D => (hW D).differentiableAt) (hd ▸ capped_monotone hP c)

/-- Where the flux is above c - b nothing can be held at rest: the net force points inward, whatever P is. -/
theorem nothing_rests {P : ℝ → ℝ} {b c D : ℝ} (h : c - b < D) : min (P D) c - (b + D) < 0 := by
  have := min_le_right (P D) c
  linarith

/-- In particular a place whose whole pull is above the limit holds no cold matter at rest. -/
theorem no_rest_above {P : ℝ → ℝ} {b c D : ℝ} (hr : min (P D) c = b + D) : b + D ≤ c :=
  hr ▸ min_le_right _ _

/-- Below the limit nothing changes: a rest point of the old push with pull at most c stays one. -/
theorem old_rest_stays {P : ℝ → ℝ} {b c D : ℝ} (hr : P D = b + D) (hc : b + D ≤ c) : min (P D) c = b + D := by
  rw [hr, min_eq_left hc]

/-- The rest point at the limit itself is unstable: a little more flux and the force points inward, a little less and it points outward. -/
theorem limit_is_unstable {P : ℝ → ℝ} {b c D x : ℝ} (hr : b + D = c) (hx : 0 < x) (hp : c ≤ P (D - x)) :
    min (P (D + x)) c - (b + (D + x)) < 0 ∧ 0 < min (P (D - x)) c - (b + (D - x)) := by
  refine ⟨nothing_rests (by linarith), ?_⟩
  rw [min_eq_right hp]
  linarith

/-- Two streams at one place with the loss: the common motion is kept, their difference shrinks. m and n are the masses, f the factor of one step. -/
theorem loss_keeps_momentum {m n u v f : ℝ} (h : 0 < m + n) :
    let V := (m * u + n * v) / (m + n)
    m * (V + (u - V) * f) + n * (V + (v - V) * f) = m * u + n * v := by
  intro V
  have hV : V * (m + n) = m * u + n * v := div_mul_cancel₀ _ h.ne'
  linear_combination (1 - f) * hV

#print axioms capped_energy_convex
#print axioms nothing_rests
#print axioms no_rest_above
#print axioms old_rest_stays
#print axioms limit_is_unstable
#print axioms loss_keeps_momentum

end GWP1
