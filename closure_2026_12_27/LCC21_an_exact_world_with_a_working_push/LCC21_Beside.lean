import LCC21_All
import LCC21_Flat
/-! BESIDE THE FROZEN TEXT. Nothing here is a target; all of it was stated and proved after the freeze. -/
open MeasureTheory Set
namespace LCC21
open LCC1 LCC2 LCC3 LCC13 LCC19
/-- The frozen entry `ways` says "there is r > 0", and Lean reads that r as a whole number: more than was meant. What was meant, a pace that is any number above zero, follows from it -/
theorem ways_meant {c : Par} {om : ℝ} {w : Law} {K : Fin 5 → Kind} {S : Story 5} {u : Fin 5 → Space} (H : Held c om w K S u) :
    ∃ r : ℝ, 0 < r ∧ u 1 = r • EuclideanSpace.single 1 1 ∧ u 2 = -u 1 ∧ u 3 = r • EuclideanSpace.single 2 1 ∧ u 4 = -u 3 := by
  obtain ⟨r, r0, a, b, c, d⟩ := H.ways
  exact ⟨r, Nat.cast_pos.2 r0, by rw [a, Nat.cast_smul_eq_nsmul], b, by rw [c, Nat.cast_smul_eq_nsmul], d⟩
/-- WHAT EVERY WORLD AT REST MADE OF FLAT SHEETS COSTS (`Price`, in `LCC21_Flat`) -/
theorem flat_price : ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (A : ℝ) (S : Story k) (u : Fin k → Space), 0 < A → Stuff K A → LCC13.Motion w K univ A S → Rests S u → Price w K A S :=
  fun _ _ _ _ _ _ hA hK M R => sheets_price hA hK M R
/-- so the world of W1 has to pay it too -/
theorem w1_pays {c : Par} {om : ℝ} {w : Law} {K : Fin 5 → Kind} {S : Story 5} {u : Fin 5 → Space} (H : Held c om w K S u) : Price w K (2 * Real.pi) S :=
  sheets_price (by have := Real.pi_pos; linarith) H.stuff H.motion H.rests
end LCC21
#print axioms LCC21.ways_meant
#print axioms LCC21.flat_price
#print axioms LCC21.w1_pays
