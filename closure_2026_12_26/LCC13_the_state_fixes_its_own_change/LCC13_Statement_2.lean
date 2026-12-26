import LCC13_Statement
/-! LCC13, second set of frozen statements: THE STATE AS ONE WOULD MEASURE IT. Written after the first set was proved, because a reader pointed out that the first set's state holds k_ij, the bending with the helper's part taken off, and that nobody can measure k_ij without knowing helper and clock.
Here the state holds the usual bending K_ij instead: half the rate at which the shape of the slice changes, by the clock's own time. Nothing of clock, push, even numbers or helper is given. Nothing is proved here: every `def G... : Prop` is a target, every `def F... : Prop` an altered statement that is to be proved false.
Information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 are FITTED (every a0 > 0 is allowed here); footings never pooled. -/
open MeasureTheory Set
namespace LCC13
open LCC1 LCC2 LCC3
open LCC10 (Shape)

variable {k : ℕ}

/-- the usual K_ij: half the rate at which the shape changes, by the clock's own time (the story is told without drift). `Story.bend` is this less h_ij times the helper's spreading over sqrt(h) N -/
noncomputable def Story.usual (S : Story k) (e : Event) : Shape := fun i j => D 0 (fun z => S.h z i j) e / (2 * S.N e)

/-- THE SAME STATE AS ONE WOULD MEASURE IT at the time t: shape, how fast it changes, places and speeds. Nothing is said of the clock's rate, of the push, of the even numbers or of the helper -/
structure Seen (t : ℝ) (S S' : Story k) : Prop where
  shape : ∀ e, e 0 = t → S'.h e = S.h e
  usual : ∀ e, e 0 = t → S'.usual e = S.usual e
  spots : ∀ j e, e 0 = t → S'.F.v j e = S.F.v j e
  speed : ∀ j e, e 0 = t → S'.speed j e = S.speed j e

/-- G5. THE HELPER'S PART OF THE BENDING IS TOLD BY THE REST. Two motions that the action allows, in the same state as one would measure it at one moment, their slices numbered at the same pace there, are in the same state in the sense of the first set too -/
def G5 : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (J : Set ℝ) (A t lo hi d C : ℝ) (S S' : Story k), IsOpen J → t ∈ J → 0 < A → Stuff K A → Motion w K J A S → Motion w K J A S' →
  Seen t S S' → Pace A t S S' → Reach w K A t S lo hi d C → Same t S S'

/-- G6. THE STATE AS ONE WOULD MEASURE IT FIXES CLOCK AND PUSH, AND ITS OWN CHANGE: G1 and G2 with the usual bending given instead of k_ij -/
def G6 : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (J : Set ℝ) (A t lo hi d C : ℝ) (S S' : Story k), IsOpen J → t ∈ J → 0 < A → Stuff K A → Motion w K J A S → Motion w K J A S' →
  Seen t S S' → Pace A t S S' → Reach w K A t S lo hi d C → Told w t S S' ∧ (Shallow w K A t S lo hi d → Moves K t S S')

/-- G7. THE TWO WAYS TO TELL A STATE ARE ONE, within the reach of both theorems -/
def G7 : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (J : Set ℝ) (A t lo hi d C : ℝ) (S S' : Story k), IsOpen J → t ∈ J → 0 < A → Stuff K A → Motion w K J A S → Motion w K J A S' →
  Pace A t S S' → Reach w K A t S lo hi d C → Shallow w K A t S lo hi d → (Seen t S S' ↔ Same t S S')

/-! ## Altered statements, to be proved false -/

/-- F4. "With the usual bending given, the numbering of the slices need not be matched." False -/
def F4 : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (J : Set ℝ) (A t lo hi d C : ℝ) (S S' : Story k), IsOpen J → t ∈ J → 0 < A → Stuff K A → Motion w K J A S → Motion w K J A S' →
  Seen t S S' → Reach w K A t S lo hi d C → Shallow w K A t S lo hi d → Told w t S S'

/-- F5. "With the usual bending given, the helper itself is fixed." False -/
def F5 : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (J : Set ℝ) (A t lo hi d C : ℝ) (S S' : Story k), IsOpen J → t ∈ J → 0 < A → Stuff K A → Motion w K J A S → Motion w K J A S' →
  Seen t S S' → Pace A t S S' → Reach w K A t S lo hi d C → Shallow w K A t S lo hi d → ∀ e, e 0 = t → S'.l e = S.l e

/-- F6. "How fast the clock's rate itself changes is fixed too." False: the same universe, its slices numbered at a pace that changes. It is no motion of anything, only of the numbering -/
def F6 : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (J : Set ℝ) (A t lo hi d C : ℝ) (S S' : Story k), IsOpen J → t ∈ J → 0 < A → Stuff K A → Motion w K J A S → Motion w K J A S' →
  Seen t S S' → Pace A t S S' → Reach w K A t S lo hi d C → Shallow w K A t S lo hi d → ∀ e, e 0 = t → D 0 S'.N e = D 0 S.N e

end LCC13
