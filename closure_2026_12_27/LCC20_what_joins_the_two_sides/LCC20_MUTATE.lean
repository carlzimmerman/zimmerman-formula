import LCC20_All
import LCC19_All2
/-! Must NOT compile: true proofs offered for another target or for an altered statement, LCC19's own theorems offered for these, proofs that leave out a condition; and two proofs with a hole. -/
namespace LCC20
open LCC13 LCC15 LCC19
example : R0 := r5
example : R1 := r2
example : R2 := r1
example : R3 := r4
example : R4 := r3
example : R5 := r1
example : F1 := r2
example : F4 := r2
example : F5 := r1
example : R3 := y1
example : R4 := y3
example : LCC19.Y1 := r3
example : LCC19.Y3 := r4
example : ¬ F1 := f2_false
example : ¬ F2 := f3_false
example : ¬ F3 := f1_false
example : ¬ F4 := f5_false
example : ¬ F5 := f4_false
example : ¬ F4 := LCC19.g1_false
example : ¬ F5 := LCC19.g2_false
-- F1: "how the slices are numbered" read off from the names at the moment
example : F1 := fun k w K J Z A S oJ ap hA hK W nw sl id wi ins st => (r2 k w K J Z A S oJ ap hA hK W (r0.2 k w K J S.F S.l st)).2 ⟨nw, nw, sl, id⟩ wi ins
-- F2: the flux below the threshold taken from the numbering
example : F2 := fun k w K J Z A S oJ ap hA hK W nw pc id wi ins st => (r2 k w K J Z A S oJ ap hA hK W (r0.2 k w K J S.F S.l st)).2 ⟨nw, pc, pc, id⟩ wi ins
-- F3: the speed of bits without rest mass taken from the flux
example : F3 := fun k w K J Z A S oJ ap hA hK W nw pc sl wi ins st => (r2 k w K J Z A S oJ ap hA hK W (r0.2 k w K J S.F S.l st)).2 ⟨nw, pc, sl, sl⟩ wi ins
-- F4: what the action says between the moments, offered for the moments too
example : F4 := fun k w K J Z A S oJ ap hA hK W nm wi ins => (r2 k w K J Z A S oJ ap hA hK W (r0.2 k w K J S.F S.l W.between.obeys)).2 nm wi ins
-- F5: the pieces offered for the whole
example : F5 := fun _ _ _ _ _ _ _ _ _ _ _ W _ _ _ _ => W.between
-- R0: a world made of pieces offered as one motion; its moments offered as more
example : R0 := ⟨fun k w K J Z A S oJ ap hA hK => ⟨fun M => ⟨M, ((r0.1 k w K J Z A S oJ ap hA hK).1 M).2⟩, (r0.1 k w K J Z A S oJ ap hA hK).2⟩, r0.2⟩
example : R0 := ⟨fun k w K J Z A S oJ ap hA hK => ⟨(r0.1 k w K J Z A S oJ ap hA hK).1, fun Z' ap' W => ⟨((r0.1 k w K J Z A S oJ ap hA hK).2 Z' ap' W).1, fun nm => nm⟩⟩, r0.2⟩
example : R0 := ⟨r0.1, fun _ _ _ _ _ _ s => s⟩
-- R1: with less than LCC19 asks; between the moments only
example : R1 := fun k w K J Z A S oJ ap hA hK W P => r1 k w K J Z A S oJ ap hA hK W P.toJoined
example : R1 := fun _ _ _ _ _ _ _ _ _ _ _ W _ => W.between.obeys
example : R1 := fun k w K J Z A S oJ _ hA hK W P => r1 k w K J Z A S oJ oJ hA hK W P
-- R2: (a) alone; (b) without the names; the limits off the moments offered for the moments; the action between the moments only
example : R2 := fun k w K J Z A S oJ ap hA hK W st => (r2 k w K J Z A S oJ ap hA hK W st).1
example : R2 := fun k w K J Z A S oJ ap hA hK W st => ⟨(r2 k w K J Z A S oJ ap hA hK W st).1, fun _ wi ins => (r2 k w K J Z A S oJ ap hA hK W st).2 W wi ins⟩
example : R2 := fun k w K J Z A S oJ ap hA hK W st => ⟨(r2 k w K J Z A S oJ ap hA hK W st).1, fun nm wi _ => (r2 k w K J Z A S oJ ap hA hK W st).2 nm wi wi⟩
example : R2 := fun k w K J Z A S oJ ap hA hK W _ => r2 k w K J Z A S oJ ap hA hK W (r0.2 k w K (J \ Z) S.F S.l W.between.obeys)
example : ∀ (k : ℕ) (w : LCC3.Law) (K : Fin k → LCC3.Kind) (J Z : Set ℝ) (A : ℝ) (S : Story k), IsOpen J → Apart J Z → 0 < A → Stuff K A → Halves w K J Z A S → Firm w K J S.F S.l := fun k w K J Z _ S _ _ _ _ W => r0.2 k w K (J \ Z) S.F S.l W.between.obeys
-- R3: the second world without the action's word at the moments; times with a gap; the one moment told among the later ones
example : R3 := fun k w K J Z A B t S S' oJ cJ ap ht hA hK hC thr W W' nm nm' st _ F F' L pc wi ins => r3 k w K J Z A B t S S' oJ cJ ap ht hA hK hC thr W W' nm nm' st st F F' L pc wi ins
example : R3 := fun k w K J Z A B t S S' oJ _ ap ht hA hK hC thr W W' nm nm' st st' F F' L pc wi ins => r3 k w K J Z A B t S S' oJ oJ ap ht hA hK hC thr W W' nm nm' st st' F F' L pc wi ins
example : R3 := fun k w K J Z A B t S S' oJ cJ ap ht hA hK hC thr W W' nm _ st st' F F' L pc wi ins => r3 k w K J Z A B t S S' oJ cJ ap ht hA hK hC thr W W' nm nm st st' F F' L pc wi ins
example : R3 := fun k w K J Z A B t S S' oJ cJ ap ht hA hK hC thr W W' nm nm' st st' F F' L pc wi _ => r3 k w K J Z A B t S S' oJ cJ ap ht hA hK hC thr W W' nm nm' st st' F F' L pc wi wi
-- R5: one half for both
example : R5 := fun k w K J Z A S oJ ap hA hK W nm wi ins => ⟨(r5 k w K J Z A S oJ ap hA hK W nm wi ins).1, (r5 k w K J Z A S oJ ap hA hK W nm wi ins).1⟩
example : R5 := fun k w K J Z A S oJ ap hA hK W nm wi ins => ⟨⟨fun s => s, fun P => r1 k w K J Z A S oJ ap hA hK W P⟩, (r5 k w K J Z A S oJ ap hA hK W nm wi ins).2⟩
theorem hole : R2 := sorry
theorem hole2 : R3 := sorry
end LCC20
#print axioms LCC20.hole
#print axioms LCC20.hole2
