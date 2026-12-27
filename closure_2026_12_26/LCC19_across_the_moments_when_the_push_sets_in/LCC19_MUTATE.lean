import LCC19_All
import LCC19_All2
import LCC19_Join
/-! Must NOT compile: true proofs offered for altered statements or for another target, LCC18's own theorems offered for the wider class, proofs that leave out a condition; first for the first set, then for `join`, then for the second set; and two proofs with a hole. -/
namespace LCC19
open LCC13 LCC15 LCC18
example : F1 := h2
example : F2 := h2
example : F3 := h1
example : F4 := h4
example : F5 := h1
example : F6 := h1
example : F7 := h4
example : F8 := x0
example : F8 := fun _ _ _ _ _ _ _ _ _ M => M
example : X0 := fun _ _ _ _ _ _ M => M
example : X1 := h2
example : X2 := h1
example : X3 := h4
example : X4 := h3
example : X8 := x9
example : X9 := x8
example : X1 := LCC18.h1
example : X2 := LCC18.h2
example : X3 := LCC18.h3
example : X4 := LCC18.h4
example : X5 := LCC18.h5
example : X6 := LCC18.h6
example : X6 := ⟨h6.1, h6.2.1, h6.2.1⟩
example : X7 := ⟨x7.1, x7.1⟩
example : X1 := fun k w K J A B t S S' oJ cJ ht hA hK _ thr M M' F F' L pc W => h1 k w K J A B t S S' oJ cJ ht hA hK hK thr M M' F F' L pc W
example : X1 := fun k w K J A B t S S' oJ cJ ht hA hK hC thr M M' F F' L pc _ => h1 k w K J A B t S S' oJ cJ ht hA hK hC thr M M' F F' L pc pc
example : X7 := ⟨x7.1, fun k w K J A B t S S' oJ _ ht hA hK hC thr M M' F F' L pc W => x7.2 k w K J A B t S S' oJ oJ ht hA hK hC thr M M' F F' L pc W⟩
example : X9 := fun k w K J A t lo hi d C S S' oJ ht hA hK M M' pc R => ⟨(x9 k w K J A t lo hi d C S S' oJ ht hA hK M M' pc R).1, (x9 k w K J A t lo hi d C S S' oJ ht hA hK M M' pc R).1⟩
example : X10 := fun k w K J Z A S oJ _ hA hK F s => x10 k w K J Z A S oJ oJ hA hK F s
example : X10 := fun k w K J Z A S oJ fZ hA hK F _ => x10 k w K J Z A S oJ fZ hA hK F F
example : X10 := fun _ _ _ _ _ _ _ _ _ _ _ F s => ⟨F, s⟩
example : ¬ F1 := f2_false
example : ¬ F2 := f1_false
example : ¬ F8 := f7_false
example {k : ℕ} {w : LCC3.Law} {K : Fin k → LCC3.Kind} {J : Set ℝ} {A t0 : ℝ} {S : LCC13.Story k} (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) (before : Motion w K (J ∩ Set.Iio t0) A S) (after : Motion w K (J ∩ Set.Ioi t0) A S) : Motion w K J A S :=
  join oJ hA hK before.toFits before after
example {k : ℕ} {w : LCC3.Law} {K : Fin k → LCC3.Kind} {J : Set ℝ} {A t0 : ℝ} {S : LCC13.Story k} (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) (F : Fits w J A S) (before : Motion w K (J ∩ Set.Iio t0) A S) : Motion w K J A S :=
  join oJ hA hK F before before
example : G1 := y1
example : G1 := fun k w K J Z A B t S S' oJ cJ ap ht hA hK hC thr M M' F F' L pc W I => (y1 k w K J Z A B t S S' oJ cJ ap ht hA hK hC thr M M' F F' L pc W I).1
example : G2 := fun _ _ _ _ _ _ _ _ _ _ _ M => M.between
example : G2 := fun k w K J Z A S oJ ap hA hK M => (y0 k w K J Z A S oJ ap hA hK).1 M
example : Y0 := fun k w K J Z A S oJ ap hA hK => ⟨(y0 k w K J Z A S oJ ap hA hK).1, fun _ _ M => M⟩
example : Y0 := fun k w K J Z A S oJ ap hA hK => ⟨(y0 k w K J Z A S oJ ap hA hK).1, (y0 k w K J Z A S oJ oJ hA hK).2⟩
example : Y1 := h1
example : X1 := y1
example : Y1 := y2
example : Y2 := y1
example : Y3 := h2
example : Y1 := fun k w K J Z A B t S S' oJ cJ ap ht hA hK hC thr M M' F F' L pc W _ => y1 k w K J Z A B t S S' oJ cJ ap ht hA hK hC thr M M' F F' L pc W W
example : Y1 := fun k w K J Z A B t S S' oJ cJ ap ht hA hK hC thr M M' F F' L pc W I => y1 k w K J Z A B t S S' oJ cJ ap ht hA hK hC thr M.toJoined M' F F' L pc W I
example : Y1 := fun k w K J Z A B t S S' oJ cJ ap ht hA hK hC thr M M' F F' L pc W I => ⟨h1 k w K (J \ Z) A B t S S' (Shut.open_off oJ ap) cJ ht hA hK hC (fun e he => thr e he.1) M.between M'.between F F' L pc W, (y1 k w K J Z A B t S S' oJ cJ ap ht hA hK hC thr M M' F F' L pc W I).2⟩
example : Y1 := fun k w K J Z A B t S S' oJ cJ ap ht hA hK hC thr M M' F F' L pc W I => ⟨(y1 k w K J Z A B t S S' oJ cJ ap ht hA hK hC thr M M' F F' L pc W I).1, (y1 k w K J Z A B t S S' oJ cJ ap ht hA hK hC thr M M' F F' L pc W I).1⟩
example : Y2 := fun k w K J Z A B t S S' oJ cJ ap ht hA hK hC thr M M' F F' L pc W I => y2 k w K J Z A B t S S' oJ oJ ap ht hA hK hC thr M M' F F' L pc W I
example : ∀ (k : ℕ) (w : LCC3.Law) (K : Fin k → LCC3.Kind) (J Z : Set ℝ) (A : ℝ) (S : LCC13.Story k), Joined w K J Z A S → Passes w K J Z A S := fun _ _ _ _ _ _ _ M => M
example : ¬ G1 := g2_false
example : ¬ G2 := g1_false
example : ¬ G2 := f8_false
theorem hole : X1 := sorry
theorem hole2 : Y1 := sorry
end LCC19
#print axioms LCC19.hole
#print axioms LCC19.hole2
