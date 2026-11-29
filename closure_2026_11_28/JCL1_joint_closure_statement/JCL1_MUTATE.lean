/-
JCL1 logic certificate, WRONG TWIN (written 2026-11-29). Every theorem below is a false variant of the one in JCL1.lean
with the same proof attempt, and must FAIL to compile.
  J1: the hypothesis that route C3 does not apply is dropped, yet "not H8" is still claimed.
  J2: the conclusion claims C3's hypothesis H8 fails too (it does not follow from "not H1").
  J3: the model is asked to make H8 false as well as true.
  J4: dropping H9 is claimed to remove route C1.
  J5: the model is asked to make H9 true as well as false.
  J6: the conclusion is reversed.
kappa = 1/2 FITTED; not theory closed. Adopts nothing. Logic only.
-/
import Mathlib

namespace JCL1_MUTATE

theorem J1_four_exits (H1 H3 H4 H5 H6 H7 H8 H9 H10 H12 : Prop) (k1 : H1) (k3 : H3) (k7 : H7)
    (noC1 : ¬ (H1 ∧ H3 ∧ H5 ∧ H12)) (noC2 : ¬ (H1 ∧ H4 ∧ H6 ∧ H7))
    (_noC4 : ¬ (H1 ∧ H3 ∧ H9 ∧ H10)) (noC5 : ¬ H10) :
    (¬ H5 ∨ ¬ H12) ∧ (¬ H4 ∨ ¬ H6) ∧ ¬ H8 ∧ ¬ H10 := by
  refine ⟨?_, ?_, noC3, noC5⟩
  · by_cases h5 : H5
    · exact Or.inr (fun h12 => noC1 ⟨k1, k3, h5, h12⟩)
    · exact Or.inl h5
  · by_cases h4 : H4
    · exact Or.inr (fun h6 => noC2 ⟨k1, h4, h6, k7⟩)
    · exact Or.inl h4

theorem J2_drop_H1_escapes_three (H1 H3 H4 H5 H6 H7 H8 H12 : Prop) (d : ¬ H1) :
    ¬ (H1 ∧ H3 ∧ H5 ∧ H12) ∧ ¬ (H1 ∧ H4 ∧ H6 ∧ H7) ∧ ¬ H8 :=
  ⟨fun h => d h.1, fun h => d h.1, fun h => d h.1⟩

theorem J3_drop_H1_leaves_C3_C5 : ∃ H1 H8 H10 : Prop, ¬ H1 ∧ H8 ∧ ¬ H8 ∧ H10 :=
  ⟨False, True, True, not_false, trivial, trivial⟩

theorem J4_drop_H9_escapes_only_C4 (H1 H3 H5 H9 H12 : Prop) (d : ¬ H9) : ¬ (H1 ∧ H3 ∧ H5 ∧ H12) :=
  fun h => d h.2.2.1

theorem J5_drop_H9_leaves_the_rest :
    ∃ H1 H3 H4 H5 H6 H7 H8 H9 H10 H12 : Prop,
      ¬ H9 ∧ H9 ∧ (H1 ∧ H3 ∧ H5 ∧ H12) ∧ (H1 ∧ H4 ∧ H6 ∧ H7) ∧ H8 ∧ H10 :=
  ⟨True, True, True, True, True, True, True, False, True, True,
    not_false, ⟨trivial, trivial, trivial, trivial⟩, ⟨trivial, trivial, trivial, trivial⟩, trivial, trivial⟩

theorem J6_one_exit_is_not_enough (H8 H10 : Prop) (_d8 : ¬ H8) (h10 : H10) : ¬ H8 ∧ ¬ H10 :=
  fun h => h.2 h10

end JCL1_MUTATE
