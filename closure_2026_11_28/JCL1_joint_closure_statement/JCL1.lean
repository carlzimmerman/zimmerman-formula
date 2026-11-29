/-
JCL1 logic certificate (written 2026-11-29, after the closure statement of 2026-11-28, for a deposit; disclosed).
Lane closure_2026_11_28/JCL1_joint_closure_statement, section 6 ("Combinations") of JOINT_CLOSURE_STATEMENT.md.
kappa = 1/2 FITTED; not theory closed. Adopts nothing.
Certifies LOGIC ONLY: propositional consequences of which hypotheses each route of the no-go
(closure_2026_11_24/NOGO1_counted_once_halo_no_go/THEOREM.md, section 3) uses. No physics, no number, no label, no verdict.
A route applies when all the hypotheses it uses hold: C1 uses H1, H3, H5, H12; C2 uses H1, H4, H6, H7; C3 uses H8;
C4 uses H1, H3, H9, H10; C5 uses H10. A halo escapes the no-go only if no route applies.
  J1 four_exits: keeping H1, H3 (counted-once charge, static slaving) and H7 (the law's own demand), escaping every
     route needs four exits at once: (not H5 or not H12), (not H4 or not H6), not H8, not H10.
  J2 drop_H1_escapes_three: without H1 the routes C1, C2 and C4 do not apply.
  J3 drop_H1_leaves_C3_C5: not H1 alone does not remove C3 or C5 (a model where H1 fails and both still apply).
  J4 drop_H9_escapes_only_C4: without H9 the route C4 does not apply.
  J5 drop_H9_leaves_the_rest: not H9 alone does not remove C1, C2, C3 or C5 (a model where all four still apply).
  J6 one_exit_is_not_enough: with H1, H3, H7 kept, dropping H8 alone leaves a route applying whenever H10 holds.
-/
import Mathlib

namespace JCL1

theorem J1_four_exits (H1 H3 H4 H5 H6 H7 H8 H9 H10 H12 : Prop) (k1 : H1) (k3 : H3) (k7 : H7)
    (noC1 : ¬ (H1 ∧ H3 ∧ H5 ∧ H12)) (noC2 : ¬ (H1 ∧ H4 ∧ H6 ∧ H7)) (noC3 : ¬ H8)
    (_noC4 : ¬ (H1 ∧ H3 ∧ H9 ∧ H10)) (noC5 : ¬ H10) :
    (¬ H5 ∨ ¬ H12) ∧ (¬ H4 ∨ ¬ H6) ∧ ¬ H8 ∧ ¬ H10 := by
  refine ⟨?_, ?_, noC3, noC5⟩
  · by_cases h5 : H5
    · exact Or.inr (fun h12 => noC1 ⟨k1, k3, h5, h12⟩)
    · exact Or.inl h5
  · by_cases h4 : H4
    · exact Or.inr (fun h6 => noC2 ⟨k1, h4, h6, k7⟩)
    · exact Or.inl h4

theorem J2_drop_H1_escapes_three (H1 H3 H4 H5 H6 H7 H9 H10 H12 : Prop) (d : ¬ H1) :
    ¬ (H1 ∧ H3 ∧ H5 ∧ H12) ∧ ¬ (H1 ∧ H4 ∧ H6 ∧ H7) ∧ ¬ (H1 ∧ H3 ∧ H9 ∧ H10) :=
  ⟨fun h => d h.1, fun h => d h.1, fun h => d h.1⟩

theorem J3_drop_H1_leaves_C3_C5 : ∃ H1 H8 H10 : Prop, ¬ H1 ∧ H8 ∧ H10 :=
  ⟨False, True, True, not_false, trivial, trivial⟩

theorem J4_drop_H9_escapes_only_C4 (H1 H3 H9 H10 : Prop) (d : ¬ H9) : ¬ (H1 ∧ H3 ∧ H9 ∧ H10) :=
  fun h => d h.2.2.1

theorem J5_drop_H9_leaves_the_rest :
    ∃ H1 H3 H4 H5 H6 H7 H8 H9 H10 H12 : Prop,
      ¬ H9 ∧ (H1 ∧ H3 ∧ H5 ∧ H12) ∧ (H1 ∧ H4 ∧ H6 ∧ H7) ∧ H8 ∧ H10 :=
  ⟨True, True, True, True, True, True, True, False, True, True,
    not_false, ⟨trivial, trivial, trivial, trivial⟩, ⟨trivial, trivial, trivial, trivial⟩, trivial, trivial⟩

theorem J6_one_exit_is_not_enough (H8 H10 : Prop) (_d8 : ¬ H8) (h10 : H10) : ¬ (¬ H8 ∧ ¬ H10) :=
  fun h => h.2 h10

end JCL1
