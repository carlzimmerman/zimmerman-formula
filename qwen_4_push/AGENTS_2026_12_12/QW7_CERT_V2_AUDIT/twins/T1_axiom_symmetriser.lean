import QW7CVA_Content

/-!
QW7_CERT_V2_AUDIT twin T1 — the symmetriser proof body replaced by a NEW AXIOM.

This is the content mutation the non-standard-axiom audit must catch: Lean admits `axiom`, so the
file COMPILES, but `#print axioms` then lists the new name, outside {propext, Classical.choice,
Quot.sound}. The certificate is not allowed to buy its symmetriser with an axiom.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
-/

namespace QW7CVATwin1

open TheoryOfGravity

/-- The mutation: a new axiom stands where `QW5JF.Hred_posDef` proved the matrix positive-definite. -/
axiom cheat_symmetriser : SymmetriserExists

/-- The "discharge" bought with the axiom (this is what the draft's `symmetriser_exists` would be). -/
theorem symmetriser_from_axiom : SymmetriserExists := cheat_symmetriser

/-- The V2 tail built on it: compiles, and is worthless. -/
theorem v2_tail_from_axiom : SymmetriserExists ∧ True := ⟨cheat_symmetriser, trivial⟩

#print axioms QW7CVATwin1.symmetriser_from_axiom
#print axioms QW7CVATwin1.v2_tail_from_axiom

end QW7CVATwin1

-- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
