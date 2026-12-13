import QW7CVA_Content

/-!
QW7_CERT_V2_AUDIT control T1 — the twin with its mutation undone: the symmetriser comes from the
record's `QW5JF.Hred_posDef` through `QW7CVA.symmetriser_exists`, not from an axiom. Must COMPILE and
print exactly the three standard axioms.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
-/

namespace QW7CVATwin1Control

open TheoryOfGravity

theorem symmetriser_from_proof : SymmetriserExists := QW7CVA.symmetriser_exists

#print axioms QW7CVATwin1Control.symmetriser_from_proof

end QW7CVATwin1Control

-- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
