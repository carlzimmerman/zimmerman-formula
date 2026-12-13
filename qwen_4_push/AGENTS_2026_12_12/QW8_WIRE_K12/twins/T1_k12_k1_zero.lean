/-
# QW8_WIRE_K12 — TW8_T1_k12_k1_zero (TWIN)

Lane `qwen_4_push/AGENTS_2026_12_12/QW8_WIRE_K12`, qwen_4_push wave 2026-12-12.
Information only: this twin adopts nothing and changes no gate word.

The frozen kill condition of QW7D_K12_QSLOT Part A, in Lean: at `k1 = 0` the reduced
symmetriser `diag(1/k1, 1/k2)` is not positive definite (Lean's `1/0 = 0` kills the slot), so the
instantiation MUST NOT compile. This file is the twin that tries it; the build requires a
non-zero exit with an error INSIDE this file.
-/
import QW7D_K12

namespace TW8

/-- TWIN T1: the K12 instantiation at `k1 = 0` (the record's numbers with the first magnitude
killed). Must be REJECTED: `0 < 0` is unsolvable. -/
theorem t1_k12_k1_zero : QW7D.SymmetriserExists :=
  QW7D.symmetriser_exists_of_pos 0 (1 / 8) (by norm_num) (by norm_num)

end TW8

/-!
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
-/
