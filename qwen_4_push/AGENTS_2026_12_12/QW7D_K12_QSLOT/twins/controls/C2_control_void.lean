/-
CONTROL C2 (QW7D_QSLOT) — MUST COMPILE. The void control: `MemberBalance` is satisfiable (C = -1), so
it is not `True` and not empty, and with `Q = -1` it satisfies all three identities of
`StationaryMember` (T = 1 + Q = 0).

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
-/
import QW7D_QSLOT

namespace QW7D

theorem control_void_satisfies : MemberBalance (fun _ : ℝ => -1) 1 1 2 ∧
    StationaryMember (fun _ : ℝ => -1) (fun _ : ℝ => -1) 1 1 2 :=
  ⟨void_balance 1 1 2, void_stationary 1 1 2⟩

end QW7D
