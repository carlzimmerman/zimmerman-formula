import QW5Chain5Core

/-! TWIN T1 (must FAIL on content): the transport sign flipped. The real theorem
`velocity_of_transport` gives `V = -Q_tau/Q_u`; this twin claims `V = Q_tau/Q_u` with the same
proof script, so the mutation must break the proof. Control: controls/control_T1_transport_sign.lean
(same file, mutation undone). -/

namespace QW5Chain5

theorem twin_transport_sign {Qt Qu V : ℝ} (hQu : Qu ≠ 0) (h : Qt + V * Qu = 0) :
    V = Qt / Qu := by
  field_simp
  linarith

end QW5Chain5

/-!
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
-/
