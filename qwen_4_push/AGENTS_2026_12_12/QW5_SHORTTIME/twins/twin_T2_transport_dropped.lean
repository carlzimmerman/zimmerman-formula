import QW5ShortTimeType

/-!
# Twin T2 — charge conservation along labels with the TRANSPORT TERM DROPPED (must FAIL)

Lane QW5_SHORTTIME. The frozen E1 is `Q_tau + V Q_u = 0`; dropping the label transport means
claiming `Q_tau = 0` and hence `d/dtau Q(tau, X tau) = 0` for the moving field `Q tau u = tau`
(`Q_tau = 1`, `Q_u = 0`) with `V = 1` and `X tau = tau`. The true derivative is `1`, the dropped
claim is `0`.
-/

namespace QW5ShortTime

theorem twin_transport_dropped : HasDerivAt (fun s : ℝ => s) 0 0 := by
  have h : HasDerivAt (fun s : ℝ => s) 1 0 := hasDerivAt_id 0
  simpa using h

end QW5ShortTime

/-!
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
-/
