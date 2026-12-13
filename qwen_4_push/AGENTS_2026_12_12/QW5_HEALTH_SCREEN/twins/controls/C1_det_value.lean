import QW5HS_HealthScreen
import Mathlib.Tactic

/-! C1 — control for T1: the twin with its mutation undone. The determinant at (1,1,k=1,omega=1) is
exactly -64 (the lane's L21 `det_sample_11`). Must COMPILE. -/

noncomputable section

namespace CtrlC1det

open DRV1

theorem control_det_value : Matrix.det (Matrix.of (fun i j => km1M 1 1 1 1 i j)) = -64 :=
  QW5HS.det_sample_11

end CtrlC1det
