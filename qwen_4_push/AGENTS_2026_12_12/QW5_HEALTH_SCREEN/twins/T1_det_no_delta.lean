import QW5HS_HealthScreen
import Mathlib.Tactic

/-! T1 — twin of L1/L21 (FROZEN_CRITERIA section 6). MUTATION: the determinant claimed WITHOUT the
dispersion factor — the Delta factor dropped, `det = -16 k^4` alone. The true value at
(eps, alpha, k, omega) = (1, 1, 1, 1) is -64 (L21 `det_sample_11`), so this must NOT compile. -/

noncomputable section

namespace TwinT1det

open DRV1

theorem twin_det_no_delta :
    Matrix.det (Matrix.of (fun i j => km1M 1 1 1 1 i j)) = -16 := by
  rw [Matrix.det_fin_three]
  simp [Matrix.of_apply, km1M]
  norm_num

end TwinT1det
