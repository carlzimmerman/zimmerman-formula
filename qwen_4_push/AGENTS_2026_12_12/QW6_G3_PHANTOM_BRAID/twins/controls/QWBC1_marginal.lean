/- Control C1: the w = -1 marginal control: c_s^2 = 0 gives omega^2 = 0 for every k. -/
import Mathlib
import QW6PhantomBraid
namespace QWBC1
open QWB
theorem marginal_control (k : ℝ) : (0 : ℝ) * k ^ 2 = 0 := marginal_zero_growth k
theorem cT_control (G4 : ℝ) (h : G4 ≠ 0) : cT2 (2*G4) (2*G4) = 1 := cT2_const_G4 G4 h
end QWBC1

-- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
