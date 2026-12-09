/-
G11A_MUTATE: one entry flipped against G11A.lean -- the bin-1 ceiling is asserted ABOVE the
2 sigma floor.  It must fail to compile (the lane's `run_lean.sh` requires exit != 0).
-/
import Mathlib

namespace G11A

/-- The flipped entry: a charge ceiling of 9.96e11 Msun at 0.762 Mpc is asserted to exceed
1335 (i.e. the datum minus 2 sigma).  False: 9.96e11/(pi 762000^2) = 0.546. -/
theorem bin1_ceiling_lt_two_sigma :
    (1335 : ℝ) < (996000000000 : ℝ) / (Real.pi * (762000 : ℝ) ^ 2) := by
  have hpi : (3.141592 : ℝ) < Real.pi := Real.pi_gt_d6
  rw [lt_div_iff₀ (by positivity)]
  nlinarith [hpi, Real.pi_pos]

end G11A
