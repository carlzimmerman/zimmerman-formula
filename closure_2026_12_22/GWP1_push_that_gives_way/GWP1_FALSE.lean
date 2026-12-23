/- GWP1, altered statement, proved false: without a limit on the push, "nothing rests above c - b" does not hold. The limit does the work.
   Information only; adopts nothing; kappa = 1/2, 5.41 and L* are FITTED. -/
import Mathlib

namespace GWP1

theorem without_a_limit_it_can_rest : ¬ ∀ (P : ℝ → ℝ) (b c D : ℝ), Monotone P → c - b < D → P D - (b + D) < 0 := by
  intro h
  have := h (fun x => 2 * x) 1 1 2 (fun _ _ hxy => by simpa using hxy) (by norm_num)
  norm_num at this

#print axioms without_a_limit_it_can_rest

end GWP1
