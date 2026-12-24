import LCC4_Grav
/-! The second change of gravity's part is the sum of what the even ripple gives and what the shift gives. -/
open Set Filter Topology
open scoped ContDiff
namespace LCC6
open LCC1 LCC2 LCC3 LCC4

set_option maxHeartbeats 2000000 in
set_option maxRecDepth 100000 in
lemma grav_split (lam Lam a p A C : ℝ) (b Ad Cd : Fin 4 → ℝ) (bd : Fin 4 → Fin 4 → ℝ) (H : Tab) (K : Slopes) :
    gravRS lam Lam a p A C b Ad Cd bd H K = gravRS lam Lam a p A C (fun _ => 0) Ad Cd (fun _ _ => 0) H K + gravRS lam Lam a p 0 0 b (fun _ => 0) (fun _ => 0) bd H K := by
  unfold gravRS; ring
lemma grav_none (lam Lam a p A C : ℝ) (b Ad Cd : Fin 4 → ℝ) (bd : Fin 4 → Fin 4 → ℝ) : gravRS lam Lam a p A C b Ad Cd bd 0 0 = 0 := by simp [gravRS]
end LCC6
