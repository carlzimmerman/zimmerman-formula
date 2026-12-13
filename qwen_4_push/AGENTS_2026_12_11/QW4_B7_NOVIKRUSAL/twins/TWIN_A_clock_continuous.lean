import QW4B7_NovikovKruskal

/-!
# TWIN A (must FAIL to compile)

The record's PG clock `T_+` claimed to have a finite limit at the bifurcation sphere — i.e. continuity
across the bifurcation WITHOUT the coordinate proof. BHS1 A10 proves the opposite
(`BHS1H.A10.no_limit_Tp`); the proof below is that theorem handed to the opposite goal, so the failure is
on content.
-/

noncomputable section
namespace QW4B7TwinA
open Filter Topology

theorem pg_clock_has_finite_limit :
    ∃ L : ℝ, Tendsto (fun r => BHS1H.A10.Tp 1 0 r) (𝓝[>] (2*(1:ℝ))) (𝓝 L) := by
  exact BHS1H.A10.no_limit_Tp (M := 1) (by norm_num)

end QW4B7TwinA

-- qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
