import QW4B7_NovikovKruskal

/-!
# Control A (must COMPILE)

Twin A with the mutation undone: the record's PG clock has NO finite limit at the bifurcation sphere
(BHS1 A10, `BHS1H.A10.no_limit_Tp` at `M = 1`).
-/

noncomputable section
namespace QW4B7CtrlA
open Filter Topology

theorem pg_clock_no_finite_limit :
    ¬ ∃ L : ℝ, Tendsto (fun r => BHS1H.A10.Tp 1 0 r) (𝓝[>] (2*(1:ℝ))) (𝓝 L) :=
  BHS1H.A10.no_limit_Tp (M := 1) (by norm_num)

end QW4B7CtrlA

-- qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
