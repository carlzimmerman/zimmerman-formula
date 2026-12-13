import QW5W_Instances

/-! # Twin 3 — the two `Fact` instances that make `2` an admissible `Lp` exponent are removed from
instance search; second countability of `L²(Ω)` must become unavailable (must NOT compile) -/

noncomputable section

open MeasureTheory Topology
open QW5.S2bBuild
open scoped Topology ENNReal

attribute [-instance] QW5.Wseq.fact_one_le_two QW5.Wseq.fact_two_ne_top

namespace QW5.Wseq.TwinNoFact

theorem twin_no_fact (a b : ℝ) : SecondCountableTopology (Lp ℝ 2 (μΩ a b)) :=
  inferInstance

end QW5.Wseq.TwinNoFact
