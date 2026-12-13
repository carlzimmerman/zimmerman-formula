import QW5W_Instances

/-! # Control 3 — twin 3 with the two `Fact` instances left in place (must COMPILE) -/

noncomputable section

open MeasureTheory Topology
open QW5.S2bBuild
open scoped Topology ENNReal

namespace QW5.Wseq.ControlNoFact

theorem control_second_countable (a b : ℝ) : SecondCountableTopology (Lp ℝ 2 (μΩ a b)) :=
  inferInstance

end QW5.Wseq.ControlNoFact
