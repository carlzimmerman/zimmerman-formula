import SPS4_Main
open scoped RealInnerProductSpace
namespace SPS4
/-- M2: the proof of StmtZero offered to SPS1's coupling G_cs = 1 -/
theorem m2 : StmtM2 := by
  intro X Gcb Gcc Nb Ns Ns' Nk
  funext x; simp [calmPot]
end SPS4
