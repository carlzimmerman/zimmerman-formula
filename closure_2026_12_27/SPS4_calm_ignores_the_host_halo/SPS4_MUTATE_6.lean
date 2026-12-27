import SPS4_Main
open scoped RealInnerProductSpace
namespace SPS4
/-- M6: the proof of StmtMomentum offered to "momentum kept" -/
theorem m6 : StmtM6 := by
  intro G mk ms d hG hk hs hd
  have : 0 < G * ms * mk / d ^ 2 := by positivity
  linarith
end SPS4
