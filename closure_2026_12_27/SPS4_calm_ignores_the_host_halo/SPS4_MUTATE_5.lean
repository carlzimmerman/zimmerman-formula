import SPS4_Main
open scoped RealInnerProductSpace
namespace SPS4
/-- M5: the proof of StmtNoScreen offered to a constant extra pull -/
theorem m5 : StmtM5 := by
  intro K F hF
  have e1 := hF 2 0 (by norm_num) le_rfl
  have e2 := hF 1 1 one_pos zero_le_one
  norm_num at e1 e2
  linarith
end SPS4
