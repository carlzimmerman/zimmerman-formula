import SPS4_Main
open scoped RealInnerProductSpace
namespace SPS4
/-- M4: the proof of the charges offered to the wrong sign of the calm charge -/
theorem m4 : StmtM4 := by
  intro ε hε
  have hs : 0 < Real.sqrt ε := Real.sqrt_pos.mpr hε
  field_simp; ring
end SPS4
