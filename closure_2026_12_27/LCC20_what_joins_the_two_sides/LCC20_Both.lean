import LCC20_Zero
import LCC20_Pass2
import LCC20_Pairs
/-! R5. Within the limits and with the names in order the three are one, for a world made of pieces: stationary under every change of any one field, stationary under changes of lengths and places at the moments, and passing the moments as LCC19 asks. -/
namespace LCC20
theorem r5 : R5 := fun _ _ _ _ _ _ _ oJ ap hA hK W nm wi ins =>
  have back := fun P => r1 _ _ _ _ _ _ _ oJ ap hA hK W P
  ⟨⟨fun st => r2b oJ ap hA hK W (firm_of st) nm wi ins, back⟩, fun st => r2b oJ ap hA hK W st nm wi ins, fun P => firm_of (back P)⟩
end LCC20
#print axioms LCC20.r5
