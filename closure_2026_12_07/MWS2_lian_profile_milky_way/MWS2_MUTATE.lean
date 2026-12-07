/- MWS2 MUTATE: one L1 comparison negated: claims G12 canonical PASSES on L1. Must FAIL. -/
namespace MWS2M
theorem l1_g12_can_passes : ((-1980 : Int) > -900) ∧ (1 = 0) ∧ (1 = 0) := by decide
end MWS2M
