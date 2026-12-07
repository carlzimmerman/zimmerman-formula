/- MWS1 MUTATE (MWS1_MUTATE=2: a row's comparison negated): claims G12 canonical PASSES on census N1, i.e. the LFL1
Delta -19.81 is above the -9 gap. Must FAIL. -/
namespace MWS1M
theorem n1_g12_can_passes : ((-1981 : Int) > -900) := by decide
end MWS1M
