import drv1_a27_rays
import drv1_a27_clocks
import drv1_a27_corner
import drv1_a27_reader
import BHS1.H.Bifurcation

/-! DRV1 A27: each theorem has the frozen statement as its type, with no premise (an `example` with a premise left over would
not compile), and the axioms each rests on. The older half of the row is in `drv1_a26_axioms.lean`, run again with this file.
The last nine lines are not among the frozen statements: the clause that the second reader found false and what holds instead
(`drv1_a27_corner.lean`), the reader's own restatements, and two theorems on where the clock ends. -/
namespace DRV1.A27
example : WholeRays := wholeRays
example : FallsIn := fallsIn
example : TurnsRound := turnsRound
example : WindsDown := windsDown
example : ExactlyIf := exactlyIf
example : ImpactMeaning := impactMeaning
example : CloseIn := closeIn
example : Circles := circles
example : EveryClock := everyClock
example : ¬ OldClause := oldClause_false
example : ¬ OldClocks := oldClocks_false
end DRV1.A27
#check @DRV1.A27.wholeRays
#check @DRV1.A27.fallsIn
#check @DRV1.A27.turnsRound
#check @DRV1.A27.windsDown
#check @DRV1.A27.exactlyIf
#check @DRV1.A27.impactMeaning
#check @DRV1.A27.closeIn
#check @DRV1.A27.circles
#check @DRV1.A27.everyClock
#check @DRV1.A27.oldClause_false
#check @DRV1.A27.oldClocks_false
#print axioms DRV1.A27.wholeRays
#print axioms DRV1.A27.fallsIn
#print axioms DRV1.A27.turnsRound
#print axioms DRV1.A27.windsDown
#print axioms DRV1.A27.exactlyIf
#print axioms DRV1.A27.impactMeaning
#print axioms DRV1.A27.closeIn
#print axioms DRV1.A27.circles
#print axioms DRV1.A27.everyClock
#print axioms DRV1.A27.oldClause_false
#print axioms DRV1.A27.oldClocks_false
#print axioms DRV1.A27.max_exists
#print axioms DRV1.A27.max_extend
#print axioms DRV1.A27.whole_unique
#print axioms DRV1.A27.Geo.dE
#print axioms DRV1.A27.Geo.dJ
#print axioms DRV1.A27.Geo.drr
#print axioms DRV1.A27.motion_of
#print axioms DRV1.A27.pgCorner
#print axioms DRV1.A27.pgExactly
#print axioms DRV1.A27.holeBelowOne
#print axioms A27Reader.r1_iff
#print axioms A27Reader.r2_iff
#print axioms A27Reader.r3_iff
#print axioms A27Reader.from_far_means_from_infinity
#print axioms BHS1H.A10.Tp_atBot
#print axioms BHS1H.A10.Tm_atTop
