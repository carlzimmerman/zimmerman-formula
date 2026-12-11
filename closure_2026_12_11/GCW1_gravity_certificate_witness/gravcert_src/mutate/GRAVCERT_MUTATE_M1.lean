import GRAVCERT

/-! GRAVCERT MUTATE M1: the master's FRW background claim negated.  Must FAIL: the clean master
    gives `BackgroundHolds`, not its negation. -/

namespace GRAVCERT

theorem mutate_full_chain (P : GravPremises) :
    ¬ FPC1Full.BackgroundHolds P.toFullPremises := by
  exact (FPC1Full.full_chain P.toFullPremises).1

end GRAVCERT
