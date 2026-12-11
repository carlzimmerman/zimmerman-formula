import GRAVCERT

/-! GRAVCERT MUTATE M2: the premise list's P6 (X = 5.41) changed to X = 5.42.  Must FAIL. -/

namespace GRAVCERT

theorem mutate_kappa (P : GravPremises) : P.toFullPremises.X = 542 / 100 := by
  exact (premises_hold P).P6.1

end GRAVCERT
