import GRAVCERT

/-! GRAVCERT MUTATE M4: the Killing horizon value claimed to be 1 instead of 0.  Must FAIL. -/

namespace GRAVCERT

theorem mutate_observables (P : GravPremises) :
    BHS1.f P.Mbh 0 (2 * P.Mbh) = 1 := by
  exact (bh_observables_hold P).1

end GRAVCERT
