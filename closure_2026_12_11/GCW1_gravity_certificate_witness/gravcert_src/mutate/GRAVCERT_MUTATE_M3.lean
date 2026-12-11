import GRAVCERT

/-! GRAVCERT MUTATE M3: the black-hole chart with `K + 1` instead of `K`.  Must FAIL. -/

namespace GRAVCERT

theorem mutate_bh_chart (P : GravPremises) :
    Horizon.SolvesAAll P.s P.Mbh P.Lam P.muK P.gam (Kbh P + 1) P.W P.F P.ELgrav := by
  exact (bh_chart_holds P).1

end GRAVCERT
