import GRAVCERT

/-! GRAVCERT MUTATE M5: the held clock's J stress claimed bounded (limit 0) instead of atTop.
    Must FAIL. -/

namespace GRAVCERT

open Filter Topology

theorem mutate_horizon (P : GravPremises) :
    Tendsto (fun r : ℝ => Horizon.heldJStress P.toFullPremises.a0 (Kbh P) P.Mbh r)
      (nhdsWithin (2 * P.Mbh) (Set.Ioi (2 * P.Mbh))) (nhds 0) := by
  exact (horizon_chart_hold P).2.1

end GRAVCERT
