import GRAVCERT

/-! GRAVCERT MUTATE M6: a horizon point other than r = 2M claimed.  Must FAIL. -/

namespace GRAVCERT

open BHS1.A5

theorem mutate_boundary (P : GravPremises) (r : ℝ) (hr : 0 < r) (h : fS P.Mbh 0 r = 0) :
    r ≠ 2 * P.Mbh := by
  intro hEq
  have h2 : r = 2 * P.Mbh := (boundary_hold P).2 r hr |>.1 h
  exact hEq h2

end GRAVCERT
