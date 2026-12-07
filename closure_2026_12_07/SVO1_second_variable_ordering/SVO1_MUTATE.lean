/- SVO1 twin: planted claims that must FAIL to compile (each a single wrong statement). -/
namespace SVO1M
def t1Fails (means : List Int) : Bool := means.any (fun m => decide (m.natAbs > 100))
def differs (d s : Int) : Bool := decide (d.natAbs > 100) && decide (d.natAbs ≥ 2 * s.natAbs)
-- planted: a variable whose class means all sit within 0.100 would pass T1; claiming it fails must be rejected
theorem TWIN_T1 : t1Fails [95, -74, -60] = true := by decide
-- planted: a 0.090 difference must not read DIFFERENT
theorem TWIN_matched : differs 90 20 = true := by decide
end SVO1M
-- kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
