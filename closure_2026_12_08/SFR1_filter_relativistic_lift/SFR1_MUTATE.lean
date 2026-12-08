/- SFR1: G8 word logic on the printed numbers, integer instances. Adopts nothing. kappa = 1/2, 5.41, ell FITTED.
Cells (footing, member@ell, negative count of (H_F, L) on B1 over l = 0-3, rho~ min on B2's wide shell [4, 12] ell
in units of 1e-31 s^-2 (sfr1_departures*.out, N 128), kinetic form filtered). Frozen reading: KN and KL failed, so
every frozen word is NOT EVALUABLE; the reading beside (departures D1-D3) is certified here. -/
namespace SFR1_MUTATE
def cells : List (String × String × Nat × Int × Bool) := [
  ("canonical", "GA@6.49", 0, 3224, true), ("canonical", "Y1@6.49", 0, -1079, true),
  ("canonical", "P2@6.49", 0, -1067, true), ("canonical", "P4@6.49", 0, -1085, true),
  ("alt", "GA@7.50", 0, -2351, true), ("alt", "Y1@7.50", 0, -781, true),
  ("alt", "P2@7.50", 0, -776, true), ("alt", "P4@7.50", 0, -789, true),
  ("canonical", "GA@6.978", 0, -2592, true), ("alt", "GA@6.978", 0, -2921, true),
  ("canonical", "GA@6.732", 0, -2888, true), ("alt", "GA@7.105", 0, -2767, true)]
def word (c : String × String × Nat × Int × Bool) : String :=
  if c.2.2.1 > 0 then "GHOST"
  else if decide (c.2.2.2.1 < 0) && c.2.2.2.2 then "UNSTABLE" else "HEALTHY"
-- no ghost anywhere (congruence), and every cell UNSTABLE (negative charge band, filtered kinetic form)
theorem no_ghost : cells.all (fun c => c.2.2.1 == 0) = true := by decide
theorem all_unstable : cells.all (fun c => word c == "UNSTABLE") = true := by decide
-- MUTATE (kinetic form unfiltered): the same charge gives a bounded rate, word HEALTHY
theorem mutate_changes : word ("canonical", "GA@6.49", 0, -3224, false) = "HEALTHY" := by decide
-- frozen reading: a failed control makes the word NOT EVALUABLE
def frozen (kn kl : Bool) : String := if kn && kl then "graded" else "NOT EVALUABLE"
theorem frozen_word : frozen false false = "NOT EVALUABLE" := by decide
end SFR1_MUTATE
