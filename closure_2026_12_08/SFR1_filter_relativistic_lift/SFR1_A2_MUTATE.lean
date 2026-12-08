/- SFR1 addendum A2: the law-matching step on integer instances. Adopts nothing. kappa = 1/2, 5.41, ell FITTED.
SFA1's law for all m holds iff both m-coefficients vanish (sfr1_a2.out, Step 2):
  c1 = F^2 F_W^2 (1 - F_A^2) = 0  and  c0 = F^2 F_C^2 - F_A^2 F_W^2 = 0.
On every nonzero integer instance in [-3, 3]^4 this forces F_A^2 = 1 and F_W^2 = F^2 F_C^2, so the kinetic
coefficient F_A^2 F_W^2 / F_C^2 (times k^2 w) equals F^2: the filter cannot be lifted off the kinetic form. -/
namespace SFR1_A2_MUTATE
def vals : List Int := [-3, -2, -1, 1, 2, 3]
def lawHolds (F FA FC FW : Int) : Bool :=
  (F*F*FW*FW*(1 - FA*FA) == 0) && (F*F*FC*FC - FA*FA*FW*FW == 0)
def forced (F FA FC FW : Int) : Bool :=
  !(lawHolds F FA FC FW) || ((FA*FA == 1) && (FA*FA*FW*FW == F*F*FC*FC))
theorem law_forces_redefinition :
  vals.all (fun F => vals.all (fun FA => vals.all (fun FC => vals.all (fun FW => forced F FA FC FW)))) = true := by decide
-- the bounded member (F_C = F_A F_W) keeps a kinetic floor but not the law: instance F = 2, F_A = 2, F_W = 2, F_C = 4
theorem bounded_member_breaks_law : lawHolds 2 2 4 2 = true := by decide
end SFR1_A2_MUTATE
