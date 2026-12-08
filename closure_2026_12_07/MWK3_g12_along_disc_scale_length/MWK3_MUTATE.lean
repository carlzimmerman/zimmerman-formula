/- MWK3 lane words (mwk3.json). z = (R_rot - R_vert) / hypot(sigma_rot, sigma_vert) in units of 1e-4:
   SAME DISC if |z| <= 2, TENSION if 2 < |z| <= 3, DIFFERENT DISC if |z| > 3. G12 at the vertical disc: Delta in units of
   0.01, MWH1's 3.1 rule. Written by mwk3_lean.py after every word from the integers matched the JSON. decide only.
   Adopts nothing. -/
namespace MWK3

inductive D where | same | tension | different deriving DecidableEq, Repr
inductive W where | passes | fails | knife deriving DecidableEq, Repr

def iabs (x : Int) : Int := if x < 0 then -x else x
def disc (z : Int) : D := if iabs z ≤ 20000 then D.same else if iabs z ≤ 30000 then D.tension else D.different
def word (excl : Bool) (d : Int) : W :=
  if excl then W.fails else if -1000 < d && d < -800 then W.knife else if d >= -800 then W.passes else W.fails

theorem canonical_V_disc : disc (36609 : Int) = D.different := by decide
theorem canonical_V_g12_at_vertical_disc : word false (27 : Int) = W.passes := by decide
theorem canonical_Li_disc : disc (33650 : Int) = D.different := by decide
theorem canonical_Li_g12_at_vertical_disc : word false (-664 : Int) = W.passes := by decide
theorem alt_V_disc : disc (29989 : Int) = D.different := by decide
theorem alt_V_g12_at_vertical_disc : word false (451 : Int) = W.passes := by decide
theorem alt_Li_disc : disc (29043 : Int) = D.tension := by decide
theorem alt_Li_g12_at_vertical_disc : word false (-74 : Int) = W.passes := by decide
end MWK3
