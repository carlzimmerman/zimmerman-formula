/-
RCZ1 MUTATE (canonical C1 median 1.93 -> 2.13; canonical_diff must then FAIL to check): the words from the printed numbers (score.out, forecast.out), in hundredths.
z values and S values x 100, rounded as printed. No sorry, no axiom.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
-/
namespace RCZ1_MUTATE

inductive Word where
  | stands | fails | notSeparated | noPower | notEvaluable
  deriving DecidableEq, Repr

def absI (x : Int) : Int := if x < 0 then -x else x

/-- the frozen word for one statistic: S, control flags, z0, z1 (all x 100). -/
def word (S : Int) (controlsPass : Bool) (z0 z1 : Int) : Word :=
  if S < 200 then .noPower
  else if !controlsPass then .notEvaluable
  else if absI z0 < 200 && absI z1 ≥ 200 then .stands
  else if absI z0 ≥ 200 then .fails
  else .notSeparated

/-- a control passes when the planted hypothesis's median |z| < 2 and the other's >= 2. -/
def ctl (medPlanted medOther : Int) : Bool := medPlanted < 200 && medOther ≥ 200

-- canonical D_abs: S 2.76; C1 0.15 / 2.27; C2 0.13 / 2.77; z0 +1.48, z1 -0.99
theorem canonical_abs :
    word 276 (ctl 15 227 && ctl 13 277) 148 (-99) = .notSeparated := by decide
-- canonical D_diff: S 2.21; C1 0.39 / 1.93 (fails); C2 0.35 / 2.17; C3 0.48 < 1
theorem canonical_diff :
    word 221 (ctl 39 213 && ctl 35 217 && decide ((48 : Int) < 100)) (-9) (-182) = .notEvaluable := by decide
-- alt D_abs: S 2.70; C1 0.14 / 2.33; C2 0.13 / 2.72; z0 +0.90, z1 -1.50
theorem alt_abs :
    word 270 (ctl 14 233 && ctl 13 272) 90 (-150) = .notSeparated := by decide
-- alt D_diff: S 2.19; C1 0.37 / 2.01; C2 0.35 / 2.18; C3 0.47; z0 -0.08, z1 -1.87
theorem alt_diff :
    word 219 (ctl 37 201 && ctl 35 218 && decide ((47 : Int) < 100)) (-8) (-187) = .notSeparated := by decide

end RCZ1_MUTATE
-- kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
