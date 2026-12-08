-- TAS1_MUTATE: one word flipped (post hoc canonical word CLUSTERS ONLY -> SHELL FITS BOTH); must fail.
-- TAS1: from the printed numbers (tas1_clusters_fallback.out, tas1_lens.out) to the words, per footing.
-- Certifies the bookkeeping only, not the numbers, the physics, the data or the code.
-- Words: 1 SHELL FITS BOTH, 2 SHELL FITS CLUSTERS ONLY, 3 NO SHELL FITS, 0 NOT EVALUABLE.
-- Z values times 1000, sigma counts times 10, as integers.
def clusterLeg (z1 z2 : Int) : Bool := z1 ≤ 2000 && z2 ≤ 2000            -- G-OUT-M3, both h cells, at the fitted point
def g11aLeg (g1m g3m g3m0 : Int) (innerOk : Bool) : Bool :=
  (g1m ≤ 20 && g1m ≥ -20) && (g3m.natAbs ≤ g3m0.natAbs) && innerOk
def word (controls mutCaught cl g : Bool) : Nat :=
  if !(controls && mutCaught) then 0 else if cl && g then 1 else if cl then 2 else 3
-- canonical, f* 0.034: M3 Z +1.771 / +1.602; G11a CENTRAL G1M +3.8 sigma, G3M -10.6 vs eta 0 -8.6, inner groups broken
def clCan : Bool := clusterLeg 1771 1602
def gCan  : Bool := g11aLeg 38 (-106) (-86) false
-- alt, f* 0.034: M3 Z +1.771 / +1.601; G1M +3.6, G3M -10.6 vs -8.6, inner broken
def clAlt : Bool := clusterLeg 1771 1601
def gAlt  : Bool := g11aLeg 36 (-106) (-86) false
-- controls K0, K1, K2 pass; the frozen MUTATE (f_s 0.10, eta 0.5) moved X-COP by 0.0000: NOT CAUGHT
def controls : Bool := true
def mutFrozen : Bool := false
-- post hoc (DEPARTURES D2, information only): the mutation at f_s 0.05 moved X-COP by 0.167 / 0.227: caught
def mutPostHoc : Bool := true
theorem frozen_words : word controls mutFrozen clCan gCan = 0 ∧ word controls mutFrozen clAlt gAlt = 0 := by decide
theorem posthoc_words : word controls mutPostHoc clCan gCan = 1 ∧ word controls mutPostHoc clAlt gAlt = 2 := by decide
theorem legs : clCan = true ∧ clAlt = true ∧ gCan = false ∧ gAlt = false := by decide
