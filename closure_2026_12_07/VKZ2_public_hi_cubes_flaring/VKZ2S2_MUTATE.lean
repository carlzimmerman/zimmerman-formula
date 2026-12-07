/- VKZ2 stage 2 MUTATE: the sample word flipped (claims HALO PREFERRED on the canonical sums). Must FAIL. -/
namespace VKZ2S2M
inductive W | aqual | halo | degObl | deg deriving DecidableEq
def word (dmin dsph : Int) : W :=
  if dmin ≥ 90 then .aqual else if dmin ≤ -90 then .halo else if dsph ≥ 90 then .degObl else .deg
theorem flipped : word 410580 1024702 = .halo := by decide
end VKZ2S2M
