/- VKZ2 stage 3 MUTATE: claims the S_ext canonical sample reading A still reads AQUAL PREFERRED. Must FAIL. -/
namespace VKZ2S3M
inductive W | aqual | halo | degObl | nd deriving DecidableEq
def word (dmin dsph : Int) : W :=
  if dmin ≥ 90 then .aqual else if dmin ≤ -90 then .halo else if dsph ≥ 90 then .degObl else .nd
theorem still_aqual : word (-239) (-236) = .aqual := by decide
end VKZ2S3M
