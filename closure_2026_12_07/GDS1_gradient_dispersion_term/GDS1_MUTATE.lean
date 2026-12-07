/- GDS1 MUTATE: planted opposite sign (omega^2 at k = 2 claimed positive). Must fail (exit 1). -/
namespace GDS1_MUTATE
theorem omega2_positive_k2_planted : (-(1 : Int) * 2^4 * 1^2) > 0 := by decide
end GDS1_MUTATE
