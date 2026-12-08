/- INV1 MUTATE: planted false comparisons; this file must FAIL (exit 1). -/
namespace INV1_MUTATE
def B (np nb b2 b3 : Nat) : Bool := decide (10 * np ≥ 9 * nb) && decide (b2 ≤ 250) && decide (b3 ≤ 250)
-- planted: "the hot sample is gas-proportional on canonical" (printed b2 0.454 > 0.25)
theorem planted_gas_proportional : B 19 19 454 338 = true := by decide
-- planted: "a common ceiling" (printed a1 1.277 > 0.30)
theorem planted_ceiling : (1277 : Nat) ≤ 300 := by decide
end INV1_MUTATE
