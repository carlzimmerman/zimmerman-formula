-- FP7_MUTATE.lean : premise-relevance twins. Every theorem here asserts a
-- conclusion of the certified chain with ONE load-bearing premise negated or
-- dropped. Every one MUST fail elaboration; build.py checks exit != 0.
import FP6_Master

namespace FirstPrinciples

-- Mutation 1: drop P1's cubic stationarity; the law no longer follows.
theorem mutate_law_without_stationarity {a0 gN gc : ℝ}
    (ha : 0 < a0) (hb : 0 ≤ gN) (hc : 0 ≤ gc)
    (hbad : gc ^ 2 + gN * gc ≠ a0 * gN) :
    gN = totalFrom gN gc ^ 2 / (a0 + totalFrom gN gc) := by
  nlinarith

-- Mutation 2: change the coefficient of the cubic free energy from a0 to 2*a0;
-- kappa = 1/2 must fail (it becomes 1/sqrt 2 or similar, not 1/2).
theorem mutate_kappa_without_curvature {c G rhoLambda r_s a0 : ℝ}
    (hc : 0 < c) (hG : 0 < G) (hrho : 0 < rhoLambda) (hrs : 0 < r_s)
    (ha0 : a0 = c ^ 2 / (2 * r_s))
    (hbad : 1 / r_s ^ 2 ≠ G * rhoLambda / c ^ 2) :
    kappaOf c G rhoLambda a0 = 1 / 2 := by
  unfold kappaOf
  nlinarith

-- Mutation 3: drop the threshold boundary gc/a0 = D0; the exact shell ratio
-- (1-D0)/D0 must fail.
theorem mutate_shell_without_threshold {a0 D0 G r_e M_b M_shell gN gc : ℝ}
    (ha : 0 < a0) (hD0 : 0 < D0 ∧ D0 < 1)
    (h : CalmStationarity a0 gN gc)
    (hbad : gc / a0 ≠ D0)
    (hbook : SphericalEdgeBookkeeping G r_e M_b M_shell gN gc) :
    M_shell / M_b = (1 - D0) / D0 := by
  nlinarith

-- Mutation 4: negate the energy-below-saddle condition; the barrier theorem
-- must fail.
theorem mutate_barrier_above_saddle {v Phi_s E : ℝ}
    (hbad : Phi_s ≤ E) (henergy : bitEnergy v Phi_s = E) : False := by
  nlinarith [sq_nonneg v]

-- Mutation 5: assert the SdS horizon EXISTS at r_s (negation of FP4 theorem 8).
theorem mutate_sds_horizon_exists {c G rhoLambda r_s a0 M : ℝ}
    (h : HorizonLengthPrinciple c G rhoLambda r_s a0) (hM : 0 ≤ M) :
    let Lambda := lambdaOf c G rhoLambda
    let x := r_s * Real.sqrt Lambda
    x ^ 3 / 3 - x + 2 * M * Real.sqrt Lambda = 0 := by
  nlinarith

end FirstPrinciples
