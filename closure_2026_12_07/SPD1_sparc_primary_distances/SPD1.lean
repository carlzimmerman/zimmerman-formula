/- SPD1 (spd1.out, spd1_d1.out). Tilt in units of 1e-3, line 150. decide only. Adopts nothing.
K4 ladder control 0.0060 > 0.005 (units 1e-4) -> frozen H2 word GRADER FAILED.
H2 canonical t +0.180 > 0.15 (FAILS, HOLDS); D1 ladder +0.200 > 0.15, |dt| 0.020 <= 0.020 (GRID-STABLE).
H2 alt t +0.110 <= 0.15 (PASSES, HOLDS); D1 ladder +0.110.
H1 canonical P +0.160 > 0.15 and PU +0.235 > 0.15 (fail on distances with no H0). -/
namespace SPD1
theorem k4_fails : 60 > 50 := by decide
theorem h2_canonical_fails : 180 > 150 ∧ 200 > 150 ∧ 200 - 180 ≤ 20 := by decide
theorem h2_alt_passes : 110 ≤ 150 := by decide
theorem h1_canonical_primary_fails : 160 > 150 ∧ 235 > 150 := by decide
end SPD1
