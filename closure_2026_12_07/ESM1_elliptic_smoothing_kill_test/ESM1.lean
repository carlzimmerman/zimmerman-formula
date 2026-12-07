/- ESM1 (esm1.out). Units: K and tilt 1e-4 dex / 1e-3, rms 1e-4, U 1e-2, ladder 1e-4. decide only. Adopts nothing.
Kill line K >= +0.0200 dex in V. l = 0.2: canonical K +0.0445, alt +0.0461 (KILLED); tilt +0.140 / +0.060 (pass);
G10a 0.0563 @ 0.57 / 0.0562 @ 0.51 (pass). Ladder at l >= 0.4 exceeds 0.005 (51..60 > 50): GRADER FAILED there.
Kill row at l >= 0.4 is >= +0.0603 against +0.0200, read beside only. -/
namespace ESM1
theorem kill_l02_canonical : 445 ≥ 200 := by decide
theorem kill_l02_alt : 461 ≥ 200 := by decide
theorem g10b_l02 : 140 ≤ 150 ∧ 60 ≤ 150 := by decide
theorem g10a_l02 : 563 ≤ 660 ∧ 50 ≤ 57 ∧ 57 ≤ 80 ∧ 562 ≤ 660 ∧ 50 ≤ 51 ∧ 51 ≤ 80 := by decide
theorem ladder_l02 : 46 ≤ 50 ∧ 47 ≤ 50 := by decide
theorem ladder_fails_l04_up : 51 > 50 ∧ 58 > 50 ∧ 60 > 50 ∧ 59 > 50 := by decide
theorem kill_beside_l04_up : 603 ≥ 200 ∧ 632 ≥ 200 ∧ 1007 ≥ 200 ∧ 1053 ≥ 200 := by decide
theorem controls : 59 ≤ 10000 ∧ 636 ≤ 2000 ∧ 1750 ≤ 2000 ∧ 53 ≤ 200 ∧ 44 ≤ 500 := by decide
end ESM1
