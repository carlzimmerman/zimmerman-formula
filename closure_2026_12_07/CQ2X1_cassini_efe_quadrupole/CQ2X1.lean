/- CQ2X1 (cq2x1.out, cq2x1_d1.out). decide only, on scaled naturals. Adopts nothing.
Q2 in units of 1e-29 s^-2; Hees 2014 two-sigma line 9.0e-27 = 900. rms in units of 1e-4 (G10a line 0.0660 = 660).
Control misses in units of 0.1 % (C3 line 10 % = 100; C4 line 25 % = 250). -/
namespace CQ2X1
-- frozen controls C3 and C4 miss their lines -> frozen word GRADER FAILED
theorem c3_misses : 109 > 100 := by decide
theorem c4_misses : 331 > 250 ∧ 389 > 250 := by decide
-- the standing law's Q2 at 1.778e-10 is above the line on both footings (would-be word FAILS)
theorem standing_above_line : 3114 > 900 ∧ 3480 > 900 := by decide
-- D1 (post result): divided by the worst miss 1.39, still above the line
theorem d1_robust : 2241 > 900 ∧ 2503 > 900 := by decide
-- pincer on SPD1's grader: every Cassini-passing member fails G10a on S_law
theorem pincer_canonical : 769 > 660 ∧ 814 > 660 ∧ 839 > 660 ∧ 881 > 660 := by decide
theorem pincer_alt : 748 > 660 ∧ 786 > 660 := by decide
-- Neon's standing-law Q2 at e = 2.03 (3.33e-26) reproduced within 5 %: |3330 - 3303| * 100 <= 5 * 3330
theorem neon_reproduced : (3330 - 3303) * 100 ≤ 5 * 3330 := by decide
end CQ2X1
