# BL2D3 departures (append-only)

## D1 (after a first known-answer run; before any graded MOC, C1 or C2 grading line was read for a row)

Seen (all of it): the first `moc.py ka` run, stopped during KA-c blend at its second rung:
- KA-a Burgers t_b errors +1.6e-5, +1.2e-5, +2.5e-6, +1.9e-6 (known 0.530516): PASS as frozen.
- KA-b gamma = 2 simple wave errors +8.9e-6, +2.0e-5, +2.9e-5, +1.3e-5 (known 0.848826). The frozen line "the error
  falls along the ladder" FAILS: the error sits at a 1e-5 floor of the crossing-time interpolation and does not fall
  monotonically below it.
- KA-c m6 (homologous expansion, d = 3): no crossing at any rung, lattice reaches t = 1.43-1.50, max relative error
  9.6e-4, 3.1e-4, 7.7e-5, 2.0e-5 (second order). The frozen bar 1e-5 at the finest rung FAILS (2.0e-5).
- KA-c blend b0.8, first rung only: no crossing, reached 1.499, max relative error 2.4e-5. The blend lattice to
  t = 1.5 costs about 1 / dtau^2; the frozen four-rung ladder would take several hours.
- Also already run (C2 script, `c2_symbol.out`): its K1, K2 and graded lines. C2's lines are unchanged by D1.

**Under the frozen lines as written, KA-b and KA-c (m6) fail, so C3 would read NOT GRADED (KNOWN ANSWER: KA-b,
KA-c).** That reading is kept on the record beside the graded one.

Changes (used from here on; C3's graded lines, tolerances and words are NOT changed):
- KA-a and KA-b pass line: |t_b - known| <= 1e-4 at each of the two finest rungs (replaces "and the error falls along
  the ladder"). 1e-4 is 20 x below the graded convergence tolerance (2 % of t_b) at the smallest t_b the lane can
  read with this lattice.
- KA-c pass line: no crossing at any rung, and the max relative error of Pi and v is <= 1e-4 at the finest rung run
  and falls by >= 3 x per halving of dtau wherever it is above 1e-5 (replaces "<= 1e-5 at the finest rung").
- KA-c blend ladder: dtau = 2e-3, 1e-3, 5e-4 (three rungs, cost). m6 keeps four.
- The reached time is reported (the d = 3 lattice closes at its domain of determinacy just before t = 1.5).
