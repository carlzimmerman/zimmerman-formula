# HLD1 departures

## D1 (written after the controls ran and BEFORE any SRF2 or MUT1 survivor list was opened)

**What the controls found.** With the frozen H2 line (at most floor(0.2 n) wrong-way rows), control K1 failed on both
footings: the planted gas-fraction term, evaluated with its own exact formula on its own fake data, was graded FAILS
HOLD-OUT because 2 of FRIDA's 9 fake rows landed above +1 sigma after the true correction (floor(0.2 x 9) = 1 allowed).
The line was tighter than the noise: a correct formula puts a row above +1 sigma with probability 0.159, so with
n = 9 it trips the frozen line about 42 % of the time. Under the frozen rules this is NO VERDICT on both footings
(`hld1_controls.out` of the first run, kept in the commit history of this file's message).

**The change.** H2's allowance becomes the number of wrong-way rows a correct formula exceeds only 5 % of the time:
the smallest m with P(Binomial(n, 0.1587) > m) <= 0.05. For the sets' sizes: n 6 -> 3, n 9 -> 3, n 11 -> 4, n 18 -> 6.
The wrong-way definition (s_i >= 0.05 and D'_i > +sigma_i) is unchanged, as are H1, H3, the words, the ranking and all
other controls. K2 (the HUD indicator) must still fail; if it no longer does, the test has no teeth and the word is
NO VERDICT.

**What had been seen.** Only the controls' own numbers (K0 baselines, the two plants, the K2 indicator and a constant
lift, all on formulas written by hand in `hld1.py`). No survivor expression, no survivor count and no SRF2 / MUT1
result file had been opened.
