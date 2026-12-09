# HLD1 departures

## D1 (written after the controls ran and BEFORE any SRF2 or MUT1 survivor list was opened)

**What the controls found.** With the frozen H2 line (at most floor(0.2 n) wrong-way rows), control K1 failed on both
footings: the planted gas-fraction term, evaluated with its own exact formula on its own fake data, was graded FAILS
HOLD-OUT because 2 of FRIDA's 9 fake rows landed above +1 sigma after the true correction (floor(0.2 x 9) = 1 allowed).
The line was tighter than the noise: a correct formula puts a row above +1 sigma with probability 0.159, so with
n = 9 it trips the frozen line about 42 % of the time. Under the frozen rules this is NO VERDICT on both footings
(the first run's output was not kept; the numbers above are quoted from it).

**The change.** H2's allowance becomes the number of wrong-way rows a correct formula exceeds only 5 % of the time:
the smallest m with P(Binomial(n, 0.1587) > m) <= 0.05. For the sets' sizes: n 6 -> 3, n 9 -> 3, n 11 -> 4, n 18 -> 6.
The wrong-way definition (s_i >= 0.05 and D'_i > +sigma_i) is unchanged, as are H1, H3, the words, the ranking and all
other controls. K2 (the HUD indicator) must still fail; if it no longer does, the test has no teeth and the word is
NO VERDICT.

**What had been seen.** Only the controls' own numbers (K0 baselines, the two plants, the K2 indicator and a constant
lift, all on formulas written by hand in `hld1.py`). No survivor expression, no survivor count and no SRF2 / MUT1
result file had been opened.

## D2 (written AFTER the survivors were opened; implementation only, no line changed)

- **Parser:** SRF2's PySR survivors are printed as `x0..x5` with a `[x_i = ...]` name list. The parser maps them to
  the names. Before this fix, a dry run on an interim list flagged 4 PARSE-FAILED. In the final run all pass K3.
- **D1 diagnostic intake:** `front_graded.csv` does not carry SRF2's with-fg survivors. The ten per footing printed in
  `srf2_main.out` are read from there. Their HUD median is printed to 3 decimals, so K3's tolerance for them is 1.5e-3.
  Their "size" is a token count of the printed string (approximate; used only to rank within that diagnostic table).
- **Beside check** `hld1_unitcheck.py` (the winners with the mass unit moved, constants as fitted) was written after
  the grades were seen. It changes no word.
- **Section 7 caveat:** the pooled Spearman mostly records set membership (FRIDA lifted, Coma untouched). RESULT
  reports the within-FRIDA value beside it. The frozen words are printed unchanged.
