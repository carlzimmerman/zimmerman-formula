# SYN13 departures (all after CANDIDATES.md, decd222446)

- **D1, after both words were known.** `syn13_hostfree.py` was added because one planned side row moved a lot: form B with the recounted host-free counts goes from chi2 319 to 461. It counts how many of the 40,667 host-free lenses have a
  blank galaxy that breaks their rule, and regrades RAW11's HF230 row with the refilled counts. It sets no word. `syn13_model.py` got two edits so it can be imported (a branch test and a guard on saving); no curve changed.
- **D2.** MUTATE B behaved as feared in CANDIDATES.md: blank masses times 30 leave WORD HOLDS (chi2 233.0 / 235.5), because the line is one-sided. The mutation does move the 1.3 to 2.7 Mpc group by -0.29 dex. The exit code 1 comes
  from the second plant (form B's own curve as the data), which reads WORD WOULD CHANGE.
- **D3.** The page reader first met the paper as a PDF and cached it outside the repo; it was not opened. The text was read on the ar5iv page.
- **D4.** The control on the line-of-sight window came from the lead during the run (GAP1's 12,000-lens control). The frozen words and lines did not change.
