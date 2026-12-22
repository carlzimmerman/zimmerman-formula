# RDS1 addendum A1, written after the mocks and before any real fit

2026-12-22. Not seen: any fit of a measured shape at the right sizes, by this lane, by the blind program or by the parallel lane RGS1.

1. **One of 16 mock lines failed.** Canonical, counted halo x 0.53, second live halo, A = 1 put in: scatter 1.22 times the stated error, 1.20 allowed. With 100 mocks that ratio is itself known only to about 7 per cent. The case is run again with 400 new mocks. **Whatever it gives, every error in the words is widened by the larger of 1 and that ratio.** The other mock lines stay as they are.
2. **What the mocks already say.** The chance-error factor is 0.326 (canonical) and 0.316 (alt), so the least allowed value is 0.18 / 0.17, and the stated errors with a live halo are 0.07 to 0.09. By the frozen rule both words will be NO POWER unless the real fit has smaller errors. No line is moved for that reason.
3. **Because the words hang on that factor, it is measured a second way** (`rds1_endtoend.py`, information only, no word): full made-up skies of all discs, seen by an observer with the same errors in the tables and fitted with the real fit program, noise and outliers included. Errors of the pulls are taken from the 600 discs of `rds1_scatter.py`, disc by disc from one of similar pull. If the two ways differ by more than 0.10, the result page says so in its first lines and gives the words that the second factor would give.

Termination line: RDS1 addendum A1; information only; changes no gate word.
