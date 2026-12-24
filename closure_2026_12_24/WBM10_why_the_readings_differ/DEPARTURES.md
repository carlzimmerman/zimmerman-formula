# WBM10 departures and choices made after the criteria

**Before any real speed**

1. Checks C1 and C2 failed as first written (`wbm10_checks_first.out`) and were replaced by addendum A.
2. The pools are drawn from skies of WBM5 by the same rules; r uses the middle speed over all 256 Newton skies, so a sky is compared with a middle that holds itself (1 part in 256).
3. The whole reading was tried once on a made-up Newton sky (known sky 7) before the real one. Nothing was changed after it.

**After the reading**

4. The never-used pairs of WBM7 were weighed as a fourth and fifth pool for the frozen test (`wbm10_new.py power`, photometry only). They are too unlike the weak pairs: effective numbers 166 to 632, 2 errors at best. Not read for that.
5. Programs written after the reading, all without a vote, in this order: `wbm10_which.py` (55 ways of balancing in cells; none takes the second part away), `wbm10_look.py`, `wbm10_drive.py` (13 properties; the ratio came out here), `wbm10_error.py` (matching in the ratio: far too few alike pairs, no answer, shares from -0.3 to +2.7 with errors of 0.9 to 1.6),
   `wbm10_model.py` (taught by all pairs above a0, so it could swallow part of a true boost; superseded), `wbm10_model2.py` (taught by pairs above 4 a0 only, skies treated alike).
6. The range of the ratio in `wbm10_predict.py` was widened from 12 to 20 per cent after the numbers, not the speeds, of the new pairs were seen; the old slope did not change. Then addendum B was committed.
7. The consequence laid down for KIND (quote the joined reading) is reported, but section 3 of the result advises against leaning on it. That is a judgement made after looking.
8. `wbm10_cause.py` and `wbm10_parallax.py` were written after the reading of addendum B.
9. In the table of section 3 the old near wide pairs are left out for room: +0.00, -0.04, 0.00, +0.02 and +0.21 +- 0.05 in the steps from 0.5 to 7 per cent. They are flat and then jump; `wbm10_cause.out` has all.
10. `wbm10_model2.py gain` was run for canonical only.

**Second program:** its author saw the subjects of recent commits, among them this lane's criteria, but no result. It widened its error rule once, before real speeds.

**Correction, the same day, after the result was committed**

11. `wbm10_predict.py` and `wbm10_cause.py` read the never-used pairs against a cubic formula fitted to the skies of the old pairs. The old lists hold few strong pairs with a large ratio, and there the formula is too low by 0.05 (7 to 12 per cent) and 0.11 to 0.12 (12 to 20 per cent). Found at the start of WBM11 by reading the new pairs' own skies. `wbm10_correct.py` takes it off;
    result, map and page were changed, the faulty outputs are kept as they were. The old pairs were read against their own skies pair by pair (or inside the formula's range) and do not change.
