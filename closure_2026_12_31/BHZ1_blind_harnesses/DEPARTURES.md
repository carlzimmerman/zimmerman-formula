# BHZ1 departures from FROZEN_CRITERIA.md (12723b80b2)

## D1 (H12, POST_HOC, information only). Two alt known answers were wrong; the harness was right

The first run of `bhz1_g12.py` failed two known answers, both on alt: M1 (the form B curve alone) read NOT DECIDED,
not PASSES, and M2 (the halo curve alone) read NOT DECIDED, not FAILS. The cause is in the mock, not in the rule: with
2 % per point correlated over 3 kpc and a 0.5 % common error, the lowest gap a predicted halo could give on alt is
-5.9 (line -9), so by rule 2 of decision (b) the curve has no whole-curve vote on alt ("it could not have failed").
On canonical the same curve reaches -13.9 and votes. So sabotages S1 and S2 could not turn a word on alt (M2 was NOT
DECIDED already); they did turn it on canonical.

Added after the number was seen, printed as information and turning no word: the same mocks with 2 % independent bins
and 0.5 % common error (the design `g12_reach.py` uses), where a curve can fail on alt; S1 and S2 are repeated on that
halo curve. The frozen known answers stay as written, and the two that failed are reported as failed in RESULT.md.

What this says for the real data: a DR4 curve whose points are correlated over a few kpc needs better than 2 % per point
to vote on alt at all.
