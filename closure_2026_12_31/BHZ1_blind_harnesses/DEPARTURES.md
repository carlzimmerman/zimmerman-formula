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

## D2 (H11, POST_HOC, information only). What the frozen LCDM lens term is made of

Seen after H11's run: on the mock population the LCDM stack at 0.5-1.1 Mpc is about 8 times form B's (G1M amplitude of
form B on the LCDM mock 7.9; of LCDM on the form B mock 0.125). `diag_lcdm_top.py` (run once, after) shows why: KRR1's
`M3_lcdm` follows Moster 2013's steep high-mass end, and A3 applies the CENTRAL stellar-mass shifts (+0.095, +0.15 for
quiescent lenses) to LCDM too. Half of the mock LCDM signal at 0.5-1.1 Mpc comes from the 8 % of lenses with shifted
log Mgal above 11.5 (log Mh 14 and more); the clamp of `mh_of_mstar` at 10^16.5 is met only above shifted log Mgal 12.2.
So on real data the LCDM word will hang mostly on the top of the lens mass range and on whether the CENTRAL shifts belong
on LCDM's side. The term is what A3 names; nothing is changed. Stated so that a reader of a future LCDM FAILS knows where
to look.

## D3 (H13, stated, no number involved). Where the form B cache lands

ZN1's grader text, executed inside the harness, resets HERE to the harness's own folder, so the form B job cache is
`cache_grade/` in the lane folder, not `g13a_work/` as the script's first docstring implied. README_G13A.md says so.
