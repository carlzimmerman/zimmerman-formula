# KGD1 departures from FROZEN_CRITERIA.md (d2455c9680)

Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

**D1 (dwarf runs, before any dwarf number at kappa != 1/2 was read).** Criteria section 3 says RGD1's text is exec'd with
only its A0 line and its output folder changed. At kappa != 1/2 RGD1 stops before grading because two of its known
answers, KA1 (X1's per-system Delta reproduced) and KA4 (analytic isolated law vs X1's AQUAL table), compare with X1's
tables computed at the record a0, which cannot hold at another a0. For kappa != 1/2 only, `kgd1_dwarf_run.py` drops KA1
and KA4 from RGD1's stop line; KA2, KA3, KA5, KA6 and RKA1-RKA2 still gate. At kappa = 1/2 the text is unchanged except
the output folder, and the K0 control requires RGD1's committed class statistics to be reproduced exactly. The first
grid was stopped and deleted after it showed the stop; no graded dwarf number at kappa != 1/2 was produced or read.

**D2 (S1w reading, information).** S1w grades QX8's algebraic-law line, as frozen. The record's G10a word itself is graded
on the exact field (record: alt exact 0.0558 @ U 0.52 passes; alt algebraic 0.0537 @ U 0.44 fails the U window). So an
S1w "exclusion" on alt is a statement about the algebraic line, not about the G10a word, which this lane does not change.

**D3 (order).** One debug run of `kgd1.py` (before its commit) printed rows S1, S1w, K1, S2, L1, L1r and M1 and then
stopped on the incomplete dwarf grid (D1). The script was not changed after that run except the covariance-index lookup
(made before the run) and nothing in the words or rows; the committed code is the code that produced RESULT.md.
