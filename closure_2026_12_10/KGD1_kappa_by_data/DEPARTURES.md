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

**D4 (before any dwarf number was read).** RGD1's KA3 (Coma posteriors vs XF1) also stops grading at kappa >= 0.8.
Reading why: the Coma statistic takes each UDG's E from X1's tables, made at the record a0; a0 enters it only through
the admission cut (`udg_admiss`). So scaling A0 cannot refit Coma's row: **D2 is NOT EVALUABLE** here and leaves the
overall sum (now S1, L1, M1, D1, W1). KA3 joins KA1 and KA4 in the list dropped for kappa != 1/2 (the three runs at
0.8, 1.2, 2.0 were rerun). The other classes are rebuilt from the dwarfs' baryons by RGD1's own `build(.., A0[f])`
(their statistics move by about -1/2 per dex of a0, the deep-limit slope), so D1, D3, D4, D5 stand.

**D5 (twin line, after the run).** The frozen MUTATE line asks both S1 and M1 kappa_hat to move by more than 0.01 on both
footings. Observed moves: S1 0.032 / 0.018, M1 canonical 0.040, **M1 alt 0.0075**. So, as frozen, the twin **DID NOT
BITE** on one of four cells. Reason: M1 alt's best value 0.4825 lies 3.5 % from 1/2, where a0 ~ kappa^2 maps it to
0.5 sqrt(0.965) = 0.491 (a 0.009 move, 0.0075 on the 0.0025 grid). The twin does bite on the other three cells and on
the overall word (canonical NOT DECIDED -> NOT DECIDED with S1 D +1.48 -> +3.74; across footings NOT DECIDED ->
NOT DECIDED (FOOTING-DEPENDENT)). The line is reported as failed, not re-drawn.
