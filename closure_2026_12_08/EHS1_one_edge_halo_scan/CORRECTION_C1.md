# EHS1 correction C1: XJ1 forest marks under two r_ta definitions

2026-12-08. Committed alone, after RESULT (ecd74643b3). **Information only.** No word, number or control changes. Only the forest-mark column of RESULT's XJ1 item (lines 74-86) is affected.

## The inconsistency

RESULT marks each f with R_fold = 0.49 r_ta. It also says R_3 is about 0.07 r_ta on these harnesses. With R_3 = 0.535 R_fold (XJ1), both cannot hold:
- 0.49 gives R_3 = 0.26 r_ta. This is SLR2b's self-similar cluster value at z 0.3, as quoted in TAS1's table.
- 0.07 gives R_fold = 0.14 r_ta.

On the KiDS harness, the settled radius R_set is R_3. FBR1's twin with R_fold in place of R_3 moves R_set to 185.8 kpc, and 0.535 x 185.8 = 99 kpc, inside the 51-105 kpc range. So on that harness's own r_ta, R_fold is about 0.14 r_ta.

Which r_ta definition XJ1's table should be read with is not settled here. This note gives the column under both.

## Forest marks under both ratios

XJ1: the forest holds up to 0.75 R_fold. At R_fold it reads NO VERDICT on canonical and FAILS on alt. It FAILS on both footings at 2 R_fold and beyond.

| f | R_fold = 0.49 r_ta (TAS1 / SLR2b) | R_fold = 0.14 r_ta (harness: R_set = R_3) |
|---|---|---|
| 0.15 | HOLDS (0.31 R_fold) | ~1.1 R_fold: NO VERDICT canonical / FAILS alt |
| 0.2 | HOLDS (0.41) | 1.4 R_fold: between R_fold and 2 R_fold (not tabulated; FAILS alt at R_fold) |
| 0.3 | HOLDS (0.61) | 2.1 R_fold: FAILS both |
| 0.4 | 0.82 R_fold (not tabulated) | 2.9 R_fold: FAILS both |
| 0.5, 0.6 | ~R_fold: NO VERDICT canonical / FAILS alt | 3.6-4.3 R_fold: FAILS both |
| >= 0.75 | beyond R_fold, FAILS by 2 R_fold | FAILS both |

Under the harness ratio, HF230 alt's five-group window (f 0.4-0.6) sits at about 3-4 R_fold. The forest FAILS there on both footings, not only on alt. Under either ratio, no scanned f that fits all five HF230 groups on alt also holds the forest.

RESULT's line "the grid's smallest f (0.15) is about twice R_3" stands under the harness ratio.

Raised by the coordinating session's record check. Nothing is adopted and no gate word changes. kappa = 1/2, 5.41 FITTED.
