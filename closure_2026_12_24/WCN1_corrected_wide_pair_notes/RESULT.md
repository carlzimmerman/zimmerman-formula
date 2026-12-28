# WCN1 result: eight published wide-pair notes corrected. No registered label changes

2026-12-24. **All eight are on Zenodo since 2026-12-28, on Carl's decision** (the word "draft" below is from before that day): WBN1 1.1 = 10.5281/zenodo.25717965, GEX1 1.1 = 10.5281/zenodo.25718106, WBD1 1.1 = 10.5281/zenodo.25718137, DR4XA1 1.1 = 10.5281/zenodo.25718232, DR4FIRST1 1.2 = 10.5281/zenodo.25718255, DLN1 1.1 = 10.5281/zenodo.25718336, CLS1 1.1 = 10.5281/zenodo.25718377, DR4RES1 2.2 = 10.5281/zenodo.25717845. Information only: adopts nothing, moves no gate word. The registered label stays UNDECIDED on both footings. kappa = 1/2, 5.41 and L* are FITTED. Numbers are canonical / alt,
never pooled. Rules: `PLAN.md`, committed alone first; `DEPARTURES.md`. Each draft is the published text word for word, with a box on page one and red marks at the wrong sentences.

| note (live version) | what was wrong or missing | what the draft says |
|---|---|---|
| WBN1 (10.5281/zenodo.24878866) | two sets of made-up skies lacked the catalogue's cut on pairs that move too fast | with it no population of hidden stars reaches the registered value; P-HI 1.112 / 1.115 becomes 1.003 / 1.001, T2 1.195 / 1.200 becomes 1.039 / 1.037 |
| GEX1 (24863666) | the same cut, in the clue table | the standard population moves gamma by -0.019 / -0.016, not up |
| WBD1 (24848142) | the same cut, in the second program of the companion model | the check passes; the lane's rule gives PREDICTS PART OF IT, 44 +- 8 per cent |
| DR4XA1 (24798824) | one pair of numbers from another fit | 0.100 km/s and 0.26, not 0.07 and 0.18 |
| DR4FIRST1 version 1.1 (25525269) | one table row from skies without the cut | the row is marked: do not use |
| DLN1 (24982789) | nothing on parallaxes, motions and the random draw; Devine's speeds already hold the repair of the motions, ours did not | the three effects are named; like for like his 1.1700 / 1.1625 stands beside our 1.1100 / 1.1200, and the frozen rule gives the same word |
| CLS1 (24764103) | nothing on parallaxes, motions and the random draw | the three effects are named |
| DR4RES1 version 2.1 (25536872) | nothing on the high draw and the motions; an example row says Arm B is killed | a table with the averages; the row is marked: its line was set for 30,000 pairs |

## The registered value, repaired step by step

| pairs within 250 pc | canonical | alt |
|---|---|---|
| registered (stands) | 1.1375 +- 0.0475 | 1.1575 +- 0.0487 |
| average of 200 other random draws (scatter) | 1.119 (0.011) | 1.126 (0.010) |
| the same, the motions repaired: north and east taken at each star, the pair's shared motion taken out | 1.090 | 1.104 |
| the same, Gaia's parallax correction too | **1.073** | **1.099** |
| the registered list itself with both repairs | 1.0900 +- 0.0425 | 1.1200 +- 0.0437 |

WBM2, another program with every repair, has 1.071 / 1.103. All of this was found after the data. It does not settle Newton against a boost: made-up Newton pairs read above 1 too (WBM2).

## Checks

- The audit's skies come back bit for bit; new random seeds agree within 1.8 errors; a planted 1.10 comes back as 1.112 canonical and 1.111 alt.
- `wcn1_audit.py`: every number in the additions is read again from its source, and the text without the additions equals the published source byte for byte. Its sabotaged twin fails on every number.
- The published PDFs come back from the published sources (`rebuild.out`).
- A separate reader checked all eight drafts against the raw files before they were called done. It found twelve things to mend; all are mended (`DEPARTURES.md`, items 5 to 10).
- `wcn1_publish.py NOTE --prepare` passes for all eight. It never contacts Zenodo.

## Also found: the Gaia DR5 registration needs a second reading

DR5PRE1 (24764094) predicts 1.0725 / 1.0900 for the cleanest third of the pairs, read by the same pipeline. On DR4 that third reads 1.078 / 1.069; with both repairs 1.050 / 1.028 (`reruns/wcn1_clean_many.out`). The motions alone
change nothing there on canonical and take off 0.028 on alt. A rule for a second, repaired reading is drafted in `DR5_SECOND_READING_DRAFT.md`; it is not in force.

## What is needed to put them online

Carl's own yes, and one dated decision file for each record.

**The DR4RES1 draft needs more first (added on 26 December).** Its pages on the Milky Way are those of release day. They quote that our own curve is "the only DR4 curve so far". Four published measurements have been scored since: none prefers form B, two are level, two prefer the halo predicted in advance, one on each footing. The density of dark matter near the Sun, a registered row that can only count against form B, excludes it on canonical. And "no parameter fitted to any rotation curve" is too strong. All of it is worked out in section 7 of version 1.3 of the registration, [10.5281/zenodo.25667533](https://doi.org/10.5281/zenodo.25667533).

**Done on 28 December:** the box and two red marks of the DR4RES1 draft now say all of this. All eight drafts are ready for Carl's yes (`DEPARTURES.md`, last item).
