# REVIEW 1 of HFL4 (RESULT.md, DEPARTURES.md)

**THE WORD STANDS, THE EXPLANATION DOES NOT.** All 12 table cells match `hfl4_predict.json`, and the frozen rule gives SHORT for every m = 3 and m = 4 row, by a wide margin. But the reason given for the round halos is the wrong way round, and three statements about the first run are not what the files show.
Not checked: commit hashes (no git used). Capital placeholders ignored.

## To fix, most serious first

1. **"A galaxy's faint outer light is a flattened thing seen from outside; a window centred on its rim reads it partly as a layer. A weight that counts layers for little ... also counts that rim for little."** Contradicted by a test and by the page's own Lean file.
   Test: the solver with c built from the round part of the smoothed matter only, so that the weight cannot notice any flatness (half-light radius 0.4 r_M, axis ratio 0.6, outer factor 0.5, m = 3). If layer reading took the stretch away, it should come back. It falls further:

   | | 4 r_M | 8 r_M | 16 r_M | far coefficient K |
   |---|---|---|---|---|
   | m = 0 | 0.090 | 0.057 | 0.031 | 5.33 |
   | m = 3, the law | 0.031 | 0.012 | 0.0044 | 2.04 |
   | m = 3, weight blind to flatness | 0.017 | 0.005 | 0.0011 | 0.17 |

   (shape over round signal; the round signal is the same within 0.3 per cent. A larger, flatter galaxy, 0.8 r_M, axis ratio 0.4, factor 0.74, does the same: at 8 r_M 0.200, 0.050, 0.019.) So the weight's sight of the flatness **adds** stretch, and far out makes nearly all of what is left. T4 says the same: denser along the long side means larger c, by 4/3. What removes the stretch is where the weight looks:
   c = 1 - r^2/(3 s) keeps windows centred on the galaxy and drops those off its centre, where a window feels the shape most. A round galaxy's windows are dropped there too. Two galaxies; the blind weight is a probe, not a law.
   Better: "The weight counts windows centred on the galaxy and drops those centred beside it, which carry most of the shape."
2. **"What repairs this family of laws at the Sun is what rounds its halos. The weight that spares flat layers takes the stretch away."** As numbers (m = 0 against m = 3) this holds; as a cause it repeats point 1. Better: "The same weight that brings the pull at the Sun down also rounds the halos." "Repairs" is too strong for a rough disc, unrepeated.
3. **"The middle values were not touched; some of the ranges were."** Leaves out that words changed: in the first run m = 4 was WITHIN THE BRACKETS for all red and in the two lighter columns, on both footings; it is SHORT now. The middle values did move, by up to 0.09 per cent (three column values of the comparison run by 0.001 as printed).
   Better, and kinder to the page: "The headline word (m = 3) and its upper edge are the same before and after. For m = 4 the first run's upper edges were nonsense (3.5 to 16) and its word was within; it is SHORT after the repair."
4. **"With such a remainder this law comes to 0.088 to 0.115 (alt 0.079 to 0.102)"** and "0.20 to 0.285". These are one simulated result, not a range: 0.285 is for simulated galaxies that are too round, 0.195 is the same after the paper matches them to real red galaxies (section 5). The fairer sum is 0.088 / 0.079, 3.9 and 4.5 errors short.
   Also left out: with 1.7 times the stars it is 0.065 to 0.078 / 0.053 to 0.060, 4.5 to 6.2 errors short (`hfl4_rest.out`). Page 1 gives that line for the present field. See HFL3's REVIEW_1.md, point 1.
5. **"The first-order solver treats the galaxy's flatness fully but the potential only through its l = 2 part."** Not what the code does: the extra density is kept at l = 0, 2 and 4, all three go into the projection, and the non-linear step is done in full at 16 angles. Better: "The extra density is kept to l = 4."
6. **"(HFL4.lean, exit 0, standard axioms only ...)" and "in the round far pull the slope of the weight drops out for any weight; a flat Gaussian layer reads 1/3 and a thread 2/3".** Axioms are printed for T2, T4 and T5 only. T5 is an identity in three free numbers; that its left side is the far pull is put in by hand.
   T6 is arithmetic on Laplacians (-1/s, -2/s) put in by hand. Neither K nor any halo number is certified. Better: "Certified is the algebra; that these expressions belong to the law is by hand."
7. **Table, "about right" / "far too much" / "present field: not computed on that disc".** No target is given. On that disc stars and bulge alone give about 53 at 1.1 kpc (my own sum), so about 14 is wanted: m = 3 gives 69 / 71 in all, m = 4 gives 65 / 67, against 66.4 +- 2.2. So m = 4 is at least as good; label it too.
   For the present field `../BLW_window_law/BLW1_discs/mw.out` has 72 to 92 / 75 to 97 in all on the census discs: too much as well. A reader now takes it for untested.
8. **"No m was found that serves both, among m = 0, 2, 3, 4".** The halo shape for m = 2 was never computed, only its far coefficient; m = 1 was not tried. It does miss the Sun's row (26.7 / 30.4 extra). Better: "m = 0 and 2 pull too hard at the Sun, m = 3 and 4 give too little stretch; the halo for m = 2 was not computed."

## The repair in `hfl4_peak.py`

The code does what item 1 of DEPARTURES.md says: l = 0 to 16 (nine), c capped at 1, w = 0 for z > 5 R. c <= 1 is exact for a positive density. **Sound for the words:** with l to 24 and the limit at 12 the shape for axis ratio 0.4 (Sersic 4 with outer x 1.5, and Sersic 2.5) moves by at most 0.2 per cent out to 75 r_M.
For axis ratio 0.25 the limit cuts a real part: the default is low by 0.7 per cent (m = 3) and 1 (m = 4) at 25 r_M, 5 and 11 at 75. That case has little weight, and the gaps are 7 errors. The sentences around it need work:

- **"the most extended light (Sersic 2.5 ...)"**, and "very extended light" in RESULT.md. Sersic 2.5 is the **least** extended of the three (2.5, 4, 6): its edge is steep.
- **"tables that were sound before changed by at most 0.2 per cent"**. No. Between `cache/tables4_first.npz` and `tables4.npz`, 80 of 304 shape signals change by more than 0.2 per cent at 3 to 25 r_M; the 44th largest change is 1.8 per cent. Say how the 43 were picked.
- **"all of these agree within 2 per cent at 3 to 12 r_M"**. For axis ratio 0.25, half-light radius 0.4, l to 16 with the limit at 12 I get 4 per cent (m = 3) and 6 (m = 4) at 12 r_M. And the fit uses 60 to 370 kpc, about 12 to 70 r_M for light galaxies and 4 to 26 for heavy ones: give the test there.
- **"came out in the thousands"**. For m = 4 with the measured outer light 3.5 to 16; for m = 3 with the flat outer light 0.1 to 5.5. Only m = 4 with the flat outer light reached thousands.
- **"c is of order (window/distance)^2"** holds for smooth round light. For a flat body it is (window/thickness)^2, which is why axis ratio 0.25 loses something. "The rows for the middle inputs were smooth": the 0.25 tables are part of the middle inputs of the heavy column, with small weight.

## What an outside reader would trip over

f is the law's shape signal over the **measured** round signal (one sentence is missing); "errors" are the measurement's only; "the lane's word", "K", "q" and "S-gauss" are not explained.
