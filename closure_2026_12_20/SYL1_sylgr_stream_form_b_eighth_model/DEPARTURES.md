# SYL1 — departures

## D1 (2026-12-20, committed alone, before the script exists in the repository and before any run)

Written after the data archive was verified (size and md5 equal to Zenodo's) and its table
headers and the source's code text were read, and before any orbit of this lane was integrated.
No number of this lane exists yet.

1. **K5 wording.** As frozen, K5 asks that mock samples recover a bend "within 2 standard
   errors" of zero and of the injected -2.78 deg. Two foreseeable defects, both independent of
   any result: (a) a two-standard-error control fails by chance about once in twenty, twice
   here; (b) the orbit is refitted to all 105 stars, so an offset injected into 13 of them is
   partly absorbed by the fit and the recipe's response to an injected offset is not one.
   K5 is therefore read as: the mean recovered bend is within **3 standard errors** of the
   recipe's own answer on the **noise-free** sample (zero for the null sample; the recipe's
   value on the noise-free injected sample for the injection). The absorbed fraction is printed.
2. **Solar parameters.** The source builds its Galactocentric transform from astropy's default
   frame and does not pin the astropy version. The default set is identified by control K1:
   the set (`latest`, then `pre-v4.0`) under which the reproduction passes is used for every
   line. If neither passes, the lane is NOT EVALUABLE.
3. **Body window.** The source's code defines Body as -7 <= phi1 < 7.5 (the criteria wrote
   "< 7.5"). K2 uses the source's window for the count of 71. The bend uses Wall and Tail only.
   The bootstrap resamples within three strata that cover every star: phi1 < 7.5, Wall, Tail.
4. **Implementation notes, no effect on any rule.** Bootstrap and mock refits start from the
   line's full-sample solution (same bounds, same loss, same evaluation cap). The form B fields
   are tabulated once on a uniform (R, |z|) grid of 0.05 kpc and interpolated bilinearly; the
   table is compared with its source at random points and the largest relative difference is
   printed. The cost C of Q2 is evaluated on the final track (step 0.15 Myr), the same track
   the bend uses. Q5 uses the strip's own astrometry for every star, members included.
   Mutation runs skip the bootstrap, the mocks and Q5 (they only need the controls).
5. **Added information beyond the criteria.** The number of field evaluations that fall
   outside the tabulated box is printed per line; and Q5 also re-selects around H0's own
   best-fit orbit, so that a change of membership is not attributed to form B when it comes
   from replacing the seed orbit by a fitted one.

## D2 (2026-12-20, committed alone, before any form B bend or cost exists)

The first run of `syl1.py` (commit 9fe3e60d40) passed K0, K2, K1 (the five source lines are
reproduced to four decimals with astropy's `latest` solar set) and K3 and K6 for FB-A on both
footings, then stopped while building the three sealed DR4 readings (FB-v, FB-phi, FB-PD). No
orbit had been fitted in any form B field, so no form B bend or cost exists.

Cause: `cfg553_predict.py` executes the head of `cfg532_mw_curves.py`, which reads a
literature file that is no longer on this machine (the arXiv source of the rotation-curve
review used by CFG532, fetched on 2026-10-09 and kept outside version control;
`cfg532_work/src/MW_RC_review_corrected_6_11.tex`, 152,100 bytes, sha256 recorded in CFG532's
`FETCH_LOG.md`). The file feeds a rotation-curve compilation, not the field, but the head
cannot run without it. Fetching it again is a download and needs Carl's approval; a restored
copy is verified against the recorded sha256 before use.

What changes, and what does not:
1. The script is amended to catch the missing file, name it (base name only), and go on with
   the readings it can build. A run in which a reading is missing writes its outputs under
   `syl1_partial.out` / `syl1_partial.json`, prints each available reading's own Q1 / Q2
   words, and **claims no lane word** (the criteria require all four readings).
2. Nothing in the recipe, the lines, the word rules, the controls or the mutations changes.
   When the file is back the same script runs complete and writes `syl1.out` / `syl1.json`.
3. The partial run is disclosed as such wherever it is quoted: one reading of four (FB-A, the
   six-rule law solved as a field equation), with the halo lines and N0.

## D2 closed (2026-12-20, committed alone, before the complete run)

The missing CFG532 input was restored with Carl's approval: the arXiv source of
arXiv:2608.10189, fetched again into the same place outside version control. Both recorded
checksums match (archive 443,793 bytes, sha256 489db16c...53c9736; the review's tex file
152,100 bytes, sha256 51cae3af...d730379; full values in CFG532's `FETCH_LOG.md`).

`syl1.py` is run again unchanged (the committed version that produced the partial outputs). It
now writes `syl1.out` / `syl1.json` with all four readings, and the mutation twins write
`syl1_MUTATE_M<k>.out`. The partial outputs stay in the folder as the record of the first run;
the complete run supersedes them. K3 is now judged for both FB-v and FB-A as frozen.
