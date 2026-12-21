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
