# VKZ2 stage 3 RESULT: frozen word DEPENDS ON THE DISPERSION CORRECTION on both footings. Stage 2's AQUAL PREFERRED survives only at the uncorrected line width

kappa = 1/2 FITTED. Footings never pooled. Form B, rule 6 and P9 stay ADOPTED. Adopts nothing. The G-table is
untouched.

## Record

- **Criteria:** `VKZ2_STAGE3_CRITERIA.md`, committed alone and pushed (origin e619e17e2d) before any stage-3 number.
- **Why stage 3 was run:** stage 2's red-team line 4 had the sign wrong for this sample. An outside reviewer (Neon)
  pointed this out: a fitted line width that is wider than the true dispersion favours AQUAL here, because AQUAL predicts
  thin layers.
- **Data:** the same cubes, preps and pass-2 fits as stage 2. No new fetch and no real-data refit.
- **New compute:** 60 mock fits planted 2 and 4 deg below the fitted inclination and started at the wrong inclination.
  After the first 22 minutes they ran with at most 2 workers, at nice 15, at the coordinating session's request.

## Recovery and gate (S4)

- **Every ring resolved in stage 2 is also resolved in the widened set.**
  - Resolved rings: NGC 891 9, UGC 4278 9, UGC 8286 10, UGC 8550 9, UGC 1281 6.
  - **Gate: 5 of 5 pass.** The strict A6 reading gives 4.
- **The fits find the planted inclination from a start that is 2-4 deg wrong.**
  - In the four HALOGAS galaxies, every recovered inclination is within 0.06 deg of the planted value.
  - In UGC 1281, the median offset is 0.28 deg and the largest is 3.8 deg.
- So the inclination-h degeneracy is not a hidden weakness at these S/N values.

## sigma_HI(R) (S1)

`*` marks a ring with sigma on a bound; `u` marks an unresolved ring.

| galaxy | sigma_fit by ring [km/s] | s_low (S_int cap) |
|---|---|---|
| NGC 891 | 8.0u 25.1 19.9 18.3 17.5 18.3 16.3 11.9 11.9 18.8 | 16.3 |
| UGC 4278 | 6.5 10.9 9.3 11.0 11.6 11.4 11.5 24.7u 30.0* 30.0* | 10.1 |
| UGC 8286 | 14.2 10.7 11.5 14.6 9.3 10.0 8.7 10.2 7.5 14.4 | 9.5 |
| UGC 8550 | 7.0 7.6 20.0 11.0 10.3 8.2 8.9 15.4 12.8 2.0*u | 8.2 |
| UGC 1281 | 8.0u 9.5 8.5 13.0 8.0 7.4 7.2 12.6u 4.4u 10.5u | 7.6 |

The fitted widths sit above the THINGS face-on values (about 6.5 km/s for the narrow component and 10 +- 2 km/s second
moment at r25) in every galaxy except UGC 1281. In NGC 891 they sit far above.

## Data-fitted errors (S3)

- The smooth-reference scale factors are f_h = 57, 27, 14, 22 and 4.6, and f_s = 45, 9, 45, 27 and 3.0 (same galaxy
  order as the table).
- The noise-only stage-2 errors were therefore 5-57 times too small, as flagged.
- With the new errors, the best model's chi2/N is 0.45-2.4 per galaxy and 0.7-1.05 for the sample. Only NGC 891's S0
  rows keep the flag NEITHER DESCRIBES THE DATA.

## Words (S5), D = chi2_halo - chi2_AQUAL, line 9

**Sample sums over the 5 gate galaxies:**

| reading | canonical | alt |
|---|---|---|
| S0, sigma as fitted (continuity, not a word) | AQUAL PREFERRED (Dmin_A 21.2, Dsph_A 59.0, Dmin_B 21.8) | AQUAL PREFERRED (22.3 / 60.2 / 24.1) |
| **S_int**, cap = the galaxy's 25th-percentile sigma | **DEGENERATE (WITH OBLATE HALOS)** (Dmin_A -0.2, Dsph_A 16.0, Dmin_B 7.8) | **DEGENERATE (WITH OBLATE HALOS)** (-3.5 / 12.7 / 8.4) |
| **S_ext**, cap 8 km/s | **DEGENERATE (NON-THERMAL PRESSURE)** (Dmin_A -23.9, Dsph_A -23.6, Dmin_B -1.3) | **DEGENERATE (NON-THERMAL PRESSURE)** (-31.1 / -30.9 / -2.8) |
| S_ext7, cap 7 (sensitivity, reading A only) | HALO PREFERRED (-42.8) | HALO PREFERRED (-51.4) |
| S_ext9, cap 9 (sensitivity, reading A only) | HALO PREFERRED (-10.6) | HALO PREFERRED (-16.5) |

**Stage-3 word, canonical and alt: DEPENDS ON THE DISPERSION CORRECTION.**
- S_int gives DEGENERATE (WITH OBLATE HALOS) and S_ext gives DEGENERATE (NON-THERMAL PRESSURE).
- Neither reading prefers AQUAL.
- Under S_ext, reading A (no non-thermal pressure) prefers halos by 24-31, spherical halos included. Reading B (up to 8
  km/s of non-thermal support) brings that back to -1.3 / -2.8.

**Per galaxy:**
- S_int:
  - every galaxy reads NOT DISTINGUISHED, except NGC 891, which reads DEGENERATE (WITH OBLATE HALOS);
  - UGC 8286 leans to the halo (Dmin_A -6.0 / -8.9).
- S_ext:
  - UGC 8286 reads DEGENERATE (NON-THERMAL PRESSURE), with Dmin_A -17.0 / -21.1;
  - the other four galaxies read NOT DISTINGUISHED.
- What carries the sample: UGC 8286 is the deciding galaxy under S_ext, as it was for AQUAL in stage 2. NGC 891 no
  longer dominates once its errors are scaled.

## Controls (S6)

- **C4' power:** 12 of 12 planted-AQUAL and 12 of 12 planted-halo realizations recover their answer under S0, S_int and
  S_ext. The test has power in every reading.
- **MUTATE (h_obs x 1.5):**
  - S_int canonical sample Dmin moves from -0.2 to -49.0;
  - S_ext moves from -23.9 to -71.8;
  - both readings then flip to HALO PREFERRED, so the test PASSES.
- **Lean:** `VKZ2S3.lean` exits 0. It holds 34 decide theorems: the gate, all 20 per-galaxy S_int/S_ext words, 6
  sample words, the DEPENDS inequality, C4' and MUTATE. `VKZ2S3_MUTATE.lean`, which claims that S_ext canonical reading
  A is still AQUAL PREFERRED, exits 1.

## By-hand expectation against the result

- **Guessed:** S_ext would read HALO PREFERRED or DEGENERATE (NON-THERMAL PRESSURE). **Got** DEGENERATE (NON-THERMAL
  PRESSURE), so this guess was right.
- **Guessed:** S_int would stay AQUAL PREFERRED. **Got** DEGENERATE (WITH OBLATE HALOS), so this guess was wrong.
  - With data-fitted errors, NGC 891 no longer dominates.
  - The dwarfs' caps of 8-10 km/s are enough to remove AQUAL's lead.
- **Guessed:** the stage-3 word would be DEPENDS ON THE DISPERSION CORRECTION. That was right.
- **Guessed:** widened inclinations might unresolve outer rings. That was wrong: no ring was lost.

## Reading

- The thin HI layers do not by themselves favour AQUAL over a GR halo.
- Stage 2's lead came entirely from treating the fitted line width as the hydrostatic dispersion. With that width
  capped at the galaxy's own least-broadened rings, AQUAL and an oblate halo are degenerate.
- With the width capped at typical face-on values, halos are favoured unless about 8 km/s of non-thermal support is
  allowed.
- The question now turns on the true vertical dispersion of edge-on HI. That needs either a model of the line width
  that includes warps and streaming, or face-on dispersions for these same galaxies. Neither is available from these
  cubes alone.

## Systematics not covered

- Line-of-sight warps are still unmodelled. UGC 4278's rings 9 and 10 sit on the 30 km/s sigma bound but are resolved,
  so they are in the grade. Both caps lower them, so S_int and S_ext treat them as the least trustworthy widths.
- The cap rules are blunt. S_int assumes the least-broadened quarter of rings is intrinsic. S_ext assumes face-on
  THINGS values apply to these galaxies.
- MUTATE builds its fields on the unmutated gas thickness.

## Files

- `VKZ2_STAGE3_CRITERIA.md`
- `vkz2s3_grade.py`
- `vkz2s3_grade.json/.out`
- `vkz2s3_grade_MUTATE.json/.out`
- `VKZ2S3.lean`, `VKZ2S3_MUTATE.lean` and their `_lean.out` files
- `vkz2s2_fit.py` (new `wide` task)
- `vkz2s2_queue.py` (`--only wide`, `--maxcap`)
