# SYL1 result: the Sylgr stream bend in form B's own Milky Way field

**Status: PARTIAL RUN (departure D2). One reading of four was run. No lane word is claimed.**
Information only; no gate word moves. kappa = 1/2 is fitted; the two footings are never pooled.

## What was asked

A public analysis (D. J. Alba, Zenodo 10.5281/zenodo.25418494; Gaia DR4 astrometry with DESI DR1
radial velocities, 105 candidate members) finds that the Sylgr stream's far end sits about 2.8
degrees off the single orbit that fits the rest of the stream, and that the offset survives
seven smooth Milky Way potentials, all with a dark halo. This lane asks the same question of an
eighth field with no halo: form B's own field of the Milky Way.

## What was run

- The source's recipe, re-implemented from its text (its code was read, never executed): the
  stream frame, one test-particle orbit with five free parameters, the same robust fit, the same
  bend statistic (median offset of the 13 Tail stars minus that of the 21 Wall stars).
- **Reproduction first.** Five of the source's halo lines come back to four decimals in both
  the bend and the fitted distance (control K1), so the recipe here is the source's recipe.
- **Form B line FB-A:** McMillan (2017) baryons, the six-rule law solved as a field equation
  (the PSR1 solver, re-run only for a larger output box; the rebuilt table equals the stored one
  exactly on the common box), zero external field. Nothing in it was tuned to this stream.
- **Newton line N0:** the same baryons with Newtonian gravity and no halo.
- Paired bootstrap within groups (300 resamples, each refit), seed 20261220.

## Numbers

| line | bend (deg) | bend minus fiducial halo | track cost C | C minus fiducial halo |
|---|---|---|---|---|
| H0 fiducial halo (source: -2.782) | -2.782 +- 0.532 | | 570.12 | |
| Hq07 flattened halo | -2.899 +- 0.549 | -0.117 +- 0.088 | 557.51 | -12.61 +- 6.01 |
| Hq14 elongated halo | -2.735 +- 0.532 | +0.047 +- 0.038 | 585.95 | +15.84 +- 4.95 |
| Hm06 light halo | -2.896 +- 0.564 | -0.114 +- 0.114 | 598.67 | +28.55 +- 5.66 |
| Hm16 heavy halo | -2.524 +- 0.504 | +0.258 +- 0.127 | 559.76 | -10.36 +- 5.78 |
| **FB-A, canonical footing** | **-2.873 +- 0.549** | -0.091 +- 0.067 | **568.75** | -1.36 +- 2.94 |
| **FB-A, alt footing** | **-2.848 +- 0.542** | -0.067 +- 0.047 | **561.44** | -8.67 +- 3.25 |
| N0 Newton, baryons only | -3.550 +- 0.645 | -0.768 +- 0.326 | 669.13 | +99.01 +- 16.09 |

Form B's cost against each halo line (negative = form B closer to the track):

| footing | H0 | Hq07 | Hq14 | Hm06 | Hm16 |
|---|---|---|---|---|---|
| canonical | -1.36 +- 2.94 | +11.25 +- 4.20 | -17.20 +- 7.08 | -29.91 +- 5.55 | +9.00 +- 7.07 |
| alt | -8.67 +- 3.25 | +3.93 +- 3.16 | -24.51 +- 7.82 | -37.23 +- 7.16 | +1.68 +- 5.82 |

Newton with baryons only against form B: +100.37 +- 15.52 (canonical), +107.69 +- 17.08 (alt).

## Readings under the frozen rules

- **Q1, the bend. FB-A on both footings: BEND REMAINS.** The bend is five standard errors from
  zero in form B's field and within two paired standard errors of the fiducial halo's value.
- **Q2, the track. Canonical: FORM B FITS THE TRACK AS WELL (FRAGILE). Alt: FORM B CLOSER
  (FRAGILE).** The flag is set because the word changes with the halo line chosen: form B is
  closer to the track than the light and the elongated halo, level with the fiducial and the
  heavy halo, and behind (canonical) or level with (alt) the flattened halo. Form B sits inside
  the spread of the halo family.
- **Lane word: none.** The criteria claim a word on a footing only if all four readings of the
  off-plane field agree. Three of them (the sealed DR4 readings FB-v, FB-phi, FB-PD) could not be
  built on this machine: an input file of CFG532 is missing (departure D2).

## What this does and does not say

1. **The bend is not an artefact of assuming a dark halo.** An eighth smooth field, the first
   one without a halo, leaves it where the seven halo fields left it. This agrees with the
   source and with the prior expectation written in the criteria.
2. **Form B's field carries this stream as well as the halo fields do, with nothing fitted to
   the stream.** The same baryons under Newtonian gravity do not: that line is farther from the
   track by more than six paired standard errors on each footing, and its Tail residuals are
   larger in position, proper motion and radial velocity alike. This is the first
   stellar-stream orbit in the record.
3. **What makes the bend is open, for every model here.** The source's own perturber test (a
   dark clump passing 880 Myr ago) produces about a quarter of it. Form B has no dark clumps to
   call on, so if the bend is real, form B needs a cause that is seen: a known cluster or dwarf,
   the disc or bar, the stream not following a single orbit, or the membership. This is a risk
   for form B, not a result in its favour.
4. This is not a test between form B and LCDM. The halo lines are smooth fields, not LCDM's
   full content, and none of them is fitted to the stream either.

## Controls, mutations, certificate

- K0 archive size, checksum and 105 rows: pass. K1 five source lines to four decimals: pass.
  K2 groups 71 / 21 / 13 from this lane's own frame: pass. K4 integrator (halving the step
  moves a bend by 1e-4 deg; forward-then-back returns to 6e-15 kpc): pass. K5 mocks under D1
  (null bend recovered as zero, an injected -2.78 recovered with under 1 percent absorbed by
  the refit; mock spread 0.49 deg, close to the bootstrap error of 0.53): pass. K6 rebuilt table equals
  the stored one: pass.
- K3 circular speed at the Sun: FB-A 215.32 and 220.53 km/s against the record's 215.3 and
  220.5: pass. **The FB-v half of K3 was not judged** (that reading was not built); the output
  line that names both is correct only for FB-A.
- Mutations, each to its own output: M1 groups swapped gives +2.78 (bites); M2 halo removed
  from H0 breaks K1 (bend -3.57); M3 a0 times ten breaks K3 by 101 and 109 km/s; M4 pole
  reversed breaks K2.
- Lean certificate `SYL1.lean`: 55 arithmetic statements on the printed numbers, builds
  (`SYL1_lean.out`); the twin `SYL1_MUTATE.lean` fails on all 55 (`SYL1_MUTATE_lean.out`).

## Information lines

- Parallax (Q3): every line leaves the same mean offset between the DR4 parallaxes and the
  fitted orbit's distance (-0.045 to -0.053 +- 0.005 mas, no zero-point correction applied); it
  does not separate the lines.
- Membership (Q5): re-selecting from the 26,281-star strip around each line's own fitted orbit
  keeps 104 or 105 of the 105 members; the bend of the re-selected sample is -3.02 (canonical),
  -2.88 (alt), -2.78 (fiducial halo). The selection is not what holds the bend up.
- Widened bounds (FB-A-w): the fit returns the same orbit; no parameter sits on a bound.

## Limits

- One reading of four. The FB-A reading is the field-equation solution of the law; the three
  missing ones bracket how the off-plane field is read and may differ.
- 13 Tail stars; DESI coverage of the stream is incomplete; the source grades its own finding a
  candidate. The bootstrap resamples members, it does not test membership.
- A stream does not follow one orbit exactly. That applies to all eight lines equally and is
  not modelled here or in the source.
- The source's two Large Magellanic Cloud lines were not rebuilt. No bar, no time dependence.
- One solar parameter set (astropy's current defaults, the set that reproduces the source).

## To complete the lane

Restore the missing CFG532 input (the arXiv source of the rotation-curve review, 443,793 bytes;
its sha256 is in CFG532's `FETCH_LOG.md`), verify it, and run `syl1.py` again unchanged. It
then writes `syl1.out` / `syl1.json` with all four readings and the lane word per footing.

## Files

`FROZEN_CRITERIA.md`, `DEPARTURES.md` (D1, D2), `syl1.py`, `syl1_partial.out`,
`syl1_partial.json`, `syl1_MUTATE_M1..M4_partial.out/.json`, `syl1_lean_gen.py`, `SYL1.lean`,
`SYL1_MUTATE.lean`, `SYL1_lean.out`, `SYL1_MUTATE_lean.out`. The data archive is outside
version control (Zenodo 10.5281/zenodo.25418494, md5 09cec0f47488c45179ca7e9a90ea0bb2).
