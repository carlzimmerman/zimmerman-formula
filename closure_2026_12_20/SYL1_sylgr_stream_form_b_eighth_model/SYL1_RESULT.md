# SYL1 result: the Sylgr stream bend in form B's own Milky Way field

**Lane word, canonical footing: SYL1-SPLIT-BY-READING. Alt footing: SYL1-SPLIT-BY-READING.**
The split is in the track comparison only. On the bend the four readings agree on both
footings: **BEND REMAINS**.

Information only; no gate word moves. kappa = 1/2 is fitted; the two footings are never pooled.
This file replaces the partial result of the first run (departure D2, now closed); the complete
run reproduces every number of the partial run to the digit.

## What was asked

A public analysis (D. J. Alba, Zenodo 10.5281/zenodo.25418494; Gaia DR4 astrometry with DESI DR1
radial velocities, 105 candidate members) finds that the Sylgr stream's far end sits about 2.8
degrees off the single orbit that fits the rest of the stream, and that the offset survives
seven smooth Milky Way potentials, all with a dark halo. This lane asks the same question of
fields with no halo: form B's own field of the Milky Way, in the four ways the record reads it.

## What was run

- The source's recipe, re-implemented from its text (its code was read, never executed): the
  stream frame, one test-particle orbit with five free parameters, the same robust fit, the same
  bend statistic (median offset of the 13 Tail stars minus that of the 21 Wall stars).
- **Reproduction first.** Five of the source's halo lines come back to four decimals in both
  the bend and the fitted distance (control K1), so the recipe here is the source's recipe.
- **Form B lines**, McMillan (2017) baryons, zero external field, nothing tuned to this stream:
  FB-A (the six-rule law solved as a field equation, the PSR1 solver) and the three sealed DR4
  readings of the off-plane field FB-v, FB-phi, FB-PD (CFG553).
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
| **FB-A, canonical** | **-2.873 +- 0.549** | -0.091 +- 0.067 | 568.75 | -1.36 +- 2.94 |
| **FB-v, canonical** | **-2.736 +- 0.523** | +0.046 +- 0.045 | 562.25 | -7.87 +- 2.07 |
| **FB-phi, canonical** | **-2.835 +- 0.545** | -0.053 +- 0.052 | 579.04 | +8.93 +- 2.13 |
| **FB-PD, canonical** | **-2.884 +- 0.551** | -0.102 +- 0.076 | 572.11 | +1.99 +- 3.12 |
| **FB-A, alt** | **-2.848 +- 0.542** | -0.067 +- 0.047 | 561.44 | -8.67 +- 3.25 |
| **FB-v, alt** | **-2.688 +- 0.516** | +0.094 +- 0.080 | 559.02 | -11.10 +- 3.49 |
| **FB-phi, alt** | **-2.799 +- 0.535** | -0.018 +- 0.015 | 571.31 | +1.19 +- 0.50 |
| **FB-PD, alt** | **-2.859 +- 0.544** | -0.077 +- 0.054 | 563.94 | -6.18 +- 3.09 |
| N0 Newton, baryons only | -3.550 +- 0.645 | -0.768 +- 0.326 | 669.13 | +99.01 +- 16.09 |

Ranges: form B's bend is -2.69 to -2.88 degrees over the eight lines; its track cost is 559.0
to 579.0, inside the halo family's 557.5 to 598.7. The pairwise cost of every form B line
against every halo line is printed in `syl1.out`.

## Readings under the frozen rules

- **Q1, the bend: BEND REMAINS in all four readings on both footings.** In each line the bend
  is more than five standard errors from zero and within two paired standard errors of the
  fiducial halo's value.
- **Q2, the track, splits by reading.**

  | reading | canonical | alt |
  |---|---|---|
  | FB-A | fits as well | form B closer |
  | FB-v | form B closer | form B closer |
  | FB-phi | halo field closer | halo field closer |
  | FB-PD | fits as well | form B closer |

  Every one of these carries the FRAGILE flag: the word changes with the halo line chosen as
  the comparison. Two are thin: FB-phi on the alt footing is behind the fiducial halo by only
  1.19 +- 0.50 in cost, and FB-PD on the alt footing passes the two-sigma line at 2.00 sigma,
  which a bootstrap of 300 cannot resolve. Neither decides the lane word, which is a split on
  each footing in any case.
- **Lane word: SYL1-SPLIT-BY-READING on each footing**, as frozen (a word is claimed only if
  all four readings give the same Q1 and Q2 words).

## What this does and does not say

1. **The bend is not an artefact of assuming a dark halo.** Eight halo-free lines leave it
   where the seven halo fields left it. This agrees with the source and with the prior
   expectation written in the criteria.
2. **Form B's field carries this stream about as well as the halo fields do, with nothing
   fitted to the stream.** How it compares with the fiducial halo depends on how the off-plane
   field is read (the record does not fix that reading), and all eight lines sit inside the
   spread of the halo family. The same baryons under Newtonian gravity do not carry it: that
   line is about 90 to 110 units of cost farther from the track than any form B line (against
   FB-A, +100.4 +- 15.5 canonical and +107.7 +- 17.1 alt, more than six paired standard
   errors), with larger Tail residuals in position, proper motion and radial velocity alike.
   This is the first stellar-stream orbit in the record.
3. **The stream does not choose between the readings of the off-plane field.** FB-v is
   closest to the track and FB-phi farthest on both footings, by 12 to 17 units; that is a
   hint about the reading, from one stream, and no more.
4. **What makes the bend is open, for every model here.** The source's own perturber test (a
   dark clump passing 880 Myr ago) produces about a quarter of it. Form B has no dark clumps to
   call on, so if the bend is real, form B needs a cause that is seen: a known cluster or dwarf,
   the disc or bar, the stream not following a single orbit, or the membership. This is a risk
   for form B, not a result in its favour.
5. This is not a test between form B and LCDM. The halo lines are smooth fields, not LCDM's
   full content, and none of them is fitted to the stream either.

## Controls, mutations, certificate

- K0 archive size, checksum and 105 rows: pass. K1 five source lines to four decimals: pass.
  K2 groups 71 / 21 / 13 from this lane's own frame: pass.
- K3 circular speed at the Sun against the record: FB-A 215.32 / 220.53 (record 215.3 / 220.5),
  FB-v 226.37 / 231.66 (record 226.4 / 231.7): pass. Printed, not part of K3: FB-phi 212.17 /
  217.30 (212.2 / 217.3), FB-PD 212.32 / 217.74 (212.3 / 217.7).
- K4 integrator (halving the step moves a bend by 1e-4 deg; forward-then-back returns to
  6e-15 kpc): pass. K5 mocks under D1 (null bend recovered as zero, an injected -2.78
  recovered with under 1 percent absorbed by the refit; mock spread 0.49 deg, close to the
  bootstrap error of 0.53): pass. K6 rebuilt FB-A table equals the stored one: pass.
- Tabulated fields differ from their sources by at most 7e-4 at random points; no orbit left
  the tabulated box; no fitted parameter sits on a bound.
- Mutations, each to its own output: M1 groups swapped gives +2.78 (bites); M2 halo removed
  from H0 breaks K1 (bend -3.57); M3 a0 times ten breaks K3 by 101 to 109 km/s in FB-A and
  FB-v; M4 pole reversed breaks K2.
- Lean certificate `SYL1.lean`: 92 arithmetic statements on the run's own numbers, builds
  (`SYL1_lean.out`); the twin `SYL1_MUTATE.lean` fails on all 92 (`SYL1_MUTATE_lean.out`).

## Information lines

- Parallax (Q3): every line leaves the same mean offset between the DR4 parallaxes and the
  fitted orbit's distance (-0.045 to -0.053 +- 0.005 mas, no zero-point correction applied); it
  does not separate the lines.
- Membership (Q5, run for FB-A and the fiducial halo): re-selecting from the 26,281-star strip
  around each line's own fitted orbit keeps 104 or 105 of the 105 members; the bend of the
  re-selected sample is -3.02 (canonical), -2.88 (alt), -2.78 (fiducial halo). The selection
  is not what holds the bend up.
- Widened bounds (FB-A-w): the fit returns the same orbit.

## Limits

- 13 Tail stars; DESI coverage of the stream is incomplete; the source grades its own finding a
  candidate. The bootstrap resamples members, it does not test membership.
- A stream does not follow one orbit exactly. That applies to every line equally and is not
  modelled here or in the source.
- The source's two Large Magellanic Cloud lines were not rebuilt. No bar, no time dependence.
- One solar parameter set (astropy's current defaults, the set that reproduces the source).
- The track cost is the source's fit statistic with its fixed scales, not a likelihood; cost
  differences are read against their paired bootstrap scatter only.

## Record of the two runs

The first run stopped at the three sealed DR4 readings because an input file of CFG532 was
missing (departure D2); it was run for FB-A alone and written to `syl1_partial.*`. The file was
restored and verified against both recorded checksums (D2 closed), and the same script was run
again unchanged, writing `syl1.*`.

## Files

`FROZEN_CRITERIA.md`, `DEPARTURES.md` (D1, D2, D2 closed), `syl1.py`, `syl1.out`, `syl1.json`,
`syl1_MUTATE_M1..M4.out/.json`, `syl1_lean_gen.py`, `SYL1.lean`, `SYL1_MUTATE.lean`,
`SYL1_lean.out`, `SYL1_MUTATE_lean.out`; from the first run `syl1_partial.*` and
`syl1_MUTATE_M1..M4_partial.*`. The data archive is outside version control (Zenodo
10.5281/zenodo.25418494, md5 09cec0f47488c45179ca7e9a90ea0bb2).
