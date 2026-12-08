# RKZ5 RESULT: the disc scale length each reading needs to fit the vertical-force rows

Written 2026-12-08 at about 00:42 UTC (clock read first). Criteria `RKZ5_CRITERIA.md` committed alone before any code
(its stated time is corrected by `RKZ5_NOTE_1_TIMESTAMP.md`); the table build was blind; stage 1 (controls) committed
before stage 2; stage 2 ran once. kappa = 1/2 FITTED. Canonical / alt, never pooled. Bulges V / Li and error sets
E1 (the table's errors) / E2 (5 % of K added in quadrature), never pooled. Form B, rule 6 and P9 stay adopted.
**Changes no gate word.** Adopts nothing. A halo is a comparison model only.

## The lane's first line (E1)

| footing | V3, geometry | RM-v (round) | RM-phi (round) | exact field (disc-hugging) |
|---|---|---|---|---|
| canonical, bulge V | **ROUND SEPARATED** | FITS, **INCONSISTENT** with star counts (2.10 +- 0.05) | FITS, **INCONSISTENT** (2.02 +- 0.03) | **DOES NOT FIT**, CONSISTENT (2.53 +- 0.16) |
| canonical, bulge Li | **ROUND SEPARATED** | FITS, **INCONSISTENT** (2.03 +- 0.03) | FITS, **INCONSISTENT** (1.91 +- 0.04) | FITS, CONSISTENT (2.41 +- 0.11) |
| alt, bulge V | **ROUND SEPARATED** | FITS, **INCONSISTENT** (2.16 +- 0.05) | FITS, **INCONSISTENT** (2.05 +- 0.03) | **DOES NOT FIT**, CONSISTENT (2.76 +- 0.15) |
| alt, bulge Li | **ROUND SEPARATED** | FITS, **INCONSISTENT** (2.06 +- 0.03) | FITS, **INCONSISTENT** (1.95 +- 0.03) | **DOES NOT FIT**, CONSISTENT (2.60 +- 0.18) |

V3 reads ROUND SEPARATED at E2 as well, so it carries neither "(bulge dependent)" nor DEPENDS ON THE ERROR ADOPTED.
At E2 the exact field reads FITS on canonical with both bulges and DOES NOT FIT on alt with both; its V1 on
canonical with bulge V therefore DEPENDS ON THE ERROR ADOPTED. Star counts: 2.64 +- 0.13 kpc.

**No reading both fits the 43 rows and sits inside the star counts' 2 sigma, except the exact field on the canonical
footing (bulge Li at E1; both bulges at E2).** (`RKZ5.lean`.)

## Controls: READY

C1 the family at R_d 2.64 with bulge V is bit-identical to RKZ3's stored tables for corner H3. C2 the stellar column
is 33.21 to 33.22 on all sixteen variants (line 1 % of 33.06). C3 flux and circulation: worst 0.019 % (line 1 %).
The halo route reproduces RKZ3's stored H tables on H3 to 0.006 % (line 0.5 %), so the halo is built. C4 RKZ4's
chi-squared values are reproduced (difference 0). MUTATE (reversed radii) fails the data-path control, as it must.

## Numbers

Smallest chi-squared on the R_d grid, the grid value it sits at, the parabola's R_d and error, and z against
2.64 +- 0.13. Fit line: chi-squared at most 72.0 (p 0.0027, 42 degrees of freedom).

| case | RM-v | RM-phi | exact field | round minus exact |
|---|---|---|---|---|
| E1 canonical V | 44.3 at 2.2; 2.10 +- 0.05; z -3.8 | 36.0 at 2.0; 2.02 +- 0.03; -4.6 | 72.9 at 2.64; 2.53 +- 0.16; -0.5 | -36.9 |
| E1 canonical Li | 36.1 at 2.0; 2.03 +- 0.03; -4.5 | 46.7 at 2.0; 1.91 +- 0.04; -5.4 | 70.1 at 2.4; 2.41 +- 0.11; -1.4 | -34.0 |
| E1 alt V | 41.6 at 2.2; 2.16 +- 0.05; -3.5 | 36.7 at 2.0; 2.05 +- 0.03; -4.4 | 92.4 at 2.64; 2.76 +- 0.15; +0.6 | -55.7 |
| E1 alt Li | 37.8 at 2.0; 2.06 +- 0.03; -4.4 | 41.8 at 2.0; 1.95 +- 0.03; -5.1 | 91.6 at 2.64; 2.60 +- 0.18; -0.2 | -53.8 |
| E2 canonical V | 35.8 at 2.2; 2.12 +- 0.05; -3.7 | 29.8 at 2.0; 2.03 +- 0.04; -4.5 | 60.7 at 2.64; 2.54 +- 0.16; -0.5 | -31.0 |
| E2 canonical Li | 30.1 at 2.0; 2.04 +- 0.03; -4.5 | 37.3 at 2.0; 1.92 +- 0.04; -5.3 | 58.7 at 2.4; 2.42 +- 0.11; -1.3 | -28.6 |
| E2 alt V | 34.0 at 2.2; 2.17 +- 0.05; -3.3 | 30.8 at 2.0; 2.06 +- 0.03; -4.3 | 77.2 at 2.64; 2.77 +- 0.15; +0.6 | -46.4 |
| E2 alt Li | 32.0 at 2.0; 2.07 +- 0.03; -4.3 | 33.7 at 2.0; 1.96 +- 0.04; -5.0 | 76.6 at 2.64; 2.61 +- 0.17; -0.1 | -44.6 |

The chi-squared on the whole grid (1.6, 1.8, 2.0, 2.2, 2.4, 2.64, 2.9, 3.2 kpc), canonical, bulge V, E1:
RM-v 621, 153, 45, 44, 77, 126, 179, 231; RM-phi 392, 81, 36, 64, 110, 166, 220, 271; exact field 777, 304, 145, 90,
73, 73, 81, 94. The other seven cases are in `rkz5_stage2.out`.

### Information, no word: Newton on the baryons alone, and the predicted halo

| case | Newton, no extra pull | predicted halo (best of four masses) |
|---|---|---|
| E1, bulge V | 36.1 at 1.8; 1.85 +- 0.02; z -6.0 | 42.0 at 2.2; 2.22 +- 0.05; -3.1 |
| E1, bulge Li | 42.0 at 1.8; 1.80 +- 0.02; -6.4 | 40.3 at 2.0; 2.08 +- 0.03; -4.2 |
| E2, bulge V | 30.5 at 1.8; 1.86 +- 0.02; -5.9 | 35.2 at 2.2; 2.22 +- 0.05; -3.0 (MARGINAL by the same line) |
| E2, bulge Li | 33.7 at 1.8; 1.81 +- 0.02; -6.3 | 34.4 at 2.0; 2.08 +- 0.03; -4.2 |

**Newton's gravity on the stars and gas alone fits the 43 rows as well as any reading does** (chi-squared 31 to 42),
with a disc of 1.8 kpc. The halo fits as well (34 to 42) at 2.1 to 2.2. So with the scale length free the rows do not
tell a modified pull from a halo or from none; they fix a combination of extra pull and scale length. The more extra
vertical pull a model adds, the longer the disc it needs: Newton 1.8, RM-phi 1.9 to 2.1, RM-v 2.0 to 2.2, the halo
2.1 to 2.2, the exact field 2.4 to 2.8.

### Information, no word: what the short disc costs

At a fixed local column a shorter disc is a heavier one. Stellar mass and circular speed at R0 of the variant at
each reading's lowest grid point (`RKZ5_FIELD_README.md`, `rkz5_stage1.out`):

| | lowest grid point | stellar mass (1e10 Msun) | circular speed at R0 (km/s) |
|---|---|---|---|
| RM-v, canonical / alt, bulge V | 2.2 | 5.60 | 223.9 / 229.3 (law in the plane) |
| RM-phi, canonical / alt, bulge V | 2.0 | 6.38 | 236.6 / 242.0 |
| RM-v and RM-phi, canonical / alt, bulge Li | 2.0 | 5.52 | 225.5 / 230.9 |
| exact field, canonical / alt, bulge V | 2.64 | 4.70 | 204.8 / 210.0 (exact field) |
| exact field, canonical, bulge Li | 2.4 | 4.23 | 200.3 |
| exact field, alt, bulge Li | 2.64 | 3.84 | 196.0 |
| Newton, bulge V / Li | 1.8 | 7.70 / 6.83 | 218.8 / 207.8 (Newton) |

No rotation word is formed here; the rotation rows belong to gate G12 and are not read in this lane.

### Arithmetic added after the result, no word

Against the review value printed beside the star counts in the criteria (2.6 +- 0.5 kpc), the same R_d values sit at
z = -0.9 to -1.4 for the round readings, -0.4 to +0.3 for the exact field, -1.5 to -1.6 for Newton and -0.8 to -1.0
for the halo. The frozen word uses 2.64 +- 0.13 and is not changed by this line.

## The two readings of this result, at equal strength

**For the law's round readings.** With one number left free, both round readings describe all 43 rows on both
footings, both bulges and both error sets (chi-squared 30 to 47 for 42 degrees of freedom). RKZ4's "no model gives the
slope" was a statement at R_d 2.64; it does not hold once R_d is free. The disc they need, 1.9 to 2.2 kpc, is inside
the review's range, and its stellar mass is 5.5 to 6.4e10.

**Against.** (1) The scale length they need is 3.3 to 5.4 errors below the star-count measurement the record
adopted before this lane (2.64 +- 0.13), which is the frozen comparison: INCONSISTENT in all eight cases. (2) The
fit is not theirs alone: Newton with no extra pull and the predicted halo fit the same rows equally well with their
own short disc, so V3's ROUND SEPARATED says only that the round readings beat the disc-hugging one, each at its own
best disc; it is not a preference for the law over a halo or over no modification. (3) The agreement with 2.15 +-
0.14 tests nothing: that is the dynamical value of the rows' own source. (4) The disc-hugging reading is the one the
record can produce from a field equation, and it is the one that fits worst: it agrees with star counts but does not
fit on alt (chi-squared 77 to 92) nor on canonical with bulge V at the table's errors (72.9 against 72.0). (5) The
round readings remain shapes chosen by hand: at P9 no static solution of the action yields the law in galaxies, and
no equation of the record produces a round reading.

**What decides it is outside these rows:** the disc's true scale length (star counts, where the adopted measurement
and the review differ in their errors by a factor of four) and the rotation curve (224 to 242 km/s at R0 under the
law for the round readings' discs, 205 to 212 at 2.64 with bulge V).

## By-hand expectation: mostly wrong

Right: the round readings sit near 2.0 to 2.2. Wrong: V3 was guessed NOT SEPARATED and reads ROUND SEPARATED in every
case; the exact field was guessed to need the shortest disc (1.8 to 2.0) and needs the longest (2.4 to 2.8); Newton
was guessed near 2.1 and sits at 1.8; "every reading lands 2 to 4 errors below star counts" holds for none of them
(the round readings 3.3 to 5.4 below, the exact field inside 1.4).

## Limits

- The criteria's limits stand: one source, formal errors, equilibrium estimates; a one-parameter family chosen by
  hand (single exponential, one scale length for all stars, local column fixed at 33.06, McMillan's gas); not blind in
  the strict sense.
- The grid is coarse (0.2 to 0.3 kpc); R_d and its error come from a parabola through three grid points, and the
  errors quoted (0.03 to 0.18) are smaller than the grid step. No fit was run between grid points.
- The builder's notes (`RKZ5_FIELD_README.md`): a first build had a sign error in the halo route, found by the
  control, fixed, and the whole build re-run with no tolerance changed; the record's `baryon_profile` returns zero
  baryon mass inside 5 kpc and was kept as it is; bulge V is held at corner H3's mass at every R_d (MWH1's own Valenti
  rule would subtract an R_d-dependent disc mass, not computed); the variant Li at 2.64 is not corner H1, whose disc
  is Lian's measured shape.
- The 112 field tables (98 MB) are not committed. `rkz5_field.py` rebuilds them in about 380 s; their sha256 are in
  `rkz5_fields/manifest.json`.
- A vertical row is never read as support for form B (decision 2026-11-24b). This lane forms no word under that
  decision's rule and changes none: RKZ4's words at the census corners stand as written.

## Files

`RKZ5_CRITERIA.md`, `RKZ5_NOTE_1_TIMESTAMP.md`, `rkz5_field.py`, `rkz5_field.out`, `RKZ5_FIELD_README.md`,
`rkz5_fields/manifest.json`, `rkz5.py`, `rkz5_stage1.out|json`, `rkz5_stage1_MUTATE.out`, `rkz5_stage2.out|json`,
`rkz5_make_lean.py`, `RKZ5.lean` (exit 0), `RKZ5_MUTATE.lean` (planted "RM-v inside the star counts' 2 sigma", exit 1),
`RKZ5_lean.out`, `RKZ5_MUTATE_lean.out`.
