# EIM2 RESULT: the 8 Re points are MEASURED (6 of 7 galaxies, both readings); NGC 4649's 8 Re point sits just past the end of its data

Criteria bc0bb77b16, inputs and departures 1-2 07bbd11729 (both committed alone, before any re-graded number). NOT
BLIND. Canonical / alt, never pooled. kappa = 1/2 FITTED. Adopts nothing. **EIM1's frozen word (NOT EVALUABLE) and
G10d's word (FAILS) are not changed.** The frozen expectation (MEASURED or MIXED) was right; the guess that NGC 4649
would be EDGE was wrong by 0.1 kpc (it reads EXTRAPOLATED).

Controls: K0 (EIM1's rows reproduced to 5e-5), K1 (planted reach 3 Re) PASS; MUTATE (inverted inequality) changes 21
of 21 points; Lean `EIM2.lean` exit 0, `EIM2_MUTATE.lean` exit 1.

## How far the X-ray data reach (pixel reads of Humphrey et al. 2006 Figs 2 and 3; kpc)

| galaxy | 8 Re | inner edge of last bin | FRAME (lower bound, graded) | EQ2 outer edge (read error) | 8 Re word |
|---|---|---|---|---|---|
| NGC 720 | 24.8 | 60.1 | 98.5 | 117 (115-120) | MEASURED |
| NGC 1407 | 35.2 | 64.1 | 95.1 | 101 (98-104) | MEASURED |
| NGC 4125 | 26.4 | 31.6 | 44.0 | 46.5 (45-48) | MEASURED |
| NGC 4261 | 27.2 | 125 | 191 | 199 (191-208) | MEASURED |
| NGC 4472 | 32.0 | 44.3 | 60.6 | 62.7 (61-65) | MEASURED |
| NGC 4649 | 25.6 | 16.1 | 23.3 | 24.9 (24.2-25.5) | EXTRAPOLATED (by 0.1 to 2.3 kpc) |
| NGC 6482 | 27.2 | 50.7 | 84.9 | 96 (94-99) | MEASURED |

Row words: 2 Re MEASURED (7 of 7), 4 Re MEASURED (7 of 7), **8 Re MEASURED (6 of 7, readings A and B alike)**. In the
six measured galaxies 8 Re lies inside even the inner edge of the last bin, so the word does not depend on departure 1.
The paper's own text agrees: no data "outside ~50-100 kpc", profiles "out to ~10R_eff".

## The row on measured points only (INFORMATION; line 0.15 dex)

| row (stars only) | D all 21 points | D measured points | 8 Re mean, six measured galaxies | at the last measured radius (FRAME, 7 to 56 Re) |
|---|---|---|---|---|
| Kroupa | +0.210 / +0.189 | +0.196 / +0.175 | +0.297 / +0.268 | +0.461 / +0.426 |
| G (central measured alpha) | +0.084 / +0.065 | +0.068 / +0.049 | +0.196 / +0.169 | +0.366 / +0.332 |
| C (measured gradient) | +0.142 / +0.122 | +0.126 / +0.107 | +0.251 / +0.222 | +0.414 / +0.380 |
| C + Humphrey's own gas | +0.140 / +0.120 | +0.124 / +0.105 | +0.245 / +0.216 | +0.375 / +0.341 |

- Dropping the one extrapolated point lowers each mean by 0.014 to 0.016. The 8 Re mean stays above the line in every
  row on both footings, and the offset keeps growing to the last measured radius. **The outward growth is in the data,
  not in an extrapolation of the fitted halo.**
- Per galaxy at 8 Re, row C, canonical (no gas): NGC 720 +0.59, 4472 +0.48, 1407 +0.27, 4125 +0.08, 4261 +0.08,
  6482 +0.01 (and 4649 +0.51, extrapolated). Three of the six measured galaxies are within 0.08 of the law at 8 Re; the
  mean is carried by NGC 720, 4472 and 1407.

## The hot-gas flag from EIM1 is settled in size

Gas inside 8 Re from Humphrey et al.'s own density profiles (Fig. 3, axis 1e-25 g/cm^3) is 0.15 to 0.72 e10 M_sun,
0.08 to 0.88 % of the fitted mass there, and 0.1 to 1.4 % inside 100 kpc (the paper: "<~1% ... within 100 kpc").
EIM1's gas column as read is 7 to 28 times larger (2.1 to 13.3 e10, 1.9 to 15.7 %). EIM1's "gas / 10" reading is
within a factor 0.4 to 1.4 of Humphrey's own. Gas moves D by 0.003 and the 8 Re mean by 0.006: it does not matter
here. EIM1's rows with gas "as read" (+0.055 / +0.037, +0.111 / +0.091) should not be quoted; its stars-only rows
stand.

## Limits (stated, not graded)

- M_obs is the fitted NFW + stars model, not the data points. Inside the data range it interpolates; the paper says
  its mass points "at the innermost and outermost radii, are rather sensitive to the parameterized models adopted".
- NGC 4472's X-ray gas is disturbed outside 6' (25.7 kpc) by the paper's own statement; its 8 Re point (32.0 kpc) is in
  that zone and is one of the three that carry the mean.
- NGC 4261: temperature points at 15 to 25 kpc and a density point near 11 kpc were ignored by the authors; 8 Re is
  27.2 kpc.
- NGC 720 has the largest offset, no measured stellar mass function (alpha = 1) and the lowest stellar mass-to-light
  ratio of the seven (0.35 against 0.83 to 1.3).
- NGC 1407, 4261, 4472 and 4649 are group-scale systems; baryons of the group outside the galaxy are not in M_b. The
  last measured radii (60 to 191 kpc there) are group radii.
- Hydrostatic equilibrium is assumed by the source.
- Source read: the arXiv preprint as rendered at ar5iv; radii are pixel reads (1 px = 1.5 to 2.8 %); the density
  axis exponent is read from a blurred label and checked against the paper's "<~1 %" statement.
