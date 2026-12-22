# OMW1 FROZEN CRITERIA: does one form B field fit the Milky Way at every distance?

Written 2026-12-22, committed alone, before any program of this lane exists. TEST lane. INFORMATION ONLY: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED.
The footings (canonical a0 = 9.36e-11, alt 1.13e-10 m/s^2) are never pooled.

## 1. Question

The repository has weighed the Milky Way in a dozen separate lanes, each at its own distance and each with its own word. Put together: is there one form B field that fits from the Sun's circle to 220 kpc? If not, at which distance does it break, and which single change would mend it?

## 2. Known before freezing (this is a synthesis, not a blind test)

Every input below except the Sagittarius row was known. By hand, measured speed over form B canonical: about +5 % at 12 to 17 kpc, +8 % at 20, +7 % at 32, +3 % at 50 with large scatter between methods, +6 % at 80 (DESI), -11 % at 100, -9 % at 222.
**Expectation:** the measured curve falls faster than form B's flat one; canonical LEANS or FAILS on shape, alt LEANS or PASSES. SGT1's first fits of form B's field to the stream have been seen (both footings can make the stream); its fits of free curves have not.

## 3. Rows, one per method and sample

In the disc's plane:
- **D1** MGR1's 17 ring speeds, 8.5 to 17.4 kpc, with their full table of errors (`closure_2026_12_21/MGR1_milky_way_gate_rescore/mgr1.json`, "rings": R, V, C). Gaia DR4 Cepheids and giants.
- **D2** 217.9 +- 2.8 km/s at 20 kpc (Cepheids, arXiv:2612.31334), 3 km/s for streaming added.
- **D3** 214.9 +3.4 -3.6 km/s at 20 kpc (bar resonances, arXiv:2612.25297), 3 km/s for streaming added.

In the halo (mass inside r, written as speed):
- **H1** Orphan-Chenab stream: (2.85 +- 0.10)e11 Msun inside 32.4 kpc (arXiv:2211.04495).
- **H2** DESI DR2 halo stars: log10 M = 11.4095 +- 0.0261, 11.6537 +- 0.0390, 11.8032 +- 0.0565 inside 30, 50, 80 kpc, correlations 0.05 (30-50), 0.19 (30-80), 0.47 (50-80) (NIM2, from arXiv:2611.05518 and its companions).
- **H3** halo stars at 30 to 160 kpc with DR4 motions: 169.5 +- 3.0 km/s at 50 kpc (arXiv:2612.27403).
- **H4** NGC 5466 stream: (4.59 +0.48 -0.37)e11 inside 50 kpc (arXiv:2611.02653).
- **H5** Sagittarius stream: SGT1's own three numbers. For any field: the lowest chi^2 over the dwarf and the Cloud, from SGT1's map for free curves (TF), with the field replaced by the TF curve nearest to it between 15 and 100 kpc.
- **H6** star speeds at 80 to 120 kpc: 151 +- 14 km/s at 90 kpc (FHS2, by its rules).
- **H7** 48 satellites: (12.4 +- 1.6)e11 inside 221.6 kpc (arXiv:2612.23194).

Uneven errors are used on the side the model lies on. Not used, because they share stars with a row above or have no usable error: arXiv:2612.00171, 2611.15560, FHS1, RAW1, the older masses collected in PLT1, the escape speed, the pull toward the disc. The last is another direction, not another distance.

**Methods disagree by more than their errors** (at 50 kpc 169.5 to 199 km/s). So every halo method gets one further independent error tau in ln V, the same size for all (H2's three radii share theirs; H5 gets none, SGT1 has its own). tau is the value at which the free curve of section 4 has chi^2 equal to its degrees of freedom; 0 if it is already below. It is found once, from the free curve, and used for every model.

## 4. Models

- **B canonical, B alt**: spherical law with the census ordinary matter and Rule 6 (FHS1's field) for the halo rows; in the plane the adopted round reading RM-v (ordinary matter's disc pull plus the round cold cloud). Star mass 5.43e10 Msun with its error of 10.5 per cent as a prior; nothing else free.
- **NFW2** (rival, like for like): the same ordinary matter with the same prior, plus an NFW halo with free mass and concentration.
- **FREE**: smooth curve through 6 free values at 10, 20, 35, 60, 100, 220 kpc (natural cubic in ln r); in the plane the same extra disc pull as the others.

## 5. Words, per footing

Best fit over the star mass. Three numbers:
1. **LEVEL and SHAPE:** multiply the model speed by A (r / 30 kpc)^b and fit A and b. **SHAPE HOLDS** if |b| <= 2 errors, **SHAPE LEANS** 2 to 3, **SHAPE BREAKS** beyond 3; the same three words for the level (ln A).
2. **OVERALL** chi^2 of the unchanged model with its probability p for the number of data: FITS p >= 0.05, STRAINED 0.0027 to 0.05, DOES NOT FIT below.
3. **Against the rival:** difference in chi^2 + 2 x (free numbers) between form B and NFW2. LEVEL WITH IT within 6, WORSE or BETTER beyond.

Lane word, per footing: **ONE FIELD FITS** if shape, level and overall all hold; **BREAKS** if shape or level breaks or overall does not fit; else **STRAINED**.
FRAGILE if the word changes in any of: leaving out any one row; tau = 0; tau doubled; FHS2 without its doubtful K giant (131 +- 13); the flattened reading PD in the plane.
Where it breaks: measured over model speed in three zones (8 to 20, 30 to 60, 80 to 230 kpc).

## 6. What would mend it (information)

One change at a time, one free number each: (a) an outside pull of e a0 (the law's one-dimensional formula); (b) the cold cloud ends at r_end; (c) the star mass free, no prior; (d) a0 free (the same as kappa); (e) extra ordinary gas in a round cloud, density ~ r^-1.5 out to 250 kpc. And the pairs a+c, b+c, a+d.
For each: gain in chi^2, best value and range, and whether the record allows that value (star mass within 10.5 per cent; outside pull 0.0127 / 0.0105 a0; hot gas up to 1e11 Msun inside 250 kpc; a0 within the footings' range).

## 7. Known answers and mistakes on purpose

- K1: my plane curve equals the sealed RM-v tables at five star masses within 0.5 km/s from 8 to 27 kpc. K2: my halo curve equals FHS1's field within 0.3 per cent. K3: 300 made-up sets of rows from form B alt give |b| > 2 errors in 2 to 8 per cent of cases, and the mean of b within 0.2 of its error. K4: a planted outside pull of 0.02 a0 is found within 2 errors on average.
- M1: halo masses x 1.5; M2: a0 x 2; M3: the disc rows' excess over the model with its sign flipped. M1 and M2 must raise chi^2 by more than 9; M3 must move b by more than its error.

If K1, K2 or K3 fails: NO VERDICT until explained. Order: this file alone; program and known answers; then the fits, once. Departures into DEPARTURES.md.
