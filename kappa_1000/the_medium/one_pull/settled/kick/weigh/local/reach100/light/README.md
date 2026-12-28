# Small discs inside light clusters: could they test a reach of 100 kpc? (28 December 2026)

**Only half. ALFALFA has 14 such discs, far too few. The newer FASHI survey has 160 hydrogen sources there. With about 100 usable discs it would be a real test, about as sharp as the [55 discs of Virgo](../../virgo/README.md) were for a reach of 200 kpc (scaled by hand from the 64). Today 64 are usable.**

**Added the same day: tilts and star masses fetched from the Sloan catalogue. 64 discs are usable, not 75, and with these the test is weaker than first written here: HARD PRESSED about an even chance, RULED OUT one in four at best.** 47 of the 160 lie outside Sloan's pictures. [Below](#with-the-real-discs).

A count and a forecast, no test. **No line width of a disc in or near a cluster was opened.** Not reviewed by a second reader. Information only; adopts nothing; no gate word moves; kappa = 1/2 and 5.41 FITTED; footings never pooled.

## The count ([count.out](count.out))

Clusters with hot gas, 7e13 to 3.5e14 Msun in all, nearer than z = 0.06, Virgo left out. Inside 0.93 of the edge (r200) on the sky, within two spreads of the cluster's speed.

| | in clusters | discs or sources |
|---|---|---|
| **ALFALFA,** discs of 10^8.5 to 10^10.5 Msun with tilt and star mass | 7 | **14** |
| **FASHI,** hydrogen of 10^8 to 10^9.75 Msun, any tilt | 29 | **160** |
| with tilt and star mass on disk / tilt 45 to 85 degrees | | 50 / 33 |

6 of the 160 have another source within 3 arcmin, 18 are weak (signal under 7 times the noise).

## What the action says there ([model.out](model.out); two programs, a cluster of 2e14 Msun in all, edge 1.21 Mpc)

**A cliff, not a slope.** Program two, canonical, change of the pull at 15 kpc:

| galaxy | at 0.95 of the edge | 0.74 | 0.58 | 0.41 |
|---|---|---|---|---|
| 10^9.5 Msun | none | half left | a fifth left | a fifth left |
| 1e10 Msun | none | none | a third left | a quarter left |

So some discs should be far too slow and the others normal, as in Virgo.

## How sharp ([sharp.out](sharp.out))

Made-up samples from 4,450 far discs with their own scatter. KIND: one disc in two is truly inside. PLAIN: three in four. The words need both readings to agree.

| if the law is true, canonical / alt | ALFALFA, 15 discs | FASHI on disk, 33 | **FASHI, 75** | line |
|---|---|---|---|---|
| Reading one, ln odds over KIND | 0.5 / 0.6 | 1.6 / 2.1 | **4.9 / 5.7** | 4.5 |
| Reading one, over PLAIN | 1.4 / 1.7 | 5.2 / 6.3 | **15 / 17** | 4.5 |
| Reading two, slow discs: law, KIND, PLAIN (program one) | 1.0, 1.6, 2.2 / 1.0, 1.7, 2.4 | 2.7, 4.8, 7.2 / 2.7, 5.1, 7.9 | **6.1, 11.3, 17.7 / 6.1, 12.2, 19.4** | |

**With 75 discs, by hand from the two readings:** RULED OUT in 0.35 to 0.5 of cases if the law is true, HARD PRESSED in about 0.85. If the action is true, odds over KIND are about -4 / -6 when KIND holds, near the line for SEEN (-4.5), and -11 / -14 when PLAIN holds, far past it.

(One of the 15 ALFALFA discs drops out with the other scale of star masses: 14 in the count, 15 here.)

## With the real discs

([pictures.out](pictures.out), [real.out](real.out).) NASA-Sloan Atlas and SDSS DR17 pictures, only sky places sent.

| of the 160 sources | |
|---|---|
| tilt and star mass now known (redshift within 300 km/s, within 2 arcmin) | 95 |
| **usable tilt, 45 to 85 degrees** | **64**, of these 56 with only one galaxy that fits, 17 clusters |
| a galaxy in the pictures, but no redshift | 17 |
| a galaxy with a fitting redshift, not in the atlas | 1 |
| outside the pictures | 47 |

Checked on 43 discs that were on disk already: axis ratio -0.02, half of them within 0.02; star mass +0.06 dex, half within 0.09; the same call on tilt for 39.

| 64 real discs, if the law is true | canonical | alt | line |
|---|---|---|---|
| Reading one, ln odds over KIND | 3.3, line reached in 0.21 | 3.6, in 0.25 | 4.5 |
| Reading one, over PLAIN | 10.9, always | 12.4, always | 4.5 |
| Reading two, slow discs: law, KIND, PLAIN (program one) | 5.0, 8.3, 12.7 | 5.0, 8.8, 13.8 | |
| chance of 5 or fewer under PLAIN | 0.0035 | 0.0011 | 0.00135 |

**By hand from both readings: HARD PRESSED in about 0.45 / 0.6 of cases, RULED OUT in 0.2 / 0.25 at most.** Weaker than with stand-ins, because the discs are fewer and heavier: 9 of the 64 are above 10^10.5 Msun, where little is lost.

With only the 56 that have one galaxy that fits, a little weaker still: 2.9 / 3.3 over KIND, line reached in 0.04 / 0.21.

**More discs would help most.** 65 sources still lack a tilt. If two in three are usable, as here, that would make about 105 in all.

## What could spoil it

- **The 75 are stand-ins.** I took half of the sources, each with the stars and tilt of a far disc with like hydrogen. Of the 50 that have both on disk, two in three have a usable tilt, so half is fair, if pictures exist for the rest.
- **The scatter is ALFALFA's.** FASHI's own, inside clusters, has to be measured on discs far from clusters first. [Last time](../../virgo/curves/RUBIN.md) an assumed scatter made a forecast far too rosy.
- **The clusters' masses.** Those known by name are from memory, the others from X-rays at the 30 per cent level or worse. One mass, 2e14, stands for all here. A cluster half as heavy moves the cliff inward by about a fifth.
- **Stripped gas** makes a line narrower and looks like the action. So few slow discs are the safer kind of answer.
- The light clusters of the grading of the [100 kpc page](../README.md) and this forecast come from the same programs, not from the solved field equations.

## Next, if wanted

Tilt and star mass for the 65 still missing from a picture survey that covers more sky than Sloan, FASHI's scatter far from clusters, the lines fixed, and only then the widths. No outcome is promised.

`light.py`: modes model, count, more, pictures, sharp. `pictures.py`: fetch, check.
