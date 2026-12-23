# XCP1: light against speeds round X-ray centres. Frozen criteria

Written 2026-12-23, before the light signal of any cluster was printed or fitted here and before any spread of speeds of the sky's clusters was seen here.
Information only; adopts nothing; no gate word moves. kappa = 1/2, 5.41 and L* are FITTED. No footing enters. "Cold" means cold dark energy, never a particle.

## Why

PRH1 weighed the same halos by speeds and by bent light and found S' = 1.42 +- 0.18: more pull on companions than on light. Halo pressure or a slip between the two potentials would do that. So would hosts that are not the true centres of their halos, and the sky showed signs of it. Here **no galaxy is chosen as a centre**: places are taken from the X-ray centre, speeds from the median of the cluster's own galaxies.

S = pull on galaxies / pull on light = (1 + 3w)/(1 + 1.5w). Form B and ordinary cold dark matter both say S = 1.

## Not blind to the record

Two older lanes measured each side alone, on other samples and with other methods: speeds of eRASS1 clusters +0.105 +- 0.077 dex above the standard forecast (CLD05; the same code read pointed clusters +0.096 +- 0.059 too high), light 0.91 +- 0.04 of the forecast (WFI17). If both held on the same clusters, ln S' would be about +0.33 +- 0.18; with CLD05's own zero point about +0.11 +- 0.23. Published values for a few rich clusters scatter round 0 (Sartoris and others 2014).

## Data

- eRASS1 clusters (Bulbul and others 2024): chance of being false below 0.1, X-ray mass given, redshift 0.05 to 0.32, X-ray fit centre on KiDS or DECADE sky; the lighter of two that overlap is dropped. M200 from M500 with concentration 4. 447 clusters.
- Galaxies: DESI DR1 BGS catalogue, measured redshifts only.
- Light: KiDS-Legacy and DECADE, 10 rings from 0.1 to 2 X-ray R200; **only source bins that show no surplus of sources near clusters** (counts seen before this page: the nearer bins hold up to 4.6 times too many, which are members): KiDS z_B 0.71 to 1.14 and DECADE's last bin; below redshift 0.2 also KiDS 0.58 to 0.71 and DECADE's third bin. 25 random points per cluster taken off.

## Method (`xcp1_fit.py`, `xcp1_data.py`)

All in units of the X-ray mass (R200X, V200X), so the X-ray mass itself drops out. The cluster's speed: fullest window of +- V200X, then the median of the galaxies within 2 V200X. At least 8 such galaxies inside R200X. Each cluster counts by 1 / (light noise + 3/n + 0.35^2), the same on both sides. NFW fit to the light from 0.2 to 1.5 R200X (concentration free by 0.15 dex, bending of strong fields included); isotropic Jeans equation with the galaxies' own number profile; speeds in five rings from 0.1 to 1 R200X fitted by the spread light asks for times sqrt(S), a lognormal mixture, a flat floor.

**Zero point S0**: 30 simulated twins for each cluster, of like X-ray mass (0.10 dex scatter), with the X-ray centre 40 kpc off in each direction, redshift errors and star-mass limits as on the sky, thinned to the sky's number of galaxies; UniverseMachine and TNG300 (centres moving as their cores do); S0 = geometric mean. From `forecast_*.out`: **0.993 +- 0.028 and 1.025 +- 0.034**. S' = S_sky / S0.

**Error E of ln S'**, taken in ln S' and nowhere else, the root of the sum of squares of:
- chance: jackknife over 40 groups of clusters (expected 0.05 to 0.07);
- boxes: the two jackknife errors averaged and divided by sqrt 2, and half the difference of the two;
- 0.05 for shape calibration and source distances;
- 0.07 for how truly galaxies trace the matter's speeds (3.5 per cent in speed);
- root mean square of the shifts of ln S0 for X-ray scatter 0.05 and 0.20 dex, centre error 0 and 80 kpc, star-mass noise 0.20 dex, half of UniverseMachine's lost galaxies removed.

Expected E about 0.11.

## Words

| word | rule |
|---|---|
| DIFFERENCE SEEN | abs(ln S') at least 3 E and the same sign on KiDS and on DECADE alone |
| HINT | 2 to 3 E (or 3 E without the same sign) |
| NO DIFFERENCE | below 2 E and E at most 0.12 |
| CANNOT TELL | anything else |

Second word, for PRH1's gap: **GONE** if ln S' is below 0.15 with NO DIFFERENCE; **STAYS** if ln S' is at least 0.25 and at least 2 E; else **OPEN**.

w is reported from ln S' and ln S' +- E, with no word of its own.

FRAGILE if the first word changes in any of: light from 0.35 R200X; light only to 1.0 R200X; concentration free by 0.30 dex; speeds inside 0.7 R200X; the third source bins left out everywhere; light corrected for any surplus of sources; at least 15 galaxies; clusters with a redshift from colours left out; UniverseMachine alone; TNG300 alone; lighter half and heavier half of the clusters; below and above redshift 0.15. (Twins get the same cut where it applies to them.)

## Checks

1. Cross signal over the 10 rings: p above 0.01.
2. Random points: root mean square of their signal below a third of the light's error.
3. NFW fit of the light: p above 0.001.
4. KiDS and DECADE: ln S' within 2.5 errors of each other.
5. Planted truth 0.7 (twins as noisy as the sky): read as 0.71 and 0.71 of S0. Done.
6. Planted bend in the new shear loop: mass back at 0.995 (KiDS) and 0.999 (DECADE). Done.
7. Reported, no line: which side is off, from light mass over X-ray mass and speed over V200X, sky against twins.

If 1, 2 or 3 fails the word is CANNOT TELL; if 4 fails, FRAGILE.

A second program is written blind from this page by another worker (own stacking, middle of the cluster, light fit, Jeans step, speed fit). AGREES if its ln S' lies within 0.12 of ours with the same first word.

## Not claimed whatever comes out

- NO DIFFERENCE does not choose between form B and ordinary cold dark matter; both predict it.
- These are clusters and rich groups, not lone galaxies. GONE says that the method finds no gap where the centres are known; it does not prove what made PRH1's gap round lighter hosts.
- My guess before reading: NO DIFFERENCE 0.6, HINT 0.25, DIFFERENCE SEEN 0.08, of which pressure or slip perhaps 0.02.
