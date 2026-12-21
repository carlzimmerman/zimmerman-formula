NOT EVALUABLE

No data on disk can tell a law that ends between 28 and 61 a0 from one that never ends. Information only. kappa = 1/2 is
FITTED. Nothing here supports or excludes an end.

## 1. SPARC

Points above each acceleration (175 galaxies, 3391 points; the footings are separate readings):

| footing | quantity | > 28 | > 40 | > 54 | > 61 | highest |
|---|---|---|---|---|---|---|
| canonical | measured pull, all points | 35 (12 galaxies) | 17 | 11 | 8 | 205 |
| canonical | measured pull, velocity error < 10 % | 18 (7) | 9 | 4 | 2 | 75 |
| canonical | pull of the baryons (M/L 0.5, 0.7) | 29 (10) | 12 | 5 | 4 | 78 |
| alt | measured pull, all points | 25 (10) | 13 | 6 | 5 | 170 |
| alt | measured pull, velocity error < 10 % | 13 (6) | 5 | 2 | 1 | 62 |
| alt | pull of the baryons | 18 (7) | 6 | 3 | 1 | 65 |

All 11 points above 54 a0 (canonical) sit in the inner 0.5 kpc of five bulge galaxies: UGC 2953, 5253, 6786, 6787, 9133.
Once the mass-to-light ratios are fitted, one fitted-curve point is left above 54 a0 on canonical and none on alt.

Delta chi^2 = chi^2(X) - chi^2(no end); positive means the end fits worse:

| footing, shape | 28 | 40 | 54 | 61 | expected if X = 54 is true |
|---|---|---|---|---|---|
| canonical, sharp | +1.95 | +1.54 | +0.23 | 0.00 | 0.01 (0.1 sigma) |
| canonical, smooth | -3.22 | -1.28 | -0.55 | -0.39 | 0.04 (0.2 sigma) |
| alt, sharp | +1.72 | +1.62 | 0.00 | 0.00 | 0.01 (0.1 sigma) |
| alt, smooth | -1.52 | -0.41 | -0.08 | -0.02 | 0.04 (0.2 sigma) |

- With no non-circular term, or 10 km/s, no entry in this range exceeds 3.23 in size. The line was 9.
- Even X = 28 is out of reach: if the law never ends, SPARC is expected to disfavour it by only 0.2 to 0.3.

**One preference outside the range, with its degeneracy first.** The smooth end is preferred at X = 8, the grid edge, by
28.3 (canonical) and 13.8 (alt). None of 300 mocks reached that, so p is about 0.003 or less. It is degenerate with
mass-to-light: doubling those priors removes it (+0.8 and +5.4 at X = 8). It comes from bulge galaxies (NGC 7331, 7814, 891
lead), and the algebraic law used here ignores the exact field of a disc. It is not a detection of an end.

## 2. Closed forms (Lean: `SHO4.lean`, 7 theorems, no sorry, standard axioms; every mutated twin fails)

Premises, which Lean does not certify: x mu(x) = y, mu = x/(1+x) while the law is on, mu = 1 from X upward.
1. Law on: extra pull = x/(1+x) of a0 (`extra_on`), a fraction 1/x of the baryons' pull (`extra_fraction`), always below a0
   and at least X/(1+X) of a0 beyond X (`extra_bounds`).
2. Above the end the extra pull is zero (`extra_off`). The baryons' pull rises by X/(1+X) of a0 while the total stays at X
   (`jump_size`). In a rotation curve this is a short stretch with V^2 = X a0 r.
3. Where the baryons' pull is below X^2/(1+X), the total pull is the same with or without an end (`same_outside`). So in a
   round system only tracers inside the end radius can see it. That a lens is blind when its Einstein radius lies outside
   the end radius follows from this plus Gauss's law; that step is not certified.
4. Raising mass-to-light by 1/x gives exactly the same pull (`mass_to_light_mimic`): 3.6 % (0.015 dex) at 28 and 1.9 %
   (0.008 dex) at 54. Stellar mass-to-light is known to about 0.1 dex.

## 3. Other systems (forecast only; g/a0 given as canonical / alt)

| system | size | g/a0 | signal | precision today | needed for 3 sigma | removed by the 22 pc screen? |
|---|---|---|---|---|---|---|
| Compact elliptical M32, half light | 110 pc, 4e8 Msun (assumed) | 50 / 42 | 2.0 / 2.3 % | 14 % (M/L 1.4 +- 0.2, van den Bosch and de Zeeuw 2010, via the SPLASH paper) | 0.7 / 0.8 % | no |
| Relic compact galaxy, like NGC 1277 | 1.2 kpc (Comeron et al. 2023); 6e10 Msun inside (assumed) | 63 / 52 | 1.6 / 1.9 % | about 10 % (assumed) | 0.5 / 0.6 % | no |
| ATLAS3D at half light, on disk (258) | kpc | median 3.7 / 3.0, max 48 / 40; 3 / 2 above 28 | 2 to 3 % for those | about 6 % (assumed) | about 0.7 to 1 % | no |
| SLACS lenses, on disk (74) | Einstein radius 4.1 kpc | median 12.6 / 10.4, max 29 / 24 | none outside the end radius | - | - | no |
| Milky Way, inner 100 pc | 3.9e8 Msun (Sormani et al. 2020) | 59 / 49 | 1.7 / 2.0 % | 26 % (+-1e8); nuclear disc total 10 % (Sormani et al. 2022) | 0.6 / 0.7 % | no, at 4 to 5 screening lengths |
| Massive globular cluster | 4 pc, 3e5 Msun (assumed) | 29 / 24 | 3.4 / 4.0 % | about 10 % (assumed) | 1.1 / 1.3 % | **yes** |
| Stars near the Sun | 1000 AU, 1 Msun | 64 / 53 | 1.5 / 1.8 % | not needed | 0.5 / 0.6 % | **yes** |

The two places where the pull is easiest to calculate are the two the adopted screening makes Newtonian. The literature
values came from search summaries and abstracts, not from the papers' tables. Rows marked assumed are typical round numbers.

## 4. Plain answers

**Does anything on disk constrain X?** No. SPARC reaches the right accelerations with a few points, but its power is 0.1 to
0.2 sigma. ATLAS3D has 3 galaxies above 28 a0 and none above 54, and needs mass-to-light 6 or more times better.

**What single measurement would?** A cold gas disc (ALMA CO) in a compact, massive early-type galaxy, mapped across the
radius where the pull crosses X: about 1.0 to 1.2 kpc for 54 a0 in the example used (1.2e11 Msun, half-light radius 1.2 kpc). A
sharp end is a local feature of 3.7 to 3.8 km/s on 430 km/s, and a smooth stellar mass model cannot copy it.

| end | velocity error per 50 pc ring for 3 sigma (59 rings, mass-to-light with two gradients and black hole free) |
|---|---|
| sharp, X = 28 | 4.0 km/s canonical, 3.8 alt |
| sharp, X = 54 | 2.1 km/s canonical, 2.0 alt |
| smooth, X = 28 | 1.2 km/s canonical, 1.1 alt |
| smooth, X = 54 | 0.36 km/s canonical, 0.29 alt |

Present ring velocities are good to roughly 5 to 10 km/s once warps and non-circular motion are included (assumed). That is
2 to 5 times too coarse for a sharp end at 54 and 15 to 35 times for a smooth one. The estimate is linear, assumes independent
rings and a round galaxy, and is optimistic for both reasons. No such target was identified here.

**Does "no end at all" already conflict with data?**
- Without screening, yes, badly: a constant extra pull of a0 would turn Saturn's perihelion by about 6,300 (canonical) or
  7,600 (alt) mas per century, while the ephemerides allow of order 1 mas (assumed).
- With the adopted screening, no conflict was found. The record already passes the planets, and everything denser and smaller
  than about 22 pc is Newtonian anyway.
- The only conflict left is with the reading under test, not with data: with no end, Delta is infinite and kappa = 0.

## 5. Checks
- `sho4.py`: 15/15 pass. Injecting X = 28 with errors and priors shrunk by 50 is recovered in 93 to 100 % of draws.
- Mutation (end removed from the fitted model): the recovery fails in all four cases and the script exits non-zero.
- Not in the budget: the exact disc field, and any gradient of the disc's mass-to-light ratio.
- The record's "SPARC to 62 a0" is the alt footing with a 10 % velocity-error cut; canonical reaches 75 with the same cut.
- Departures, including one control that failed on its first draw, are in `DEPARTURES.md`.
