# DWP1, second program written blind: report

2026-12-22. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. The third component is cold dark energy throughout.

**Read:** FROZEN_CRITERIA.md, data/links.tsv, dwp1_halo.json (form B's theory table), and five clarifications passed on with the task. **Not read:** the first program, its output, the departures log, any real speed.

## Answer
- **By the stop rule of section 5: NO POWER on both footings.** The best voting P3 is 0.13 (canonical) and 0.17 (alt); the rule needs 0.5.
- **But check 7(f) fails.** L1 with doubled speeds is told from L1 at 3 errors in only 65 of 100 lists on both footings; the criteria ask for 90 and say that otherwise the measure is dead and the lane is **NOT EVALUABLE**. Which of the two words stands is for the lane to settle by its own text. Either way the real speeds are not scored.

## Table (main row; 20,000 null lists, 4,000 test lists)
| X over Y | canonical P3 | canonical P2 | alt P3 | alt P2 |
|---|---|---|---|---|
| L1 over H | 0.034 | 0.266 | 0.034 | 0.223 |
| H over L1 | 0.073 | 0.327 | 0.063 | 0.281 |
| L0 over H | 0.134 | 0.453 | 0.170 | 0.488 |
| H over L0 | 0.107 | 0.405 | 0.096 | 0.405 |
| L1 over B | 0.019 | 0.125 | 0.042 | 0.192 |
| B over L1 | 0.006 | 0.100 | 0.024 | 0.182 |
| L1 doubled over L1 | 0.654 | 0.916 | 0.653 | 0.923 |

Five other runs (another way of filling the starting distances, a window twice as wide, each half of the orbits, the sideways motion set in one step) keep the word; the voting P3 move by up to about 0.04. The largest voting P3 in any run is 0.19.

Expected spread of dV in km/s, no strangers (pure orbits / with mass scatter and speed errors):

| | 0-30 kpc (8 links) | 30-100 (11) | 100-250 (4) | 250-700 (10) |
|---|---|---|---|---|
| L0 canonical | 42.6 / 43.9 | 33.2 / 43.4 | 23.9 / 38.6 | 24.1 / 26.6 |
| L1 canonical | 37.9 / 39.4 | 26.0 / 38.2 | 16.4 / 34.4 | 18.9 / 22.0 |
| B canonical | 37.4 / 39.1 | 22.1 / 35.7 | 16.2 / 34.4 | 18.9 / 22.1 |
| L0 alt | 44.5 / 45.8 | 35.3 / 45.0 | 25.4 / 39.5 | 25.4 / 27.8 |
| L1 alt | 39.2 / 40.6 | 27.9 / 39.5 | 17.1 / 34.8 | 19.0 / 22.1 |
| B alt | 39.0 / 40.7 | 22.4 / 35.9 | 16.1 / 34.3 | 18.9 / 22.1 |
| H (no footing) | 54.9 / 58.8 | 30.5 / 42.7 | 18.6 / 36.1 | 18.7 / 22.9 |
| N (no footing) | 9.5 / 13.9 | 10.6 / 29.8 | 17.9 / 35.1 | 22.1 / 24.9 |

The second number in two of the bins is mostly three links with speed errors of 45 to 80 km/s.

## What was built
- `dwpb_orbit.c`: orbits in x and y, adaptive fifth-order steps, pull from one table per link and model. `dwpb_pull.py`: the five pulls. `dwpb_orbits.py`: 16,000 orbits per link and model. `dwpb_score.py`: speed curves, likelihood, power. `dwpb_check.py`, `dwpb_extra.py`: checks. All output in `dwpb.out`.
- **Checks.** The integrator agrees with scipy (tolerance 1e-10) to 0.03 kpc and 0.4 km/s after up to a few dozen passages, and to 0.01 km/s before the first. Energy without expansion is kept to 5e-5 of the depth of the well or better. A pair of 4.731e12 Msun reads -109.25 km/s at 770 kpc (wanted -109.3). L0 far out gives (G M a0)^(1/4) to 0.1 per cent. Lists drawn directly from the orbits follow the tabulated curves. Orbit noise alone makes a mean G of 0.03, against 2.3 between L1 and H.

## Choices the criteria leave open
1. **Largest distance and its time** depend on the sideways motion, which is set by them. Solved by repetition (up to 12 rounds). For eta above about 0.7 one orbit in ten to seven never settles; the last round is used. One round only gives the same word.
2. **Today's distance:** orbits within 6 per cent of the wanted distance (12 per cent tried).
3. **Starting distances** from 1 kpc up to where today's distance passes 1.3 Mpc.
4. **Form B's pull** = ordinary matter plus both tabulated cold masses; the law is not added again. Table read with log mass linear in log b.
5. **Speed scales** multiply the model's speed before the speed error is added. Priors are in natural log.
6. **Cut at 250 km/s:** the model's curve, errors included, is cut and normalised first; the strangers are added after.
7. **Doubled speeds:** the model's speeds doubled, errors and strangers not. Doubling the errors too gives 0.69 to 0.70.
8. **f** has equal weight from 0 to 0.5 in the likelihood, in 26 steps; A runs over 3.2 prior widths either way.

## What looks wrong or unfair in the criteria
1. **7(f) cannot be met by this list.** Even with no strangers in the doubled lists it reaches only 0.79 to 0.80; 9 in 10 needs speeds about 2.5 to 3 times L1's. The free share of strangers soaks up fast pairs. If the check is what decides, the forecast could not have said NO POWER.
2. **7(a) mixes two histories.** The second pair (5.815e12, 82.4 km/s sideways) reads -109.3 only if its sideways motion is constant from the start; run back that way it was closest 13.80 Gyr ago, exactly right. With the growing sideways motion of section 4 it reads -113.0. That is the history, not an error in the integrator.
3. **"Fill the plane evenly"** should read "fill space evenly" (already logged).
4. **The mass scatter is too small for L1 far out and for N.** There speed goes as the square root of mass, so 0.1 dex is 0.12, not 0.06. This makes L1 and N look sharper than they are, so the true power is probably lower still. Not tested here.
5. **Every model has today's full pull from redshift 20.** Real halos of this size grew several-fold since. H and B pairs then turn round too early. Not tested here.
6. **No friction** between halos. It would be expected to remove or slow close pairs in H and B more than in L0 or L1. The close links carry most of what separates H from L1, so this hits the very place the test looks.

## Attacks on the test itself
1. **It does not test what the title asks.** Beyond 250 kpc L1, B and H expect 19, 19 and 19 km/s, and plain Newton 22: there the leftover expansion and first infall set the speed, not the law. L1 against H is decided inside 100 kpc, where H is *faster*. Only L0, the law with no edge and no outside pull, stands apart far out, and L0 is nobody's full theory.
2. **L1 and B are nearly the same prediction** for these pairs. No list of this size separates them.
3. **The pairs were picked by people.** Presumably a companion was linked to a primary because it is near and not too fast (the paper was not read for this program). The way links were chosen is not in any model; a flat floor of strangers does not describe it, since true strangers were removed by speed (three links thrown out at 254 to 417 km/s).
4. **Links are not independent.** 17 of the 33 share seven primaries; NGC 4214 alone has four. Companions of one primary also pull each other and feel the same group. The far ones sit in real groups that no two-body orbit describes.
5. **Distances along the line of sight are hardly known.** The errors of the distance differences are 85 to 1,056 kpc, typically about 380: larger than most separations. Twelve links have none.
6. **All relative strengths hang on halo masses for tiny galaxies.** The Moster relation is used down to 1e5 Msun of stars, far below where it was measured, and it decides how fast H is in close pairs.
