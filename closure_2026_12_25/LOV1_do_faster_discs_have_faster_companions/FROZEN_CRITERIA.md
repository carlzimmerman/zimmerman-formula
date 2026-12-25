# LOV1: at equal ordinary mass, do discs that turn faster also have faster companions?

2026-12-25. TEST lane. Information only; adopts nothing; no gate word moves. kappa = 1/2, 5.41 and L* are FITTED. Footings canonical / alt, never pooled. Cold dark energy, never a particle.

## Why this can tell two worlds apart
- **The law on ordinary matter alone:** a lone disc's outer speed and its companions' speeds are both set by the ordinary mass. A disc that turns faster than the forecast does so by error (line width, tilt, star mass, distance). Its companions know nothing of the first two and share only the errors in mass. So almost no link.
- **Ordinary halos:** a disc that turns fast for its ordinary mass sits in a heavier or denser halo, and that halo moves the companions. So a clear link.

Not asked here: a theory whose cold dark energy differs from galaxy to galaxy by its own history. It could show a link too. The record has no forecast of that size, so it gets no word.

## What was seen before this page
Counts; the shuffled reading (leftovers dealt out at random among hosts of like mass, so the true pairing was never used); the made-up skies below. **No real leftover has been set beside its own companions' speeds.** The settings were picked on shuffles and made-up skies for the best power: lone to 500 kpc, window 800 km/s, sharpened leftover, lean floor.

## Data
- Hosts and companions: CGS1's list (FASHI and ALFALFA hydrogen discs with atlas star masses; every galaxy with a measured redshift). Lone: no galaxy within 500 kpc and 1,000 km/s with more star mass than 0.5 dex below the host's ordinary mass. Companions 30 to 300 kpc out, within 800 km/s, farther than 3 arcmin from the host (outside the radio beam). Ordinary mass 10^9 to 10^11.5.
- Turning speeds: the five sets of RFS1 (radio line width at a fifth of the peak), distances 20 to 300 Mpc from the stream map. **Leftover d** = log speed less the law's forecast, less a smooth run with ordinary mass, gas share, tilt and distance, as RFS1 made it; its error s is the measured scatter of like discs. Leftovers beyond 3 errors are left out.
- 4,213 companions round 2,724 hosts, out of 9,466 lone discs with a leftover speed.

## Reading
CGS1's likelihood: companions' line-of-sight speeds are a bell curve of width s0 x 10^(level + c x gas share + **b** x z) with 25 km/s of error, over a flat floor of strangers. s0 is the law's own width at that ordinary mass and distance from the host. z = d x (0.045 / s)^2, so a well-measured leftover counts for more. A free level for each 0.2 dex of ordinary mass. The floor is free in 3 rings x 3 steps of mass x 3 thirds of d (cut at -0.02, +0.02).

**b is the answer.** Error of b: the largest of 200 shuffles, 200 draws of hosts, 200 draws of 40 Mpc cubes.

## Forecasts, from four simulated boxes read by the same program (`lov1_sky.py`)
Simba, TNG100, TNG300, EAGLE: their own galaxies, companions, strangers and infall. Two worlds in each:
- **halos:** each disc's speed from all matter inside 30 kpc (Simba) or the peak of its own curve (TNG, EAGLE), companions as they move;
- **law:** disc speed and companions' speeds reset to the law on ordinary matter alone.

Errors of 0.12 dex in stars, 0.06 dex in gas; noise in the disc's speed so that the whole scatter is a real host's; pairs weighted to the real sample's mass and distance mix. Forecast = mean of the four boxes. Its error = their spread and half the change between star-mass errors 0.08 and 0.16, in quadrature.
First looks: halos about +0.65 (0.56 to 0.71), law about +0.13 (0.03 to 0.17), error of b about 0.18. **Power about 2.9 errors: a clear word in about three of four cases.**

## Checks, all must pass before the word
1. Shuffled leftovers read 0 within 3 standard errors of their mean.
2. Made-up speeds on the real hosts, places, leftovers: b of 0 and 0.6 put in, read back within 0.06 (mean of 40).
3. Companions' speed rises with the host's ordinary mass, more than 5 errors.
4. Sabotage: real speeds times 10^(0.4 z) must move b by 0.25 to 0.45. Only the change is printed.
5. In every box the halo world reads higher than the law world by more than 0.25.

## Words, each footing on its own (misses in errors, both errors in quadrature)
- **THE DISC KNOWS ITS HALO:** halos within 2, law beyond 2. Counts against the law on ordinary matter as the whole story of a lone galaxy.
- **THE DISC DOES NOT KNOW IT:** law within 2, halos beyond 2. Counts against ordinary halos as four simulations make them. Halos with less scatter at a given ordinary mass would slip through, and this is no proof of the law.
- **CANNOT TELL:** both within 2. **NEITHER:** both beyond 2.
- "strict" when the losing side misses by more than 3.
- **FRAGILE** if any counted row changes the word.

## Counted rows (20), each with its own forecast where the boxes can follow it
Plain leftover; lone to 300 kpc; lone to 1 Mpc; lone cut 0.3 dex below; window 600; window 1,000; companions 30 to 200 kpc; 100 to 300 kpc; beam 4 arcmin; beam 5 arcmin; no neighbour inside 3 arcmin; line width at half height; leftovers out to 5 errors; tilt above 55 degrees; leftover error below 0.05; no gas share beside it; thirds cut at 0.03; floor the same for all thirds; floor by ring and finer mass; crowded hosts count less.
Shown, not counted (too few): ordinary mass below and above 10.4; FASHI hosts; ALFALFA hosts.

## Second program
Written blind by another agent from this page and the raw lists, before it sees any number of ours beyond this page.

LOV1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
