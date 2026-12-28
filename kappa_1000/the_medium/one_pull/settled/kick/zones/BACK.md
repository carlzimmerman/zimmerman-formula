# How much cold matter comes back to a galaxy inside a cluster? (27 December 2026)

**IT DOES NOT COME BACK, by the lines fixed beforehand, on both footings and in two programs, FRAGILE on canonical. Where I read, only 2 to 4 per cent of what a galaxy without the law would hold is back inside 30 kpc. Alone it would be 16 to 30 per cent. So a clock whose switch answers at once still makes gas discs in clusters turn about 20 per cent too slowly, and they do not. The first weak row of [SWITCH.md](SWITCH.md) is gone. The second stays on canonical: if only one in two of the discs I count were really inside its cluster, I could not tell.**

"Cold matter" here is the cold dark energy that clumps, followed as pieces of a field. No particle is meant.

Lines first: [LINE_BACK.md](LINE_BACK.md) (ed2a11e769). Not reviewed by a second reader. Information only; adopts nothing; no gate word moves; kappa = 1/2 and 5.41 FITTED; footings never pooled.

## The numbers, switch answers at once

| canonical / alt | program one | program two |
|---|---|---|
| Z1, share of a cluster with the law on (safe under 0.40) | 0.032 / 0.033 SAFE | 0.015 / 0.016 SAFE |
| Z2, pull at the half-light radius, dex | -0.002 / -0.003 PASS | -0.004 / -0.006 PASS |
| **Z3, line width of gas discs in clusters, dex (read: +0.001 +- 0.022)** | **-0.095 / -0.100, 4.4 / 4.7 errors FAIL** | **-0.101 / -0.106, 4.7 / 4.9 errors FAIL** |
| pull at 10, 20, 30 kpc, canonical | -0.10, -0.31, -0.45 | -0.13, -0.33, -0.48 |
| cold matter back inside 30 kpc, share of never having had the law (10^10, 10^10.5, 1e11, 10^11.5 Msun), canonical | 0.04 0.04 0.03 0.03 | 0.03 0.04 0.02 0.02 |
| the same inside 100 kpc | 0.13 0.16 0.13 0.11 | 0.10 0.14 0.10 0.08 |

The discs miss by more than on SWITCH.md (3.9 to 4.2 errors), because there I had given the galaxy what comes back to one that is alone.

## The rows

The word stands in ten of the eleven rows on canonical and in all eleven on alt ([cold_sum.out](cold_sum.out)). Z1 is SAFE everywhere (0.06 at most).

| row | Z3, errors, canonical (program one / two) | Z3, errors, alt | back inside 30 kpc, both footings |
|---|---|---|---|
| 20 million years for the switch (Z2 fails too, 5.6 to 6.5 errors) | 6.2 / 6.2 | 6.7 / 6.7 | 0.03 to 0.05 |
| cold matter in a lit place feels nothing at all | 4.5 / 4.7 | 4.7 / 4.9 | 0.00 to 0.01 |
| no kick on it | 4.4 / 4.7 | 4.7 / 4.9 | 0.01 to 0.03 |
| no sideways speed | 4.4 / 4.7 | 4.7 / 4.9 | 0.02 to 0.05 |
| cluster of 1e14 Msun | 3.8 / 4.0 | 4.0 / 4.1 | 0.02 to 0.07 |
| cluster of 10^14.5 Msun | 4.9 / 5.1 | 5.1 / 5.5 | 0.01 to 0.03 |
| fall from rest at 3.5 Mpc | 4.5 / 4.7 | 4.7 / 4.9 | 0.00 to 0.02 |
| start with 600 km/s inwards | 4.4 / 4.7 | 4.6 / 4.9 | 0.02 to 0.12 |
| pieces, places and steps twice as fine | 4.4 / 4.7 | 4.6 / 4.9 | 0.02 to 0.04 |
| a long stay | 4.5 / 4.7 | 4.7 / 4.9 | 0.01 to 0.03 |
| **one in two discs really inside** (I count three in four) | **2.97 / 3.1: CANNOT TELL** | 3.1 / 3.3 | as the main row |

- **FRAGILE on canonical by that last row.** Program one lands just under my line of 3 errors, program two just over it. On alt both stay over it, but only just.
- **Two at once, no vote:** one in two inside *and* a cluster of 1e14 Msun gives 2.5 to 2.8 errors on both footings, STRAINED.
- **Quick falls bring the most back**, up to 0.12 inside 30 kpc and half inside 100 kpc for small galaxies. The discs miss by as much as before.

## Why it stays away

- **The tide.** The cold matter waits 100 to 300 kpc out. By hand, a galaxy of 1e11 Msun holds matter against the cluster's tide out to 435 kpc at the start of its fall, 136 kpc at 2 Mpc from the centre and 59 kpc at 1 Mpc ([tide.out](tide.out)). What waits outside that is pulled away.
- **With the law off everywhere** from the start, so that nothing but the tide acts, 0.03 to 0.13 is back inside 30 kpc on the same fall (canonical; alt 0.04 to 0.11).
- **A long stay is worse, not better.** After 2 to 4 billion years on a round orbit at 1.5 Mpc, law off everywhere, the share inside 30 kpc is 0.03 or less ([stay.out](stay.out)).
- **The old zone.** It stays at its place, and the cold matter in it feels only part of the cluster's pull. The galaxy falls on ahead of it. That takes the share from 0.03 to 0.13 down to 0.02 to 0.04.

## Known answers

| | program one | program two |
|---|---|---|
| (a) alone, law off: against `refill.py` | 8 of 8 | 8 of 8 |
| (b) alone, law on: against the kick's program | 7 of 8 | 6 of 8 |
| (c) a halo that is there stays there (at least 0.8 inside 30 kpc) | 8 of 8 (0.87 to 0.96) | 7 of 8 (0.77 to 0.92) |
| (d) a lit ball lets two thirds of an even pull through | 0.668 | 0.667 |

- **All four misses are at 1e10 Msun.** In (b) both programs hold 0.8 to 1.0 of the ordinary mass too little inside 100 kpc on alt (5.4 and 5.6 against 6.4); on canonical program two has 0.25 too much inside 30 kpc. That is 5 to 10 per cent of what such a galaxy holds there without the law. In (c) program two keeps 0.77, just under my line.
- **I changed how (b) is read after its first run.** The line page asked for one moment of the kick's program. That moment swings by a factor of two (0.45 to 1.16 for the same galaxy inside a billion years, [stay_on.out](stay_on.out)). I now take the mean of a billion years on both sides. At the single moment program one missed three of eight. Finer steps, grid and more pieces changed nothing.
- **Does the word hang on that small galaxy?** If 1e10 Msun alone had *all* its cold matter back, Z3 would be 2.8 to 3.1 errors off, at the edge between STRAINED and FAIL. So the smallest discs carry a third or more of the result. A tenth more or less there does not matter, all of it would.

## What it means

- **The way out through returning cold matter is closed for this clock.** Together with [SWITCH.md](SWITCH.md): at any switch time it is right for lone galaxies and clusters and wrong for the discs inside clusters.
- **No win for ordinary halos** beyond this: a halo that is there when the galaxy falls in stays (0.87 to 0.96 inside 30 kpc in program one), and such a galaxy keeps its speed.
- What is left would have to change the clock itself: a zone that goes with the galaxy, or a cheaper price for lighting that still leaves clusters dark. **Written the same day: [a zone that travels](travel/README.md).** The discs then pass, but the edge pushes too hard if the switch reads ordinary matter. Read from all matter, it [failed at first](../weigh/README.md), with model galaxies far too wide. [With galaxies of measured size](../weigh/real/README.md) nothing fails in both programs, but it is not clean either: STRAINED or CANNOT TELL, fragile, and about one galaxy in six loses its one steady pull to the push of the switch (no vote). [A switch that weighs a whole closed surface at once](../weigh/smooth/README.md) stops that: FOUND by its lines, fragile, and not local.
- kappa is not derived.

## Weak spots

- The galaxy brings its surroundings as if it had lived alone until the fall. That is kind to the clock.
- Straight falls, one smooth round cluster that does not grow. The long stay is the only other orbit.
- The pull on cold matter in a lit place comes from the clock's energy (point 3 of the line page), and that energy for matter that is not round is itself the assumption of [LINE_ZONES.md](LINE_ZONES.md), point 5. The simple reading is a row.
- The same 52 discs, with my own 0.02 for distances and stripped gas. How many of them are really inside decides the word on canonical.
- Not blind. One run (program one, 1e11 Msun, canonical) was seen for timing before the programs were committed.

## Files

`start.py` (starting state), `cold_one.py alone | even | halo | run`, `cold_two.py` (the same), `stay_on.py`, `stay.py`, `tide.py`, `cold_sum.py` (grades, [cold_sum.out](cold_sum.out)). Known answers: [cold_one_test.out](cold_one_test.out), [cold_two_test.out](cold_two_test.out). Runs outside git in `_external_data/kick_zones`.
