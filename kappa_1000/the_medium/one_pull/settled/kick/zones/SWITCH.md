# Does a quicker switch let galaxies keep their zones? (27 December 2026)

**No. NO SWITCH IS QUICK ENOUGH, by the lines fixed beforehand, on both footings and in two new programs that agree, FRAGILE. A switch that answers at once keeps the heart of a galaxy right, and clusters stay right too. But the outer disc still loses the law. Gas discs in clusters should then turn about 18 per cent slower than those outside, and they do not. The way out left open on [the zones page](README.md) is closed, unless the cold dark energy a galaxy has driven out comes back whole. [It does not](BACK.md), run the same day: 2 to 4 per cent of it is back inside 30 kpc.**

**Added the same day:** [a zone that travels with its galaxy](travel/README.md) lets the discs pass, but its edge pushes too hard on the gas of clusters if the switch reads ordinary matter. Read from all matter, it [failed at first](../weigh/README.md), with model galaxies far too wide. [With galaxies of measured size](../weigh/real/README.md) nothing fails in both programs, but it is not clean either: STRAINED or CANNOT TELL, fragile, and about one galaxy in six loses its one steady pull to the push of the switch (no vote). [A switch that weighs a whole closed surface at once](../weigh/smooth/README.md) stops that: FOUND by its lines, fragile, and not local.

**Yesterday's program one was wrong here.** It said the zone follows the galaxy. Its own grid had carried the zone along.

Lines first: [LINE_SWITCH.md](LINE_SWITCH.md) (630be9e91b). Not reviewed by a second reader. Information only; adopts nothing; no gate word moves; kappa = 1/2 and 5.41 FITTED; footings never pooled.

## The numbers

| canonical / alt | Z1, share of a cluster with the law on (safe under 0.40) | Z2, pull at the half-light radius, dex | Z3, line width of gas discs in clusters, dex (read: +0.001 +- 0.022) | word |
|---|---|---|---|---|
| 20 million years, program one | 0.007 / 0.007 | -0.147 / -0.167 FAIL | -0.113 / -0.122 FAIL | FAIL |
| program two | 0.000 / 0.001 | -0.149 / -0.171 FAIL | -0.108 / -0.118 FAIL | FAIL |
| 2 million, one | 0.015 / 0.016 | -0.027 / -0.028 PASS | -0.097 / -0.104 FAIL | FAIL |
| two | 0.007 / 0.008 | -0.040 / -0.044 PASS | -0.096 / -0.104 FAIL | FAIL |
| 0.2 million, one | 0.023 / 0.025 | -0.004 / -0.005 PASS | -0.084 / -0.089 FAIL | FAIL |
| two | 0.012 / 0.013 | -0.005 / -0.008 PASS | -0.085 / -0.090 FAIL | FAIL |
| **at once, one** | **0.023 / 0.025 SAFE** | **-0.004 / -0.005 PASS** | **-0.084 / -0.089, 3.9 / 4.1 errors FAIL** | **FAIL** |
| **two** | **0.012 / 0.013 SAFE** | **-0.005 / -0.007 PASS** | **-0.085 / -0.090, 4.0 / 4.2 errors FAIL** | **FAIL** |

Pull at once against the same galaxy alone, mean of 10^10.5, 1e11 and 10^11.5 Msun, 2 to 1 Mpc from the centre:

| dex, canonical / alt | half-light radius | 10 kpc | 20 kpc | 30 kpc |
|---|---|---|---|---|
| program one | -0.004 / -0.005 | -0.094 / -0.097 | -0.234 / -0.248 | -0.285 / -0.307 |
| program two | -0.005 / -0.007 | -0.106 / -0.112 | -0.241 / -0.261 | -0.313 / -0.346 |

A small galaxy (1e10 Msun) loses 0.43 to 0.47 already at 10 kpc.

- **FRAGILE by two rows** ([rest_sum.out](rest_sum.out)):
  - **All the cold matter back at once**, as if the law had never been on: Z3 is then only -0.04 dex, 1.8 / 1.8 to 1.9 errors, and everything PASSES in both programs. This is the row that matters. In [my runs of galaxies whose law goes off](refill.out) only 0 to 0.6 of it is back inside 30 kpc after 1 to 4 billion years ([back.out](back.out)), and that much is already in the main rows. Those galaxies are alone. **Run since, inside a cluster: [0.02 to 0.04 of it is back](BACK.md), and the discs then miss by 4.4 to 4.9 errors. This row is answered.**
  - Only one in two of the 52 discs really inside its cluster (I count three in four): 2.6 / 2.8 errors, STRAINED.
- **All other rows at once keep the word**, Z3 3.4 to 4.7 / 3.6 to 5.1 errors off: kick 200 and 350, clusters of 1e14 and 10^14.5, slower and faster falls, no cold matter back, steps and places twice as fine. Z1 is SAFE and Z2 PASSES in every one of them.
- **Lone galaxies and clusters do not mind** a quicker switch ([quick_alone.out](quick_alone.out)). It just does not help.

## Why speed does not help, by hand

- The kick pays for lighting a place only up to a cold pull of 0.05 to 0.06 a0. In a cluster it is 0.15 to 0.6.
- So a place lights only where the galaxy's own pull, turned against the cluster's, beats it. That is a patch in front of the galaxy.
- The galaxy then flies down a lit tube at most half as wide as that patch is long. At 1.5 Mpc from the centre that is 14 kpc for 1e11 Msun and 4 kpc for 1e10 ([by_hand.out](by_hand.out)). Both programs find the same.
- **No switch time enters.** What sets the tube is the price of lighting, not the speed.

## What was wrong yesterday

- **Program one** kept the switch on a grid moving with the galaxy and mixed neighbouring cells at each step. A quick switch filled a half-mixed edge cell up again, so the zone rode along. With nothing allowed to light, 0.85 to 0.98 of it still travelled with galaxies of 1e11 Msun and more; none should ([dragged.out](dragged.out)).
- Its paths gave it away: the zone stayed at the same 0.985 all the way and left no lit trail, though a lit place cannot go dark.
- **Program two** had its places at rest, but put the pull together place by place. For a quick switch that made the heart's loss too large (-0.031 instead of -0.005).
- **At 20 million years** program one dragged too, less. Mended, a galaxy of 1e11 Msun has lost half its zone 4.75 Mpc from the centre (not 4.3) and all but 1 per cent by 4 Mpc. The words stay. I expected the old row to be too kind ([line page](LINE_SWITCH.md)). It was too harsh: by 0.01 dex at the half-light radius and 0.07 at 30 kpc. I have not traced why.

## Known answers

| | program one, mended | program two, new |
|---|---|---|
| nothing may light: the zone stays behind (to 0.02) | 0.002 | under 0.001 |
| alone: the law inside, ordinary gravity outside (3 per cent) | 0.4 per cent | 0.1 |
| law off beside a cluster (2 per cent) | 0.1 in the worst tenth | by construction |
| lit ball in an even pull, exact answer, at 0.5 and 1 a0 (3 per cent) | 1.1, 0.3 per cent | 0.5, 0.1 |
| the same at 0.1 a0 | **5.3, outside my line** | 2.6 |
| both on the same still picture (0.02 dex, [still.out](still.out)) | 0.012 at worst | |

The miss at 0.1 a0 halves each time the cells are halved (2.7, then 1.4), so it is the coarse edge of the ball. It matters only at the start of the fall; where I read, the cluster pulls with 0.3 to 0.7 a0.

## What it means

- **This clock, as it is written, fails at any switch time:** right for lone galaxies and clusters, wrong for the discs inside clusters. Two things could still have changed that. The cold matter would have to come back whole; [it does not](BACK.md). Or lighting would have to cost less; but the price comes from the energy, not from my hand, and a cheaper one should light the clusters too and make them too light (by hand, not run).
- What the test does not reach: early galaxies, which I read only at the half-light radius. With a quick switch they are right there.
- **No win for ordinary halos** beyond the plain fact that a galaxy which brings its halo keeps its speed.
- kappa is not derived.

## Weak spots

- 52 discs, and my own error of 0.02 for distances and stripped gas is most of the total.
- Straight falls only. Yesterday's program two let galaxies pass from the side, with the same result at 20 million years.
- One round smooth cluster that does not grow; one assumed equation for matter that is not round ([LINE_ZONES.md](LINE_ZONES.md), point 5).
- Not blind: I knew the discs and yesterday's numbers.

## Files

`dragged.py` (the fault), `rest_one.py test | dark | run`, `rest_two.py test | dark | run`, `still.py`, `by_hand.py`, `quick_alone.py`, `back.py`, `rest_sum.py` (grades, [rest_sum.out](rest_sum.out)). Known answers: [rest_one_test.out](rest_one_test.out), [rest_two_test.out](rest_two_test.out). Runs outside git in `_external_data/kick_zones`.
