# BLW3 RESULT: does the window law contain "no external field effect"?

| member | canonical | alt |
|---|---|---|
| **L**, sharp balls, Newton below 24 pc (the lane's word) | **CONTAINS IT AT A PRICE** | **CONTAINS IT AT A PRICE** |
| **P**, sharp balls of all sizes | **DOES NOT** (the Sun: 2,516 times over the limit; wide binaries) | **DOES NOT** (3,041 times) |
| **S**, Gaussian windows, Newton below a width L | **CONTAINS THE RULE**; discs argued, not fitted | the same |

**The price of L.** (1) "By its tide only" is **false** for sharp balls: a neighbour takes a small share off a system's own pull, of first order in size over distance. (2) The three outer star clusters are **lost at 24 pc**: they need a cut of 103 / 114 pc (49 / 55 without Pal 14). By SYN17's line (90 pc) that reads **G6 LOST**. No neighbour does this; the sharp edge does. (3) The Sun passes only because other stars are in its balls.

2026-12-22. Information only; adopts nothing; moves no gate word. Rules `../FROZEN_CRITERIA.md` (0bf01b267b), `CANDIDATES.md` (11bc71d7ba, alone, first), programs and mocks before the real fit (708744ee43), `DEPARTURES.md` (nine). kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. **No blind repeat yet: a favourable word does not count before one.**

## In plain words

Form B says a galaxy does not notice an even pull from outside. Its action says the opposite. The window law does better than the action: a perfectly even outside pull does nothing at all inside a galaxy. What is left comes from big balls that hold the galaxy and its neighbour together. Such balls serve both, so each gets a little less. For dwarfs near a big galaxy this is a few per cent or less, where the ordinary outside-field effect is 20 to 70 per cent.

The trouble is the hard edge of the balls. A small body and its centre always lie in almost the same balls, but a hard edge can fall between them, however large the ball. That leaves a steady pull toward the centre. It would show in the Solar System if the Sun were alone, and it makes three far star clusters move too fast. **Windows with a soft edge remove both**, and turn the leftover into a tide. So the soft window is the one to carry forward; its rotation curves are BLW1's question.

## (a) The proofs, and what breaks

- **Momentum: TRUE.** The energy does not change when everything is moved together (Lean: `no_force_on_the_whole`). By numbers, force and counterforce agree to 1e-6. For two points the force is Q(m1+m2) - Q(m1) - Q(m2), Q(m) = Int_0^m (the law's pull of m' at that distance) dm'. In the deep regime this is the known (2/3) sqrt(G a0) formula.
- **A composite body falls as one: TRUE to tidal size.** Split in two halves, it falls the same within 0.2 per cent at a split of 0.02 of the distance, 1 per cent at 0.1, 5 per cent at 0.3. A heavy body does fall slower than a feather (0.82 at a tenth of the neighbour's mass, 0.57 at equal masses). That follows from momentum with this force law.
- **A far neighbour acts by its tide only: FALSE AS WORDED for sharp balls.** The loss grows as (d/D)^1.14 (canonical; alt 1.13). It stays below (3/4) d/D however heavy the neighbour (Lean: `loss_bounded`), and dies for an even pull.

| change of the system's own mean pull (canonical; alt within 0.002) | window law | outside field put in the law |
|---|---|---|
| equal masses 1e11, 200 kpc apart, at 20 / 40 kpc | -1.7 / -4.1 per cent | -0.3 / -1.2 |
| 1e10 beside 1e12 at 200 kpc, at 10 / 20 kpc | -1.5 / -3.4 | -1.8 / -21 |
| dwarf 1e6 at 80 kpc from a 6e10 galaxy, at 0.2 / 1 kpc | -0.1 / -0.5 | -2.7 / -71 |
| dwarf 1e8 at 80 kpc from 1e11, at 2.7 / 8 kpc | -1.2 / -3.8 | -23 / -72 |
| galaxy 5e10 with four others at 150 to 300 kpc, at 15 / 40 kpc | **-3.4 / -10.8** | -0.3 / -2.7 |
| same outside pull, neighbour moved from 200 to 12,800 kpc | -3.4 falls to -0.05 | -21 stays at -17 |

- **The worst case is a crowd, or gas.** In a group of similar galaxies the loss is larger than the ordinary effect. An even medium also counts: a tenth of the pull at 4/3 a is lost when a ball of ten scale lengths a of the medium weighs as much as the system.
- **A star inside its galaxy:** its own balls change its fall by 3e-15 m/s^2 (P), 1e-17 (L), against about 1e-10. Nothing.
- **S:** the loss goes as (d/D)^2.06, 0.4 per cent at d/D 0.05 against 1.7 for sharp balls.

## (b) Real discs (SYN15's test): NO POWER, both footings

Sharp balls bend a disc the **other way**, toward its neighbours: a far neighbour of the disc's own mass pushes the disc at 4 disc lengths 16 per cent more than at its middle, one of ten times the mass 4 per cent (Lean: `less_disc_more_push`). For a neighbour of the disc's own mass the bend is 0.2 to 0.4 of the AQUAL one, for a hundred times the mass 0.02 to 0.04.

| 3,073 discs, nearest mass beyond 60 disc lengths | canonical | alt |
|---|---|---|
| bend found over forecast, neighbours only | -0.16 +- 0.57 | -0.17 +- 0.56 |
| 0.55 over the error (3 needed) | 1.0 | 1.0 |
| with the mean ordinary matter in the balls | -0.58 +- 1.11, 0.5 | the same word |
| all discs, forecast NOT SAFE for near neighbours | +0.20 +- 0.18 | +0.20 +- 0.17 |

The test that rules out form B's action says nothing against this law, and nothing for it. S: push at the rim 0.4 per cent lower than in the middle for a neighbour at 60 disc lengths; no fit was made.

## (c) The Sun

| extra pull at Mars, limit 3.72e-14 m/s^2 (the record's) | canonical | alt |
|---|---|---|
| L, Sun alone: (3/4) sqrt(G M a0)/L | 1.13e-13, FAILS by 3.0 | 1.24e-13, FAILS by 3.3 |
| L, with 0.10 Msun/pc^3 around it (5,800 Msun in a ball) | 2.4e-16, 152 times below | 2.7e-16, 136 times below |
| S, Sun alone | 8e-21 | 9e-21 |

Both hand estimates hold (1e-13; 3e-16). Alone, L would have to be 73 / 80 pc. The uneven part over Saturn's distance is 2e-30 s^-2 against 5.2e-27: Cassini (G1) is untouched.

## (d) Clusters, binaries, dwarfs

| | canonical | alt | form B's rule (SYN17, EFR1) |
|---|---|---|---|
| least L, sharp balls (Pal 4, Pal 14, NGC 2419) | **103 pc, G6 LOST** | **114 pc, G6 LOST** | 28.4 / 29.2, L* MUST MOVE |
| the same without Pal 14 | 49 | 55 | 20.8 / 21.8 |
| least width, Gaussian windows | 34.1, L* MUST MOVE | 36.5, L* MUST MOVE | same word |
| what the Milky Way in the balls changes | -0.06 pc | -0.07 pc | |
| wide binaries at 20,000 AU, P / L | 1.44 / 1.00001 | 1.49 / 1.00001 | 1.62, 1.68 / 1.00 |

"The balls inside a cluster smaller than L* are Newtonian" is true and does not help: the larger balls hold the whole cluster and pull it together. At 24 pc Pal 4 comes out at 1.73 km/s against 0.88 seen (form B's screen 1.34).

**Rows 35 to 37.** P gives form B's word in every class. L gives the word of form B screened at 24 pc in every class: the ultra-faints FAIL HIGH there too, by less (+0.09 against +0.50). The host moves the class medians by +0.02 (ultra-faints, M31), +0.01 (classical) and +0.06 dex (Coma's gas); worst single dwarf +0.13 (Bootes III). DF2, DF4, NGC 147 and IC 1613 stay LOW.
**One warning, alt, L:** the ultra-faints pass alone and fail with the Milky Way in the balls (+0.064 to +0.091, line 0.087). It is a hair's breadth, but it is a neighbour changing a word. With the longer cuts the clusters want, the ultra-faints fail on both footings (post hoc).

## Checks

One mass gives the law to 2e-5. The closed form for a Plummer sphere agrees with 2,500 separate points to 3 per cent. With the law switched off by the cut, the clusters return D10's Newton values, and with no cut they return SYN17's values within 2 per cent. Newton's ring stiffness comes back within 1 per cent; the push on a disc agrees with 2,000 separate points to 0.3 per cent. MUTATE (`blw3_a.py`, deep constant 1/2): the point-mass, two-body and Sun controls fail, exit 1. Lean: six statements, exit 0, standard axioms; the twin fails on all six.

## What could be wrong

- **The gas around hosts** is from memory (PROVISIONAL). Doubled, it adds 0.01 dex for the ultra-faints and 0.02 for Coma.
- **S rests on one window shape,** its H is a fit good to 0.2 per cent, and its discs and binaries were not run.
- **L means different lengths** for a ball's radius and a Gaussian's width; 34 and 103 pc are not the same ruler.
- **Discs with near neighbours,** where the signal would be largest, need a forecast with the full geometry. They could give this test power.

Expected before: L at a price 0.55; discs NO POWER 0.45; least L moves up 0.7, but not by a factor of four.

Files: `blw3_lib.py`, `blw3_a.py` (a, c), `blw3_disc.py`, `blw3_push.py`, `blw3_run_push.sh`, `blw3_fit.py` (b), `blw3_bodies.py` (d), `blw3_smooth.py` (S), `blw3_extra.py` (post hoc), `BLW3.lean`, `BLW3_MUTATE.lean`, `compile.sh`.

Termination line: BLW3; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
