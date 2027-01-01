Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

# SWD1: do small satellites keep their halos on their way round the Milky Way?

**In plain words.** A small satellite galaxy is a handful of stars inside a large, heavy halo of cold charge (cold dark energy, never a particle). For 5 billion years it goes round the Milky Way, and whenever it comes near, the Milky Way pulls harder on its near side than on its far side. In simpler versions of this law that was the end of it: all cold charge shared one push, and the push of the Milky Way's halo drove the satellite's cold part away from its stars. In the law tried here every halo feels only its own push. We let a computer follow six satellites for 5 billion years, each once by itself and once on its orbit. **On its orbit each of them stays what it is by itself:** the weight inside its stars is the same within 1 per cent, its stars are as fast within 1 per cent, the cold charge sits on the stars all the time, and not one bit of it is lost. At the nearest point the halo is drawn out by 2 to 3 per cent and is round again afterwards. The same holds for a halo twice as wide, which the Milky Way can grip harder.

The program does notice when something goes wrong. Let the satellite's cold part feel the Milky Way's push too, and it is gone from its stars within 100 million years. Send the satellite four times closer to the Milky Way than it goes, and its stars fly apart and nearly half of its halo goes over to the Milky Way.

**The word.** By the letter of the page frozen before the runs: **CANNOT TELL**, because a known answer is missed. In a settled satellite alone the push has to carry the pull within 2 per cent in every shell; for four of the six it falls short in the shells near the stars, by 2.3 to 4.7 per cent in the worst one (K1 below). The small motion of the cold bits carries the rest, so these halos are in balance, but the page did not allow for that. Without this miss the word would be **KEEPS ITS WEIGHT**, for all six. (Two smaller misses, K2 for the wide halo and K3 on the tearing orbit, touch runs on which the word does not hang.)

**An ordinary halo** (same mass, gravity only, none of the law) does nearly the same as long as it is no wider than the list says: 0.006 to 0.016 dex less weight inside the stars, inside the lines, but worn from outside, up to 5 per cent of its mass pulled out into long tails. (The stars of bootes_1 end 5.2 per cent slower than alone, just outside the line of 5; in these runs that is hardly more than noise.) Twice as wide it does not do the same: an ordinary halo loses two thirds of its mass and half of the weight inside its stars, the halo of the law nothing.

## The table

In the host over alone, same draw, mean of the outputs at 4.6 to 5.0 billion years. Inside the lines means: -0.035 to +0.045 dex inside 4/3 Rh, star speeds within 5 per cent, densest calm place within 1 Rh of the stars at every output. All numbers come from `python3 -B grade.py` (and `table`, `parts`).

| satellite, draw | tide over own pull at the edge | inside 4/3 Rh, dex | inside 3 Rh, dex | inside the edge, dex | star speeds, host over alone | share calm | let go | densest place, farthest, Rh | ordinary halo: inside 4/3 Rh, dex | inside the edge, dex | star speeds | densest place, Rh |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| ursa_minor_1, 1 | 0.21 | +0.002 | +0.002 | -0.000 | 0.998 | 1.0000 | 0 | 0.22 | -0.013 | -0.021 | 0.975 | 0.51 |
| tucana_2, 1 | 0.20 | -0.000 | -0.000 | -0.000 | 0.998 | 1.0000 | 0 | 0.14 | -0.016 | -0.006 | 1.007 | 0.98 |
| bootes_1, 1 | 0.19 | +0.003 | +0.001 | -0.000 | 0.993 | 1.0000 | 0 | 0.19 | -0.007 | -0.015 | 0.948 | 0.71 |
| fornax_1, 1 | 0.15 | +0.001 | +0.005 | -0.000 | 1.002 | 1.0000 | 0 | 0.12 | -0.011 | -0.003 | 0.999 | 0.22 |
| draco_1, 1 | 0.11 | -0.002 | +0.000 | -0.000 | 1.003 | 1.0000 | 0 | 0.22 | -0.006 | -0.001 | 0.992 | 0.43 |
| segue_1, 1 | 0.06 | +0.003 | -0.001 | -0.000 | 0.999 | 1.0000 | 0 | 0.18 | -0.016 | -0.004 | 0.969 | 0.87 |
| ursa_minor_1, halo twice as wide, 1 | 0.43 | +0.001 | -0.001 | -0.000 | 1.009 | 1.0000 | 0 | 0.27 | -0.330 | -0.477 | 0.726 | 1.47 |
| bootes_1, halo twice as wide, 1 | 0.37 | not run |  |  |  |  |  |  | not run |  |  |  |
| ursa_minor_1, sabotage (push shared with the host), 1 (to 1.0 billion years) | 0.21 | -4.283 | -4.073 | -3.941 | 0.255 | 0.9996 | 20 | 218.44 | - |  |  |  |
| ursa_minor_1, tearing (nearest 11.75 kpc), 1 | 3.54 | -0.076 | -0.032 | -0.249 | 1.518 | 0.5640 | 5308 | 1.89 | -1.278 | -1.979 | 0.403 | 0.51 |
| ursa_minor_1, rule 8 off, 1 (to 0.5 billion years) | 0.21 | -0.004 | +0.000 | +0.000 | 1.004 | 1.0000 | 0 | 0.11 | - |  |  |  |
| ursa_minor_1, twice as wide, rule 8 off, 1 (to 0.5 billion years) | 0.43 | -0.003 | +0.003 | +0.000 | 0.998 | 1.0000 | 0 | 0.13 | - |  |  |  |
| ursa_minor_1, enlarged to Rh = 3 kpc, 1 (to 2.5 billion years) | 0.21 | +0.004 | +0.001 | -0.000 | 0.988 | 1.0000 | 0 | 0.19 | - |  |  |  |

Over all times, not only at the end, the weight inside 4/3 Rh of the six in the host lies between -0.005 and +0.008 dex of that alone (wide halo: -0.012 and +0.011), and the star speeds between 0.980 and 1.011 (means over half a billion years). At the end one pair of runs is good to 0.001 to 0.003 dex.

## Known answers

| | asked | found | |
|---|---|---|---|
| K0. The copy against LBL3's program, same start | the same | push on all bits within 5e-7; after 0.2 billion years the mass inside 4/3 Re within 0.002 dex | met |
| K1. Halo at rest: LBL3's galaxy of 3e10 Msun | 2 per cent in every shell | worst shell 1.0 | met |
| K1. Halo at rest: settled satellites, with their own depth | 2 per cent in every shell | worst shell: fornax_1 0.7, draco_1 1.7, ursa_minor_1 2.3, bootes_1 2.5, tucana_2 3.1, segue_1 4.7; ursa_minor_1 twice as wide 3.5 | met by two, **MISSED** by four and by the wide one |
| K2. Every lone run keeps its mass inside 4/3 Rh for 5 billion years | 0.02 dex; densest place within 0.25 Rh | fornax_1 -0.015 dex, the others 0.000 to +0.006; densest place within 0.20 | met by the six |
| K2. The same for ursa_minor_1 twice as wide | the same | +0.004 dex; densest place 0.27 Rh at 2 of 51 outputs | **MISSED** by a hair |
| K3. Middle of the stars, no push, no meetings | nearest point within 1 per cent | a single point within 0.005; ordinary halos on the listed orbits within 0.03 (twice as wide 0.2); on the tearing orbit 0.02 at the first pass, 1.9 at a later one, when the satellite is in shreds | met, but for that later pass |
| K4. Way down | from a lone halo always, from a second lump never | 1.00000 and 0.00000, found in two ways | met |
| K5. Meetings | as by a second hand; rates within 3 per cent | 280,000 meetings, none different; rates within 2.7 | met |
| K6. Two enlargements of ursa_minor_1, Rh to 4 and to 3 kpc (to 2.5 billion years) | 0.02 dex; star speeds 2 per cent | 0.003 dex apart; 0.5 per cent | met |

More about K1. The push falls short most near the stars. With what the small motion of the bits carries (0.4 to 2.6 km/s; the stars have 1.6 to 13), push and pull agree within 0.9 per cent in every shell, taken over ten moments of each lone run. Cubes half as large change the push by less than 1 per cent. This points to a line drawn too narrow, not to a wrong push; but the line was written before, and it stays.

## What it means

1. **Why nothing happens.** Three things of the Milky Way could hurt a satellite. Its *push*: by the law a halo feels only its own. *Meetings* of its cold bits with the satellite's: by RULES.md two calm bits of different halos do nothing to each other below 750 km/s if one of them rests in its own halo, and the satellites go at 230 to 330 km/s at their nearest points; there were 760,000 such meetings, and nothing happened in any of them. The *tide*: at the nearest point it is 0.06 to 0.21 of the satellite's own pull at the edge of its halo; the halo gives way a little and springs back. The first two are rules put in by hand, so it is no discovery that they leave the satellite in peace. What the runs show is that the tide does not break what those rules leave.
2. **Why the halo of the law is tougher than an ordinary one.** Its bits are at rest. A tide weaker than their own pull can tilt them, not lift them out. In an ordinary halo the bits fly about, the outermost nearly fast enough to leave, and a tide of a fifth of the own pull is enough to take some of them at every pass; at 0.43 it takes most.
3. **Rule 8 (way down) is never called on.** From every bit a way leads to the stars, at every output. With the rule off every bit of the wide halo is at the very same place after half a billion years.
4. **How a satellite breaks when it does.** Sabotage: after 0.1 billion years the cold part is 3 Rh away from the stars, after 0.5 it is 79; the stars, left alone, fly apart. Tearing: it is the stars that go first. Every near pass stirs them, and stars cannot calm down: half of them lie within 1.2 Rh of their middle at first, 2.2 after 2 billion years, 6 after 3. By then their middle lies up to 2 Rh beside the middle of the halo, no way down leads to them any more, and by rule 8 the halo is nobody's: within 300 million years 53 per cent of its bits are let go, and 44 per cent of the halo ends in the Milky Way. What is left sits on the stars that are left. An ordinary halo on the same orbit is torn to shreds: 1 per cent of it is left within the edge.

## Limits and failures

- **That a satellite is safe is put in, not found.** It hangs on two rules by hand: every halo feels only its own push, and calm charge of two halos passes through each other below 750 km/s. If either falls, this result falls; the sabotage shows how fast.
- The Milky Way here is fixed and round, and all its cold charge is calm and at rest. Loose or broken cold charge in it, its disc, other satellites or a growing Milky Way were not tried.
- 10,000 cold bits are grainy on the threshold of this law: the depth in a settled satellite lies 3 to 13 per cent above the smooth law's (in fornax_1 between 6 below and 7 above; twice as wide 4 to 18 above), and a halo laid on the smooth curve first draws together by 0.04 dex in its middle. So every halo settled by itself before the runs. "Keeps its weight" means the weight of that settled halo.
- The grain also stirs the stars: alone, in 5 billion years, their speeds change by -2 to +17 per cent (twice as wide +19), in the ordinary halos by +10 to +73 (twice as wide +56), and as much on the orbit. An effect of the tide on the star speeds below 1 per cent (ordinary halo: 5) cannot be seen.
- The ordinary halo twice as wide has only some 180 bits inside 4/3 Rh. That it is torn is safe; by how much is rough.
- One draw of the bits for each run, alt only, set P only.
- Left out, for want of time: bootes_1 with a halo twice as wide; draw 2 of everything; rule 8 off for more than half a billion years.

What was done otherwise than planned stands in [DEPARTURES.md](DEPARTURES.md). Odds given before the runs: KEEPS 0.80, LOSES 0.08, CANNOT TELL 0.12.

Files: [FROZEN_CRITERIA.md](FROZEN_CRITERIA.md), [FREEZE_STAMP.txt](FREEZE_STAMP.txt), [DEPARTURES.md](DEPARTURES.md), [swd1.mm](swd1.mm), [swd1_tests.h](swd1_tests.h), [build.sh](build.sh), [bodies.py](bodies.py), [runs.py](runs.py), [known.py](known.py), [grade.py](grade.py); results in `_external_data/swd1/`.

Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
