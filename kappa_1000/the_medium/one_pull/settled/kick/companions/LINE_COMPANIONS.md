# Do the companions of small galaxies feel the kick? Rule and lines, written before the real speeds were read (26 December 2026)

**Question.** [The kick](../README.md) must be at least 150 km/s, more than a small galaxy's own spin. I wrote there that anything falling into a small galaxy's zone should then move at 150 km/s or more inside. Do its companions?

## First: do companions feel it at all?

That sentence was too simple. The kick comes from an energy, -eps/(4 pi G) times the volume of the settled zones, and that volume goes with the mass inside them. A companion that already has a settled zone of its own has cashed this in before. Falling in, it gives up its own zone and makes the host's zone larger by the same volume: **nothing is left over.** Loose matter, with no zone of its own, gets the full kick.

Near the edge it depends on how the tide T is written when matter is not round. T must be a number made from the tide that gives g_N/r back for a round lump: its largest value, its middle one, or a mix. [own_zone.out](own_zone.out), companion of 1 per cent of the host, gain in units of v_k^2/2:

| place, over the edge | 2.5 | 1.5 | 1.2 | 1.0 | 0.8 | 0.6 | 0.4 | 0.2 |
|---|---|---|---|---|---|---|---|---|
| loose matter, mean of the two | 0 | 0.0 | 0.5 | 0.7 | 0.9 | 1.0 | 1.0 | 1.0 |
| own zone, largest | 0.1 | 1.1 | 2.3 | 2.0 | 1.1 | 0.5 | 0.2 | 0 |
| own zone, three quarters largest | 0.1 | 0.5 | 0.9 | 0.7 | 0.5 | 0.3 | 0.1 | 0 |
| own zone, mean of the two | 0 | 0.1 | -0.2 | -0.9 | -0.1 | 0 | 0 | 0 |
| own zone, middle | -0.1 | -0.7 | -1.7 | -3.1 | -2.8 | -0.7 | -0.2 | 0 |

So a settled companion ends with no kick in every case. But with the middle value, or the mean, the edge is a **wall**: my tracers never get into a small galaxy.

## What is compared

- **Forecast** ([tracers.c](tracers.c), [companions.py](companions.py)): bodies that fall in with the galaxy's own matter through the pull of the kick's runs (150 km/s, share 5.41, both footings), get a sideways speed when they turn round, and feel (a) no kick, (b) the full kick, (c) one of the four own-zone gains.
- **Sky** ([sky.py](sky.py)): companions of lone hydrogen galaxies of 10^9 to 10^11.1 Msun, 0.1 to 1 of r200 across (r200: the galaxy's own matter averages 200 times today's mean; 58 kpc at 10^9, 124 at 10^10). Same catalogues as CGS1.
- **The number:** the level, how much faster than the no-kick tables, strangers' share free. For hosts of 10^9 to 10^10.2, to 10^10.7, to 10^11.1.
- **A perfect no-kick sky does not read 1,** because strangers falling in are counted. Three simulated boxes with planted speeds ([made_skies.out](made_skies.out), [power.out](power.out)):

| hosts | 9-10.2 | 10.2-10.7 | 10.7-11.1 |
|---|---|---|---|
| no kick should read | 1.27 | 1.19 | 1.19 |
| full kick should read | 1.62 | 1.39 | 1.38 |
| error of either, shared | 0.11 | 0.09 | 0.09 |

- **t** = share of the full kick the companions feel, from the three levels with their shared errors: 0 none, 1 full. Expected error 0.44. Each box read with the other two gives its planted answer back within 1.6 errors, 18 of 18.

## Lines (canonical and alt, never pooled)

| | passes or fails |
|---|---|
| Full kick on companions | OUT if t lies 3 errors below 1, STRAINED from 2, else ALLOWED. OUT must hold on both footings |
| Wall (middle, mean) | OUT if companions per area at 0.25 to 0.75 of r200 over 1.5 to 2.5, strangers taken off, hosts 10^9.4 to 10^10.2, lie 3 errors above 2.4 (twice the forecast for a companion of 30 per cent of the host, the most walls let in) |
| No kick; largest; three quarters | these three read within 0.1 of each other: the speeds cannot tell them apart. OUT only if no kick misses the three levels by more than 14.2 (chi-square for 3, 3 errors) |

- **KILLED:** all of them OUT. **NARROWED:** some OUT, at least one way to write the kick left. **UNTOUCHED:** none OUT.
- **FRAGILE** if any row changes the word for the full kick: alone out to 1,000 kpc; more than 3 arcmin away; inside 0.55, beyond 0.25 of r200; DESI companions only; near and far half; one weight per host; 15 and 40 km/s of error; tracers cut at 2.5 r200 or not at all.
- A second program before any good word.

## Not blind, and weak spots known beforehand

- From CGS1 and CSL1 I know that companions of hosts above 10^9.7 move at about 1.05 to 1.11 of the law's speed as read there, where a perfect law should read 1.27 to 1.12. So I expect the full kick to be OUT or STRAINED. Counts were seen while choosing the sample; no speed was.
- That a companion with its own zone is spared I found before reading, but after seeing that the full kick was in danger. It follows from the energy as written on 26 December, not from a new assumption. The choice of T is new, and free.
- The simulated boxes hold no galaxy lighter than 10^8.9 to 10^9.2 Msun in stars; real companions are lighter.
- The tracers are round, do not brake or break up, and carry no pull of their own.

**Expected:** NARROWED 0.8, UNTOUCHED 0.15, KILLED 0.05.

Information only; adopts nothing; no gate word moves; kappa = 1/2 and 5.41 FITTED; footings never pooled.
