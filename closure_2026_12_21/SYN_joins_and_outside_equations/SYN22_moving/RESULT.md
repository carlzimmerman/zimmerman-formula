# SYN22 RESULT: the peaks law works in motion, and fails the one moving pair that has been measured

| row | canonical | alt |
|---|---|---|
| A1 the pull is finite, no jumps | PASS | PASS (no footing enters) |
| A2 energy, momentum, spin kept | PASS, 1e-6 | PASS |
| B1 large live galaxy, 3 Gyr | HOLDS | HOLDS |
| B2 small live galaxy, 3 Gyr | HOLDS | HOLDS |
| C two live galaxies meet | PASS | PASS |
| **D Milky Way and Magellanic Clouds** | **FAILS** | **FAILS [FRAGILE]** |
| B3 ring (a price, not in the word) | RING HOLDS | RING HOLDS |
| **the lane's word** | **FAILS AT D** | **FAILS AT D [FRAGILE]** |

2026-12-22. Information only; adopts nothing; moves no gate word. Rules `../FROZEN_CRITERIA_SYN22.md` (f2a2890221, alone, first). kappa = 1/2, 5.41 and L* FITTED. Footings graded apart, never pooled.
A, D and B2 were repeated blind by a separate program (`repeat/REPEAT.md`): same words. C and B3 were not repeated. Their first runs do not count: a fault in my program lost peaks that were about to melt together (DEPARTURES, D5b).

## In plain words

SYN20's law acts once per peak of the matter. The worry was that peaks are born and die when things move, and that the law would then kick, leak energy or tear galaxies apart. It does not.

But the law has ordinary matter only, and nothing else that can carry momentum. The Magellanic Clouds are swinging past the Milky Way, and the Milky Way's disc is seen to drift against its far stars by 32 +- 4 km/s. This law gives about 8.
**The peaks are not to blame:** the standard published law of this kind (QUMOND), also with ordinary matter only, gives 3 to 4 in the same program.

## D, the measured pair

| km/s, 40 to 120 kpc | canonical | alt |
|---|---|---|
| **forecast** | **7.6 +- 1.9** | **8.7 +- 2.3** |
| blind repeat, whole velocity / line of sight | 5.1 +- 1.2 / 6.9 | 5.7 +- 1.5 / 7.4 |
| most that momentum allows, if the stars did not respond | 20.4 | 20.9 |
| errors from Petersen and Penarrubia 2021, 32 +- 4 | 5.5 | 5.1 |
| errors from the lowest, Li et al. 2026, 24.0 +- 3.8 | 3.7 | 3.2 |
| QUMOND, same program (after the rules, decides nothing) | 3.1 | 4.3 |

- **Why it is so low.** The Clouds have 4e9 suns of ordinary matter against the Milky Way's 6.7e10, so they can move it by about 20 km/s at the most (21 +- 6 in RFX1). And the halo stars are held by the Milky Way and mostly fall along with it, so less than half of that shows.
- **Side versions.** On canonical none changes the word (5.8 to 11.7 km/s). On alt, giving the Clouds all the gas of the Stream (6.73e9) gives 13.0 and STRAINED, so alt is FRAGILE. The repeat tried thirteen changes of start, stars and masses; all stay FAILS.
- **What would soften it.** The surveys agree that the drift points south but not on its direction. If their scatter is the true error, 23 +- 7 stands against about 5 and the word becomes STRAINED, not MATCHES (the repeat's point). The direction does not help the law: it points some 70 degrees from the primary's.
- **Control.** The rules ask that the same program with ordinary gravity and heavy textbook halos gives 25 to 60. It gives 26.9. The repeat objected, rightly, that this uses a shortcut that does not keep momentum; moved as one stiff ball such a halo gives 2.7.
  So I ran it with halos made of 1.1 million particles that can bend: **28.1, and 31.7 by the line of sight.** The program can see the measured drift when something heavy enough is there.

**What this asks of a complete theory.** It points to something other than stars and gas that carries momentum around the Milky Way and the Clouds. Ordinary matter alone allows 21 +- 6 at the most, whatever the formula (RFX1), and only if the stars do not respond. That ceiling by itself is only about 1.6 errors short of 32 +- 4; the case is strong for the two laws computed here, with stars that do respond (3 to 9), and not proved for every law.
  RFX1's second reading, cold dark energy that carries momentum, has 28.3 / 26.9 as its most. That is a ceiling too, for stars that do not respond. Its own forecast has not been computed and could be well below.

## A, two and three bodies

- Ten passes (mass ratios 1, 0.5, 0.1, head-on, three bodies, weak and strong pull): energy kept to 1.5e-6, spin to 1.1e-6, forces sum to zero to 4e-12. With the shift-of-peak term left out energy is off by 12 to 26 per cent: the fault is caught.
- **The frozen A1 test was weak:** it never looked at the place where a peak is born. A stricter look at exactly those places finds no step either, for ten pairs and for a bent triangle of equal balls in which blurring makes a peak that no ball owns (`syn22_birth.out`).
  Not proved for every shape: a peak and its saddle that are born together at a finite size could in principle give a small finite step. I did not find a case.

## B, live galaxies

- Both keep their speed curve and thickness for 3 Gyr. No lumps, no wandering centre (0.02 to 0.09 km/s; at most 0.15 with a quarter of the particles, same words).
- The large one grows a weaker bar than its twin with the pull held still (0.22 and 0.16 against 0.29). The energy error of 1.8 per cent there is in the twin too: one particle in a hundred leaves the grid and is no longer counted.
- **The ring does not break.** I expected it to (0.7).
- The repeat sees a slight lopsidedness in the small galaxy that its twin does not have, larger with fewer particles. It does not grow.
- These are quiet, round starts. They show that the law does not break a settled galaxy by itself, no more.

## C, two galaxies meet

Two equal small galaxies on a bound orbit from 30 kpc, 200,000 particles, 3 Gyr. One disc turns with the orbit, the other is tilted by 60 degrees.

| | canonical | alt | allowed |
|---|---|---|---|
| energy, worst moment | 0.4 per cent | 0.3 | 3 |
| momentum | 0.5 per cent | 0.5 | 1 |

- They pass each other at about 5 kpc after 0.5 Gyr, swing out to 17, and come back at 1.2 Gyr. **They have not merged by 3 Gyr:** the two densest places are 6.7 / 5.3 kpc apart (`syn22_meeting_end.out`).
- The disc that turns with the orbit is torn apart: a tenth of its stars stay within 3 kpc. The tilted one stays compact. Tides treat such discs this way under ordinary gravity too, but I ran no twin to show that this is all of it.
- **The first run failed** (energy 33 / 36 per cent, momentum 2.3 / 2.8), and I looked for a fault only after seeing that. It was in the program: tested alone against the exact program, its pull jumped by 23 per cent from step to step where two peaks are about to melt together; after the repair it agrees to 0.1 per cent at the spacing the second run used. The rules and their limits were not touched. One run per footing on the repaired program, at one resolution.

## Against what I expected

A pass 0.85 (passed); B1, B2 0.6 (held); C 0.8 (passed, on its second run); ring breaks 0.7 (it held); D FAILS 0.45, STRAINED 0.35, MATCHES 0.2 (it fails).

## Files

`syn22_few.py` (exact few-body program), `syn22_pass.py/.out` (A), `syn22_birth.py/.out` (the stricter look), `syn22_live.py`, `syn22_grid.c`, `syn22_grid2.c` (B, C), `syn22_gridpair.py` (the fault), `syn22_meeting_end.py/.out` (have they merged), `syn22_lmc.py`, `syn22_halo_control.py`, `syn22_qumond.py` (D), `syn22_show.py` (grades: `syn22_lmc.out`, `syn22_live.out`), `parts/`, `first_run_missing_peaks/`, `repeat/`, `DEPARTURES.md`.
Sources for D beyond RFX1's own list: Brooks et al. 2025, arXiv 2510.04735 (read from a search summary, PROVISIONAL).
