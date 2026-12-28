# OWH10 departures

## D1. Cubes where the step lies (25 December, 09:31 EST, before any fall)

Cubes that touch the shell from 0.85 to 1.6 of a halo's edge are cut until their side is at most **0.27** of that edge (the edge from the halo's calm mass now, about the middle of its bits). Tried on known answer 3, seeds 1 and 2, canonical: 0.15, 0.2, 0.27, 0.35 and 0.5.

| side | energy over the law's | one more bit over the law's, inside | points, 1e10 / 1e11 Msun |
|---|---|---|---|
| 0.15 | 0.999 | 1.006 to 1.013 | 418,000 / 264,000 |
| **0.27** | **0.997 to 0.998** | **1.001 to 1.022** | **149,000 / 123,000** |
| 0.5 | 0.996 to 0.998 | 0.998 to 1.025 | 111,000 / 102,000 |

All pass; 0.27 costs about as much as OWH9. Known answers are then run on seeds not used here. With 0.15 one bit of 16 had its force off by 3.8e-3, with 0.27 none of 32 by more than 1.7e-4 (seed 1).

The energy that strays is measured against the binding without the new term, as in OWH9. With it the binding would be larger and the line of 5 per cent softer.

## D2. Known answers 1 to 3 (25 December, 09:34 EST, before any fall): PASS

- **1.** With b = 0 the lump test and the first 0.05 billion years of a fall come out as OWH9's, byte for byte.
- **2, slope,** seeds 11 and 12, 64 bits: worst 3.0e-4 of 1e-3. That test picks bits at random, and few sit in the wall. So 32 bits were picked with 0.3 to 2.8 a0 of wall on them (seed 21, a copy of the program outside this folder). At first two of them were off, by 2.3e-2 and 3.7e-3, both at 1e11 Msun. The fault was the test's: its step of 0.1 per cent of the radius reached across the place where the push begins. With a tenth of that step all 16 at 1e11 agree to 8e-6. The program was not changed.
- **3, volume,** seeds 11 to 13, both masses and footings: the energy is 0.997 to 0.998 of the law's; one more bit costs 1.000 to 1.022 of it at ten places from 0.05 to 0.95 of the edge, and 0.002 or less at 1.6 and 2.5.

## D3. Known answer 4: PASS, so the program may vote (25 December, 09:45 EST, no fall read)

A knot of a tenth of the calm charge inside 3 kpc, 250 kpc from the galaxy, opens at both masses. After half a billion years no ball of calm charge has an own pull above 0.18 a0 (1e10 Msun) and 0.40 a0 (1e11), and none lies in a forbidden ball. At 1e11 Msun three quarters of its bits break as they fly apart (194 of 800 stay calm). All in [owh10_known.out](owh10_known.out). The first printing gave a wrong width for the heavy knot, for the reason told in OWH9's D7; the output has the right one.

The lone galaxies and the head-on falls were started at once, two at a time beside OWH9's four.

## D4. Lone galaxies lost and started again; the wall stays where it is (25 December, 11:15 EST, no fall read)

The computer went down at 10:24. The two lone galaxies under way (canonical, 2.5 and 2.0 of 6.5 billion years) were lost and are started again with the saving program of OWH9's D8.

Seen in them before that, and worth saying: the wall squeezes the outer edge of the resting charge inward, and it swings back. The miss next to the edge rose to 0.056 dex at 1e11 Msun (1.5 billion years) and was down to 0.025 at 2.0; at 1e10 it rose to 0.047 (about 1.0) and was within 0.03 afterwards. The page's line is 0.05 over the last billion years, so nothing is decided by this. A copy with the wall further out was begun outside this folder, for comparison only. It was lost as well and is not taken up again. The wall is where the page put it.

**D8, 28 December, after everything, no vote.** The controls that D7 compares with had not become one galaxy: 375 kpc apart in the finer run on canonical, 148 on alt ([count](../../closure_2026_12_24/OWH9_a_push_that_sees_every_lump/owh9_apart.out)). D7 did not ask for that and should have. Its reading on canonical stands by its letter and is marked on the result page as no like-for-like comparison.

Termination line: OWH10 departures; information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.

**D5, 25 December, afternoon.** A note was added beside the lane, [LOWEST_STATE.md](LOWEST_STATE.md): sums on paper on the new energy. No run, line or word of the vote depends on it. It was written after the four lone galaxies (known answer 5: all pass) and two falls had been read.

**D6, 26 December, morning.** The page asks for two falls of each ending once more with half steps and smaller cubes after the vote, and does not say which two. Fixed now in [owh10_fine.py](owh10_fine.py), before any finer fall has run: **on each footing and for each ending the two whose worst miss lies nearest to the line of 0.10 dex,** so those most likely to turn. Smaller cubes and half steps mean OWH9's settings (`FINE` in its program). When this was written all 16 canonical falls and 6 of 16 alt falls were in and had been seen, all 22 on the law. So the choice is not blind to them; it takes the hardest ones. The word FRAGILE is given to a footing if one of its falls turns.

**D7, 27 December, 04:35 EST (first printed as 04:50, a wrong clock time), after both canonical finer falls were read and before the two alt ones are in.**

1. *The canonical fall at 1e11 Msun, equal halves, 0.2 of R, ends on two lines at once in its finer run:* it misses by 0.1001 dex (line 0.10) at 77.6 kpc and its energy strays by 0.0501 (line 0.05), half steps included. By the letter of [owh10_fine.py](owh10_fine.py), written before it ran, that is NO READING and not TURNED, and canonical would have no finer word. **We call canonical FRAGILE all the same:** without the line on energy the fall had turned, and a rule that saves a word by one part in five hundred should not be used for it. The output keeps what the program prints. The other canonical fall stays (-0.0649).
2. *One more pair of runs, no vote, fixed here before it starts:* the control of that fall, the law on record with one push for all calm charge, missed by nearly as much in the vote (-0.085; the fall itself -0.087). So its finer run is made too, and the same for alt, with [owh10_fine_controls.py](owh10_fine_controls.py): same start, same seed, OWH9's `FINE`. **How it will be read:** if the finer control is also 0.08 dex or more off at the same radius, the miss belongs to two equal halves that pass far out and have not settled after 6.5 billion years, under any rule; if it is within 0.05, the miss belongs to the new rule. In between it says nothing. Whatever comes, the word FRAGILE for canonical does not change.
