# PWO1B: blind second program for PWO1, tests 1 and 3

2026-12-26. Written from the frozen page alone. Nothing of the first program was opened. Numbers: [`galaxies.out`](galaxies.out), [`mwfit.out`](mwfit.out). Choices made before the rule ran: [PLAN.md](PLAN.md). Tests 2, 4 and 5 were not mine.

## The word, as far as tests 1 and 3 decide it

**Canonical: NO PATH. Alt: NO PATH.** Test 1 alone decides it. It fails at every dial value, with every strength, and with supply 20 alone. Two lines of the page, read strictly, would make it NOT EVALUABLE instead (known answer 5 and sabotage ii, below). I do not think either touches test 1's outcome.

## Test 1: galaxies on the law

| push before the hand-over | canonical | alt |
|---|---|---|
| full strength, all ten dial values, four masses | 0 of 12 everywhere | 0 of 12 everywhere |
| s 0.7 (T 2.65, 4.75, G 0, G 1) | 0 of 12, but 1 at 3e11 (G 0) | 0 of 12 everywhere |
| s 0.5, best (G 1): 1e9, 1e10, 1e11, 3e11 | 0, 0, 2, 4 of 12 | 0, 0, 0, 2 of 12 |

Every hit has supply 20, so "of the six" is the same number. The page asks 10 of 12, or 5 of 6, at every mass.

**How it misses.** The push's energy inside R/2 is 0.02 to 0.05 of what round orbits need at 1.65 billion years, about 0.25 at 4.75, 0.5 at 7.25, 0.6 at 10. The halo falls in. Supply 20: too much pull inside, by 0.15 to 0.35 dex at late hand-overs. Supply 60: also 0.3 to 0.5 dex too much at R/2. Small galaxies with supply 20 are also too light at R at early hand-overs.

**Closest:** s 0.5, supply 20, hand-over at 7.25 or 8.25 (1e10 and 1e11, four histories only: middle miss 0.02 to 0.12). Those are not dial values the page runs with s, apart from their part in form G.

**Tried to break the "no":** twice the shells with half the steps, and another seed (form G delay 1, supply 20, 1e10 and 1e11, s 1 and 0.5, both footings). Full strength stays at 0 of 6 throughout. With s 0.5, 1e10 stays at 0 of 6; 1e11 stays at 2 of 6 on canonical and goes from 0 to 2 of 6 on alt. 5 of 6 are needed. Rows at form G, about 3: sideways only, by depth, W without the threshold's share: 0 of 12 at 1e10 and 1e11, both footings.

## Test 3: the Milky Way

Only supply 20 with growth 1 can pass. The other three growths FAIL at every time on both footings.

| hand-over | canonical | alt |
|---|---|---|
| 1.65 | FAILS 110.7 | FAILS 102.7 |
| 2.65 | FAILS 99.8 | FAILS 108.7 |
| 3.75 (G 0) | STRAINED 58.5 | ONE MILKY WAY DOES IT 60.8 |
| 4.75 (G 1) | ONE MILKY WAY DOES IT 54.8 | ONE MILKY WAY DOES IT 60.0 |
| 7.25 (G about 3) | ONE MILKY WAY DOES IT 53.8 | STRAINED 66.9 |

So test 3 passes from 3.75 on and fails before. Half the step, other seeds and (canonical) twice the bits keep the words at 4.75.

## Known answers

1. Books: the hand-over closes to 0.016 per cent, then stays within 0.07 per cent for 3 billion years. PASS.
2. By hand: 0.4122 at x 2.21, 0.5756 at 1.02, 0.9241 at 0.10; largest difference 0.08 per cent. PASS.
3. Free charge cut at 3 billion years: within 0.017 dex at 16,000 shells. At 6,000 shells and the graded step two places are over 0.02, both at 2 kpc: 0.047 and 0.024. Quarter and half steps bring them to 0.012 and 0.009 there, 0.017 at most elsewhere. PASS with the finer step, NOT at 2 kpc with the graded one.
4. Later than today: on the law canonical 12, 12, 11, 10 of 12 (1e9 to 3e11), alt 12 at each. PASS.
5. Milky Way. MWF1's fits come back: 39.4, 43.8, 41.4. **FDS1's run without a push does not, by the letter:** at the finest step 282.8, 246.3, 187.1 km/s at 8, 20, 50 kpc against FDS1's 273.3, 244.1, 187.9. FDS1's own number moves from 260.3 to 273.3 with half the step, so it had not settled. The run that passes test 3 does not move with the step (0.2 km/s).

**Sabotage** (1e11, at 7.25, 10 and form G about 3, where the rule misses least). By the largest miss inside R/2: no energy +0.14 to +0.23 dex, along the radius +0.11 to +0.19: seen. By the mean size of the miss: no energy +0.04 to +0.11, along the radius -0.00 to +0.05: **along the radius is not seen, no energy only in part** (0.05 is asked). The page does not say which. I take the largest, because the law's own line is one. At 1.65, and on alt at 2.65, neither measure sees them: there is hardly any energy to throw away.

## Choices where the page was open

- Two shells that both still spread may meet (the literal reading of GWP14).
- Energy is shared in cells of 25 shells (flat: blocks of 12 to 24 bits). A shell that first turns after the hand-over adds its sideways motion to what it has.
- Milky Way: the run's cold pull is held fixed while the fit moves the ordinary matter. The ordinary matter of the run stays at the centre of MWF1's priors.
- After the hand-over the flat program is FDS1B's without push; the hand-over in it is mine. As a check, my round program gives cold speeds of 205, 221, 193 km/s where the flat one gives 199, 223, 191.

## Doubts and what was not done

- At 2 kpc a run holds few shells: seeds move that place by 0.03 dex, in the worst history by 0.13.
- The Milky Way was not run with s. Row (f) and rows (c) to (e) at other dial values were not run. The finer runs cover supply 20 only.
- A stop from outside cut the runs at 22:18. Every counted line and state file was checked afterwards, and what was cut was run again.

PWO1B; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled
