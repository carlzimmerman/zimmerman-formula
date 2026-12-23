# HEQ3 RESULT: the push that ends by itself is HEALTHY, BUT IT NEEDS A RULE FROM OUTSIDE, on canonical and on alt

2026-12-22. Criteria alone first (b996c24095). Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings canonical / alt, never pooled. Cold dark energy, never a particle. Not blind: worked by hand first, and this word was expected. No data here: light, pairs, discs, clusters and groups are lane FCP1's.
A second reader worked all four questions out alone first, with other methods, then read the page: CONFIRMED WITH CORRECTIONS, all taken in (`review/`). Their words are the same.

## In plain words

- **The idea** (from BLQ1): form B's push, but its clock is not stiff. It pays a fixed energy for every volume in which it pushes. So the push ends by itself at the same weak pull round every galaxy, and beyond that point cold dark energy falls freely.
- **It can be written as an action, and a zone at rest is healthy.** No small wave of round, shifted or squeezed shape has negative energy. Gravity, and charge that crosses the edge, are not in this test.
- **It cannot start itself.** With no push anywhere, no small change ever starts one, however dense the matter. Something outside the equation must say when and where the push begins. (This is for the exact step. A smoothed step lets go of zero at high enough density.)
- **The nearest rule does not work early.** "Take the state of lowest J" is a clear rule, but it is put in by hand: lowest J is the highest energy, and by energy zero push would win. With that rule nothing ends the push early. The typical pull of the unevenness lies above the let-go pull until about redshift 2 to 3, and the push would have to be off then so that galaxies can gather.
- **Two zones join by a jump.** Between touching and about 1.09 of the sum of the radii (1.07 for a mass ratio of 10) both states exist. Coming together, sharp zones stay apart until they touch and then join at once. Moving apart, they let go at about 1.09. The joined state has the lower J up to about 1.08. Joining raises the push energy by about 0.7 per cent, and the equation does not say where that comes from.

## The action

xi = phi + chi_t + |grad chi|^2/2 is the clock's rate, its gradient is the push, rho the cold charge.

    L = (1/4 pi G) [ a0^2 Psi(|grad xi|/a0) + K(xi) ] + gravity and ordinary matter,   Psi(s) = s - ln(1 + s)
    K = 0 where xi = 0,  K = beta a0^2 elsewhere
    4 pi G rho = div[ grad xi/(1 + |grad xi|/a0) ] - K'(xi),    dv/dt = - grad phi + grad xi

- It is form B's clock with one change: the stiffness mu^2 xi^2/2 becomes a step. One free number, beta.
- **Loose charge may lie unevenly without a push.** OPR10 proved the opposite for every clock whose cost has one definite slope at each value of xi, zero slope included. A step has no definite slope at xi = 0, so that proof does not reach it. It does reach every smoothed step.
- **Why the push can repel at all.** xi has no motion of its own; the charge fixes it at each moment, as it fixes the voltage in electrostatics. The energy that moves the bodies is minus the resting value of J, so small waves have positive energy when J sits at a minimum. It also means that of two states the one with lower J has the higher energy. A field with positive motion energy of its own could not push like charges apart.

## The four questions

| question | word | what stands behind it |
|---|---|---|
| Q1 is a resting zone healthy? | **HEALTHY** | the lowest eigenvalue of the second change of J stays positive as the step sharpens, for round and bent changes and four costs (`heq3_zone.py`) |
| Q2 can it switch itself on? | **STUCK AT ZERO** | Lean `zero_rests`: any change smaller than beta a0^2/(4 pi G rho) raises J, at any density |
| Q3 what do two zones do when they meet? | **JUMPS** | on the finest net both states exist over a range of distances, with different J (`heq3_two.py`) |
| Q4 is it quiet early? | **ON WHEN IT MUST BE OFF** | at redshift 10 the typical pull is 3.3 / 2.8 times the pull at which the push lets go (`heq3_early.py`) |

**Lean** (`HEQ3.lean`, standard axioms only)

| proved | meaning |
|---|---|
| H1 `p_strict`, `end_unique` | round a body whose push falls outward, the push can end at one radius only |
| H2 `plateau_must_bend`, `bent_waves_grow` | every smooth cost that levels off must bend down somewhere, and where the bend wins over the slope part, waves grow. So health is not free; the zone's edge has to be checked, and it was |
| H3 `zero_rests` | zero push rests at any density |
| twin `twin_stiff_zero_moves` | with form B's stiffness in place of the step, any charge at all moves xi off zero (one place, slope left out). An even charge then still gives no push |

## Numbers

**Q1.** Halo on the law out to 5.88 r_M, r_M = sqrt(G M/a0). Lowest eigenvalue in units of a0/r_M^2, step sharpened 256 times. The round number depends on how the ordinary matter is spread:

| cost beta | push ends at | in rims | round | shifted (l = 1) | squeezed (l = 2) |
|---|---|---|---|---|---|
| 2e-4 | 0.020 a0 | 2.80 | 0.0146 | 0.034 | 0.063 |
| 7.8e-4 | 0.041 a0 | 2.00 | 0.0275 | 0.064 | 0.118 |
| 3e-3 | 0.082 a0 | 1.44 | 0.0495 | 0.116 | 0.214 |
| 1e-2 | 0.156 a0 | 1.08 | 0.0799 | 0.191 | 0.354 |

**Q2.** The least kick that could start the push, as a speed: 107 / 129 km/s at the edge of a halo, 27 / 32 deep inside, 74 / 89 at the cosmic density of redshift 10, and only 0.07 / 0.09 at redshift 1100. A smaller one cannot; that this much is enough is not shown. It must hold over a whole region at once. Nothing in the equation gives it.

**Q3.** Push on one halo over the plain pull between the two cold charges, beta 7.8e-4. "Two" and "joined" are the two starts; one number means both ended in the same state.

| distance over R1 + R2 | 0.8 | 0.9 | 1.00 | 1.04 | 1.07 | 1.09 | 1.11 and more |
|---|---|---|---|---|---|---|---|
| equal halos, finest net | (0.90) | (0.76) | 0.54 | 0.42 | two 0.00, **joined 0.31** | **two 0.00**, joined 0.18 | 0.00 |
| mass ratio 10, finest net | (0.98) | (0.82) | 0.56 | 0.41 | two 0.00, **joined 0.21** | 0.00 | 0.00 |

- Bold is the state with the lower J. In brackets: from the next coarser net.
- **A smoothed step hides the jump.** On the coarsest net only one state is found at every distance; with half the width there is one double point; with a quarter there are two (equal halos; for mass ratio 10 none and one). With a truly sharp step the zones cannot feel each other at all until they touch, so the separate state then lives down to R1 + R2 (by hand).
- The switch lies between 1.09 and 1.12 on the middle net and between 1.07 and 1.09 on the finest: about 2 per cent, at most 5. Net step and edge width were halved together, so the two are not told apart.
- Two other methods with a sharp edge agree: FCP1's blind program finds 1.081 for equal halos, the second reader 1.085 (and 1.06 to 1.07 for mass ratio 10). The second reader also solved a case in the plane exactly, and it jumps. So the jump belongs to the problem, not to the net.
- At cost 1e-2 the push is gone between 1.09 and 1.12 as well (one net, no double state seen there).
- A joined zone pushes at about half strength when the zones touch. It is not a push of full strength up to R1 + R2.

**Q4.** Typical pull of the cold part on itself, linear spectrum, at beta 7.8e-4 (canonical / alt):

| redshift | 0 | 2 | 3 | 10 | 100 | 1100 |
|---|---|---|---|---|---|---|
| over the pull where the push lets go | 0.24 / 0.20 | 0.90 / 0.74 | 1.2 / 1.0 | 3.3 / 2.8 | 31 / 25 | 335 / 277 |

Above redshift 83 / 101 the pull passes a0 itself. There the push equation has no answer at all. No cost keeps it quiet at 1100: the let-go flux is always below a0, and the typical pull is 13 / 11 a0 (16 / 13 with radiation counted, second reader).

## The rule it needs

Something must say **when the push starts**, and the page can name what it has to do: keep it off while matter is spread out and gathers, turn it on inside a galaxy later. Stuck at zero does the first and never the second. Lowest J does the second and spoils the first. Form B already has a switch in time put in by hand; this push would need one too, so it does not close gate G0b.

## What to look at next

OPR11 (another lane, provisional, blind program running) puts the limit in the flux instead of a cost per volume. Its J has no second valley (proved for finitely many places, not the continuum), so it switches itself on and does not get stuck. It lets go at the same pull, so the early row above bears on it too: its page finds that the limit must rise as (1 + z)^0.8, by hand. That is the same missing rule as here. Lane HEQ4 (criteria frozen) asks whether that clock's halo forms by itself.

**Note, 2026-12-23.** OPR11 is final since: its clock suits light and lone pairs at y0 = 0.13, but discs are against that setting; at 0.08 discs allow it and it is ONLY STRAINED. HEQ4 is done: that clock's halo forms on the law only if what meets sticks (`../HEQ4_threshold_halo_forms/RESULT.md`).

## What it does not cover

Anything measured (FCP1). Three or more bodies. Zones out of round at rest. Crossing streams: one clock still has one speed at each place, so colliding clusters stay a problem. The full curved theory; radiation before redshift 3400.

## Files

`HEQ3.lean`, `HEQ3_MUTATE.lean` (four altered statements, refused), `HEQ3_FALSE.lean` (two of them proved false), `compile.sh`, `compile.txt`, `compile_MUTATE.txt`; `heq3_zone.py`, `heq3_point.py`, `heq3_two.py`, `heq3_two.sh`, `heq3_early.py` and their `.out`; `DEPARTURES.md`; `review/`. Controls: a point charge against its closed form as the cost goes to zero, end radius and end push within 1 per cent, twice the points, a planted sick cost reads SICK.

Termination line: HEQ3; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
