# LCC10 frozen criteria: do small ripples grow when gravity may answer?

2026-12-26, on Carl's request to prove the ripples with gravity. Committed alone with [LCC10_Statement.lean](LCC10_Statement.lean), before any proof. **Information only: adopts nothing, moves no gate word.** kappa = 1/2 and 5.41 are FITTED; the statements hold for every G > 0, a0 > 0, threshold and eps > 0, so for both footings alike, never pooled. Cold dark energy, never a particle. No data are read.

## 1. The question

[LCC9](../../closure_2026_12_25/LCC9_ripples_of_the_action_on_record/RESULT.md) proved that ripples of push and clock on an even push stay bounded by their energy, with gravity and matter held still. That was its largest gap. Here all ten parts of the metric, the push and the places of all matter are free, and the ripple sits not on an even push but at any place of any galaxy at rest where the push works. Matter turns out to take no part at this size: it neither feels these ripples nor answers them, to leading order. **Not blind:** I know [STA1](../../closure_2026_12_25/STA1_a_push_that_redshifts/RESULT.md)'s formula and its programs, and worked the proofs out by hand before writing this page.

**What is given up for it: the ripples are small and short.** Short against the galaxy and against c^2 over the pull. Such ripples are fast: at half the length they take a quarter of the time, and for lam = 0.001 they outrun light by far. This is where the action on record before (RFM3's) was ill. In numbers, for waves of 1 and 10 kpc at lam = 0.001 the part of the clock's stiffness that is left out is 4 parts in 10^13 of it; how much the galaxy itself changes along the wave is not that small, and is left out too.

## 2. The targets, in words

| | statement |
|---|---|
| S1 | nothing is left out: every metric with a time and with slices that measure lengths is told by exactly one clock's rate, drift and shape |
| **S2** | **where the ripple's action comes from:** on all fields at rest that the whole action allows near a place (a galaxy's, for one), the change of the whole action between two small and short ripples comes to the change of one plain expression, `soft`, when both get small at once, however one runs ahead of the other |
| **S3** | **the equations,** for ripples of any shape: that expression does not change to first order if and only if they hold |
| **S4** | **ripples of any shape stay bounded,** in a box as large as you like: the energy is kept and no part of it can be negative, so flux and swelling of the slices stay below a bound set by it; and all six parts of the slices' bending rate change exactly in step with the swelling, summed over the box |
| **S5** | every standing wave of clock's rate and flux rings, with one frequency (by hand it is STA1's for short waves; Lean compares it with LCC9's); exactly across the push there is none; and all that gravity's answer does to it, at this order, is to put lam/(1 + 3 lam/2) in the place of lam |
| S6 | for every start of the clock's rate and its speed made of finitely many waves there is such a ripple, for ever, with all its fields bounded |
| S7 | what S2 and S3 ask for can be met: fields at rest that the whole action allows, in the sense asked for (no galaxy; they hold no matter, and Lambda is chosen to suit) |

## 3. What counts

- **PROVED:** S1 to S7 as frozen, no `sorry`, only Lean's three standard axioms, and the files they rest on compiled again from source at the end.
- **PART PROVED,** with the names of those that are missing. A statement found false is said to be false and is not quietly changed; a corrected one stands beside it under a new name.
- **Altered statements, each to be proved false in Lean** (F1 to F5): S5 with lam itself, as if gravity did not answer; bounded waves for lam of any sign; bounded waves in RFM3's action with gravity free (its equations by hand); "no wave across the push" at lam = 0; a bound for the shape of the slices itself.
- At the end wrong proofs and single changes of the frozen text are tried; each must be refused.

## 4. Done before this page was committed

- [lcc10_known.py](lcc10_known.py) holds the frozen formulas against numbers got by other routes: 6 of 6 pass ([output](lcc10_known.out)). Among them S2 on a home with bent slices, all ten parts of the metric and two kinds of matter moved, to 3e-5 at l = 1e-4 (and 3e-3 at 1e-3); five waves, a gravity wave and other names of the places at once in a box; the frequency against three patches of STA1's second worker, whose program has gravity and matter free, to 2e-6; EWG1's growth from RFM3's equations; and the equations of all fields for the world of S7. With three wrong formulas put in, 5 of 6 fail ([output](lcc10_known_MUTATE.out)). This shows the statements to be likely true. It proves nothing.
- An independent reader (an Opus agent; my reasons were not given to it) derived every statement by hand: S1 to S7 true, F1 to F5 false, no broken corner. It named 14 places where the words said more than the formulas; they were put right here and in the comments of the statement file. No formula was changed after it.

## 5. What no word here says

- **Not that the theory is right,** and nothing about kappa, 5.41, the threshold, eps, K, q or 900 km/s. The three failures on record stand (small satellites, the Milky Way, galaxies in clusters), and they do not come from ripples.
- **Not that the action is stable.** Only small ripples in the limit of short ones. Whatever is slower than these ripples does not show here: matter falling together under its own weight, which happens in any theory, gravity waves, and any slow growth over the size of the galaxy. STA1's programs looked at those, and found none but matter's own.
- **Not that the ripples of the full equations stay close to these for ever.** S2 is about the action, and S3 about the equations that come out of it in the limit.
- **Large ripples are not covered.** STA1 found that they end.
- **lam above 0 only.** At lam = 0 nothing pulls the ripple back: by hand, its height may then grow evenly with time.
- **"Bounded" is meant summed over the box** in S4, for flux, swelling and the slices' bending rate, and at every place in S5 and S6, for finitely many waves. Matter may drift at an even speed. The shape of the slices is not bounded and need not be: places may be told by other names, and a gravity wave, slow against these ripples, is seen as an even drift (F5).
- **That a galaxy at rest solves the whole action exactly is not shown,** only asked for. STA1 found such galaxies by program. S7 shows that what is asked for is not empty, with no matter in it.
- **Held:** the six fields that only fix means over a whole slice (nu, N kap, mu and their vectors), as in LCC9. Their own equations are not asked of the fields at rest.
- The place must be one where the push works, off the edge at which it sets in, and where matter and fields are smooth.
- It does not speak for the new term against other cures, and it is no win over ordinary gravity, which is stable with no push at all.
- Lean checks the proofs, not the reading of the action.

Expected, written now: S1 0.98, S2 0.8, S3 0.85, S4 0.95, S5 0.95, S6 0.95, S7 0.85.

Termination line: LCC10; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.
