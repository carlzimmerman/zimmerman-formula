# LCC11 frozen criteria: with the even clock, is what gravity has left exactly its two waves?

2026-12-26, on Carl's request to prove it. Committed alone with [LCC11_Statement.lean](LCC11_Statement.lean), before any proof. **Information only: adopts nothing, moves no gate word.** kappa = 1/2 and 5.41 are FITTED; the statements hold for every G > 0, a0 > 0, threshold and eps > 0, so for both footings alike, never pooled. Cold dark energy, never a particle. No data are read.

## 1. The question

Since 26 December the action on record keeps the expansion even over each slice ([decision](../../closure_2026_12_24/FTC2_the_whole_theory/CARLS_DECISION_2026-12-26_EVEN_CLOCK_ON_RECORD.md)). [OWH13](../../closure_2026_12_25/OWH13_a_clock_that_keeps_even_slices/RESULT.md) counted, in two programs, that gravity then has its two waves and nothing else: no extra ripple of push and clock, no half motion. [OWH15](../OWH15_one_answer_proved/RESULT.md) proved one half of that (one push and one clock's rate for given matter and gravity) and says that the count itself is not in Lean. Here it is asked for **small and short ripples, around any smooth state**. **Not blind:** I know the counts and worked the proof out by hand before writing this page.

**What is wider than in [LCC10](../LCC10_ripples_with_gravity_free/RESULT.md)** (the clock before this one). The state need not be at rest and nothing has to allow it: it may expand, its slices may be curved and bend in any way, cold streams of matter may pass through it at any speed below light's, and the push may be on or off. And all paces are taken at once, from below that of light up to that of the ripple which the old clock had.

**What is given up: the ripples are small and short,** short against everything the state does. There the state looks even, and what is left of it is its push b, its bending k0, and the streams' speeds v, any numbers.

## 2. The targets, in words

| | statement |
|---|---|
| S1 | it is the record's action: gravity's and the clock's part, as it is written in Lean (by first slopes; LCC3's X2 ties that to Hilbert's R), changes exactly as N sqrt(h) (R3 + k_ij k^ij - k^2) with k_ij = K_ij - h_ij D_m Lam^m / N |
| **S2** | **where the ripple's action comes from:** near every event of every smooth state (limits in section 5), the second order of the change of the whole action comes to the change of one plain expression, `soft`, as the ripple gets small and short, in any order, at each such pace |
| **S3** | **the equations,** for ripples of any shape: that expression does not change to first order if and only if they hold |
| **S4** | **nothing else:** in a box as large as you like, the clock's rate, the helper's spreading, the push's slope and (where the push works) the flux have no ripple at all, at any of these paces. How fast the slices bend has no trace but one even number, and no slopes that add up. Matter keeps its speed |
| **S5** | **it passes as light does:** each part of how fast the slices bend obeys the wave equation with light's pace; it tells all the curvature the ripple gives the slices; the sum of the squares of its change and its slopes is kept, so it does not grow; and it is fixed for all times by itself and its change at one time. For paces far above light's (o = 0) this says only that it stands still |
| **S6** | **there are two, and they are there:** for each direction and length exactly two shapes are left; and for every start made of finitely many such waves there is a smooth ripple for ever, with all its fields bounded (light's pace and fixed shares or multiples of it) |

**So the question is answered with yes if S1 to S6 hold, in this sense:** gravity's two waves are the only small and short ripples that ring; clock, helper and push add none. What else is left does not ring: matter drifting on at its own speed; up to six even numbers of the whole box (one of swelling, five of shear), constant in time; the flux where there is no push; at paces far above light's a curvature that stands still; and names.

## 3. What counts

- **PROVED:** S1 to S6 as frozen, no `sorry`, only Lean's three standard axioms, and the files they rest on compiled again from source at the end.
- **PART PROVED,** with the names of those that are missing. A statement found false is said to be false and is not quietly changed; a corrected one stands beside it under a new name.
- **Altered statements, each to be proved false in Lean** (F1 to F5): S4 for the old clock (there the clock's rate does ripple); S4 if the expansion theta itself is merely forced to be even, the helper outside k_ij (its equations by hand); the clock's rate fixed even if the slices may be numbered at another pace; waves at twice light's pace; and no gravity wave at all.
- At the end wrong proofs and single changes of the frozen text are tried; each must be refused.

## 4. Done before this page was committed

- [lcc11_known.py](lcc11_known.py) holds the frozen formulas against numbers got by other routes: all pass ([output](lcc11_known.out)). S1 on a world that repeats in all directions; S2 with all ten parts of the metric from its definition, helper and push, on a state whose slices bend, at four paces; S2 for streams of 0.2 to 0.8 c, bit by bit; `soft` against its equations, field by field; the count of plane waves at five paces with the state's bending, push and two streams drawn at random: two at light's pace each way, five names, and no other frequency; and the waves of S6 and the ripple of F2 put into the equations. With wrong formulas put in it fails ([output](lcc11_known_MUTATE.out)). This shows the statements to be likely true. It proves nothing.
- An independent reader (Opus, given the statements and definitions, not my reasoning) derived S1 to S6 and F1 to F5 by hand. **S2 and S3 were false as first drafted:** the state's N kap was only asked to be continuous in time, and then Lean's slope of kap is 0 where it should not be. Mended: nu, N kap and mu are smooth. The reader found no other fault, called `dens` the record's action, and named wordings that said too much (light's pace in the glass; "helper"; "energy"; the even numbers; paces far above light's); these are changed here and in the comments. S1 is now told by the first slopes that `dens` holds, and F5 asks for no even part, so that a real wave refutes it. Not checked by the reader: the evenness of the limit in S2, and the number program.

## 5. What no word here says

- **Not that the theory is right,** and nothing about kappa, 5.41, the threshold, eps, K, q or 900 km/s. The three failures on record stand (small satellites, the Milky Way, galaxies in clusters), and they do not come from ripples.
- **Not that the action is stable, and not OWH13's count at any size.** Long ripples, as long as the state itself, and large ones are not in here. For those there are OWH13's and OWH14's programs, OWH13's argument by hand, and OWH15's half in Lean.
- **Slower than any fixed share of light's pace** is not in here either: matter falling together under its own weight, which happens in any theory. By hand nothing else is slow.
- **Matter "keeps its speed"** to leading order, for ripples this short. Longer ones move it.
- **S2 is about the second order** of the action's change. For a state that the action allows the first order vanishes. For one that something else holds up (pressure, orbits that are no single streams) that something must cancel it, may add terms of the same size, and then `soft` depends on how the fields are named. By hand S4's a = 0 does not.
- **That the ripples of the full equations tend to these,** or stay close to them, is not said.
- **Matter means cold streams.** Light, gas with pressure and the insides of stars are not in here.
- **Paces faster still than the old ripple's** are not in here.
- **At light's pace** the state's bending, push and streams drop out of gravity's equations; they count only at the old ripple's pace.
- **The box.** Its sides are one, so ripples that grow without end at a distance are shut out. The even numbers that are left, and the pace at which slices are numbered, belong to the box as a whole and are no ripples. That the helper has no even part, which the record asks for, is supplied here by the box.
- **The threshold's own number** (it reads the mean charge) is taken as unchanged during the ripple. It changes with the age of the universe.
- **Held:** the six fields that only fix means over a whole slice (nu, N kap, mu and their vectors), as in LCC9 and LCC10.
- The event must not lie where the flux is exactly at the threshold or the push exactly at the edge, and fields and density of matter must be smooth there.
- The places are told so that the clock carries them along (no drift in the state). By hand every smooth state can be told so near an event.
- It is no win over ordinary gravity, which has the same two waves with no push at all.
- Lean checks the proofs, not the reading of the action.

Expected, written now: S1 0.9, S2 0.85, S3 0.9, S4 0.97, S5 0.95, S6 0.97, F1 to F5 false 0.95.

Termination line: LCC11; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.
