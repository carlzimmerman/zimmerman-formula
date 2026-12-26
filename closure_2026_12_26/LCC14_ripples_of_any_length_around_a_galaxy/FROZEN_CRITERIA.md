# LCC14 frozen criteria: do small ripples of any length around a galaxy bring anything besides gravity's two waves and matter's own motion?

2026-12-26, on Carl's request to prove it. Committed alone with [LCC14_Statement.lean](LCC14_Statement.lean), before any proof of a statement. **Information only: adopts nothing, moves no gate word.** kappa = 1/2 and 5.41 are FITTED; the statements hold for every G > 0 and a0 > 0 and every threshold between 0 and 1, so for both footings alike, never pooled. Cold dark energy, never a particle. No data are read.

## 1. The question

[LCC11](../LCC11_two_waves_and_nothing_else/RESULT.md) proved for the [action on record](../../closure_2026_12_24/FTC2_the_whole_theory/CARLS_DECISION_2026-12-26_EVEN_CLOCK_ON_RECORD.md) that small ripples, short against everything the state does, are gravity's two waves only. [LCC12](../LCC12_the_open_proofs_for_the_action_on_record/RESULT.md) proved it for ripples of every length around the even universe. What neither covers is a ripple as long as a galaxy, or longer, around that galaxy. There the push, the bent slices and the pull of matter do not drop out, and a slow growth could hide. [EWG1](../../closure_2026_12_24/EWG1_extra_wave_around_a_galaxy/RESULT.md) found such a growth in the action before the last two. **Not blind:** I worked the proof out by hand before writing this page.

## 2. The targets, in words

| | statement |
|---|---|
| **S1** | **where the ripple's action comes from:** for every galaxy at rest, weak or not, the second order of the change of the whole action (all ten parts of the metric, helper, push and matter free) comes to the change of one plain expression, `moving` less `holding` |
| S2 | the weights that say "weak" are there: one over the distance from any place, rounded off, and means of such, so any number of centres |
| S3 | a ripple has a store, `moving` plus `holding` over the slice, and it is kept |
| **S4** | **nothing else, at any length:** two ripples around the same weak galaxy that agree at one moment in the shape of the slices and how fast it changes (gravity's two waves) and in where matter is and how fast it moves, agree at all times in everything that can be felt. Clock, helper and push have no start of their own |
| **S5** | **no ripple, long or short, grows at more than twice the pace at which matter falls:** the amount of ripple, counted in squares, rises by no more than 12 e^(4 la t), with 1/la the time in which matter falls together where it is densest; in height that is at most twice the pace la. The ripple's length does not enter. If there is no matter anywhere it stays below 12 times what it was, for ever |
| S6 | with no galaxy only gravity's waves are left; they pass at light's speed and they are there |
| S7 | on a thin cloud of matter there is a ripple that is no wave: matter turns and drags the frame along |

**So the question is answered with no, nothing more, if S1 and S3 to S6 hold, in this sense:** the only free starts are those of gravity's two waves and of matter, and the clock, the helper and the push follow at once.

## 3. What counts

- **PROVED:** S1 to S7 as frozen, no `sorry`, only Lean's three standard axioms, and the files they rest on compiled again from source at the end.
- **PART PROVED,** with the names of those that are missing. A statement found false is said to be false and is not quietly changed; a corrected one stands beside it under a new name.
- **Altered statements, each to be proved false in Lean:** no gravity wave either (F1); waves at twice light's speed (F2); S4 for ripples that need not fade (F3); the flux fixed also where there is no push (F4); the waves alone fix the drift, whatever matter does (F5).
- At the end wrong proofs and single changes of the frozen text are tried; each must be refused.

## 4. Done before this page was committed

- [lcc14_known.py](lcc14_known.py) holds the formulas against numbers got by other routes: 11 of 11 pass ([output](lcc14_known.out)). S1 on a world that repeats in all directions, with all ten parts of the metric from its definition, helper and push, the push above its edge, between threshold and edge, and off; S1 for matter, bit by bit; the largest share of S2's bound; how weak round galaxies of 10^7 to 10^12 suns are on both footings; S6's packet and F5's swirl in the equations. **And S4 and S5 by another road:** all ripples of an uneven weak galaxy in a box, 26 waves in each of 370 unknowns, put into the action at once. There are 266 frequencies, as many as two waves and matter have, and none beside; 104 lie within 0.024 of light's and do not grow; the fastest of matter's 162 grows at 0.63 la. With wrong formulas put in, 7 of the 11 fail ([output](lcc14_known_MUTATE.out)); with the clock before 26 December in the box the count notices its extra ripple. Four did not fail in that run, so nothing shows that they can. All this shows the statements to be likely true. It proves nothing.
- **An independent reader** (Opus, given the statements and definitions, not my reasons nor the number checks) derived S1 to S6 and F1 to F5 by hand and found S1 to S6 true and F1 to F5 false as first drafted. It checked the formulas at single events to 28 digits. **Its two chief findings were that S3 to S5 covered fewer ripples than their words said:** the slope in time of the push's potential read 0 where that potential has a kink, which shut out most ripples that stir the push; and an edge where matter's density jumps could not move. Both are mended (`ebb`; `Kink` for a and d). It found S5's numbers loose (20 and 8; now 12 and 4), its title too strong, and it asked for S7 and for several wordings; all are taken in. I did not have the mended file read again.
- General tools that do not mention the statements (slopes that add up to nothing, second orders, an identity for curvature) were written in Lean before this commit, outside the repository.

## 5. What no word here says

- **Not that the theory is right,** and nothing about kappa, 5.41, the threshold, eps, K, q or 900 km/s. The three failures on record stand (small satellites, the Milky Way, galaxies in clusters), and they do not come from ripples.
- **Not that the action is stable, and not that a galaxy is.** The statements are about small ripples, to first order in their height, around a galaxy at rest. Large ones, and galaxies that turn, move or merge, are not in here. S5's bound is huge over a galaxy's age; it shuts out what grows faster than matter can fall, whatever its length.
- **Matter means cold streams at rest,** with what holds them up left out. Matter itself may gather or fall. Turning stars, gas with pressure and light are not in here.
- **"Galaxy" means its smooth fields.** Single stars, neutron stars and black holes are not weak in the sense of S3 to S5.
- **Round bodies are told exactly;** for others the shape of the slices is right to leading order in the depth, which is under 10^-5.
- **The names** are part of the statements: S4 and S5 ask for ripples that fade far away and are told so that their shape has no slopes that add up. By hand that is only a choice of names on a galaxy that solves its equations. The galaxy is not asked to solve them, and then the second order depends on the names by terms of the size of the tides.
- **S4 says that there is no more than one ripple for each start,** not that there is one for every start.
- **Free, and felt by nothing:** a flux without divergence where there is no push, and the part of the helper that does not spread.
- **Held:** the galaxy itself, the threshold, Lambda = 0, and the six fields that only fix means over a whole slice (nu, N kap, mu and their vectors), which for a body alone in open space are zero, mu aside.
- It is no win over ordinary gravity, which has the same two waves with no push at all.
- Lean checks the proofs, not the reading of the action.

Expected, written now: S1 0.9, S2 0.97, S3 0.85, S4 0.85, S5 0.85, S6 0.9, S7 0.9, F1 to F5 false 0.9.

Termination line: LCC14; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.
