# LCC17 result: a gravity wave passes through a weak galaxy with a working push, proved in Lean

2026-12-27. **Word: PROVED.** Both statements hold exactly as [frozen](LCC17_Statement.lean) in 9b5c0dc8ec, before any proof of them, and the three altered ones are proved false ([rules page](FROZEN_CRITERIA.md)). **Information only: adopts nothing, moves no gate word.** kappa = 1/2 and 5.41 are FITTED. The galaxy is one example, in units in which either footing (either value of a0) fits; the footings are never pooled. Cold dark energy, never a particle. No data were read.

**Words used here.** The slices are space at one moment of the clock. The drift is how places slide from one slice to the next. The helper is the field that keeps the slices growing evenly. The push is the field of the action on record that acts on the calm charge, which is cold dark energy; its flux is an arrow at every place. A ripple is **small** when only its first order in height is kept; its equations are then linear, so a wave times any number is again a wave, and its height is free. The store is the ripple's energy as this action counts it, `moving` plus `holding`; `holding` may be below zero at a place. [LCC16](../LCC16_a_galaxy_with_a_push/RESULT.md) proved that its sum is kept.

**In plain words.** LCC16 proved that a small ripple around a weak galaxy has no start of its own besides the shape of space and matter. It wrote out a galaxy with a working push, but the only ripple it had there was matter that turns. Whether a gravity wave can be in such a galaxy at all was not proved. **Now it is.**

> **There is a weak galaxy with a working push, and a small gravity wave that comes in from far away, stands in the galaxy at one moment, also where the push works, and goes far away again. Within every distance from the middle it fades in the past and in the future. Its store is above zero and always the same, and within every distance it goes to zero. So, as far as this order goes, the galaxy keeps nothing of it.**

We know no way to write this wave out in closed form. It is given as the answer of six equations, and the proof shows that they have one.

**It is not a proof that a galaxy is steady, or that the action is stable, or that the theory is right.** It is one wave around one galaxy.

## What is proved

| | in words | file |
|---|---|---|
| **S1** | **there is a weak galaxy with a working push (LCC16's conditions, word for word) and a gravity wave that passes through it.** The action on record allows it at all times, with the places told in one fixed way (LCC16's `Kept`; see the limits below). At the time 0 the shape of space ripples in the shell where the push carries the calm charge, and the arrow of the push's flux ripples with it. Shape, drift, flux and matter fade within every distance in the past and in the future. The clock's rate, the size of space, the push's potential and the helper do not ripple. The wave is made of swings of 1 to 2 radians per unit of time | [S1](LCC17_S1.lean) |
| **S2** | **its store is above zero and the same at all times; what of it is within any one distance goes to zero in the past and in the future; the motion of matter against the slices holds at most a millionth of it at every time** | [Store](LCC17_Store.lean) |

**Three altered statements are proved false** ([S1](LCC17_S1.lean)), all by the wave of S1 and in a dozen lines at most. They are no further evidence.

- F1: that the shape of space never ripples around a weak galaxy with a working push.
- F2: that the arrow of the push's flux never ripples where the push works.
- F3: that the galaxy holds on to such a ripple, so that it comes back into the shell again and again with some strength.

**How the proof goes.** One swing (a motion that repeats at one pace) of one shape round one axis is told by six functions of the distance. They are written as sums from the middle outward or from far inward ([Rows](LCC17_Rows.lean), [Six](LCC17_Six.lean)). The galaxy adds so little that going round and round settles, for every swing from 1 to 2 alike ([Solve](LCC17_Solve.lean), [Ans](LCC17_Ans.lean)). The swings are added up; far out and at late times they run apart, so the sum fades ([Part](LCC17_Part.lean), [Gain](LCC17_Gain.lean), [Far](LCC17_Far.lean), [Leave](LCC17_Leave.lean)). Then the sum is held against the action itself: its first change comes to nothing for every change that leaves the telling of places as it is ([Key](LCC17_Key.lean), [Total](LCC17_Total.lean)). For the store it is shown that shifted matter is held only weakly ([Tide](LCC17_Tide.lean)) and that the wave has a size ([Low](LCC17_Low.lean)).

## The wave

**What it looks like** (read off the wave written down; S1 and S2 do not say it). It comes in from all round at once and goes out again all round. Space is twisted round one axis: drift, matter and the flux's arrow turn one way above the middle plane and the other way below, and the shape of space is sheared by that twist. On the axis itself nothing ripples. Its shape at the time -t is its shape at the time t. Matter goes along with the drift almost exactly.

**By numbers, not theorems** ([program](lcc17_lean_wave.py), [output](lcc17_lean_wave.out)):

- It is about 3 to 6 units long, and the matter of the galaxy reaches out to 3.4. With the galaxy's scale (a unit is about 13 kpc on the alt footing, 16 kpc on the canonical one) that is 40 to 100 kpc, far longer than any wave an instrument has caught.
- The share of its store within r = 4 is 74 per cent at the time 0, 4 per cent at 9 and 0.4 per cent at 30.
- Within r = 4 its height falls as one over the time, to 7 per cent of what it was at 0 by the time 32.
- The drift is about a ten-millionth of the shape.
- One swing alone, of the same kind, is changed by the galaxy by 7.5 millionths within r = 4 and by 24 millionths beyond r = 20 ([earlier program](lcc17_known.out)). This galaxy is all but clear to it.

## Checks

- [build.py](build.py) compiles all 148 of our files from source in an empty folder, nothing of ours compiled before, Mathlib as built: no `sorry`, 8 of 8 printed theorems on Lean's three standard axioms alone ([output](build.out)).
- 10 of 10 proofs offered for another statement are refused, among them LCC16's galaxy offered for the wave; a proof with a hole is seen ([list](LCC17_MUTATE.lean)). They are refused because they prove something else; that checks the names, not the physics.
- The frozen text changed in 17 places, one at a time: each time the proof it should break no longer fits, and the files before it still compile. That shows that the proofs read those places, not that the changed statements are false; the last one is true, so its refutation has to fail. **The first full run ended REJECTED:** three of the 17 (two on the place in the shell, one on the swings) were not refused in the file my list named. That file writes its claims out in full and does not read those lines of the frozen text; the first to read them is [S1](LCC17_S1.lean). The list was put right and everything was run again. No proof and no frozen word was changed.
- **The wave as it stands in the proof, by numbers** (the program named above, made after the proof): 8 of 8 pass. It takes one swing from the program made before the proof, so it is no wholly separate check. It does not test the equations; Lean does.
- Before any proof, 12 of 12 number checks passed ([output](lcc17_known.out)); with wrong formulas put in, 7 of the 12 fail ([output](lcc17_known_MUTATE.out)). An independent reader looked for faults before the freeze; what it found is on the rules page.
- **A second reader held a draft of this page against the Lean text.** It found no hole in the proofs or the statements, and 14 faults in the words. The worst: the draft said that the wave solves the equations of the action, without a word on the three that are not asked. It also said that the shape is sheared the other way below the middle plane, which holds for the twist and not for the shape. All are put right here. One point is now proved and not only said: Lean counts a sum that does not settle as nothing, and `summable` in [Total](LCC17_Total.lean) shows that the sum in S1 does settle.
- **Not blind:** I knew the galaxy, the six equations and the numbers before freezing.

**One thing went another way than the rules page planned.** The plan was to add up the swings with weights that vanish at both ends, and the number checks before the proof did so. In the proof all swings weigh the same; that fades more slowly in time (by numbers as one over the time) but fast enough for every frozen word. The numbers above are for the wave that was proved, but for the 7.5 and 24 millionths, which are for one swing.

## What this does not say

- **Not that the theory is right. The three failures on record stand: small satellites, the Milky Way, galaxies in clusters.** They do not come from waves. The health gate G8 stays NOT DECIDED.
- **Three equations are not asked of the wave.** `Kept` holds a ripple only to the changes that leave the telling of places as it is. Where a galaxy solves all its equations that should lose nothing (by hand, not in Lean). This one does not: its matter is held by hand. There the three left out differ by terms of the size of what is not balanced (LCC16's page).
- **Not that a galaxy is steady, and not that the action is stable.** The ripple is taken to first order in its height and its store to second. What the wave does to the galaxy to second order is not worked out.
- **Not that there is a wave for every start,** of every length, or from one side. This one is no beam that crosses the galaxy.
- **Not how a galaxy bends a wave or holds it up.**
- **It is not a galaxy like those in the sky.** It is LCC16's: the law of galaxies holds in it only from r = 1 to 2, its density is even, its ordinary matter is held by hand, and the equations of size and shape are not solved.
- **It is no win over ordinary gravity,** and nothing here tells the two apart. Ordinary gravity has the same two waves with no push at all.
- **The push itself does not wave here.** That its potential does not ripple is in S1. That the size of its flux does not, and only the arrow turns, is read off the wave written down.
- **The bound on the store is weak.** Lean proves that it is at least 5/10^14 where by numbers it is about 2. The unit has no meaning, since the height is free; the ratio does. It is enough for the frozen words.
- **On a thin set the wave is not smooth, as the frozen text allows:** the galaxy's middle point and a few round shells, where matter's density jumps, where the push sets in or reaches its edge. There the ripple of the flux and matter's shift are set to zero by hand. The set has no volume, so no sum changes.
- **Lean checks the proofs, not the reading of the action.**

Expected before: S1 0.85, S2 0.75, F1 to F3 false 0.85 each. All came in as frozen.

Termination line: LCC17; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.
