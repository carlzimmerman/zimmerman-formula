# LCC16 result: a weak galaxy with a working push and a ripple around it, written out in Lean; and LCC14's theorems proved again for the ripples they were meant for

2026-12-27. **Word: PROVED.** All six statements hold exactly as [frozen](LCC16_Statement.lean) in 28b4db8446, before any proof of them, and both altered ones are proved false ([rules page](FROZEN_CRITERIA.md)). **Information only: adopts nothing, moves no gate word.** kappa = 1/2 and 5.41 are FITTED. S2 to S6 hold for every a0 > 0, so for both footings alike, never pooled (S3 to S5 also need a threshold below 1 and the push rule's eps at least 1000 times the weakness squared; both hold on record). S1 is one example, in units in which either footing fits. Cold dark energy, never a particle. No data were read.

**Words used here.** The slices are space at one moment of the clock. The drift is how places slide from one slice to the next. The helper is the field that keeps the slices growing evenly. Calm charge is the cold dark energy that the push acts on.

**In plain words.** [LCC14](../LCC14_ripples_of_any_length_around_a_galaxy/RESULT.md) proved that small ripples around a weak galaxy at rest have no start of their own besides the shape of space and matter, and that none grows for long faster than matter can fall. Two things were wrong or missing.

1. **LCC14's condition for a ripple was too strict.** Around a galaxy at rest that has matter it asked three equations too many, because what holds the matter up is not written down. So it shut out ripples that should be there. Its theorems were true but spoke of too few. **Here they are proved for the wider set that was meant: smooth ripples that fade far away and keep their places told in one fixed way.** Every ripple of LCC14 is one of these.
2. **There was no example.** No weak galaxy with a push had been written down in Lean, and no ripple around one. **Here is one of each.**

> **Take a weak galaxy at rest, with a push or without, and small ripples around it of any length that fade far away. If two of them agree at one moment in the shape of the slices and how fast it changes, and in where matter is and how fast it moves, they agree at all times in everything that can be felt. Clock, helper and push have no start of their own. And none can keep growing in height faster than e^(2 la t), where la is the pace at which matter falls together where it is densest, or the pace of the strongest tide on matter if that is more. A single rise by up to about 3.5 times is not shut out.**

"Everything that can be felt" is: the clock's rate, the size and the shape of space, the drift, the helper's spreading, the push's slope, matter's places and, where there is a push, its flux.

**It is not a proof that a galaxy is steady, or that the action is stable.** Over a galaxy's age that bound is huge.

**How bad the old condition was.** Three pieces of evidence, none of them a theorem about a galaxy. In a box with fields drawn at random, which solve none of their own equations, none of the 266 ripples met it. In boxes whose fields solve the clock's own equation they missed it by as little as one part in 100,000, but the condition is exact, so they are shut out too. And around a cloud held in flat space by hand it shuts out ripples in which the cloud gathers (S6). By hand, on a galaxy that solves all its equations the two conditions should agree.

## What is proved

| | in words | file |
|---|---|---|
| **S1** | **there is a weak galaxy with a working push, and a ripple around it** (below) | [Prof](LCC16_Prof.lean), [Flux](LCC16_Flux.lean), [Ball](LCC16_Ball.lean), [Own](LCC16_Own.lean) for the galaxy; [Turn](LCC16_Turn.lean), [Halo](LCC16_Halo.lean), [S1](LCC16_S1.lean) for the ripple |
| S2 | every ripple of LCC14 is a ripple in the new sense, so S3 to S5 say all that LCC14's did | [S2](LCC16_S2.lean) |
| S3 | such a ripple has a store, `moving` plus `holding` summed over the slice, and this sum is kept | [Law](LCC16_Law.lean), [Keep](LCC16_Keep.lean) |
| **S4** | **no other start, at any length** | [Same](LCC16_Same.lean) |
| **S5** | **none outruns falling matter for long:** the amount of ripple, in squares, summed over the slice, is finite and rises by no more than 12 e^(4 la t) in the time t. The slopes of the clock's rate times the size, of the size and of the drift are bounded by it at every moment | [Bound](LCC16_Bound.lean), [Grow](LCC16_Grow.lean) |
| S6 | how LCC14's condition was too strict: around a cloud in flat space, held there by hand with its own gravity left out, it ties the ripple of the clock's rate to the cloud's density, so that where the cloud is even nothing pulls matter together | [S6](LCC16_S6.lean) |

**Two altered statements are proved false** ([False](LCC16_False.lean)), both by the galaxy and ripple of S1.

- F1: that gravity's two waves alone fix the drift around a galaxy with a push. They do not; turning matter drags the slices along with no wave at all.
- F2: that the amount of ripple never passes 12 times what it was. It does. But here only the count of how far matter has gone grows, because matter that was given a turn keeps turning. Its density, the drift and all speeds stay as they were. That is matter coasting, not a motion that feeds itself.

## The galaxy and its ripple

**What S1 states:** the galaxy is weak (a hundredth of what LCC14 allows), nothing is there beyond r = 4, it solves its own equations for the clock's rate, the push and its flux, and from r = 1 to 2 the push is above its edge and holds up the calm charge exactly. The ripple is nothing for r below 1 and above 2, and somewhere in between the slices drift and calm charge moves against them.

**What the galaxy in the proof is like** (by numbers, [output](lcc16_lean_galaxy.out), not theorems): a round ball of even density, all matter counted. In units of about 13 kpc (alt footing) or 16 kpc (canonical) it ends at r = 3.4 and has about 5e11 or 6e11 suns, 83 per cent of them ordinary. Calm charge reaches to r = 2. The push is on from about r = 0.8 to 3. From r = 1 to 2, where it carries the calm charge, it is 0.10 to 0.20 a0; the edge, where the law of galaxies begins, is at 0.08. The pull there is what the law asks of the ordinary matter inside, to two per cent. One over la is about 110 or 130 million years, from the density alone.

**What the ripple is like:** in four thin layers between r = 1.2 and 1.9 calm charge turns about one axis, two layers one way and two the other, each at a pace that does not change in time. Their spins add up to nothing, so nothing is felt outside. The slices' drift is about a billionth of the layers' pace. Ordinary matter stays at its places, and no other field ripples. The action allows it at all times.

## Checks

- [build.py](build.py) compiles all 112 of our files from source in an empty folder, nothing of ours compiled before, Mathlib as built: no `sorry`, 10 of 10 printed theorems on Lean's three standard axioms alone ([output](build.out)).
- 11 of 11 proofs offered for the wrong statement are refused, among them LCC14's own S3, S4 and S5 offered for the wider ones, and a proof with a hole is seen ([list](LCC16_MUTATE.lean)). The frozen text changed in 18 places, one at a time: each time the proof it should break no longer fits, and the files before it still compile. That shows that the proofs read those places, not that the changed statements are false.
- **The galaxy as it stands in the proof, by numbers in another way** ([program](lcc16_lean_galaxy.py)): 10 of 10 pass; with wrong formulas put in, 3 of the 10 fail ([output](lcc16_lean_galaxy_MUTATE.out)). It was made after the proof.
- Before any proof the frozen formulas were held against numbers got by other routes: 12 of 12 pass ([output](lcc16_known.out)); with wrong formulas put in, 6 of the 12 fail ([output](lcc16_known_MUTATE.out)). The galaxy of that program is another one, with an even pull from r = 1 to 4. For the proof I took one that is shorter to write out; both fit the frozen words.
- An independent reader (a model that saw the files and not my reasons) looked for faults before the freeze: no false formula, 13 faults, mostly words that said more than the formulas.
- **A second reader held a draft of this page against the Lean text.** It found no hole in the proofs and 11 faults in the words. The worst: the draft said that the calm charge turns evenly and the slices go round with it, where in truth thin layers turn against each other and the slices barely follow. It also gave numbers of the chosen galaxy as if S1 stated them. All are put right here.
- **Not blind:** I knew LCC14 and its numbers, and had worked out the galaxy, the ripple and S6 by hand before freezing.

## What this does not say

- **Not that the theory is right. The three failures on record stand: small satellites, the Milky Way, galaxies in clusters.** They do not come from ripples. G8 stays NOT DECIDED.
- **Not that a galaxy is steady, and not that the action is stable.** Small ripples only, to first order in their height.
- **Not that there is a ripple for every start.** S1 writes out one. In it the push does not ripple and no wave passes; it is matter that turns. A wave passing through a galaxy with a push is still not written down in Lean. (Added the same day: that there is one is now proved, around this same galaxy, [LCC17](../LCC17_a_wave_passes_through_a_galaxy_with_a_push/RESULT.md).)
- **It is not a halo that turns as one.** The ripple was made to be short to write out. A halo turning one way would drag the slices outside it too; that one is not written out here.
- **It is not a galaxy like those in the sky.** The law of galaxies holds in it only from r = 1 to 2. At its edge the pull is 0.34 a0 where the law would ask 0.69, and at r = 8 it is 0.06 where the law would ask 0.25, because no calm charge was put there. Its density is even.
- **What holds it up is partly by hand.** The push carries the calm charge from r = 1 to 2. Inside r = 1 the calm charge, and everywhere the ordinary matter, is at rest with nothing said about what holds it. The equations of size and shape are not solved; they cannot be while that is left out.
- **Not, in Lean, that the wider condition is truly wider.** That some ripple meets the new one and not LCC14's is so by the numbers and by hand. S1's ripple meets both.
- **The new condition depends on how places are told.** On a galaxy that does not solve all its equations another way of telling them would drop three other equations. They differ by terms of the size of what is not balanced there.
- **The rest of LCC14's limits stay:** the galaxy is at rest, matter means cold streams, "weak" leaves out neutron stars and black holes, the ripple must fade far away, Lambda = 0, and Lean checks the proofs, not the reading of the action.
- **It is no win over ordinary gravity,** which has the same two waves with no push at all.

Expected before: S1 0.9, S2 0.95, S3 to S5 0.9, S6 0.85, F1 false 0.9, F2 false 0.85. All came in as frozen.

Termination line: LCC16; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.
