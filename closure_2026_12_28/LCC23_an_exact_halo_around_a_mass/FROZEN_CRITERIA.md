# LCC23 frozen criteria: an exact halo around a mass, written out in Lean

2026-12-28, on Carl's request (2026-12-28). Committed with [LCC23_Statement.lean](LCC23_Statement.lean). **Information only: adopts nothing, moves no gate word.** kappa = 1/2 and 5.41 are FITTED; the statements hold for every G > 0 and a0 > 0, so for both footings alike, never pooled. Cold dark energy, never a particle. No data are read.

**This page comes before the proofs.** When it was committed, no target below had been proved. The world had been found by hand and tested by numbers.

## 1. What was open

[LCC22](../LCC22_an_exact_lone_body_with_a_working_push/RESULT.md) wrote out an exact lone ball held up by the push and proved that the whole action allows it. But the push in it stays below the stretch of its rule that gives the law of galaxies, so nothing was said on that law.

**The question here:** put a mass in the middle and calm matter around it, so that the push gets strong enough. Is there such an exact world, with all of Einstein's gravity and nothing dropped as small, and does the law of galaxies hold in it?

## 2. The world

Everything is round about one centre, and nothing changes with time. From the centre outwards:

1. **the core:** matter at rest whose rest mass is twice its calm charge;
2. **a gap** without matter, no wider than a quarter of the core;
3. **the halo:** plain calm matter at rest, its rest mass equal to its charge;
4. **no matter.** The push goes on a little and ends. From there on the metric is exactly Schwarzschild's.

Gravity pulls the matter in, the push drives it out, and the two cancel at every place but the centre.

**How large,** by hand, with the record's eps = 0.003 and threshold 0.0741 (H0 = 67.4 km/s/Mpc; the two footings are never pooled). The mass is the core's excess, its rest mass less its charge; the halo is taken out to ten cores:

| mass | core, canonical / alt | halo, canonical / alt | (G M a0)^(1/4), canonical / alt |
|---|---|---|---|
| 1e10 Msun | 4.4 / 4.0 kpc | 5.4 to 44 / 4.9 to 40 kpc | 106 / 111 km/s |
| 1e11 Msun | 14 / 13 kpc | 17 to 140 / 16 to 127 kpc | 188 / 197 km/s |

## 3. The price, said first

- **Lambda is zero,** put in by hand. In nature it is above zero. On the canonical footing a0 is itself tied to the density that Lambda stands for. Here a0 and the threshold's rule are kept while Lambda is set to zero.
- **The mass in the middle is not ordinary matter.** In the action ordinary matter is dust without charge. Nothing holds it up, so it cannot rest where there is a pull. The core is calm matter with more rest mass than charge, which the record allows. What the halo feels of it is its excess. For ordinary matter that would be all of its mass, but a world with ordinary matter in the middle is not written out here.
- **The core's ratio two, the gap and the halo's outer edge are chosen by hand.** In the halo nothing is fitted: the ratio is one, and how dense the matter lies follows from the equations.
- **The core's matter lies denser toward the centre, like 1/r,** and the pull does not fade there. At the centre itself the equations hold in the integrated sense.
- **The number that the threshold reads is chosen,** as in LCC22. Zero is allowed.
- **The law's shape is not explained.** It comes from the push's rule E/(1 + E), which is part of the action. What is new is that the law holds in an exact world with all of Einstein's gravity, and how well.

## 4. The targets, in words

g: gravity's pull in the halo. A: the area radius (girth over 2 pi). M: the core's excess. c = 1.

| | statement |
|---|---|
| **W1** | **there is an exact halo around a mass**, for all G and a0 above zero, every threshold rule with a continuous slope where it is read and a value D0 there of at most 1/8, every eps up to D0/8, every core, and every outer edge from 5/4 to 4/(5 D0) cores, as long as that edge lies within D0^2/100 of the length c^2/a0; Lambda is zero. The whole action is stationary at all times and in all of space, under every smooth change of any one field within a bounded piece. **In the halo g^2/(a0 + g) - eps g = G M/A^2 up to an error of at most 2 a0^2 A**, the push is strong enough for the law's stretch all the way out, and a circling body's v^4 lies between 0.95 G M a0 and 1.2 G M (a0 + g) |
| **W2** | the same with **the record's own kind of threshold rule and its numbers:** eps = 0.003, threshold 0.0741, a halo out to anything from two to ten cores. The speeds of circling bodies at any two places of the halo differ by at most 30 per cent (by numbers 16 per cent), where ordinary gravity of the mass alone would have them fall by a factor of 2.8 |
| F1, to be false | in a round world at rest that the action allows, the push never gets beyond the start of the law's stretch |
| F2, to be false | in every such halo the law of galaxies holds exactly, with no error at all |

`Steady` ("the action allows it") is LCC12's and unchanged. It changes one field at a time, each change smooth and zero outside a bounded piece of space-time, and it may reach over the centre.

## 5. What would count as a failure

- A target that is not proved is reported as not proved. A target that turns out false is reported as false.
- No target is changed after this commit. A mistake in the words of this page is corrected with a date.
- A proof that uses `sorry`, an axiom beyond Lean's three standard ones, or an equation of motion as an assumption does not count.

## 6. Checks that will be run

1. All files built again from source in an empty folder; the axioms of every target printed.
2. Lean's second checker on every new file.
3. Wrong proofs that must be refused, and changed statements for which the proofs must fail.
4. A program in Python, apart from the proofs, that puts the world into the action and tests its first change by numbers.
5. An independent reader who has the statements and the proofs but not this page's hopes.

## 7. What is not said, whatever comes out

How such a world could come about, or that it stays so when it is disturbed. What holds with Lambda above zero. That a real galaxy is such a world. The three failures on record (small satellites, the Milky Way, galaxies in clusters) stand. It is no advantage over ordinary gravity.

## Corrected after the commit

**28 December 2026, at the end of the lane.** The targets stand as committed; no word of [LCC23_Statement.lean](LCC23_Statement.lean) was changed.

- Section 2, point 4, and the header of the statement file: that the push goes on "a little" is true for wide halos only. It ends at 1.07 halo radii for a halo of ten cores and at 2.2 for one of two. Proved is at most 1/sqrt(D0), 3.7 with the record's numbers.
- Section 3: the core's excess is half its rest mass and as large as its charge. So this world does not tell which of the three the halo feels; that it is the excess is worked out by hand.
- Section 4, W1: "every core" means every core small enough for the other conditions; its area radius times a0 is below D0^2/125.
- Section 4: the law is claimed only out to the halo's edge, where the pull is still above a0 D0/(1 - D0), 0.08 a0 with the record's numbers. The page did not say so.
- Section 4, W2: by ordinary gravity of a mass M alone the speeds would fall by a factor of 2.85; the page said 2.8.
- Section 6, point 5: the reader was given the equations in outline.
