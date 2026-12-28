# LCC23 result: an exact halo around a mass of calm matter, with the law of galaxies in it, proved in Lean

2026-12-28, on Carl's request (2026-12-28). **Information only: adopts nothing, moves no gate word.** kappa = 1/2, 5.41 and L* are FITTED; the statements hold for every G > 0 and a0 > 0, so for both footings alike, never pooled. Cold dark energy, never a particle. No data are read. The statements were frozen before the proofs ([FROZEN_CRITERIA.md](FROZEN_CRITERIA.md), [LCC23_Statement.lean](LCC23_Statement.lean)).

## The verdict

**PROVED: all four targets, as frozen.** There is an exact world that the action on record allows, with a mass in the middle and plain calm matter at rest around it, and **the law of galaxies holds in that halo.** With the record's numbers that covers pulls from about a0 down to 0.09 a0. The metric obeys Einstein's full equations there, with matter and push as sources, and nothing is dropped as small. How far the law is off is proved too: by at most 2 a0^2 A, with A the area radius (c = 1).

A small body without calm charge that circles there has nearly the same speed at every distance. With the record's numbers and a halo out to ten cores the largest speed is 16 per cent above the smallest. By Newton's law, around an ordinary mass M, it would fall by a factor of 2.9.

[LCC22](../LCC22_an_exact_lone_body_with_a_working_push/RESULT.md) had the push at work, but too weak for that law. Here it is strong enough all the way out.

**It is still not a galaxy.** The mass in the middle is calm matter, not ordinary matter. Lambda is zero. The world is put together by hand, and all its matter is asked to rest. Nothing here says that such a world could come about, or that it lasts.

## What is proved

Let g be gravity's pull in the halo, A the area radius (girth over 2 pi), and M the core's excess: its rest mass less its charge.

| | in words | |
|---|---|---|
| **W1** | for all G and a0 above zero, every threshold rule with a continuous slope where it is read and a value D0 there of at most 1/8, every eps up to D0/8, every core small enough for what follows, and every outer edge from 5/4 to 4/(5 D0) cores that lies within D0^2/100 of the length c^2/a0, with Lambda zero, there is such a world. The whole action is stationary at all times and in all of space, under every smooth change of any one field within a bounded piece. **In the halo g^2/(a0 + g) - eps g = G M/A^2, up to at most 2 a0^2 A** (worked out by hand, that is never more than 2 per cent of G M/A^2). A circling body's v^4 lies between 0.95 G M a0 and 1.2 G M (a0 + g). One field is changed at a time; changes that are not smooth or that reach to infinity are not spoken of | proved |
| **W2** | the same with the record's own kind of threshold rule and its numbers: the square of the threshold is a constant plus a multiple of the mean charge, eps = 0.003, threshold 0.0741, a halo out to anything from two to ten cores. The speeds of circling bodies at any two places of the halo differ by at most 30 per cent | proved |
| F1 | "in a round world at rest that the action allows, the push never gets beyond the start of the law's stretch" | refuted by one world: in its core the push is about three times a0 |
| F2 | "in every such halo the law of galaxies holds exactly" | refuted by one world: somewhere in its halo the law is not exact |

Each rests on Lean's three standard axioms alone, with no gap (`sorry`). F1 and F2 weigh little: each falls by one example, and exactness was not to be expected.

**What the proof goes through.** `round_steady` ([LCC23_Round.lean](LCC23_Round.lean)) says: if the functions of the distance that make up a round world at rest obey a list of equations and mild conditions (`Eqs` in [LCC23_Back.lean](LCC23_Back.lean)), then the whole action allows that world. LCC22 had this only for a push below the law's stretch; here every strength of the push is let in. Its limits: Lambda zero, calm matter alone, and a flux that is nowhere zero off the centre. The rest of the files solve the list for this world. In the core and in the halo that means a differential equation; Lean proves that it has a solution, and bounds it.

## The world

From the centre outwards:

1. **the core:** calm matter at rest, its rest mass twice its charge. The push there is about three times a0;
2. **a gap** without matter. It ends where pull and push have become equal, at about 1.23 cores;
3. **the halo:** plain calm matter at rest, its rest mass equal to its charge. The pull is about a0 at its start, and 0.09 a0 at ten cores with the record's numbers;
4. **no matter.** The push goes on and ends: at 1.07 halo radii for a halo of ten cores, at 2.2 for one of two (proved: at most 1/sqrt(D0), here 3.7). From there on the metric is exactly Schwarzschild's. The flux and three helping flows go on, without energy.

Gravity pulls the matter in, the push drives it out, and the two cancel at every place but the centre.

**Where the law comes from,** by hand. All rest mass within a distance pulls. All charge within it makes the flux of the push, G times that charge over A^2. In the halo each piece of matter adds as much to the one as to the other, up to small terms. So pull less flux stays G M/A^2, with the core's excess M. The halo is asked to rest, and matter with as much rest mass as charge rests only where pull and push are equal. As long as the pull is above a0 D0/(1 - D0), the push's rule then gives the flux as g/(1 + g/a0) + eps g, and what is left is g^2/(a0 + g) - eps g = G M/A^2. The law is the condition of rest and the push's rule together. The small error comes from the push's own energy and stress, which weigh too, and from gravity's own second order.

**How large it is,** by numbers, with eps = 0.003 and threshold 0.0741 (H0 = 67.4 km/s/Mpc, a0 = 9.36e-11 or 1.13e-10 m/s^2; the two footings are never pooled), a halo out to ten cores. M is the core's excess; its rest mass is 2 M:

| mass M | core, canonical / alt | halo, canonical / alt | speeds in the halo, canonical / alt | by Newton around an ordinary mass M |
|---|---|---|---|---|
| 1e10 Msun | 4.4 / 4.0 kpc | 5.4 to 44 / 4.9 to 40 kpc | 109 to 126 / 114 to 132 km/s | 89 down to 31 / 93 down to 33 km/s |
| 1e11 Msun | 14.0 / 12.7 kpc | 17.2 to 140 / 15.6 to 127 kpc | 194 to 224 / 203 to 235 km/s | 158 down to 56 / 166 down to 58 km/s |

There the law, with its term - eps g, is off by less than one part in a million of its size.

## The price

- **Lambda is zero,** put in by hand. In nature it is above zero. On the canonical footing a0 is itself tied to the density that Lambda stands for, and so is the constant in the record's threshold rule. Here a0 and the rule are kept while Lambda is set to zero.
- **The mass in the middle is not ordinary matter.** In the action ordinary matter is dust without charge. Nothing holds it up, so it cannot rest where there is a pull. The core is calm matter with more rest mass than charge, which the record allows.
- **Which of the core's masses the halo feels, the proof does not tell.** By hand it is the excess, for any ratio. For ordinary matter that would be all of its mass. But in this world, with the ratio two, excess, charge and half the rest mass are one number.
- **Weaker pulls are not covered.** The push's rule has this form only above a0 D0/(1 - D0), 0.08 a0 with the record's numbers, and the widest halo of W1 ends just above that, at 0.086 a0. Further out the rule is another one, and nothing is said. So the far outskirts of a galaxy are left open.
- **The term with eps belongs to it.** Without it, g^2/(a0 + g) = G M/A^2 is off by 3.7 per cent at ten cores with the record's numbers, and by up to 13 per cent where eps is D0/8.
- **The law's shape is put in, not explained.** It comes from the push's rule, which is part of the action. What this lane adds is that it holds in an exact world, and how well.
- **Chosen by hand:** the core's ratio two, the halo's ratio one, where the halo ends, and that all matter rests. How dense the matter lies follows from the equations.
- **The core's matter lies denser toward the centre, like 1/r,** and the pull does not fade there; it turns over from one side to the other. At the centre the equations hold in the integrated sense.
- **The number that the threshold reads is chosen,** as in LCC22. Zero is allowed.
- **The halo is heavy.** With the record's numbers and ten cores the mass seen from outside is 12.2 M.

## How it was checked

- **From source.** Every file it rests on was compiled again in an empty folder ([build.py](build.py), [build.out](build.out)): 165 files. The four targets stand in the build program itself, not only in the lane's files. Lean was asked in which files the meaning of the statements is written: all of them are the committed ones, byte for byte.
- **Second checker.** Lean's separate checker took every declaration of the 24 LCC23 files once more ([replay.out](replay.out)).
- **Wrong proofs.** 49 are refused, and two proofs with a hole are seen ([LCC23_MUTATE.lean](LCC23_MUTATE.lean)).
- **The frozen text changed** at one place at a time, 51 times: the proofs refuse each. This shows that they hang on these words, not that the changed statement is false.
- **By numbers, without the Lean files** ([lcc23_numbers.py](lcc23_numbers.py), [lcc23_numbers.out](lcc23_numbers.out)): the action was written out again, and its first change vanishes for random smooth changes of the metric, the potentials, the flux and the matter's places, at six places from the centre to the push's end, to two parts in a hundred million or better. All nine worlds spoiled by one per cent are seen. What `Galaxy` says, as far as it can be computed, was tested for 80 sets of numbers; none of 1360 tests fails. There the error of the law lay between -0.010 and 0.182 times a0^2 A. For changes of the three helping flows and of the helper, and for changes that depend on time, this check says nothing: there the Lean proof stands alone.
- **An independent reader,** who was given the equations in outline, read statements, proofs and page. It found no false theorem, no circle and no gap, and worked the world out again with a program of its own; the numbers agree. About half of the files it read only by their statements. On the page it found 17 faults: words that said too much, and limits left out. The gravest were that excess, charge and half the rest mass are one number here, that the core's own rest mass is 2 M, and that the law's lower end was not named. All are mended above.

## What no word here says

- Not that such a world came about, or could; nothing on what small disturbances do to it.
- Not that a real galaxy is such a world, nor that the law holds with ordinary matter in the middle.
- Not that the action is Einstein's alone: the push and its clock are part of it.
- Not that the theory is right. The three failures on record stand (small satellites, the Milky Way, galaxies in clusters).
- Not that any of this is an advantage over ordinary gravity, nor that it is the first of its kind.

## Again

`python3 -I build.py [folder with the Lean packages] [files at a time]`, `python3 -I replay.py [compiled files] [folder with the Lean packages]`, `python3 lcc23_numbers.py`. Files, in the order in which they rest on each other: Statement; Push, Den, Back, Pieces, Sum, Act, Fields, Place, Round (a round world of any profile, the law's stretch let in); Prof, Eqs (from a profile to a world); Law, Ratio, Mat (matter of a fixed ratio); Void, Size, Far (the gap, the bounds, the empty outside); Parts, Glue, Fit, World, Targets, All.
