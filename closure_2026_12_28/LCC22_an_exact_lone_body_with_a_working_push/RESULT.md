# LCC22 result: an exact lone body with a working push, written out and proved in Lean

2026-12-28, on Carl's request (2026-12-28). **Information only: adopts nothing, moves no gate word.** kappa = 1/2, 5.41 and L* are FITTED; the statements hold for every G > 0 and a0 > 0, so for both footings alike, never pooled. Cold dark energy, never a particle. No data are read. The statements were frozen before the proofs ([FROZEN_CRITERIA.md](FROZEN_CRITERIA.md), [LCC22_Statement.lean](LCC22_Statement.lean)).

## The verdict

**PROVED: all four targets, as frozen.** There is an exact lone body in endless space that the action on record allows, with its push at work, with the full equations of gravity and nothing dropped as small. It is a ball of calm matter at rest. Gravity pulls it in, the push drives it out, and at every place of it but the centre the two cancel. With the record's numbers the push ends a little outside the ball. From there on the metric is exactly Schwarzschild's.

Unlike the layers of [LCC21](../../closure_2026_12_27/LCC21_an_exact_world_with_a_working_push/RESULT.md) it needs neither Lambda below zero nor a threshold rule of an odd kind: Lambda is zero, and the record's own kind of rule and its numbers will do.

**It is not a galaxy.** No ordinary matter is in it, the law of galaxies does not hold in it, and the matter was fitted in so that it stands still. Nothing here says that such a body could come about, or how it answers when it is disturbed.

## What is proved

| | in words | |
|---|---|---|
| **W1** | for all G and a0 above zero, every eps up to 1/2, every depth up to 1/10, and every threshold rule that has a continuous slope where it is read and a value there of at least eps + 2 depth, with Lambda zero, there is such a body: the whole action is stationary at all times and in all of space, under every smooth change of any one field within a bounded piece; the push acts at every place of the ball but the centre, and in a shell beyond its edge (about 0.15% of the radius with the record's eps, up to about half the radius at eps 1/2); in the ball weight and push are above zero and cancel; from the shell's end on the metric is Schwarzschild's. One field is changed at a time; changes that are not smooth or that reach to infinity are not spoken of | proved |
| **W2** | the same with the record's own kind of threshold rule and its numbers: the square of the threshold is a constant plus a multiple of the mean charge, eps = 0.003, threshold 0.0741, any depth up to 0.035 | proved |
| F1 | "with Lambda not below zero, no push acts in a round world at rest" | refuted, by a body with Lambda zero; above zero it stays open |
| F2 | "somewhere in such a ball the push reaches the stretch of its rule that gives the law of galaxies" | refuted: it stays below, for deep balls only just |

Each rests on Lean's three standard axioms alone, with no gap (`sorry`).

**What the proof goes through.** `round_steady` ([LCC22_Round.lean](LCC22_Round.lean)) says: if the functions of the distance that make up a round world at rest obey a list of equations and mild conditions (`Eqs` in [LCC22_Back.lean](LCC22_Back.lean)), then the whole action allows that world, in all of endless space and with a kink of the matter at a few distances let in. This theorem does not know the ball. Its limits: Lambda zero, calm matter alone, a push that stays below the stretch of its rule that gives the law of galaxies, and a flux that is nowhere zero off the centre. The rest of the files solve the list.

## The body, written out

Let del be the depth, D0 the threshold where it is read, k = 1/((1 - eps)(1 - del)^2), K = eps k and L = a0 D0 sqrt(k). Lengths are counted in units of 1/L, with c = 1; t is the area radius, and a dash is the slope in t. Up to t = del, the ball's edge:

- f = (4 + 3 t^2) / (4 + 4 t^2 + t sqrt(4 (1 + K) + (4 + 3 K) t^2)), X = sqrt(1 + K f^2), h = sqrt(1 + t^2), S = h - t X
- pull = L X, push = L sqrt(k) f
- rest mass per unit of volume = L^2 S (2 X + t X' - t/h) / (4 pi G t)
- calm charge per unit of volume = L^2 S (2 (1 + K f) + t K f') / (4 pi G t sqrt(k))

Rest mass times pull equals charge times push. Beyond the edge there is no matter; the flux falls with the square of t, and the push ends where it has come down to the threshold, at t = del sqrt(1 + K f(del)). From there on the metric is Schwarzschild's and the push is zero; the flux goes on, below the threshold, and so do the three flows that keep the action's numbers even. The clock's rate N, the coordinate distance and the potential then follow as integrals: N'/N = (pull/L)/S, and so on. N = S from the push's end on.

**How large it is,** by numbers, with eps = 0.003 and threshold 0.0741 (H0 = 67.4 km/s/Mpc, a0 = 9.36e-11 or 1.13e-10 m/s^2; the two footings are never pooled):

| depth | area radius, canonical / alt | mass, canonical / alt | speed of a circling body at the edge |
|---|---|---|---|
| 0.000001 | 419 / 347 kpc | 8.8e12 / 7.3e12 Msun | 300 km/s |
| 0.035 | 14 / 12 Gpc | 1.0e22 / 8.3e21 Msun | 57,000 km/s |

The pull is about 7.0e-12 m/s^2 (canonical) or 8.4e-12 (alt), at the greatest depth up to 7.2e-12 or 8.7e-12, nearly the same at every distance. The circling speed is that of a free body, seen by an observer at rest at the edge. A ball of the greatest depth would be larger than the Hubble radius (4.4 Gpc), so for nature only very small depths have a meaning.

## The price

- **Lambda is zero,** put in by hand. In nature it is above zero. On the canonical footing a0 is itself tied to the density that Lambda stands for, and so is the constant in the record's threshold rule. Here a0 and the rule are kept while Lambda is set to zero.
- (Added 28 December: [LCC23](../LCC23_an_exact_halo_around_a_mass/RESULT.md) puts a mass in the middle, though not one of ordinary matter. In the calm halo around it the law of galaxies holds, up to a proved small error.)
- **No ordinary matter is in it,** so it says nothing on the law of galaxies. The pull hardly changes with distance: the speed of a circling body grows outwards like the square root of the distance. It is not flat.
- **The matter lies denser toward the centre, like 1/r.** Pull, push and flux do not fade there: they keep their size and only turn, so clock and potential have no slope at the centre itself, and the curvature grows without bound. At the centre the equations hold in the integrated sense. By hand, not in Lean: some such thing is needed, for near a smooth centre the flux is below the threshold, there is no push, and matter cannot rest.
- **The matter is fitted in.** How much rest mass and charge lies at each distance is chosen so that all stands still. The excess of rest mass over charge is at most the share del/(1 - del). Balls of charged dust held in balance in this way have long been known in ordinary gravity (Majumdar, Papapetrou).
- **The number that the threshold reads is chosen.** A lone ball in endless space has the mean charge zero, and the action does not ask that the two agree. Zero is allowed. For any other number one of the helping flows grows outwards without end, in proportion to the distance.

## How it was checked

- **From source.** Every file it rests on was compiled again in an empty folder ([build.py](build.py), [build.out](build.out)): 142 files. The four targets stand in the build program itself, not only in the lane's files. Lean was asked in which files the meaning of the statements is written: ten, all of them the committed ones, byte for byte.
- **Second checker.** Lean's separate checker took every declaration of the 25 LCC22 files once more ([replay.out](replay.out)).
- **Wrong proofs.** 35 are refused, and two proofs with a hole are seen ([LCC22_MUTATE.lean](LCC22_MUTATE.lean)).
- **The frozen text changed** at one place at a time, 43 times: the proofs refuse each. This shows that they hang on these words, not that the changed statement is false.
- **By numbers, without the Lean files** ([lcc22_numbers.py](lcc22_numbers.py), [lcc22_numbers.out](lcc22_numbers.out)): the action was written out again, and its first change vanishes for random smooth changes of the metric, the potentials, the flux and the matter's places, to one part in a billion or better. Each of nine balls spoiled by one percent is seen. What `Lone` says, as far as it can be computed, was tested for 70 sets of numbers; none of 840 tests fails. For the three helping flows, the helper, and changes that depend on time this check says nothing: there the Lean proof stands alone.
- **An independent reader** attacked the statements before the freeze (what it found stands on the frozen page), and proofs and page at the end: it found no false theorem, no circle and no gap, and worked out the ball again with a program of its own. On the page it found one false phrase (outside, the flux goes on), two overstatements (Schwarzschild's metric begins at the push's end, not at the ball's edge; the shell is not thin for every eps), and prices and limits left out. All are mended above.

## Corrected since the freeze

- The frozen page gives 55,000 km/s for the circling speed at depth 0.035. That was pull times radius, with the least pull and without the rods' own growth. The right number is 57,000 km/s. No target uses it.

## What no word here says

- Not that such a body came about, or could; nothing on what small disturbances do to it.
- Not that the law of galaxies holds in it, nor that a real galaxy's halo is such a ball.
- Not that the theory is right. The three failures on record stand (small satellites, the Milky Way, galaxies in clusters).
- Not that any of this is an advantage over ordinary gravity, nor that it is the first of its kind.

## Again

`python3 -I build.py [folder with the Lean packages] [files at a time]`, `python3 -I replay.py [compiled files] [folder with the Lean packages]`, `python3 lcc22_numbers.py`. Files, in the order in which they rest on each other: Statement; Grav, Push, Den, Vary, Out, Line, Back, Pieces, Sum, Act, Fields, Place, Round (a round world of any profile); Inv, Prof, Eqs (from a profile to a world); In, Shell, Glue, Far (this profile); Fit, Lone, Targets, All.
