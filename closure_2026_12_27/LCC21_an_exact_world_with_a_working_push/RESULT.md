# LCC21 result: an exact world with a working push, written out by formulas and proved in Lean to be allowed by the whole action on record. At a price

2026-12-27, on Carl's request (2026-12-27). **Word: PROVED.** W1 to W3 hold exactly as [frozen](LCC21_Statement.lean) before their proofs (commit 88ae2e010f here; the public copy numbers it differently), and the three altered statements are proved false ([rules page](FROZEN_CRITERIA.md)). **Information only: adopts nothing, moves no gate word.** kappa = 1/2 and 5.41 are FITTED; the statements hold for every G > 0 and a0 > 0, so for both footings alike, never pooled. Cold dark energy, never a particle. No data were read.

**In plain words.** The [action on record](../../closure_2026_12_24/FTC2_the_whole_theory/CARLS_DECISION_2026-12-26_EVEN_CLOCK_ON_RECORD.md) has a push that sets in where the flux of calm charge passes a threshold. The Lean pages LCC13, 15, 18, [19](../../closure_2026_12_26/LCC19_across_the_moments_when_the_push_sets_in/RESULT.md) and [20](../LCC20_what_joins_the_two_sides/RESULT.md) say what holds for every world that the whole action allows. None of them wrote out one in which the push acts. ([LCC16](../../closure_2026_12_26/LCC16_a_galaxy_with_a_push/RESULT.md) wrote out a weak galaxy with a push, but some of its equations are not solved.) So one could ask whether there is any.

**There is.** It is written out by formulas, with the full equations of gravity and nothing dropped as small:

> A box of flat sheets, repeated on all sides, in which nothing changes with time. In two layers per box gravity pulls along the height. There the push acts, and it holds up matter that rests: at every place gravity's pull on its rest mass and the push on its calm charge cancel, and in the layers neither is zero. Outside the layers there is neither pull nor push. A very little matter runs along the sheets, in the layers only, at about half the speed of light.
> Lean proves that the whole action is stationary there, at all times, under every change of every field, all ten parts of the metric among them. This holds for every G, a0, eps and threshold value above zero, and for every depth up to 1/1000. (The clock's rate varies over the box by at most the depth, and by at least a third of it.)

## The price

- **Lambda is below zero.** In nature it is above zero. And it is large: with the record's threshold and eps, at a depth of 1/1000, some 220 times nature's in size on the canonical footing and some 320 times on alt (by hand), and more at smaller depths. The mean rest mass goes with it: some 150 and some 220 times the critical density.
- **The threshold rises very steeply with the mean charge:** at a depth of 1/1000 at least a million times as steeply as in proportion (proved), by numbers thirty million times or more. By the record's own rule the threshold's square is a constant plus a multiple of the mean charge, neither number below zero; that rises at most like the square root.
- **The matter is fitted in.** The threshold's rule, Lambda, the size of the box and the matter are chosen anew for each depth. By numbers the calm charge is 4 + eps times the rest mass; for nature LCC13 takes it as at most equal. What runs along the sheets is four cold streams, together about a millionth of the rest mass at a depth of 1/1000; they stand in for a gas with pressure, which the action does not have.
- **Pull and push are weak.** The push stays below a0 times the threshold (proved); by numbers it reaches about half of it. That is the first stretch of its rule; the law of galaxies belongs to the next one (by hand).

**So this is a proof that the action's equations can hold together, exactly, with a push at work. It is not a picture of our universe, nor a world of the record's own threshold rule.**

**Is the price needed? In Lean, yes, for every world of this kind.** This was proved after the freeze and stands beside the frozen text. Take any world at rest made of flat sheets in a box with glued sides (lengths along three straight axes, the helper zero), with any number of kinds of matter, spread without jumps and nowhere below zero, each kind at rest or running along the sheets at one pace:

> 1. If there is rest mass or an acting push, Lambda is below zero. This comes from the energy equation, which ordinary gravity has too, and from the box; not from the push.
> 2. If there is rest mass, the push acts somewhere. Without a push at work no such box holds any rest mass. (Ordinary gravity is that case; by hand.)
> 3. The threshold must then rise more steeply than in proportion to the mean charge, at least (rest mass + H + W) / H times as steeply. W is what the push stores, H its pull times its flux less W, all three summed over the slice with the clock's rate. The weaker the push beside the rest mass, the steeper.
> 4. So with the record's own rule there is neither rest mass nor an acting push in any such world whose mean charge is above zero.

By numbers, of the steepness of the world written out here point 3 needs all but a thousandth for eps = 0.003, 84 per cent for eps = 1, 57 for eps = 4 and 15 for eps = 30. For large eps, then, it is far steeper than it would have to be.

**What point 4 leaves out.** In the record's rule the constant stands for Lambda's share today, which is above zero. If the constant followed Lambda, it would be below zero in such a box. Such a rule gives no threshold at all for small mean charges. Points 1 to 3 hold for it too, wherever it gives one; point 4 does not cover it.

**For boxes of any shape** W3 says less, but says it for all: where the spreading of the slices does not change and Lambda is not above zero, a push that acts needs a threshold that rises more steeply than the mean charge to the power 2/3. The record's rule does not. For worlds at rest Lambda above zero is no way out, by a known theorem that is not proved in Lean here ([Schoen and Yau 1979](https://annals.math.princeton.edu/1979/110-1/p04); [Gromov and Lawson 1980](https://www.ihes.fr/~gromov/wp-content/uploads/2018/08/826.pdf), Corollary A): a box with glued sides has no shape whose scalar curvature is above zero somewhere and below zero nowhere. Lambda above zero would ask for one; so would Lambda zero with any rest mass or an acting push. So a working push under the record's own rule, with a mean charge above zero, needs a world that changes with time, a lone body in endless space, or a closed space of another kind than such a box. None of these is written out here.

## What is proved

| | in words | file |
|---|---|---|
| **W1** | **there is an exact world with a working push,** for all G, a0, eps and threshold values above zero and every depth om up to 1/1000: `Held` lists all that is claimed of it | [World11](LCC21_World11.lean), with [Allowed](LCC21_Allowed.lean) |
| W2 | for eps up to 1 it lies within the limits of LCC13's theorem: every motion of the same stuff in the same state at one moment, numbered at the same pace, has the same clock's rate and the same push there, and changes at that moment as this world does. So that theorem speaks of worlds with a push at work | [W2](LCC21_W2.lean) |
| **W3** | **the price for boxes of any shape:** (a) the power 2/3; (b) with a threshold whose square is a constant plus a multiple of the mean charge (neither number below zero, the mean charge above zero) and Lambda not above zero, no push acts where the spreading of the slices does not change | [Price](LCC21_Price.lean), [W3](LCC21_W3.lean) |

| altered statement | |
|---|---|
| F1: "in a world at rest of flat sheets no push acts" | **false:** W1's world ([F1](LCC21_F1.lean)) |
| F2: "there is a motion in which the push acts everywhere on a slice" | **false:** on every slice the push is silent at some place ([W3](LCC21_W3.lean)) |
| F3: "with Lambda not above zero, a world at rest of flat sheets with an acting push can be had with a threshold that does not read the mean charge" | **false:** W3 ([W3](LCC21_W3.lean)) |

**Beside the frozen text,** stated and proved after it ([Beside](LCC21_Beside.lean)):

| | in words |
|---|---|
| **`flat_price`** | the four points above (`Price` in [Flat](LCC21_Flat.lean); point 1 in [Below](LCC21_Below.lean)) |
| `w1_pays` | W1's world is one of those worlds |
| `ways_meant` | the streams' pace is a number above zero, as was meant (see the corrections) |

## The world in formulas

x is the height, om the depth, r0 = 1/(4 + eps), L = 2 r0 om/(a0 D0), and [a] stands for a where a is above zero and for 0 elsewhere. All is of period 2 pi in x. c = 1. Every vector stands along the height; the helper is zero.

| | |
|---|---|
| two shapes | q = [1 - 4 cos^2 x], above zero in the layers only; B = [4 cos^2 x - 1] |
| clock's rate | N = 2 L (1 + F), F = om times the integral of [1 - 4 u^2]^4 from u = cos x to 1; the slope of F is w = om sin x q^4, and w' is the slope of w |
| lengths along the sheets | h_22 = h_33 = L^2 b^2, b = exp(om^2 q^5/40)/(1 + F) |
| length along the height | h_11 = L^2 E, E = (1 - eps r0^2 (1 + 2 w')^2 - (1 + F)^2 om^2 cos^2 x)/(1 + F) |
| the push's potential | y = (Y0 - R)/(1 + F), R = r0 (F + w^2), Y0 the mean of R over the slice |
| the third potential | kap = -(r0 + Y0)/(1 + F) |
| the flux, and the vector that keeps N kap even | P = Q = -(2 r0 om sin x/sqrt(sin^2 x + B^2) + eps j)/(4 pi G L^2 sqrt E), j = r0 w (1 + 2 w')/(sqrt E (1 + F)) |
| the even numbers | nu = mu = m1 = 1/(8 pi G r0 L^2) |
| the law | Lambda = -1/L^2, lambda = 0; threshold D0 exp(tau (m - m1)/D0) at the mean charge m, tau = 4 pi G L (r0 + Y0) I0/(a0 I1), I0 the integral of sqrt E b^2 over the period, I1 that of b^2 times the size of the slope of R |
| the two vectors that keep nu and mu even | with V = (1 + F) sqrt E b^2: V Z is the integral of V y from 0, V Xi that of V kap + b^2 (size of the slope of R) (r0 + Y0) I0/I1 |
| the matter | rest mass and calm charge of the resting kind and of the four streams, each as a function of the height: `M0`, `m0`, `Ms`, `ms` in [World3](LCC21_World3.lean); the streams' dx/dt along the sheets is 1, by the local clock and the local lengths about half the speed of light |

## How the world is made, and how the proofs go

- **The world.** Given by hand are the clock's rate, the push's potential, one more function of the height (om cos x), and how the flux turns round outside the layers, where the push is silent. All else follows from them without solving a differential equation: the lengths, the flux in the layers, kap, and how much rest mass and calm charge lies at each height. The formulas use sines and cosines, one exponential, square roots, the two cut-off shapes q and B (so that the push starts softly at a layer's edge) and a few integrals over the box ([World1](LCC21_World1.lean) to [World10](LCC21_World10.lean)).
- **Allowed by the whole action.** For any flat sheets at rest of this make, eleven equations between functions of the height, with the push on the first stretch of its rule, are enough for the action to be stationary under every change of every field ([Grav](LCC21_Grav.lean) to [Allowed](LCC21_Allowed.lean)). They are not put in by hand: Lean takes the first change of LCC11's `dens` and of the matter, for any change of any field, and shows that these equations make it zero.
- **The equations hold** by plain algebra ([Alg](LCC21_Alg.lean), [World5](LCC21_World5.lean), [World6](LCC21_World6.lean)). That the push stays on its first stretch, and that no matter is below zero anywhere, is shown by bounds ([World4](LCC21_World4.lean), [World7](LCC21_World7.lean), [World9](LCC21_World9.lean)).
- **W3.** If threshold and flux both grow by one factor, the push does not get smaller. So what the push stores, less what it gives when it is let go, is bounded by what the threshold takes. Summed over a slice with LCC13's equation for the clock's rate this gives the power 2/3.
- **Flat sheets.** All lengths across the sheets are changed twice as much as those along them, by one number in the whole box. Gravity's own part does not answer to that. What is left, with the equation for the clock's rate, is a balance: what the threshold gives on one side; rest mass, W and H on the other.

## Corrected after the freeze

No formula was touched; the whole list stands at the end of the [rules page](FROZEN_CRITERIA.md). The first three matter most:

- **`ways` asks more than was meant.** It says "there is r > 0", and Lean reads that r as a whole number, because nothing in the line says otherwise. Meant was any pace above zero. The world as it was found runs at the pace 1/2. The entry is met exactly as frozen, by the same world with its time numbered twice as fast, so that the pace is 1. It was missed before the freeze, by the first reader too.
- **"Not shown to be needed"** stands on the frozen page about the steep threshold. For flat sheets at rest it is shown now, with the least that is needed.
- **"By hand, for flat sheets at rest and any Lambda"** stands in the statement file, beside the words that W3 is silent for Lambda above zero. The sentence is right and now proved, but for Lambda above zero it is empty: there is no such world with rest mass or an acting push at all.

## Checks

- **Everything was compiled again from source** into an empty folder, from LCC1 on: 186 files, with Lean v4.34.0-rc2 and Mathlib as pinned ([build.py](build.py), [out](build.out)).
- **All six statements are settled as frozen,** three true and three false, each on Lean's three standard axioms alone; no hole anywhere. The three theorems beside the frozen text rest on the same three.
- **What the statements mean is pinned.** Asked, Lean says that everything they name is written in ten statement files, of LCC1, 2, 3, 9 to 13, 19 and 21. All are byte for byte the committed ones.
- 35 wrong proofs are refused, and both holes put in on purpose are seen. 48 changes of single places in the frozen text are refused, each by the named file, while a changed comment is accepted. A refusal shows that this proof hangs on these words, not that the changed statement is false.
- **Lean's second checker** went once more through every declaration of this lane: all 38 files pass ([replay.py](replay.py), [out](replay.out)). The files of the lanes below were not sent through it again.
- **By numbers, apart from Lean** ([lcc21_numbers.py](lcc21_numbers.py), [out](lcc21_numbers.out)): the formulas above were put into the whole action, written out again from its definitions, for five pairs of eps and depth. What is left of each of its equations goes to zero as the steps along the height get finer, and the force on each kind of matter is zero to rounding. Six worlds with one thing put slightly wrong are seen to fail. The signs of the matter, the stretch of the push's rule and the balance of `flat_price` hold as proved. The program takes the first stretch of the push's rule as given and then checks it, and tests forces along the height only.
- **Two independent readers.** One attacked the draft before the freeze; what they found is on the rules page. The other attacked proofs, words and this page after the proofs. They found no proof broken and nothing false, empty or circular in the statements, but twelve places on this page that said more than the formulas or left something out, and six smaller ones after these were mended: among them how fast the streams run, how large the calm charge and Lambda are, what the record's rule assumes about its two numbers, and that for large eps the threshold is steeper than needed. All are mended above.

## What this does not say

- **Not that nature is so.** Lambda below zero, a threshold this steep, fitted matter in endless layers: none of it is found.
- **Not how such a world could come about,** and not what happens when it is disturbed.
- (Added 28 December: a lone body in endless space needs none of this price. [LCC22](../../closure_2026_12_28/LCC22_an_exact_lone_body_with_a_working_push/RESULT.md) writes one out, with Lambda zero and the record's own kind of threshold rule, and proves in Lean that the whole action allows it.)
- **Not that a push can work under the record's own threshold rule.** At rest in a box with glued sides it cannot, with the rule's two numbers not below zero and a mean charge above zero: for flat sheets this is proved, for other shapes it is proved for Lambda not above zero and follows from the known theorem else. For worlds that expand, and for a lone body, nothing is shown here either way.
- **Not that the law of galaxies holds in it.** The push is too weak for that stretch of its rule.
- **Not that one threshold rule serves all these worlds.** Each depth has its own.
- **Not that the theorems about later times** (LCC15, 18, 19, 20) speak of this world. In theirs no matter runs along the sheets.
- **Not that the theory is right, and no win over ordinary gravity.** The three failures on record stand (small satellites, the Milky Way, galaxies in clusters). Nothing here touches kappa, 5.41, the threshold or eps, which are put in by hand.
- **Lean checks the proofs, not the reading of the action.** The action is LCC11's `dens`, and "the action allows it" is LCC12's `Steady`.

Expected, written down before the proofs: W1 done 0.8; all of it done 0.7; a statement found false or empty 0.05; the next reader finds at least one sentence that says more than its formula 0.7. All was done; no statement was false or empty, though one entry asked more than was meant; the reader found such sentences.

Termination line: LCC21; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.
