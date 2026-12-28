# LCC20 result: most of what LCC19 put in by hand at the later moments is what the action itself asks for. Proved in Lean for the action on record, within stated limits

2026-12-27, on Carl's request (2026-12-27). **Word: PROVED.** R0 to R5 hold exactly as [frozen](LCC20_Statement.lean) before their proofs (commit d62057d5bd here; the public copy numbers it differently), and all five altered statements are proved false ([rules page](FROZEN_CRITERIA.md)). Some frozen words said more than their formulas; they are corrected below. **Information only: adopts nothing, moves no gate word.** kappa = 1/2 and 5.41 are FITTED; the statements hold for every G > 0 and a0 > 0, so for both footings alike, never pooled. Cold dark energy, never a particle. No data were read.

**Words used here.** Stationary: small changes do not change the action to first order. The helper is the field that keeps the slices growing evenly. k_ij is how a slice bends, with the helper's part taken off. The even numbers are the same all over a slice: nu, mu, and kap times the clock's rate. A bit is a bit of matter.

**In plain words.** The [action on record](../../closure_2026_12_24/FTC2_the_whole_theory/CARLS_DECISION_2026-12-26_EVEN_CLOCK_ON_RECORD.md) has a push that sets in where the flux of calm charge passes a threshold. [LCC19](../../closure_2026_12_26/LCC19_across_the_moments_when_the_push_sets_in/RESULT.md) followed worlds made of flat sheets across the moments at which the push springs up in further layers, loses one or joins two. How the fields pass such a moment was put in by hand there: lengths, k_ij, clock's rate, push, even numbers, and places and speeds of matter do not jump. The question here is how much of that the action asks for itself.

Every world here fills a box with glued sides and is **made of pieces**: the action allows it before and after such a moment; at the moment its lengths and the places of matter do not jump; everything else but the helper comes to some value from each side, and the two may differ.

> 1. **k_ij and the speed of matter with rest mass cannot jump.** Ask besides only that the action is stationary at the moment too, under small changes of the lengths in the clock's slices and of the places of matter. This holds for worlds of any shape and needs no limits. Speed is meant by the clock's own time. Such changes give no more than that.
> 2. **Nor can the clock's rate, nor the push where it acts,** within the limits and once four things have a name that the action leaves open. Lengths and places do not jump by assumption, k_ij and speeds by point 1. So the world is in the same state just before and just after, and the equations on the two sides fix these fields from the state.
> 3. **So LCC19's rule amounts to this:** within the limits, a world made of pieces passes as LCC19 asks if and only if the four names are in order and the action is stationary at the moment. It is then stationary there under every change of any one field.
> 4. **"One state, one course" stands with less put in by hand.** Take two worlds of flat sheets, with one kind of gravity wave let in, made of the same stuff. At one time between such moments they agree in lengths, in how fast these change, and in where matter is and how it moves. If both are numbered alike at all times and the first stays within the limits, they agree before and after, also across all such moments, and the push acts at the same events in both. This reaches no pair of worlds that LCC19 did not reach: the reason is new, not the reach.

**No world in which the push acts is known in Lean to belong to this class.** The examples written out hold no calm charge, and no push acts in them. That worlds with a push pass such moments is known by numbers, and not for every field asked for here. (Added the same day: [LCC21](../../closure_2026_12_27/LCC21_an_exact_world_with_a_working_push/RESULT.md) has since written out a world in which the push acts, at a price. By LCC19's X0 and R0 below it belongs to this class, at any moments that do not pile up. But it is at rest, so nothing changes at such a moment; and some of its matter runs along the sheets, so R3 and R4 do not speak of it.)

**What stays by hand:**

- **That the lengths in the slices and the places of matter do not jump themselves.** Assumed, as in LCC19.
- **The values from each side:** of every other field but the helper, of k_ij, and of the slopes listed in the statement file (`Halves`). Besides, near the moment the clock's rate stays above zero and matter slower than light, both by some margin; the threshold has a continuous slope there; and such moments do not pile up.
- **The four names:** the value at the one moment itself; how fast the slices are numbered, on the mean of the box; the flux where the push acts on neither side; the speed of bits without rest mass. All four are parts of LCC19's rule. The last is a real assumption if such bits carry charge; in point 4 there are none of that sort.
- **The limits,** as in LCC19, for points 2 to 4: enough rest mass, a clock's rate that varies by at most one half over a slice, a shallow potential of the push, eps at most 1, and slices that grow or shrink at least as fast as Lambda alone would make them (this last is not asked at the moment itself).
- **For point 4 also:** all charge carried by matter with rest mass, a threshold with two continuous slopes, and both worlds numbered alike at all times.

**What it is worth.** At the joint less is put in by hand than before; of each side more is asked. It is the same kind of condition as the one long known in Einstein's gravity for joining two pieces of space-time at a slice with no layer in it (Lanczos, Darmois, Israel). So nothing about the method is new, and nothing is won over ordinary gravity, which has the same rule for its own bending and no push. It is no sign that the theory is right: the three failures on record stand (small satellites, the Milky Way, galaxies in clusters).

## What is proved

`Halves` is a world made of pieces that meet at certain moments Z; between them it is a motion as in LCC19's first set. `Firm` asks that the action is stationary, also at Z, under changes of lengths and places alone; `Steady`, under every change of any one field. `Names` are the four names, `Passes` is LCC19's by-hand rule.

| | in words | file |
|---|---|---|
| R0 | the class holds LCC19's first set, whatever moments that do not pile up one calls Z, and more moments may be added; `Steady` asks for `Firm` | [Zero](LCC20_Zero.lean) |
| **R1** | **the action accepts it:** `Halves` and `Passes` give `Steady` at all times, for worlds of any shape | [Accept](LCC20_Accept.lean), [Pairs](LCC20_Pairs.lean) |
| **R2 (a)** | **the action asks for it:** `Halves` and `Firm` give no jump of k_ij, of its slopes along the slice, and of the speed of matter with rest mass by the clock's own time | [R2a](LCC20_R2a.lean) |
| **R2 (b)** | with the names and within the limits they give all of `Passes` | [R2b](LCC20_R2b.lean), [Pass](LCC20_Pass.lean), [Pass2](LCC20_Pass2.lean) |
| **R3** | **one state, one course, and the push acts at the same events,** with `Halves`, `Firm` and `Names` in the place of `Passes` for both worlds, numbered alike at all times; of the second no limits are asked | [Course](LCC20_Course.lean) |
| R4 | nothing is left beside matter, box and wave near a given world; the other world may have such moments of its own | [Course](LCC20_Course.lean) |
| R5 | for a world made of pieces, within the limits and with the names, `Steady`, `Firm` and `Passes` say the same | [Both](LCC20_Both.lean) |

| altered statement | |
|---|---|
| F1: "the pace of the numbering needs no name" | **false** ([ShutA](LCC20_ShutA.lean)): a universe, alike everywhere, whose clock's rate is twice as high from some moment on, by the numbering of its slices alone |
| F2: "the flux needs none where the push does not act" | **false** ([ShutD](LCC20_ShutD.lean)): a universe with a flux, alike everywhere, that jumps from nothing to half the threshold |
| F3: "the speed of bits without rest mass needs none" | **false** ([ShutC](LCC20_ShutC.lean)): bits with neither rest mass nor charge that set off at some moment. For charged bits without rest mass no example is given |
| F4: "the action need not be asked at the moments" | **false** ([ShutB](LCC20_ShutB.lean)): LCC19's universe that parts along its sheets up to a moment and closes from then on |
| F5: "nothing is won over LCC19's first set" | **false** ([ShutA](LCC20_ShutA.lean)): a universe whose clock's rate has a corner in time. That is a corner in how the slices are numbered, no more |

**Beside the frozen text,** proved after it, in the main by the second and the third reader ([Beside](LCC20_Beside.lean)):

| | in words |
|---|---|
| **`names_and_firm`** | point 3: for a world made of pieces, within the limits, `Passes` holds if and only if `Names` and `Firm` do |
| `firm_iff` | for a world made of pieces, `Firm` says that k_ij and the speed of matter with rest mass do not jump, and nothing else |
| `even_told` | nu and mu cannot jump in a world made of pieces: each is a total charge over the slice's volume, and the volume does not jump where the lengths do not |
| `quiet_side` | from a side on which the push acts nowhere, its potential and kap come to zero, with nothing asked at the moment |
| `silent` | in a world that the action allows, where clock's rate and potential are alike at every place of each slice, the push acts nowhere. So no example alike everywhere can show an acting push |
| `met` | some world, taken as both worlds of R3, meets all that R3 asks, and all that R5 asks, and is no motion of LCC19's first set: the one of F5. Two different worlds are not shown |
| `pace_needed` | R3 is false if the two worlds are numbered alike at the one time only |

**Which part of `Passes` is a result.** In the hypotheses already, or told by them at once: that the world is a motion between the moments; that lengths and places do not jump, nor their slopes along the slice; a bound on how fast lengths change; that the clock's rate stays above zero and matter slower than light; nu and mu; and by the names the value at the moment, the mean pace, the flux where no push acts, and the speed of bits without rest mass. Results: no jump of k_ij, of the speed of matter with rest mass, and of the clock's rate (but for its mean pace); if the push acts anywhere just before or just after, none of its potential and of kap either; and none of its flux where it acts on one side at least.

## How the proofs go

- **The action's word at a moment.** At finitely many moments the action still has a first change if what it reads comes to a value from each side ([Vary](LCC20_Vary.lean), [Side](LCC20_Side.lean), [Val](LCC20_Val.lean), [First](LCC20_First.lean), [FirstV](LCC20_FirstV.lean)). A change that is not zero at the moment is cut off around it, more and more narrowly. What the cut costs goes to the jump of what a rate of change is paired with, summed over the slice ([Jump](LCC20_Jump.lean), [Slope](LCC20_Slope.lean), [Reads](LCC20_Reads.lean)). For the lengths that pair is made of k_ij, for the places it is the momentum of the bit ([Cov](LCC20_Cov.lean), [Matter](LCC20_Matter.lean), [Asks](LCC20_Asks.lean)). Since the change may be put anywhere, the pair has no jump anywhere.
- **From k_ij and the speeds to the rest.** What a world comes to from one side of a moment is written as a slice of its own, and all equations of a slice hold for it ([Ice1](LCC20_Ice1.lean) to [Ice5](LCC20_Ice5.lean)). LCC19's proof that the state of a slice fixes its clock, push and even numbers uses only what holds on that one slice. It is written out in that form ([LeafA](LCC20_LeafA.lean), [LeafB](LCC20_LeafB.lean), [LeafC](LCC20_LeafC.lean)) and used for the two sides.
- **The way back.** If no pair jumps, what a cut costs goes to zero, for all ten parts of the metric.
- **One course.** The limits are asked of the first world only. Take, on one side of the time t, the nearest moment at which it is not yet known that the second world passes. Up to there both pass and are one by LCC19's Y1. So what the second comes to is what stands in the first, and that is within the limits.

## Corrected after the freeze

The frozen page and comments said too much in some places. The readers found them; no formula was touched. The rules page carries the whole list with a date. The main ones:

- They count nu and mu among what may jump and among what is won. Both are wrong (`even_told`).
- The title of the statement file names two entries that stay by hand. There are more: the names, the limits, and the values from each side.
- They do not say that for the later course both worlds must be numbered alike at all times. The formula asks it.
- The words for R5 leave out the names. Without them it fails: F1, F2 and F3 are such worlds.
- That fields come to a value from each side was called known by numbers. LCC19's programs hold the threshold constant and do not compute kap and the vectors that keep the even numbers even.

## Checks

- **Everything was compiled again from source** into an empty folder, from LCC1 on: 415 files, with Lean v4.34.0-rc2 and Mathlib as pinned ([build.py](build.py), [out](build.out)).
- **All eleven statements are settled as frozen,** six true and five false, each on Lean's three standard axioms alone; no hole anywhere. The seven theorems beside the frozen text rest on the same three.
- **What the statements mean is pinned.** Asked, Lean says that everything they name is written in 14 statement files, of LCC1, 2, 3, 9 to 13, 15, 18, 19 and 20. All are byte for byte the committed ones.
- 42 wrong proofs are refused, and both holes put in on purpose are seen. 67 changes of single places in the frozen text are refused, each by the named file, while a changed comment is accepted. A refusal shows that this proof hangs on these words, not that the changed statement is false.
- **Lean's second checker** went once more through every declaration of this lane: all 37 files pass ([replay.py](replay.py), [out](replay.out)). The files of the lanes below were not sent through it again.
- **What the numbers show, and what not.** LCC19's program [lcc19_across.py](../../closure_2026_12_26/LCC19_across_the_moments_when_the_push_sets_in/lcc19_across.py) follows a world with a working push across one moment of each of four kinds. The action stays the same to first order if the world passes as LCC19 asks. If the wave's beat turns round at the moment, so that k_ij jumps, 1 to 5 per cent of the pieces that should cancel are left over in the two lengths along the sheets. That is what R1 and R2 (a) say. It is no proof: one world of each kind, the threshold held constant, kap, mu, Q, Z and Xi not computed, and only changes that keep sheets flat and axes straight.

**The readers' part.** Three, one after the other; none had a part in what they read.

- The first attacked two drafts of the statements before they were frozen. It found no target false, no altered statement true and none empty. A target was dropped because it hung on the way Lean writes gravity; the rules page says how.
- The second attacked statements, proofs and frozen words after the proofs. It checked from outside that each theorem is the frozen statement, that no integral is zero for a bad reason, and that the hypotheses can be met. It found no theorem false, no circle and no bent definition. It refuted one frozen claim in Lean (nu and mu), showed what the action's word at the moments is worth (`firm_iff`), and found nine more places where words say too much or leave something out.
- The third held a draft of this page, the corrections and the sentences for older pages against the formulas. It found no formula, theorem or counter-example wrong, but in 19 points the words were wrong or left something out. The gravest: point 4 did not say that both worlds must be numbered alike at all times. The reader proved that this is needed (`pace_needed`), and it proved point 3.
- All this is mended here or, for the frozen words, corrected with a date. No reader has seen the page since.

## What this does not say

- **Not that a world with a push comes to such a moment,** or with a value from each side. If the push is silent on both sides, its potential and kap are zero on both. By hand, within the limits, with the names and if the action holds at the moment too, nothing that the action feels then has a corner there but the numbering. So what R2 (b) to R5 are for are worlds with a push, and of these none is written out.
- **Not that lengths and places cannot jump.** By hand the action does not clearly forbid a jump of the lengths. Lean's form of it, read event by event, gives a jump in either no cost.
- **Not that the full bending does not jump.** How fast the lengths change is only bounded. By LCC19's numbers it jumps where a whole stretch of heights reaches the threshold at once.
- **Not that every world of LCC19's second set is covered.** A value from each side is asked here also of how fast lengths and clock's rate change, of the slopes of the push's potential, and of the vectors that keep the even numbers even; and a continuous slope of the threshold.
- **Not what the record's own form of gravity says under every change.** Lean's `dens` writes gravity by first slopes. Where the clock's rate jumps, a change of the drift feels that in this form and, by hand, not in the record's. Changes of lengths and places feel the same in both, this too by hand. So R2 to R4 rest on these alone.
- **Not compared in point 4:** the helper beyond its spreading, the flux where the push is silent, the vectors Q, Z, Xi, bits without rest mass; at the moments themselves also not how fast the lengths change.
- **Not for later times of other worlds.** R1, R2 and R5 hold for any shape, but speak of the passing alone. The course is proved for flat sheets with straight axes and one of gravity's two kinds of wave.
- **Nothing** for moments that pile up, for an edge of a layer that rides with the same charged bits, for streams of matter that have folded, for gas with pressure or light; and for points 2 to 4 nothing beyond the limits.
- **Not stability, and not that the theory is right.** Nothing here touches kappa, 5.41, the threshold or eps, which are put in by hand.
- **Lean checks the proofs, not the reading of the action.** The action is LCC11's `dens`, and "the action allows it" is LCC12's `Steady`.

Expected, written down before the proofs: all of it done 0.6; a statement false or empty 0.05; the next reader finds at least one sentence that says more than its formula 0.7. All of it is done and none is false. For nu and mu R2 (b) says nothing new, so in that part it is empty. The next reader found ten such places.

Termination line: LCC20; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.
