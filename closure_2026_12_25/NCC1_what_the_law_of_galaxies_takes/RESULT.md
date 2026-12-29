# NCC1 result: what a cold fluid needs to give the law of galaxies down to the weakest pulls, in Einstein's gravity: one property, and it is the law in other words. Proved in Lean

2026-12-25, on Carl's request. **Word: PROVED** (that the statements follow from their premises, not that nature is so). G1 to G13 hold exactly as [frozen](NCC1_Statement.lean) in 2f568e6415, before any of them was proved; the altered statements A1 to A4 are proved false. **Information only: adopts nothing, moves no gate word.** kappa = 1/2 and 5.41 are FITTED; everything holds for every G > 0 and a0 > 0, so for both footings alike, never pooled. No data were read.

**Note of 2026-12-28.** This result is written up as a short paper, [NCC1N](../../closure_2026_12_28/NCC1N_push_beats_weight_note/push_beats_weight_2026.pdf), published as [10.5281/zenodo.25737441](https://doi.org/10.5281/zenodo.25737441). For it the paper of Blanchet and Le Tiec of 2008 ([arXiv 0804.3518](https://arxiv.org/abs/0804.3518)) was read itself. Its eq. 4.22 says already, in everyday gravity and for a potential that can be expanded in powers, that the law at weak field fixes the two terms uniquely. So `Equal` is theirs in other symbols, and in everyday gravity the way back from the law to it (G4 here) is theirs too. What may be new stays what the end of this page says: the two-way theorem for exact galaxies, the bound on the error, and the proof.

**The answer in one sentence.** Take round galaxies at rest in Einstein's gravity in full, filled from the centre out by a cold fluid that pushes itself harder than it weighs: they keep to v^4 = G M a0, as closely as one likes at weak enough pull and slow enough stars, **exactly if** at weak field the push s is s^2/a0 more than the weight, but for smaller terms ([`law_iff_equal`](NCC1_Main.lean)).

**What was wrong before.** The certificate of December 11 (`gravity_certified`) was circular in its main part: the law stood among its premises, and the first thing it proved was its own list of premises ([note there](../../closure_2026_12_11/GCW1_gravity_certificate_witness/VERDICT.md)). LCC1, LCC2 and LCC8 are sound, but the whole curve of the push in their action was chosen so that the law comes out, and their law holds in the slow limit only. Here only the weak end of that curve is put in, and gravity is Einstein's in full.

## What goes in, what comes out

**In:**

1. Einstein's equations, all ten, for a round body at rest with no point mass at its centre. Its stars fall freely on circles, as many one way as any other.
2. A cold fluid without pressure, everywhere from the centre out to the place r where the speed is read. It alone makes and feels a field of an electric kind. Where the field pushes a unit of fluid with s, the fluid's own weight pulls it with Q(s). **The same Q in every galaxy.** Q is continuous, not negative, never falls and is at most s; but for 3 its shape is free.
3. **`Equal`: at weak field Q(s) = s - s^2/a0, but for smaller terms. Here a0 goes in, and with it the weak end of the law.**

**Out (G3):** v^4 = G M a0, M the ordinary matter inside r alone, for every mass and every spread of the stars. It holds as closely as one likes where g is far below a0 and w^2 a0 far below g v^2. (w: the greatest v^2 inside r, or the fluid's energy beyond its rest mass if that is more; light = 1.)

**In plain words.** The fluid is pulled inward by all gravity and pushed outward by its own field; where it rests the two cancel. By 3 the push beats the fluid's own weight by g^2/a0. So the fluid cannot hold itself: that much must come from the stars, G M/r^2 = g^2/a0. With v^2 = r g that is the law. Nearly all the pull is the fluid's: at g = a0/100 it outweighs the stars about 100 to 1.

## Is the law among the premises?

- **Not as it stands; in other words, yes.** `Equal` is a word on the fluid alone; no galaxy, mass or speed stands in it. But it is as strong as the law, and Lean proves that both ways: for exact galaxies (`law_iff_equal`, for 0 < Q(s) < s), and in everyday gravity around any one mass (G4). It was found by asking what the law needs. With Q = s/2 the law fails (A1); another Q gives another law (G10).
- **Derived** is that push balances pull (G1), that the stars alone make up g - Q however they are spread, and that exact solutions keep to it with a bound on the error (G2). That all galaxies share one law comes from the one Q, which is put in.
- **What is won:** for a fluid of this kind with 0 < Q(s) < s, nothing but `Equal` gives the law down to the weakest pulls. Down to any pull ever measured a near miss does as well; there push and weight need only agree to better than g/a0. Two questions are left: why they agree, and why the fluid lies at rest in every galaxy as far out as the law is seen.
- **In two halves** ([`law_from_dark_galaxies`](NCC1_Main.lean), for Q smooth at 0 and between 0 and s): at as weak a pull as one likes there can be slow galaxies that are almost all fluid, which by G5 is Q'(0) = 1; and Q''(0) is not 0, and then a0 = -2/Q''(0). This is no smaller premise: the two halves together are `Equal` (`equal_iff_halves`).
- **The second half is no matter of course.** It asks for a term |field|^3 in the action. An action smooth in the square of the field has a Q that is odd and smooth at 0 (by hand), and no such Q between 0 and s gives the law, whatever the a0 (`odd_push`). Such an action can copy the law over a range of pulls, not down to the weakest.
- **The Q on record does not meet 3, nor the "at most s" in 2:** with its threshold it goes to a0 D0 at weak field, not to 0. So neither G3 nor the two-way theorem says anything about it, for or against. For it there is G11: its law, bend included, as far down as the edge.

## What is proved

| | in words | file |
|---|---|---|
| **G1** | exact, any Q: v^2 = r N'/N, and where there is fluid push balances pull | [Law](NCC1_Law.lean) |
| **G2** | exact, any Q not above s, fluid from the centre out to r: ordinary matter alone makes up g - Q, but for 4 w^2/r (w as above, at most 1/10) | [Stars](NCC1_Stars.lean) |
| **G3** | the law, from `Equal` | [Gal](NCC1_Gal.lean) |
| G4, G6 | in everyday gravity, if s - Q(s) rises from 0, `Equal` is as strong as the law around any one mass, and so around all; a smooth Q has it if Q'(0) = 1 and Q''(0) < 0; Q'(0) < 1 gives Kepler's falling speeds | [Weak](NCC1_Weak.lean) |
| G5 | Q'(0) = 1 exactly if, at as weak a pull as one likes, there can be slow galaxies that are almost all fluid | [Small](NCC1_Small.lean) |
| G7 | exact galaxies with stars and fluid everywhere exist for every Q with 0 < Q < s: the same pull at every place, as slow as one likes | [Plain](NCC1_Plain.lean) |
| **G8** | **an exact galaxy with a flat curve**, for Q = a0 s/(a0 + s) and every speed V up to a quarter of light's. The stars are laid out to give it: pull V^2/r from the centre out to V/(2 a0), G M = V^4 r/(a0 r + V^2) but for 6 V^4 r (0.3 per cent at the edge for 300 km/s). The stars' density grows like 1/r^2 toward the centre | [Flat](NCC1_Flat.lean) |
| G9 | where the pull is strong: ordinary gravity, if Q/s goes to nothing there | [Gal](NCC1_Gal.lean) |
| G10 | any continuous law G M/r^2 = f(g) with 0 <= f <= g and g - f never falling comes out of some Q: with Q one puts in the whole law, not only its bend | same |
| G11 | the Q on record, D0 and eps included, in exact solutions: G M/r^2 = g^2/(a0 + g) - eps g but for 6 w^2/r, where the pull is at or above the edge a0 D0/(1 - D0) all the way to the centre | same |
| G12 | the field's energy and stress follow from its action | [Vary](NCC1_Vary.lean) |
| G13 | a fluid with Q(s) = s rests in any shape, exactly | [Cloud](NCC1_Cloud.lean) |
| A1 to A4 false | the law does not follow without `Equal` (Q = s/2 misses it); G2 without its error is false; M is not all matter; not every smooth fluid has `Equal` | Small, Plain, Weak |

Six additions, made after the targets were proved and not in the frozen list, all in [Main](NCC1_Main.lean): `law_iff_equal`, `law_from_dark_galaxies`, `equal_iff_halves` and `odd_push`, told above; `law_is_met`: for Q = a0 s/(a0 + s) and every a0 there are exact galaxies, of as small a mass as one likes, that obey v^4 = G M a0 as closely as one likes; `premises_met`: for every a0 there is a fluid that meets all premises of `law_from_dark_galaxies`.

## Checks

- **From source, in an empty folder** ([build.py](build.py), [output](build.out)): 18 files compile, no hole. 25 of 25 theorems rest on Lean's three standard axioms alone (propext, Classical.choice, Quot.sound). 7 of 7 wrong proofs are refused and a planted hole is seen ([MUTATE](NCC1_MUTATE.lean)). Then every declaration of the 18 files went once more through Lean's separate checker (leanchecker): 18 of 18 files pass. (Given all files at once, that checker was stopped from outside, without a verdict; it now gets one at a time.)
- **Twelve changes to the frozen text,** each in a copy: the same proofs no longer fit, each at the place where the changed premise or target is used, 12 of 12. (First run 11 of 12. For the flux law I had named a lemma that carries its own copy of the text; the change is met one file on, where the premise is used. Place corrected, all run again.)
- **Known answers,** before the freeze: 19 of 19. With the field's pressure across itself left out 5 fail, as they should ([output](ncc1_known.out), [with the fault](ncc1_known_MUTATE.out)).
- **An independent reader** (an agent on Opus) attacked the statement twice before the freeze and this page twice at the end. It found no wrong formula and no wrong theorem. **It did find my page wrong:** the first version said that the law is not among the premises, and its headline, as worded, had a counterexample; the second still left out conditions. Its wording is in. `law_iff_equal` was made in answer to it, and it went through that proof by hand; it has not seen `equal_iff_halves`.

## What this does not say

- **Not that nature has such a fluid,** nor why its push should be as strong as its weight: to give the law down to a pull g, the two must agree to better than g/a0. Nor that the fluid comes to such a rest, or reaches so far out. Where it ends the law ends, and the speeds fall as Kepler's.
- **Not the size of a0,** nor kappa = 1/2, 5.41, the threshold, eps, K, q or 900 km/s. a0 is a number that is put in.
- **The three failures on record stand:** small satellites, the Milky Way, galaxies in clusters.
- **Round bodies at rest only.** Discs, clusters and moving bodies are not here. LCC8 has other shapes in the slow limit.
- **Not that such a galaxy is stable.** With the plain field used here every smooth Q that gives the law lets ripples across the field outrun light, at weak pull too (by hand: speed^2 = Q/(s Q') = 1 + g/a0 + ...). The action on record has another field, with a clock. Its ripples outrun light too; with one clock for all that is no contradiction ([STA1](../STA1_a_push_that_redshifts/RESULT.md)). At rest the two are alike (by hand).
- **Nothing here is new physics.** The law is Milgrom's (1983). A push with these two terms is Blanchet and Le Tiec's (2008, 2009), and as a field that starts on the dark mass, there with two kinds of it and two metrics, Bernard and Blanchet's (2015); they too chose the second term so that the law comes out. The cluster of circling stars is Einstein's (1939), the resting cloud Majumdar's and Papapetrou's (1947). What may be new is the proof, the two-way theorem for exact galaxies, and the bound on the error.
- **Lean checks the proofs, not the reading.** Whoever doubts it should compare `Galaxy` in the [statement](NCC1_Statement.lean) with a textbook.

Against the criteria: no frozen file was changed and nothing was left out. Added: the six additions, the replay through leanchecker, the test with changed texts. **Two comments in the frozen file say too little and stay as they are:** `Equal` is worth the law for every mass, not for one; and push = pull also uses the stars' free fall. Expected before: 0.85 to 0.95 for each; all hold.

Termination line: NCC1; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.
