# HFA1 result: a smooth action gives the law of galaxies at rest, at a price; it is not a reason for the match of push and weight

2026-12-28, on Carl's request. **Word, by the letter of the [frozen page](FROZEN_CRITERIA.md) (ece0c8a3fc): THE LAW FROM A SMOOTH ACTION, AT A PRICE.** The price: NOT HELD BY ENERGY; OUTRUNS LIGHT; THE MATCH STILL GOES IN; NO ORDINARY DERIVATIVE TERM; and the five things put in (item 7 below). **Information only: adopts nothing, moves no gate word.** kappa = 1/2 and 5.41 are FITTED; every statement is for every G > 0 and a0 > 0, so for both footings alike, never pooled. No data were read. The expectations were known before the freeze (the algebra had been done by hand), so this lane is not blind. An independent reader attacked the first version of this page and found twelve defects, two of them wrong statements; they are mended here and named at the end.

**The answer in one sentence.** Put a helper field eta with the potential a0^2 (sinh eta - eta) in front of the cold fluid's field: then no |field|^3 stands in the action, the fluid's weight comes out as Q(s) = a0 s/(a0 + s) = s - s^2/a0 + ..., and g - Q(g) = g^2/(a0 + g), which is the law on record without its threshold and its eps; but the match of push and weight, the size a0, the shape of the potential, the missing derivative term and the choice between the helper's two answers are all put in, and the answer that gives the law is a local top of the field's energy, not a dip.

## The action (c = 1, signs - + + +)

S = integral of sqrt(-g) [ R/(16 pi G) - e^(-eta) F_mn F^mn/(16 pi G) + a0^2 (sinh eta - eta)/(4 pi G) ] + the fluid + ordinary matter

F starts on the cold fluid and on nothing else, as in [NCC1](../../closure_2026_12_25/NCC1_what_the_law_of_galaxies_takes/RESULT.md); the fluid is dust with one unit of charge for each unit of mass in these units; eta has no derivative in the action. At rest the field's part, in units of 1/(4 pi G), is e^(-eta) s^2/2 + a0^2 (sinh eta - eta), s the push on a unit of fluid.

## What comes out

| | in words | how |
|---|---|---|
| H1, H2 | The helper's equation holds exactly if e^eta = 1 + s/a0 (the law's answer) or e^eta = 1 - s/a0 (the mirror). The mirror is there only for s < a0; at s = 0 the two are one | Lean |
| H3, T1 | On the law's answer the fluid's weight is Q = a0 s/(a0 + s), and the Lagrangian is the integral of that weight, which is NCC1's `lagr` times 4 pi G | Lean; Python by root finding, worst difference 8e-26 of itself for s/a0 from 1e-6 to 1e3. The closed form a0 s - a0^2 ln(1 + s/a0) is computer algebra, not Lean |
| H4 | NCC1's `Equal` holds for this Q, and g - Q(g) = g^2/(a0 + g) at every g | Lean. That this is what ordinary matter pulls with is everyday gravity; in Einstein's gravity NCC1's G2 gives it but for its error term |
| T2 | Energy and stress of a radial field with the helper are those of NCC1's `field` for this Q: energy s Q - L, the same pulled along the field, L pressed across. The helper adds nothing of its own, because the Lagrangian is level in it | computer algebra: the four parts on the diagonal, all differences exactly 0 |
| H9 | On the law's answer the fluid's own pull stays under a0, and every own pull under a0 is reached | Lean |

Q = a0 s/(a0 + s) is the function of NCC1's G8, and NCC1 proves it a `Fluid` with 0 < Q < s and `Equal`. So NCC1's exact galaxy with a flat curve (G8, stated for a fluid without energy beyond its rest mass, as this dust is) solves this action's equations at rest on the law's answer, and G3 gives v^4 = G M a0 at weak pull. That joins Lean (H2 and H3 for the helper and the flux) with computer algebra (T2 for energy and stress) by hand; it is not one Lean proof. NCC1's `law_is_met` is about the same Q, but as stated it does not say that the fluid has no energy beyond its rest mass.

At s = a0 the helper stands at ln 2 = 0.69.

## The price

1. **NOT HELD BY ENERGY (T4, H6).** Gauss's law gives the fluid's own pull D. For D < a0 the field's energy at that D, e^eta D^2/2 - a0^2 (sinh eta - eta), has a local top at the law's answer and a local dip at the mirror. It has neither a greatest nor a least value: it grows without end as eta goes down and falls without end as eta goes up past the law's answer. Lean proves the signs of the slope (H6); the bends, -a0 D at the law's answer and +a0 D at the mirror, are Python at three values of D and by hand in general. At rest, with the helper worked out, the field's energy is positive (by hand: a0^2 [ln(1 + x) - x/(1 + x)], x = s/a0); nothing is said here about motion. A helper free to give way at each place by itself would leave the law's answer once disturbed. That is read off T4; no such run was made.
2. **Which answer (T3, H5).** On the mirror the weight is above the push, Q = a0 s/(a0 - s), and g - Q(g) = -g^2/(a0 - g). So where fluid rests round ordinary matter, only the law's answer is possible (everyday gravity). Where there is no fluid, or where the field passes through zero and the two answers meet, the choice is not settled. That the law's answer is the one taken is a rule, not a result.
3. **OUTRUNS LIGHT (T5, H8).** NCC1's formula for ripples across the field, speed^2 = Q/(s Q'), gives 1 + s/a0 on the law's answer and 1 - s/a0 on the mirror. H8 and T5 evaluate that formula; they do not derive it from this action. The action on record since 26 December has a clock, and its push has no ripple of its own in any place tested, which is not a proof; this candidate has no such cure.
4. **THE MATCH STILL GOES IN (T6, H10).** Let the fluid's weight be k times as large, k not 1: then `Equal` fails for every acceleration. The match is the fluid's charge at eta = 0 and is set by hand. [WPW1](../../closure_2026_12_26/WPW1_why_the_push_matches_the_weight/RESULT.md)'s word, NO REASON FOUND, stands.
5. **NO ORDINARY DERIVATIVE TERM (T7).** A term (grad eta)^2/(8 pi G) would outweigh the potential 2.5e13 times at g = a0 and 10 kpc (a0 = 1.2e-10 m/s^2, SI). It would hold eta fixed across a galaxy. It must be absent, or far smaller than 4e-14 of an ordinary one.
6. **Fields of the magnetic kind (by hand; not one of the frozen tests).** Wherever the field is more magnetic than electric, however weakly, the helper's equation has no answer. So the action as written cannot describe the fluid in general motion.
7. **What is put in,** as listed before any test: the fluid's charge; the potential, without a slope and without a term eta^2 at 0, so that its first term is a0^2 eta^3/6 (H7), which is where the square comes from; its size a0^2; no derivative term; which answer is taken. With a slope of one sign left in (sinh eta - 0.99 eta, the sabotage run) the helper's equation has no answer at weak pull. With the other sign (1.01, by hand) it has answers, but push and weight no longer match there: weight over push goes to 0.87 or 1.15.

## What this is and is not

- **Not a reason, and not a derivation.** At rest and on the law's answer this action is the plain field's action with the Lagrangian a0 s - a0^2 ln(1 + s/a0) = s^2/2 - s^3/(3 a0) + ..., the |field|^3 term and all (T2 for energy and stress, H2 and H3 for the flux, joined by hand). A helper field without derivatives stands in Bekenstein's theory of 2004 ([astro-ph/0403694](https://arxiv.org/abs/astro-ph/0403694)); that is from memory, the paper was not opened. Whether the form sinh eta - eta for this bend stands in a paper was not looked up; no claim that it is new.
- **What may be worth keeping:** the two halves of NCC1's `Equal` read here as two properties of one potential at eta = 0. No slope there: push = weight is an answer. No term eta^2 but a term eta^3: a square. An odd potential is one way to have no term eta^2, not the only one. By hand: turning eta round and exchanging push with own pull swaps the two answers, since the Lagrangian at push s and -eta is the energy at own pull s and eta.
- **Not treated:** the universe as a whole (by hand: an even fluid cannot carry a plain field of this kind; NCC1 did not look at it either); the fluid in motion; whether anything is stable.
- **Not touched:** the three failures on record (satellites, the Milky Way, galaxies in clusters); that a fluid which pushes at least as hard as it weighs does not gather by itself (WPW1). No evidence that nature has such a helper, and no win over ordinary halos.

## Departures from the frozen page

- **Loose words in the frozen page, in H6's comment and in the script's printout.** They call the law's answer the place where the energy is "greatest" and the mirror the place where it is "least". Both are local only (item 1). The frozen statement H6 itself is about the signs of the slope and is right; the word NOT HELD BY ENERGY is not touched.
- **Sabotage.** The first sabotage run stopped: with the slope left in, the root finder found no answer at weak pull. The script now tests at s = a0 only, as the frozen line says (off by 0.0101 of itself, line 1e-3: BITES), and reports the missing answer at s = 0.1 a0.
- **T7.** The frozen page expected about 1e12; found 2.5e13. The estimate was rough; the kill line (above 1) is not touched. The script also prints a second place that the frozen test does not name (0.1 a0 at 30 kpc: 2.1e13).
- **Labels.** After the first run the script's lines for T4 to T7 were changed from "ok" to "ran"; no number changed.
- **By hand, outside the seven tests:** item 6; the positive energy at rest in item 1; the other sign of the slope in item 7; the swap of the two answers; the remark on the universe.
- **Lean's separate checker** (leanchecker) was not run. `HFA1_Statement.lean` is as frozen.
- T2 and T7 are Python only. T3 to T6 are Python and Lean, but for the bends in T4 and the speed formula in T5.
- **The first version of this page** said more than its tests in twelve places. Two statements were wrong: that a derivative term "smaller than 1e-13" of an ordinary one would do (it would still outweigh the potential; 4e-14 is where they are equal), and that an odd potential "swaps e^(-eta) with its inverse" at the same push (it does not; see above for what holds). The others were overstatements: "greatest" and "least" for local, "the law as on record" without naming the threshold and eps, "no ghost", "however slowly", the mirror shut out where there is no fluid, an out-of-date line on the record's clock, and more carried by T2 than it tests.

## To run it again

- `python3 -I hfa1.py` writes what is in [hfa1.out](hfa1.out); `python3 -I hfa1.py sabotage` what is in [hfa1_sabotage.out](hfa1_sabotage.out). Four seconds each.
- `python3 -I build.py whole` ([build.out](build.out)): both Lean files from source into an empty folder, no hole, only Lean's three usual axioms. `python3 -I build.py changed` ([build_changed.out](build_changed.out)): with H5 changed in a copy, the proof h5 is refused and no other.
- Statements: [HFA1_Statement.lean](HFA1_Statement.lean) (H1 to H10; A1, A2 proved false). Proofs: [HFA1_Main.lean](HFA1_Main.lean).
