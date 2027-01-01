# LCC26: the local halo rule is the only test of its kind that meets the three demands. Proved in Lean, after a repair

2026-12-31 to 2027-01-01. **Answer: all four theorems are in Lean. T1 was false to the letter and is PROVED, REPAIRED. T2, T3 and T4 are PROVED.** 184 theorems, no `sorry`, nothing beyond Lean's three standard axioms.

**The corner in which T1 was false.** A bit at rest exactly where nothing pulls, say in the middle of a halo, stays there for ever. No orbit ties it to any other bit. So the test "held only if at rest where nothing pulls" meets the three demands as they were given, and is wrong for every bound bit that moves or is pulled. Repair: the demand "a bit at rest inside is held" is put to a bit that is pulled, and the one bit that is neither moving nor pulled is left out. A second, smaller corner: with gravity alone W is below nil everywhere, so "not held at W = 0" asks nothing there; it is asked just below nil instead.

**What "only" means.** Among tests that read three numbers at the place: speed against the halo, depth, size of the pull. A test that may also read the density, or which way the bit moves, can meet the demands in single even balls and still be another test. If demand (A) is asked of a few more steady fields, that door is shut too: then the rule is the only one among all tests that read these five numbers (`T1_all_five`).

Lean checks mathematics, not nature. The three demands are input.

## In plain words

[LBL1](../LBL1_the_label_from_fields/FROZEN_CRITERIA.md) wrote by hand when a halo holds a bit of the cold field:

    |v - u|^2 / 2 + s H < P

Take any yes-or-no test on speed, depth and pull. Ask three things of it. It must not change its mind while a bit goes round in a halo that is alone and steady. It must contain no speed of its own. And it must be a test: it holds some bit at rest, and lets some fast bit far out fly. Then it is this rule. The one half, the factor s in front of H, and that P stands there without a number: nothing is left to choose. Left open are only the bit with exactly nil energy and the bit of the corner above.

The proof ties every bit by a real fall to the fast bit that passes the middle. Two bits with equal energy, wherever they are, can be put into halos with equally deep middles, and they pass the middle with the same speed. So the test knows the energy only, and with no speed of its own it can see only the sign.

**How small the class in (A) got: one single round halo, of any shape, and only bits that fall straight through its middle.** That is size 4 of the frozen page, the best of its scale.

## The theorems

All names are in [LCC26_Main.lean](LCC26_Main.lean), written out in full, unless another file is named. e = s^2/2 + W.

| | statement | Lean name | what it does not say |
|---|---|---|---|
| T1 | (A) on all even balls of charge with their outside, in space, all orbits; (B); (C) as repaired. Then for s >= 0, W < 0, g >= 0, e not 0, s and g not both 0: T(s, W, g) if and only if e < 0 | `T1_even_balls` | nothing at e = 0; nothing on tests that read more |
| T1, strongest | the same with (A) on ONE round halo of any shape (inward pull at every place but the middle, bounded, Lipschitz, dying away far out), straight falls only | `T1_one_halo` | speaks of the pulls that occur in that halo |
| T1 and T2 | halos with gravity and a push; (B) asked only of the energies that (A) leaves over; (C) as given, the bit at rest being pulled. Then held if and only if \|v - u\|^2/2 + s H < P, for either sign of -P + s H | `T1_T2_the_rule` | needs halos with middles as deep as one likes |
| what (A) says | on all even balls: (A) if and only if the answer hangs on e alone | `T1_what_A_says` | |
| T1, five numbers | the test may also read the density and the direction of the motion. (A) on all even balls with their outside and on all fields c + (k1 x1^2 + k2 x2^2 + k3 x3^2)/2 with a density that is not negative. Again: held if and only if e < 0, whatever the density and the direction | `T1_all_five` | with even balls alone it is false: `a_fourth_number_breaks_it`, `the_direction_breaks_it`. The added fields are those inside even ellipsoids, alone or in the tide of others; they have no outside |
| density only | then real round halos do: two even balls, one inside the other | `T1_with_density` | |
| direction only | then wells squashed along one axis do | `T1_with_direction` | no class of round halos would do |
| T2 | a bit that feels the gravity only keeps \|v - u\|^2/2 - P; one that feels both keeps \|v - u\|^2/2 - P + H; any P and H with slopes | `T2_kept` | the halo is alone and in steady motion. Others do work: `halo_energy_rate` |
| T2, the factor | with any other factor in front of H the answer changes during a fall in a real round halo | `wrong_factor_fails` (TheRule) | |
| T3 | Q = sum of m z z^dagger never changes | `T3_kept` | only for the law i eta dz/dt = Y z and energies that treat all colours alike |
| | two halos at right angles, masses above nil: at no time do all bits share one colour | `T3_never_one` | |
| | positive semidefinite parts of M a a^dagger are multiples of a a^dagger | `T3_no_split` | |
| T4 | both heights below nil, w not 0: nothing, an exchange of places, or both break, the last only if w^2/4 >= -(H_j + H_k) | `T4_touch` | which of the three happens, and how often |

**More came out than was asked.** T3: no colour ever holds more matter than the larger of the two halos had (`larger_halo_is_the_cap`); a halo of one colour stays one (`one_colour_stays`); two different colours never become one even if they are not at right angles (`two_colours_never_one`). T4: the table of all nine ends for heights of any sign (`touch_table`). "One goes over while the other breaks" was not on the list; it needs a height that is not negative too.

**Every theorem speaks of something.** Examples that meet the demands: `demands_can_be_met`, `one_halo_demands_can_be_met`, `demands_with_push_can_be_met`, `demands_with_density_can_be_met`, `demands_with_direction_can_be_met`, `demands_for_five_can_be_met`, `colours_can_be_met` (its bits do turn), `split_can_be_met`, `touch_can_be_met`; for T2 the falls in `wrong_factor_fails`.

## No demand can be dropped

Each row is a test that meets all the other demands and is not the rule, on all even balls with their outside if nothing else is said.

| dropped | the other test | Lean name |
|---|---|---|
| (A) | s^2 + W < 0 | `without_A` |
| (B) | s^2/2 + W < -1/2 | `without_B` |
| (C), first half | never held | `without_C1` |
| (C), second half | always held | `without_C2` |
| reads only the place | s^2/2 + W below a tenth of the depth of the middle | `without_the_place` |
| the inside of the halos | on lone points of charge: s^2/2 + W < -\|W\|/(10 sqrt g) | `points_are_not_enough` |

The false variants are refuted in [LCC26_FalseVariants.lean](LCC26_FalseVariants.lean), 13 theorems. Among them: in c s^2 + W < 0 only c = 1/2 will do; T1 to the letter; an energy that prefers colours makes one halo of two; both bits breaking as soon as w^2/2 pays (it is w^2/4); unequal masses, where one bit can go over while the other breaks.

## What this means for the rules, and what not

- **Rule 1 of LBL1 is no longer a free choice, if one accepts the three demands.** That there are labels at all, that each halo has a field of its own, and the demands themselves are input.
- **(A) is put to a halo that is alone and steady.** In the field of others, or in a halo that changes, the energy of a bit is not kept and the answer may change. T1 does not say that it must not.
- **(B) is a choice.** It shuts out 750 and 375 km/s and the speed of light.
- **T3:** if labels are colours turned by an energy that treats all alike, then that action can not join two halos. Joining must come from the law of touches, or from an energy that prefers colours.
- **T4 and the law of touches.** In T4 a calm bit moves with the fluid of its halo. Rule 4 of RULES.md (both break, w'^2 = w^2 - 4 cost) gives for two heights below nil exactly the largest speed that T4 allows (`speed_apart`, `speed_apart_reached`). But rules 3(c) and 7 let one bit go over by itself, and rule 4 lets one break while its partner at rest stays calm. They can, because there a calm bit has a velocity of its own. In a theory where a calm bit is nothing but a piece of the fluid these ends have no place. T4 does not say which picture is right.
- **The numbers in the law of touches (0.85, the sixth, 750 km/s) stay by hand.** Nothing here derives them.

## Not done

- Tests that read still more at the place, for example the tide (all second slopes of the depth) or the fields of other halos.
- (A) on halos that are not round, with their outside.
- T3 for infinitely many sites or bits. T4 with a third partner, or with waves that carry momentum away.
- Prior art was not looked up. T2 is the conservation of energy, the first part of T3 is the conserved quantity that belongs to a common turn, T4 is book-keeping. None of it is claimed as new.

## Odds and outcome

| | odds before | outcome |
|---|---|---|
| T1 true to the letter | 0.02 | false (`as_given_is_false_even_balls`) |
| T1 repaired, wells | 0.97 | passed over, went straight to halos |
| T1 repaired, all even balls with their outside | 0.85 | proved |
| T1 repaired, fewer balls than all | 0.65 | proved: one halo of any shape |
| (B) only for what (A) leaves over | 0.90 | proved |
| a test for each dropped demand | 0.92 | proved |
| T2 / T3 / T4 as given | 0.97 / 0.92 / 0.95 | proved / proved / proved |
| all four in Lean | 0.80 | yes |

## How to check

    nice -n 10 python3 -B closure_2026_12_31/LCC26_the_halo_formula_is_the_only_one/check.py --all

It takes about 25 minutes. It compiles the 14 Lean files one after the other and looks at the axioms of each of the 184 theorems and of all 568 constants ([check.out](check.out): PASS; `propext`, `Classical.choice`, `Quot.sound` only). Then it asks Lean to refuse 22 altered copies, each in the theorem that is meant ([mutate.out](mutate.out): all refused), and repeats the attack by numbers ([attack.out](attack.out)). Without `--all` only the first step, about 7 minutes. What departs from the [frozen page](FROZEN_CRITERIA.md) is in [DEPARTURES.md](DEPARTURES.md).

LCC26; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L\* FITTED; footings never pooled.
