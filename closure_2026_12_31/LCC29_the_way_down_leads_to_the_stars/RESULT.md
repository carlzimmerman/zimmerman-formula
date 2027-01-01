Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

# LCC29: does the way down lead to the stars? What the rule can do, and why nothing simpler can. In Lean

2027-01-01. **Answer: every target is settled in Lean. T1 and T5 are false as they were handed over, each in one corner, and PROVED after a repair. T2, T3, T4 and T6 are PROVED.** 199 theorems, no `sorry`, nothing beyond Lean's three standard axioms.

**The two corners.**

- T1 said: if the stars have some mass, however little, every way down tends to their middle. If the stars are a hollow shell, a bit in the hollow is not pulled and stays where it is. Repair: some star mass inside every radius; or only "the way ends in the star ball".
- T5 said: every bounded field that grows with mu along the way down is the mark. The field that is 1 at the stars and nil everywhere else does so too. Repair: no jump at the moment of arrival. And a mark above nil says only that the way comes to the stars. That it ends there needs a pull that points inward all over the surface of the star ball.

Lean checks mathematics, not nature. That a halo belongs to the stars at the foot of its slope is a rule by hand.

## In plain words

Cold charge here is cold dark energy; calm charge is the part of it that sits in a halo. Stand at a bit of it. Look at the pull of the galaxy itself, its stars and its calm charge, without the cluster. Go a small step along it, look again, and so on. That line is the way down. It is not the orbit of the bit; it is drawn in the field as it stands at one moment. From every place there is one such line and no other. The [rule](../WDS1_the_way_down_to_the_stars/FROZEN_CRITERIA.md) (its section 1): the halo holds the bit only if this line ends at the stars of the galaxy.

**A halo round its stars loses nothing, however few they are (T1).** Stars with a millionth of its mass are enough. The halo need not be exactly round about them: it may be made of any number of round pieces, each with its middle somewhere in the star ball. So a lone galaxy and a small satellite keep everything, as long as the middle of the halo lies in the star ball. This last condition matters; see the weakest point.

**A torn-off part has a foot of its own, once it is heavy enough for its size and distance (T2).** Take an even ball of calm charge, mass m, edge b, at the distance d from a round galaxy. If m (d - b)^2 > M b^2, with M the mass of the galaxy inside d + b, nothing that starts in the ball ever leaves it. If m d^2 < M b^2, with M the mass inside the star ball, it has no foot, and even from its middle the way leads to the stars. At ten times its own width away, an eightieth of the mass of the galaxy is enough, whatever the shape of the galaxy within half the way. For a part of any shape, a long tail too: if the potential is higher all round it than at the bit, and no stars are inside, the way never gets to the stars. The halo that stays round the stars is not touched: as far out as the galaxy pulls harder than the torn-off part can, the way leads to the stars as before.

**No way leads to two galaxies (T3).** It may lead to none: midway between two equal ones a bit rests.

**No test near the bit can replace the way (T4).** Put 20 units of calm charge into a small ball, or into a wide one, and the same stars beside its middle. From outside, both pull exactly alike. In the wide one every way ends at the stars, in the small one none does. Go out as far as you like: in a ball of any size round the bit all pulls and potentials are the same, and the answer is not. It does not help to know all the stars in full, nor to remember what the fields near the bit were before. Nor is it enough to look round the bit and round the stars. Two bodies can be alike everywhere but in one ball that lies between the two: a lump with a fifth of the mass of the stars, once spread wide, once gathered. The wide one lets the way pass, the gathered one catches it. What decides can lie on the way, as far from both ends as you like, so the way has to be read.

**One more field can carry the answer to the bit (T5, T6).** The mark is 1 at the stars, runs up the slope from there, and fades on the way. At a bit it is exp(-mu T), T the time the way down takes to the stars, and nil where the way never gets there. Only one bounded field does this without a jump. So "does the way lead to the stars?" becomes "is the mark above nil here?", and that is a question to one place. In time: take the stars away and the mark dies out as exp(-nu t); where the way leads to stars it is there after a finite time and stays.

**The mark is an addition by hand and stands in no action.** It costs one number, mu; in time two, its speed and its fading.

One body shows all of it. Stars 1 in a ball of radius 1; round them a halo 4 out to 3; at the distance 20 a torn-off ball 3 of radius 1. From everywhere in the halo the way leads to the stars (`home_halo_leads`). From everywhere in the torn-off ball it does not (`torn_piece_keeps`). One and the same mark is above nil in the first and nil in the second (`the_mark_tells_the_torn_piece`). The same holds for every round galaxy and every torn-off part that meet two inequalities (`T5_h_tells_them_apart`).

## The words

The statements are written out in full in [LCC29_Main.lean](LCC29_Main.lean). A body is a finite list of round pieces, each with a bounded density and an edge, some of them stars, the others calm charge. "Leads to the stars": from some time on the way stays in the closed star ball, middle s, radius R.

| | word | Lean name | demands that are left | what it does not say |
|---|---|---|---|---|
| T0, one way down, and the potential does not rise on it | PROVED | `T0_one_way_down`, `T0_potential` | none | |
| T1 as handed over | FALSE | `T1_to_the_letter_is_false` | | |
| T1 | PROVED, repaired | `T1_a_round` tends to s; `T1_b_leads` ends in the star ball; `T1_c_robust` any calm charge | (a) all pieces about s, star mass inside every radius. (b) stars about s, some of their mass inside R; each calm piece has its middle in the star ball or is hollow round the stars. (c) stars about s; outside R the calm charge as a whole pulls outward less than the stars pull inward | nothing on few stars beside the middle of their halo |
| T2 | PROVED | `T2_a_own_foot` any arrangement; `T2_b_round_piece`; `T2_c_potentials` as handed over; `T2_d_numbers`; `T2_e_barrier`, `T2_e_any_shape`; `T2_f_round_galaxy`; `T2_g_both_sides`; `T2_h_the_halo_that_stays` | for some rho >= b with rho + a < d: (a) M1 (rho + b)^3 < M2 (rho - b) (d - rho - a)^2; (b) M1 rho^2 < M2 (d - rho - a)^2; (c) M1 (1/(d-rho-a) - 1/(d+b+a)) < M2 (1/b - 1/rho). (d) the numbers in the text. (e) a wall all round. (f), (g), (h) the galaxy is round about s. (h) for R <= r <= r1: M2/(d - r1 - b)^2 < M1(inside r)/r^2, by a margin that is the same for all r | not how the part came there: a lump in the halo of a lone galaxy with a wall of its own is let go as well |
| T3, one foot only | PROVED | `T3_one_foot` | the star balls lie apart: R + R' < \|s - s'\| | not that there is one |
| T4, no test near the bit | PROVED | `T4_two_bodies`, `T4_no_test_nearby`, `T4_no_test_with_memory`; `T4_alike_but_for_one_ball`, `T4_no_test_at_both_ends` | none | speaks of tests on fields, in bodies at rest. A bit that carries a name from its past is another matter |
| T5 as handed over | FALSE | `T5_to_the_letter_is_false` | | |
| T5 | PROVED, repaired | `T5_the_mark` exists, is continuous, lies between 0 and 1, is the only bounded one, is above nil exactly where the way leads to the stars; `T5_c_comes_to`; `T5_e_equation`, `T5_e_back`; `T5_f_far_out`, `T5_g_threshold`, `T5_h_tells_them_apart` | mu > 0; the pull points inward all over the surface of the star ball | that it has a slope at every place outside the stars; it is a solution along the ways, and the equation holds where there is a slope |
| T6 | PROVED | `T6_in_time`, `T6_a_stars_gone`, `T6_d_not_before` | speed k > 0; a bounded start; the body is held still from the start on | nothing on a body that changes meanwhile |

Letters in T2: the stars and the calm charge near them, mass M1, lie within a of s; the torn-off part, mass M2, within b of p; d = |p - s|; rho is the radius of a sphere about p that no way leaves.

Every demand is met by an example: the body above meets those of T2, T3, T5 (`T2_demands_can_be_met`, `torn_piece_has_a_wall`, `halo_that_stays_can_be_met`, `barrier_can_be_met`); T1 by `few_stars_are_enough`, `few_stars_draw_to_their_middle`, `robust_demand_can_be_met`; the equations of T5 and T6 by a lone star ball, where the mark is known in closed form (`mark_of_lone_stars`, `lone_mark_in_time`).

## Altered statements, each proved false

In [LCC29_FalseVariants.lean](LCC29_FalseVariants.lean).

| altered | what happens | Lean name |
|---|---|---|
| T1, no stars | every way ends at the foot of the calm charge, and no stars are there | `calm_charge_alone` |
| T1, stars beside the middle of their halo, their pull the weaker one | every way ends at the middle of the halo, none at the stars | `stars_off_the_foot`, `few_stars_off_the_middle`, `few_stars_off_the_middle_with_numbers` |
| T2, without the inequality | the way leads to the stars even from the middle of the part | `without_the_inequality`, `T2_g_both_sides` |
| T3, "comes to" for "leads to" | it starts in one star ball and ends in another | `comes_to_both` |
| T3, "exactly one foot" | a bit between two equal balls leads to neither | `no_foot_at_all` |
| T4, if the whole way may be read | then that decides: two pulls that agree along the way give the same answer | `whole_way_decides` |
| T5, mu = 0 | 1 everywhere is a mark | `without_fading` |
| T5, without a bound | there are marks above nil where the way never comes to the stars | `without_the_bound` |
| T5 (d), no demand on the surface | 1 in the star ball, and yet the way leaves it for good | `without_the_inward_surface` |
| T6, nu = 0 | with the stars gone the mark stays 1 for ever | `in_time_without_fading` |

## What is by hand

- That a halo belongs to stars at all, and that the foot of the slope decides.
- That the way is drawn with the pull of the body alone, at one moment, without the cluster.
- R, the place where the star ball ends.
- The mark, and mu; in time its speed k and its fading nu. None of it comes from an action.

## For a program

- **A mark that has to be larger than some e > 0 asks for a time as well:** the way must arrive before ln(1/e)/mu (`T5_g_threshold`; the way runs with the pull as its speed, and in T6 this becomes a real time after division by k). Far out the mark is small. In a halo about the stars, with the mass m0 inside R, it is at least exp(-mu (r^3 - R^3)/(3 G m0)), and round a lone star ball exactly that (`T5_f_far_out`).
- **A mark that is still on its way says no.** Starting from nil, it is nil at a bit until the time of arrival over k (`T6_d_not_before`).
- By hand: a single bit of mass m, spread over b, is a lump too. By T2 (g) it has no foot of its own if m d^2 < M b^2. If it is so sharp that m (d - b)^2 > M b^2, it has one, and the rule would let it go.

## The weakest point

**"However few the stars are" is true only while the middle of the halo lies inside the star ball.** If the stars sit beside it and their pull is the weaker one, the rule lets the whole halo go, every bit of it. With numbers, for an even halo ten times as wide as the stars, whose middle is two of their radii off: if they have less than a thousandth of its mass, no way leads to them (proved); above 1/844 every way does (by hand and by numbers only). A small satellite with few stars is the case to watch. Whether its stars ever stand that far off is a question to a run, not to Lean.

Next: T1 and most of T2 speak of sums of round pieces. (For T4 that is no limit: a test that fails on these bodies fails.) A way that steps from bit to bit on a net of neighbours is not covered by anything here. Lines in softened pulls are covered in part: the wall of any shape, T3, T5 and T6 are proved in the part files for every pull that is bounded and Lipschitz (`IsWay.barrier_any_shape`, `one_foot_only`, `the_mark_tells`, `dies_out`, `is_there_in_time`).

None of this is claimed as new mathematics. T1 to T3 are lines of steepest descent, T4 is the old theorem on the pull of round shells, T5 and T6 are fields carried along a stream. Prior art was not looked up.

## Odds and outcome

| | odds before | outcome |
|---|---|---|
| T0 | 0.97 | proved |
| T1 to the letter / repaired | 0.03 / 0.96 | false / proved |
| T2 | 0.92 | proved |
| T3 | 0.99 | proved |
| T4 | 0.93 | proved |
| T5 to the letter / repaired | 0.05 / 0.90 | false / proved |
| T6 | 0.70 | proved |
| all of T0 to T5 in Lean | 0.80 | yes |

## How to check

    nice -n 10 python3 -B closure_2026_12_31/LCC29_the_way_down_leads_to_the_stars/check.py

Three to four minutes, one Lean process at a time. It compiles the eight files from source, asks for the axioms of every theorem and of every hidden constant, and compares the frozen page with its stamp. Its self-test must refuse a copy with a hole, one with an axiom of its own and one with a false number. Output: [check.out](check.out). Further:

- [mutate.out](mutate.out): 30 altered copies of the proofs, each refused by Lean in the theorem that is meant.
- [by_numbers.out](by_numbers.out): the statements by numbers, own code without Lean. All as proved.

[FROZEN_CRITERIA.md](FROZEN_CRITERIA.md), written before any Lean, and its [stamp](FREEZE_STAMP.txt). What changed on the way: [DEPARTURES.md](DEPARTURES.md).

Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
