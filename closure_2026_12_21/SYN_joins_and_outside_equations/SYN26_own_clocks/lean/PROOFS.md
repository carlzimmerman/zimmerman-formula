# SYN26 part 1 in Lean: what is proved

`SYN26.lean`, 22 theorems, compiled with the repository's pinned Mathlib (`compile.sh`, output `compile.txt`). Information only. Lean certifies that conclusions follow from premises, not that nature uses the equations. s = D/a0, y = ordinary pull over a0, w(s) = -s - log(1-s).

| theorem | in one line |
|---|---|
| S1_push_at_least_pull, S1_strict | the push D/(1 - D/a0) is at least the pull D for 0 <= D < a0, more if D > 0 |
| S1_net_pull | so ordinary pull + D - push is never more than the ordinary pull |
| S2_flux_law | if a closed surface's flux is 4 pi G times the charge inside (taken as given) and is zero, the charge inside is zero |
| S2_round | round case, from (r^2 F)' = 4 pi G rho r^2: F continuous on [0, R], rho continuous and >= 0, F(R) = 0 give rho = 0 on all of [0, R] |
| S3_rest_exists | for y > 0 the balance of n equal clocks, s/(1-s) = y + n s, has a solution with 0 < s < 1 (added here) |
| S3_share, S3_extra_pull | for n >= 2: s > 1 - 1/n; the extra pull n s a0 is more than (n-1) a0 |
| S3_extra_pull_limit | n s goes to n - 1 as y falls to 0 |
| S3_never_the_law | for n >= 2 the total pull g = y + n s never obeys g^2/(1+g) = y |
| S3_one_clock_law | for n = 1 it does |
| S3_foreign_charge | with charge s_b of another clock at the place, clock a rests on the law for y + s_b: foreign charge counts as ordinary matter |
| S3_equal_shares | clocks all at rest at one place have equal s, for any number of clocks: equal shares are forced |
| S4_joining_costs | w(x+y) > w(x) + w(y) for x, y > 0, x + y < 1 |
| S4_splitting_to_zero, S4_splitting_pays | n w(D/n) goes to 0, and for 0 < D < 1 falls strictly as n grows |
| S4_any_shape | finitely many pieces of space: U twice smooth with all second partial derivatives >= 0 on the box from 0 to x + y, and U(0) = 0, give U(x+y) >= U(x) + U(y) |
| S5_push_over_self_pull | w(s) > s^2/2 for 0 < s < 1 |
| S5_heat_cannot_pay | summed over space with any measure: if the heat is half the self-pull energy \|W\| > 0, it is less than the push energy |
| S5_with_ordinary_matter | the same when ordinary matter adds B to the virial sum, on condition that B < \|W\| (added here) |
| S6_gain_below_cost | gain G(Mb+Q)(1/r - 1/r_ta) is less than any cost >= G Q/r whenever r_ta < (1 + Q/Mb) r |
| S6_line_is_sharp | if the cost is exactly G Q/r, that line is exact in both directions (added here) |

## Where the page's words need a condition

- **S1** "only the ordinary matter's pull is left": it is an upper bound. What is left is less than that wherever D > 0.
- **S2** "the charge inside is zero" means the net charge. That there is none anywhere needs charge that is never negative.
- **S4** "always costs", with a strict sign, is proved for two fluxes that point the same way at a place (round halos with one centre). For other shapes only >= is proved, for finitely many pieces, and the sign of the second derivatives is an assumption.
- **S5** "the heat is half the self-pull energy" leaves the ordinary matter out. With it the heat is (|W| + B)/2, and the conclusion needs B < |W|. Whether the page's halos meet that is not checked here.
- **S6** the cost >= G Q/r is an assumption. Above the line nothing is said unless the cost is exactly G Q/r.

## What is NOT proved

- That a flux through a surface equals 4 pi G times the charge inside (Gauss, three dimensions).
- That form B's own energy for shapes that are not round has second derivatives >= 0 (a Green function that is not negative), nor the step from finitely many pieces to a continuous cloud.
- S4's last sentence, that moving a bit of charge from clock a to clock b costs Xi_b - Xi_a.
- That a real halo obeys the virial premise of S5, or that a bit of charge falls as S6 assumes (fixed mass inside, from rest).
- S3 is about clocks at rest at one place. Nothing about motion, stability or whether clocks join.

## The false twin

`SYN26_TWINS_FALSE.lean` is the same file with one thing in each of the 22 statements made false; lemmas and proofs are left alone. All 22 fail to compile and no lemma does (`compile_TWINS_FALSE.txt`, exit 1). That the altered statements are false was judged by hand, not proved in Lean.

The true file: exit 0, no warning, no `sorry`, no added axiom, no `native_decide`; every theorem rests only on propext, Classical.choice and Quot.sound.
