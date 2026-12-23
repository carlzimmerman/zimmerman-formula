# SYN25 part 1 in Lean: what is proved

`SYN25.lean`, 20 theorems, compiled with the repository's pinned Mathlib (`compile.sh`, output `compile.txt`). Information only. Lean certifies that conclusions follow from premises, not that nature uses the equation.

| theorem | in one line |
|---|---|
| P1_rest_is_law | if the push E > 0 equals the pull gb + D of matter and held charge, with D = E/(1 + E/a0), then E^2/(a0 + E) = gb: the law |
| P1_law_is_rest | the other way round: a pull that obeys the law balances |
| P2_force_is_eq4 | the force F(r) of P2 is push less total pull of the page's equations 2 to 4, round case, no friction (added here) |
| P2_rest_allowed | r = sqrt(X(1+X)) lies in the allowed range r^2 > X (added here) |
| P2_unique_rest | for r > 0, r^2 > X: F(r) = 0 exactly at r = sqrt(X(1+X)) |
| P2_outward_inside, P2_inward_outside | F > 0 at smaller allowed r, F < 0 at larger r |
| P2_slope | the slope of F there is -2/(X^(5/2) sqrt(X+1)) |
| P3_momentum_kept | the alignment friction adds no momentum |
| P3_power | its power is -gamma times the sum of m_i \|v_i - V\|^2, for any gamma |
| P3_only_takes | that power is never positive for gamma >= 0 |
| P3_none_iff_together | for gamma > 0 it is zero exactly when every v_i = V |
| P4_second_deriv | w'' = 1/(1-s)^2 for every s < 1 |
| P4_radial_gain, P4_sideways_gain | w'' - 1 > 0 and w'/s - 1 = s/(1-s) > 0 for 0 < s < 1 |
| P4_strictly_convex | w(s) - s^2/2 is strictly convex on [0, 1) |
| P5_ratio_squared, P5_time_ratio | (g_tot/r)/(-F') = X/2 at the rest radius; swing time over round-orbit time = sqrt(X/2) |
| P6_tension_small, P6_warm_over_tension | w(s)/(s^2/2) and ((s/(1-s))^2/2)/w(s) both tend to 1 as s falls to 0 |

No statement had to be weakened or struck.

## What is NOT proved

- Shapes that are not round (three dimensions), for any of P1 to P6. P4 is about one real variable s; that w'' and w'/s are the two stiffnesses of the energy for a flux with a direction is not in Lean.
- That a held state exists for a given matter and charge, or is unique as a whole field.
- That any start gets there. P2 gives the sign of the force on one shell with the charge X inside it fixed, not a theorem about motion, about many shells, or about matter that is not a point.
- P3 is for finitely many pieces at one place with one common gamma. The size of gamma and alpha are not derived.
- P5 takes the swing time as 2 pi/sqrt(-F'), the small-swing formula; that formula itself is not proved.
- P6 is about the two functions only; that they are the tension at a cut edge and the pressure of a warm halo is the page's reading, not a theorem.

## The false twin

`SYN25_TWINS_FALSE.lean` is the same file with one thing in each of the 20 statements made false (rest radius sqrt(X(1-X)), friction sign turned round, ratio X in place of X/2, limit 2 in place of 1, and so on); lemmas and proofs are left alone. All 20 fail to compile and no lemma does (`compile_TWINS_FALSE.txt`, exit 1). A failed proof shows that the proof really depends on the statement; that the altered statements are false was judged by hand, not proved in Lean.

The true file: exit 0, no warning, no `sorry`, no added axiom, no `native_decide`; every theorem rests only on propext, Classical.choice and Quot.sound.
