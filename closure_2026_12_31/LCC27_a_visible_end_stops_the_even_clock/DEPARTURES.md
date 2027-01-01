# LCC27 departures from the frozen page

Information only; adopts nothing; moves no gate word. The [page](FROZEN_CRITERIA.md) was frozen at 00:18:35 EST on 2027-01-01 and has not been changed since. Every change of a target, and everything that was added, is listed here.

No target was dropped. None turned out false. No step of the given proof was wrong. Every target counts as PROVED as stated.

## How the targets read in Lean

| | page | in Lean | why |
|---|---|---|---|
| setting | M the mass outside | nothing is asked of the sign of M; M >= 0 follows (`mass_nonneg`) | stronger |
| setting | the slice crosses the body's surface | it crosses a sphere of radius R_b with empty space beyond it: the surface, or any sphere around it | stronger |
| setting | rho may jump, R' continuous | thin shells are taken in, too: R' may drop by 4 pi sigma R, sigma >= 0, at countably many places | the same proof covers them |
| setting | R' > 0 outside because it never vanishes | the slice outside is a graph over the radius, so it goes outward by its form. For a slice given as a curve it is proved (`Curve.goes_out`), and that it leaves the surface outward is proved from "the surface is slower than light" (`outward_of_surface`) | the paper's step needs the first direction; this says where it comes from |
| T1 | all along the slice | for s > 0. At the centre R' tends to 1 by hypothesis | the structure speaks of s > 0 only |
| T4 | every slice has to cross in time, at such a radius | `far_time_le_last`, `no_late_slice`: these are the hypotheses. `visible_end`: they are derived from a surface slower than light and a slice that stays under the first light | the second is an extra of the page |
| T6 | "or a wrong power" | with the density free in sign T1, T2 and T4 fail; abs(C) <= M R_b in place of C^2 <= 2 M R_b^3 fails as long as nothing is asked of the momentum (`not_T2_mass_times_radius`) | see the next line |
| T6 | a power other than 3/2 in T3 | no counterexample, because there is none: near R_b = 2M the power 3/2 is NOT sharp. By hand, and by a few numbers, the largest lag grows there only like 2M log(M/(R_b - 2M)) | reported as it is |
| T6, last part | without R_b > 2M the far time has no bound | done (`Altered.not_T4_inside_a_hole`). Inside 2M the far clock's time t is of no use, so these slices are written with the ingoing time v = t + r\*. Outside 2M it is proved to be the same notion (`Through.leaves`). The late slices also hold their momentum by their energy | so the counterexample hits the better bound below as well |

## Extras of the page

All done: thin shells; the light ray and the surface written out (`visible_end`); the slice as a curve (`LCC27_Curve`; it assumes M >= 0); the better bound if no stuff carries more momentum than energy (`LCC27_Momentum`); the Sun and the Earth ([numbers](lcc27_numbers.out)); light going out around the body (`LCC27_Light`, odds on the page 0.2).

Light going out differs from what was asked. Asked: a mass function that never exceeds M. Proved: the part of space-time that the light crosses is the one of light going out only, -(1 - 2m/r) du^2 - 2 du dr + r^2 (round part), and the momentum is held by the energy. The condition m <= M turned out not to be needed. The last far time then grows with the logarithm of the time that the body has shone, and an example shows that this is so.

## Added on this lane's own account

- LCC24's `finite_clock_time` without its named hypothesis and for one slice alone (`LCC27.finite_clock_time`).
- "The slice stays under the first light" and "it crosses the surface no later than t0" are proved to be the same (`under_light_iff`); and for a surface that moves as it likes there is, at each time, a slice that meets the hypotheses of `visible_end` (`seen_ball`).
- The constants 2 (T2), 1 (T3) and 1 (the better bound) cannot be made smaller: proved (`not_T2_smaller`, `not_T3_smaller`, `not_mass_bound_smaller`).
- T4 needs its floor R_0 > 2M and its "+ sqrt(...)": without them it is false (`not_T4_without_floor`, `not_T4_at_once`). R' < 1 in place of R' <= 1 is false (`not_T1_strict`, flat space).
- In the numbers script, two things that were not planned: some of the random slices go on through light around the body, and T4 is set beside the 31 clouds of [ECS1](../ECS1_even_clock_at_singular_places/RESULT.md) whose end can be seen from far.

## The check program

It is LCC24's with three changes: it compiles the eight files of LCC24 on which this lane stands, too, and compares them with LCC24's own list; it looks whether the frozen page is still the one of the stamp; and two of its bad files are made from this lane's own text (T2 with the constant 1, T1 with the density free in sign, their proofs unchanged). I stopped its first full run half way, to add `under_light_iff` and `seen_ball`. [check.out](check.out) and [check_sabotage.out](check_sabotage.out) are of the run after all changes, again from an empty folder.
