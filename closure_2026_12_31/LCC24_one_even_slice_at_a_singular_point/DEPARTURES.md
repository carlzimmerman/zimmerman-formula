# LCC24 departures from the frozen page

Information only; adopts nothing; moves no gate word. The [page](FROZEN_CRITERIA.md) was frozen at 22:05:12 EST on 2026-12-31 and has not been changed since. Every change of a target, and everything that was added after it, is listed here.

No target was dropped. No target turned out false. One (B4) would have been false as Lean reads it without one more hypothesis.

## Targets that changed

| | page | what is proved | why |
|---|---|---|---|
| A, set-up | f on r > 0 | a round slice is written as a function on the whole line with f(-r) = f(r) and no jump at r = 0 (`RoundSlice`); the first integral and the formula are for r > 0 alone (`RoundEven`) | so that "exactly one f" means one function, without values left over at r = 0 and below |
| A4, A5 | T > 0 | every far time T; for A5 every T but 0. At T = 0, the time of p itself, the two slices are one (`one_at_p`) | stronger |
| A5 | "not that there are only two when slices need not be round" | there ARE only two when slices need not be round (`two_in_space`, `two_by_shape`) | stronger than the page said it would be |
| B3 | finitely many points, two slices equal | any set S of singular events that the slice meets in at most countably many places (also points that stay singular for ever); tests with smooth functions of bounded reach only; no rate of decay asked; and counted: exactly one (`one_slice`, `exactly_one_slice`) | stronger |
| B4 | every competitor g | every g whose difference in volume is a finite number (`hD : Integrable ...`) | Lean gives the integral of a function without a finite integral the value 0, so "= 0 only for g = f" needs it (by hand: a g that falls to T like 1/sqrt(abs x) would break it). Without it there is a version on every bounded piece where the slices are more than eps apart (`volume_piece`) |
| C1 | bounded near s = 0, and R^2 N' -> 0 | R^2 N' -> 0 only (`one_rate`) | the bound follows (`bounded_of_noPull`), so it is not asked. The page's wording is there too (`one_rate_bounded`) |
| C4 | optional, abstract | abstract, as the page says (`one_solution`); and, not abstract, one rate at most on a slice of any shape (`one_rate_any_shape`) | that a given slice has a rate is still not proved |

## Added after the freeze, on this lane's own account

They were named on the page as "beyond the brief" where marked with a star.

- \* The round slices in three-dimensional space, tested value -4 pi C phi(p) (`LCC24_Space`), and where in space-time the gap lies (`LCC24_Cone`).
- \* The equation is the trace of the bending of the surface (`LCC24_Bend`), and "without the rule" means exactly: that trace is zero wherever the slice is smooth (`LCC24_Point`, `LCC24_Shape`). The page asked that A(grad f) have a finite total near a singular point. That is now proved, not asked, for a slice that is twice smooth off finitely many places.
- \* C1 in any shape (`LCC24_AnyRate`).
- \* A0 between two bounds: 1.85 < A0 < 1.856 (`LCC24_Number`).
- Part A in every static round space-time (`LCC24_Static`).
- One even slice at each moment in every space-time that has an even clock (`LCC24_Clock`). The page said that curved clouds stay numerical except for part C. This goes further than the page, under a hypothesis that is named: the clock exists, and lengths and rate change by a bounded factor per unit of time.

## Added on request, after ECS1's result was known (about 23:00 EST)

ECS1 words the line as "now is the slice of largest volume with its far end given". So three things were asked for and are added. They were not on the page, and ECS1's numbers were known when they were written.

1. A slice on which a point pulls is never the largest; lifted by eta around the point it gains 4 pi C eta (`LCC24_Largest`, and `LCC24_Lift` for static round space-times).
2. So the largest slice has no pull, and it is the only one: in flat space (`one_largest`, `largest_iff_no_pull`) and in every space-time with a clock whose moments are even slices (`one_largest_in`). There the bound on the rate of change is not needed, so it is not asked.
3. The slices cannot stay under the first light ray for more than a finite time of the far clock (`LCC24_Meeting`). Here the fall-off of the clock's rate, a <= 4M, is a NAMED HYPOTHESIS, as asked. It is not proved.

## The check program

Its first full run turned down `LCC24_Tools` for "1 theorems without a list of axioms". The cause was the program: it could not read a theorem's name that ends in an apostrophe. The pattern was mended. After that the files Clock and Largest were made stronger (point 2 above: no bound on the rate of change). [check.out](check.out) and [check_sabotage.out](check_sabotage.out) are of the run after all changes, again from an empty folder.
