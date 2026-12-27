# DRV1 addendum A26, second freeze: a new sentence and one stronger statement

2026-12-27. Written and committed alone, before any proof of its statements. It replaces section 2 of
`FROZEN_CRITERIA_A26.md` (the sentence to be graded) and adds statements to J0 to J3. All the rest of that file stays as it
is, the apply rule too. Information only: adopts nothing, changes no gate word. kappa = 1/2, X = 5.41 and L* stay FITTED;
footings never pooled.

## 1. What went wrong

**The sentence frozen first is false for Lambda > 0.** It says: "With P = 0, no multiplier and a static clock of unit rate,
the metric can be no other." The independent reader (check V7) found a counterexample. A space whose area radius is
1/sqrt(Lambda) everywhere (Nariai's) is static, round and empty too, and has a clock of unit rate that does not accelerate.
J1 leaves it out, because it uses the area radius as a coordinate. Section 5 (ii) said so; the sentence did not.

By the apply rule an error that stands keeps the row OPEN. Adding a condition to the sentence would remove the error and
leave a hole in the word "is", which is what this addendum is about. So the stronger claim is stated here, with the area
radius free, and has to be proved.

The reader's second error: "static ... with the horizons" is wrong when 9 Lambda M^2 > 1. Then there is no horizon and no
place where the hole stands still. The reader also gave ten smaller points on scope and wording. The new sentence takes
them in, or they go into the row's limits; `DEPARTURES.md` will list all twelve.

**State at this freeze.** Lean has accepted proofs of J0 to J3, and that T1 and T2 are false (a working copy; the checks V1
to V5 are still to come). Of the statements below nothing had been written in Lean. sympy's Einstein tensor for the larger
family had been computed, only to see whether J4 is true. As algebra it is.

## 2. The new statements: `drv1_a26b_statement.lean`, committed with this file and not changed after it

- **J4 `RadiusFree`.** Any round metric that depends on one coordinate y only, with the area radius R(y) a free function,
  and the reading of a clock of unit rate as the time coordinate. If the action is stationary, then either R changes
  everywhere and the metric is J1's with R as the coordinate, with one M and one E > 0; or Lambda > 0 and R is
  1/sqrt(Lambda) everywhere.
- **J5 `RadiusLine`.** In the first case the line element is Schwarzschild-de Sitter's.
- **J6 `OtherSpace`.** The second case is real: for every Lambda > 0 such a space is stationary.
- **J7 `NoUniversalHorizonAtAll`.** For every clock of this kind Q = 1 and u.chi = -1 at every point.
- **T3 `NoOther`**, to be proved FALSE: the sentence frozen first, taken at its word.

## 3. The sentence to be graded, in place of the first one

> For every M > 0 and Lambda >= 0, action (A) has a round vacuum solution that stays the same while its clock runs, on all
> of space but the centre: Schwarzschild-de Sitter with the clock on Painleve-Gullstrand time (Q = 1, A = 0, P = 0, charge
> 0). The axis, the inside and the horizons, if there are any, are in it. With P = 0, no multiplier and a clock of unit rate,
> a smooth round metric that stays the same while the clock runs can only be Schwarzschild-de Sitter, with some constant M.
> The one kind of exception, for Lambda > 0, is a space whose area radius is 1/sqrt(Lambda) everywhere, which is no hole. The
> clock can be another: the equations leave open one constant E > 0, wherever f = 1 - 2M/r - Lambda r^2/3 is below E^2, and
> whether it falls inward or outward. Painleve-Gullstrand time is E = 1. None of these clocks has a universal horizon. Light
> can circle in the equator only at r = 3M. At Lambda = 0 a light ray from outside falls in exactly if its impact parameter
> is below 3 sqrt 3 M, the edge of Schwarzschild's shadow.

## 4. What has to hold

- V0, V2, V3 and V5 cover the new files as well: J4 to J7 proved as frozen, T3 proved false. A26's MUTATE file gets two
  more altered statements, so six mismatches are expected.
- V7, second reading: the same reader reads the new sentence and J4 to J7 and tries to break them, and proves their own
  version of J1 from the proof of J1.
- The apply rule is the old one: PROVED iff V0 to V5 pass, V6 finds no use that needs more than the sentence, and no error
  found in V7 stands. **There will be no third sentence.** If J4 cannot be proved, or if the second reading finds the new
  sentence false anywhere, the row stays OPEN, and its text is narrowed to what is proved. Changes that only make a word
  clearer are allowed and are listed.
- The counts of section 6 and the places of section 7 stay as they are.
