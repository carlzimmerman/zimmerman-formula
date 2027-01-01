Information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.

# LCC24 result: one added line leaves exactly one even slice at each moment, also at a singular point. Certified in Lean for flat space, and for curved space with matter if an even clock exists there

2026-12-31. [Page](FROZEN_CRITERIA.md), frozen at 22:05 EST before any Lean file; [departures](DEPARTURES.md). Companion of [ECS1](../ECS1_even_clock_at_singular_places/RESULT.md), which does curved clouds by numbers. All targets A to D are proved. No data were read. Cold dark energy, never a particle.

## In plain words

- **Without a word about the singular point there is a gap.** Flat space-time, one singular event p. At every far time but that of p there are exactly two even slices (trace K = 0 wherever they are smooth), of whatever shape: the flat one, and one that hangs on p. With N singular events there are at most 2^N.
- **What a singular point can do is one number.** Each singular point pulls on a slice with a number of its own, as a charge does. The **rule** (the point counts as part of the slice) says that all these numbers are zero. Then exactly one slice is left at each far time, for any set of singular events, also points that stay singular for ever.
- **"Now is the slice of largest volume with its far end given" says the same.** In flat space there is exactly one largest slice for each far time. A slice on which a point pulls with the strength C is never it: lift it by eta around the point and it gains the volume 4 pi C eta.
- **Curved, with matter, of any shape, changing with time:** if each moment of a clock is an even slice, then "largest volume with its far end given" picks exactly one slice for each far time, the moment of that clock (`one_largest_in`). Nothing is asked on how fast things change, so a point that forms in a collapse is not shut out. "Even, and no point pulls" picks the same slice (`one_even_slice`), there with a bound on how fast things change. **That such a clock exists is assumed, not proved.**
- **The meeting comes after a finite time.** Outside a round body of mass M, slices that stay under the first light ray from the point can do so only up to a far time that is bounded in Lean (`finite_clock_time`). This leaned on one named hypothesis, a <= 4M (below); LCC27 has since removed it.

It is mathematics. It does not show that nature obeys an even clock, that the rule is true, or that the theory is complete. It closes none of the failures on record. Whether the line joins the action on record is not decided here.

## What is proved

| target | in words | theorem | file |
|---|---|---|---|
| A1, A2 | one pull C; f = T - Int_r^oo C/sqrt(s^4 + C^2) ds; at the centre f -> T - sign(C) sqrt(abs C) A0 | `first_integral`, `from_far`, `centre_limit`, `A0_pos` | Round |
| A3 | no pull exactly when flat; with the rule one slice for each T | `no_pull_iff_flat`, `one_with_rule` | Round |
| A4 | one slice ends on p; its pull is (T/A0)^2 > 0; it stays below p's light | `one_hangs`, `hanging` | Round |
| A5 | without the rule exactly two; in space, of any shape, too | `two_without_rule`, `two_in_space`, `two_by_shape` | Round, Space, Shape |
| B1, B2 | A is strictly monotone; the tangent inequality | `flux_monotone`, `tangent`, `tangent_lt` | Any |
| B3 | any shape, any number of singular points: one slice | `one_slice`, `exactly_one_slice` | Any |
| B4 | the slice without pull has the largest volume, and it alone | `largest_volume` | Volume |
| C1, C2 | curved round slice with matter: one rate without pull; 0 <= N <= 1, never falling outward | `one_rate`, `rate_range` | Rate |
| C3, C4 | without the condition not one (N = 1 - c/s); the abstract existence statement | `flat_rates`, `one_solution` | Rate, AnyRate |
| D | 17 altered statements, each proved false | `not_...` | the two SABOTAGE files |

Beyond the brief:

| in words | theorem | file |
|---|---|---|
| the equation is the trace of the bending of the surface; "even without the rule" means: that trace is zero wherever the slice is smooth, and nothing more | `trace_of_bending`, `without_rule_iff` | Bend, Point |
| each singular point has its own pull; flat exactly when all are zero; one slice by shape alone | `pulls_exist`, `flat_iff_no_pull`, `one_by_shape` | Shape |
| where the gap lies: an event inside p's light cone is on one slice, one outside it (off time 0) on two | `one_moment_inside`, `two_moments_outside` | Cone |
| flat space: one largest slice for each far time; where a point pulls with c, a lift by eta raises the volume by c eta; largest exactly when no point pulls | `one_largest`, `lift_rate`, `lift_rate_hang`, `largest_iff_no_pull` | Largest |
| every space-time with a clock whose moments are even, any shape, any matter: one largest slice for each far time, the moment | `one_largest_in`, `moment_is_largest` | Largest |
| the same with "even, and no point pulls" in place of "largest" | `one_even_slice` | Clock |
| every static round space-time: one slice with the rule; without it two for one singular event, infinitely many for a centre that stays singular; the first-order gain | `static_one_with_rule`, `static_two_without_rule`, `static_infinitely_many`, `static_lift_rate` | Static, Lift |
| the clock's rate on a slice of any shape: one at most, between 0 and 1 | `one_rate_any_shape`, `rate_range_any_shape` | AnyRate |
| outside a round body: the rate falls off as 1 - (M + C')/r, C' the growth of the lag; the finite time | `rate_falls_off`, `lag_under_light`, `finite_clock_time` | Meeting |
| 1.85 < A0 < 1.856, so 0.29 < 1/A0^2 < 0.293 and 3 A0^2 < 10.34 | `A0_between`, `pull_number`, `meeting_number` | Number |

## The main statements, as Lean has them

```lean
theorem no_pull_iff_flat {f : ℝ → ℝ} {C T : ℝ} (h : RoundSlice f) (hT : Tendsto f atTop (𝓝 T))
    (hC : ∀ r, 0 < r → pull f r = C) : C = 0 ↔ ∀ r, f r = T
theorem one_with_rule (T : ℝ) : ∃! f : ℝ → ℝ, RoundSlice f ∧ Tendsto f atTop (𝓝 T) ∧ WithRule f
theorem one_hangs {T : ℝ} (_ : 0 < T) : ∃! f : ℝ → ℝ, RoundSlice f ∧ Tendsto f atTop (𝓝 T) ∧ f 0 = 0
theorem hanging {T : ℝ} (hT : 0 < T) {f : ℝ → ℝ} (h : RoundSlice f) (hf : Tendsto f atTop (𝓝 T)) (h0 : f 0 = 0) :
    (∀ r, 0 < r → pull f r = (T / A0) ^ 2) ∧ 0 < (T / A0) ^ 2 ∧ ∀ r, 0 < r → 0 < f r ∧ f r < r
theorem two_by_shape {T : ℝ} (hT : T ≠ 0) :
    {f : Space → ℝ | EvenSlice {p} f ∧ Tendsto f (cocompact Space) (𝓝 T)}.ncard = 2
theorem one_by_shape [Nontrivial E] {S : Set (E × ℝ)} (hS : S.Finite) (T : ℝ) :
    ∃! f : E → ℝ, EvenSlice S f ∧ Tendsto f (cocompact E) (𝓝 T) ∧
      ∃ c : E → ℝ, Pulls (places_finite hS f).toFinset f c ∧ ∀ x, (x, f x) ∈ S → c x = 0
theorem one_largest [Nontrivial E] (T : ℝ) :
    ∃! f : E → ℝ, LipschitzWith 1 f ∧ Tendsto f (cocompact E) (𝓝 T) ∧ Largest f
theorem one_largest_in [Nontrivial E] (h : EvenMoments N H) {T : ℝ} (hd : LocallyIntegrable (dens H T) volume) :
    ∃! f : E → ℝ, SliceIn N H f ∧ Tendsto f (cocompact E) (𝓝 T) ∧ LargestIn N H f
theorem one_even_slice [Nontrivial E] (h : EvenClock N H) (T : ℝ) :
    ∃! f : E → ℝ, EvenIn N H f ∧ Tendsto f (cocompact E) (𝓝 T)
```

`RoundSlice`, `Slice`, `EvenSlice`, `Pulls`, `Largest`, `EvenMoments`, `LargestIn`, `EvenClock`, `EvenIn` are written out at the head of their files. The hypotheses can be met, and examples are proved: the flat slices and the hanging ones; a rate with matter that has no bound at the point (`matter_rate`); the empty space-time around a point of negative mass (`negative_mass`); every static space-time (`static_clock`) and one that changes with time (`changing_clock`); slices of one and the same lag outside a body (`same_lag`).

## The finite time, in numbers

T0 a far time at which the lag is C0; R a radius outside the body at all times; t0 the time at which the first light ray from the point passes R; alpha^2 = 1 - 2M/R (G = c = 1). If the last slice, of far time T1, still passes R no later than t0, then

    T1 - t0 <= 3 M A0^2 / alpha^5 + sqrt( A0^2 abs(C0 + 3M (t0 - T0)) / alpha^5 ),    3 A0^2 < 10.34.

**Named hypothesis:** the clock's rate falls off as 1 - a/r with a <= 4M. By hand it follows from the positive mass theorem for the slice stretched by (7/8 + N/8)^4, whose mass is M - a/4, where matter is not under more pressure than its density. That step is not in Lean. Without it the statement is false, and that is proved (`not_finite_without_mass`). **Added 1 January 2027: the hypothesis is no longer needed.** [LCC27](../LCC27_a_visible_end_stops_the_even_clock/RESULT.md) proves the finite time in Lean without it (`finite_clock_time` there), from Einstein's constraint and an energy density that is nowhere negative, for one slice alone.

## What is not proved, and the weakest points

1. **The rule is put in by hand.** Nothing here says that nature, or the action as written, has it.
2. **In flat space the slice that is left is simply t = T.** What is proved is that nothing else is left, and that without the rule something else is.
3. **The curved theorems assume the clock. This is the weakest point.** `one_largest_in` and `one_even_slice` take as given a clock whose moments are even slices and whose lines neither begin nor end at a singular point, but for lines of no volume. For ECS1's clouds that is a finding in numbers, not a theorem. They also ask that slices have a bounded slope over the clock's places, and that space have the shape of ordinary space with one far end. `one_even_slice` asks besides that N^2 H change by a bounded factor per unit of time. Near a point that forms in a collapse that may fail; then only `one_largest_in` speaks.
4. **"Even" is the trace of the bending by proof only in flat space.** In static round space-times the formula for it is the standard one, written down; its tie to the volume is proved (`static_lift_rate`). With a general clock "even" is defined by the standard formula for the first-order change of the volume; that this formula is the derivative is not proved for that case.
5. **Part C takes the slice as given.** That a next slice exists is not proved, nor that a given slice has a rate.
6. **Two or more singular events:** at most 2^N slices; that the ones hanging on several of them exist is not proved.
7. **The finite time** is for round bodies with empty space around them and a lag that changes smoothly, and it needs the named hypothesis.

## How to check

    python3 -B closure_2026_12_31/LCC24_one_even_slice_at_a_singular_point/check.py

It compiles every file from source into an empty folder, one at a time, with the Lean and the built Mathlib of `fable_independent_2026/lean_2026` (read only), and asks for the axioms of every theorem. [check.out](check.out): PASS, 17 files, 324 theorems, every one audited, `propext`, `Classical.choice` and `Quot.sound` only, no `sorry`, 505 seconds in all, no file above 44. [check_sabotage.out](check_sabotage.out): PASS, 17 altered statements, each proved false, and three bad files (a proof left open, an axiom of its own, a false step) that the program turns down.

## Prior art, to be checked

Not looked up here, so nothing is claimed as new: slices of largest volume with isolated singular points in flat space-time (Bartnik and Simon 1982, Ecker 1986); the field of a point charge of Born and Infeld, which has the same equation and the same number A0; slices of largest volume around a black hole; the use of a bound on the fall-off of the clock's rate.

LCC24; information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.
