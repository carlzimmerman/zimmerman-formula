Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L\* FITTED; footings never pooled.

# LCC28: no late even slice under a last light, proved in Lean

2027-01-01. **Answer: proved.** Take the far part of a space-time from whose middle light of a singular end goes out. Keep its mass fixed. Then there is a finite time T\* such that no even slice reaches far time T\* or later. So a clock whose "now" is an even slice stops. 201 theorems in Lean, no `sorry`, nothing beyond Lean's three standard axioms.

**And it needs less than was planned.** One of the eight hypotheses, H7, can be dropped, and so can one line each of H4 and H5. Of the other six after H1 none can be dropped: leave out any one of H2, H3, H4, H5, H6, H8, and the rest lets a slice through for every T.

It is mathematics, about functions that meet the hypotheses listed below. That a space-time meets them is not in Lean. Cold dark energy, never a particle; it does not enter.

## In plain words

[ECS2](../ECS2_the_clock_in_the_new_vacuum_collapse/RESULT.md) has this by hand. The steps (height is time, G = c = 1):

1. **Leaning costs bending, and the mass pays for all of it.** The mass is fixed. So beyond a certain distance a slice is nearly level, on the average over all directions.
2. **So its average height hardly changes from there on outward.**
3. **Further in it is low.** It must stay under the last light, and at the distance T/20 that light is no higher than about T/20. So at the distance 4T the average height is still far below 2/5 T.
4. **But there it cannot be low.** The slice is even and goes to T far away. An even slice does not sag: at the distance 4T it stands at 2/5 T or higher. (From T outward it stays lower than half the distance, so it is far from the last light there, and its equation is close to flat space's.)
5. For large T, 3 and 4 contradict each other.

Nothing is followed in time. One late slice is enough for the contradiction. Nothing has to be round. ([LCC27](../LCC27_a_visible_end_stops_the_even_clock/RESULT.md) has the round case, with Einstein's constraint itself in Lean. Here the constraint comes in through H2.)

## The targets

| target | word | what is proved | main theorems |
|---|---|---|---|
| T1 cut-off and rays | **PROVED** | `q = phi(ga) v` changes along a ray by at most `(1+om)(A + 14 N)`, `A^2 <= 24 (8 nu^2 + ka^2 v^2)`; the sum over directions of `(1-q)^2` is at most `6912 pi (E/r + J^2)` | `q_rate`, `A_sq`, `sum_of_q_all` |
| T2 `J` is small | **PROVED** | `J` at `rho l` is at most a number times `l^(-1/2) log l`, and goes to nil | `frame_sum`, `frameBound_log`, `frameBound_zero` |
| T3 slope and averages | **PROVED** | `(df/dr)^2 <= 4 (1-q) + 2 om^2`; the averages over two spheres differ by at most `e` times their distance, for every `e > 0` from some distance on | `slope_sq`, `means_level` |
| T4 no high place far out | **PROVED**, stronger than asked | one distance, the same for all slices and all T, beyond which `f < r/2` | `always_low` |
| T5 the floor | **PROVED** | for large T, if `f < r/2` beyond T: `f >= 4/5 T (1 - sqrt(T/r))` for r >= T, so `f >= 2/5 T` at r = 4T | `above_floor`, `floor_holds` |
| T6 the theorem | **PROVED** | for given E, C, delta, om, R1 there is a finite T\* | `no_late_even_slice` |
| T7 not empty | **PROVED** | level slices of flat space, 0 <= T <= R1, meet H1 to H8 in every far zone. With enough energy a slice that leans meets them too, for any T > 0 | `hypotheses_can_be_met`, `energy_must_be_fixed` |
| T8 H6 and H2 are needed | **PROVED** | without H6: level slices for every T. Without H2: for every T > 0 a round slice that hangs on one event and leans outward under its light. With the energy left free: no T\* serves for all energies | `last_light_is_needed`, `mass_is_needed`, `no_time_for_all_energies` |
| T9, extra | **PROVED** | H3 and H4 from special relativity's form and the product rule, where the far zone is nearly flat | `lean_and_slope_from_lorentz` |
| T10, extra | **PROVED**, no use as a number | `T* = max(20 R, 20 (110592 x 40000^4 (E + (28 C)^2))^3, (200 C)^2)`, R > R1 a distance beyond which `om <= 1/120000` | `explicit_time` |
| added | **PROVED** | the theorem without H7 and without the two lines | `no_late_slice` |
| added | **PROVED** | none of H2, H3, H4, H5, H6, H8 can be dropped | `each_is_needed` |

## The theorem

`Zone` holds what belongs to the space-time: `E, C, δ, R1` and the function `om`, which goes to nil far away. `Slice` holds the functions of a slice: its time `f`, `v`, its bending `ka`, `nu`, its lean `ga`, its volume factor `m`, the unsteadiness `N`, the light time `u`, and the numbers `A`, `B` of its equation. `EvenSlice Z T S` says H1 to H8. `EvenEnough Z T S` says what is really used.

```lean
theorem no_late_even_slice (Z : Zone) :
    ∃ Tstar : ℝ, ∀ T, Tstar ≤ T → ∀ S : Slice, ¬ EvenSlice Z T S

theorem no_late_slice (Z : Zone) :
    ∃ Tstar : ℝ, ∀ T, Tstar ≤ T → ∀ S : Slice, ¬ EvenEnough Z T S
```

Both are printed with all their hypotheses, as Lean reads them, in [check.out](check.out).

## What is assumed, and from where

"Needed" means: in every far zone and for every T > 0 something is written out that meets all the others.

| | in words | from where | needed? |
|---|---|---|---|
| H1 | the slice is a graph `t = f(x)` far out, twice differentiable, `f >= 0`, `f -> T`, spacelike | a complete slice is a graph (ECS2, section 2); the far zone is nearly flat (F1) | it says what a slice of far time T is |
| H2 | the sum of `8 nu^2 + ka^2 v^2` over its far part is at most `16 pi E`; its volume factor is at least `(1 - om)/ga` | the constraint of ordinary gravity and **the positive mass theorem** (ECS2, step 1), by hand | yes |
| H3 | the lean goes to nil far away; it changes only by bending or by an unsteady frame | the first is part of "reaches far time T"; the second is T9, in Lean, for a nearly flat far zone (F1) | yes |
| H4 | where the lean is small, the slope is small; the slope never exceeds `1 + om` | T9, in Lean, for a nearly flat far zone (F1) | yes; **the last half not** |
| H5 | a light time `u` with `du/dr = df/dr - 1`, but for `om`; the frame is steady like `r^(-1/2)/(1+abs u)`; `u` is near `f - r` | **the papers' far zone** (F2; ECS2, section 3), by hand, papers unchecked | yes; **the last third not** |
| H6 | the slice stays under the last light, `f <= (1 + om) r` | **the papers' last light** (F3), unchecked | yes |
| H7 | near the last light `u` does not rise outward | the papers' far zone (F5) | **no** |
| H8 | where `t <= r/2` the slice is even, and its equation is close to flat space's | the form of the equation of an even slice; fall-off there (F4); the first slice is even. By hand | yes |

- **Without H8** it is a wide flat hollow in flat space, `f = T r^2/(r^2 + L^2)`. The wider, the less it costs. So late slices that are only spacelike exist at next to no cost. What is excluded is late **even** slices.
- **Without H2** it is an even slice of flat space that hangs on one event: a fixed shape, as large as T. Its bending, added up, grows with T. So it is the fixed mass that excludes it.
- **Without H6** it is the level slice of flat space. So the theorem says nothing against the even clock at an ordinary hole, where no last light exists.
- **For H3, H4 and H5** the examples are not true slices. They are the one of H2 with false entries: its bending is not written down, or its lean is not, or the far frame is blamed for it. They show that the theorem needs the rules that tie bending, lean and frame to each other. Nothing more.

T9 starts from a list of its own, written in the structure `Seen`: the observers of the far frame and of the slice along a ray, their slopes, the bending and its size, the unsteadiness, and how far the far zone is from flat. It is shown that such a view exists also of a slice that leans (`hang_seen`).

## What was changed in the route

**No step of it was wrong.** One part can be done more simply. The route adds up the unsteadiness of the frame at all places far out where the slice leans little. For that it needs H7, a scale that depends on the slice, and two cases at the end. It is enough to look beyond the last place on each ray where the slice leans strongly. Whatever happens before that place, `q` is nil there and cannot be lower. Beyond it `u` falls for ever at a rate of at least 1/10, so it is small only once and only briefly. The sum is at most `28 C / r^(1/6)`, for every slice and every T (`settles_last`).

So Theorem 1 of ECS2 does not need its condition (F5), which enters there in this one step only (by hand). Nothing else of that page is touched. All other changes are in [DEPARTURES.md](DEPARTURES.md).

## What it does not say

- **It is not a check of the six papers.** Whether such space-times exist, and whether their far zones are as claimed, is outside.
- It is ordinary gravity only. The push of the theory is not in it.
- It does not say what comes after the last even slice, nor by which rule one would go on.
- It does not say that the even clock is nature's.
- **It closes none of the failures on record** (small satellites, the Milky Way, galaxies in clusters).
- In Lean a slice is a bundle of functions. It is not a surface in a space-time. Only T9 ties the lean, the bending and the frame to each other.
- Slices that are tilted far away are not covered: H1 asks `f -> T`.

## Weakest point

**That H1 to H8 hold in the claimed space-times.** This is by hand and rests on papers that nobody is known to have checked. Most of it rests on H5, a frame that is steady all the way up to the last light. ECS2 says that the papers do not state it in this form, and derives it in a few lines. After that comes H2: it needs the positive mass theorem at a fall-off like `r^(-1/2)`, the edge of where it holds (ECS2, section 3).

## How to check it

    python3 -B closure_2026_12_31/LCC28_no_late_even_slice_under_a_last_light/check.py

It compiles the 17 files from source, one at a time: 391 s of Lean in all and 50 s for the slowest file, on a busy machine. It asks Lean for the axioms of every theorem and of every other declaration, prints the definitions and the main statements as Lean reads them, and tests itself on a hole, an axiom of one's own, the theorem without the last light and a false number. It also looks whether the frozen page is still the one of its stamp ([check.out](check.out)). Lean and Mathlib are those of `fable_independent_2026/lean_2026`; nothing is written there.

| part | file | what is in it |
|---|---|---|
| 1 | `LCC28_Setting` | the far zone, the slice, H1 to H8 |
| 2, 3 | `_Polar`, `_Tools` | sums over directions and distances; rises along a line |
| 4, 5 | `_Cut`, `_Rays` | T1 |
| 6 | `_Frame` | T2, by the route |
| 7 | `_Slope` | T3, first half |
| 8 | `_Last` | the shorter way, without H7 |
| 9 | `_Near` | T3 in full, T4 |
| 10, 11 | `_Radial`, `_Floor` | second slopes of round functions; the floor bends the wrong way |
| 12 | `_Theorem` | T5, T6, T10 |
| 13 | `_Level` | T7, T8 (a) |
| 14, 15 | `_Hanging`, `_Needed` | T8 (b) |
| 16 | `_Lorentz` | T9 |
| 17 | `_Each` | each of the six is needed |

Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L\* FITTED; footings never pooled.
