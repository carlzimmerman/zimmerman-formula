Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L\* FITTED; footings never pooled.

# LCC27 result: around a round body, a singular end that can be seen from far stops the even clock at a finite far time. Proved in Lean; the hypothesis that LCC24 had to name is gone

2027-01-01. [Page](FROZEN_CRITERIA.md), frozen at 00:18 EST before any Lean file; [departures](DEPARTURES.md). Companion of [LCC24](../LCC24_one_even_slice_at_a_singular_point/RESULT.md) and [ECS1](../ECS1_even_clock_at_singular_places/RESULT.md). All targets T1 to T6 are PROVED as stated. No data were read. Cold dark energy, never a particle.

## The answer

- **Yes, the hypothesis can go, and the proof as given is right.** Take a round body of any stuff, moving as it likes, its energy density nowhere negative, with empty space around it (mass M, G = c = 1). An even slice (trace of its bending zero) with a smooth centre crosses its surface at the radius R_b > 2M at the time t_b. Then its far time T obeys **abs(T - t_b) <= sqrt(2 M R_b) / (1 - 2M/R_b)^(3/2)**. Nothing is asked of the momentum, of other slices or of how the clock's rate falls off.
- **So a singular end that can be seen from far stops the even clock.** Its first light leaves the body at a time t0, outside 2M. A slice stays under that light exactly when it crosses the surface no later than t0. R_0 > 2M and R_max are the smallest and the largest radius of the surface up to then. None of these slices has a far time later than **T\* = t0 + sqrt(2 M R_max) / (1 - 2M/R_0)^(3/2)**, whatever the body is made of. Past T\* the clock has no such slice left: by then it has met the end, or has stopped before. What it does then needs a word of its own (LCC24's subject).
- **If no stuff carries more momentum than energy, the bound is smaller:** T <= t0 + M/(1 - 2M/R_0)^(3/2), and no largest radius is needed.
- **A body that shines** stops the clock, too. The last far time then moves out with the logarithm of the time that it has shone.
- **For ordinary bodies** the same lines say: the even clock and the far clocks differ at the surface by at most 4.8 milliseconds for the Sun and 0.8 microseconds for the Earth; with the momentum held by the energy, 4.9 microseconds and 15 picoseconds. For a body at rest they do not differ at all (by hand).

It is mathematics. It does not show that nature makes such ends, that the even clock is nature's, or that the theory is complete. It closes none of the failures on record.

## What is proved

| target | in words | theorem | file |
|---|---|---|---|
| T1 | R' <= 1 all along the slice; the density may jump and thin shells may sit at countably many places | `slope_le_one` | [Slice](LCC27_Slice.lean) |
| T2 | the pull C of LCC24 obeys C^2 <= 2 M R_b^3; M >= 0 follows | `pull_le`, `mass_nonneg` | [Outside](LCC27_Outside.lean) |
| T3 | the bound on abs(T - t_b); the same from any radius further out | `far_time`, `far_time_at` | Outside |
| T4 | T <= T\*; there is none later | `far_time_le_last`, `no_late_slice` | [End](LCC27_End.lean) |
| T4, with the light written out | a surface slower than light and its first light: a slice stays under it exactly when it crosses no later than t0; then T <= T\* | `under_light_iff`, `visible_end` | End |
| T5 | flat space; a ball of even density at rest; a ball with a pull C > 0 and t_b < T; a hollow shell; for any moving surface, at each time, a slice under its light | `flat_space`, `ball_at_rest`, `moving_ball`, `hollow_shell`, `seen_ball` | [Examples](LCC27_Examples.lean) |
| T6 | 16 altered statements, each proved false (below) | `not_...` | the two SABOTAGE files |

Beyond the targets:

| in words | theorem | file |
|---|---|---|
| LCC24's finite time without its named hypothesis, for one slice alone | `finite_clock_time` | End |
| a slice outside given as a curve is one of LCC24's: it is a graph, and it never turns back | `Curve.leaves`, `Curve.goes_out`, `curve_bounds` | [Curve](LCC27_Curve.lean) |
| momentum held by the energy: R' + R abs(k) <= 1, abs(C) <= M R_b, and the smaller bound | `speed_le_one`, `pull_le_mass`, `far_time_mass`, `visible_end_mass` | [Momentum](LCC27_Momentum.lean) |
| a shell of light has abs(C) = M R_b | `light_shell_outside` | Momentum |
| a body that shines: the last far time, and an example that needs the logarithm | `far_time_lit`, `visible_end_lit`, `shell_going_out` | [Light](LCC27_Light.lean) |

[Tools](LCC27_Tools.lean) and [Fit](LCC27_Fit.lean) hold the steps of analysis and the way to build whole slices.

## The main statements, as Lean has them

```lean
structure Shape (R R' k ρ σ : ℝ → ℝ) (J : Set ℝ) : Prop where
  pos : ∀ s, 0 < s → 0 < R s
  cont : ∀ s, 0 < s → ContinuousAt R s
  slope : ∀ s, 0 < s → s ∉ J → HasDerivAt R (R' s) s
  right : ∀ s, 0 < s → Tendsto R' (𝓝[>] s) (𝓝 (R' s))
  left : ∀ s, 0 < s → Tendsto R' (𝓝[<] s) (𝓝 (R' s + 4 * π * σ s * R s))
  bent : ∀ s, 0 < s → s ∉ J → DifferentiableAt ℝ R' s
  constraint : ∀ s, 0 < s → s ∉ J →
    2 * (1 - R' s ^ 2) / R s ^ 2 - 4 * deriv R' s / R s = 6 * k s ^ 2 + 16 * π * ρ s
  breaks : J.Countable
structure EvenSlice (R R' k ρ σ : ℝ → ℝ) (J : Set ℝ) : Prop extends Shape R R' k ρ σ J where
  centre : Tendsto R (𝓝[>] 0) (𝓝 0)
  smooth : Tendsto R' (𝓝[>] 0) (𝓝 1)
  density : ∀ s, 0 < s → 0 ≤ ρ s
  shells : ∀ s, 0 < s → 0 ≤ σ s
structure Leaves (M R_b t_b T : ℝ) (R R' ρ f : ℝ → ℝ) (s_b : ℝ) : Prop where
  place : 0 < s_b
  radius : R s_b = R_b
  time : Tendsto f (𝓝[>] R_b) (𝓝 t_b)
  even : Outside M R_b T f                    -- LCC24's: the pull `pullS` of t = f(r) has the slope zero, and f -> T
  outward : ∀ s, s_b < s → R_b < R s
  length : ∀ s, s_b < s → R' s * √(outβ M (R s) ^ 2 - outα M (R s) ^ 2 * deriv f (R s) ^ 2) = 1
  empty : ∀ s, s_b < s → ρ s = 0
def Crosses (M R_b t_b T : ℝ) : Prop :=
  ∃ (R R' k ρ σ : ℝ → ℝ) (J : Set ℝ) (f : ℝ → ℝ) (s_b : ℝ), EvenSlice R R' k ρ σ J ∧ Leaves M R_b t_b T R R' ρ f s_b

theorem slope_le_one {R R' k ρ σ : ℝ → ℝ} {J : Set ℝ} (h : EvenSlice R R' k ρ σ J) : ∀ s, 0 < s → R' s ≤ 1
theorem pull_le (h : EvenSlice R R' k ρ σ J) (o : Leaves M R_b t_b T R R' ρ f s_b) (hb : 2 * M < R_b) {C : ℝ}
    (hC : ∀ r, R_b < r → pullS (outα M) (outβ M) f r = C) : C ^ 2 ≤ 2 * M * R_b ^ 3
theorem far_time (h : EvenSlice R R' k ρ σ J) (o : Leaves M R_b t_b T R R' ρ f s_b) (hb : 2 * M < R_b) :
    |T - t_b| ≤ √(2 * M * R_b) / (1 - 2 * M / R_b) ^ (3 / 2 : ℝ)
def lastTime (M R₀ Rmax t₀ : ℝ) : ℝ := t₀ + √(2 * M * Rmax) / (1 - 2 * M / R₀) ^ (3 / 2 : ℝ)
theorem far_time_le_last (h0 : 2 * M < R₀) (c : Crosses M R_b t_b T) (h1 : R₀ ≤ R_b) (h2 : R_b ≤ Rmax) (h3 : t_b ≤ t₀) :
    T ≤ lastTime M R₀ Rmax t₀
theorem no_late_slice (h0 : 2 * M < R₀) :
    ¬ ∃ R_b t_b T : ℝ, Crosses M R_b t_b T ∧ R₀ ≤ R_b ∧ R_b ≤ Rmax ∧ t_b ≤ t₀ ∧ lastTime M R₀ Rmax t₀ < T
theorem under_light_iff (hM : 0 ≤ M) {X X' : ℝ → ℝ} (S : Surface M X X') (hf : Outside M (X t_b) T f)
    (ht : Tendsto f (𝓝[>] (X t_b)) (𝓝 t_b)) : (∀ r, X t_b < r → X t₀ ≤ r → f r ≤ t₀ + lightTime M (X t₀) r) ↔ t_b ≤ t₀
theorem visible_end {X X' : ℝ → ℝ} (S : Surface M X X') (h0 : 2 * M < R₀) (range : ∀ t ≤ t₀, R₀ ≤ X t ∧ X t ≤ Rmax)
    (h : EvenSlice R R' k ρ σ J) (o : Leaves M (X t_b) t_b T R R' ρ f s_b)
    (under : ∀ r, X t_b < r → X t₀ ≤ r → f r ≤ t₀ + lightTime M (X t₀) r) : T ≤ lastTime M R₀ Rmax t₀
theorem far_time_mass (h : EvenSlice R R' k ρ σ J) (m : Held R R' k j ρ τ σ J) (o : Leaves M R_b t_b T R R' ρ f s_b)
    (hb : 2 * M < R_b) : |T - t_b| ≤ M / (1 - 2 * M / R_b) ^ (3 / 2 : ℝ)
theorem far_time_lit (h : EvenSlice R R' k ρ σ J) (m : Held R R' k j ρ τ σ J) (l : Lit R R' k u u' J s_b s_e)
    (o : Leaves M (R s_e) (u s_e + star M (R s_e)) T R R' ρ f s_e) (hb : 2 * M < R s_b) :
    T ≤ u s_b + R s_b + 2 * M * log (R s_b - 2 * M + (u s_b - u s_e)) + M / (1 - 2 * M / R s_b) ^ (3 / 2 : ℝ)
```

R is the area radius and R' its slope along the slice's own length s; the bending is diag(-2k, k, k); rho is the energy density; sigma is the surface density of a thin shell; J holds the places where rho jumps or a shell sits. `Surface` (a path X(t) > 2M slower than light), `lightTime` (the time light takes from one radius to the other), `Held` (the second constraint, and momentum <= energy) and `Lit` (the body's light, u the same along each ray) are written out in their files. Letters without a type here are free: numbers, functions of s or r, and the set J.

## On the proof

Every step of the paper is right. Two of its steps need a word more, and Lean has it. R' > 0 outside needs that the slice leaves the surface outward: it does, because the surface is slower than light and the slice goes to its outside (`outward_of_surface`, `Curve.goes_out`). And the slice crosses no later than t0 because the surface cannot overtake its own light (`light_ahead`, `crosses_before_light`).

**How good are the bounds?** The 2 in T2, the 1 in T3 and the 1 in the smaller bound cannot be made smaller; that is proved. The power 3/2 is not sharp near 2M: by hand, the largest lag grows there only like 2M log(M/(R_b - 2M)). So T\* is far too late when the end is only just visible from far, and close when it is well visible.

## Altered statements, each proved false

- Without rho >= 0: T1, T2 and T4 fail; the far time has no bound.
- Without a smooth centre (the flat slice hung on a point: M = 0 but C > 0): T2 and T4 fail, in the same way. With a thin shell of negative density: T1 and T4.
- Smaller numbers: c < 2 in T2; c < 1 in T3; c < 1 in the smaller bound; abs(C) <= M R_b without a word on the momentum; R' < 1 in place of R' <= 1; T <= t0 in T4.
- T4 without a floor R_0 > 2M: no bound, even if every surface is outside 2M. **And inside a hole:** slices that all cross the surface at one and the same ingoing time, at radii between M and 3M/2, have any far time. So an end that is hidden in a hole does not stop the clock in this way.
- A body that shines without a start of its light: no bound.

## Numbers beside the proof

From [lcc27_numbers.py](lcc27_numbers.py), [output](lcc27_numbers.out). They are not part of the proof.

- The formulas for the curvature, the two constraints, the outside and the light around the body, worked out from the metrics with symbols: all agree.
- 400 random slices with matter inside, 2M/R_b up to 0.97: R' - 1 never above zero; C^2/(2 M R_b^3) up to 0.72; the lag up to 0.75 of its bound. In 219 of them the momentum is held by the energy: abs(C)/(M R_b) up to 0.78, the lag up to 0.72 of the smaller bound. In the others abs(C)/(M R_b) goes up to 16. 98 of the 219 were carried on through light around the body: the bound for a body that shines holds.
- **Beside ECS1's clouds.** In all 31 clouds whose end can be seen from far, the far time at which the even slices met the end comes before T\*, as it must: at 0.69 to 0.996 of it, counted from the start (smaller bound; cold matter holds its momentum).

## What is not proved, and the weakest points

1. **T4 says how late a slice can be, not that slices get there. This is the weakest point.** That the slices go on, one after the other, until they touch the end is not proved. They might stop before, for another reason; then the clock has a gap even earlier. That they do meet it is a finding in numbers, for ECS1's clouds. What the clock does after the meeting is not touched.
2. **"Under the first light" is a hypothesis.** The reason is in words: what lies on or beyond the first light from the end is not decided by the start. In Lean it is the line `under` of `visible_end`. It is the same as "no later than t0 at the surface" (`under_light_iff`), so nothing else hides in it.
3. **Round bodies only,** with empty space around them or with light that goes straight out. The six papers of 30 December 2026 (OpenAI, "Vacuum gravitational collapse I to VI") claim such ends from gravity waves alone; these are not round and are not covered.
4. **Einstein's equations come in as written formulas:** the curvature of a round slice, the constraints, 1 - 2M/r outside, the metric of light going out. They are the standard ones, and the script checks them with symbols. Lean does not derive them from a metric. "Even outside" is LCC24's own notion.
5. **Ordinary gravity with an energy density that is nowhere negative.** Any field counts as stuff. Whether every field of the theory on record has such a density is not looked at here.
6. The surface's path is given for all times. Before the start and after t0 any continuation slower than light will do, as long as it keeps between R_0 and R_max before t0.
7. For a body that shines the example in Lean is a thin shell of light around empty space. Steady light is tried in the script only.

## How to check

    python3 -B closure_2026_12_31/LCC27_a_visible_end_stops_the_even_clock/check.py

It compiles every file from source into an empty folder, one at a time, with the Lean and the built Mathlib of `fable_independent_2026/lean_2026` (read only), and asks for the axioms of every theorem. [check.out](check.out): PASS, 9 files, 86 theorems, every one audited, `propext`, `Classical.choice` and `Quot.sound` only, no `sorry`, no file above 27 seconds; under them the eight files of LCC24 on which the lane stands (208 theorems), compiled again and found to be the ones of LCC24's own list. [check_sabotage.out](check_sabotage.out): PASS, 2 files, 29 theorems, 16 altered statements proved false, and five bad files that the program turns down: a proof left open, an axiom of its own, a false step, T2 with the constant 1 in place of 2, and T1 with the density free in sign, the last two with their proofs unchanged. About 9 minutes in all on a busy machine.

## Prior art, to be checked

Not looked up here, so nothing is claimed as new. From memory: even slices around a hole pile up at 3M/2 (Estabrook and others 1973, Reinhart 1973); the metric of a body that shines (Vaidya 1951); bounds on R' + R k and R' - R k along round slices (Malec and O Murchadha 1994), which may well contain T1 and the smaller bound.

## Expected before, and found

T1 0.99, T2 0.97, T3 0.97, T4 0.97, T5 0.93, T6 0.90: all PROVED as stated. Extras: shells 0.9, light ray 0.8, curve 0.85, momentum 0.75, light going out 0.2: all done. So my odds for the last one were too low.

Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L\* FITTED; footings never pooled.
