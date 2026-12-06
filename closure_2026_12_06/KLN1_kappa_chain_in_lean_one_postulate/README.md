# KLN1: the kappa chain in Lean with one postulate

**In plain words.** Lean certifies that the chain from the postulate to kappa = 1/2 and to
Lambda = 32 pi a0^2 / c^4 has no gap, and that the horizon statement (a uniformly accelerated observer has
a horizon at distance c^2 / a) is a theorem of special relativity. Lean also shows that the postulate is
equivalent to kappa = 1/2 (`postulate_iff_half`), so the certificate does NOT make the one half follow from
first principles: the one half is NOT derived, it stays FITTED. No proof assistant can certify that nature
obeys the postulate.

The owner, verbatim (coordinating chat, 2026-12-06 about 17:48 UTC): "are you really going to let qwen4
derive kappa from first principals first? step it up claude we need a derivation certified in lean"

## The one postulate

`Postulate c G rho a0 := horizonDistance c a0 = 2 * vacuumLength c G rho`, i.e. c^2 / a0 = 2 c / sqrt(G rho).
It is a hypothesis of the theorems, never an `axiom`. Everything else is a definition, special relativity
checked in Lean, or Einstein's vacuum relation stated as the labelled hypothesis `EINSTEIN`.

## Statement | checked in Lean from what | still assumed

| statement | checked in Lean from what | still assumed |
|---|---|---|
| worldline x^2 - c^2 t^2 = (c^2/a)^2 (`worldline_hyperbola`) | definitions t = (c/a) sinh, x = (c^2/a) cosh; cosh^2 - sinh^2 = 1 | nothing |
| x - c t = (c^2/a) exp(-a tau/c) > 0 (`worldline_null_coordinate`, `worldline_never_reaches_null_line`) | cosh - sinh = exp(-u) | nothing |
| light from any event with x0 <= c t0 never meets the worldline (`light_signal_null_coordinate`, `horizon_light_never_arrives`) | the two lines above | nothing |
| horizon point (0,0) at distance c^2/a from the observer at tau = 0 (`horizon_distance_at_rest`, `horizonDistance_is_sr`) | sinh 0 = 0, cosh 0 = 1 | nothing |
| four-velocity unit-normalised; proper acceleration a (`tW_deriv`, `xW_deriv`, `tW_deriv2`, `xW_deriv2`, `four_velocity_normalised`, `proper_acceleration_is_a`) | Mathlib derivatives of sinh, cosh (HasDerivAt) | nothing (the optional part of item 1 is checked, not a remark) |
| gamma = 1 + alpha (x - x(0)) / c^2; at alpha = c^2/(2L) over L: gamma = 3/2, v^2 = (5/9) c^2 (`gamma_from_distance`, `sr_figure`) | the worldline above, v = c tanh(alpha tau / c) | nothing |
| v/c = sqrt(5)/3 in (0.7453, 0.7454) (`sr_speed_value`) | sqrt bounds | nothing |
| L = c / sqrt(G rho) is the unique positive solution of G rho L^2 = c^2 (`vacuumLength_unique`) | algebra | nothing |
| kappa = 1/2 (`postulate_gives_half`) | definitions | **the postulate** |
| Lambda = 32 pi a0^2 / c^4 (`postulate_gives_32pi`) | definitions | **the postulate** and **EINSTEIN** |
| postulate <-> kappa = 1/2 (`postulate_iff_half`, c, G, rho, a0 > 0) | definitions | nothing: this is why the one half stays FITTED |
| horizon at n vacuum lengths <-> kappa = 1/n (`factor_generalised`; n = 1 gives 1, `factor_one_gives_one`) | definitions | the choice n (n = 2 is chosen) |
| with 4 pi G in the vacuum length the same postulate gives kappa = sqrt(pi) != 1/2 (`full_sky_gives_other`) | definitions, pi > 3 | the postulate in that form |

Value check of the full-sky line: c^2 / a0 = 2 c / sqrt(4 pi G rho) gives a0 = c sqrt(4 pi G rho) / 2 =
sqrt(pi) c sqrt(G rho), so kappa = sqrt(pi) = 1.7725.

## What Lean relied on

`#print axioms` for all 19 listed theorems, including the three main ones, prints only
`[propext, Classical.choice, Quot.sound]` (see `compile.txt`; exit code 0). No `sorry`, `axiom`, `admit`
or `native_decide`.

## Mutation test

`KLN1_MUTATE.lean` is `KLN1.lean` copied into namespace `KLN1M` with three planted errors and the
original proof scripts: (M1) horizon at L instead of 2 L still claiming kappa = 1/2; (M2) 16 pi in place of
32 pi; (M3) x - c t <= 0 on the worldline. It fails to compile (exit 1) with exactly three errors, one at each planted claim and none elsewhere (`compile_MUTATE.txt`).

## Files

- `KLN1.lean`, `compile.txt` (exit 0)
- `KLN1_MUTATE.lean`, `compile_MUTATE.txt` (exit 1, three errors)
- `RESULT.md`

Compile: `cd fable_independent_2026/lean_2026 && lake env lean ../../closure_2026_12_06/KLN1_kappa_chain_in_lean_one_postulate/KLN1.lean`

Relation to earlier files: `closure_2026_12_03/KFP1_kappa_half_formula_chain/KappaHalf.lean` (T6, and K3 on
hyperbolic motion stated through gamma only) and `closure_2026_12_06/EQN1_one_postulate_and_the_32pi_DRAFT/EQN1.lean`
(DOI 10.5281/zenodo.24900125) carry the horizon at c^2 / a inside the postulate. KLN1 moves that statement
out of the assumption and into checked special relativity; the postulate that remains is the factor 2,
which is kappa = 1/2 restated.

This lane adopts nothing and changes no gate word. kappa = 1/2 and 5.41 FITTED. Footings never pooled.
Rule 6 and P9 stay ADOPTED.
