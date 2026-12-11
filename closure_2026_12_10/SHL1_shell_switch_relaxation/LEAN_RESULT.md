# SHL1 Lean result (criteria FROZEN_CRITERIA.md section 2, T1-T4)

Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

## Word

**SHELL LAW PROVED.** `SHL1.lean` (namespace `SHL1`) builds with exit 0; every theorem depends only on propext,
Classical.choice, Quot.sound (sorryAx count 0, no extra axiom, no `sorry`, no `native_decide`, 0 errors / warnings
in the build log). All four MUTATE twins fail to compile (exit 1) on the planted claim. See `shl1_axioms.out`,
`shl1_mutate.out`.

## Declarations

Hypotheses common to T1-T3: a0 > 0, G > 0, r > 0, u = G (q - M_c) / (a0 r^2) (given as an equation `hu`), 0 <= u < 1.

| Declaration | Statement |
|---|---|
| `law_of_held` (T1) | g = a0 u / (1 - u) implies g - a0 u = g^2 / (a0 + g) and a0 u = a0 g / (a0 + g) |
| `shell_accel` (T2) | a0 u / (1 - u) - G (M_b + q) / r^2 = a0 u^2 / (1 - u) - G (M_b + M_c) / r^2 |
| `rest_iff_law` (T3) | with M_b + q >= 0 and g = G (M_b + q) / r^2: T2's left side = 0 iff g^2 / (a0 + g) = G (M_b + M_c) / r^2 |
| `cst` (def) | c = G q / a0 |
| `acc` (def) | acc(r) = a0 c^2 / (r^2 (r^2 - c)) - G M_b / r^2, the frozen formula written out |
| `stiff_link` | at M_c = 0, u = G (q - 0) / (a0 r^2), r^2 > c: a0 u^2 / (1 - u) - G (M_b + 0) / r^2 = acc(r) (acc is T2's acceleration) |
| `acc_eq` (helper) | on r > 0, r^2 > c, M_b > 0: acc(r) = G M_b (c (1 + q / M_b) - r^2) / (r^2 (r^2 - c)) |
| `stiff_rest_radius` (T4a) | M_b > 0, q > 0, r > 0, r^2 > c: acc(r) = 0 iff r^2 = c (1 + q / M_b) |
| `stiff_restoring` (T4b) | same domain: r^2 < c (1 + q / M_b) implies acc(r) > 0; r^2 > c (1 + q / M_b) implies acc(r) < 0 |
| `stiff_frequency` (T4c) | r_e > 0, r_e^2 = c (1 + q / M_b), g_N = G M_b / r_e^2, g = G (M_b + q) / r_e^2: `HasDerivAt acc (-(2 g_N / r_e)(1 + g / a0)) r_e`, and that number is < 0 |

## Departures

- None in content. Every frozen statement is proved as written; no frozen statement needed an extra hypothesis
  beyond the frozen domain (a0, G, r > 0, 0 <= u < 1; M_b + q >= 0 for T3; M_b, q > 0 and r^2 > c for T4).
- Form only: u and g enter as defining equations (`hu`, `hgdef`, `hgN`, `hg`) rather than local definitions; the
  stiff limit M_c = 0 is written literally (`q - 0`, `M_b + 0`) in `stiff_link`; T4(c) takes r_e^2 = c (1 + q / M_b)
  and r_e > 0 (r_e^2 > c then follows and is proved inside).
- Hypotheses carried for the frozen domain but not used by the proof are named with a leading underscore:
  0 <= u in `law_of_held` and `shell_accel`, q > 0 in `stiff_rest_radius` and `stiff_restoring`.
- One helper lemma added (`acc_eq`), one link lemma added (`stiff_link`), as requested so `acc` is not free-standing.

## Twins (mutate/, each imports SHL1 and reuses the true proof's tactics on the planted statement)

| Twin | Planted claim | Exit | First error |
|---|---|---|---|
| M1 | T1 with g^2 / (a0 - g) (given a0 - g != 0) | 1 | unsolved goals after field_simp; ring (residual u^2 - 2 u^3 = u^2) |
| M2 | T3 with source G M_b / r^2, M_c != 0 | 1 | unsolved goals in the g - a0 u step (residual M_b + M_c = M_b) |
| M3 | T4(c) with g in place of g_N in the leading factor | 1 | unsolved goals in the derivative identity (field_simp; ring) |
| M4 | T4(b) with the two signs exchanged | 1 | linarith failed (sign of the numerator) |

No twin fails on an import or name error.

## Build

```
bash build_shl1.sh <temp dir>      # exit 0
```
which runs, from `fable_independent_2026/lean_2026`, with LEAN_NUM_THREADS=2:
```
LEAN_PATH=<tmp>:$(lake env printenv LEAN_PATH) $(lake env which lean) -R <lane> -o <tmp>/SHL1.olean <lane>/SHL1.lean
LEAN_PATH=<tmp>:$(lake env printenv LEAN_PATH) $(lake env which lean) -R <lane>/mutate <lane>/mutate/SHL1_MUTATE_M<i>.lean
```
Imports are specific Mathlib modules only (Deriv.Inv, Deriv.Pow, Deriv.Add and tactic modules); no ChainCert, no bare
Mathlib; lakefile.toml untouched; no `lake build`.

## Limits

This is shell algebra and one-variable calculus: the held-zone relation, the shell acceleration identity, the rest
condition and the stiff-limit restoring force and its derivative at the rest radius. It is not the spherical field
equations: the field solve, the lock, the time-dependent stiffness, shell crossing, energy flow and the approach to
the layout are not in Lean; the spherical dynamic form stays as the criteria state it (not in Lean). The derivative
in T4(c) is d acc / d r at the rest radius (the squared small-oscillation frequency is its negative); nothing here
grades a number of section 3 or a gate of section 4.
