# SELFGRAV_LEAN — the self-gravity screen: conditional arithmetic and separation

2026-12-09, WAVE6 Lane 2. Folder: `deepseek_push/AGENTS_2026_12_09_WAVE6/SELFGRAV_LEAN/`.
Project: `fable_independent_2026/lean_2026`, Mathlib v4.34.0-rc2, `lake env lean`.
**Information only. Adopts nothing. Changes no gate word.** G2 and G10c read as they read
on the record; the words in this file are the *screen's* words, not the gates'.

## Files and results

| file | what it is | exit |
|---|---|---|
| `SELFGRAV_SCREEN.lean` | the certificate, 42 theorems, zero `sorry` | **0** |
| `SELFGRAV_SCREEN.lean.out` | its compile log (0 errors, 0 warnings, 0 `sorryAx`) | — |
| `SELFGRAV_SCREEN_MUTATE.lean` | `q*` flipped `1/2 -> 1/20` | **1** (required) |
| `SELFGRAV_SCREEN_MUTATE.lean.out` | its log: fails at the 105's top edge | — |
| `SELFGRAV_SCREEN_MUTATE_N1.lean` | slope flipped `8 -> 1` (the brief's own `n`) | **1** (required) |
| `SELFGRAV_SCREEN_MUTATE_N1.lean.out` | its log: fails at the same edge | — |

Compile (from `fable_independent_2026/lean_2026`):

```
lake env lean ../../deepseek_push/AGENTS_2026_12_09_WAVE6/SELFGRAV_LEAN/SELFGRAV_SCREEN.lean
```

Axiom audit: all 42 theorems are audited (43 `#print axioms` lines at the foot, one name
repeated); every one reads `[propext, Classical.choice, Quot.sound]`. No `sorryAx`
anywhere, no `axiom` declaration, no `native_decide`.

## What is certified

The screen is `q = g_self/g_ext`, `S_disp(q) = 1/(1 + (q/q*)^n)`, and its boost
orientation `S_boost(q) = 1 - S_disp(q) = q^n/(q^n + q*^n)` (identity proved). Proved:

1. **Monotonicity.** `S_boost` is nondecreasing in `q` on `q > 0`; `S_disp` is
   nonincreasing. Hence one endpoint value covers a whole band.
2. **The wide binary's q-band** from its two stated fields alone:
   `g_self = 2.22e-11`, `g_ext in [1.78e-10, 2.2e-10]` ⟹ `q_WB in [1/10, 1/8]`
   (0.1009–0.1247), i.e. the brief's stated 0.10–0.125 is what its own g's give.
3. **The conditional theorem** (`screen_words_of_endpoints`): GIVEN one `(q*, n)` with
   `S_boost(q*, 3/10, n) <= 0.02` and `S_boost(q*, 1, n) >= 0.98`, and GIVEN the four
   bands, then `S(WB) <= 0.02`, `S(105 outer) <= 0.02`, `S(SPARC inner) >= 0.98`,
   `S(dwarf inner) >= 0.98`, with strict separation `S(WB) < S(SPARC)` and
   `S(105) < S(SPARC)`.
4. **The four words**, on the bands: WB Newtonian, 105 outer Newtonian, SPARC inner
   boosted, dwarf inner boosted (`the_four_words`), and the WB word from its fields
   (`WB_from_fields`).
5. **Non-vacuity**: the four bands are simultaneously inhabited (1/9, 1/5, 2, 15) and at
   those values the four words come out as required.

## Two defects in the literal brief, both proved, not assumed

**(1) The displayed form has the wrong orientation.** `S(q) = 1/(1 + (q/q*)^n)` is
*decreasing* in `q`. At the brief's own `q* = 1/2, n = 1` it gives the wide binary
`S = 4/5` (a BOOSTED reading) and any `q >= 1` at most `1/3` (a NEWTONIAN reading):
`disp_reverses_words`, `disp_WB_exceeds_newtonian`. The brief's words require the
opposite orientation, which is `S_boost = 1 - S_disp`; that is what the certificate uses,
and the identity is proved (`Sboost_eq_one_sub_Sdisp`).

**(2) `n = 1` cannot separate, at any `q*`.** In the corrected orientation
`S_boost(q*, q, 1) = q/(q+q*)`, so `S(3/10) <= 0.02` forces `q* >= 14.7`, and then
`S(1) <= 10/157 = 0.064 < 0.98` (`n1_no_separation`, `n1_impossible`). The brief's
"(q*, n) = (0.5, 1)" is dead on its own q-windows before any data are touched.

## The (q*, n) used

`q* = 1/2` is the brief's value. `n = 8` is **derived, not fitted**: `seven_insufficient`
proves every `n <= 7` fails at the 105's top edge (`q = 3/10` reads `2187/80312 = 0.0272`
at `n = 7`) and `S_3_10_le` proves `n = 8` clears it, so 8 is the smallest integer slope
at `q* = 1/2` for which the brief's own q-windows separate. Values at `(1/2, 8)`:

| system | q | S_boost | word |
|---|---|---|---|
| WB (top edge) | 1/8 | 1/65537 = 1.53e-5 | Newtonian |
| 105 outer (top edge) | 3/10 | 6561/397186 = 0.01652 | Newtonian |
| SPARC inner (floor) | 1 | 256/257 = 0.99611 | boosted |
| dwarf inner (floor) | 10 | 25600000000/25600000001 | boosted |

Separation gap `S(1) - S(3/10) >= 0.96` (proved; the actual value is 0.9796).

## What is NOT certified

- **The physical screen.** The theorem is conditional on the q-values: it certifies the
  arithmetic and the separation, not that galaxies have these q's.
- **The q-values themselves.** The WB band is derived from the brief's two stated fields.
  The 105 (0.1–0.3), SPARC inner (1–15) and dwarf inner (10–20) bands are the brief's
  stated ranges carried as hypotheses. Lane 1 (SELFGRAV) had written no row-by-row
  q-values when this file was made; nothing here replaces it. The q-measurement error
  (`R_out`, `M_b`, `g_ext`) is not modelled: it is Lane 1's first kill, not this lane's.
- **Any fit.** `q* = 1/2` is the brief's; `n = 8` is the minimal separating integer, not a
  best fit. No data were read, no network used, no number fabricated.
