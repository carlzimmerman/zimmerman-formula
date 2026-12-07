PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.

# PA10 result: the DS grader repair did not pass its trust checks

Criteria `CRITERIA.md` (d2c0f962df, committed alone first). TRUST stage 01aef66947 (mocks only); Z stage and this file
in the result commit. `pa10.py` -> `pa10_A.out` / `pa10_A.json`, `cache/`, `twin_*.json`. Lean `PA10.lean` exit 0,
`PA10_MUTATE.lean` exit 1. One process.

## Word (both footings; halo rows use no a0): NOT EVALUABLE (grader not trusted)

The DS grader was not trusted, so no word is read from any DS row. The Monte Carlo stage was not run because it could
not give a word. Half B stays unread.

| trust check | result |
|---|---|
| T1 zero cross section returns D | PASS (difference 0.0, none and AC) |
| T2 >= 99 % of (galaxy, Upsilon) matchings solved, per row | FAIL in every row: solved 18.0 % to 86.2 % (AC rows 18-39 %, none rows 53-86 %); 34 to 87 of 89 galaxies need the fallback |
| T3 mock recovery within +- 0.03 | PASS: 0.121 vs 0.106 injected-realised (0.10), 0.206 vs 0.192 (0.20), 0.277 vs 0.280 (0.30); combined bootstrap errors 0.012, 0.027, 0.026 |
| T4 planted pass (DS curves + eV noise) | PASS: 0.0189, U 0.50 |
| T5 planted fail (halo masses +0.5 dex) | FAIL: still reads 0.0521, U 0.74, PASSES |
| T6 mutation twins (>= 5 % move) | cross section x 10: 0.0964 against 0.0967 (0.3 %), does NOT bite; c +0.3 dex: 0.1496 (55 %) bites; abundance +0.3 dex: 0.1329 (37 %) bites |

## What the repair was, and what happened

- **Mock fault (fixed).** PA8's mock returned 0.290 for 0.232 because measurement noise adds in quadrature to the
  spread of per-galaxy fits. With noise switched off the fit gives back 0.2325, so the compiler itself reproduces its
  inputs. Inverse-variance weights plus error deconvolution, with a 0.15 dex cut on per-galaxy errors, passes at all
  three scatters. The cut was chosen after seeing the 0.20 dex diagnostic.
- **Solver (not fixed).** The Newton step was replaced by a 16 x 24 bracketing table and a polish that includes
  r1(sigma0). On real galaxies at all 91 Upsilon values it finds the cored solution less often than PA8's Newton did.
  Either the table is too coarse, or the 0.5 limit on how far the polish may move ln rho0 is too strict, or no matching
  exists. These were not separated. Where nothing is found the D halo is used, so the zero-scatter rows sit near D and
  the cross-section twin cannot bite.
- **T5 is a fault of the gate, not of DS.** Each galaxy's Upsilon is chosen freely from 0.30 to 1.20. Curves built with
  halos 0.5 dex too heavy still reach 0.052 because U moves up to 0.74. At this size of shift the gate cannot tell a
  wrong halo mass from a right one, for any halo class (D in PA7 included).

## Information only (no word; most cases on the D fallback)

The table gives zero-scatter rms and U_median against the 0.0660 line. Form B on the same galaxies reads 0.050746 / U 0.57
(canonical) and 0.051658 / U 0.52 (alt).

| row | none | AC |
|---|---|---|
| DS1 M-DM | 0.1112 / 0.42 | 0.1136 / 0.30 |
| DS1 M-Du | 0.0953 / 0.57 | 0.0904 / 0.33 |
| DS1 B-DM | 0.1179 / 0.40 | 0.1192 / 0.30 |
| DS1 B-Du | 0.1010 / 0.55 | 0.0939 / 0.35 |
| DS2 M-DM | 0.1120 / 0.42 | 0.1149 / 0.30 |
| DS2 M-Du | 0.0967 / 0.57 | 0.0911 / 0.32 |
| DS2 B-DM | 0.1184 / 0.40 | 0.1202 / 0.30 |
| DS2 B-Du | 0.1022 / 0.55 | 0.0947 / 0.33 |

On the g_b < 0.1 a0 subset the rows read 0.132 to 0.190. The six Siljeg+2024 dwarfs were skipped: their table has no
mass profile, so they would need new choices.

## The miss, read both ways at equal strength

- **Dark-medium reading.** No DS number here or in PA8 comes under 0.0660 by any path, with fallback or with galaxies
  removed. The best is 0.0857, and it is NOT TRUSTED.
- **Data / grader reading.** The grader is not trusted on three counts:
  - the Jeans matching has no robust solver for baryon-dominated discs;
  - the gate absorbs a 0.5 dex halo-mass error through the free per-galaxy Upsilon;
  - the cross-section twin does not bite.

  Until those are fixed, these numbers measure the compiler as much as the dark medium.

## Owner's condition

The owner's condition (2026-12-06) is that the medium be unlike baryonic matter. DS meets it if its scattering
mediator is not a standard-model field and it is no mirror copy of ordinary matter. That is a stated property of the
class, as in PA7.

## Open

Before DS can carry a SPARC word it needs:
- a solver that separates "no matching exists" from "missed";
- a gate check of halo mass that does not depend on the free Upsilon, for example a fixed Upsilon of 0.5 beside it.

## Note by the coordinating session (post result; no number or word changed)

A re-run from the cached stages wrote a `pa10_A.out` without the 16 row lines and a `pa10_A.json` with one more
banner line, because the rows were printed only when the Z stage was computed. Fixed forward in `pa10.py`: the rows
are printed from the stage's stored values and the cache's banner key is dropped on load. `pa10_A.out` is
byte-identical to the result commit; `pa10_A.json` loses one nested banner line (the top-level banner stays).
Two cached re-runs give identical files.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
