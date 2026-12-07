# MAS1 RESULT: how much extra acceleration can any arrangement of ordinary mass make under the unscreened law?

- Criteria: `MAS1_CRITERIA.md`, committed alone first (753e740f8a). D1: `MAS1_D1.md`, committed alone after the frozen
  run and before any D1 number (c7527fbd1c). POST RESULT, not blind.
- Law: QUMOND with nu(y) = 1/2 + sqrt(1/4 + 1/y), **no screen** (rule 6, the Cassini screen and the khronon stiffening
  off). The adopted, screened theory gives **zero** inside ~6,000 AU of the Sun (CQ1) and below parsec scales
  (PAPER51), so none of this applies on Earth or in the Solar System.
- kappa = 1/2 FITTED. Footings never pooled. **Adopts nothing.**

## Verdict

**Frozen words: GRADER FAILED on every case, both footings** (`run_mas1.txt`). K1 0.114 vs 0.02; grid ladder K3 0.034 to
0.119 and box ladder K4 0.042 to 0.115 vs 0.03. The frozen A_max (1.737 to 1.793 a0) are information only.

**Words via D1 (engine v2, POST RESULT; `run_mas1_d1.txt`): CAPPED AT ORDER a0 on every graded case.**

| case | footing | A_max (a0) | m/s^2 | arrangement | D1b grid (96/128/160) | D1c box |
|---|---|---|---|---|---|---|
| E0 isolated | canonical | **1.775** | 1.66e-10 | 6 point masses, s 2.1e3 | 1.710 / 1.759 / 1.775, 0.016 PASS | 0.003 PASS |
| E0 isolated | alt | **1.775** | 2.01e-10 | same (identical in a0 units; K5 1.4e-14) | same | same |
| E1, g_e 2.32e-10 | canonical | **1.733** | 1.62e-10 | 8 point masses, s 1.1e4 | 1.644 / 1.733 / 1.717, 0.016 PASS | 0.012 PASS |
| E1, g_e 2.32e-10 | alt | **1.841** | 2.08e-10 | 8 point masses, s 3.1e3 | 1.728 / 1.821 / 1.841, 0.020 PASS | 0.008 PASS |

Information (g_e 1.9e-10, no word): canonical 1.832, alt 1.788; both miss the D1b grid line (0.126, 0.085).

**Plainly:** the extra pull's source never exceeds a0 at any point (proved: |F|/a0 = sqrt(y^2/4 + y) - y/2 < 1). Geometry
lifts the extra acceleration itself above that, but not far: the best arrangement found, in deep space or in the Galaxy's
field, is about 1.8 a0, about 2e-10 m/s^2. That is under the frozen CAPPED line of 2 a0 by about 10 %.

## Families (D1, E0, A in a0 at s = 0.01 / 0.1 / 1 / 10 / 100 / 1e3 / 1e4)

- point 0.54 / 0.88 / 0.99 / 1.00 / 1.00 / 1.00 / 1.00 (the bound; control)
- equal pair 0.45 / 0.85 / 1.09 / 1.21 / 1.24 / 1.25 / 1.25
- pair 10:1 0.53 / 0.88 / 1.12 / 1.35 / 1.40 / 1.40 / 1.41
- ring 0.15 / 0.41 / 0.90 / 1.28 / 1.38 / 1.41 / 1.42
- rod 0.21 / 0.54 / 0.99 / 1.23 / 1.31 / 1.34 / 1.35
- disc 0.12 / 0.34 / 0.75 / 1.06 / 1.14 / 1.15 / 1.15
- shell 0.09 / 0.26 / 0.66 / 1.15 / 1.35 / 1.33 / 1.15

Every family saturates at high s: once the field is strong everywhere, F -> a0 times the field's direction, and A
depends on geometry only. The free search beats every family by about 0.35 a0. In the external field a lone mass reaches
1.30 (the background term F(g_e) adds), and the families 1.26 to 1.56.

## Controls and checks

| check | frozen | D1 |
|---|---|---|
| K1 off-centre mass | 0.11362 FAIL | D1a ladder L 4 / 6 / 8: 0.114 / 0.087 / 0.076; diagnosis (pure 1/r tail) **NOT CONFIRMED** (ratio 0.67 vs line 0.6): part of the miss is near-mass resolution, which v2 removes |
| K2 Kuzmin disc | 0.0258 PASS | 0.0258 PASS |
| K3 / D1b grid ladder | FAIL all cases | PASS on the four graded cases (0.016 to 0.020) |
| K4 / D1c box ladder | FAIL all E1 | PASS all cases (0.003 to 0.012) |
| K5 footing (SI) | 3.0e-14 PASS | 1.4e-14 PASS |
| bound check | printed "monotone: False" (float cancellation near y = 1e8) | D1e stable form: max 0.99999999, strictly rising, PASS |
| MUTATE (nu with 2/y) | K1 1.150, K2 0.972: FAIL as required, exit 1 | |
| Lean | `MAS1.lean` exit 0, `MAS1_MUTATE.lean` exit 1 | |

## Not covered (as frozen)
The screened theory (zero in the Solar System by construction); time dependence; relativistic effects; tidal (gradient)
anomalies; and structure spanning many decades of scale, where the extra field could grow slowly (about as the log of
the range). The last is the queued follow-up lane (N up to 32 masses, nested arrangements over 3 to 4 decades).

## Dated note, 2026-12-07 (from MAS2, POST RESULT; nothing above edited)
MAS2's diagnosis showed that a grid maximum is a lower bound for these sups. Near a member, where the field is strong,
the extra field is that member's own radial a0 term (a pure gradient) plus a smooth vector C, so the local sup, a0 + |C|,
is approached along a ray that a grid samples only where a point happens to lie near it. For E0's best configuration the
converged quadrature sup is **1.848 a0** (inner-cutoff ladder 1.8484 / 1.8480 / 1.8479, inside member 0's core) against
the grid's 1.775. MAS1's word CAPPED (<= 2) stands for its own cases. The open case named above (structure across
scales) is answered in `../MAS2_many_masses_and_nested_scales/RESULT.md`: nested arrangements grow by about 0.3 to
0.5 a0 per level and pass 2 a0.
