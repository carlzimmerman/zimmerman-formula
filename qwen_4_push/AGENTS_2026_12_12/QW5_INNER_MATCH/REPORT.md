# QW5_INNER_MATCH · REPORT

Lane QW5_INNER_MATCH, qwen_4_push wave 2026-12-12. Frozen criteria: `FROZEN_CRITERIA.md`, commit `4ddab68c5b`
(committed alone, before any script, number or result JSON existed in this folder). Branch main; pathspec
commits only; footings never pooled: canonical a0 = 9.3603e-11 m/s^2, alt a0 = 1.1312e-10 m/s^2.

**Question (WAVE5_STATUS.md first open item; QW5_CARRIER_NONHELD REPORT §9.1).** The QW5_CARRIER_NONHELD
annulus member stands on `[0.12 x_ta, 3.5 x_ta]` with `C = 0` at both faces, and `0.12 x_ta` is a truncation
at the record's first lensing edge, not a dynamical boundary. The record's own origin cusp `Q = Mph(u) =
sqrt(1/4+u^2)-1/2` has `q2 = 1` and no regular carrier; every softened cusp `0 < q2 < 1` forces `c4 < 0`
(negative density near the origin); only `q2 <= 0` remains. Does a central charge profile with `q2 <= 0` exist
whose regular carrier joins the annulus member at a matching radius `u_m >= 0.12 x_ta` with `C`, `C'`
continuous, and does the FULL member `0 -> 3.5 x_ta` pass every frozen carrier test on each footing?

## 1 · Verdict

**INNER MATCHING PROVED (scope).** One FULL member `0 -> 3.5 x_ta` exists per cell (six cells, both footings
separate) and passes the frozen carrier tests C1-C9 on all six cells: the two-radius nondecreasing-carrier
test FIRST (PASS 6/6), positivity on the whole `(0, x_ta]` (PASS 6/6, worst `rho = +4.42e-07`), endpoints
(PASS 6/6), matched donors (PASS 6/6), the six W1 CENTRAL controls (PASS 6/6 per footing), and the
held-equation audit (non-held at 100% of nodes on every cell). The certificate's numeric premises hold; its
`z'(0) >= z(0) > 0` premise is NOT met, but `C(x_ta) >= q` so the record's own "immediate" branch applies and
the 99% retention bound is trivial (reported, not gated).

The member: the record's annulus member on `[0.20 x_ta, 3.5 x_ta]` joined at `u_m = 0.20 x_ta` (the record's
first shell outer edge) to a carrier-first degree-7 central pair on `[0, 0.20 x_ta]` whose derived central
charge profile has **`q2 = 0` exactly** (`c2 = c4 = 0`), `c3 = +0.0140 .. +0.0187`, positive carrier density
`rho(0+) = +3.34e-3 .. +4.45e-3`, and a monotone charge (`Q` rises from 0 to `Q_rec(u_m)`). The record's
fitted charge is preserved at every shell edge, so the six W1 CENTRAL rows are exactly the record's six
compensated scores (controls, not evidence).

**Scope (exactly as frozen).** One member per cell; the record's own annulus member on `[0.20 x_ta, 3.5 x_ta]`;
a central carrier-first pair on `[0, 0.20 x_ta]` with `q2 = 0` (the boundary of `q2 <= 0`); the record's fitted
charge preserved at every shell edge; matched donors; MKV1 stiffness; both footings separate; the six W1
CENTRAL rows as controls only. **The central charge profile is a DATA INPUT the record does not supply, not a
derived profile**, and the inner carrier is chosen carrier-first (the record's own CLOSURE/QW4 convention),
not fitted to data. Not claimed: any formation history, any time evolution, any global minimisation of
`F[C,Q]` on `[0, 3.5 x_ta]`, any gate word, any statement about `q2 < 0` central profiles outside the frozen
degree-7 family (see §7), and any statement at a stiffness below the benchmark. Nothing here is adopted.

## 2 · C0 · the derivation (sympy literal zeros; `QW5IM_DERIVE.out`)

From THEORY.md's three assumed local equations and `C_r = 4 pi r^2 rho/M`, every identity below is a literal
zero in `scripts/qw5im_derive.py` (sympy 1.13.1):

    (N1)  p = (Q-C)/u^2,  |p| < 1
    (N2)  a_c/a0 = p/(1-|p|) - T/u^2
    (N3)  rho = C_u/(4 pi u^2)
    (N4)  C_uu - 2 C_u/u = -eta^2 (Q-C)/(1-|p|) = -eta^2 u^2 p/(1-|p|)
    (N5)  (C_u/(eta^2 u^2))_u = -W'(p) = -p/(1-|p|)      [the F[C,Q] Euler equation]

**Carrier-first inversion (D3).** With `B = (2 C_u/u - C_uu)/eta^2`, (N4) reads `B = u^2 p/(1-|p|)`, so
`p = B/(u^2+|B|)` and `Q = C + u^2 p`; `|p| = |B|/(u^2+|B|) < 1` for every finite `B`. Substituting back
gives `C_uu - 2C_u/u + eta^2 B = 0` identically: **for any `C^2` carrier, `Q = C + u^2 B/(u^2+|B|)` is the
source for which `C` solves (N4) exactly.** This is the inverse of the split, not a fit.

**Origin classification (D4).** With `Q = q2u^2+q3u^3+q4u^4+...` and `C = c2u^2+c3u^3+c4u^4+c5u^5+...`:

| family | condition | consequence |
|---|---|---|
| A | `|p0| < 1`, `p0 = q2-c2` | order `u^0`: `-2c2 = 0` => `c2 = 0`; order `u^2`: `c4 = -eta^2 q2/(4(1-|q2|))` |
| B | `c2 > 0`, `p0 = +1` | the MOND-critical positive cusp; `q2 = 1+c2 > 1`; `rho(0) = c2/(2 pi) > 0` |
| C | `c2 < 0`, `p0 = -1` | `q2 = c2-1 < -1`; `rho(0) = c2/(2 pi) < 0` (excluded by positivity) |

In family A: `0 < q2 < 1` gives `c4 < 0` (negative density near the origin); `-1 < q2 < 0` gives `c4 > 0`;
`q2 = 0` gives `c4 = 0`; `q2 = 1` is the record cusp, `1-p = -(q4-c4)u^2+...`, the order-`u^0` balance
`0 = eta^2/(q4-c4)` has no finite root: **no `C^2` regular solution**. Hence **`q2 <= 0` AND `rho >= 0` near
the origin forces `c2 = 0` with `c4 >= 0`; since positivity also forces `c2 >= 0`, `c2 = 0` exactly.** The
frozen construction sits on the boundary `q2 = 0` (`c4 = 0`), with the carrier's central density carried by
`c3 > 0` and the central charge density rising from zero (`q2 = 0`, a "hole": `Q ~ q3 u^3`, `q3 = c3 -
10 c5/eta^2`).

**Matching (D6).** If `C`, `C_u` and `Q` are continuous at `u_m` and `|p(u_m)| < 1`, then `C_uu = 2C_u/u -
eta^2(Q-C)/(1-|p|)` is the same limit from both sides: `C` is `C^2` at the join. The construction enforces
this by fixing `Q(u_m) = Q_rec(u_m)`.

## 3 · The frozen construction (no fitted parameter)

Per cell: (i) re-solve the annulus member on `[0.12 x_ta, 3.5 x_ta]` (`C = 0` at both faces, `Q` the record's
fitted charge, `eta = mu r_M`, `mu = 198/Mpc`); (ii) on `[0, u_m]`, `u_m = 0.20 x_ta`, the degree-7 carrier
`C(s) = sum_{k=0..7} a_k s^k`, `s = u/u_m`, is fixed by the eight frozen conditions: `C(0) = C'(0) = C''(0) =
C''''(0) = 0` (i.e. `c2 = c4 = 0`), `C(u_m) = C_ann(u_m)`, `C'(u_m) = C'_ann(u_m)`, `Q(u_m) = Q_rec(u_m)`,
and `Q(0.12 x_ta) = Q_rec(0.12 x_ta)` (the last solved as the one scalar root in `a_7`, scan
`[-1e7, 1e7]` / 20001 points, Brent-refined, smallest `|a_7|`). The FULL member is `C_in + C_ann`,
`Q_in + Q_rec`, with `Q` continuous and `C`, `C'`, `C''` continuous at `u_m`. The record's charge at
`0.12 x_ta`, `0.20 x_ta` and above is unchanged.

## 4 · C1 · annulus control (machinery)

The annulus member re-solved here reproduces the stored QW5_CARRIER_NONHELD values **exactly**: canonical c
`C(0.8 x_ta) = 113.069458747` (stored 113.069458747, rel `0.0e+00`), `C(x_ta) = 118.899446481` (stored
118.899446481, rel `0.0e+00`), `C(3.5 x_ta) = -3.9e-18`; `Cmax = 118.924885`. All six cells PASS at rel
`0.0e+00`. Solver residual `1.0e-10` (tol `1e-6`); four meshes / initial guesses give `C(0.8x)` and `C(x)`
spread **`0.0e+00`**.

## 5 · C2-C7, C9, C10 · the FULL member, six cells, footings separate (`QW5IM_SOLVE.out`)

Annullus-member values are the exact spline evaluations; the composite dense-grid values used inside C4/C5
differ by <= 9.2e-9 (DEPARTURES D11). `D_X = dQ/X` is the member's charge increment vector over the record's
12 edges (C8b2 verifies it equals the record's to `<= 2.1e-14`).

| cell | eta | u_m | root a_7 | c3 | C(0.8x) | C(x) | ratio FIRST | Cmax (at x) | C(3.5x) | x_z/x | rho_min (0,x] | rho(0+) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| c\|canonical | 1.812092 | 22.424948 | -620.434364 | +0.018029 | 113.069459 | 118.899446 | 0.950967 | 118.924885 (1.006108) | -3.9e-18 | 1.006190 | +6.038e-07 | +4.304e-03 |
| m\|canonical | 1.812092 | 22.424948 | -635.116638 | +0.018652 | 113.123930 | 118.900061 | 0.951420 | 118.925065 (1.006025) | -6.7e-18 | 1.006108 | +5.967e-07 | +4.453e-03 |
| p\|canonical | 1.812092 | 22.424948 | -604.970020 | +0.017374 | 113.012086 | 118.898799 | 0.950490 | 118.924696 (1.006108) | -6.7e-18 | 1.006190 | +6.113e-07 | +4.148e-03 |
| c\|alt | 1.648373 | 24.654543 | -644.404149 | +0.014330 | 113.189555 | 118.933882 | 0.951701 | 118.958623 (1.006025) | +2.4e-18 | 1.006108 | +4.458e-07 | +3.421e-03 |
| m\|alt | 1.648373 | 24.654543 | -655.032150 | +0.014669 | 113.228985 | 118.934327 | 0.952029 | 118.958755 (1.005943) | +2.4e-18 | 1.006025 | +4.419e-07 | +3.502e-03 |
| p\|alt | 1.648373 | 24.654543 | -633.961507 | +0.013997 | 113.150814 | 118.933445 | 0.951379 | 118.958493 (1.006025) | +2.4e-18 | 1.006108 | +4.496e-07 | +3.341e-03 |

| cell | p min | p max | max\|p\| | rho(0+) | Q(u_m) | Q(0.12x) | D_X max dev | frac non-held | ac median | ac max | f(0.8x) | f(x) | f(3.5x) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| c\|canonical | -9.80e-05 | +1.49e-03 | 1.49e-03 | +4.304e-03 | 35.105378 | 14.380140 | 8.4e-15 | 1.0000 | 5.386e-02 | 8.458e-02 | 0.996673 | 0.999393 | 0.016153 |
| m\|canonical | -9.69e-05 | +1.54e-03 | 1.54e-03 | +4.453e-03 | 35.463171 | 14.825000 | 2.3e-15 | 1.0000 | 5.418e-02 | 8.702e-02 | 0.996675 | 0.999399 | 0.016153 |
| p\|canonical | -9.95e-05 | +1.43e-03 | 1.43e-03 | +4.148e-03 | 34.728526 | 13.911583 | 6.9e-15 | 1.0000 | 5.351e-02 | 8.202e-02 | 0.996671 | 0.999388 | 0.016153 |
| c\|alt | -7.97e-05 | +1.30e-03 | 1.30e-03 | +3.421e-03 | 35.695103 | 15.105182 | 6.2e-15 | 1.0000 | 4.501e-02 | 7.326e-02 | 0.996676 | 0.999402 | 0.016214 |
| m\|alt | -7.92e-05 | +1.33e-03 | 1.33e-03 | +3.502e-03 | 35.954096 | 15.427199 | 1.7e-15 | 1.0000 | 4.520e-02 | 7.471e-02 | 0.996678 | 0.999406 | 0.016214 |
| p\|alt | -8.03e-05 | +1.27e-03 | 1.27e-03 | +3.341e-03 | 35.440626 | 14.788781 | 2.1e-14 | 1.0000 | 4.481e-02 | 7.182e-02 | 0.996675 | 0.999398 | 0.016214 |

- **C2 origin class: PASS 6/6.** `q2_fit = -5.0e-7 .. -6.1e-7` (frozen threshold `|q2| <= 1e-6`; the exact
  construction gives `q2 = 0`), `c2 = 0`, `c4 = 0`, `rho(0+) = 3c3/(4 pi) > 0`, `|p(0+)| = |q2_fit| < 1e-9`.
- **C3 construction admissibility: PASS 6/6.** `C_u >= 0` on `[0, u_m]` (`C_u_min = +4.2e-14 .. +5.6e-14`,
  i.e. zero only at the origin), `max|p| <= 1.54e-3 < 1`, `Q_u >= 0` (monotone), matching residuals
  `|C(u_m)-C_ann|`, `|C'(u_m)-C'_ann|`, `|Q(u_m)-Q_rec|`, `|Q(0.12x)-Q_rec(0.12x)|` all `<= 1e-9`-scale.
  At the join `C''` from both sides agrees (`-1.139063061` canonical c) and the inner ODE residual is
  `<= 1.1e-14`.
- **C4 two-radius nondecreasing-carrier test FIRST: PASS 6/6.** `rho > 0` on `[0.8 x_ta, x_ta]` (min
  `+4.42e-07`) and `C(x_ta) >= C(0.8 x_ta)`; ratios `0.950490 .. 0.952029`, inside the held window
  `[64/125, 1]` printed as a DIAGNOSTIC only (the held monotonicity does not apply to the non-held class).
- **C5 positivity on `(0, x_ta]`: PASS 6/6.** Worst `rho = +4.419e-07` (alt m) on a 60 002-node composite
  grid (20 001 inner + 40 001 annulus, between knots included), floor `-1e-15 max|rho| = -4.3e-18`.
  **Full support `0 -> 3.5 x_ta`:** the only region where `rho < 0` is the record's matched debit
  `(x_z, 3.5 x_ta]`, with field minimum `-5.602515e-05` on both canonical cells and `-4.217348e-05` on both
  alt cells (the same numbers for all three variants because the debit is the same record table); a literal
  `rho >= 0` on `[0, 3.5 x_ta]` is incompatible with the record's own matched-donor convention - the
  annulus member itself carries that debit, and QW5_CARRIER_NONHELD A3/A5 read positivity exactly this way.
  No other negative-density region exists.
- **C6 endpoints: PASS 6/6.** `C(0) = 0` (|C| <= 1.9e-20), `C(3.5 x_ta) = 0` (|C| <= 6.7e-18), `max|p| < 1`.
- **C7 matched donors: PASS 6/6.** `|C(3.5 x_ta)| <= 6.7e-18`; the first zero `x_z` of `C_u` after the
  maximum is `1.0059-1.0062 x_ta >= x_ta`: the debit `rho < 0` is confined outside turnaround.
- **C9 held-equation audit: NON-HELD 6/6.** `|a_c|/a0 > 1e-6` at 100.0% of the nodes on `(0, x_ta]`;
  median `4.48e-2 .. 5.42e-2`, max `7.18e-2 .. 8.70e-2` on `[0.12 x_ta, x_ta]`. The origin divergence of
  `T/u^2` is reported as such (DEPARTURES D8). `f`: `0.99667` at `0.8 x_ta`, `0.99939-0.99941` at `x_ta`,
  `0.01615-0.01621` at the donor edge (the member is not "uniformly infalling").
- **C10 certificate premises (diagnostic): numeric premises PASS 6/6; `z'(0)` premise NOT MET.**
  `q = Q(0.96 x_ta) = 117.944402 .. 118.011656 <= 120`, `T(x_ta) = 119.972247 .. 120.005700 >= 119`,
  `T-1-q = 0.994044 .. 1.027846 <= 1.04`, `x_ta = 112.124742 .. 123.272717 >= 112`, `b = 203.18-203.20 >= 200`,
  `|p(x_ta)| = 4.7e-6 .. 5.8e-6 < 1`, `rho >= 0` on the final 4%, `C(x_ta) >= 0`. `z(0) = q-C(x_ta) =
  -0.944477 .. -0.922670`, `z'(0) = +8.7e-4 .. +9.9e-4`: the premise fails, but `C(x_ta) >= q` in every cell,
  so the record's "if `C(R) >= q` this is immediate" branch applies; the certificate's algebra gives
  `f = 0.999388 .. 0.999405`, equal to the measured `f` to `<= 3.1e-7`.

## 6 · C8 · the six W1 CENTRAL controls (`QW5IM_SCORE.out`, `QW5_INNER_MATCH_score.json`)

`astra_63_push/population.py` and `response.py` were run UNCHANGED into a scratch directory outside the
repository; nothing re-implements the surveys.

- **Machinery control PASS**: rebuilt base chi2 equals `variants.json` to relative `5.28e-15 .. 5.48e-15`
  (max group-z difference `6.13e-14`); the `shells.json` table at m = 0.9 and 1.0 reproduces the committed
  polynomial chi2 to relative `0.00e+00 .. 2.49e-15`.
- **The member's charge is the record's charge at the shell edges: PASS.** `Q(0.12 x_ta)` and
  `Q(0.20 x_ta)` equal `Q_rec` to `<= 1e-9`; the member's `dQ/X` increments over the record's 12 edges equal
  the record's compensated table to `max|dev| = 8.4e-15 .. 2.1e-14` (six cells). The construction's
  `Q(0.12 x_ta)` condition is what makes this exact.
- **Member gate PASS 6/6 per footing**: the six rows reproduce ONE_SHOT.md and PASS.

| row | chi2 | ONE_SHOT | p | max\|z\| | verdict |
|---|---|---|---|---|---|
| c\|canonical | 70.5911 | 70.591 | 1.853e-02 | 1.6747 | PASS |
| c\|alt | 68.4094 | 68.409 | 2.803e-02 | 0.6552 | PASS |
| m\|canonical | 72.3518 | 72.352 | 1.310e-02 | 1.0509 | PASS |
| m\|alt | 71.8533 | 71.853 | 1.447e-02 | 0.5934 | PASS |
| p\|canonical | 72.9159 | 72.916 | 1.169e-02 | 1.8779 | PASS |
| p\|alt | 68.4512 | 68.451 | 2.781e-02 | 0.7209 | PASS |

These are **controls**, not evidence: in the non-held family the forward law is `T = 1 + Q`, so the apparent
mass IS the input charge, and the member's charge by mass row IS the record's table (verified above).
- **Diagnostic, NOT the prediction**: the uniform projection (one mass row applied to every body, the
  QW5_CARRIER_DYN D5 / QW5_CARRIER_NONHELD D4 convention) gives `chi2 162.31-170.41`, `max|z| 6.11-6.89`
  (FAIL), reproducing the previous lane's numbers exactly.

## 7 · The `q2 <= 0` class scan (frozen degree-7 family, `u_m = 0.20 x_ta`)

Same construction, target `q2` on the grid `{0, -1e-3, -5e-3, -1e-2, -5e-2, -1e-1, -2e-1, -5e-1}`, `c4 =
-eta^2 q2/(4(1-|q2|))`, the same eight conditions and root rule. Every target has a root (brackets 1).

| target | `c3` | `rho(0+)` | `C_u_min` | `Q_min` | C2 | C3 | firing gate |
|---|---|---|---|---|---|---|---|
| 0 | +0.0140 .. +0.0187 | +3.34e-3 .. +4.45e-3 | +4.2e-14 .. +5.6e-14 | >= 0 | PASS | PASS | none (the canonical member) |
| -1e-3 | +0.0104 .. +0.0147 | +2.48e-3 .. +3.51e-3 | +3.1e-14 .. +4.4e-14 | -6.2e-7 .. -1.2e-6 | PASS | **FAIL** | the frozen `Q_u >= 0` charge-sign clause only |
| -5e-3 | -0.0012 .. -0.0041 | -2.9e-4 .. -9.8e-4 | -2.9e-5 .. -1.75e-3 | -1.56e-3 .. -6.50e-3 | FAIL | FAIL | carrier positivity at the origin (`c3 < 0`) |
| -1e-2 | -0.0213 .. -0.0226 | -5.09e-3 .. -5.39e-3 | -5.37e-2 .. -9.65e-2 | -0.120 .. -0.260 | FAIL | FAIL | carrier positivity at the origin |
| -5e-2 | -0.175 .. -0.191 | -4.17e-2 .. -4.55e-2 | -1.82 .. -2.13 | -7.33 .. -9.68 | FAIL | FAIL | carrier positivity at the origin |
| -1e-1 | -0.385 .. -0.422 | -9.19e-2 .. -1.008e-1 | -4.60 .. -5.19 | -20.13 .. -25.35 | FAIL | FAIL | carrier positivity at the origin |
| -2e-1 | -0.885 .. -0.972 | -0.211 .. -0.232 | -11.26 .. -12.53 | -51.45 .. -63.32 | FAIL | FAIL | carrier positivity at the origin |
| -5e-1 | -3.584 .. -3.939 | -0.855 .. -0.940 | -47.34 .. -52.21 | -221.5 .. -268.9 | FAIL | FAIL | carrier positivity at the origin |

**Scoped finding.** Within the frozen degree-7 carrier-first family at `u_m = 0.20 x_ta`, **the only
admissible target is `q2 = 0`.** The `q2 = -1e-3` target is excluded ONLY by the frozen charge-density-sign
clause (`Q` dips by `6.2e-7 .. 1.2e-6` absolute while its carrier positivity passes); targets
`q2 <= -5e-3` fail carrier positivity genuinely (`c3 < 0`, `rho(0+) < 0`, `C_u < 0`). **No general no-go for
all `q2 < 0` central profiles is claimed** (DEPARTURES D4); a broader family with a negative-density core
is a named open step.

## 8 · C11 twins/controls (`QW5IM_TWINS.out`)

Twins **4/4 FAILED AS REQUIRED**; controls **3/3 PASS**. Each twin attacks one frozen gate and the gate
fires on content:

| twin | mutation | measured | firing gate |
|---|---|---|---|
| T1_q2_softened | target `q2 = +0.5` (`c4 = -0.820919`) | `c3 = +3.974`, `rho_min = -3.19e-2` | C3/C5 positivity: the softened cusp drives `rho` negative inside the core; the C2 q2-fit also fails |
| T2_join_at_012 | join at `u_m = 0.12 x_ta` (`C=0`, `C'=27.520213`) | inward extension `C_min = -1.963`, `\|p\|=1` at `0.1085 x_ta` | C3/C6: no member with `\|p\|<1` completes below that radius; the C^1 join contradicts `C(0)=0`, `C_u>=0` |
| T3_record_cusp | `q2 = 1` exactly | `c4` formula divides by `1-\|q2\|=0`; RHS `-5.403033` vs LHS `0` at `u0=1e-4` | C2: no `C^2` regular solution (the order-`u^0` balance has no root) |
| T4_c2_positive | `c2 = +0.05` (family B) | `q2_fit = +1.245884` | C2: the `q2 <= 0` target gate |

Controls: C1 canonical gates PASS (`q2_fit = -5.9e-7`, `C_u_min = +5.4e-14`, `max|p| = 1.49e-3`); C2 annulus
reproduction PASS (`rel = 0.0e+00`); C3 inversion identity PASS (literal zeros on both `|B|` branches).

## 9 · Compute, files, hypotheses

Run: `scripts/qw5im_derive.py` (sympy, 1.1 s); `scripts/qw5im_solve.py` **75.6 s wall, peak RSS 597.3 MB**
(six annulus BVP solves + six eight-target scans + four robustness runs); `scripts/qw5im_score.py` 39.2 s
(includes the fresh `population.py`+`response.py` rebuild); `scripts/qw5im_twins.py` 12.1 s. numpy 1.26.4,
scipy 1.14.1, sympy 1.13.1, Python 3.13.9. No network. Scratch (`_scratch/`, the outside-repo score
directory) is NOT committed.

Files: `FROZEN_CRITERIA.md`, `REPORT.md`, `DEPARTURES.md`, `SOURCES.md`, `scripts/qw5im_derive.py`,
`scripts/qw5im_solve.py`, `scripts/qw5im_score.py`, `scripts/qw5im_twins.py`, `scripts/qw5im_common.py`,
`QW5IM_DERIVE.out`, `QW5IM_SOLVE.out`, `QW5IM_SCORE.out`, `QW5IM_TWINS.out`, `QW5_INNER_MATCH_results.json`,
`QW5_INNER_MATCH_score.json`, `twins/T1..T4`, `twins/controls/C1..C3`.

Hypotheses actually used: THEORY.md's local non-held system and the `F[C,Q]` split (`fbb4b0d5be`); the
point-baryon split and the six stored `static` records at log10 M_b = 10.75, z = 0.3
(`compensated_results.json`, `74fbabafbb`); the record's compensated shell table and matched-donor
convention (`compensated.json`, `certify.py` `static`, `ONE_SHOT.md`, `74fbabafbb`); the MKV1 conditional
benchmark `mu = 198/Mpc`; the committed RGK1 node machinery (`2b49fa87e9`); the frozen projection machinery,
run unchanged. Both footings reported separately everywhere; nothing pooled.

## 10 · Open steps (named for the next wave)

1. **The `q2 < 0` inner family beyond the frozen degree-7 construction.** `q2 = -1e-3` already passes
   carrier positivity with `c3 > 0` and fails only the sign clause on the charge density (`Q` dips by
   `~1e-6`); a family with an explicitly negative-density core (the record's own debit convention allows
   negative density) is not excluded here. Whether such a member can also preserve the record's shell totals
   (hence the six W1 controls) is the exact next step.
2. **A record-supplied central charge profile.** The record supplies no charge below `0.12 x_ta`; the
   `q2 = 0` profile here is derived from the chosen carrier. A data input with an independent
   `Q_in` (e.g. from a core profile of the adopted layout) would remove the carrier-first choice.
3. **Global stationarity on `[0, 3.5 x_ta]`.** The member solves the local system on each piece and is
   stationary under variations vanishing at the origin and `3.5 x_ta`, but it is NOT claimed as the global
   minimiser of `F[C,Q]` on the full interval (the inner carrier's homogeneous `u^3` amplitude is fixed by
   matching, not by a natural boundary condition at the origin).
4. **The `mu` ladder** (`198 .. 0.00198 /Mpc`) is untouched: the member was solved only at the MKV1
   benchmark.
5. **The full moving solution.** `a_c != 0` at one instant is not a moving spacetime solution; velocity,
   stress, charge current and boundary conditions (CLOSURE.md step 2) are not specified here.
6. **The certificate's branch.** THEORY.md's `z'(0) >= z(0) > 0` premise is not met; `C(x_ta) >= q` takes
   the immediate branch here, but whether a member with positive density at the edge can satisfy the
   premise (or whether the premise selects the held-like branch) remains open.
7. **The six fitted scores stay controls.** Nothing here regrades them; PRX1's new-data rule still applies.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
