# QW4 HCK1 JUNCTION — MUTATE records (frozen criteria section 6)

Every twin is a planted term in the record's L2; each control must pass and each twin must be **caught on
content**. All numbers are from `qw4_mutate.out` / `qw4_mutate.json` (run 2026-12-12, 65 s) and `qw4_counts.out`
(M4/M5). Measured value and threshold are stated separately in every row. Nothing here is adopted; the twins are
test instruments only.

## The healthy reference (the record's L2, S*, e = 0.2)

| Check | Measured | Threshold | Result |
|---|---|---|---|
| R-ghost `kin` (A5's clock-block leading coefficient at eta = 0, lam = i kx, P0 = A0 = 0) | 3.522812e+03 | > 0 | PASS |
| diagonal s^2 coefficients of M at eta = lam = 0 | [-1, 0, 0, -0.125] | one sign on the non-zero entries | PASS |
| spectral fastest speed `v_max = max abs(Im s)/k` at k = 1e4 | 1.000000 | <= 1 (light speed = 1 here) | PASS |
| R-S1 bulk class (A5 grid, e in {0.05, 0.2}, k = 1e3 / 1e4) | BOUNDED 256/256 (G 1.131 / 1.131) | no UNBOUNDED state | PASS |
| KL subset ratio (24 points, eta = 1000) | 1.000e+00 | >= 1e-06 | PASS |
| h-sector diagonal proxy `c_h^2` (beside, not graded — D5) | 2.7600 | — | (contaminated by h-phi mixing) |

## M1t — frozen twin: transverse kinetic sign flipped

`W = -(1/2)(H_l u_x^2 + H_t u_y^2)` -> `-(1/2)H_l u_x^2 + (1/2)H_t u_y^2`.

| Check | Healthy | M1t | Threshold | Bite? |
|---|---|---|---|---|
| `kin` | 3.5228e+03 | 3.5228e+03 | > 0 (a ghost would read < 0) | no |
| diagonal s^2 | [-1, 0, 0, -0.125] | [-1, 0, 0, -0.125] | healthy sign | no |
| R-S1 | BOUNDED | BOUNDED | flips to UNBOUNDED | no |
| KL subset ratio | 1.000e+00 | 1.000e+00 | < 1e-06 | no |

**NO BITE.** The field `u_y` carries no time kinetic term in this frozen model (its diagonal s^2 coefficient is
0); a `W` sign is a potential sign, not a ghost. Recorded as DEPARTURES D3, with the criteria declared wrong on
the choice of field.

## M1l — added twin: longitudinal kinetic sign flipped

`W` -> `+(1/2)H_l u_x^2 - (1/2)H_t u_y^2`.

| Check | Healthy | M1l | Threshold | Bite? |
|---|---|---|---|---|
| `kin` | 3.5228e+03 | 3.4397e+03 | > 0 | no |
| diagonal s^2 | [-1, 0, 0, -0.125] | [-1, 0, 0, -0.125] | healthy sign | no |
| R-S1 | BOUNDED | BOUNDED | UNBOUNDED | no |
| KL subset ratio | 1.000e+00 | 1.000e+00 | < 1e-06 | no |

**NO BITE**, for the same reason (`u_x` has no time kinetic term either). The `kin` value moves 2.4% (H_l enters
the clock block through the mixing) but keeps its sign.

## M1g — added twin: the ghost of the propagated field (BITES)

Metric proxy sign flipped: `(sE/16K)(h_t^2 - |grad h|^2)` -> `-(sE/16K)(h_t^2 - |grad h|^2)`.

| Check | Healthy | M1g | Threshold | Bite? |
|---|---|---|---|---|
| diagonal h coefficient | -0.125 | **+0.125** | same sign as healthy | **BITES** |
| KL subset ratio (eta = 1000) | 1.000e+00 | **6.221e-07** | >= 1e-06 | **BITES** |
| `kin` (clock block) | 3.5228e+03 | 3.5228e+03 | > 0 | no (the clock block does not see h) |
| R-S1 (A5's coarse classifier) | BOUNDED | BOUNDED (G/k = 1.39e-4 < 1e-3 at k = 1e4) | UNBOUNDED | no |

The ghost is caught twice: by the kinetic-sign check and by the frozen KL zero rule (6.221e-7 < 1e-6). Note A5's
R-S1 classifier is coarse: the ghost grows at 1.39e-4 k, below its 1e-3 k unbounded line, so R-S1 alone would miss
it; the KL rule does not.

## M2 — superluminal twin (BITES on the spectral speed)

`(sE/16K)(h_t^2 - |grad h|^2)` -> `(sE/16K)(h_t^2 - 4|grad h|^2)`, i.e. planted `c_h = 2`.

| Check | Healthy | M2 | Threshold | Bite? |
|---|---|---|---|---|
| spectral fastest speed `v_max` | 1.000000 | **2.000000** | <= 1 | **BITES** |
| KL subset ratio (eta = 1000) | 1.000e+00 | 0.8578 (rel change 14.2%) | the ratio itself is not a zero test | moved, verdict unchanged |
| R-S1 class | BOUNDED | BOUNDED | UNBOUNDED | no (by design: `s = ± i c k` does not grow) |
| `kin` | 3.5228e+03 | 3.5234e+03 | > 0 | no |

A superluminal mode is not an instability, so the KL verdict and the growth class legitimately do not flip; the
decisive catch is the spectral speed (DEPARTURES D4). The KL determinant does see the planted term (14.2%).

## M3 — convexity twin (BITES)

`eps = 4/(K(1+100)^2)`, beyond A5's convexity bound `eps <= 1/(K(1+u_max)^2)`.

| Quantity | eps = 1/(2K(1+100)^2) (record) | eps = 4/(K(1+100)^2) (twin) | Threshold | Bite? |
|---|---|---|---|---|
| K0_eps convex on abs(A) <= 100 | True | **False** | must be True | **BITES** |
| Row L max relative change of the static law | 2.190e-12 | 2.413e-12 | <= 1e-08 (record) / >= 1e-03 (L2 bite) | convexity flips; the law value is L2-nan-safe |
| L1 (uncompensated) max relative change | — | 4.906e-02 | >= 1e-03 | **BITES** |

The convexity bound bites exactly where it should: the compensated Legendre transform stays convex only inside
`eps <= 1/(K(1+u_max)^2)`; at four times the bound it is not convex, and A5's Row-L mutant L1 (uncompensated)
changes the static law by 4.906e-2 against the 1e-3 line.

## M4 — control (must PASS, and does)

The exact counter on synthetic polynomials of known count (also in `qw4_counts.out`):

| Polynomial | Method A (certified) | Method B (Schur-Cohn) | Routh cross-check | Expected | Result |
|---|---|---|---|---|---|
| p1 = (l-1)(l+2)(l+3+4i)(l+3-4i)(l+5)^2, deg 6 | 5 (certified True, ambiguous 0) | 5 (certified) | left 10 (P deg 12) | N_- = 5, axis 0 | PASS |
| p2 = (l-1)(l+3)(l^2+4), deg 4 | 1 (certified False, ambiguous 2) | 1 (not certified) | degenerate (zero row) | N_- = 1, axis 2 | PASS |
| p3 = (l+1)^3(l-2)^2, deg 5 | 3 (certified True) | 3 (certified) | left 6 | N_- = 3, axis 0 | PASS |

p2 checks that an axis root is reported as an axis root (both methods refuse to certify and the ambiguous count is
2) rather than silently counted.

## M5 — count-claim mutation (BITES)

`qw4_counts.py MUTATE` plants the claim "N_- = nd + 1 = 4" at a graded point (S*, eta = 100, s-hat = (1/2, 0)).
Both exact methods return N_- = 3, so the claim is rejected at every eta of the C1 loop (the run prints
`M5 count-claim N_- = nd+1 = 4: rejected by exact methods: True` for each). A claim of the wrong count cannot pass.

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
