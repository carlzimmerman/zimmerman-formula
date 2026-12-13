# QW4_CARRIER_BUILD · MUTATE / twin record

Each twin must FAIL on content and each control must pass. All five entries below are produced by code in this lane
and captured in `QW4_CARRIER_BUILD.out`, `QW4_MACHINERY_CHECK.out` and `QW4_CARRIER_BUILD_results.json`.

## T0 · Positive control: exact held solution (must PASS — passes)

`twin` block, `scripts/qw4_build.py`, and `M3` in `scripts/qw4_machinery_check.py`.
Carrier-only sphere, exact regular family `rho = 0.3 sin(k u)/(k u)`, k = sqrt(4 pi) (lambda = 1), U = 0.8,
baryon dropped, machinery identical to K7.

| measurement | value | requirement | outcome |
|---|---|---|---|
| normalised residual | 2.4859e-12 | <= 1e-09 | PASS |
| lambda* vs exact 1.0 | 1.0000000000489 | <= 1e-06 rel | PASS |
| rho_0 fitted vs exact 0.031833921918 | 0.031833921916 | <= 3e-07 abs | PASS |
| convergence ratio at half resolution | 3.9958 | >= 3 (du^2) | PASS |

If this had failed, the K7 test would be declared broken and the lane FAILED. It passes, so the K7 content
failures are content.

## T1 · K8 planted negative shell (must be CAUGHT — caught)

`mutations.K8_planted_negative_shell`. One cell increment set to −0.05 carrier-mass units inside the canonical-c
repair, between 0.42x and 0.60x, i.e. strictly between knots.

| quantity | value |
|---|---|
| planted cell index | 513 |
| detected negative cell index | **513** |
| detected rho_min | **−1.087e-05** |
| K5 floor | −1e-15 |
| outcome | **CAUGHT** (scan fires at the planted cell) |

## T2 · K9a common amplitude — the numerical bite of `Astra63.all_inner_amplitudes` (must stay FAILING, stays failing)

`mutations.K9a_common_amplitude`. m added to BOTH stored nodes; the endpoint deficit must remain strictly > 0 for
every planting, i.e. the planted "cure" must fail to cure.

| record | X/20 | X/10 | X/4 | X |
|---|---|---|---|---|
| c\|canonical | 23.623757 | 24.356476 | 26.553027 | 37.499723 |
| c\|alt | 23.776765 | 24.511539 | 26.714521 | 37.699440 |
| m\|canonical | 23.691616 | 24.424330 | 26.620866 | 37.567489 |
| m\|alt | 23.825910 | 24.560680 | 26.763654 | 37.748529 |
| p\|canonical | 23.552283 | 24.285008 | 26.481574 | 37.428347 |
| p\|alt | 23.728478 | 24.463254 | 26.666245 | 37.651207 |

24/24 plantings leave deficit > 0 (min 23.552283). Requirement met; if any had cured it, the lane would FAIL.

## T3 · K9b outer-only amplitude — sign sensitivity control (must CROSS ZERO — crosses)

`mutations.K9b_outer_only_amplitude`. Mass added at the outer node only (raising C(x)) must cure the inequality at
some amplitude in [0, 2X], otherwise the deficit test is vacuously always-FAIL.

| record | deficit at zero | cure amplitude (bisection) | final \|residual\| |
|---|---|---|---|
| c\|canonical | 22.890769 | 22.890768898 | 2.84e-14 |
| c\|alt | 23.041769 | 23.041769244 | 2.84e-14 |
| m\|canonical | 22.958633 | 22.958632702 | 0.00e+00 |
| m\|alt | 23.090917 | 23.090916946 | 0.00e+00 |
| p\|canonical | 22.819290 | 22.819290060 | 0.00e+00 |
| p\|alt | 22.993479 | 22.993478636 | 2.84e-14 |

All six cure within [0, 2X] (2X = 118.972 / 119.006), residual <= 2.84e-14 vs 1e-9. The test discriminates.

## T4 · Machinery mutants M4/M5 — the pre-fix Poisson defects (must FAIL on content — fail)

`scripts/qw4_machinery_check.py`, capture `QW4_MACHINERY_CHECK.out`. Exact held solution fed to the **pre-fix**
antiderivative; the check must detect the defect.

| mutant | lambda* | rho_0 | normalised residual | outcome |
|---|---|---|---|---|
| M4 — `c_i^3` (enclosed mass) used where `a_i^3` (left-edge radius) belongs | 5.650e-01 | 0.043527 | 1.492e-02 | **CAUGHT** |
| M5 — `F(mid)` used instead of `F(mid) − F(a)` | 1.045e+00 | 0.020990 | 2.143e-01 | **CAUGHT** |
| required (repaired routine) | 1.0 (rel 4.9e-11) | 0.031834 | 2.486e-12 | PASS |

Both mutants fail on content, so the repaired machinery is what produced the K7 numbers.

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
