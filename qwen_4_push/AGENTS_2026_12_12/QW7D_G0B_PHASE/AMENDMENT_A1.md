# QW7D_G0B_PHASE — AMENDMENT A1 (gate G6: the analytic control's three defects)

Committed **before** the corrected G6 computation runs. This amendment changes **only** gate
G6 (the estimator's analytic control). It does not touch the statistic, the window, the
cycle rule, the clause-2 normalization, the decision rule, any other gate, the twins, the
controls, or the words. `FROZEN_CRITERIA.md` section 6 G6 read:

> **G6 — the estimator is right on known answers.** On a sinusoid `D = d0 + d1 sin(2 pi
> t/P)`, a two-state switch, and an asymmetric piecewise-linear shape sampled at the lane
> cadence, the cycle mean is recovered to `<= 1e-9` relative and the cycle count is exact;
> the trapezoid error falls by `>= 50` when the cadence is divided by 10.

Three clauses of that text are defective **as written**, and the first run of the corrected
script exposed all three (`qw7d_analyze.out`, G6 rows). Each defect is a mistake in the
criteria, not a property of the estimator; the amendment fixes the text, and the corrected
run is the one reported.

**A1.1 — the exact cycle count is 6, not 7.** The construction is
`R(t) = R0 + A sin(2 pi t/P)` on `t in [0, 8P]` sampled at the lane cadence, and the frozen
cycle rule (criteria section 3, inherited) counts a complete cycle only between two
consecutive upward crossings **strictly inside** the window's time span. The crossings of
the median `R0` are at `t = 0, P, 2P, ..., 8P`; the two boundary crossings (`t = 0` and
`t = 8P`) are excluded by that clause, so 7 crossings remain and the exact number of
complete cycles is **6**. The criteria's "exact count 7" was an arithmetic slip in the
criteria text, and the first run printed `n_c = 6` for all three shapes. Amended: the test
asserts `n_c = 6` and prints the crossings it found.

**A1.2 — the quadrature-order test cannot use a periodic integrand.** Over complete periods
the trapezoid of a sinusoid is exact to roundoff, so at `dt` and `dt/10` the errors were both
`~1e-16` and their ratio was 1.00 — the `>= 50` test is vacuous on that integrand (the first
run printed exactly that). Amended: the order test uses a smooth **non-periodic** integrand
`D(t) = exp(-t/1.7)` on the same level-crossing cycles, with its exact cycle mean in closed
form (`1.7 (e^{-t_a/1.7} - e^{-t_b/1.7}) / (t_b - t_a)` over the complete-cycle span), and
requires the error at `dt = 0.005` to fall by `>= 50` at `dt = 0.0005` (second order predicts
`100`; the frozen `>= 50` bar is kept).

**A1.3 — a discontinuous shape is a first-order check, not a 1e-9 check.** The asymmetric
piecewise-linear shape has two linear pieces joined by a jump of `0.7` at
`t = 0.7 P`; the trapezoid is first-order there (`O(dt/P)`), so `1e-9` is unattainable at
the lane cadence by any correct implementation (measured `2.1e-3` at `dt = 0.0025` and
`1.07e-3` at `dt = 0.00125`, i.e. halving). Amended: the piecewise shape is kept as a
**first-order** check — relative error `<= 1e-2` at `dt = 0.0025` — and the halving test
requires the error to fall by `>= 1.8` (first order predicts `2`).

**What does not change.** The sinusoid and switch checks keep the `<= 1e-9` relative bar
(their exact means are `0.7` and `1.0` and the first run measured `1.6e-16` and `0.0`). The
cycle count is asserted to its exact analytic value `6`. Every other gate, the decision
rule, the three statistics, the clause-2 normalization, the twins and the controls are
untouched. No measured record number and no decision depends on G6: it is the estimator's
self-test.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
