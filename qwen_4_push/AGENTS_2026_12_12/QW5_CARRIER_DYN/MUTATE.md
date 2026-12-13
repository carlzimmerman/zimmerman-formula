# QW5_CARRIER_DYN · MUTATE / twins and controls

Each twin must FAIL on content and each control must pass. All entries below are produced by code in this lane and
captured in `qw5_twins.out`, `qw5_lean.out`, `QW5_SOLVE.out`, `QW5_SCORE.out`.

## T1 · Lean twin: the two-shell window with the inequality REVERSED (must FAIL — fails)

`twins/QW5_T1_window_reversed.lean`. The lane's `two_shell_window` proves `s^3 C(Y) <= C(sY)`; the twin states
`C(Y) <= s^3 C(sY)` with the same hypotheses and the same proof script. It is false whenever `rho2 = rho1 > 0`
(a constant density gives `C(Y) = C1 > s^3 C1`).

| twin | exit | captured error |
|---|---|---|
| QW5_T1_window_reversed | 1 | `linarith failed to find a contradiction` |

Control: `twins/controls/QW5_C1_window_control.lean`, the correct inequality, **compiles (exit 0)**.

## T2 · Lean twin: the sharp factor in the wrong direction (must FAIL — fails)

`twins/QW5_T2_sharp_direction.lean`. The lane proves `C(Y) <= (125/64) C(0.8Y)`; the twin uses `s^3 = 64/125 < 1`
in place of `1/s^3 = 125/64`, i.e. a false shrinking bound.

| twin | exit | captured error |
|---|---|---|
| QW5_T2_sharp_direction | 1 | `linarith failed to find a contradiction` |

Control: `twins/controls/QW5_C2_sharp_control.lean`, the correct sharp bound, **compiles (exit 0)**.

## T3 · Lean twin: the origin coefficient doubled (must FAIL — fails)

`twins/QW5_T3_leading_coeff.lean`. The lane proves `a = eta^2/2` from `2a - 2(2au)/u = -eta^2 T`, `T = 1`; the
twin claims `a = eta^2`, which is false by a factor two.

| twin | exit | captured error |
|---|---|---|
| QW5_T3_leading_coeff | 1 | `linarith failed to find a contradiction` |

Control: `twins/controls/QW5_C3_leading_control.lean`, the correct coefficient, **compiles (exit 0)**.

Totals: **twins failing as required 3/3; controls compiling as required 3/3** (`qw5_twins.out`).

## N1 · Numerical control: the eta = 0 exact family (must PASS — passes)

`scripts/qw5_solve.py`, W2a. At eta = 0 the held equation is `C'' - 2C'/u = 0`, solved exactly by `C = a u^3`
(uniform density). The solver reproduces it to **3.908e-14** (threshold 1e-12) with `rho~` spread **1.665e-16**.
If this had failed, no derived number would be reported.

## N2 · Numerical control: grid convergence (must PASS — passes)

W2b. E5's normalised residual falls from **1.065e-06** (1001 nodes) to **2.670e-07** (2001 nodes), ratio **3.991**
(threshold >= 3.5, second order expected). The solver is converging at the design order.

## N3 · Numerical control: algebraic self-consistency (must PASS — passes)

W2c. `T(C,u)` rebuilt from the quadratic root differs from the integrated T by **0.000e+00** (threshold 1e-12).
There is no state in which C and T disagree.

## N4 · Numerical control: the projection machinery (must PASS — passes)

`scripts/qw5_score.py`, W5. `astra_63_push/population.py` and `response.py` run UNCHANGED into scratch; the rebuilt
base chi2 reproduces the committed values (199.11175883 / 195.82665415 / 200.15554473 / 198.73905389 /
202.32119417 / 196.49080000) to relative <= 5.5e-15 and the committed `shells.json` table at m = 0.9 and 1.0
reproduces the committed chi2 (72.04168250 / 71.69247695 / 70.16885807 / 69.98105227 / 73.96931906 / 73.71831914 /
73.72775556 / 73.61178284 / 74.18471259 / 73.71701756 / 70.09591155 / 69.82620660) to relative <= 2.5e-15 with
group z to <= 6.2e-14. **12/12 rows PASS.** Had this failed, W5 would be NOT EVALUATED and the word OPEN.

## N5 · The bite of the exclusion (the lane's own theorem applied to the record)

`QW5_DERIVE.out` and `QW5CarrierDyn.record_below_window`: the six stored carrier ratios are
+0.221504 / +0.220950 / +0.222090 / -0.178823 / -0.178336 / -0.179304, all **strictly below** `s^3 = 64/125 =
0.512`, while `two_shell_window` proves every member has ratio >= s^3. `QW5CarrierDyn.exclusion` is that
contradiction as a theorem. The reverse direction (the same test against the FAMILY, not the record) is exercised in
`QW5_SOLVE.out` section W3c: the six members that exist all satisfy `0.5527 <= ratio <= 0.6036` - inside the window
- so the window test discriminates in both directions and is not vacuously passed.

## N6 · What the twins cannot catch, stated

The numerical controls N1-N3 validate the SOLVER, not the EQUATION: a mutated equation would still be solved
consistently. The equation itself is pinned by W1, where every step of the reduction is a sympy literal zero
(`QW5_DERIVE.out`), and by the record's own statement in `astra_63_push/THEORY.md`. No numerical twin of the
equation is offered, and none is claimed.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
