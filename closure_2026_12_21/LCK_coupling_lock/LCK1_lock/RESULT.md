# LCK1 RESULT: THEOREM-IN-CLASS

Criteria `../FROZEN_CRITERIA.md` section 1, committed alone first (local 23f5b0d6da). Information only; no gate word moves; kappa = 1/2 FITTED; footings never pooled.
SHO33 (another session) is read, not rerun or edited. Units 8 pi G = c = 1; r = (dark energy)/a0^2 = 8 pi/kappa^2. The measured window is SHO15's (canonical): kappa 0.452 to 0.628 at 68 % (r 64 to 123), 0.386 to 0.735 at 95 % (r 47 to 169). (An earlier draft used an older 0.47 to 0.71 window that SHO15 says no file derives; the audit corrected it, and no miss changes.)

**In one line.** Where the lock exists, its value is a coupling: proved for the adopted action and for every SHO33 escape whose second use of the law's size carries a free coefficient. A lock that has forgotten its start follows its target, so what it predicts is the target's history: a constant, sqrt(rho_DE), or H.

## 1. The adopted action
a0 and Lambda are separate constant coefficients (AZT1). Nothing locks, because nothing moves. r = 8 pi/kappa^2 is whatever the two inputs are. SHO33's T2 applies: on the expanding background the law term vanishes with its first derivatives, so one history serves every kappa. There is no condition, basin or rate to state.

## 2. The SHO33 cases that forget their start

| case | condition for the lock | basin | how fast | locked r depends on | what a0 does |
|---|---|---|---|---|---|
| D1 field relaxes to a minimum | M >= H (SHO33: start forgotten at the end for M >= H0, today only for M ~ 10 H0) | every start (quadratic well) | deviation eigenvalues -3H/2 +- sqrt(9H^2/4 - M^2): a^(-3/2) for M > 3H/2, rate M^2/(3H) for M << H | U0, m, p0: r = U0/(m p0)^2 | constant once locked (de Sitter end, w -> -1) |
| D2 one exponential | none needed: r = 1/s^2 at every time by construction | all | identity, not an attractor | s | follows sqrt(rho_DE); L sets w and the drift (w today -0.85 to -0.999) |
| D3 a0 = alpha theta | de Sitter end | all | r/r_end = 1/(1 + (Om/OL)(1+z)^3): rate 3 per e-fold; today r is only 0.685 of its end value | alpha: r = 1/(3 alpha^2) | follows H (drift +0.253, outside A0ZB3's interval in its primary row) |
| D5 trapped by matter, then released | release after the matter density falls | every start | as D1 with mass sqrt(2) mu | U_min, lambda, m, mu | constant once locked |
| D6 a conserved charge thins out | always | every charge | Q - 1 = n e^(-3N)/(2K): rate 3 per e-fold | V0, a1: r = V0/a1^2 | constant once locked |
| D8, G1 scanner stops when theta reaches a times a number | slope small, motion energy below the bump height (the G1 rule) | U0 above the stop | sharp stop; the field then rests (end speed 1e-19) | B0/(g f) and p: r = (B0/(g f) - 1)^(2/p)/3 | constant after the stop |
| E3 a^2 = K_ij K^ij | none (identity with H) | all | as D3 | nothing free: r = 1, kappa 5.01 (MISS) | follows H |
| E6 one-scale charge (Chaplygin) | always | every charge | r - tau = tau x/2, x ~ e^(-6N): rate 6 per e-fold | tau: r = tau | constant once locked |
| E8 scanner with the law's own bumps | as D8 | as D8 | as D8 | a^2/(g f): r = (a^2/(g f) - 1)^2/3 | constant after the stop |
| F6 a0 follows theta with a delay | far future only | all | the field's mass M; no M forgets today with the allowed drift | m c: r = 1/(3 (m c)^2) | follows H with a delay |
| G2 the scale itself is scanned | far future only | all | sigma (H0/H)^2 per e-fold; no sigma does both | y: r = 1/(3 y^2) | follows H in the end |
| G3 law phase held by a barrier | barrier holds | one well | depth of the well | the depth | constant |

Rates for D1, D5, D6, E6 and D3 are derived in `lck1.py` with sympy from the actions as SHO33 states them (6 of 6). The rest are read from SHO33's `sho33.out` and RESULT.md.

**What the locks have in common.** Every case that forgets its start and locks to an end value (D1, D5, D6, D8, E6, E8, G1, G3) ends in de Sitter with a0 constant: there the lock is w = -1 and predicts what a fixed Lambda predicts. In the cases where a0 moves, either the tie is an identity (D2 ties a0^2 to rho_DE at all times by construction; D3 and E3 tie a0 to H), or the case is a lagging attractor toward H (F6, G2), which is the setting of L2 below: once its start is forgotten it follows H with a lag.

## 3. The theorems (`LCK1.lean`, 9 statements, axioms propext, Classical.choice, Quot.sound only)

**L1, free-coefficient escape.** Premise (in words, not in Lean): the background sees the law's size s only through q_i = c_i s^(p_i), each c_i a free coupling; then the attractor is a function of q and r = R(attractor)/s^2. n = 0 is SHO33's T2 class.
- `orbit_same_background`: along s -> l s, c_i -> c_i l^(-p_i), the background, and so the attractor, is unchanged.
- `orbit_scales_ratio`: along that orbit r is divided by l^2.
- `every_ratio_reached`: every r > 0 is the locked value of some member, with the same history.
- `no_pure_number`: no single value of r is locked across the class.
- `fixed_coefficient_can_lock` (sharpness): with the coefficient held fixed, a model of the same form locks one number. So a pure-number lock needs the coefficient fixed from outside history; that is the derivation the record lacks.

**L2, forgetting against lag.** For y' = -Gamma (y - y*(t)), y* = y*_0 + v t:
- `ysol_start`, `ysol_solves`: the exact solution.
- `lag_limit`: the start is forgotten, and a constant lag v/Gamma behind the target remains.
- `lag_bound`: if the start's memory at t0 is at most m, the lag is at most |v| t0 / ln(1/m). A lock that has forgotten follows its target.

`LCK1_MUTATE.lean`: nine wrong twins (coefficient moved with +p, ratio divided by l, every ratio reached with the coefficient fixed, no pure number without R > 0, the fixed model locking 2K, start at the target, wrong-sign lock, wrong-sign lag, reversed lag bound): each has its own error, exit 1. Correct copies in that file compile.

## 4. Word
**THEOREM-IN-CLASS.** Declared reading (added after the audit): the criteria's "escape that carries a free coefficient" is read as "escape whose second use of s carries a free coefficient". D8, E8 and G1 enter only when that second use is rewritten as theta/(beta a) with beta free, which matches SHO33's own kill reason for D8 ("coefficient of the stop"). L1 compiles, and its premise holds (in words) for:
- the T2 class, n = 0: D1, D2, D3, D5, D6, F6 (s = m or alpha);
- escapes with a free coefficient: E6 (tau multiplies a^2, p = 2), G2 (y, p = 1), and D8, E8, G1 when the switch is written theta/(beta a) with beta free (p = 1).

Not covered:
- escapes whose second use of s carries no free coefficient, so r is fixed by a choice: E3 (r = 1), D8 at beta = 1 (r = 1/3), F8 (4/3), the a0 = cH family (3). Then r is a pure number, and every one tested misses: kappa 5.01, 8.68, 4.34, 2.89, far outside SHO15's 95 % window of 0.386 to 0.735.
- D8, E8 and G1 as SHO33 wrote them (beta = 1), where r is set by the potential's own numbers (B0/(g f), p; SHO33 `scanner_every_kappa`). L1's premise does not hold exactly there;
- D9 and F3 (A not zero: r follows the amount of structure, an initial datum); D4 (start remembered); G3 (depth).

So "the value is a coupling" is a theorem for the adopted action and for free-coefficient escapes. Otherwise it is what was found: a fixed coefficient gives a pure number, and none of those found lands in the window.

## 5. Limits
- The step from an action integral to the premise of L1 is in words only, as in SHO33.
- Rates are linearised at constant H, except D3 and D6 (exact); SHO33's runs include the expansion history.
- The case list is SHO33's; it is not complete (SHO33 section 6).

## Files
`LCK1.lean`, `compile.txt` (exit 0); `LCK1_MUTATE.lean`, `compile_MUTATE.txt` (exit 1, an error in each twin); `lck1.py`, `lck1.out` (6 of 6); `lck1_MUTATE.out` (D1 friction 3H replaced by H: the eigenvalue check fails, exit 1).
