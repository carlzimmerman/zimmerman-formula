# Check of Ergo's W2-F: the scalar's signal speed is above light, not below

30 December 2026. **Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41
and L\* FITTED; footings never pooled.** Program: `check_w2f_signal_speed.py` in this folder.

## Verdict

**The claim does not hold as written.** `ergo_1_push/wave2/covariant_completion/RESULT.md`
(lines 56 to 81) and the status board say the kinetic function `P(X)` has `0 <= c_s^2 <= 1`
and is "never superluminal". The formula used, `c_s^2 = P_X/(P_X + 2 X P_XX)`, is the speed
on a background that changes in time. The record's two branches are defined for `X = g^2 > 0`,
the field of a body at rest. There the speed along the field is the reciprocal.

## The derivation

`FROZEN.md` line 23 sets `X = -g^{mu nu} d_mu phi d_nu phi`, which is `|grad phi|^2 -
(d phi/dt)^2`, with `X = g^2` at rest. The program takes the field equation of `P(X)`, puts a
small wave on the static background `phi = G x`, and solves for the frequency. Nothing is
assumed about the speed. It returns

```
omega^2 = k_along^2 (P_X + 2 X P_XX)/P_X + k_across^2
speed^2 along the field  = (P_X + 2 X P_XX)/P_X = (mu + g mu')/mu = 1 + dln(mu)/dln(g)
speed^2 across the field = 1
```

With `mu` rising in `g`, the speed along the field is above light everywhere.

Control: the same field equation on a background that only changes in time (`phi = Q t`,
`X = -Q^2`) returns `speed^2 = P_X/(P_X + 2 X P_XX)`. That is the formula on Ergo's page, so
the page's formula is right for that case and wrong for a body at rest. Output saved in
`check_w2f_signal_speed.out`.

## Numbers, with Ergo's own function and constants (canonical footing)

The program recovers Ergo's printed `c_s^2` at both edges (0.071314 and 0.508915 against
0.071314 and 0.508914), so it is the same function.

| place | g / a0 | Ergo's `c_s^2` | speed along the field |
|---|---:|---:|---:|
| threshold branch, just above the floor | 0.0743 | 0.0001 | 100 c, without bound at the floor |
| threshold branch, at the edge | 0.0800 | 0.0713 | 3.75 c |
| outer branch, at the edge | 0.0800 | 0.5089 | 1.40 c |
| outer branch | 1 | 0.6653 | 1.23 c |
| outer branch | 10 | 0.9164 | 1.04 c |
| outer branch | 1000 | 0.9990 | 1.001 c |

## What stands and what falls

* Stands: `2 P_X = mu` on both branches, `P_X > 0`, `P_X + 2 X P_XX > 0` (no ghost, and the
  static equation is elliptic), and the spherical reduction to the record. Not rebuilt here.
* Stands as algebra: the Lean theorems `csT_le_one` and `csO_lt_one` in
  `W2F_Completion.lean`. Read with the right speed they prove the opposite of the page's
  words: the speed along the field is at least that of light on the threshold branch and
  strictly above it on the whole outer branch.
* Falls: "never superluminal", and the reading of W2-F as the positive counterpart of W2-B.

## The general statement

For any single scalar with Lagrangian `P(X)` whose field at rest obeys `mu(g) g = g_N`, the
speed along the field is `sqrt(1 + dln(mu)/dln(g))`. A law of this kind needs `mu` to rise
with `g`. So no choice of `P`, smooth or not, removes the faster-than-light signal: it takes
more than one scalar with a `P(X)` action. This is believed to be long known for
relativistic AQUAL; the reference is to be checked, it is written from memory.

## Owed by Ergo

An erratum on `RESULT.md` and on the board line for W2-F, in a new commit. The frozen page
listed `c_s^2 > 1 anywhere on the physical domain` as a failure; with the speed read
correctly that failure is met.
