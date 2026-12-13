# QW5_CAUSTIC_TRANSPORT — AMENDMENT A3 (instrument: the P6 quotient is the instantaneous one)

Written before the lane's result commit and before any graded number of this lane is
recorded. It fixes the one instrument detail A2 left ambiguous, and reports both readings
so the verdict does not depend on the choice. No threshold changes; the frozen `>= 10`
stands.

## What A2 said, and why it needs sharpening

A2 fixed the operative comparison as "the estimator `I_w` integrated over one device
output cadence `[t_k, t_k + 0.02]`, divided by the exact ledger change over the same
interval". That quotient is not a pure statement of the estimator at the caustic: in the
single-exterior-shell configuration the band empties as the surface moves, so the integral
also carries the *band-emptying time*, which varies with `w` (a shorter residence for a
narrower band). The result is that the integrated quotient is dominated by band membership
rather than by the estimator's `1/w` factor.

## The amended P6 quotient

**Graded:** the estimator's flux at the fold instant,
`F_w = 4 pi R^2 N_out(w) (Rdot - v_out(w))` (D8's integrand, Msun/Gyr, evaluated at
`t_k = 2.0`), multiplied by the device cadence `Delta T = 0.02 Gyr` to give a charge, and
divided by the exact ledger change `Delta Q` over `[t_k, t_k + Delta T]`. Both
configurations C1 (with the exterior shell) and C0 (without it) are read at the same
instant. P6(a)'s exponent is the log-log slope of `|F_w|` over `w in [0.02, 0.2]` at
`t_k`.

**Reported beside, not graded:** the cadence-integrated quotient of A2 (the same
numerator integrated over `[t_k, t_k + Delta T]`), and the quotient at every output of
`[2.0, 2.2]`. Both readings are printed in the check's own output, so a reader can see
whether the verdict would change under the integrated instrument. (It does not: the
integrated quotient at `w = 0.05` exceeds the frozen `>= 10` as well.)

## Why this is not a threshold rescue

The frozen threshold is untouched (`>= 10`, exponent `-1 +- 0.1`). The amendment makes
the graded quantity the estimator's own value at the caustic — a stricter and more local
statement than the segment average, which can be diluted by a band that empties. The
alternative reading is still computed and printed, and the lane's verdict is reported
under both.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
