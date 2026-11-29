# QSG1 Lean note (2026-11-20)

kappa = 1/2 FITTED; not theory closed.

`QSG1.lean` certifies the ALGEBRA that `qsg1_arith.py` rests on: closed forms, identities and inequalities. It does
not certify physics, it holds no number of the lane (no mass reading, redshift, time, density or constant value), and
it certifies no label (no stronghold word, no TESTED / PARTLY / ASSUMED grade).

| theorem | certifies |
|---|---|
| qsg1_T1 | Salpeter e-fold t_g = t_Edd eps / (1 - eps) / (lambda f_duty) is positive; halving the duty cycle doubles it |
| qsg1_T2 | the seed needed, M exp(-dt / t_g), grows back to exactly M |
| qsg1_T3 | the growth time from seed ms to M is t_g ln(M / ms) |
| qsg1_T4 | latest-seed rule: a seed ms at t_s reaches M by T iff T - t_s >= t_g ln(M / ms) |
| qsg1_T5 | an earlier seed needs less mass (seed needed falls with the growth time) |
| qsg1_T6 | the e-fold count ln(M / M0) equals dt / t_g |
| qsg1_T7 | NFW shape m(y) = ln(1 + y) - y / (1 + y) is positive for y > 0 |
| qsg1_T8 | NFW shape is strictly increasing on y >= 0 |
| qsg1_T9 | NFW enclosed mass M_h m(r / r_s) / m(c), r_s = R_v / c: equals M_h at R_v, lies in (0, M_h] for 0 < r <= R_v |
| qsg1_T10 | virial radius: 3 M / (4 pi Delta rho_c) with rho_c = 3 H^2 / (8 pi G) equals 2 G M / (Delta H^2) |

Not covered: the cosmic-time integral t(z), the Bryan-Norman Delta_c fit and every number; they are numerics, not algebra.

**Mutation twin.** `QSG1_MUTATE.lean` holds qsg1_M1 to qsg1_M10, each the same-numbered theorem with one factor, sign
or inequality changed and the certificate's proof kept. Two TRUE helpers (qsg1_aux_T7, qsg1_aux_T8, copies of T7 and
T8) are included so that M9 fails on its own mutation; they compile and are not twins.

**Compile** (one file at a time, Lean 4 v4.34.0-rc2, Mathlib rev 85e3a25e, from `fable_independent_2026/lean_2026`):
`lake env lean ../../closure_2026_11_19/QSG1_qso1_raw_data_stronghold/QSG1.lean` (and the same for the twin).
- `compile.txt`: empty output, `exit 0`: 10 of 10 theorems proved; no error, no warning, no sorry.
- `compile_MUTATE.txt`: `exit 1`; each of M1-M10 has an error inside its own line range (lines 43-153).
- Lake printed paths relative to `lean_2026`; the save step strips any absolute prefix up to and including
  `zimmerman-formula/` (none was present in these outputs).
