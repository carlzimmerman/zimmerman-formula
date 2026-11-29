# QSG3 Lean note (2026-11-20): covers QSG3 and its blind twin QSG3R

kappa = 1/2 FITTED; not theory closed.

`QSG3.lean` certifies the ALGEBRA that QSG3 (`qsg3_lib.py`, `qsg3_grade.py`, criteria sections 2-5) and its blind twin
QSG3R (`../QSG3R_blind_fold_seed/`: `qsg3r_lib.py`, `s1_fold_bound.py`, `s1b_dust_ka3.py`, `s3_growth_kills.py`)
rest on: closed forms, identities and inequalities. It does not certify physics (not that |K P| < a0 holds, not the
action, not the shell or shape integrations, not Press-Schechter), it holds no number of either lane (the overdensity
enters as a symbol, so 178 and 18 pi^2 are both covered), and it certifies no label (no EXCLUDED / SURVIVES / KILLS).

| theorem | certifies | used by |
|---|---|---|
| qsg3_T1 | flux cap on a surface cut into patches: |f_i| <= a0 gives |sum f_i A_i| / (4 pi G) <= a0 (sum A_i) / (4 pi G) | QSG3, QSG3R |
| qsg3_T2 | sphere: a0 (4 pi r^2) / (4 pi G) = a0 r^2 / G | QSG3, QSG3R |
| qsg3_T3 | m <= a0 r^2 / G gives compactness G m / (r c^2) <= a0 r / c^2 | QSG3 |
| qsg3_T4 | capped charge fits inside its own R_S = 2 G M / c^2 iff M >= c^4 / (4 G a0) | QSG3, QSG3R |
| qsg3_T5 | hole criterion: G M / (R c^2) >= 1/2 iff R <= 2 G M / c^2 | QSG3, QSG3R |
| qsg3_T6 | K = 4 pi G, p = K n^2 / (2 mu^2) = 2 pi G n^2 / mu^2: n = 1 length scale squared is 1 / mu^2 | QSG3, QSG3R (KA6) |
| qsg3_T7 | sin x / x solves the n = 1 Lane-Emden equation: x^2 theta' = x cos x - sin x, its derivative is -x^2 theta | QSG3R (KA6) |
| qsg3_T8 | sin x / x > 0 on (0, pi) and vanishes at pi: first zero at pi | QSG3R (KA6) |
| qsg3_T9 | physical units xi = mu r: positive below pi / mu, zero at pi / mu: radius pi / mu | QSG3R (KA6, RESULT) |
| qsg3_T10 | D ((1 - eps) / eps) dt / t_Edd = D dt / t_E; required seed M_t / exp(y) grows back to M_t; gate iff t_E ln(M_t / M0) <= D dt | QSG3 (grow), QSG3R (grow, required seeds) |
| qsg3_T11 | M0 exp(r t) solves dM/dt = r M | QSG3R (KA5) |
| qsg3_T12 | uniform core of radius s R: M_clock / M_b = (Om_d / Om_b) s^3 / Delta, M_clock / M_h = (Om_d / Om_m) s^3 / Delta | QSG3 (design f), QSG3R (population ratio) |
| qsg3_T13 | 2 mu^2 V E / K = (2/3) mu^2 r^3 E / G (QSG3's ceiling = QSG3R's bound); K M^2 / (2 mu^2 V) = 3 G M^2 / (2 mu^2 r^3) | QSG3, QSG3R |
| qsg3_T14 | Cauchy-Schwarz (finite cells): n = 1 energy >= K (sum m_i)^2 / (2 mu^2 sum v_i) | QSG3R (derivation 1) |
| qsg3_T15 | 3 G M^2 / (2 mu^2 r^3) <= U <= U_max gives M <= sqrt((2/3) mu^2 r^3 U_max / G) | QSG3R (M_cap,P) |
| qsg3_T16 | f >= f_min and f_min M_host > L give f M_host > L (M33 overproduction) | QSG3 (K1), QSG3R (K1) |

Not covered: Gauss's theorem itself (T1 is its finite-patch form), the HLS self-gravity allowance in U_max, the
anharmonic and shape integrations, Press-Schechter, t(z), and every number.

**Mutation twin.** `QSG3_MUTATE.lean` holds qsg3_M1 to qsg3_M16, each the same-numbered theorem with one factor, sign,
exponent or inequality changed (M16: the hypothesis f >= f_min reversed) and the certificate's proof kept.

**Compile** (one file at a time, Lean 4 v4.34.0-rc2, Mathlib rev 85e3a25e, from `fable_independent_2026/lean_2026`):
`lake env lean ../../closure_2026_11_19/QSG3_clock_fold_seed/QSG3.lean` (and the same for the twin).
- `compile.txt`: empty output, `exit 0`: 16 of 16 theorems proved; no error, no warning, no sorry.
- `compile_MUTATE.txt`: `exit 1`; each of M1-M16 has an error inside its own line range.
- Lake printed paths relative to `lean_2026`; the save step strips any absolute prefix up to and including
  `zimmerman-formula/` (none was present in these outputs).
