# KLP2 -- audit of KLP1's survivor kernels: RESULT

**Every survivor DIES AT gate 1 (margin), on its footing, in both classes.** Scope, with every word: single-kernel QUMOND,
no screen, no second field, discretised; AQUAL by the record's solver.

Information only. POST HOC with respect to Gaia DR4 wherever TP6 is used. This lane changes no gate word. kappa = 1/2 and
the share 5.41 are FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Form B stays the adopted form. Nothing here
is adopted, closed or derived. Contract: FROZEN_CRITERIA.md (02f65351bd); departure D1 (tooling only) in DEPARTURES.md.

## Words

| survivor (KLP1) | footing | class | word | the number that sets it |
|---|---|---|---|---|
| S1: C, t = 0.10 | canonical | B1, B2 | **DIES AT gate 1 (margin)** | margin kernel's pipeline gamma_v 1.0562 < TP6 1.0725 (by 0.016) |
| S2: C, t = 0.15 | canonical | B1, B2 | **DIES AT gate 1 (margin)** | gamma_v 1.0719 < TP6 1.0725, a miss of 0.0006, below the pipeline's grid step (0.0025) and spread (0.016). Gate 2 fails on its own: AQUAL 1.049 x Park on the margin kernel and 1.069 on the tabulated survivor, above the Park line itself |
| S3: C, t = 0.15 | alt | B1, B2 | **DIES AT gate 1 (margin)** | engine-convention G3: Saturn monopole 1.28e3 x its bound (a0 1.1312e-10; the programme's a0 1.13e-10 reads 0.0), and gamma_v 1.0712 < TP6 1.0900 |

No survivor reaches gate 3 in the frozen order, so no list of unmet G0-G15 gates is needed. Every kernel stays what KLP1
called it: a candidate of a discretised programme, with no action.

## Gate 1: the 10 % margin (does a kernel still exist, and what gamma_v does it keep?)

Yes, a kernel exists with the G1 line and every G3 line at 0.9 on all three programmes, and no kernel keeps TP6:

| | max proxy P (untightened -> 0.9) | y_e | engine read: \|Q2\| band / Saturn monopole | pipeline gamma_v (spread) | TP6 |
|---|---|---|---|---|---|
| S1 canonical | 0.11615 -> 0.09970 (-14.2 %) | 1.343 | 0.900 / 0.90 | 1.0562 (0.016) | 1.0725 |
| S2 canonical | 0.16000 -> 0.13937 (-12.9 %) | 1.157 | 0.8995 / 0.90 | 1.0719 (0.016) | 1.0725 |
| S3 alt | 0.16822 -> 0.14583 (-13.3 %) | 0.955 | 0.8995 / 1.28e3 | 1.0712 (0.016) | 1.0900 |

B1 and B2 give the same margin kernels to the printed digits (they differ only at y <= 0.01). The optimiser again puts the
Saturn monopole row on its line (0.9); on alt the engine's 0.1 % larger a0 moves Saturn's y onto the kernel's ramp, as in
KLP1's audit of the untightened kernel (1.3e3).

## Gates 2-4 for information (no word; M = margin kernel, S = tabulated KLP1 survivor)

| | AQUAL \|Q2\| / Park (line 0.9) | G6 (record's rule) | G10a rms (line 0.0660 can / 0.0658 alt) | f25 resampling vs nu_RAR |
|---|---|---|---|---|
| S1_B1 M / S | 0.943 / 1.030 | NOT DECIDED, 3 of 9 excluded (0.24-5.81 / 0.55-6.34) | 0.1057 / 0.1056 FAILS | LOSES (1.000 / 1.000) |
| S1_B2 M / S | 0.943 / 1.030 | NOT DECIDED, 3 of 9 (0.74-7.72 / 0.75-7.77) | 0.1024 / 0.1028 FAILS | LOSES (0.999 / 0.999) |
| S2_B1 M / S | 1.049 / 1.069 | NOT DECIDED, 3 of 9 (0.39-5.47 / 0.40-5.63) | 0.1334 / 0.1314 FAILS | LOSES (1.000 / 1.000) |
| S2_B2 M / S | 1.049 / 1.069 | NOT DECIDED, 3 of 9 (0.86-7.58 / 0.86-7.58) | 0.1291 / 0.1271 FAILS | LOSES (1.000 / 1.000) |
| S3_B1 M / S | 1.022 / 1.144 | NOT DECIDED, 3 of 9 (0.45-5.94 / 0.46-6.24) | 0.1284 / 0.1290 FAILS | LOSES (1.000 / 1.000) |
| S3_B2 M / S | 1.022 / 1.144 | NOT DECIDED, 3 of 9 (0.77-8.54 / 0.77-8.52) | 0.1214 / 0.1224 FAILS | LOSES (1.000 / 1.000) |

- **AQUAL.** All six tabulated survivors exceed the Park line itself (1.03-1.14) under the AQUAL reading of the same
  kernel; KLP1's QUMOND reading put each at 1.000 or 0.9995. Of the margin kernels, S2's and S3's also exceed it
  (1.049, 1.022); only S1's (0.943) sits between 0.9 and 1.0.
- **G6.** Every row: the P1 (SPS prior) cells excluded (4.9-8.5), the P2 / P3 cells not (0.24-3.50). These kernels sit well
  below nu_RAR at y <= 0.1 (outside KLP1's band), which is what brings the outer globulars toward Newton. Caveat: on these
  kernels the record's 2D solver stops at its iteration cap (worst scaled residual 1.5e-4 to 1.1e-2 against its 1e-10
  tolerance), and the record's isolated check B3 reads 4.0e-2 on S1_B1's tabulated kernel (line 2e-3; the others
  1.9e-4 to 2.5e-4). The AQUAL form of these kernels has near-jumps in mu(x) where y nu is flat. These G6 rows are numerics
  under a caveat, not readings.
- **G10a.** All twelve rows fail the line by a wide margin (0.102-0.133 against 0.066), and the massive tail fails too
  (0.094-0.120 against 0.048 / 0.043). The kernels keep nu = 1.27 (S1) or 1.42 (S2, S3) flat from y = 30 to y = 10^5.75,
  where nu_RAR is 1.00; KLP1's band stopped at y = 30. Resampling: every row loses to nu_RAR in >= 99.9 % of resamples.
- **Outside the record's gate list (information, not graded):** that same flat nu runs to just below Saturn's y, so
  nu - 1 = 0.27 (S1) or 0.42 (S2, S3) at the Newtonian y of Uranus and Neptune.

## Calibration (before any survivor was graded; klp2_calibration.out)

- Gate 1: the programme at the original lines reproduces KLP1's max P (0.11615, 0.16000, 0.16822) and the survivors'
  pipeline gamma_v (1.0669, 1.0837, 1.0831). PASS.
- AQUAL, moved grid (inner boundary 1e-4 r_M): nu_RAR 6.177 / 6.943 x Park closed form, 6.182 / 6.955 tabulated, against
  the record's 6.13 / 6.89 (within 0.8-0.9 %); record grid 6.133 / 6.894; mu_10 0.193 / 0.506 (record 0.19 / 0.50). PASS.
- G6: closed-form nu_RAR and mu_10 reproduce the record's 18 cells each to < 1e-4, words FAILS / FAILS; nu_RAR tabulated on
  KLP1's grid through the lane's kernel class within 0.011, FAILS; B3 1.7e-4. PASS.
- G10a: algebraic mode simple law 0.054087 @ U 0.52 / 0.053718 @ 0.44 (QX8 KA1), Newton 0.2528 @ 1.20 (EM1), the copy with
  QX8's stored T 0.05605 / 0.05583 (PD1's L0); f25 copy 0.2015 / 0.2030 / 0.2087 / 0.2076, fractions 1.000 / 0.999. PASS.

## Twins (klp2_twins.out): all bite

Question B controls FAIL G10a (rms 2.35 and 0.44). nu_RAR FAILS G1 (exact band 4.74 / 5.08 x Park) and G6 (9 of 9).
Newton (nu = 1 through the lane's classes) PASSES G1 (0), G3 and G6 (0.05-2.47 / 0.05-2.44) and FAILS G10a (0.2528).

## Lean (lean_run.txt; klp2_lean.py; lean_cert.json)

KLP1's Question C programme at t = 0.05, class B1, at **every one of the 41 y_e grid points on each footing**: 82 Farkas
certificates, all compile (exit 0, 2562 s in all; axioms only propext, Classical.choice, Quot.sound). Class B2 follows,
being a subset of B1. Each file lists 253-291 rows (200-204 box rows) with non-negative integer multipliers whose
combination has zero left-hand side and a negative right-hand side. Both planted twins fail to compile, as required: the
same rows and multipliers with the band widened to t_feas + 0.01 at the y_e nearest feasibility (canonical grid point 36,
t 0.0767; alt grid point 39, t 0.0899; float programmes feasible there) give a right-hand side that is no longer negative.
Nearest feasibility: t_feas = 0.0667 dex canonical (grid points 36-40), 0.0799 alt (39, 40), beside KLP1's Question A
t* 0.0664 / 0.0786.

**Certified under the stated inputs:** the discretised programme, with KLP1's D3 response coefficients as inputs (rows
rounded at 2^-60, a relaxation), has no solution at each listed y_e. **Not certified:** the response coefficients
themselves, the continuum limit, the y_e between grid points, the map from the proxy to gamma_v.

## NOT RUN

- G10a's exact-field row (T for these kernels): the record's T exists only for form B's AQUAL simple kernel, and the record
  has no QUMOND disc solver. G10a is graded in the record's algebraic mode (frozen).
- No gate in the frozen sequence was NOT RUN.

## Files

FROZEN_CRITERIA.md; DEPARTURES.md; klp2_common.py, klp2_margin.py, klp2_aqual.py, klp2_g6.py, klp2_g10a.py (graders);
klp2_calibrate.py / klp2_calibration.{json,out}; klp2_twins.py / .json / .out; klp2_audit.py / klp2_audit.json,
klp2_audit_S3.json, klp2_audit.out, klp2_audit_S3.out; klp2_summary.py / .json / .out; klp2_lean.py, lean_header.lean.txt,
run_lean.sh, lean/ (82 certificates, 2 twins), lean_cert.json, lean_run.txt.
