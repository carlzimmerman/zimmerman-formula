# BMX1: BIMOND on a static MOND background. Milgrom's main choice (alpha + beta = 0) has a TT ghost at every background; alpha = beta = 1 is TT-healthy but its difference graviton loses its kinetic term as (g_N/a0)^(1/2); the mode the nonlinearity wakes has no propagating frequency and no conserved source excites it at linear order

Owner: "Yes, open it" (2026-12-07 UTC, `../OWNER_DECISION_2026-12-06d_BMX1_OPEN.md`). Criteria `BMX1_CRITERIA.md`
(e5d3078099), departure D-pre (753c3f4c8c, before any H number), post-result departure D1 (9f1d73d21d, committed
alone before its script ran). BIMOND is NOT a record form (AX1 BIMOND: FAIL, untouched). Not blind. Adopts nothing.

## Controls (all PASS)
- C1: the quadratic Upsilon equals D0PN1's independent quadratic sqrt(-g) R exactly (ratio 1 at three k).
- C2: GR limit through D0PN1's own solve/readout: G_N/G = 1, gamma = 1, alpha1 = alpha2 = 0.
- C3: alpha + beta = 0 gives g* = g_N/beta exactly (Milgrom Eq. 46); alpha = beta = 1 at x = 1e-6 gives
  c0 = -0.49975 against Chesler-Loeb's -alpha beta/(alpha+beta) = -1/2.
- C4: GR matter amplitude has one pole, at W = k^2, residue sign -1 for all three sources and directions.
- Static solve: g/g_N = (alpha + c)/(alpha beta + c(alpha + beta)), g*/g_N = alpha/(same), Psi = Phi in both metrics.
  Background fixed by the law g = g_N/(1 - exp(-sqrt(g_N/a0))).

## Result
| | Milgrom main (alpha, beta) = (-1, 1) | footnote 20 (1, 1) |
|---|---|---|
| H1 tensor sector, x = g_N/a0 = 100 ... 1e-6 | **TT GHOST** at every point (det = -1 exactly, any c0) | **TT HEALTHY** at every point |
| smallest TT kinetic eigenvalue | (one eigenvalue negative) | 0.9999, 0.462, 0.050, 0.0050, 0.00050: **TT KINETIC TERM VANISHES IN THE DEEP-MOND LIMIT** (p = 0.500) |
| H2 matter amplitude, 4 points x 3 directions | NO EXTRA POLE (EXTRA MODE DOES NOT COUPLE TO A CONSERVED SOURCE) | same |
| D1 woken mode | WOKEN MODE IS THE BROKEN SHIFT ALONG g*; HAS NO PROPAGATING FREQUENCY, ONLY w^2 = 0 | same |

- dU1 contains only h00, h03, q00, q03: no TT amplitude, so the TT sector sees c0 only, never M''.
  TT kinetic matrix over the healthy form = [[beta + c0, -c0], [-c0, alpha + c0]], det = alpha beta + c0(alpha + beta).
  Information rows (2, 1) and (1, 2): TT HEALTHY, deep-MOND exponent 0.4996 / 0.4996.
- H2: J.A is exactly independent of c1; the mutation (c1 = 0) therefore cannot change H2, and by the frozen rule
  the H2 words are not used for the mode. That is why D1 exists.
- D1: Hessian rank 13 with c1 against 12 with c1 = 0 at every row; the lifted direction is the twin-fixed shift
  along g* (xi = (0,0,0,1)), whose own action is v.H.v = 8 c1 g*^2 w^4. The reduced-determinant ratio is c1-proportional
  times w^2; that power carries the gauge-fixing Jacobian, so it is not a dispersion exponent, and the
  HIGHER-DERIVATIVE word was NOT printed. MUTATE: rank 12, no lift, NO WORD (bites).
- Rerun byte-identical (bmx1.out SHA-256 8b8df892...). Lean: BMX1.lean exit 0; BMX1_MUTATE.lean exit 1.

## Reading
- **The paste's "wrong-sign zero-speed d_0z ghost" is not supported.** The mode the nonlinearity wakes is real
  (rank goes up by one), but it has no propagating frequency, and no conserved matter source excites it at
  linear order, so no ghost sign can be read at quadratic order. Its fate is a nonlinear (strong-coupling) question.
- **What the lane does find, cleanly:** Milgrom's own main choice alpha + beta = 0 (PRD 80 123536 Eq. 15) has a ghost
  graviton at every background, whatever M is: det = -beta^2. His footnote-20 choice alpha = beta = 1 is healthy
  in the tensor sector, but the difference graviton's kinetic term falls as (g_N/a0)^(1/2), so in the deep-MOND
  regime it is strongly coupled. That matches Chesler & Loeb's nonlinear wave equation for the same mode on flat space.
- Not covered: cubic order, the Boulware-Deser question (RETRACTIONS 2026-08-19 stands), cosmology. AX1's G2a
  Cassini failure of the law's nu inside BIMOND is unchanged, so BIMOND stays FAIL on the record either way.

Files: bmx1.py / .out / _MUTATE.out, bmx1_d1.py / .out / _MUTATE.out, BMX1.lean, BMX1_MUTATE.lean and their outputs.

## Fix forward (2026-12-07): which law set the background
The criteria and script set the background with the RAR kernel g = g_N/(1 - exp(-sqrt(g_N/a0))) and called it the
record's law; the standing law is g^2/(a0 + g) = g_N. Not re-run. What does not depend on it: the alpha + beta = 0 TT
ghost (det = -beta^2 for every c0) and the D1 rank / woken-mode words (they hold at every printed point, for any c1 != 0).
What does: the intermediate-x values of c0 and the TT eigenvalues; the deep-MOND exponent p = 1/2 is read at x = 1e-4 to
1e-6, where the two functions agree to better than 1e-4 relative (nu = 100.50 both at x = 1e-4).
