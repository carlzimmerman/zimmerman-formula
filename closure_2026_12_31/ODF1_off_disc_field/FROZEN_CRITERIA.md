# ODF1 frozen criteria: the Milky Way's field off the disc under the action on record (gate G16, route G16-P)

2026-12-31. Committed alone, before any program of this lane is written and before any number of it is seen.
Information only: adopts nothing, moves no gate word. kappa = 1/2, the cold share 5.41 and L* are FITTED.
Footings canonical (a0 = 9.3603e-11 m/s^2) and alt (a0 = 1.1312e-10 m/s^2), printed side by side, never pooled.
Cold dark energy, never a particle. **No pulsar, vertical-force or rotation-curve data are opened or graded here.**
Nothing is deposited.

## 0. What is read from the record (not redone)

- The action on record: STA1's push with OWH13's even clock, no lam (decision of 26 December,
  `closure_2026_12_24/FTC2_the_whole_theory/CARLS_DECISION_2026-12-26_EVEN_CLOCK_ON_RECORD.md`). At rest, where nothing
  drags the frame along, the helper is zero (LCC12) and the slow limit is LCC8's. THE_WHOLE_THEORY section 4 states, for a
  body of any shape at rest with calm charge over the threshold: div[mu(|g|/a0) g] = -4 pi G rho_ordinary,
  mu(x) = x/(1+x) - eps, eps = 0.003; the cold part is the density left over.
- G16-P (decision 2026-12-09b, item 3): PASSES only once an equation of the record fixes the round reading's shape and that
  shape is graded blind. SHO24 (5b42b07453): NO-SELECTION under the earlier action (shape an input; A1, a standing clock,
  gives q 0.06 to 0.11). MWF1 / THE_WHOLE_THEORY: at rest the cold part lies on the disc.

## 1. The equation this lane solves (frozen)

    div[ mu(|grad Phi|/a0) grad Phi ] = 4 pi G rho_b,   mu(x) = x/(1+x) - eps * min(1, (x/0.08)^2),  eps = 0.003

(the eps form as MWF1 wrote it, which keeps mu > 0 below the threshold pull D0 a0 ~ 0.074 a0; in the table box the pull is far
above 0.08 a0, so the taper does not act there). Axisymmetric, mirror-symmetric about the plane, no spherical assumption.
Far boundary: the spherical solution of the same equation for the total ordinary mass. g = -grad Phi.
Split: g_N = Newton of rho_b alone (same grid, same source); g_cold = g - g_N (the calm charge's pull);
rho_cold = -div g/(4 pi G) - rho_b (cell by cell, finite volumes). Beside, information only: the algebraic (curl-free)
law g_alg = nu(|g_N|/a0) g_N, and eps = 0.

**Baryons, zero new free parameters.** Primary row: McMillan 2017 (thin and thick exponential discs, bulge, HI and H2 discs),
exactly as copied on record in `closure_2026_12_07/PSR1_pulsar_line_of_sight_accelerations/psr1_field.py`
(rho_stars_mcm + rho_gas, from CFG514 lines 61-88). Bracket rows: PSR1's four halo-free MWC1 census rows (low, middle1,
middle2, high) through PSR1's `census_density`, imported read-only. R0 = 8.122 kpc, Sun in the plane (z_Sun = 0, PSR1's
graded convention), G = 4.30091e-6 kpc (km/s)^2/Msun.

## 2. The program and its known answers (all must hold on both footings for FROZEN TABLE READY)

My own solver: finite volumes on a spherical grid (ln r, theta), r from 1e-3 to >= 3000 kpc, theta from the pole to the plane,
cells crowded toward the plane; Picard iteration on mu with relaxation, sparse LU; tolerance 1e-7 relative on |g| inside
r < 40 kpc.

- **K1, round body, both limits.** A Plummer sphere (1e10 Msun, b = 0.3 kpc): |g - g_law|/g_law <= 1 % at r = 1 to 50 kpc,
  g_law from g_N = g mu(g/a0) exactly; and a Plummer sphere of 1e12 Msun: g/g_N within 1 % of the law at r = 1 kpc
  (Newtonian side, g_N >> a0) and g r / sqrt(G M a0) within 1 % of the law at r = 50 kpc (deep side).
- **K2, thin Kuzmin disc** (M = 5e10 Msun, a = 3 kpc, surface mass put in the cells next to the plane). The exact answer of
  the equation above, off the plane, is g = nu(|g_N|/a0) g_N with g_N the Newtonian field of a point at (0, -a) for z > 0
  (Brada and Milgrom 1995: |g_N| is a function of the distance to that point, so this g has no curl). Line: max relative
  error of |g| and of the angle <= 2 % at R 2 to 20 kpc, z 0.3 to 5 kpc.
- **K3, Newton of a thick exponential disc** (896 Msun/pc^2, R_d 2.5, h 0.3 kpc, exponential in z) against a Hankel-transform
  reference written in this lane: K_z at R0 and z = 0.2, 0.5, 1.0, 1.5 kpc within 1 %.
- **K4, grid convergence.** McMillan row, both footings: every table entry with |g_z| or |g_R| at least 0.05 a0 changes by
  <= 1 % from the base grid to a grid twice as fine in both directions; doubling the outer radius changes them by <= 0.5 %.
- **K5, second program.** The record's own axisymmetric solver (PSR1's `solve` on its (R, z) grid, level f = 2, imported
  read-only; another method, another grid, another session) on the McMillan row: g_R and g_z at R 4 to 16 kpc (step 2),
  z 0.2 to 3 kpc (0.2, 0.5, 1, 2, 3) agree with mine within 2 % where |g| component >= 0.05 a0.
- **K6, line of sight.** a_los(l, b, d) = [g(X) - g(Sun)] . n, n the unit vector from the Sun to X, X = Sun + d n
  (PSR1's convention, Sun at (R0, 0, 0)). Checks: 0 at d -> 0 (|a_los| at d = 1e-4 kpc below 1e-3 of the value at 1 kpc);
  reversing n flips the sign; for the round Plummer sphere it equals the analytic value to 1e-6.

**Sabotage controls that must be seen to fail:** S1 mu -> 1 (Newton) fails K1; S2 mu -> x/sqrt(1+x^2) fails K1; S3 a0 doubled
fails K1; S4 line of sight with n reversed fails K6's analytic Plummer check. A sabotage that passes its check makes the
table NOT READY.

## 3. Words

**Field word, per footing: FROZEN TABLE READY** if K1 to K6 hold and S1 to S4 are all seen, the CSVs are written and their
sha256 printed in RESULT.md; **NOT READY** otherwise, with the failing check named.

**Shape word (task 4.3), the same for both footings unless the computations differ:**

- **SHAPE FIXED** if both hold: (a) the static equations of the action on record, for calm charge at rest over the threshold,
  reduce to one equation with a strictly monotone flux (the equation of section 1), so that for given ordinary matter and
  far field the solution is unique (the algebraic core of the monotonicity proved in Lean, the rest stated by hand and
  tagged so); and (b) COMPUTED: the density left over is not negative, in the sense that the summed negative cold mass in
  R <= 30 kpc, |z| <= 10 kpc is at most 1 % of the summed positive cold mass there, on every baryon row.
- **NO-SELECTION CARRIES OVER** if inside the action's own at-rest sector two static states with the same ordinary matter,
  the same far field and different cold shape exist (shown by a construction or a computation).
- **CANNOT TELL** if neither can be shown, or if (b) fails (the fixed field would need negative calm charge), the failing
  region named.

Sub-word, if SHAPE FIXED, from s = Delta g_z / Delta g_R at (R0, 1.1 kpc), Delta = total minus Newton of the baryons
(a round cold cloud gives s = z/R = 0.135): **ROUND** if s <= 0.20 on every row; **NOT ROUND** if s >= 0.35 on every row;
**BETWEEN** otherwise.

SHO24's hypotheses are set beside the proof, and the one that differs is named.

**What the fixed part fixes (printed, no vote):** at (R0, 1.1), (R0, 2.0) and over the table box, the share of g_z that is
the calm charge's (|Delta g_z| / |g_z|), and the spread of g_z over the five baryon rows. If the shape is fixed, nothing of
g_z rides on a free halo shape under the action at rest, and the open part is the baryons; the spread between the fixed
shape and form B's round reading RM-v (CFG553's definition, computed here as information) is printed as what a free shape
would move.

## 4. Deliverables

- `odf1_solver.py` (solver, checks, sabotages), `odf1_table.py` (tables), `ODF1_TABLE_canonical.csv`, `ODF1_TABLE_alt.csv`
  (R 4 to 16 kpc step 0.5, z 0 to 3 kpc step 0.1; g_z(-z) = -g_z(z)), `ODF1_LOS_canonical.csv`, `ODF1_LOS_alt.csv`
  (l every 30 deg, b in +-10, +-30, +-60 deg, d 0.25, 0.5, 1, 2, 3 kpc, rows inside the box only), all five baryon rows,
  columns total / Newton / cold / algebraic law.
- `ODF1.lean` and `ODF1_MUTATE.lean`: the law's inversion, the monotonicity inequality behind uniqueness (with its strict
  case), the deep and Newtonian bounds, the line-of-sight sign, the round cloud's s = z/R; every mutated copy must fail.
- RESULT.md with this file's sha256; DEPARTURES.md for anything changed after a number is seen (POST_HOC, cannot turn a word).
