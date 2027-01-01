# ODF1 result: under the action on record, at rest, the shape of the cold part off the disc is FIXED, and it is NOT ROUND. The field table is FROZEN TABLE READY on both footings

2026-12-31. [Page](FROZEN_CRITERIA.md) 2c6212a8cc, committed alone before any program; sha256 of the page
`d45531f13d30d4d41714325f433c13b0599703b8912f8a16e2437e5bd2d48260`. [Departures](DEPARTURES.md) D1 to D3. **Information only: adopts nothing, moves no gate word.**
kappa = 1/2, 5.41 and L* are FITTED. Footings canonical / alt, never pooled. Cold dark energy, never a particle.
**No pulsar, vertical-force or rotation-curve data were opened or graded. Nothing deposited.**

## The words

| | canonical | alt |
|---|---|---|
| **Shape (task 4.3)** | **SHAPE FIXED, NOT ROUND** | **SHAPE FIXED, NOT ROUND** |
| **Field table (task 4.4)** | **FROZEN TABLE READY** | **FROZEN TABLE READY** |

**In plain words.** With the action on record, calm charge at rest is held up by its own push, and then the whole field
obeys one equation with ordinary matter as its only source (AQUAL's, with mu(x) = x/(1+x) - eps). That equation has one
answer for given stars and gas, so the cold part has one shape, and nothing about it is left to choose. But the shape
it fixes is the flattened one that hugs the disc, not the round one that form B's round reading (RM-v) uses. So G16-P's
condition, "an equation of the record fixes the round reading's shape", is **not met** by this action: an equation now
fixes a shape, and that shape is not round. SHO24's NO-SELECTION does not carry over, because SHO24 treated the cold
charge as a test dust with no force of its own, and here it feels the push.

## 1. The equation and the solver (task 4.1)

    div[ mu(|grad Phi|/a0) grad Phi ] = 4 pi G rho_b,   mu(x) = x/(1+x) - 0.003 min(1, (x/0.08)^2),   g = -grad Phi

axisymmetric, no spherical assumption; rho_b = McMillan 2017 (thin and thick discs, bulge, HI, H2; the copy on record in
PSR1's `psr1_field.py`) as the primary row, and PSR1's four halo-free MWC1 census rows (low, middle1, middle2, high) as
the bracket. Zero new numbers. R0 = 8.122 kpc, Sun in the plane.
Solver [`odf1_solver.py`](odf1_solver.py), written here: finite volumes on a spherical grid (ln r, latitude), 507 x 89
cells, r from 1e-3 to 4000 kpc, first latitude step 16 pc at R0, Picard on mu with sparse LU, tolerance 1e-7.

| check (frozen line) | canonical | alt |
|---|---|---|
| K1 Plummer 1e10 Msun, r 1-50 kpc (1 %) | 4.5e-4 | 4.3e-4 |
| K1 Plummer 1e12 Msun, Newtonian (1 kpc) and deep (50 kpc) sides (1 %) | 4.4e-4 | 4.2e-4 |
| K2 thin Kuzmin disc, exact curl-free answer, R 2-20, z 0.3-5 (2 %) | 3.3e-4 (angle 1.3e-4 rad) | 3.1e-4 (1.3e-4 rad) |
| K3 Newton, exponential disc K_z at R0 against a Hankel reference (1 %) | 1.3e-3 | (Newton, one value) |
| K4 grid twice as fine, every table component >= 0.05 a0 (1 %) | 9.4e-3 | 9.5e-3 |
| K4 outer radius doubled (0.5 %) | 1.3e-4 | 1.3e-4 |
| K5 the record's own solver (PSR1, (R, z) grid, f = 2), eps 0 on both sides (2 %) | 5.3e-3 (4.6e-3 with my eps 0.003) | 5.3e-3 (4.8e-3) |
| K6 line of sight: 0 at d -> 0; frozen projection on the analytic round field (1e-6) | 2.7e-4; 0 | same program |

Sabotages, all seen to fail ([outputs](odf1_checks_SABOTAGE_S1.out)): S1 mu = 1 (K1 off by 93 %), S2 mu = x/sqrt(1+x^2) (21 %),
S3 a0 doubled (39 %), S4 line of sight reversed (K6 off by 2.0). K4's largest change (9.4e-3, near its line) is g_z at R = 16 kpc, z = 0.1 kpc, inside the gas layer where the latitude
step is 32 pc; at z >= 0.5 kpc every change is 6e-4 or less, g_R 3e-4 or less everywhere ([`odf1_k4_where.out`](odf1_k4_where.out), D3).
Read the entries at z = 0.1 and 0.2 kpc beyond 12 kpc with a grid error near 1 %.

## 2. The field off the disc (task 4.2)

Tables: [`ODF1_TABLE_canonical.csv`](ODF1_TABLE_canonical.csv), [`ODF1_TABLE_alt.csv`](ODF1_TABLE_alt.csv): R 4 to 16 kpc
(step 0.5), z 0 to 3 kpc (step 0.1), g_z(-z) = -g_z(z), five baryon rows, in m/s^2: total, Newton of the baryons, the calm
charge's part (total minus Newton), the algebraic law nu(|g_N|/a0) g_N, and form B's round reading RM-v (information).
Lines of sight: [`ODF1_LOS_canonical.csv`](ODF1_LOS_canonical.csv), [`ODF1_LOS_alt.csv`](ODF1_LOS_alt.csv), l every 30 deg,
b +-10, +-30, +-60 deg, d 0.25 to 3 kpc, same columns.

    FROZEN:  a_los(l, b, d) = [ g(X) - g(Sun) ] . n,   n = (-cos b cos l, cos b sin l, sin b),   X = Sun + d n,   Sun = (8.122, 0, 0) kpc

| file | rows | sha256 |
|---|---|---|
| ODF1_TABLE_canonical.csv | 3875 | `106e57863c5513e1c0fe7ff9bab19046d34d3ae4d8816016bcc870b3f2754138` |
| ODF1_TABLE_alt.csv | 3875 | `d678bc998865fc0513edbf525cda07ac93505744472d5211f7f3661beb7305ec` |
| ODF1_LOS_canonical.csv | 1800 | `4c07bcdbd6011cbfca81e99ed8699eab8d836cb6f86130ebf8b300cf0c6d3fa3` |
| ODF1_LOS_alt.csv | 1800 | `e1d7142b4a49a49d6a9791a076f80ffb69db8fda5c0db9b1d14fca8bd6ca8138` |

At the Sun's radius (numbers in [`odf1_table.out`](odf1_table.out)), K_z/(2 pi G) in Msun/pc^2:

| row | z = 1.1 kpc: action at rest, can / alt | baryons alone | RM-v, can / alt | calm charge's share of g_z, can / alt |
|---|---|---|---|---|
| McMillan 2017 | 92.7 / 97.3 | 62.0 | 74.9 / 76.3 | 0.33 / 0.36 |
| low | 72.6 / 77.4 | 36.9 | 45.1 / 46.0 | 0.49 / 0.52 |
| middle1 | 71.1 / 75.3 | 41.3 | 50.9 / 52.0 | 0.42 / 0.45 |
| middle2 | 84.6 / 89.4 | 51.1 | 62.7 / 64.0 | 0.40 / 0.43 |
| high | 85.2 / 89.6 | 55.1 | 67.4 / 68.8 | 0.35 / 0.39 |

On the four census rows these are SHO24's A1 numbers again (its 70.8-84.9 / 75.0-89.3), by another program: SHO24's
"standing clock" case is exactly the action on record at rest. The field in the box is 0.46 a0 or more everywhere, far
above the threshold pull (0.074 a0), so the taper of eps never acts there. eps = 0 beside: it moves the table by 0.43 % (canonical) and 0.45 % (alt) at most.

## 3. Does the action fix one shape? (task 4.3)

**The argument.** (i) At rest the push balances gravity on every calm bit, exactly (LCC8 V8), and the flux starts on calm
charge alone (V7); LCC8 V5 derives the law from the whole action for a body at rest of any shape, and THE_WHOLE_THEORY
section 4 writes it as the equation of section 1 with ordinary matter as its only source. (ii) If two fields a, b solve it
with the same rho_b and the same far field, one integration by parts (by hand) gives the integral of
(mu(|a|)a - mu(|b|)b).(a - b) = 0. (iii) That integrand is >= 0 everywhere and is 0 only where a = b: **PROVED** in Lean
(`flux_monotone`, `flux_monotone_strict`, from `flux_scalar_strict`: x mu(x) = x^2/(1+x) strictly increasing). So the
total field is unique, and the cold density rho_cold = -div g/(4 pi G) - rho_b with it. (The eps term keeps x mu(x)
increasing above x ~ 0.002; checked by the program's bisection, not in Lean.)
(iv) **COMPUTED:** the density left over is not negative: in R <= 30, |z| <= 10 kpc the negative cold mass is at most 5e-14 of the
positive one (round-off) on all five rows and both footings, and on the McMillan row (canonical) not one of the 45,123
cells of the whole grid is negative; on all ten, at most 2 cells, at 2e-13 of the largest ([`odf1_positivity.out`](odf1_positivity.out)). So calm charge can
supply the fixed field everywhere; near the Sun it is 0.058 Msun/pc^3 on the McMillan row (canonical), falling slowly
with height, as MWF1 and the record have it (0.056 / 0.064).

**The shape.** s = Delta g_z / Delta g_R at (R0, 1.1 kpc), the calm charge's pull upward over its pull inward:

| row | McMillan | low | middle1 | middle2 | high | a round cloud (RM-v) |
|---|---|---|---|---|---|---|
| s, canonical | 0.473 | 0.868 | 0.559 | 0.601 | 0.485 | 0.135 |
| s, alt | 0.473 | 0.869 | 0.559 | 0.601 | 0.485 | 0.135 |

Every row is above the frozen 0.35, so **NOT ROUND** (at 2 kpc: 0.59 to 0.96).

**Which hypothesis of SHO24 differs.** SHO24's A2/A3 rest on P-DUST and P-PASS: the cold component is a pressureless test
dust moving with the falling clock, with no force but gravity (at its adopted clock mass its pressure acts over 3e-6 kpc,
"none in a galaxy"); then any axis ratio q is a steady state at the same charge (`invariant_steady`, `every_axis_ratio`).
In the action on record calm charge is **not a test dust**: at rest it carries the push, which balances gravity bit by
bit (V8) and whose flux it sources (V7). That is a force that depends on where the charge sits, so the charge's place is
tied to the field, as in SHO24's own mutation B1 ("pressure fixes shape"), but through the flux rather than a local
pressure; and the result is SHO24's A1, the one shape SHO24 found fixed. So the drop is P-DUST: the calm charge feels a
force of its own. NO-SELECTION carries over only to charge that is not at rest (see the limits).

**How much of G16's observable it fixes.** Under the action at rest, all of it, given the stars and gas: no halo shape is
free. The calm charge makes 33 to 49 % (canonical) and 36 to 52 % (alt) of g_z at (R0, 1.1). What stays open is the
ordinary matter: over the five rows K_z/(2 pi G) at 1.1 kpc spans 71.1 to 92.7 (canonical) and 75.3 to 97.3 (alt). What a
free shape would move, for comparison: the round reading RM-v sits 19 to 38 % (canonical) and 21 to 41 % (alt) below the
fixed field in g_z at (8 kpc, 1.1 kpc), 12 to 32 % at 2 kpc.

## 4. What this means for G16-P (no vote; Carl decides)

- G16-P asks for an equation of the record that fixes **the round reading's** shape. The action on record fixes a shape,
  and it is the flattened one (PRX1's "PD / exact field" reading, which PSR1 graded and MWF1 fitted), not RM-v. **So the
  route to PASSES through a blind grade of the round reading does not open with this action.**
- Whether a blind grade of the fixed (exact-field) shape on new data D16 could itself count under G16-P is a reading of
  the decision that is Carl's, not this lane's. The table here is what such a grade would read, frozen now.
- The Milky Way failure on record (MWF1, calm charge on the disc) is the same shape; this lane does not grade it again.

## 5. Lean

[`ODF1.lean`](ODF1.lean): 11 theorems, exit 0, axioms propext, Classical.choice, Quot.sound only
([`ODF1_lean.out`](ODF1_lean.out)): the law's inversion, the calm charge's pull a0 g/(a0 + g), x mu(x) strictly increasing,
the monotonicity inequality behind uniqueness and its strict case, both limits (g >= g_N, g^2 >= g_N a0,
g <= g_N + sqrt(g_N a0)), the line-of-sight sign and zero, the round cloud's s = z/R (0.135 at the Sun), the split.
[`lean_mutate.py`](lean_mutate.py): 11 altered statements, each alone in [`ODF1_MUTATE.lean`](ODF1_MUTATE.lean), all 11
refused ([`ODF1_MUTATE_lean.out`](ODF1_MUTATE_lean.out)). Lean certifies the algebra; the step from the integrand to the
integral (integration by parts with the far field fixed) is by hand.

## 6. Tags

- PROVED (Lean 4, 0 sorry): section 5.
- COMPUTED (scripts below, sha256 in `SHA256SUMS`): the tables, K1 to K6, positivity, s, shares.
- By hand: the integration by parts; that eps keeps the flux monotone; quoted from the record, not redone: LCC8 V5, V7, V8,
  THE_WHOLE_THEORY section 4.
- POSTULATED by the record: the action; that calm charge comes to rest (touches, about 40 million years).
- FITTED: kappa = 1/2, 5.41, L*; the baryon rows come from published models and MWC1's census, not fitted here.

## 7. Limits

- **At rest only.** The shape is fixed for calm charge at rest. Charge in motion, or past the threshold (ordinary falling
  cold matter), is not covered; there SHO24's NO-SELECTION can still hold. That the Milky Way's charge is at rest is the
  record's postulate, not shown here; as on record the action breaks in motion (CLO1).
- **Enough charge.** The law needs cold mass a0/g times the ordinary mass; in the box g >= 0.46 a0, so a region that brought
  a few times its ordinary mass suffices there. The amount itself is history, not fixed by the action.
- **Far side not modelled:** the threshold edge (about 100 kpc and beyond), the Milky Way's external field and the LMC are
  left out. In the box the pull is 0.46 a0 or more, against external pulls of about 0.01 to 0.03 a0; estimated, not computed.
- One program for the tables (K5 is the record's solver, not a blind one), one grid family; the shape word rests on a proof
  and the positivity count, not on the grid.
- No data graded; no comparison with any pulsar or vertical-force value was made.

## Files

[`FROZEN_CRITERIA.md`](FROZEN_CRITERIA.md), [`DEPARTURES.md`](DEPARTURES.md), [`odf1_solver.py`](odf1_solver.py),
[`odf1_checks.out`](odf1_checks.out), `odf1_checks_SABOTAGE_S{1..4}.out`, [`odf1_table.py`](odf1_table.py),
[`odf1_table.out`](odf1_table.out), [`odf1_table.json`](odf1_table.json), [`odf1_k4_where.py`](odf1_k4_where.py),
[`odf1_k4_where.out`](odf1_k4_where.out), the four CSVs, [`ODF1.lean`](ODF1.lean), [`lean_check.py`](lean_check.py),
[`lean_mutate.py`](lean_mutate.py), Lean outputs, `SHA256SUMS`.
