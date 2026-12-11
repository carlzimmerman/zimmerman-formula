# STV1 RESULT: a clock-velocity-keyed stiffness for the one-stiffness problem

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* stay
FITTED. The cold component is cold dark energy, a gravitating field component, never a particle. Footings canonical
a0 = 9.3603e-11 and alt a0 = 1.1312e-10 m/s^2, graded separately, never pooled. Criteria `FROZEN_CRITERIA.md`
(commit e09eac0d2b, committed alone before any script, theorem or number). Departures: `DEPARTURES.md`.
`rows:` = `stv1_rows.out`; `sym:` = `stv1_sympy.out`. mu_K/H = 1.72 is not used.

The object is an external model's proposal (graded as data): mu_K^2 -> mu_0^2 S(Delta_u) in (A)'s stiffness term,
Delta_u = -(n.u_m + 1), S = 1/(1 + (Delta_u/Delta_*)^p), p >= 2.

## The word

**VELOCITY KEY FAILS (R2 SPARC, R3 KiDS hosts / G11a line, R4 groups)** on both footings, in every frozen cell
(p in {2, 3}, Delta_* in {Delta(130 km/s), 1e-7, Delta(200 km/s)}), **FOR EVERY Delta_*, p (scan: 0 of 1086 points
per footing)** and **FOR EVERY ANTITONE S (Lean L3)**. Beside it: health **GHOST (R2, decoupling limit)**; PF1-PF3 pass.

In plain words: in action (A) the clock is held in every bound system and the cold carrier rides on it. So in the
KiDS host wells and in groups the gas has no bulk flow relative to the clock, Delta_u is about 0, and the key reads
"stiff" exactly where the record needs it soft. In SPARC discs the gas does move relative to the held clock, but the
slowest graded discs (59 / 62 km/s) move slower than the forest gas the proposal itself keeps stiff (80 km/s). Any key
that softens with relative speed must then soften the forest first. That holds for any decreasing S, so no choice of
p or Delta_* rescues it.

## 1. What velocity the clock has (decided from the record before any grade; criteria section 2)

| system | v_clock under (A) | Delta_u for the baryons | record basis |
|---|---|---|---|
| FLRW background, linear modes | cosmic (comoving) normal | 0 exactly (sym: S1) | QX17 section 1 |
| forest (IGM, z 2-3) | carrier / cosmic flow | gas peculiar motion about it; the proposal's 20-80 km/s used | BHS1 A2 Q2 |
| SPARC discs | held, galaxy rest frame | Delta(v_c), v_c 59-188 / 62-197 km/s (BTFR, 1e9-1e11 Msun) | BHS1 A1, A2 Q1 |
| KiDS host wells, groups, clusters (graded spans) | held, system rest frame | about 0 (pressure-supported gas; empty spans read Delta = 0) | BHS1 A2 Q1; P16 |
| Solar System | the Sun's held clock | <= Delta(48 km/s) | BHS1 A2 Q1 |
| the cold carrier itself | the clock | 0 identically (reading H0: the key is inert) | QX17 rho_Q; BHS1 A2 |

The proposal's own picture (clock = the CMB frame everywhere, 370 km/s for the Sun) contradicts BHS1 A2: a clock that
is not held relative to the body carries no law. It is graded beside as reading C, and it fails too.

## 2. Rows, reading H (cell p = 2, Delta_* = 1e-7 shown; rows: section "Reading H")

| row | record bound (per Mpc) | binding Delta | mu_0 allowed, canonical | mu_0 allowed, alt | with R1 |
|---|---|---|---|---|---|
| R1 forest | mu_eff >= 17.02 | Delta(80) = 3.56e-8 | >= 19.18 | >= 19.18 | anchor |
| R0 z 3400 | >= 198.25 / 198.24 | 0 | >= 198.2 | >= 198.2 | PASSES |
| R2 SPARC | <= 7.08 / 5.62 | Delta(59.4) / Delta(62.2) | <= 7.352 | <= 5.881 | **FAILS** |
| R3 KiDS hosts (G11a line) | <= 1.00 / 0.765 | 0 | <= 1 | <= 0.765 | **FAILS** |
| R4 groups | [0.912, 1.514] / [0.759, 1.380] | 0 | [0.912, 1.514] | [0.759, 1.38] | **FAILS** |
| R5 clusters / G13a (X-COP) | no value on record (MK1 row 3) | 0 | none | none | not passable by any mu_eff |
| R6 Solar System / Mars | <= 6.22e3 / <= 1.417e5 | 0 | <= 6220 / <= 1.417e5 | same | PASSES |

- All six frozen cells: empty on both footings; the joint interval is [198.2, 1] canonical, [198.2, 0.765] alt in each
  (rows: Reading H). The same three rows fail with R1 in every cell and at every scan point.
- Beside (rows): the forest floor at FRS1's 30 or 100, and the KiDS line at 0.3149 (uncapped) or 0.063 (AeST): still
  0 of 6 cells.
- L3 applies to all three failing rows on both footings (rows: "L3"): Delta_soft (0, or Delta(59.4) = 1.96e-8 /
  Delta(62.2) = 2.16e-8) <= Delta(80) = 3.56e-8 with the soft bound below 17.02. Lean `kids_vs_forest`,
  `groups_vs_forest`, `sparc_vs_forest` state these instances for every antitone S.

## 3. Readings beside (set no word)

| reading | canonical | alt | rows failing with R1 in every frozen cell |
|---|---|---|---|
| K (velocity dispersion counted) | 0 of 6 cells; scan 0 of 1086 | same | R2, R3, R4 (scan: R2, R4); L3 applies to R2 (59.4 / 62.2 < 80 km/s) |
| C (CMB frame everywhere, the proposal's picture) | 0 of 6; scan 0 | same | R2, R3, R4 |
| B (the brief's rows: galaxies 50-300 km/s stiff >= 198, KiDS 400-1200 soft <= 1.00 / 0.765) | 0 of 6; scan 231 of 1086 | 0 of 6; scan 230 | none pairwise; empty jointly |

Reading B opens only at p >= 10 in the scan. For p = 2, 3, Lean `brief_reading_empty` proves it empty for any Delta_*
(Delta(400)/Delta(300) = 1.77777882 <= 1.78, and the step needs r^p >= 198). The record does not use reading B:
198.25 is the z 3400 background floor (MK1 row 1), which the key meets automatically (Delta = 0 on FLRW), and the
record's galaxy row is SPARC's upper bound (MK1 row 5). DSC1's row 28 already flagged "198 at galaxy density" as an
erratum candidate.

## 4. Preferred-frame checks and health

| check | result | word |
|---|---|---|
| PF1 alpha1, alpha2 (effective, mu_0^2 r^2 max dS/dDelta) | H: 7.4e-12 / 9.0e-13 at mu_0 2.512e4; 2.4e-10 / 2.9e-11 at 1.417e5. C: 7.9e-13 / 9.5e-14; 2.5e-11 / 3.0e-12. Bounds 3.3e-5 / 1.6e-9 | PASSES |
| PF2 Mars, Cassini, G1 | Mars binds at mu_eff <= 1.417e5 (HCK1): under H, S(Delta <= Delta(48)) ~ 1, so this is mu_0 <= 1.417e5, compatible with R1. No derivative of the metric enters L_stiff (sym: S3, S7): Cassini gamma - 1 = 0 and G1 carried from HCK1 | PASSES (carried) |
| PF3 GW speed | L_stiff holds no derivative of h_ij (sym: S7, False); the only h^2 term is mass-like, proportional to V_x^2 V_y^2 mu_0^2 q^2 S'. c_T = 1 | PASSES |
| second-order system | only first derivatives of tau appear (sym: S3), so the Euler-Lagrange order is 2 | PASSES |
| clock kinetic sign | pi_t coefficient mu_0^2 S/K > 0 (sym: S5; Lean `clock_coeff_pos`). Neon's literal sign gives -mu_0^2 S/K: a clock ghost (sym: S6) | PASSES in reading M |
| matter kinetic sign (decoupling limit) | the term lowers the matter inertia by (mu_0^2 q^2/2K) S'(Delta) transverse (S' < 0, Lean `Sx2_neg`) and by (mu_0^2 q^2/2K)(S_x + 2x S_xx)/Delta_* along v (negative on (0, 3/4] for p = 2, Lean `f2_neg`). At SPARC 1e9 (v_c 59.4 / 62.2, rho_b 4.20e-28 kg/m^3, q = v_c^2/c^2, mu_0 the least R1 allows) the smallest Hessian eigenvalue is -30 to -953 rho_b canonical and -45 to -1244 rho_b alt over the six cells | **GHOST (R2)** |
| beside: forest point (v 80, rho_b 1.134e-27, q from rho_Q) | smallest eigenvalue +0.33 / +0.19 rho_b (p = 2 / 3) | no ghost there |

The clock current: J^x is proportional to S'(Delta) q^2 v (sym: S4). For steady axisymmetric rotation its divergence
is 0, so a held rotating disc stays a clock solution. The charge gains a matter-driven flux, as in TKS1's theta key.

## 5. The proposal's claims, one by one

| claim | finding |
|---|---|
| Delta_* ~ 1e-7 separates the forest (20-80 km/s) from the KiDS wells (400-1200 km/s) | The record's KiDS host row is 1e10-1e12 Msun baryonic hosts (v_c 106-334 / 111-350 km/s), not 400-1200, and under (A) their gas does not flow relative to the held clock (Delta ~ 0). With the proposal's own velocities (K1) the key separates in 5 of 6 cells. With the record's it separates in 0, for any S |
| no curvature, c_T = 1, no V4K2 instability | c_T = 1 holds (PF3). The V4K2 instability was not regraded. A new instability appears instead: a matter-sector ghost in low-density held discs (section 4) |
| Delta_u = 0 on FLRW: BBN, CMB and linear modes untouched | Holds (sym: S1; Lean `delta_comoving`, `S_hasDerivAt_zero`). It is also why R0 is free. But "untouched" carries over to bound systems: wherever the matter co-moves with the held clock, S = 1 |
| conserved stress from an action | Total stress is conserved (diffeomorphism-invariant action), but matter alone is not: it now exchanges momentum with the clock via J (sym: S4) |

## 6. Controls

| control | result |
|---|---|
| K0 | Delta(80) = 3.5605e-8, relative offset from v^2/2c^2 5.6e-8 (as (3/4) beta^2); S(Delta_*) = 1/2; v_c(1e11) canonical 187.74 km/s (hand 188 +- 1). PASS |
| K1 (known PASS) | the proposal's own picture: 5 of 6 cells non-empty on each footing. The grader can say PASS |
| MUTATE (S = 1, key off; `stv1_rows_MUTATE.out`) | K1 falls to 0 of 6 on both footings: **BITES** (one-sided line, from >= 1 to 0) |
| SI check (`stv1_si_check.out`) | R1 vs R2 at p = 2, Delta_* = 1e-7, canonical, recomputed in 40-digit decimals with no shared code: 19.1776288826 vs 19.177628891891, 7.3522105890 vs 7.352210587732; relative 4.8e-10, 1.7e-10 (line 1e-9). PASS |
| Lean (`stv1_axioms.out`) | 21 theorems, every one on propext, Classical.choice and Quot.sound only, 0 sorryAx, 0 errors / warnings. Built standalone (lean -R), no lakefile edit |
| Lean MUTATE twin (`stv1_mutate_lean.out`) | L3 reversed and S'(0) = 0 at p = 1: 3 errors, exit 1. FAILS AS REQUIRED |
| peak memory | row grader 81 MB; Lean build 3.1 GB (2 threads) |

## 7. Lean (`STV1.lean`)

- L1: `delta_comoving`, `delta_rest_frame`, `delta_nonneg`.
- L2: `S_pos`, `S_hasDerivAt_zero` (p >= 2), `S_antitone`.
- L3: `no_velocity_key`, `no_mu0`, `kids_vs_forest`, `groups_vs_forest`, `sparc_vs_forest`.
- L4: `ratio_floor`, `brief_reading_empty`.
- L5: `clock_coeff_pos`, `S2_deriv`, `S2_deriv2` (derivatives proved), `f2_formula`, `Sx2_neg`, `f2_neg`, `f2_pos`,
  `transverse_ghost`.

## 8. Limits

- Reading H rests on the record's statement that the clock is held in bound systems (BHS1 A1/A2, P16) and that the
  cold carrier rides on it. If a future action lets the clock stream through bound systems, the grade changes. Even
  then, readings C and K also fail here.
- The forest's relative velocity is the proposal's number. The record has none. Under L3 the KiDS and groups rows
  fail for any forest Delta > 0.
- The health line is the decoupling limit (gravity off) at one frozen point, with q = v_c^2/c^2 as the smallest
  held-zone estimate. It is not a full Hamiltonian analysis with (A)'s P sector. It does not change the word, which
  the rows already set.
- Clusters / G13a: the record has no stiffness value that passes X-COP, so this key cannot pass it either. G11a has
  no stiffness line of its own beyond MK1 row 6. Its W1 statistic was not rerun.
- Information only. Nothing is adopted. No gate word changes.

## What the record already had, and what is new

Already on record: OSP2 closed density keys; TKS1 closed a key on the clock's expansion (charge flux, short-wave
instability); SS2, AKD1, TDK1 and TK1 closed virial, acceleration, tidal and expansion keys; BHS1 A2 named the clock's
velocity field relative to the system as the open datum.

New here:
- The relative-velocity key is graded on the record's own clock field.
- Because the record holds the clock in bound systems, the key reads Delta ~ 0 in the wells that must be soft.
- A data-independent Lean statement (L3): a velocity key needs every soft site to move faster, relative to its clock,
  than every stiff site. Three record rows violate this.
- A matter-sector ghost of the term in low-density held discs.
