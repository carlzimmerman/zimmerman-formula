# SWE1 frozen criteria: the no-go's supply leg in the actual external field

2026-12-08, 15:06 UTC. Committed alone, before any SWE1 script or number. Opened on Carl's words in the coordinating
chat, 2026-12-08 about 14:35 UTC: "Yes, lift the cap and take G0b". kappa = 1/2 and 5.41 FITTED. Footings canonical
a0 = 9.3603e-11 / alt 1.1312e-10 m s^-2, never pooled. Cold dark energy is a gravitating field component, never a
particle. **Information only. Adopts nothing. Changes no gate word. G0b stays FAILS whatever this lane finds.**

## 1. Why this lane, and what it cannot do

G0b fails because rules 5 and 6 are not solutions of form B's action. The no-go behind it
(`closure_2026_11_24/NOGO1_counted_once_halo_no_go/THEOREM.md`) has five routes, C1 to C5. Its scope (H12) is an
isolated, spherical galaxy. Route C2, "the unbounded halo is unaffordable", compares the law's charge carried to
turnaround, 84-232 (canonical) / 92-255 (alt) M_b, with the supply 59.49 / 59.50 M_b, and fails in 12 of 12 cells on
each footing.

A galaxy is not isolated. In an ambient field the law's halo stops growing (the external field effect). A read-only
inventory of the record made today (paths `closure_2026_11_1*`, `closure_2026_11_2*`, `closure_2026_12_0*`,
`particle_path_a`) found no lane that compares the law's charge in an ambient field with the supply. EFG1
(`closure_2026_12_08/EFG1_external_field_on_g11a/`, origin 7e7dc56105) has the enclosed-mass route and its far-field
check, used there for lensing only.

**This lane tests route C2 alone, with the galaxy in the field it actually sits in.** It cannot touch:
- C3, delivery. The record's bound stands: with the law on, a seeded patch turns around 2.0 M_b (CSD1 section 2b),
  against 5.78-21.41 / 6.39-23.58 M_b needed inside R_k. This is G0b's deciding number.
- C5 and CKC1's lemma U1 (the key, and the cost of the switch).
- C1 and C4, except for the positivity row in section 4.
- Rule 6 as adopted. There the clock stands only inside R_3. Here the clock is taken to stand out to turnaround,
  which is NOGO1's own reading of route C2 and the largest region NED4's gate allows
  (`closure_2026_11_20/NED4_overdensity_reaudit/RESULT.md` section 2: the standing region may not reach past
  turnaround).

## 2. Setting (all fixed here)

- Units: accelerations in a0, radii in r_M = sqrt(G M_b / a0), masses in M_b. In these units the result does not
  depend on M_b or on the footing's a0. The footing enters through the supply, the cells' x_ta and the Milky Way's
  field.
- The law: nu(y) = 1/2 + sqrt(1/4 + 1/y), i.e. g^2/(a0 + g) = g_N.
- Ambient field: uniform. The ACTUAL external acceleration is e (in a0). Inside the kernel it enters as
  e_N = e^2/(1 + e), the solution of nu(e_N) e_N = e for this law (decision 2026-11-12, actual-field reading:
  "With another kernel, solve the same equation with that kernel").
- Field equation in the ambient field: QUMOND's, as EFG1 graded it (form B's six rules state none). Point-mass
  baryons.
- Enclosed charge by Gauss's law, exact for the spherical average:
  Q(<x; e) = (x^2 / 2) Int_{-1}^{1} [nu(s) - 1] (1/x^2 - e_N mu) dmu, s = sqrt(1/x^4 + e_N^2 - 2 e_N mu / x^2).
- Saturated total (x -> infinity): X_tot(e) = nu_e (1 + L_e/3) - 1 with nu_e = (1 + e)/e and L_e = -1/(2 + e),
  i.e. X_tot(e) = (1 + e)(5 + 3e) / (3 e (2 + e)) - 1.
- Charge density (for the positivity row), away from the origin:
  rho = [|nu'(s)| s / (4 pi x^3)] (3 c^2 - 1), c = (g_N . r_hat)/s = (e_N mu - 1/x^2)/s. It is negative between
  mu_- and mu_+ = [2/x^2 -+ sqrt(3 e_N^2 - 2/x^4)] / (3 e_N), which exist for x^2 >= sqrt(2/3)/e_N.
  B_+(<x; e) is the integral of the positive part, B_-(<x; e) of the negative part; Q = B_+ + B_-.

## 3. Inputs read from the record (read only)

| input | value | source |
|---|---|---|
| supply X_s | 59.49 (canonical) / 59.50 (alt) M_b | NOGO1 item N12 (TDK1) |
| cells and x_ta | 12 per footing: log M_b 9.4 / 10.45 / 11.5, z 0 / 0.3, k 2 / 3 | `closure_2026_11_22/HRE1_held_region_edge/hre1_numbers.json`, field `x_ta` |
| field galaxies' actual field | 0.01 to 0.02 a0 | `closure_2026_11_19/EFR1_external_field_rule_search/RESULT.md` line 90 |
| the Milky Way's actual field | 1.191e-12 m s^-2 (hunt item 81, read as the actual acceleration), so e = 0.012724 (canonical) / 0.010529 (alt); the script computes e from the two a0 | decision 2026-11-12 (`campaign_fresh_gravity/OWNER_DECISION_2026-11-12_EXTERNAL_FIELD_READING.md`) |
| known answer | M_eff 42.5384327837217 M_b at x_R of EFG1's K1d (g_ext 0.02) | `closure_2026_12_08/EFG1_external_field_on_g11a/efg1.json` |

The cells' x_ta were computed without an ambient field and are used as they stand (limit 3 in section 7).

## 4. What is graded

**Primary fields, per footing:** e = 0.01, e = e_MW (0.012724 / 0.010529), e = 0.02. Information fields: 0.0033,
0.005, 0.03, 0.05.

**W1, the supply leg (per footing).** For each of the 12 cells and each primary field, the cell is MET if
Q(<x_ta; e) <= X_s.
- **SUPPLY WALL STANDS IN THE ACTUAL FIELD**: no cell is MET at any primary field.
- **SUPPLY WALL REMOVED IN THE ACTUAL FIELD**: every cell is MET at every primary field.
- **SUPPLY WALL DEPENDS ON THE FIELD**: anything else. Then report, per cell, e* with Q(<x_ta; e*) = X_s, and the
  count of cells MET at each primary field.
- **NOT EVALUABLE**: any control in section 5 fails.

**W2, positivity (per footing), graded at e = 0.02 only.** NOGO1's H5 asks only that the dust part is non-negative,
which Q alone satisfies with no dust. Form B's G8 package asks more: the clock's charge itself non-negative (SFR1 A4's
flag). Then the lobes of negative charge must be covered by dust, and the budget is B_+.
- **NON-NEGATIVE BUDGET MET**: every cell MET for W1 at e = 0.02 also has B_+(<x_ta; 0.02) <= X_s.
- **NEEDS NEGATIVE LOBES**: some cell is MET for W1 at e = 0.02 but has B_+ > X_s.
- **NOT APPLICABLE**: no cell is MET for W1 at e = 0.02.

**Information rows (no word).**
- X_tot(e) at every field, and the saturated e* with X_tot(e*) = X_s.
- Under NOGO1's own hypothesis H3 the polarisation is slaved to the total field (the Bekenstein-Milgrom form), not
  to the Newtonian one. Its saturated total in a dominant ambient field is, for this law,
  X_H3(e) = arcsin(1/sqrt(2 + e)) (1 + e)^{3/2} / e - 1. Reported at every field with its own e*. The enclosed
  charge at x_ta is not computed for that form.
- The negative charge B_-(<x_ta; e) and the fraction of the outermost shell that is negative.

## 5. Controls

| id | control | line |
|---|---|---|
| K0a | e = 0: Q(<60) against RRG1's X(60.00) = 59.5021; Q(<x_ta; 0) against (sqrt(1 + 4 x^2) - 1)/2 in all 24 cells | 1e-4 absolute; 1e-9 relative |
| K0b | EFG1's K1d: 1 + Q(<x_R; 0.02) against 42.5384327837217 | 1e-6 relative |
| K1 | far field: Q(<1e4/e; e) against X_tot(e) at the three primary fields, both footings | 1e-5 relative |
| K2 | Gauss route against the volume integral: B_+ + B_- against Q(<x_ta; e) in 3 cells per footing at e = 0.02 | 1e-4 relative |
| K3 | far shell's negative fraction against 1/sqrt(3) at x = 100/e | 1e-3 absolute |
| K4 | X_H3's closed form against direct quadrature of the flux integral | 1e-10 relative |
| KP | planted supply: set X_s to Q(<x_ta; 0.015) in one cell per footing; the solver must return e* = 0.015 | 1e-6 absolute |
| MUTATE | the Newtonian-source reading (e_N := e, the reading the 11-12 decision replaced), written to separate outputs | W1 must change |
| Lean | `SWE1.lean`: the closed forms (nu_e solves the law, L_e, X_tot), the saturated inequalities, the per-cell MET table and the word logic; exit 0. `SWE1_MUTATE.lean` with one planted false inequality; exit 1 | |

## 6. By hand, before any script (not blind)

The enclosed-mass formula and its far field are on the record (EFG1). From the closed form: X_tot = 83.3 at
e = 0.01, 65.4 / 79.1 at the Milky Way's field, 41.6 at 0.02; the saturated e* is about 0.0140, inside the record's
0.01 to 0.02. Under H3's form about 0.0132. So I expect W1 = DEPENDS ON THE FIELD on both footings, with every cell
MET at 0.02 and few or none at 0.01 (cells with small x_ta sit inside the takeover radius 1/e at 0.01, so some may
be MET there). For W2: the negative lobes hold about 0.385 nu_e |L_e| = 9.7 M_b per e-fold of radius at 0.02, so
B_+ is about 47 M_b at the smallest x_ta and about 56 at the largest. I expect NON-NEGATIVE BUDGET MET, close to
the line in the cells with the largest x_ta. The lane runs once.

## 7. Limits stated in advance

1. Route C2 only. G0b's deciding number is delivery (C3), which this lane does not compute.
2. The clock is taken to stand out to turnaround in the ambient field. Rule 6 as adopted does not say that, and
   no lane on record derives a standing clock there.
3. x_ta is the record's, computed with no ambient field. In a field the turnaround radius moves; not re-solved.
4. One uniform field per galaxy. The record has a quoted range for field galaxies and one value for the Milky
   Way, no field per cell.
5. QUMOND's field equation, point-mass baryons, spherical average. H3's form enters as a saturated total only.
6. The supply 59.49 / 59.50 rests on the retention 0.0909 (NOGO1 H6); it is taken as given.
7. Not blind: the formula and the by-hand numbers were known before freezing.

## 8. Files to come

`swe1.py`, `swe1.out`, `swe1.json`, `swe1_MUTATE.out`, `swe1_MUTATE.json`, `swe1_make_lean.py`, `SWE1.lean`,
`SWE1_MUTATE.lean`, `SWE1_lean.out`, `SWE1_MUTATE_lean.out`, `RESULT.md`.
