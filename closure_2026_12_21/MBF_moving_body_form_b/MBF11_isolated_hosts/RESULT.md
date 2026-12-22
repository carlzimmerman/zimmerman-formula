# MBF11 (part B, open lane): do the galaxies the hosted result calls hosts lose their charge too?

Contract: Part B of `../FROZEN_CRITERIA_START_AND_ISOLATED_ADDENDUM.md` (frozen at 5db076a1ab). Criteria: `CANDIDATES.md`
(a6a07ce809, committed alone before any number). Departures: `DEPARTURES.md`. Information only. It adopts nothing and moves
no gate word; the rows keep their grading. mu_K = 0, the version in which the action delivers the law; form B at P9 is
not evaluated (there the placement is by rule). kappa = 1/2, 5.41 and L* are FITTED. Footings are never pooled. The
charge is cold dark energy, never a particle.

## 0. The answer

- **Analytic word: PUSH-EQUALS-EFE.** A galaxy falling freely in the field of distant structure feels a push on its
  charge, relative to its stars, equal to grad Xi_ext: the same vector whose size enters the law as the external field.
  It holds for a distant source whose charge is held at the galaxy and for one whose charge is not, in every regime of
  the hold equation.
- **Lane words (B3), from the bound:**

  | reading of the external field | canonical | alt |
  |---|---|---|
  | (i) Chae's field as a Newtonian source | ISOLATED-EXPOSED (66) of 109 | ISOLATED-EXPOSED (68) of 109 |
  | (ii) Chae's field as the actual field; the Milky Way graded here | ISOLATED-EXPOSED (0) of 109, by two Milky Way tracer sets | ISOLATED-EXPOSED (0) of 109, by the same two sets |
  | (iii) baryons-only source (KT2017 group proxy) | ISOLATED-EXPOSED (57) of 137 | ISOLATED-EXPOSED (62) of 137 |

- **The calibration (B-3, information) does not support the bound at the Milky Way's graded field.** Bodies released at
  1.191e-12 m/s^2 keep their charge: f stays between 0.89 and 1.05 out to 3 r_X for 18.8 Gyr (Milky-Way-like) and
  5.2 Gyr (dwarf), on both footings. Word: **SCALING-FAILS, the charge is kept.** The reason is U1 T3, now checked in the run:
  at x_e = 0.011 to 0.013 the held charge is 56 to 67 times the stars, so the whole unit falls at about 1/57 to 1/68 of
  g_X, and the stars stay inside their charge. With the stars forced to fall at g_X (no back-reaction) the same body
  drains, faster and deeper than the bound. So on reading (ii) the B-2 bound **overstates** the exposure: the two
  Milky Way tracer sets that make the word are not drained in the calibration.
- At the median SPARC field of reading (i) (x_e 0.076 to 0.083, held charge 8 to 9 times the stars) the charge does
  drain beyond r_X, 1.7 to 2.3 times slower than the bound (information runs, section 3). Every galaxy counted under (i)
  and (iii) drains within 3 Gyr by the bound, so a drain twice as slow leaves those 10 Gyr counts unchanged.
- What none of this does: it does not say form B keeps or loses the law in motion. It moves no gate word.

## 1. B-1, the push (`mbf11_analytic.py`, `MBF11.lean`)

The force law (V3_FULL_PICTURE lines 53-56): a charge element accelerates at grad Xi - grad phi, a baryon at -grad phi.
The premise of the addendum: at release the stars' centre of mass falls at -grad phi_ext.

- A1. At one point the charge's acceleration relative to a baryon is grad Xi.
- A2. Split Xi = Xi_int + Xi_ext and phi = phi_int + phi_ext. With the galaxy's own part held (grad Xi_int =
  grad phi_int), the push on the charge relative to the stars' centre is grad Xi_ext.
- A3. Distant source with its charge held at the galaxy (Xi_ext = phi_ext + C): push = grad phi_ext. The distant source
  exerts no force on the charge itself (it is weightless, T3); it pulls only the stars.
- A4. Distant source whose charge is not held there (Xi_ext = phi_ext + s.x + C): push = grad phi_ext + s. It is still
  grad Xi_ext; it differs from the stars' external acceleration by s.
- A5. Far from the galaxy's own sources c(|grad Xi|) goes to c(|grad Xi_ext|), and |push| = |grad Xi_ext|: the push is
  the external field that enters the law.
- A6. The push contains no c and no a0, so the identity holds in every regime (exact, deep, Newtonian). The regime acts
  in the static law (A6b: Poisson minus hold is div[(1 - c) grad phi] = 4 pi G rho_b), not in the push.

Outside the identity, reported and not graded: tides across the galaxy; the back-reaction of a lagging charge on the
stars (B-3 measures it, and it turns out to decide the outcome at small x_e).

**Lean** (`MBF11.lean`, `compile.txt`): exit 0, no sorry, 16 theorems. Axioms: propext only for the five vector
identities; propext, Classical.choice, Quot.sound for the rest. Certified:
- the push identities in any additive group (`point_identity`, `push_is_grad_xi_ext`, `held_source`, `unheld_source`,
  `push_zero_iff`) and in norm (`push_norm`); the held-state law for any kernel (`held_state_law`);
- T3's fall rate g M_b / (M_b + M_tau) (`fall_rate`), and that with M_tau >= 55 M_b the unit falls at less than g / 50
  (`unit_slow`);
- the Milky Way chain with record numbers: the edge sqrt(G M / g_X) lies between 88 and 89 kpc (`mw_edge`); the drain
  reaches 363 to 364 kpc in 10 Gyr and 32 to 33 kpc in 3 Gyr (`mw_reach`); 100, 200 and 273 kpc are beyond the edge and
  drain within 10 Gyr (`mw_rows_exposed`), not within 3 Gyr (`mw_not_in_three`); the DR4 curve's last bin lies inside
  the edge (`mw_dr4_inside`).

**Mutation** (the push dropped from the charge's force law): the sympy check fails, exit 1, the push is [0, 0, 0] and
the word becomes PUSH-DIFFERS (`mbf11_analytic_MUTATE.out`). The Lean twin fails on all 11 mutated statements, exit 1
(`compile_MUTATE.txt`).

## 2. B-2, the bound (`mbf11_counts.py`, `mbf11_counts.out`)

Exposed: g_bar(R) below the cut and t_f = 2.3 sqrt(2 R / g_X) within the time, at the last measured radius. Upsilon
0.50 / 0.70. All known answers pass (175 rotmod files; census 6.6773e10 Msun against 6.6814e10; EFC1's actual fields to
4 decimals; 109 Chae rows; KT proxy 137 / 45 / 86, DEPARTURES 1; nu round trip 2e-16).

**SPARC, galaxies exposed (points beyond the exposed radius), out of those with a field on disk.** Missing: 66 for
Chae, 38 for the KT proxy.

| footing | reading | N | g_X, 10 Gyr | g_X, 3 Gyr | 4 g_X, 10 Gyr | 4 g_X, 3 Gyr | Q <= 2, i >= 30 (g_X, 10 Gyr) |
|---|---|---|---|---|---|---|---|
| canonical | (i) Newtonian source | 109 | 66 (453) | 66 (453) | 100 (1048) | 100 (1048) | 58 of 94 |
| canonical | (ii) actual field | 109 | 0 | 0 | 11 (46) | 9 (43) | 0 of 94 |
| canonical | (iii) KT proxy, Newtonian source | 137 | 57 (436) | 57 (436) | 118 (1432) | 118 (1432) | 34 of 79 |
| alt | (i) | 109 | 68 (503) | 68 (503) | 101 (1076) | 101 (1076) | 59 of 94 |
| alt | (ii) | 109 | 0 | 0 | 11 (46) | 9 (43) | 0 of 94 |
| alt | (iii) | 137 | 62 (481) | 62 (481) | 120 (1467) | 120 (1467) | 37 of 79 |

Information: Chae's noclu variant gives 11 / 13 (canonical / alt) under (i) and 0 under (ii); the KT proxy taken as the
actual field gives 7. Median pushes: (i) 7.8e-12 / 8.6e-12, (ii) 6.0e-13, (iii) 4.1e-12 / 4.5e-12 m/s^2. Under (i) and
(iii) the drain times at R_last are short, so the 10 and 3 Gyr counts agree.

**Milky Way** (census baryons; R_3 = 99.5 kpc under rule 6 stated beside). Graded reading (ii), g_X = 1.1913e-12 m/s^2,
the same on both footings:
- edge r_X = 88.3 kpc (94.7 with MB15 hot gas); the r_t / 2 edge 44.0 kpc. The drain reaches 363 kpc in 10 Gyr and
  33 kpc in 3 Gyr, so **nothing is exposed within 3 Gyr**.
- t_f: 4.9 Gyr at the edge, 5.25 at 100 kpc, 7.4 at 200 kpc, 8.7 at 273 kpc, 10.1 at 371.6 kpc.

| tracer set (radii) | beyond 88.3 kpc and drained in 10 Gyr | set exposed (outermost member) |
|---|---|---|
| DR4 curve, the gate's 39 bins (6.25 to 26.9 kpc) | 0 of 39 | no |
| DR4 curve, published points and slope rows (20, 27.5 kpc) | 0 of 2 | no |
| DR4 halo run OCR1 / OCR1B (20 to 80 kpc) | 0 of 2 | no (1 of 2 at the r_t / 2 edge) |
| PLT1 halo-star rows H (100 to 200 kpc) | 8 of 8 | **yes**, t_f 7.4 Gyr at 200 kpc |
| Local Volume Database, 68 satellites (18.6 to 371.6 kpc) | 33 of 68 (34 beyond the edge) | no: Eridanus II drains in 10.1 Gyr |
| PLT1 satellite and cluster rows S (100 to 273 kpc) | 10 of 10 | **yes**, t_f 8.7 Gyr at 273 kpc |

Information readings for the Milky Way: (i) g_X = 1.117e-11 (canonical) / 1.222e-11 (alt), edge 28.5 / 27.2 kpc; the
DR4 bins stay inside it, the alt slope row at 27.5 kpc does not, and the halo run, both PLT1 sets and 63 to 64 of the 68
satellites are exposed. (iii) g_X = 4.99e-12 / 5.48e-12, edge 43.0 / 41.1 kpc; the DR4 curve stays inside.

**The 4e8 Msun dwarf** in the Milky Way's field (point mass): on the graded reading r_X = 6.84 kpc with t_f 1.37 Gyr,
the r_t / 2 edge 3.42 kpc with t_f 0.97 Gyr; the drain reaches 363 kpc in 10 Gyr. On reading (i): r_X 2.23 kpc
(0.26 Gyr) canonical, 2.14 kpc (0.24 Gyr) alt; on (iii): 3.34 kpc (0.47 Gyr), 3.19 kpc (0.44 Gyr). By the bound the
dwarf's charge beyond a few kpc goes within 1.4 Gyr on every reading. The calibration's dwarf, released at the graded
field, kept it for 5.2 Gyr (section 3).

**Mutation:** with the push dropped every cell is 0, for SPARC and for every Milky Way set, and the analytic check reads
FAIL (`mbf11_counts_MUTATE.out`).

## 3. B-3, the calibration (`mbf11_calib.py`, `mbf11_run.py`, `mbf11_calib_aggregate.out`)

MBF5's core and driver, copied: multi-stream, released from rest (effect ii), start S-EFE, mu_K = 0, back-reaction
"selfb", Plummer bodies, rigid core 0.05 a, box 2000 r_M, grid xlo. Graded radii r_X x (0.25, 0.5, 1, 2, 3); r_X is
88.3 kpc for the Milky-Way-like body (8.85 r_M canonical, 9.73 alt) and 6.78 kpc for the dwarf.

| body | footing | x_e | held charge | run | f at r_X, 2 r_X, 3 r_X (end) | lowest f, 1 to 3 r_X | stars' fall, end of run |
|---|---|---|---|---|---|---|---|
| Milky-Way-like | canonical | 0.01273 | 55.66 M_b | 328 t_M = 18.8 Gyr | 1.002, 1.018, 0.889 | 0.888 | 0.008 g |
| Milky-Way-like | alt | 0.01053 | 67.28 M_b | 378 t_M = 18.8 Gyr | 1.002, 1.036, 0.919 | 0.905 | 0.005 g |
| dwarf | canonical | 0.01273 | 55.66 M_b | 326 t_M = 5.2 Gyr | 1.000, 1.020, 0.891 | 0.889 | 0.008 g |
| dwarf | alt | 0.01053 | 67.28 M_b | 376 t_M = 5.2 Gyr | 1.002, 1.037, 0.920 | 0.905 | 0.003 g |

At 10 Gyr the Milky-Way-like body has f = 1.009, 0.969, 0.897 (canonical) and 0.999, 0.976, 0.910 (alt) at 1, 2, 3 r_X.
The bound's t_f is 4.9, 7.0 and 8.5 Gyr there. At the end of each run the lowest f at any radius in the box is 0.74 to
0.78 (at about 6 r_X); within 4 r_X (353 kpc for the Milky-Way-like body) it is 0.81 to 0.87.

**The check (within a factor 2): SCALING-FAILS on both footings, both bodies.** f never falls below 0.5 at r_X, 2 r_X or
3 r_X, by 3.8, 2.7 and 2.2 times the predicted t_f; there is no r_s. Direction: the drain is slower and shallower than
the bound; the charge is kept. Per the frozen reading, the B-2 counts at g_X then overstate the exposure. This changes
no B3 word (B-3 is information).

**Why, checked as hard as a fail.**
- **The charge outweighs the stars.** The static held charge is the EFE phantom, 55.66 M_b (canonical) and 67.28 M_b
  (alt); the deep-limit formula 1 / (mu_e sqrt(1 + L_e)) - 1 gives 55.44 and 67.02. T3: the distant field pulls only the
  stars, so the unit of stars and charge falls at g M_b / (M_b + M_tau) = 0.0176 g (canonical) and 0.0146 g (alt). The
  stars start at g, are pulled back by their lagging charge, and fall at 0.3 to 1 per cent of g late in the run.
- **Momentum audit** (runs repeated with a diagnostic, DEPARTURES 5): the momentum of the stars plus their own charge
  stays within 1.3 per cent of M_b g t up to 100 t_M (5.7 Gyr canonical, 5.0 Gyr alt), then falls to 0.84 (canonical)
  and 0.87 (alt) of it by the end. The charge's mean speed is 0.93 of T3's at 100 t_M. By the end the stars have moved 34 r_M (3.5 to 3.8 r_X),
  the charge's mean 10 to 11 r_M; a body falling at g would have moved 685 to 752 r_M. The uniform charge filling the box
  carries a separate momentum, a fixed 0.0019 of M_uniform V at every output: a lag of the uniform stream on the grid,
  not a force (DEPARTURES 6).
- **Box** 8000 r_M: f changes by at most 0.002. **Resolution** lo (finer): at most 0.006 (at 3 r_X); held charge 55.43.
- **No back-reaction** ("fixed": the stars forced to fall at g, as the bound assumes): the charge drains, deeper and
  faster than the bound. f falls below 0.5 at r_X, 2 r_X and 3 r_X at 0.70, 0.53 and 0.48 times the bound's t_f, and
  at 0.5 r_X from 76 t_M. The run reached 91.8 t_M at its 90-minute wall cap (DEPARTURES 12); f at 0.25, 0.5, 1, 2,
  3 r_X was then 0.76, 0.38, 0.21, 0.16, 0.20. So the bound describes what the charge does when the stars fall at the
  full pull (as MBF5 found for hosted bodies, the drain goes inside r_t), and the back-reaction is what keeps it.
- **Mutation 2** (the push dropped; the charge falls with the body): f = 1.000 at every graded radius for 100 t_M, for
  the Milky-Way-like body and the dwarf. The drain has no other cause.

**Where the outcome changes (information runs, Milky-Way-like body, DEPARTURES 7 and 8).**

| released at | x_e | held charge | f at r_X, 2 r_X, 3 r_X | first f < 0.5 at 2 r_X, 3 r_X (in units of the bound's t_f) |
|---|---|---|---|---|
| 0.025 a0, canonical | 0.0250 | 28.31 M_b | 1.052, 0.889, 0.737 at 198 t_M = 11.4 Gyr | not below 0.5 |
| 0.045 a0, canonical | 0.0450 | 15.71 M_b | 1.003, 0.690, 0.574 at 128 t_M = 7.4 Gyr | not below 0.5 |
| SPARC median, reading (i), canonical | 0.0834 | 8.45 M_b | 0.567, 0.337, 0.305 at 80 t_M = 4.6 Gyr | 2.17, 1.66 |
| SPARC median, reading (i), alt | 0.0756 | 9.33 M_b | 0.652, 0.398, 0.349 at 86 t_M = 4.3 Gyr | 2.33, 1.75 |
| Milky Way reading (i), canonical | 0.1193 | 5.90 M_b | 0.88, 0.65, 0.68 when the hold solve failed at 18.4 t_M | NOT SETTLED |
| Milky Way reading (i), alt | 0.1080 | 6.51 M_b | 0.92, 0.69, 0.72 when it failed at 17.9 t_M | NOT SETTLED |

At the SPARC median the drained band runs from about 1.2 to 6 r_X (f < 0.5 there at the end); further out f rises
again (0.64 at 36 r_M, 0.96 at 103 r_M), so MBF5's r_s (f < 0.5 all the way out) is not defined. So where SPARC
galaxies are exposed in B-2 (readings (i) and (iii), pushes of a few 1e-12 to 1e-11 m/s^2) the charge does drain beyond
r_X, up to about 2.3 times slower than the bound. At the Milky Way's graded field, where the held charge is about 60
times the stars, it does not. In between the outcome is graded: at 3 r_X, f ends at 0.89 (x_e 0.013), 0.74 (0.025),
0.57 (0.045) and 0.31 (0.083), each run lasting 2.2 times the bound's t_f at 3 r_X.

## 4. Checks and mutations

| check | result |
|---|---|
| B-1 sympy, unmutated / mutated | all PASS, exit 0 / A1-A5 FAIL, push 0, exit 1 |
| Lean MBF11 / MBF11_MUTATE | exit 0, 16 theorems, no sorry / exit 1, 11 of 11 fail |
| B-2 known answers | all PASS; the KT range control fails as frozen and passes on the 86-galaxy set it came from (DEPARTURES 1) |
| B-2 mutation | every cell 0; analytic check FAIL |
| B-3 mutation 2 | f = 1.000 for 100 t_M, both bodies |
| B-3 box, resolution, audit repeat | <= 0.002, <= 0.006, identical |
| B-3 momentum audit | stars + own charge within 1.3 per cent of M_b g t to 100 t_M |
| second copies of the lo and Milky Way mutation runs | identical at every output (largest difference 0) |

## 5. What the words mean, and the rows they bear on (for Carl)

- They concern form B with mu_K = 0, where the action delivers the law. They do not concern form B at P9 (NOT
  EVALUABLE there). No gate word moves; the rows keep their grading.
- They say where a galaxy is exposed to the drain found for hosted bodies, if its stars fell at the full external
  pull. The calibration says that for the Milky Way's own field they do not: the unit falls slowly and keeps its charge.
- Rows each word bears on:
  - **The record's SPARC work** (the law's calibration, the a0 scale, kappa = 1/2; the addendum's "G1 and the other
    SPARC rows", DEPARTURES 2): readings (i) and (iii) put 57 to 68 galaxies' outer points in the drain's reach, and the
    information runs drain there. Reading (ii) exposes none at the r_t edge and 11 at the r_t / 2 edge.
  - **G12** (the DR4 Milky Way curve, to 27 kpc): not exposed on the graded reading at either edge, nor within 3 Gyr.
    Under reading (i) (information) the alt slope row at 27.5 kpc is.
  - **G13a** (cluster shear) and **G10c** (gas-rich ultra-diffuse galaxies): this lane counted neither; they are not
    evaluated here.
  - **PLT1's outer-mass rows** (information, 100 to 273 kpc): exposed in the bound (10 Gyr) on every reading; in the
    calibration at the graded field f stays at 0.81 or more out to 4 r_X = 353 kpc.

## 6. Not run, and limits

- Perpendicular geometry, circular orbits about the distant structure, tides, mu_K not 0, the single-stream reading,
  P9. Hernquist bodies. The fixed, lo and box checks on the alt footing and for the dwarf.
- The calibration bodies are isolated out to the box (2000 r_M, 20 Mpc for the Milky-Way-like body). The held charge
  that keeps the unit together lies mostly beyond r_X, out to about r_M / x_e (780 kpc for the Milky Way); a real galaxy
  shares that volume with neighbours (Andromeda at about 780 kpc). That is not modelled.
- t_f's constant 2.3 is MBF5's radial plunge.

## 7. Files

`CANDIDATES.md`; `mbf11_analytic.py` -> `mbf11_analytic{,_MUTATE}.out/json`; `MBF11.lean`, `MBF11_MUTATE.lean`,
`compile.txt`, `compile_MUTATE.txt`; `mbf11_mw.py`, `mbf11_counts.py` -> `mbf11_counts{,_MUTATE}.out/json`;
`mbf11_core.py`, `mbf11_run.py`, `mbf11_calib.py`, `run_lane.sh`, `runs/*.json`, `logs/`; `mbf11_calib_aggregate.py`
-> `mbf11_calib_aggregate.out/json`; `DEPARTURES.md`.
