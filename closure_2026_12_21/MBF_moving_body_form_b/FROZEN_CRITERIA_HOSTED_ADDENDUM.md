# MBF hosted addendum: FROZEN CRITERIA for hosted, accelerated bodies

This addendum was committed alone, before any script or number of the hosted part. It extends `FROZEN_CRITERIA.md`
(local 906f880952) after Carl's decision of 2026-12-21 (`CARLS_DECISION_2026-12-21_HOSTED_BODIES.md`). Where the
addendum is silent, the main file's rules hold.

The lane is information only:
- it adopts nothing and moves no gate word by itself;
- README, STANDING, the flagship and the website are untouched;
- kappa = 1/2, 5.41 and L* are FITTED;
- the footings (canonical a0 = 9.3603e-11, alt 1.1312e-10 m/s^2) are never pooled.

The clock's charge is cold dark energy, a gravitating field component, never a particle.

**Card state.** The card is 9 PASS / 4 FAILS / 4 NOT DECIDED on each footing
(`closure_2026_12_21/MGR1_milky_way_gate_rescore/CARLS_DECISION_2026-12-21b_G12_WHO_DECIDES.md` line 22).
- FAILS: G0b, G2, G10c, G11a.
- NOT DECIDED: G12, G13a, G15, G16.

The lead's constant-velocity `RESULT.md` section 4 still printed 10 / 4 / 3. It is corrected forward in the hosted
synthesis.

**Standing decision.** The hosted rows keep their static grading. CQ2 is UNDECIDED between REST and MOVE
(`closure_2026_12_05/OWNER_DECISION_2026-12-05c_CQ2_MOVE_WITHDRAWN.md` lines 20-21). This lane reports. It does not
regrade.

## H1. What the record already says (record check, before any number)

### Swept-charge or orbit-history keys

No key built on the ratio of swept host charge to own charge has been tried. MBF1 gives the ratio only as estimates,
and its word is NOT EVALUABLE analytically (`MBF1_solution/RESULT.md` lines 31-35 and 241-252). The related tries are
built on below, not repeated:

| lane | what it keyed | its word |
|---|---|---|
| **KSD1** (`closure_2026_12_09/KSD1_satellite_dwarf_clock/RESULT.md` lines 36-75) | A body keeps its own clock at r only if Lambda_N(r) = 2 G M_b(<r) / [r (w^2 + c_K^2)] >= 1. This is Bondi-Hoyle trapping, equivalently 2 (t_pass/t_dyn)^2. It has a "history tier H" for a pericentre outside R_3 | **SATELLITES LOSE IT**, both footings. Wide binary at 2 / 20 kAU: Lambda_N = 2.5e-5 / 2.5e-6. Pal 4 at 1 / 20 pc: 0.10 / 5.7e-4. Fornax: 1.0e-2. No own clock. Pal 3 and Pal 14 were not computed |
| **U1 T3** (`rebuild_2026_10_22/U1_v3_dust_content/README.md` lines 97-123) | A static host has Xi_host = Phi_host + C, so the host exerts no force on any charge. A bound unit falls at g_host M_b/(M_b + M_tau). Charge is held only where the internal field exceeds abs(grad Xi_host), which is the external-field strength | CRISP FINDING: "A freely falling EFE-dominated system cannot keep its EFE phantom". Literal reading: charge held only where 2 G M_b(<r)/r >= V_rel^2. Multi-stream: "Uniform motion alone does not strip bound particles. Acceleration does" |
| **MVS1** (`closure_2026_12_04/MVS1_moving_sources_at_p9/RESULT.md` lines 9-32) | moving sources | G6 **CHANGED BY MOTION**: the outer globulars' excess falls to <= 4.4e-4, so the L* floor 21.68 / 22.85 pc no longer follows from G6. G1: the number changes but the row still passes. G2, G3 and G9: STATIC ONLY, MOTION NOT TESTED |
| **KFR1** (`closure_2026_12_04/KFR1_khronon_rest_frame_at_the_sun/RESULT.md` lines 15-17 and 55-58) | the clock's frame | A stationary, axisymmetric, single-valued clock cannot co-rotate. Whether the Milky Way's clock stands or streams is NOT DETERMINED BY THE ACTION; rules 4 and 6 supply it |
| **HSX5** (`closure_2026_12_21/HSX_healthy_screen_model_a/HSX5_data_red_team/RESULT.md` lines 72-77) | the Newtonian field X | The only cluster ordering on record: Crater 0.0040 < Pal 4 0.0078 < Pal 3 0.0087 < Pal 14 0.0175 < Pyxis 0.052 (canonical). No key monotone in X is on at Pal 4 and off at Pal 3 and Crater |
| **PAL1** (`closure_2026_12_07/PAL1_outer_halo_globulars/RESULT.md` lines 20-21 and 46-52) | Jacobi radius at pericentre | Pal 14 NOT EVALUABLE (TIDES) |
| SKM1, SKM2/SKA1, MVG1 / CQ2 MOVE, X25, CFG839, G2_preinfall_retention | various | No key of the needed kind survives. MOVE (the swept charge is Newton on the stars) was withdrawn |

### What this lane adds

The time-dependent, non-linear solution of form B's weak-field system for a hosted body under both fold readings, with
both host effects together and each alone, the two controls of H4, and per-system shares f(r) and times. It also adds
the first orbit-history ordering of Pal 3, Pal 4, Pal 14, Crater and Pyxis.

### What the record leads one to expect (stated before any number; to be tested as hard as a win)

| reading | expected word |
|---|---|
| single-stream | **HOSTED-LAW-STRIPPED** for every named system (KSD1) |
| multi-stream | the law kept only inside the T3 radius r_t = sqrt(G M_b / g_ext), and lost beyond it (U1) |

## H2. Equations and set-up

### Equations

They are those of the main file, section 1: `covariant_push_2026_10_22/V3_FULL_PICTURE.md` lines 25-60.
- The values graded are mu_K = 0 and 0.1 per Mpc.
- At P9 the word is NOT EVALUABLE, as in the main lane, unless a lane finds a static hosted law at P9.

### Host, in a box around the body (both effects alone and together)

The host is the Milky Way, inside its R_3 under rule 6: the law unscaled. Three parts of it enter the box:
- **Field.** The host's held state has Xi_host = phi_host + C, and its uniform field g_ext enters the hold equation
  through the total grad Xi (the static EFE). The value at each system is the record's actual-field value (inputs in
  H3).
- **Stream (effect i).** The host's held charge, of density rho_G, streams through the box at w_rel. rho_G is the law's
  phantom density of the record's Milky Way baryon model at the system's place, computed by the lane with the formula
  stated.
- **Acceleration (effect ii).** The host's pull accelerates the body's baryons at g_ext. By X-D5 / T3 it does not act on
  held charge.

The three runs:

| run | stream | body's motion |
|---|---|---|
| effect (i) alone | on | the body held on a straight line, not accelerated |
| effect (ii) alone | off: the body starts at rest relative to the host charge | falls freely in g_ext |
| both | on | moves at w_rel and falls in g_ext |

**Geometry.** In an axisymmetric code g_ext and w_rel are both along the axis. That is a radial plunge, and it is
allowed. A circular orbit has g_ext perpendicular to w_rel and needs 3-D. A lane that does not run 3-D says so, and gives
the perpendicular case as a bracket between the two parallel signs.

**Tides.** Tides at pericentre are included for the clusters and dwarfs where a lane can. Otherwise they are stated as
missing.

### The two readings of a fold, reported side by side and never merged

1. **Multi-stream (MS).** The host stream and the body's own charge pass through one another, each force-free where
   held. Interacting through the one hold equation for the total charge is allowed if the lane states how.
2. **Single-stream (SS).** One single-valued clock. It is continued past a fold by its Hamilton-Jacobi viscosity
   solution and, as a bracket, by sticky charge.

The lanes report the term responsible for any difference from MBF2 / MBF3's single-clock disagreement.

### Starts

- **(S-EFE)** The body with the static EFE-held charge: the record's graded state.
- **(S-ISO)** The body with its isolated held charge, as on first infall.
- **Unheld start:** only as the control of the main file, not graded.

### Speed relative to the host charge

KFR1 derives that the clock cannot co-rotate. Inside R_3 rules 4 and 6 have the Milky Way's clock standing. So the
graded w_rel is the system's Galactocentric speed, given in H3.

As a sensitivity, w_rel = 30 km/s is run for the wide binary. That is the field-galaxy drift scale relative to the local
clock (`closure_2026_12_21/NWT_new_ways_to_a_theory/NWT2_moving_galaxy/RESULT.md` line 13). It is information only.

## H3. Named systems and inputs

The inputs are taken from the record. Clusters come from the Baumgardt catalogue on disk
(`real_research/data/globular_clusters/baumgardt_gc_parameters.tsv`, and `closure_2026_12_07/PAL1_outer_halo_globulars/data/baumgardt_orbits_table.txt`).

| system | M_b (Msun) | graded r | R_GC (kpc) | peri / apo (kpc) | w_rel (km/s) | g_ext |
|---|---|---|---|---|---|---|
| solar-mass star at the Sun | 1.0 | 1, 2, 5, 10, 20, 30 kAU (and 1-200 AU for H5c) | 8.12-8.3 | (circular) | 229.8 | 1.778e-10 m/s^2 as graded; 2.32 +- 0.16e-10 measured (HSX5 SOURCES.md lines 57-58) |
| wide binary at the Sun | 1.5 | separations 2, 5, 10, 20, 30 kAU | as above | as above | 229.8 (150-300); sensitivity 30 | as above |
| Pal 3 | 1.85e4 | r_h = 20.2 pc, and 2 r_h | 98.2 | 44.6 / 112.7 | 150 | record's actual-field value at R_GC (PAL1 convention) |
| Pal 4 | 1.53e4 (2.98e4 star count) | r_h = 15.9 pc, and 2 r_h | 104.1 | 69.8 / 500 cap (law orbit 65) | 152 | x_e = 0.092 / 0.084 (PAL1 RESULT line 76) |
| Pal 14 | 1.91e4 | r_h = 27.6 pc, and 2 r_h | 68.6 | 3.75 / 500 cap (law orbit 0.64) | 176 | x_e = 0.141 / 0.128 |
| Crater (Laevens 1) | 1.21e4 | r_h = 19.6 pc | 147.0 | 82.7 / 244.7 | 122 | as Pal 3 |
| Pyxis | 3.22e4 | r_h = 17.1 pc | 38.6 | 38.7 / 432.4 | 289 | as Pal 3 |
| Draco (classical dwarf) | 6.0e5 | r_h = 257 pc | 82 | 53.4 / 120.0 | 184 | as Pal 3 |
| Segue 1 (ultra-faint) | 10^2.75 | r_h = 23.9 pc | 27.8 | 22.0 / 75.5 | 251 | x_e 0.358 / 0.321 (older S1 field) |

Fornax (3.89e7 Msun, r_h 927 pc, 145 kpc, peri 81.8, 133 km/s) is an optional second classical dwarf.

The pericentres and apocentres are Newtonian-halo values (Irrgang 2013). The law-orbit values are used where the record
has them. A published value may be looked up and cited. There is no bulk download.

## H4. Controls (each with a mutation twin whose outputs go to separate files)

### Structural controls

- **H-C1, host off.** With g_ext = 0 and rho_G equal to the cosmic charge, the lane recovers MBF1 / MBF3's isolated
  answer: f within 0.05 at common points.
- **H-C2, stream off, uniform field, body held at rest relative to the host charge.**
  - Line: the time-dependent steady state, from S-ISO and from S-EFE, against the static EFE truncation the hosted rows
    were graded with, solved statically by the same code and checked against the record's static numbers where they
    exist.
  - **REPRODUCES-STATIC** if max abs(f_EFE - 1) <= 0.05 at the graded radii.
  - **DIFFERS-FROM-STATIC** otherwise, with the amount. A DIFFERS is verified as hard as a win: by resolution, by box
    size, and by the blind lane.
- **H-C2b, the same with the body falling freely.** This is effect (ii) alone. It reports how much of the static EFE
  share survives, and in what time. It is not a pass/fail control.
- **H-C3, free-fall transformation.** The lane states, in sympy and in Lean, how Xi and the hold equation transform under
  x -> x - g t^2/2. In particular, it states whether a uniform host field can be removed from abs(grad Xi).

### Independent check

A blind Opus lane derives the hosted set-up from the action, without seeing any MBF code or number and without reading
U1, KSD1 or MVS1. It solves the following, both readings, both footings:
- H-C2;
- H-C2b;
- the wide binary at 10 kAU;
- Pal 4 at r_h.

**Agreement lines:**
- f within 0.05 at the compared points;
- r_s (below) within 15 per cent;
- the same word.

A disagreement is resolved by finding the term responsible, never by averaging.

## H5. Observables, words and grading lines (frozen before any number)

### Observables

At each graded radius of each system, per reading and per footing, after the state settles or averaged over the last
orbit:
- **f_EFE(r) = (g - g_N)/(g_static,EFE - g_N)**, the share of the record's graded extra pull;
- **f_iso(r) = (g - g_N)/(g_iso - g_N)**, the share of the isolated law;
- **t_f**, the time to reach that state;
- **r_s**, the radius beyond which f_EFE < 0.5.

### Words, per reading and per footing

- **HOSTED-LAW-KEPT:** f_EFE >= 0.9 at every graded radius of every named system where the static extra pull exceeds
  10 per cent of Newton, in a state reached within 10 Gyr.
- **HOSTED-LAW-STRIPPED:** f_EFE < 0.5 at the graded radius of every named system where the static extra pull exceeds
  10 per cent of Newton.
- **HOSTED-LAW-WEAKENED:** neither of the above. Per-system words are given.
- **SPLIT-BY-READING:** a lane-level word, used when MS and SS give different words among KEPT and STRIPPED on a footing.
- **NOT EVALUABLE:** used with exactly what is missing.

Every system also gets its own word by the same lines.

### H5a. Wide binaries (G2, FAILS on record)

- **Prediction.** The predicted boost gamma_pred = g/g_N at the graded separations, per reading, with:
  - the L* screen as adopted;
  - the screen moved below 200 AU, as HSX's open door has it.
- **Comparison.** Against DR4 gamma_hat = 1.1375 +- 0.0475 (canonical) and 1.1575 +- 0.0487 (alt) on record
  (`closure_2026_12_21/RHOC2_all_rows_swing/G2/RESULT.md` line 85):
  - **CONSISTENT** within 2 sigma;
  - **TENSION** at 2-3 sigma;
  - **EXCLUDED** beyond 3 sigma.
- **Sealed DR5 number.** Only for a survivor (H5f). It is gamma_pred, with the kill margin
  abs(measured - gamma_pred) > 3 sigma_DR5, where sigma_DR5 = sigma_DR4 / sqrt(2). That is an assumption, stated.

### H5b. The Solar System rows (G1, G3; Cassini)

Is Newton already given at 1-200 AU by the hosted solution alone, without the stabiliser below about 200 AU? The record's
lines are Park's Q2 line and Cassini's gamma - 1 line (`closure_2026_12_21/RHOC2_all_rows_swing/RESULT.md` lines 25 and 27: Q2 line of Park; gamma - 1 <= 2.3e-5):
- **NEWTON-WITHOUT-STABILISER** if the hosted extra field at 1-200 AU is under both lines, per reading;
- **STABILISER-STILL-NEEDED** otherwise.

### H5c. Clusters (G6)

The theory's own dynamical key is f_EFE at r_h at the end of 10 Gyr on the system's orbit. The swept-charge ratio along
the orbit and Lambda_N at pericentre are also printed.
- **ORDERS-AS-NEEDED** if, on one reading, Pal 3 has f_EFE >= 0.5 while Pal 4 and Pal 14 both have f_EFE < 0.5.
- **DOES-NOT-ORDER** otherwise.
- The ordering found is stated, with Crater and Pyxis placed.
- **Flagged POST HOC**, because the needed ordering was known from HSX5 before this lane.

### H5d. Dwarfs

The existing misfit on record (the class median dispersion against the law, KSD1 and the dwarf row the record uses) is
compared with the hosted prediction, per reading:
- **BETTER** if the class median abs(log sigma_pred - log sigma_obs) falls by more than 0.05 dex;
- **WORSE** if it rises by more than 0.05 dex;
- **SAME** otherwise;
- in every case with the amount.

### H5e. The 24 pc screen L*

Per reading, L* is:
- **NEEDED** if the hosted solution leaves the law where the rows L* serves (G1, G3, G6) need Newton;
- **REDUNDANT** if the hosted solution alone gives what L* gave on every row it serves;
- **CONTRADICTED** if the dynamics removes what fixed L* (G6's excess, as MVS1 found), so that its fitted value no longer
  follows from any row while still being used by G1-G3.

The fitted-number count is given against form B's three (kappa, 5.41, L*).

### H5f. Survivor

A reading on a footing with HOSTED-LAW-KEPT for the wide binary, NEWTON-WITHOUT-STABILISER or a stated stabiliser, and
no new fail elsewhere is a survivor. A survivor gets the seventeen-row table and the sealed DR5 number. Otherwise
neither is given.

## H6. Rows affected by each word (no gate word moves)

**HOSTED-LAW-STRIPPED under a reading would:**
- bear on G6 (the L* floor, as MVS1), G2 / G15 (wide binaries: Newton, which is G2's present FAILS), G1 / G3 (the Sun's
  hedgehog) and G12 (inside R_3 the Milky Way is the host, not hosted: unchanged unless a lane finds otherwise);
- leave the dwarfs per H5d.

**HOSTED-LAW-KEPT would:** bear on the same rows in the other direction.

**DIFFERS-FROM-STATIC in H-C2 would:** mean that the rows graded on the static truncation rest on a state the dynamics
does not reach. It would be verified as hard as a win and reported for Carl.

## H7. Lanes, ids and rules

The lane ids were checked for collisions with ls and git log before this file. All lanes are in this folder:

| lane | role |
|---|---|
| **MBF4_hosted_analytic** (Opus) | H-C3 in sympy and Lean; the T3 lag and dynamic EFE, analytically; Lambda_N and the swept ratio along each orbit; estimates for every named system; H5a-H5f |
| **MBF5_hosted_numerics** (Opus) | Time-dependent non-linear runs, both readings, the effects alone and together, H-C1, H-C2 and H-C2b; named systems where feasible. MBF3's solver may be reused |
| **MBF6_hosted_blind** (Opus) | The blind check of H4 |

Each lane commits its `CANDIDATES.md` alone before any number.

**Rules:**
- small single nice'd processes: at most 6 workers in all for MBF5 and at most 3 for MBF6; at most 4 GB and about
  60 minutes each;
- mutation twins with separate output files;
- explicit-path commits, no history rewriting, no network except citing a published orbit value;
- no gate word moves;
- push only the finished clean lane.
