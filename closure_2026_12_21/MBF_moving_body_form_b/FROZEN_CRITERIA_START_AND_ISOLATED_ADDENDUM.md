# MBF start and isolated-galaxy addendum: FROZEN CRITERIA for parts A and B

This addendum was committed alone, before any script or number of parts A and B. It was added on 2026-12-22, under
Carl's request that the lane keep going, from a close read of `RESULT_HOSTED.md`. The circular-orbit criteria
(`FROZEN_CRITERIA_CIRCULAR_ADDENDUM.md`, local fc5c3c9c13) were already committed, so these two parts have their own
file. Where it is silent, `FROZEN_CRITERIA.md`, the hosted addendum and the circular addendum hold.

The lane is information only:
- it adopts nothing and moves no gate word;
- the rows keep their grading, and the hosted rows keep their static grading (Carl's decision 2026-12-05c);
- README, STANDING, the flagship and the website are untouched;
- kappa = 1/2, 5.41 and L* are FITTED;
- the footings (canonical a0 = 9.3603e-11, alt 1.1312e-10 m/s^2) are never pooled.

The clock's charge is cold dark energy, a gravitating field component, never a particle. Nothing here says the data
favour the framework.

**Who reads what.** The blind lanes (L) read sections A2 to A4 (part A) or B2 to B4 (part B) only. Sections A1 and B1
(record and expectation) are for the lead and the open lanes.

---

# Part A. The start: does a body that starts in the co-falling state keep it?

## A1. Record and expectation (written before any number)

**Record.** Both time-dependent solvers of the hosted part start from the static state of a body held at rest, then
release it (MBF5, MBF6). Neither reaches MBF4's co-falling held state (`RESULT_HOSTED.md` section 1). No run starts in
that state.

The ingredients on record:
- **The co-falling state.** MBF4 builds it in `MBF4_hosted_analytic/RESULT.md` section 2: a hold-screened sphere falling
  at mu(x_e) g, with surface charge -3 (1 - mu_e) g cos(theta) / (4 pi G).
- **Its edge.** MBF4 proves it marginal there (Lean `lag_equals_R`). That is a statement about the edge, not the
  interior.
- **Back-reaction.** MBF5's "selfb" variant (DEPARTURES 21) and MBF6's Pal 4 swing (fall rate between -0.17 and 1
  g_ext for about 40 Myr) show the charge's pull on the stars matters.
- **Assembly.** Cosmic infall supplies under 1 per cent of a body's charge in 10 Gyr (MBF1, MBF3).
- **Formation.** No real star or cluster was held at rest and then released; each formed while already falling.

**Expectation, to be tested as hard as a win.**
- The layer of charge at the co-falling sphere's edge has to be accelerated with the body. The charge just outside it
  stays with the host's clock, so the layer lags. Each new edge is again marginal, so the expectation is erosion from
  the edge inward to the core (COFALLING-UNSTABLE, or ERODES to a radius set by the core). The released-from-rest end
  state would then follow from every start (START-INDEPENDENT).
- A body that forms in free fall is expected to gather almost no charge (FORMATION-EMPTY), from the assembly record.
- These are expectations only. A co-falling state that persists would overturn them, and it is looked for.

## A2. Set-up

**Equations, readings and footings.**
- The equations are those of the main file, section 1. mu_K = 0 is graded.
- MS and SS (Hamilton-Jacobi) are reported side by side, never merged. In SS, runs are made with the stream off (the
  push alone), and with the stream on as information.
- The footings are run separately.

**Back-reaction, required in every part A run.** The baryons' acceleration is g_ext plus the pull of all the box's
charge on the baryons (baryon-weighted), so total momentum is kept.
- In the continuum, a static body feels no pull from its own static charge (Bekenstein-Milgrom).
- Where the grid gives a static self-pull at t = 0, it is subtracted and its size is reported.

**The co-falling start (S-COF)**, as MBF4 defines it:
- **D:** a sphere of radius R about the body, with two choices of R:
  - R = r_t,law, the radius where the body's own isolated law field equals g_ext. This is the primary case.
  - R = r_t = sqrt(G M_b / g_ext). This variant is run for the wide binary and Pal 4.
- **Inside D:** the body's isolated held charge (the line-47 law with the body's baryons alone), moving with the
  baryons.
- **On D's surface:** MBF4's layer of charge, with surface density -3 (1 - mu_e) g_ext cos(theta) / (4 pi G),
  orientation as in MBF4, moving with the baryons. It is spread over two cells and its total is kept.
- **Outside D:** the static EFE-held charge, at rest relative to the host's charge.
- **Initial fall rate:** M_b g_ext / (M_b + M_D). From there the back-reaction decides it.
- **Optional relaxation.** A lane may relax the constructed state before release, for at most one plunge t_f, with the
  charge inside D held to move with the baryons. It reports the residual force on the charge inside D at release, as a
  fraction of g_ext.

**Other starts.**
- **S-REL (control):** released from rest from the static EFE-held state, with the same back-reaction. It must
  reproduce the released-from-rest stripping on record: f_EFE within 0.05 of MBF5's selfb run (open lane) or MBF6's
  run (blind lane, compared by the lead) at the graded radius, and the same word. If it fails, the lane's part A words
  are NOT EVALUABLE until the term is found.
- **S-SLOW (slow release):** the body held at rest by a non-gravitational force F = M_b g_ext, with F ramped linearly
  to 0 over T_r = 10 plunge t_f (and 30 where affordable). If a co-falling state is an attractor, a slow release should
  find it.
- **S-FORM1 (formation by mass growth in free fall):** M_b(t) = M_b min(1, t / T_g) with T_g = 10 plunge t_f (and 30
  where affordable).
  - The body falls freely from t = 0.
  - The box starts with the host's standing charge only, and no charge of the body's own.
- **S-FORM2 (a cloud that contracts in free fall):** a Plummer sphere of fixed mass whose scale goes from 10 r_h to r_h
  homologously over T_c = 10 plunge t_f, falling freely from t = 0. Two brackets:
  - (i) no charge of its own at t = 0;
  - (ii) the diffuse cloud's static EFE-held charge at t = 0.

**Perturbations of S-COF.**
- p1: the charge inside D displaced rigidly by 0.1 R along the push.
- p2: a pericentre pulse. g_ext is raised by the factor x_peri / x_e (MBF5's peri column) for one pericentre crossing
  time and then lowered again. For the wide binary, the pulse is +20 per cent for one plunge t_f.
- p3 (3-D, phase 2): the push turned by 30 degrees within 0.1 plunge t_f.
- p4 (3-D, phase 2): the circular orbit itself (circular addendum, C2).

**Geometry and phases.**
- **Phase 1:** the plunge, in the axisymmetric solvers. The open lane copies MBF5's core and the blind lane copies
  MBF6's.
- **Phase 2:** the circular orbit, p3 and p4, in the 3-D solvers of the circular part (MBF7, MBF8), once those have
  committed their RESULTs. If the phase-1 co-falling start collapses within a time t_c much shorter than P, the phase-2
  runs may be short (a few t_c). They are still run.

**Systems** (inputs as the hosted addendum, H3):

| system | graded r | screen |
|---|---|---|
| wide binary at the Sun | 10 kAU (and 5, 20 kAU) | bare law: the open door, with the screen moved below 200 AU |
| Pal 4 | r_h | L* as adopted, and the bare law |
| Pal 3 | r_h | L* as adopted; open lane, phase 1 only |

The wide binary and Pal 4 are run in both lanes and both phases. Each runs on both footings, in MS and SS.

**Cores.** As in MBF5 (open lane) and MBF6 (blind lane), each stated.

**Run length.**
- At least 10 plunge t_f.
- A start whose state persists at 10 t_f is extended to one orbital period P where affordable. Otherwise the length
  reached is stated.

## A3. Observables, words and lines (frozen before any number)

### Observables

- **f_rel(r, t) = Q(<r, t) / Q_COF(<r, 0):** for S-COF, the share of the co-falling state's own charge left.
- **f_EFE(r, t):** as in the hosted addendum, for every start.
- **r_e(t):** the radius beyond which f_rel < 0.5, and its rate dr_e/dt.
- **The fall rate a(t) / g_ext.**
- **The residual at release** (S-COF).

### Per-system words for S-COF (per reading, footing and geometry)

- **COFALLING-PERSISTS:** f_rel >= 0.9 at R/2, at R, and at every graded radius inside R, through the run (at least 10
  plunge t_f).
- **COFALLING-ERODES-TO-r:** f_rel < 0.5 at R, with r_e settled (abs(delta r_e) <= 10 per cent over the last plunge t_f)
  at r_e* >= 2 core radii. Reported with r_e* and the rate.
- **COFALLING-UNSTABLE:** f_rel < 0.5 at every radius beyond 2 core radii by the end of the run.

### Stability class of S-COF, from p1 and p2 (and p3, p4 in phase 2)

- **STABLE:** every perturbation's change in f_rel decays to within 0.02 of the unperturbed run.
- **MARGINAL:** it stays bounded (at most 0.1) without decaying.
- **UNSTABLE:** it grows beyond 0.1, or starts erosion that the unperturbed run lacks.

### Formation words (S-FORM1, S-FORM2; per bracket)

| word | f_EFE at the graded radius at the end |
|---|---|
| FORMATION-GATHERS | at least 0.5 |
| FORMATION-PARTIAL | 0.1 to 0.5 |
| FORMATION-EMPTY | below 0.1 |

### Lane words for part A (per reading and footing)

- **START-DEPENDENT:** some start (S-COF, S-SLOW, S-FORM1 or S-FORM2) ends with f_EFE >= 0.5 at the graded radius of
  a named system where S-REL is STRIPPED. Which start it is gets stated.
- **START-INDEPENDENT-STRIPPED:** every start ends with f_EFE < 0.5 at the graded radii of every named system whose
  static extra pull exceeds 10 per cent of Newton.
- **NOT EVALUABLE:** with exactly what is missing. This includes the two lanes disagreeing past the lines below.

### Agreement, open (MBF9) against blind (MBF10)

The points are the wide binary at 10 kAU and Pal 4 at r_h, on both footings and both readings, from S-COF and S-REL.
- f_rel and f_EFE within 0.05;
- r_e* within 15 per cent, where it is above 2 core radii in both lanes; otherwise it is reported as set by the core;
- the same word.

The word is never their average.

## A4. If a start keeps the law (frozen now, before any new wide-binary number)

**The wide-binary number** (the open door, with the screen moved), on each footing:

    gamma_pred(r) = 1 + f_EFE(r) (gamma_static(r) - 1),   at r = 10, 20 and 30 kAU.

- **gamma_static** is the record's full-field static band, RHOC2 `G2/RESULT.md` lines 76 and 78: Arm A [1.1614,
  1.1814] canonical, [1.1917, 1.2267] alt.
- **f_EFE** is the time-dependent share at the end of the run from the start that keeps the law, from each lane. If the
  lanes differ by more than 0.05, it is NOT EVALUABLE.
- **Grading** against DR4 (1.1375 +- 0.0475 canonical, 1.1575 +- 0.0487 alt) by the hosted addendum's H5a lines:
  CONSISTENT within 2 sigma, TENSION 2-3 sigma, EXCLUDED beyond 3 sigma.
- **The whole comparison is flagged POST HOC.** The form of this scaling was chosen by MBF4 after it had seen numbers
  (MBF4 DEPARTURES D2). It is frozen here before any new number.
- A sealed DR5 number with the kill margin 3 sigma_DR4 / sqrt(2) is given only for a start that keeps the law on both
  lanes.

**Other consequences.** The synthesis also states, post hoc where the hosted lines say so, what a kept law does to:
- the hosted word;
- the cluster ordering (H5c);
- the dwarfs (H5d);
- L* (H5e);
- the fall rate a / g_ext of a body that keeps charge, and what that means for stars against gas on the same orbit
  (G12; information).

---

# Part B. Do bodies the hosted result calls hosts carry the same exposure?

## B1. Record and expectation (written before any number)

**Record.**
- `RESULT_HOSTED.md` section 5 says G12 is unchanged because the Milky Way is the host, not hosted.
- **The Milky Way's external field.** Under Carl's decision of 2026-11-12 (actual-field reading,
  `campaign_fresh_gravity/OWNER_DECISION_2026-11-12_EXTERNAL_FIELD_READING.md` lines 10-15):
  - the Milky Way's actual external acceleration is 1.191e-12 m/s^2 (hunt item 81);
  - inside the kernel it is e_N = 0.000160 (canonical) / 0.000110 (alt).
- **Other galaxies.** For any other galaxy's environment the reading is not decided (EFC1,
  `closure_2026_11_12/EFC1_external_field_convention/`).
- **SPARC's environmental fields.** They are on disk in EFT1 (`closure_2026_12_05/EFT1_external_field_versus_tides_on_sparc/`,
  `eft1_data.json`): Chae's e_N, about 0.002 to 0.02 in units of 1.2e-10 m/s^2. SPARC's own table is
  `real_research/data/SPARC_table.txt` and `SPARC_Lelli2016c.mrt`.
- **The Milky Way's R_3** under rule 6 is 99.5 kpc (RSC1, `closure_2026_11_29/RSC1_rule_six_row_census/`).
- **T3.** U1 (`rebuild_2026_10_22/U1_v3_dust_content/README.md` lines 97-123): "A freely falling EFE-dominated system
  cannot keep its EFE phantom."

**The analytic point, stated before any number.**
- A charge element accelerates at -grad phi + grad Xi, and a baryon at -grad phi.
- So the relative push on a galaxy's charge, from any external source, is grad Xi_ext. That is the same vector whose
  size enters the hold equation's abs(grad Xi), and so the law, as the external-field effect.
- This needs nothing about the regime: the force law has no interpolation in it, and the deep limit of the hold
  equation changes how Xi_ext follows from its sources, not this identity.
- So, wherever the law carries an external-field effect of size g_X, the galaxy's charge feels a rigid push of size
  g_X while the galaxy falls freely. Where grad Xi_ext = 0 there is neither the effect nor the push.

The lanes check this from the action; the open lane certifies the algebra in Lean.

**Expectation.**
- The push equals the external field that the record puts in the law, so the mechanism applies, at mu_K = 0, to any
  galaxy given an external field.
- The Milky Way's DR4 curve region (inside about 30 kpc) is expected safe, because there the baryons' Newtonian pull
  far exceeds 1.2e-12 m/s^2. Its outer halo is expected exposed.
- The SPARC count depends strongly on the reading of the external field. It is expected larger in the Newtonian-source
  reading, where the actual field is nu(e_N) e_N, and smaller in the actual-field reading.

## B2. Set-up

**B-1, analytic.** Derive from the action whether a galaxy falling freely in the field of distant structure feels a
relative push on its charge, and its size:
- in terms of grad Xi_ext;
- for a distant source whose charge is held at the galaxy's place;
- for one whose charge is not held there;
- in the deep limit of the hold equation.

State whether the identity "push = the external field in the law" holds, and where it fails, if anywhere. P9 is not
evaluated: there the placement is by rule.

**B-2, the bound** with record numbers only (no download):
- **Push.** For each galaxy and each reading of its external field, the push g_X is the external field as it enters
  abs(grad Xi):
  - (i) **Newtonian-source reading:** g_X = nu(e_N) e_N a0, with EFC1's nu;
  - (ii) **actual-field reading:** g_X = e_N a0, the number taken as the actual field;
  - (iii) **baryons-only source:** where the record has it.
  
  For the Milky Way, the reading Carl adopted (actual field, 1.191e-12 m/s^2) is the graded one, and the others are
  information.
- **Exposure.** A radius r is exposed when the galaxy's own Newtonian baryonic pull there, g_bar(r) = V_bar(r)^2 / r
  (from the SPARC mass models; Upsilon as the record's SPARC rows use, stated), is below g_X. This is the r_t edge.
  As information, also report g_bar < 4 g_X (the r_t / 2 edge), since in the plunge the drain went inside r_t.
- **Time.** t_f(r) = 2.3 sqrt(2 r / g_X), the plunge's scaling, checked in B-3. A radius counts as exposed in time when
  t_f <= 10 Gyr. 3 Gyr is reported as information.
- **SPARC.** Count the galaxies whose last measured radius R_last is exposed in time, with the number of points beyond
  the exposed radius, per reading and footing. Galaxies with no e_N on disk are counted as missing.
- **Milky Way.** Use the record's census baryon model. Which tracer sets have radii beyond the exposed radius, with
  t_f <= 10 Gyr? The sets to check: the DR4 curve (G12), the outer halo tracers, the satellites. R_3 = 99.5 kpc is
  stated beside.
- **Illustration.** The same for a 4e8 Msun dwarf in the Milky Way's field.

**B-3, calibration (open lane, information).** One axisymmetric run per footing, with MBF5's core and back-reaction, of
two bodies released from rest at g_X = 1.191e-12 m/s^2:
- a Milky-Way-like body (the record's baryon mass, as a Plummer or Hernquist sphere fitted to its half-mass radius);
- a 4e8 Msun dwarf.

They check the t_f and r_s scalings used in B-2, within a factor 2.

## B3. Words (frozen before any number)

**The analytic step:**
- **PUSH-EQUALS-EFE:** the identity holds.
- **PUSH-DIFFERS:** otherwise, with the term that differs.

**The lane word,** per footing and per reading of the external field:
- **ISOLATED-EXPOSED (n):** PUSH-EQUALS-EFE, and at least one SPARC galaxy, or one Milky Way tracer set, is exposed
  in time at its last measured radius. It is reported with:
  - n, the count of SPARC galaxies exposed, out of those with e_N on disk;
  - the count at 3 Gyr and at the r_t / 2 edge;
  - the Milky Way tracer sets exposed.
- **ISOLATED-SAFE:** either there is no push where the law has an external-field effect, or nothing is exposed in time.
- **NOT EVALUABLE:** with exactly what is missing, for example a reading with no per-galaxy field on disk.

**What the words mean and do not mean,** stated in the synthesis:
- They concern the mu_K = 0 version, in which the action delivers the law.
- They do not concern form B at P9, where the placement is by rule and the question is NOT EVALUABLE.
- No gate word moves, and the rows keep their grading. The synthesis lists the rows each word bears on (G1 and the
  other SPARC rows, G12, G13a, G10) for Carl.

## B4. Agreement, open (MBF11) against blind (MBF12)

- The same analytic word.
- Counts within the larger of 3 galaxies and 10 per cent, at each cut, reading and footing.
- The same lane word.
- The same Milky Way tracer sets exposed.

A disagreement is resolved by finding its cause, never by averaging.

---

# L. Lanes, ids and rules

| lane | part | role | reads / does |
|---|---|---|---|
| **MBF9_cofalling_start** | A | open, Opus | copies MBF5's core (phase 1); after MBF7 commits its RESULT, MBF7's 3-D core (phase 2); reads anything on record |
| **MBF10_cofalling_blind** | A | blind, Opus | copies MBF6's code (phase 1) and, after MBF8 commits, MBF8's (phase 2); may read MBF6's and MBF8's files; does NOT read MBF4's numbers or derivation beyond A2, MBF5, MBF7, MBF9, RESULT_HOSTED.md, U1, KSD1 or MVS1; builds S-COF from A2's definition and the action |
| **MBF11_isolated_hosts** | B | open, Opus | analytic (sympy and Lean, with a mutant twin), B-2 counts, B-3 calibration |
| **MBF12_isolated_blind** | B | blind, Opus | reads only V3_FULL_PICTURE lines 25-60, this addendum's B2 to B4, the record's data files (SPARC, EFT1's data, the Milky Way baryon model) and the external-field decision file; does NOT read B1, any MBF file, U1 or EFC1's RESULT; derives the analytic step itself and counts independently |

**Rules for every lane:**
- CANDIDATES.md is committed alone before any number.
- Each lane has controls and at least one mutation that must fail:
  - part A: drop the +grad Xi force on the charge; it must fail S-REL's control or the held-at-rest check;
  - part B: drop grad Xi_ext from the charge's force law; the push must vanish and the analytic check must fail.
- Mutation twins write separate outputs.
- Processes are small, single and nice'd: at most 3 at a time per part A lane, and 2 per part B lane, each at most 4 GB
  and about 90 minutes. The machine is shared.
- Commits use explicit paths and touch only the lane's folder. The lanes do not push. History is never rewritten.

The lead compares each pair before any word, writes `RESULT_START.md` and `RESULT_ISOLATED.md` (or one synthesis with
the circular part), and pushes only the finished, clean addendum.
