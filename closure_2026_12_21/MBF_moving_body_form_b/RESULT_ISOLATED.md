# Do the galaxies the hosted result calls hosts carry the same exposure? (part B): the lead's synthesis

Contract: `FROZEN_CRITERIA_START_AND_ISOLATED_ADDENDUM.md` part B (B1 to B4) and section L. Lanes: MBF11 (open;
`MBF11_isolated_hosts/`, commits a6a07ce809 CANDIDATES alone, f515fbf1bd scripts and outputs, c1009caa69 RESULT and
DEPARTURES) and MBF12 (blind; `MBF12_isolated_blind/`, commits 5d162057a0 CANDIDATES alone, 0dbb210ba9 scripts and
outputs, e7b81858c6 RESULT and DEPARTURES).

Standing conditions. Information only, for mu_K = 0, where the action delivers the law. P9 is not evaluated: there the
placement is by rule and the question is NOT EVALUABLE. No gate word moves, and the rows keep their grading. kappa =
1/2, 5.41 and L* are FITTED. The footings (canonical a0 = 9.3603e-11, alt 1.1312e-10 m/s^2) are never pooled. The
charge is cold dark energy, never a particle. Nothing here says the data favour the framework.

## 0. The answer

- **Analytic word, both lanes: PUSH-EQUALS-EFE.** A galaxy falling freely in the field of distant structure feels a
  push on its charge, relative to its stars, equal to grad Xi_ext. That is the same vector whose size enters the law as
  the external field. It holds for a distant source whose charge is held at the galaxy, for one whose charge is not,
  with tides, and in the deep limit. Where the law has no external-field effect there is no push.
- **Lane word, both lanes: ISOLATED-EXPOSED, in every reading and on both footings.** The counts:

  | reading of the external field | canonical | alt | lanes |
  |---|---|---|---|
  | (i) Chae's field as a Newtonian source | 66 of 109 | 68 of 109 | agree exactly, every cut |
  | (ii) Chae's field as the actual field (the Milky Way is graded on this reading) | 0 of 109; the word is made by Milky Way tracer sets | 0 of 109; the same | agree exactly, every cut |
  | (iii) a baryons-only source | MBF11 57 of 137; MBF12 66 of 109 | MBF11 62 of 137; MBF12 68 of 109 | counts NOT AGREED (section 1); same word |

- **But the open lane's calibration does not support the bound at the Milky Way's graded field.** Bodies released at
  1.191e-12 m/s^2 keep their charge (MBF11 B-3: SCALING-FAILS, the charge is kept). At that field the held charge is
  56 to 67 times the stars, so the whole unit falls at about 1/57 to 1/68 of the pull (U1 T3), and the stars stay
  inside their charge. So the reading (ii) word, which rests only on Milky Way tracer sets, is an upper bound that the
  calibration does not reach. The word stands, because the frozen words do not depend on B-3; the bound is flagged.
- **At the SPARC fields of readings (i) and (iii)** (pushes of a few 1e-12 to 1e-11 m/s^2) the calibration's
  information runs do drain beyond r_X, 1.7 to 2.3 times slower than the bound. The galaxies counted there drain
  within 3 Gyr by the bound, so a drain twice as slow leaves the 10 Gyr counts as they are.
- **The Milky Way's DR4 curve region is not exposed** on the graded reading, at either edge, nor within 3 Gyr (r_t =
  88.3 / 88.6 kpc, t_f 4.9 Gyr). What is exposed there are outer halo tracers and satellite members.

## 1. Agreement (B4), checked by the lead

The lead reran `mbf11_analytic.py` and `mbf11_counts.py`; the committed outputs are reproduced byte for byte. Each
lane's commits touch only its own folder. Both mutants (grad Xi_ext dropped from the charge's force law) give a zero
push, fail the analytic check and expose nothing.

| frozen line | MBF11 | MBF12 | result |
|---|---|---|---|
| the same analytic word | PUSH-EQUALS-EFE | PUSH-EQUALS-EFE | AGREE |
| counts within the larger of 3 and 10 per cent, reading (i) | 66 / 68; 4 g_X: 100 / 101 | the same | AGREE |
| reading (ii) | 0 / 0; 4 g_X: 11 (10 Gyr), 9 (3 Gyr) | the same | AGREE |
| reading (iii), canonical | 57 of 137; 4 g_X 118 | 66 of 109; 4 g_X 100 | NOT AGREED (9 > 6.6; 18 > 11.8) |
| reading (iii), alt | 62 of 137; 4 g_X 120 | 68 of 109; 4 g_X 101 | 6 is within 6.8, but the samples differ; 4 g_X NOT AGREED |
| the same lane word | ISOLATED-EXPOSED everywhere | ISOLATED-EXPOSED everywhere | AGREE |
| the same Milky Way sets exposed | DR4 curve no; PLT1 halo-star rows 8/8 and PLT1 satellite and cluster rows 10/10; LVDB satellites 33 of 68 members, the set not exposed (outermost member Eridanus II drains in 10.1 Gyr) | DR4 curve no; outer globulars 6/13; satellites 24/54 confirmed, 33/68 of all LVDB members; Bird 2022 halo (73 / 52 kpc) no | categories agree; member counts agree for the LVDB satellites; the lists differ |

**The cause of the reading (iii) difference is the input.** The addendum says "where the record has it". MBF11 used the
record's KT2017 group proxy (`EFT1`'s `kt_env()`, 137 galaxies), a field distinct from (i). MBF12 read Chae's table as
itself a Newtonian field of baryons (EFT1's inventory), so its (iii) coincides with (i) on 109 galaxies; it states
that if the lead reads (iii) on SPARC as having no field distinct from (i), the SPARC part of (iii) is NOT EVALUABLE
(MBF12 DEPARTURES 5). The frozen text did not choose between the two. The counts are reported with their inputs and
are not averaged. As information, both lanes give 11 / 13 for Chae's noclu variant (observed baryons only) under (i).

**The Milky Way sets differ by rule and by choice of set, not by physics.** MBF11 calls a set exposed by its outermost
member; MBF12 by any member. They chose different record halo sets (PLT1 rows against Bird 2022 and the outer
globulars). On a common rule (members of the LVDB list) both find 33 of 68.

## 2. What the calibration says (MBF11 B-3, open lane only, information)

| body, footing | x_e | held charge | f at r_X, 2 r_X, 3 r_X (end) | stars' fall at the end |
|---|---|---|---|---|
| Milky-Way-like, canonical | 0.0127 | 55.66 M_b | 1.002, 1.018, 0.889 at 18.8 Gyr | 0.008 g |
| Milky-Way-like, alt | 0.0105 | 67.28 M_b | 1.002, 1.036, 0.919 at 18.8 Gyr | 0.005 g |
| 4e8 Msun dwarf, canonical / alt | as above | as above | 0.89 to 1.04 out to 3 r_X at 5.2 Gyr | 0.003 to 0.008 g |

- Without the back-reaction (the stars forced to fall at the full pull, as the bound assumes) the same body drains
  faster and deeper than the bound. With the push dropped (mutation) nothing drains. So the back-reaction is what keeps
  the charge, and T3 is its reason.
- The outcome is graded with the field: at 3 r_X, f ends at 0.89 (x_e 0.013), 0.74 (0.025), 0.57 (0.045) and 0.31
  (0.083, the SPARC median of reading (i)). The Milky Way on reading (i) (x_e 0.11 to 0.12) is NOT SETTLED: the hold
  solve was lost at about 18 t_M.
- Limit, stated by MBF11: the held charge that keeps the unit together lies mostly beyond r_X, out to about r_M / x_e
  (780 kpc for the Milky Way). A real galaxy shares that volume with neighbours (Andromeda at about 780 kpc); this is
  not modelled.
- The fall rate itself is information: in the calibration the whole Milky-Way-like unit falls at about 1/57 to 1/68 of
  the external pull. Whether any row on record tests a galaxy's fall toward distant structure was not checked here.

## 3. What the words mean, and the rows they bear on (for Carl)

- They concern form B with mu_K = 0. They do not concern form B at P9. No gate word moves; the rows keep their grading.
- They say where a galaxy would be exposed to the drain found for hosted bodies if its stars fell at the full
  external pull. The calibration says that at the Milky Way's own graded field they do not.
- **G1 and the other SPARC rows** (the law's calibration, the a0 scale, kappa = 1/2): readings (i) and (iii) put 57 to
  68 galaxies' outer points within the drain's reach, and the information runs at those fields do drain. Reading (ii)
  exposes none at the r_t edge and 11 at the r_t / 2 edge.
- **G12** (the DR4 Milky Way curve, to 27 kpc): not exposed on the graded reading at either edge, nor within 3 Gyr.
  Under reading (i) (information) MBF11 finds the alt slope row at 27.5 kpc exposed; MBF12 finds no measured point
  exposed on its census C0 (r_t 28.5 kpc alt) and seven on the low census L1.
- **G13a** (cluster shear) and **G10** (gas-rich ultra-diffuse galaxies): neither lane counted them; not evaluated.
- **PLT1's outer-mass rows** (information, 100 to 273 kpc): exposed by the bound on every reading; in the calibration
  at the graded field f stays at 0.81 or more out to 4 r_X = 353 kpc.

## 4. How this joins the rest of the MBF work

- The isolated galaxy at the graded field is the same unit as the sum rule's (`MBF13_sum_rule/RESULT.md`): the distant
  pull acts on the baryons only, so a unit that keeps its held charge falls at g M_b / (M_b + M_tau). Part B's
  calibration is that statement in a run.
- For hosted stars and clusters the co-falling layer is not an equilibrium and is not fed by a flow
  (`MBF15_layer_jump/`, with its flow estimate); for galaxies the flow estimate does not close (about 15), and part B's
  calibration keeps the charge. So for galaxies the carried branch stays open, at the price of the slow fall.
- Part B's words do not change the hosted words in `RESULT_HOSTED.md`.

## 5. Not run, and limits

- Perpendicular geometry, circular orbits about the distant structure, tides, mu_K not 0, the single-stream reading,
  P9 (MBF11 section 6).
- The calibration's fixed, coarse-grid and box checks on the alt footing and for the dwarf.
- A choice between the two record fields for reading (iii).
