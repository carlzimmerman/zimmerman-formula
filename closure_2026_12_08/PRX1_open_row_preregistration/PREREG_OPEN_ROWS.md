# PREREG_OPEN_ROWS (PRX1, 2026-12-08): how each open row of the closure sheet will be read when its deciding data land, fixed before those data exist on the record

**A registration only. It adopts nothing and changes no gate word. It takes effect only if Carl adopts it by a dated
decision; until then it is a proposal. After adoption, a change is a new dated file, never an edit of this one.**

- Sheet registered against: `closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md` (FRZ1 stage 2, origin 93242c00e9):
  under form B as adopted, 10 PASSES / 5 FAILS (G0b, G2, G10c, G11a, G13a) / 2 NOT DECIDED (G15, G16), each footing.
- kappa = 1/2 and 5.41 are FITTED. Canonical a0 9.3603e-11 and alt a0 1.1312e-10 m s^-2 are never pooled: every
  statistic below is computed and read per footing, and a row whose footings read different words prints both.
- Form B's cold component is cold dark energy, a gravitating field component, never a particle.
- No web fetch was made for this file. A fact that would need one is written UNKNOWN WITHOUT A FETCH.
- Every fact quoted from a lane was re-read from that lane's committed file for this registration (section 10).
- The Lean file `PREREG_OPEN_ROWS.lean` encodes the outcome-to-word map of section 9 as a finite table and checks it
  (exit 0); `PREREG_OPEN_ROWS_MUTATE.lean` has one entry flipped and must fail (exit 1).

## 0. How every row is read (applies to all rows)

1. **Arrival check.** When a named dataset appears, a lane first commits, alone and before reading any number from it,
   a short file that states the dataset meets this file's description (source, sample, cuts) or lists where it
   departs. A dataset that departs is read as information only unless Carl decides otherwise.
2. **One run.** The named script is run once on the new input, with only the substitutions named in the row. Its
   frozen checks (K0 reproductions, plants, MUTATE) must pass; if one fails, the row reads NOT EVALUABLE and its word
   does not move.
3. **Words follow the table.** The form B word and the like-for-like word are those of section 9 for the outcome the
   run prints. Nobody rewords them afterwards. Where section 9 names a CARL'S DECISION cell, the options are fixed
   here and only the choice is left.
4. **Like for like.** The LCDM column is LCDM's unfitted prediction on the same chain and line, as LFX1
   (e28939e218) froze its ingredients. Words: BOTH PASS, FORM B ONLY (form B fails, LCDM passes), LCDM ONLY,
   SHARED FAIL, SHARED NOT DECIDED, ONE SIDE NOT DECIDED, CANNOT BE DECIDED, NO RIVAL ANALOGUE.
5. **Nothing else moves.** No row's arrival changes another row's word, the tally rule, kappa, 5.41, the footings,
   L* = 25 pc, rule 6, P9, or the adoption of form B. The tally is recounted mechanically from the new words.

## 1. G13a, outer cluster shear (form B FAILS +4.41 / +4.07; like for like CANNOT BE DECIDED, leaning SHARED)

**On record (checked).** ZN4's grader, sample G-OUT-M3: KiDS-1000 shear at 1.42-3 Mpc around the heaviest
catalogue-Mgas500 tercile (109 clusters) of 326 eRASS1 clusters; line |Z| <= 2 in both h cells (h 0.672 / 0.686).
Form B +4.408 / +4.074 (canonical, f* 0.034; RTG13 44a4a13245 easiest cell +2.18 / +2.15, still FAILS). Form B's side
uses no hydrostatic mass, so (1 - b) cannot move form B's word. LCDM's side: LFX1 Z -1.09 / -1.30 at (1 - b) = 1.
HSB1 (result 1ef1b47f19; addendum A1 criteria aaf4e2f1af): record-only central (1 - b) 0.925 gives -1.93 / -2.10,
FAILS; range 0.85-0.95 straddles LCDM's line at (1 - b) about 0.934, so CANNOT BE DECIDED. HSB1 A2 (afb719638e):
on eRASS1's weak-lensing-calibrated M500 x q, central q = 1 gives -2.24 / -2.57, FAILS; LCDM's line at q about 0.946;
sigma_M 0.14 (KiDS), joint 5-7 %; CANNOT BE DECIDED. Both lean SHARED FAIL; none reads FORM B ONLY.

**(a) Deciding data.** Two independent pieces; neither is on the record today.
- **Form B side, D13-B:** outer tangential shear at 1.42-3 Mpc around the same eRASS1 G-OUT-M3 clusters from a
  survey other than KiDS-1000 or a deeper KiDS release (for example KiDS-Legacy, DES Y6, HSC, Euclid). Produced by those
  survey teams. Whether such a profile is public: UNKNOWN WITHOUT A FETCH.
- **LCDM side, D13-L1 (hydrostatic route):** a direct hydrostatic vs weak-lensing (1 - b) at R500 for eRASS1-like
  clusters (z ~ 0.3, M500 ~ 3e14), central value with a total error of +-0.015 or better. Produced by an X-ray plus
  weak-lensing team. Not on record (record-only range 0.85-0.95). Existence elsewhere: UNKNOWN WITHOUT A FETCH.
- **LCDM side, D13-L2 (hydrostatic-free route):** eRASS1's weak-lensing mass scale at M500 ~ 3e14, z ~ 0.3, to +-2 %
  (today KiDS 14 %, joint 5-7 %). Produced by the eRASS1 or a weak-lensing team. Not on record.

**(b) Line and statistic, each footing.**
- Form B: ZN4's G-OUT-M3 Z, the frozen grader with only the shear profile and its covariance replaced; line |Z| <= 2
  in both h cells. PASSES if |Z| <= 2 in both cells, else FAILS.
- LCDM: `hsb1.py` (route L1) or `hsb1_a2.py` (route L2) unchanged except the new (1 - b) or q and its range. LCDM
  PASSES if |Z| <= 2 at the new central value and at both ends of its range; FAILS if |Z| > 2 at all three;
  CANNOT BE DECIDED otherwise. The interpolated lines 0.934 and 0.946 are not used to read the word; the run is.
- If routes L1 and L2 both report and their LCDM words differ, the LCDM word is CANNOT BE DECIDED.

**(c) Outcome to words.** Form B word as above; like for like:

| form B | LCDM | like for like |
|---|---|---|
| FAILS | FAILS | SHARED FAIL |
| FAILS | PASSES | FORM B ONLY |
| FAILS | CANNOT BE DECIDED | CANNOT BE DECIDED |
| PASSES | FAILS | LCDM ONLY |
| PASSES | PASSES | BOTH PASS |
| PASSES | CANNOT BE DECIDED | CANNOT BE DECIDED |
| no D13-B (today) | today | FAILS; CANNOT BE DECIDED, leaning SHARED (HSB1 A1, A2) |

**(d) Does not change.** Form B's cold share (5.41 x the measured baryons), f*, rule 6, ZN4's line, G13b-d, and
G13's parent rule (G13 FAILS if any sub-row FAILS).

## 2. G15, the registered DR4 wide-binary label (CANNOT BE DECIDED, each footing)

**On record (checked).** Outcome map `dr4_outcome_map.py`, result c0fc9548db: gamma-hat 1.1375 / 1.1575, sigma_fit
0.0475 / 0.0487, sigma_sys(b) 0.0412 / 0.0300, sigma_b 0.0629 / 0.0572, Arm A anchor 1.1614 / 1.1917, k = 3; label
UNDECIDED both footings. LAW_FIRST_EXCLUDED ("v3s survives", Newton side) if anchor - gamma-hat >= 3 sigma_b;
SCREENED_EXCLUDED (boost side) if gamma-hat - 1 >= 3 sigma_b; BOTH_EXCLUDED if both; no verdict if sigma_sys(b) is at
or above the gate (0.048 / 0.058), if robustness definitions (a), (e), (g2) disagree, if gamma-hat > 1.23 (guard) or
gamma-hat <= 1 - 3 sigma_b. The registered 7,416-pair DR4 catalogue and its label are frozen and are not re-read.

Facts that bear on the decider (checked):
- DLC1 (13f824920d): our frozen estimator on Devine's Tier 1 pairs inside our domain reads 1.1700 +- 0.0500 /
  1.1625 +- 0.0525: HIS ESTIMATOR CARRIES THE DIFFERENCE. 62 % of his pairs lie outside 2-30 kAU (not tested).
- DR4TS1 (9ccbf0029c): of eight companion-fingerprint tests, four had power; three split as companions predict, one
  as a boost predicts; the statistics cannot exclude a boost under a companion population.
- DR4EA1 frozen criteria (closure_2026_12_03/DR4EA1_epoch_screen/FROZEN_CRITERIA.md): the epoch-astrometry screen
  cannot separate Newton from a 10 % boost at 3 sigma; companions at 30-1,000 AU are invisible to 66 months of
  astrometry at 100-500 pc.
- EBM1 (criteria da4962e05d) and DLC2 (criteria 2aba91b1be) are in flight; this file reads neither.

**(a) Deciding data, D15.** A wide-binary sample whose selection is frozen before its astrometry is read: the frozen
builder and cuts (2-30 kAU, |b| > 15 deg, G < 17, the registered cut list) applied to a Gaia release after DR4 (DR5).
Produced by ESA's Gaia DR5 and our frozen builder. DR5's release date: UNKNOWN WITHOUT A FETCH. Any further sample built
from DR4 data in hand is post hoc (DR4's gamma-hat is known) and reads as information only.

**(b) Line and statistic.** The frozen pipeline (sha256 7c884e0e...) and `dr4_outcome_map.py`, both unchanged, with the
same anchors (1.1614 / 1.1917) and k = 3; sigma_sys(b) recomputed by the frozen O12 procedure on D15. Read per footing.

sigma_b needed (computed from the map's rows; sigma_fit scaled as N^(-1/2) from 7,416 pairs, an assumption):

| what | canonical | alt |
|---|---|---|
| a label wherever gamma-hat lands (the UNDECIDED band closes): sigma_b <= (anchor - 1)/6 | **0.0269** | **0.0320** |
| ... sigma_fit needed at today's sigma_sys(b) | impossible: sigma_sys(b) 0.0412 > 0.0269; needs sigma_sys(b) itself below 0.0269 | 0.0110 (about 19.6 x 7,416 pairs) |
| a label if the truth is Newton or the anchor: sigma_b <= (anchor - 1)/3 | **0.0538** | **0.0639** |
| ... sigma_fit needed at today's sigma_sys(b) | 0.0345 (about 1.9 x pairs) | met today (0.0564 > 0.0487) |
| a boost-side label at today's gamma-hat: sigma_b <= (gamma-hat - 1)/3 | 0.0458 | 0.0525 |
| ... sigma_fit needed at today's sigma_sys(b) | 0.0200 (about 5.7 x pairs) | 0.0431 (about 1.3 x pairs) |

So on the canonical footing no sample size alone closes the band: the systematic floor sigma_sys(b) must come down.

**(c) Outcome to words (each footing).**

| D15 label | G15, form B | G15, like for like (LCDM predicts 1.000) |
|---|---|---|
| LAW_FIRST_EXCLUDED (Newton side) | **PASSES** (form B predicts gamma_v - 1 = 8.1e-6 at 20 kAU) | BOTH PASS |
| SCREENED_EXCLUDED (boost side) | **FAILS** | SHARED FAIL |
| BOTH_EXCLUDED | **FAILS** | SHARED FAIL |
| UNDECIDED, gate, robustness, guard or sub-Newton | CANNOT BE DECIDED WITH DATA IN HAND | SHARED NOT DECIDED |
| no D15 (today) | CANNOT BE DECIDED WITH DATA IN HAND | SHARED NOT DECIDED |

**(d) Does not change.** The registered DR4 label (UNDECIDED), the frozen pipeline and outcome map, the anchors, the
Newton-side wording ("v3s survives", never "confirmed"), and kappa's fitted status.

## 3. G2, wide binaries in Arm A's band (FAILS, each footing; like for like SHARED FAIL)

**On record (checked).** Form B is Newtonian at binaries: gamma_v - 1 = 8.1e-6 at 20 kAU (CQ2 95303af61c). G2's line
is Arm A's band, the law's own forecast (anchor 1.1614 / 1.1917). LCDM predicts 1.000 (LFX1). ALT1 (f2e17f6df2): under
G6's central reading no one-switch, one-variable screen passes G2 and G6 together. Form B-G (RGT2, SFA1's Gaussian
filter at ell 6.978 kAU) passes G2 post hoc, at the edge, and fails G6; its C5 lift is UNSTABLE (SFR1 babb31f6f7: no
ghost, unfiltered negative charge grows), and SFR1 A2 (fa221e571d) finds a charge filter changes the law.

**(a) Deciding data.** D15 of section 2 (the same sample decides both rows). No other dataset is registered for G2.

**(b) Line.** G2's own line is unchanged: gamma in Arm A's band. G2 is read from D15's label of section 2.

**(c) Outcome to words.**

| D15 label | G2, form B | like for like | beside the word |
|---|---|---|---|
| LAW_FIRST_EXCLUDED (Newton side) | **CARL'S DECISION between two options fixed here:** (G2-K) G2 kept as written: FAILS (the band itself is excluded by the data); (G2-R) G2 retired as data-contradicted: the row leaves the tally, recorded as RETIRED, with the reason "the law's own band is excluded at 3 sigma by a registered sample". No third option. | G2-K: SHARED FAIL. G2-R: RETIRED for both | G15 reads PASSES for form B |
| SCREENED_EXCLUDED or BOTH_EXCLUDED (law's size) | **FAILS** (unchanged) | SHARED FAIL | G15 FAILS for form B. Form B-G's G2 pass (post hoc, at the edge) is printed beside with its words: G8 UNSTABLE (SFR1), G6 FAILS (RGT2). Form B-G is not adopted by this file |
| no label, or no D15 (today) | FAILS | SHARED FAIL | |

**(d) Does not change.** Form B's L* screen; form B-G stays NOT GRADED FOR THIS COMPLETION on the sheet; no carrier is
adopted (C5 GHOST, generalised QUMOND UNSTABLE in cold sheets, HSK's key edge about 17 AU stay as section 3 of the
sheet).

## 4. G6, outer globular clusters (PASSES for form B; registered because it decides the binary sector's fork)

**On record (checked).** P4R1 (95a814004c): Pal 4's rejection of the unscreened law is NOT ROBUST on both footings;
every justified one-factor cell reads NEWTON PREFERRED, the justified corner reads FORM B CONSISTENT (Delta -0.92 /
-0.62). The load-bearing input is Pal 4's stellar M/L (Baumgardt's MF slope, Ups 0.60). P4R1 names the deciding datum:
multi-epoch velocities of about 35-40 Pal 4 stars, or a direct low-mass star count below 0.5 Msun. No Pal 4 radial
velocities after Frank 2012 are on record. ALT1: which of form B (G6 passes) and a G2-passing screen (G6 central fails)
holds is decided by Pal 4's data.

**(a) Deciding data, D6.** Either (i) a multi-epoch radial-velocity set of at least 35 Pal 4 member stars, or (ii) a
direct count of Pal 4's stars below 0.5 Msun giving its stellar M/L. Produced by a spectroscopic or deep-imaging team.
Existence after Frank 2012: UNKNOWN WITHOUT A FETCH.

**(b) Line and statistic.** `p4r1.py` unchanged, with D6 added as a new dataset row (i) or a new measured M/L prior (ii);
every justified cell and the frozen corner re-run, both footings. Form B's G6 reads D10's frozen floor procedure
(3ac0573063) with the same substitution: PASSES if the floor L95 <= 25 pc and the L* = 25 pc column is not rejected
(p >= 0.0027); else FAILS. LCDM's column is the same grader's Newton column (globulars carry no halo in LCDM): PASSES
unless Newton is rejected at p < 0.0027. These two lines are PROPOSED here for adoption.

**(c) Outcome to words.**

| D6 outcome | G6, form B | like for like | beside (information) |
|---|---|---|---|
| rejection of the unscreened law ROBUST (corner NEWTON PREFERRED), L* = 25 pc not rejected | PASSES | BOTH PASS | the G2-passing screen class's G6 FAILS stands (ALT1 reading a) |
| rejection NOT ROBUST, L* = 25 pc not rejected (as today) | PASSES | BOTH PASS | ALT1 reading (b): one-switch variable exists |
| L* = 25 pc rejected, Newton not rejected | FAILS | FORM B ONLY | |
| L* = 25 pc rejected, Newton rejected | FAILS | SHARED FAIL | |

**(d) Does not change.** L* = 25 pc, PAL1's Pal 14 exclusion (tides), D10's other clusters, and G2's word.

## 5. G10c, gas-rich HUDs and AGC 114905 (FAILS, each footing; like for like SHARED FAIL)

**On record (checked).** HCR1 (bb04c521d0): joint justified corner, 105-HUD median -0.422 [-0.502, -0.285] /
-0.459 [-0.540, -0.323]; line -0.10 on the upper 95 % end ("REACHES THE LINE" if >= -0.10, else STANDS); STANDS both
footings. AGC 114905 at J: -0.658 / -0.697, far below. LCDM on the same chain (LCU1's 8 combinations) -0.27 to -0.46,
all FAILS LOW; R1 + NFW -0.361 [-0.495, -0.265]. The rotation-curve shape R_t rests on one resolved curve (Shi+2021,
AGC 242019).

**(a) Deciding data, D10c.** Resolved 2D HI (interferometric velocity fields giving kinematic inclinations and rotation
curves) for HUDs of the 105, at least 12 objects, plus AGC 114905's measured inclination and distance from such data.
Produced by radio interferometer teams. Not on record beyond AGC 242019 and AGC 114905's published values. Existence of
more: UNKNOWN WITHOUT A FETCH. The count 12 is the starting session's figure; HCR1's RESULT names no count; Carl may
change it before adoption.

**(b) Line and statistic.** `hcr1.py` unchanged, the J corner, except that each resolved object's measured inclination
and R_t replace the population values for that object. Line -0.10 on the 105-HUD upper 95 % end, and the same line on
AGC 114905's own interval. LCDM: the same run's LCU1 primary combination (R1 + NFW) at the same line. Information only:
the resolved subset alone.

**(c) Outcome to words.** G10c PASSES only if both the HUD median and AGC 114905 reach the line.

| form B | LCDM (R1 + NFW) | G10c, form B | like for like |
|---|---|---|---|
| both reach | reaches | PASSES | BOTH PASS |
| both reach | stands | PASSES | LCDM ONLY |
| either stands | reaches | FAILS | FORM B ONLY |
| either stands | stands | FAILS | SHARED FAIL |
| no D10c (today) | | FAILS | SHARED FAIL |

**(d) Does not change.** G10a, G10b, G10d words; the external-field cells (not a correction); G10's parent rule.

## 6. G11a, KiDS outer lensing at 0.5-1.1 Mpc (FAILS, each footing; like for like SHARED FAIL)

**On record (checked).** FBR1 (e5a27bfff3), KRR1's harness with rule 6 at P9 (B21 raw ESD): 0.5-1.1 Mpc short by
+0.142 dex (+6.2 sigma) / +0.139 (+6.0 sigma) (sheet, `fbr1_g11a_audit.out`); the same word in every R_3 variant;
grade = every radius group within 2 sigma and chi^2 p >= 0.01. LCDM on ISO1's chain (LFX1) fails every corner, CENTRAL
chi^2 8954 against form B 199 / 196. EFG1 (7e7dc56105): the external field does not supply the missing lensing.

**(a) Deciding data, D11a.** A raw excess-surface-density profile, 0.08-2.7 Mpc, for isolated lenses binned as KRR1's,
from a lensing release after KiDS-1000 (KiDS-Legacy or Euclid), with the measured stellar-mass scale the record's EMR1
correction uses. Produced by those survey teams. Public today: UNKNOWN WITHOUT A FETCH.

**(b) Line and statistic.** `fbr1_g11a.py` (form B) and `lfx1_g11a.py` (LCDM, ISO1 chain), unchanged except the ESD,
its covariance and the lens catalogue; CENTRAL corner graded; R_3 variants c, m, p. PASSES if every radius group lies
within 2 sigma and chi^2 p >= 0.01 at CENTRAL in every R_3 variant; FAILS if it fails in every variant; CANNOT BE
DECIDED if the variants disagree.

**(c) Outcome to words.**

| form B | LCDM | like for like |
|---|---|---|
| PASSES | PASSES | BOTH PASS |
| PASSES | FAILS | LCDM ONLY |
| FAILS | PASSES | FORM B ONLY |
| FAILS | FAILS | SHARED FAIL |
| variants disagree | any | CANNOT BE DECIDED (form B word CANNOT BE DECIDED WITH DATA IN HAND) |
| no D11a (today) | | FAILS; SHARED FAIL |

**(d) Does not change.** G11b, G11c, rule 6's layout, P9, and the record's EMR1 / ISO1 corrections.

## 7. G16, the Milky Way's vertical field from pulsar accelerations (NOT DECIDED by Carl's decision 12-07n)

**On record (checked).** Decision 12-07n (a65f045012) and `G16_ROW_2026-12-07n.md`: form B's vertical rows are scored
kill-only on a bracket of three readings (RM-v, RM-phi round; PD / exact field), decision 2026-11-24b; PSR1 graded the
exact field only (FAILS alone, 2 to 4 sigma, flag NEITHER DESCRIBES THE DATA). The round reading was read on the pulsars
only after the result. The row file's PROPOSED re-grade rule: FAILS if a grade frozen beforehand puts the data at 3
sigma or more from every reading; NOT DECIDED otherwise; no route to PASSES without an equation fixing the cold
component's shape around a disc. Data already used: the 69 open rows (Moran+2024 29, Donlon+2024 26, Chakrabarti+2021
14); RKZ2 / RKZ3 local K_z rows; RKZ4's 43 rows of one source.

**(a) Deciding data, D16 (not yet used in any grade).** Either (i) line-of-sight accelerations from binary-pulsar
period-derivative timing for pulsars not among the 69 rows, or (ii) a vertical-force profile K_z(R, |z|) derived from
Gaia DR4 astrometry and radial velocities by a published analysis (not RKZ4's source). Produced by pulsar-timing teams
(i) or Milky Way dynamics teams (ii). Public today: UNKNOWN WITHOUT A FETCH.

**(b) Line and statistic (blind).** Before D16's measured values are read: RM-v, RM-phi (never built on pulsars; it is
built and its field file hashed first), the exact field and the predicted halo are frozen per footing; the lookup
seals measured values as PSR1 did, opening only names, positions, distances and errors. Kill-only line: a reading is
excluded at d >= 3 (scalar) or p < 0.0027 (vector). The round reading RM-v is also graded alone, blind, as information:
CONSISTENT (p >= 0.05), EXCLUDED (p < 0.0027), else NEITHER.

**(c) Outcome to words.**

| bracket (all three readings) | predicted halo | G16, form B | like for like |
|---|---|---|---|
| all three excluded | excluded | FAILS | SHARED FAIL |
| all three excluded | not excluded | FAILS | FORM B ONLY |
| at least one survives | excluded | NOT DECIDED | ONE SIDE NOT DECIDED |
| at least one survives | not excluded | NOT DECIDED | SHARED NOT DECIDED |
| no D16 (today) | | NOT DECIDED | SHARED NOT DECIDED |

A blind CONSISTENT for RM-v does not make G16 PASSES under this table. Whether it should is a CARL'S DECISION left open:
options (G16-H) hold the table as written; (G16-P) allow PASSES only once an equation of the record fixes the round
shape and that one shape is graded blind on D16.

**(d) Does not change.** The exact-field FAILS printed beside; the note that G16 was made a gate after grading; RKZ4's
alt-footing reading (information).

## 8. Rows with no data decider

**G0b (FAILS; like for like NO RIVAL ANALOGUE).** Theory only; no dataset can move it. Copied as they stand:
- JCL1 (`closure_2026_11_28/JCL1_joint_closure_statement/JOINT_CLOSURE_STATEMENT.md`, committed in 444884c68c),
  section 9, "What would reopen it": "A term outside the family that does what section 5 says the family cannot: source
  the law without the conserved charge, hold two lengths, pay the switch, and carry energy away." And: "For AEK1
  specifically: a non-spherical, relativistic solution of the frame that does not fold, one mode speed that serves every
  mass, and a healthy keep-out for the cold part. None is on the record."
- SWE1 (fc0ce530b3): the supply leg (route C2) reads SUPPLY WALL DEPENDS ON THE FIELD (crossing at about 0.0140 a0;
  gone at 0.02 a0, standing at the Milky Way's field). "G0b is not moved. Its deciding number is delivery (route C3):
  with the law on, a seeded patch turns around 2.0 M_b against 5.78-21.41 / 6.39-23.58 M_b needed inside R_k (CSD1)."
- Registered reading: G0b stays FAILS until a lane with criteria frozen first derives rule 6's charge from the action's
  own clock flow (the sheet's "single thing"); then Carl decides the word. No data row.

**G8's printed flag (G8 PASSES by decision, light-cone criterion A FAILS beside).** SFR1 A4 (e184ca958b): G8 FLAG
STANDS, BOUNDED: form B's clock charge is negative in external-field lobes (1e11 galaxy at 1 a0; 1e9 dwarf at 0.1 and
1 a0), growth 60-300 Myr, 30-170 e-folds over 10 Gyr at rest in the khronon frame. A5 (55987e5c2b): advective gain
<= 7.7 e-folds except the slow dwarf at 0.1 a0 on alt (12.0, longest chord; hangs on the assumed R_3 edge).
**Registered: no observation on the record can turn the flag into a word.** No lane maps the mode's amplitude to a
metric, potential or kinematic observable: the growth law is linear with no saturation, and the khronon's frame is
inferred, not solved for a moving body. The first step would be theory (a saturated amplitude and its imprint on a slow
dwarf satellite in a 0.1 a0 field), not data. The flag moves only by Carl's wording decision (A4: whether D2's
exclusion extends to a negative-charge lobe).

## 9. The outcome-to-word table (encoded in `PREREG_OPEN_ROWS.lean`)

| case | form B word | like for like |
|---|---|---|
| G13a today | FAILS | CANNOT BE DECIDED |
| G13a B FAILS, L FAILS / PASSES / CBD | FAILS | SHARED FAIL / FORM B ONLY / CANNOT BE DECIDED |
| G13a B PASSES, L FAILS / PASSES / CBD | PASSES | LCDM ONLY / BOTH PASS / CANNOT BE DECIDED |
| G15 LAW_FIRST / SCREENED / BOTH / no label / today | PASSES / FAILS / FAILS / CBD / CBD | BOTH PASS / SHARED FAIL / SHARED FAIL / SHARED NOT DECIDED / SHARED NOT DECIDED |
| G2 LAW_FIRST | CARL'S DECISION (G2-K FAILS or G2-R RETIRED) | CARL'S DECISION (SHARED FAIL or RETIRED) |
| G2 SCREENED / BOTH / no label / today | FAILS | SHARED FAIL |
| G6 robust / not robust / 25 pc rejected, Newton ok / both rejected | PASSES / PASSES / FAILS / FAILS | BOTH PASS / BOTH PASS / FORM B ONLY / SHARED FAIL |
| G10c B reach, L reach / stands; B stands, L reach / stands; today | PASSES / PASSES / FAILS / FAILS / FAILS | BOTH PASS / LCDM ONLY / FORM B ONLY / SHARED FAIL / SHARED FAIL |
| G11a same 2 x 2; variants disagree; today | as G10c; CBD; FAILS | as G10c; CANNOT BE DECIDED; SHARED FAIL |
| G16 killed x halo killed / not; survives x killed / not; today | FAILS / FAILS / NOT DECIDED / NOT DECIDED / NOT DECIDED | SHARED FAIL / FORM B ONLY / ONE SIDE NOT DECIDED / SHARED NOT DECIDED / SHARED NOT DECIDED |
| G0b today | FAILS | NO RIVAL ANALOGUE |
| G8 today (flag beside) | PASSES | (not on LFX1's ledger; not a fail) |

Every "today" case reproduces the closure sheet's word and LFX1 / HSB1's like-for-like word, so adopting this file moves
nothing until data land. (CBD = CANNOT BE DECIDED WITH DATA IN HAND.)

## 10. Sources re-read for this file (commit, file)

- Closure sheet 93242c00e9 `FRZ1_record_freeze/CLOSURE_SHEET.md`.
- HSB1 1ef1b47f19, A1 aaf4e2f1af, A2 afb719638e: `HSB1_hydrostatic_bias_g13a/RESULT.md`, `HSB1_CRITERIA.md`.
- LFX1 e28939e218 `LFX1_like_for_like_fail_ledger/RESULT.md`.
- Outcome map c0fc9548db: `dr4_push_2026_11_05/DP3_release_day/dr4_outcome_map.py`, `release_2026_12_02/outcome_map_dr4.json`, `RESULT_WIDE_BINARIES_2026-12-02.md`.
- DLC1 13f824920d; DR4TS1 9ccbf0029c (`closure_2026_12_05/DR4TS1_companion_fingerprint_splits/RESULT.md`);
  DR4EA1 `closure_2026_12_03/DR4EA1_epoch_screen/FROZEN_CRITERIA.md` lines 9-10.
- ALT1 f2e17f6df2; RGT2 `closure_2026_12_08/RGT2_form_bg_regrade/RESULT.md`; SFR1 babb31f6f7, A2 fa221e571d,
  A4 e184ca958b, A5 55987e5c2b.
- P4R1 95a814004c; HCR1 bb04c521d0 (and `HCR1_CRITERIA.md` lines 76, 88); FBR1 e5a27bfff3.
- Decision 12-07n a65f045012; `closure_2026_12_07/PSR1_pulsar_line_of_sight_accelerations/G16_ROW_2026-12-07n.md`,
  `PSR1_INPUTS.md`; `prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-11-24b_DR4_MILKY_WAY_SEAL.md` section 2.
- JCL1 (in 444884c68c); SWE1 fc0ce530b3.

## 11. Decisions this file leaves to Carl

1. Adopt this registration or not (dated decision); until then nothing here binds.
2. G2 if D15 lands on the Newton side: keep G2 as written (FAILS) or retire it as data-contradicted.
3. G16: whether a blind pass of a round reading may ever give PASSES (options G16-H / G16-P).
4. G8: whether the bounded negative-charge lobe counts under D2's exclusion (a wording decision; no data can decide it).
5. The registered estimator for D15 stays our frozen pipeline unless Carl decides otherwise after EBM1 / DLC2 report.
6. The G6 and G13a LCDM lines and the G10c minimum count (12) are PROPOSED here and can be amended before adoption.

Adopts nothing. Changes no gate word. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Cold dark energy, never a
particle, in form B.
