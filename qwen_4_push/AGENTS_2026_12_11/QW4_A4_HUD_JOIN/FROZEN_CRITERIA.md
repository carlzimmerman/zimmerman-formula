# QW4_A4_HUD_JOIN FROZEN CRITERIA: the G10c FRD1/HCR1 join, reconciled on the sky before any velocity is read

Lane QW4_A4_HUD_JOIN, wave 2026-12-11, question A4 of `qwen_4_push/instructions_from_claude/01_OPEN_QUESTIONS.md`.
Criteria frozen and committed ALONE, before any script, table, hash or number exists in this folder. TEST lane,
data on disk only, no network. kappa = 1/2, the share 5.41 and L* are FITTED, never derived. Footings canonical
a0 = 9.3603e-11 and alt a0 = 1.1312e-10 m/s^2 are never pooled. Adopts nothing; changes no gate word; a gate word
is the owner's dated decision.

## 0. Not blind: what is already known, and what is not

Known before this file (record, read-only):

- Astra's audit (`astra_63_push/AUDIT.md`, section G10c) found **zero exact AGC identifiers in common** between
  FRD1's eight graded objects and HCR1's 105 HUDs, and named the remedy: reconcile aliases by coordinates, hash the
  matches, freeze an explicit prospective estimator for any disjoint sample, before reading new velocities.
- HCR1's words (105 HUDs): STANDS / STANDS; corner medians -0.422 [-0.502, -0.285] canonical and -0.459 [-0.540,
  -0.323] alt against the -0.10 dex line. HCR1's FRIDA leg (9 rows, reported, not in the word): canonical J corner
  -0.220 [-0.473, -0.074] (upper reaches the line), alt -0.258 [-0.512, -0.112] (does not).
- Row-set arithmetic already checked at ID level before freezing (this is the honest disclosure): the Leisman+2017
  parent table has **115** AGC rows; the record's chain table `hiw1_table.csv` has **114** rows = 105 `HUD` + 9
  `FRIDA`; the one Leisman row absent from that chain table is AGC 114905; and the 9 `FRIDA` rows are themselves
  FRD1 objects. So the 105 HUD class is, at ID level, the complement of FRD1's Leisman-resident objects. **No
  angular separation has been computed. No velocity column of any catalogue has been read in this lane.**
- Not known before this file, and what the lane is for: whether any *sky-level* alias remains (a duplicate
  catalogue entry putting a 105-HUD within a few arcsec of a sealed FRD1 object), what the expected random-match
  count is at the chosen radius, and whether the eight sealed objects are actually carried anywhere on the
  record's chain.

## 1. The frozen questions

- **Q1 (primary).** Do FRD1's eight sealed graded objects share any sky position with HCR1's 105 HUDs at a
  separation of at most theta_match = **10.000 arcsec**? N = number of matched pairs; N_obj = number of distinct
  FRD1 objects matched.
- **Q2.** If N >= 1: score the joined rows with the frozen estimator E1 (section 6). If N = 0: report the match
  statistics and stop. The lane's words are fixed in section 8.
- **Q3 (structural).** Is the emptiness of Q1 an identifier or coordinate failure, or a sample partition? Tested by
  frozen set arithmetic on the parent tables (section 5, tests T1-T5) plus an internal duplicate-entry scan (S4).
- **Q4 (provenance).** Is each sealed FRD1 object carried on a parent catalogue on disk at all, and are the
  positions transcribed in FRD1's own inputs identical to the parent rows? (section 5, P-arm).

## 2. Frozen inputs (the script checks every sha256 at start and stops on a mismatch)

| file | sha256 |
|---|---|
| closure_2026_11_19/FRD1_frida_udg_sealed_prediction/prediction_table.csv | 6bc28f77ac26598d5e7600a16a775324166e3bbe66e6386257ef880620345a82 |
| closure_2026_11_19/FRD1_frida_udg_sealed_prediction/PREDICTION.md | 9ca24e1f453c1de8d98d7644d49b33fd4bed928c4a8089a9468289cc9ccf8154 |
| closure_2026_11_19/FRD1_frida_udg_sealed_prediction/inputs/leisman2017_table1_mrt.txt | a5a1926664b5330dc7ab3e71dceb77ade89cc9e24b56b3977fb170aab9662c24 |
| closure_2026_11_19/FRD1_frida_udg_sealed_prediction/inputs/janowiecki2019_tableA_rows.tex | afde37c4cfa2863e903de048cc850a78028d24869d652e4461d5366b0baac4b5 |
| closure_2026_11_19/HIW1_udg_hi_width_red_team/hiw1_table.csv | 7bcd6853fd23022180c82ea3d7da7d7c3c0c14ad85b5e236deb3313cea23656d |
| closure_2026_12_08/HCR1_hud_joint_corner/hcr1_table.csv | 21ecdaebf28a24351e31f7ddc470970aa743caec6a136404976520a4603fc40b |
| closure_2026_12_08/HCR1_hud_joint_corner/HCR1_CRITERIA.md | c48dd9b848c43a3135f8877ab250d289d1b97b11033239c8b55b4ac4e0cf7fe0 |
| closure_2026_12_08/HCR1_hud_joint_corner/RESULT.md | b97c2f7a8e81351d709da3f84922f9b492b3aea155cdada77dfd55ff7ea30818 |
| real_research/data/alfalfa_huds_leisman2017.tsv | b07be422ab7df813aacff68d7fd344b4215d2753b0beec538d17591edbdad562 |
| closure_2026_12_09/RAW10_g10c_raw_hi/raw10_table.csv | d6e8009349d3b686cf2afaa0aecc3a0d6a2dc109b97ec4220b4075a097ccd34c |

Column allow-list for this lane: `AGC`/`name`, `RAJ2000`, `DEJ2000`, `graded`, `set`/`kind`, and the sexagesimal
RA/Dec strings in the Janowiecki rows. **No other column may be read**; in particular no column of W50, e_W50, cz,
V_c, Delta, D_B, M_b, R, or any other velocity, width, residual or mass quantity. Control K5 enforces this on the
actual field lists the loaders return, and the run prints the field list per file.

## 3. Frozen position extraction (no alternatives, no manual overrides)

- **FRD1 sample.** The eight graded objects = distinct `galaxy` values with `graded == True` in
  `prediction_table.csv` (canonical rows). AGC number = the integer after "AGC ".
- **Position of a FRD1 object.** (a) If the AGC appears in
  `closure_2026_11_19/FRD1_frida_udg_sealed_prediction/inputs/leisman2017_table1_mrt.txt`, take that row's RA and
  Dec (decimal degrees, J2000). (b) Else, if it appears in
  `.../inputs/janowiecki2019_tableA_rows.tex`, take that row's sexagesimal RA h:m:s, Dec d:m:s (J2000) and convert
  to decimal degrees. (c) Else the object has NO position and is reported as unresolved; it contributes to no pair.
- **HCR1 sample.** The 105 rows of `hcr1_table.csv` (`name` = "AGC nnnnnn"). Position = the `RAJ2000`, `DEJ2000`
  columns of the matching AGC row in `real_research/data/alfalfa_huds_leisman2017.tsv` (decimal degrees, J2000).
  A 105-HUD row without a parent row is reported and excluded; that is a control failure (K2).
- No name matching, no SIMBAD, no NED, no VizieR, no coordinate fetched from anywhere else. No network.

## 4. Frozen match rule and radius

- Separation: s = 2 arcsin(|u1 - u2|/2) on unit vectors u = (cos d cos a, cos d sin a, sin d); exact great-circle
  angle, no RA-wrap hazard.
- A **pair** is (FRD1 object, 105-HUD) with s <= theta_match. All pairs are listed; one-to-one assignment is not
  imposed (a duplicate entry is exactly the case being hunted).
- **theta_match = 10.000 arcsec.** Justification, independent of the data: the parent catalogues are built from
  ALFALFA, whose beam is 3.5' x 3.8' FWHM, so two *distinct* HI sources in the parent table are separated by more
  than the beam scale and cannot sit within 10 arcsec of one another; the positions themselves are SDSS/AGC
  astrometry good to about 0.1-1.0 arcsec. 10 arcsec is >= 10x the worst quoted position error and 1/21 of the
  beam: wide enough that a duplicated object under two identifiers cannot escape it, far too narrow for two real
  objects to be confused. It is **not** tuned to any separation seen in the data, and it is frozen before any
  separation is computed.
- Sensitivity grid, reported with no word of its own: theta in {1, 3, 10, 30, 60, 210} arcsec (210 = one beam).
  Pre-registered expectation: N(theta) is non-decreasing in theta (control K6).

## 5. Frozen statistics, expectation, and structural tests

- **S1 observed.** N, N_obj, and the sorted pair separations (arcsec, 3 dp), with sha256 prefixes of the pair IDs.
- **S2 expected random count.** Two densities, both frozen:
  - **Density 1 (primary; the conservative one, it maximises E).** Local kNN over the 105 HUD positions:
    for each FRD1 object i, d_k,i = angular distance to its k-th nearest HUD, k = 10, and
    rho_i = (k - 1) / (pi d_k,i^2). Then E_1 = sum_i rho_i * pi * theta^2. (k = 10 fixed; k = 5 and 20 are
    reported as a sensitivity with no word.)
  - **Density 2 (sensitivity).** Global: rho_2 = 105 / A, A = the spherical area of the RA/Dec bounding box of
    the 105 HUDs, A = dRA * (sin dDec_max - sin dDec_min) sr, converted to deg^2. A bounding box over-covers a
    sparse sample, so rho_2 <= rho_1 typically; reporting both shows the emptiness does not depend on the density
    choice. The primary is the one that makes the emptiness HARDER to claim.
  - Poisson zero probability P(0) = exp(-E), and the interpretation: 0 observed against E is unremarkable.
- **S3 closest approaches.** For every FRD1 object, its distance to the nearest 105-HUD (deg, 3 dp); and the
  internal nearest-neighbour distribution of the 105 (median, min, 5th percentile) — the catalogue's own
  separation scale, so the reader can see how far 10 arcsec sits below it.
- **S4 internal duplicate scan** (reported, no pass condition of its own): the count of HUD-HUD pairs within 10
  arcsec inside the 105, and inside the 115-row Leisman parent table. A nonzero count is a finding about the
  parent catalogue and would be reported as such.
- **P-arm, parent provenance (Q4).** For each of the eight FRD1 objects, report which parent table carries it
  (Leisman MRT / Janowiecki Table A / none), and the separation between FRD1's transcribed position and that
  parent row's position (expected exactly 0.000 arcsec, because FRD1 transcribed the same rows; this is a
  provenance identity check, not an independent measurement, and is labelled so).
- **Structural tests T1-T5**, frozen thresholds: with L = the 115 AGCs of the Leisman parent table,
  H = the 105 HCR1 HUDs, F = the 9 `FRIDA` rows of `hiw1_table.csv`, D = the FRD1 AGCs found in L:
  - T1 |L| = 115 and |H| = 105 and |F| = 9.
  - T2 H intersect F is empty.
  - T3 H intersect D is empty.
  - T4 |L \ (H union F)| = 1 and that one element is AGC 114905.
  - T5 D = F union {AGC 114905} (so |D| = 10 and every FRD1 object resident in L is either an F row or AGC 114905).
  If T1-T5 all pass, the emptiness of Q1 is **structural**: within Leisman's table the 105 is exactly the
  complement of the FRD1 objects, so no coordinate radius can produce a pair except through a duplicate catalogue
  entry, and S4 measures whether such an entry exists.

## 6. Frozen estimator E1 for the joined rows (prospective; fixed before any velocity is read)

Copied in structure from HCR1's already-frozen chain (`HCR1_CRITERIA.md` section 3), restricted to the joined
rows. Nothing here is new physics or a new statistic of the population.

- Per row: R_i = 3 r_h,i at H0 = 70; V_c,i from HIW1's HI-width forward model with HCR1's central levels, then at
  HCR1's J corner parameter vector, per footing; g_B,i = nu(g_N,i / a0) g_N,i with nu(y) = 1/2 + sqrt(1/4 + 1/y)
  (HIW1 `gl`); Delta_i = log10(V_c,i^2 / (R_i g_B,i)).
- Statistic: median of Delta over the joined rows, with the 95 % interval by `boot_median` (4000 resamples, seed 11,
  per-row s_i from HIW1's formula: S_INC_HUD 0.27, S_SYS_ROT 0.10, plus the W50 error term).
- Line: **-0.10 dex** (HIW1's and INC2's own tolerance band), unchanged.
- **E1a (primary, disjoint sample): the joined rows alone.** N is at most 8 by construction (eight sealed objects,
  one pair each). The pre-registered power floor is **N_min = 46**, from the published per-row scale rather than
  from any data read here: sigma_median ~ 1.25 sigma / sqrt(N) with sigma = 0.27 dex (HIW1 `S_INC_HUD = 0.27`,
  `closure_2026_11_19/HIW1_udg_hi_width_red_team/hiw1.py` line 27), so a 2-sigma resolution of the 0.10 dex line
  needs sigma_median <= 0.050, i.e. N >= 46. **An eight-object join can therefore never score the G10c row**, and
  this is stated before the read, not discovered after it. E1a below the floor reads REPORTED ONLY, whatever its
  median.
- **E1b (secondary, pooled).** The 105 + N joined rows, same chain. This is a **change of statistic** (Astra's
  audit warning), so it is reported only and can never carry a G10c word without a separate owner decision.
- If N = 0 neither E1a nor E1b is applied; no velocity column is read at all and the run prints that fact.

## 7. Frozen hash rule (executed before any velocity is read)

- Canonical pair string: `FRD1:AGC<n>|HUD:AGC<m>` (IDs only, no separation, 6-digit zero-padded numbers).
- Canonical set strings: the eight sealed IDs sorted ascending, joined by comma, prefixed `FRD1SET:`; and `EMPTYSET`
  for the empty pair set, whose sha256 must equal sha256 of the empty byte string,
  e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855.
- Publish the first 16 hex characters of sha256 for the set and for every pair. The hashes are written to the
  results JSON by phase 1 of the script; the script's phase-2 velocity path is only reachable when N >= 1, and it
  prints `velocity columns read: NONE` otherwise. Control K7 asserts the phase order actually taken.

## 8. Frozen words (exact)

- **N = 0: `JOIN EMPTY`** with the statistics S1-S4, T1-T5 and the P-arm. Then, for G10c: **`OPEN` (no overlap to
  grade)** with the next step named — never `FAILS`, never `PASSES`, never a relabel.
- **0 < N < N_min: `JOIN FOUND` (N pairs, hashes) + `REPORTED ONLY (below the frozen power floor)`**, and G10c
  stays `OPEN`.
- **N >= N_min: `JOIN FOUND` (N pairs, hashes) + the E1a reading (`REACHES THE LINE` / `STANDS` on the joined
  subset)**; G10c's own word remains the owner's.
- Any control failure: **`NOT EVALUATED`**, no join number published.
- House words are used only in their record senses: PROVED (scope) / PROVED MODULO <named step> / OPEN (step) /
  REFUTED / NOT EVALUATED / STATEMENT FALSE. A negative result is a deliverable.

## 9. MUTATE twins and controls

Controls (all must PASS; the run exits 0 only if they do):

- **K1 matcher identity.** Self-join FRD1(8) x FRD1(8): exactly 8 pairs, every separation 0.000 arcsec.
- **K2 row resolution.** All 8 FRD1 objects have a position and all 105 HUDs resolve to a parent row; counts
  printed with their source file.
- **K3 hash determinism.** The in-process sha256 is re-derived by `shasum -a 256` on a written canonical string and
  the two agree; the empty-set hash equals the constant in section 7.
- **K4 expectation formula.** 50,000 seeded uniform draws in the 105 HUDs' RA/Dec box, each counting HUDs within
  10 arcsec, must reproduce E_2 to within 4 Poisson sigma of the Monte Carlo mean. (Validates S2's formula; the
  kNN estimate is not Monte-Carlo-able without a density model and is not tested here.)
- **K5 column allow-list.** Every loader prints the fields it returned; each must be a subset of the allow-list in
  section 2.
- **K6 radius monotonicity.** N(theta) non-decreasing across the sensitivity grid.
- **K7 phase order.** The velocity path was not entered when N = 0; the results JSON records the phase.

MUTATE twins (each must FAIL on content; the mutation run exits 0 only when every twin is caught):

- **M1 planted true pair.** Inject a synthetic HUD row = a copy of the first sealed FRD1 object displaced by
  +3.000 arcsec in Dec with a fresh AGC number. The frozen matcher must return exactly one pair, with that fresh
  number, at 3.000 arcsec.
- **M2 planted off-sky decoy.** Inject a synthetic HUD at +30.000 arcsec from a sealed object (outside 10 arcsec,
  inside the 60 arcsec sensitivity). The 10 arcsec join must stay at zero pairs; the same decoy must appear as one
  pair at theta = 60 arcsec. A decoy that matches at 10 arcsec is a twin failure.
- **M3 planted duplicate entry.** Inject an exact 0.000 arcsec copy of a sealed object under a fresh AGC number —
  the alias case the join exists to catch. It must appear as one pair at 0.000 arcsec.
- **M4 (content twin).** A radius of 0 arcsec must return zero pairs on the real catalogues and must lose M3's
  exact-duplicate pair: the twin fails if 0 arcsec still returns a pair.

## 10. Failure rules, first kill, and what this lane will not do

- A pinned sha256 mismatch stops the run at once: `NOT EVALUATED`, nothing published.
- A control failure K1-K7 voids the run: `NOT EVALUATED`.
- The first kill, named in advance: if any control fails, or if the matcher returns a pair in the real catalogues
  that S4 shows to be a duplicate entry rather than a distinct object, the word is `NOT EVALUATED` until the
  duplicate is understood. A genuine alias would be reported as `JOIN FOUND` and the duplicate-entry finding.
- This lane will not read, print or hash any velocity, width, mass or residual column; will not edit any record
  file; will not pool footings; will not fold the eight sealed objects into the 105-row statistic as if it carried
  a word; will not change any gate word; will not fetch anything.
- Every number in the report carries its source file and the hypothesis set it depends on. Nothing enters the
  record without a rerunnable script.

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no
gate word.
