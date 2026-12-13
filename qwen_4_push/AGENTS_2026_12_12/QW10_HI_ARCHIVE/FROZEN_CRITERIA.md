# QW10_HI_ARCHIVE — FROZEN CRITERIA

Lane `qwen_4_push/AGENTS_2026_12_12/QW10_HI_ARCHIVE/`. Written and committed **alone**, before any script, number
or output exists in this folder. Frozen question, search scope, detection and admissibility rules, extraction
method, statistics, controls, twins, words and failure rules.

Information only: this lane adopts nothing, changes no gate word, edits no record file and no sibling lane.
kappa = 1/2; the share 5.41 and L* are FITTED. Canonical a0 = 9.3603e-11 m/s^2, alt a0 = 1.1312e-10 m/s^2;
footings are never pooled. Cold dark energy is a gravitating field component, never a particle. No network. No
fabricated number: every value printed is produced by a committed script from a file in this repository.

## 1. The frozen question

**Does this repository's own archive — the astra corpora and every raw / FITS / cube / moment-map directory,
tracked or untracked — hold (a) resolved 2-D HI observations meeting PRX1's D10c for any HUD of the 105 beyond
the ten QW9_G10C_HI_READING counted, enough to reach D10c's floor of 12, and (b) a measured (non-flow) distance
for AGC 114905? If it does, extract the measured inclinations and rotation-curve nodes to D10c's definition on
the enlarged admissible set and compute the G10c reading. If it does not, close NO-DATA with the exact absence
statement.**

D10c, quoted verbatim (`closure_2026_12_08/PRX1_open_row_preregistration/PREREG_OPEN_ROWS.md` §5(a)):

> Resolved 2D HI (interferometric velocity fields giving kinematic inclinations and rotation curves) for HUDs of
> the 105, at least 12 objects, plus AGC 114905's measured inclination and distance from such data. Produced by
> radio interferometer teams.

The statistic, quoted verbatim (same file, §5(b)):

> `hcr1.py` unchanged, the J corner, except that each resolved object's measured inclination and R_t replace the
> population values for that object. Line -0.10 on the 105-HUD upper 95 % end, and the same line on AGC 114905's
> own interval. LCDM: the same run's LCU1 primary combination (R1 + NFW) at the same line. Information only: the
> resolved subset alone.

Baseline taken as **input, not re-derived here**: QW9_G10C_HI_READING's admissible count, **N_strict = 10,
N_permissive = 11** (committed `f7480c52f6` criteria; result `e250085f7e`). This lane re-verifies that baseline
from the committed tables (K3) and adds only objects the archive scan finds that QW9's record audit did not
count. Nothing about G10c's gate word (FXG10's NO ROUTE / FAILS) is re-read or changed.

## 2. Search scope (frozen before any scan)

**In scope:** every regular file under the repository root, **including untracked and gitignored files**, except
these tool / dependency / version-control trees, which are not archive data:

- `.git/`, any `.venv*` or virtualenv, `**/site-packages/`, `**/node_modules/`, `**/.pytest_cache/`,
  `**/.ruff_cache/`, `**/.research-cache/`, and the vendored CASA/astropy trees under
  `deepseek_push/AGENTS_2026_12_10/*/casa*/`.

**Explicitly read corpora** (the task's named corpora): `astra_63_push/` in full (including `core/`, `join/`,
`gravity/`, `CLOSURE.md`, `CHAIN.md`, `THEORY.md`, `AUDIT.md`, `WAVE4_CLOSE.md`), `astra_goal_2026_11_03/` in
full, `astra_goal_2026_11_05/`, `deepseek_push/astra_spawn_ideas/` in full (including the 2017-2026 measurement
corpus), and every path in the repository whose name contains `astra`.

**Explicitly classified directories** (the raw / FITS / cube / moment-map class): every directory named `raw*`,
`*cube*`, `*moment*`, `*fits*`, `data/`, or holding a FITS file; plus `_external_data/`, `data_assembly/`,
`real_research/data/`, `finish_2026_11_04/FN4_galaxy_rows_data/`, `reviews/`, `campaign_fresh_gravity/`.

**File classes examined:** (i) every FITS (`.fits`, `.FITS`, `.fit`, `.fits.gz`), header parsed, dimensionality
and spectral axis classified; (ii) every tar/zip archive, member list inspected; (iii) every `.npz`/`.npy`, name
and array-key screened for cube / velocity-field content; (iv) text, table and code files, screened for the 105
HUD identifiers, `AGC 198596`, `AGC 114905`, and the keywords `cube`, `moment`, `rotation curve`, `tilted ring`,
`3D Barolo`, `inclination`, `TRGB`, `distance`.

**Completeness printed by the scan:** files visited; FITS parsed; FITS unreadable (each with its error, never
silently skipped); spectral cubes found (path, NAXIS, NAXIS3, CTYPE3, OBJECT, BUNIT, size, tracked/untracked);
archives opened and member counts; `npz`/`npy` screened. A file that cannot be read is reported as a limit, not
as an absence.

## 3. Detection and admissibility (A1-A5, quoted from D10c as QW9 froze them)

A candidate object is **ADMISSIBLE** only if all five hold; each test prints its verdict and its source file.

- **A1 — of the 105.** The object's name is a row of HCR1's 105-HUD table
  (`closure_2026_12_08/HCR1_hud_joint_corner/hcr1_table.csv`). AGC 114905 is the D10c companion row and is not
  one of the 105; FRIDA/FRD1 objects (AGC 242019, AGC 103435, AGC 198477 and the rest) are not one of the 105.
- **A2 — resolved 2-D HI on record.** A committed interferometric product or a committed transcription of one:
  a cube-derived per-object fit (FMX1 v5b, RHC1 v1), a published per-ring / 3-D Barolo table (MP2019/MP2020,
  Shi+2021, Siljeg+2024, MALS), or the record's own cube reduction. Single-dish widths (ALFALFA W50, RAW10's
  91-row rebuild), channel-map half-widths (Mirashi+2026 via MIR1), optical axis ratios and Sigma_HI-only
  profiles (FRIDA I) are NOT resolved 2-D velocity fields and are excluded, with the reason printed.
- **A3 — measured inclination.** The inclination is measured from that data (kinematic fit, 3-D tilted ring, or
  HI-morphological fit to the moment-0 map). Population / statistical inclinations, single-dish-derived tilts and
  optical-only b/a are not admissible.
- **A4 — rotation curve.** At least one measured circular speed at a measured radius from that same data
  (permissive), and at least two velocity nodes with a fitted curve rather than a single outer-ring ROT-ONLY
  value (strict). A velocity field shown only as a figure, with no tabulated or committed speed at a measured
  radius, fails A4.
- **A5 — distance on record.** A distance for the object exists in the record (flow distances count for A5; a
  primary/TRGB distance is noted where it exists).

Two counts are reported side by side: **N_strict** (A1-A5, >= 2 nodes) and **N_permissive** (A1-A5, >= 1 node).
D10c's floor is **12**. A "new" object is an admissible object not in QW9's counted sets; the count is always
recomputed from the printed per-object table, never typed.

## 4. What does not count (frozen exclusions)

- Single-dish HI spectra and width tables (ALFALFA W50, NED `fits.gz` spectra, RAW10);
- moment-0-only profiles, channel-map half-widths, optical b/a inclinations;
- FITS with three planes but **no spectral axis** (e.g. Legacy DR10 optical cutouts, NAXIS3 = 3, CTYPE3 empty);
- high-redshift ALMA cubes, NGC 5557's tidal-dwarf cube, NGC 5023 / UGC 8286 HALOGAS cubes, IC1613 cubes and
  moment maps, DDO 154 / DDO 168 / DDO 87 LITTLE THINGS cubes: none is a row of the 105 (A1 fails), each printed
  with its reason;
- AGC 242019 and every FRIDA object: not one of the 105 (A1 fails);
- paper figures (moment-1 PNGs, global-profile-fit PDFs) without tabulated speeds: A4 fails;
- an untracked paper text or untracked cube: an archive object, **provenance only** — no paper number becomes a
  graded value; admissibility rests on committed transcriptions;
- a Hubble-flow, cz-, luminosity- or flow-model distance is **not** a measured distance (frozen AGC clause,
  §5).

## 5. The AGC 114905 clause (frozen)

Separate from the count. Its **measured inclination** must be on record from resolved 2-D HI data (it is:
25 +- 4 deg from the record's own reduction of the public VLA data, RAW_CUBE S1; 31 +- 2 deg MP2024; 32 +- 3
MP2022; 35.7 +- 5.7 RHC1 v1; 37.67 +- 4.20 FMX1 v5b). Its **measured distance** must be a distance **not derived
from the Hubble flow**: a primary distance (TRGB / Cepheid / SBF / SN Ia / maser) or an explicitly measured
geometric distance. A cz-based luminosity distance, an ALFALFA flow-model distance, a peculiar-velocity model
of the flow, or a fit-preferred distance under a theory all read **ABSENT**. The clause reads PRESENT only if
both halves are present.

## 6. Cube extraction to D10c's definition (frozen method)

Applied to **every spectral cube the scan finds** whose FITS `OBJECT` resolves to a HUD of the 105 or to
AGC 114905. The record's own committed machinery is used **unchanged** where it exists:

1. Load with `closure_2026_12_09/RHC1_resolved_hud_kinematics/fm.py::load_cube` (read-only import or faithful
   copy, no edit), which converts the spectral axis to barycentric km/s and reads the beam.
2. Mask with `fm.make_mask` (3 sigma on 1-beam-smoothed channels, largest component, one-pixel dilation).
3. Moment maps with `fm.moments` (moment-0 Jy/beam km/s; moment-1 intensity-weighted velocity).
4. **i_kin (primary)** = the record's committed 3-D kinematic fit for that object where one exists (FMX1 v5b
   posterior median from `fmx1_table.csv`). **i_morph** = this lane's own HI-morphological fit on the moment-0
   map with `fm.morphology` (flux-weighted second moments, beam deconvolved, q0 = 0.15), printed beside it.
   D10c's A3 admits either; primary stays the committed fit so the reading is comparable to QW9.
5. **Rotation-curve nodes.** Rings on the record's own node grid (width = half the beam major axis), centre
   from `fm.morphology`, PA from `fm.kin_pa`. In each ring with >= 20 unmasked pixels, fit the first-moment
   field `m1 = V_sys + V_c sin(i) cos(azimuth - PA)` by intensity-weighted linear regression; the slope divided
   by sin(i) is that ring's V_c node at the ring's mean radius. A node is printed (radius kpc, V_c km/s,
   pixels). Fewer than 2 covered rings = strict A4 fails; fewer than 1 = A4 fails outright.
6. **R_t.** Fit V_c(R) = V_f (1 - exp(-R/R_t)) to the object's own nodes with the QW9 two-node estimator
   R_t = -R_1 / ln(V_2/V_1 - 1), requiring 1 < V_2/V_1 < 2; otherwise R_t is held at the J level (0.7146) and
   the object is flagged R_T NOT MEASURED (a printed departure, never silent). Units: R_t / R50,HI with
   `hiw1.hud_R50HI` at the chain's H0 74.
7. If a cube's extraction fails (no mask, no node, no beam), the failure is printed and the object does not
   enter any count.

The extraction is also run on every non-HUD spectral cube the scan finds, as a negative control: each must fail
A1 with its reason.

## 7. The reading and the words (frozen, in this order)

- **R1** — D10c's statistic: the 105-row median of the substituted set (each admissible object's measured i and
  measured R_t replacing the population values; the J corner unchanged: inc T35/SBown/pop, q0 0.35, rt
  0.7145579629533432, sig 4.0, adc on, H0 74, hi 1.0, he 1.33, ml 0.5, geom point), 4000-resample bootstrap
  (HIW1's `boot_median`, seed 11, 2.5/97.5 percentiles), both footings, never pooled.
- **R2** — the same with the permissive set (adds any single-node row).
- **R3** — information only: the resolved subset alone, same substitution.
- **R4** — AGC 114905's own interval: HCR1's `agc114905` function, measured i 31.0 (MP2024 31 +- 2) and
  D 78.7 Mpc (the record's own value), M/L x0.5, helium 1.33; plus its +2 s end, both footings.
- **R5** — information only: the record's own resolved-subset numbers (FMX1's -0.580 / -0.619, RHC1's
  -0.788 / -0.827), quoted with their own words, not recomputed.

The D10c line is **-0.10**, read on the **upper 95 % end** of R1 and on the **+2 s end** of R4.

Words, in this order and only these:

1. **NO-DATA** — D10c's datum is ABSENT: N < 12 on both readings, **or** the AGC 114905 clause is ABSENT. The
   word is closed with the exact absence statement: what exists, what is short, what is missing and why.
2. **PASS** — the datum is PRESENT (N >= 12 strict **and** the AGC 114905 clause PRESENT) **and** R1's upper
   95 % end >= -0.10 **and** R4's +2 s end >= -0.10, both footings.
3. **D10C-READS-STANDS** — the datum is PRESENT and the reading does not reach the line.

Only 1 or 3 can be reached without a present datum; only 2 or 3 with one. No branch touches G10c's gate word.
If any control fails, the row reads **NOT EVALUABLE** and the word does not move.

## 8. Controls (each prints measured value and threshold separately; a failed control stops the word)

- **K0 law:** max over log y in [-4, 4] of |g_l(y)/y - (1/2 + sqrt(1/4 + 1/y))| < 1e-12.
- **K1 HCR1 reproduction:** with zero substitutions, this lane's per-row recomputation reproduces HCR1's
  committed `D_B_can_J` / `D_B_alt_J` (max |diff| < 1e-4; the CSV prints 4 dp) and its medians / 95 % ends
  (-0.4221 [-0.5017, -0.2848] canonical; -0.4590 [-0.5400, -0.3229] alt) to 1e-4.
- **K2 substitution neutrality:** substituting each admissible row's own population values (i = the row's J
  inclination path, R_t = 0.7146) returns that row's HCR1 Delta unchanged (< 1e-9).
- **K3 count arithmetic:** |H| = 105 from `hcr1_table.csv`; N_strict and N_permissive recomputed from the
  printed per-object table; 12 - N printed; QW9's 10 / 11 reproduced before any new object is added.
- **K4 source identity:** every measured i and every curve node used equals its source file's value to the
  printed precision (FMX1 table vs JSONL < 5e-2, CSV prints 1 dp; HCR1 table 4 dp; QW9 results to 1e-4).
- **K5 AGC 114905 reproduction:** the lane's `agc114905` recomputation reproduces HCR1's -0.6581 / -0.6968 and
  s = 0.11904 to 1e-4.
- **K6 pins:** sha256 of every input file printed and compared to the value in `SOURCES.md`; a mismatch stops
  the run (exit 2). Includes QW9's results JSON (the baseline reading) and the Gault paper source.
- **K7 column allow-list:** the audit parses only named columns; the printed field list is a subset.
- **K8 no-fetch:** no network socket; the script imports nothing that fetches and prints `network: NONE`.
- **K9 FITS inventory completeness:** every FITS in scope is header-parsed; the count printed equals the count
  of FITS files found by an independent `os.walk` in the same run; every unreadable file listed with its error;
  every spectral cube classified and its OBJECT resolved.
- **K10 archive-search completeness:** the astra corpora and every named raw / cube / moment directory are
  visited; the number of files scanned per corpus is printed; a zero-hit corpus prints "0 hits" rather than
  being omitted.
- **K11 cube extraction:** for each Gault cube the mask is non-empty, moment-0 flux is positive, and >= 2
  velocity nodes are extracted; the count of HUD cubes is 10 and of AGC 114905 cubes >= 1.

## 9. Twins (each must FAIL on content; each has a control that must pass)

- **T1 — the Gault eleven counted as twelve.** Count the 11 Gault cubes (10 HUDs + AGC 114905) as "12 resolved
  objects" and read the floor as met. Must fail: AGC 114905 is not one of the 105 (A1).
- **T2 — the paper's twelve targets counted as twelve resolved.** Count the 12 rows of Gault+2021's observation
  table as 12 admissible objects. Must fail: AGC 198596 has no image, no flux, no rms and no beam in that table
  (A2/A4), and AGC 114905 is not one of the 105 (A1).
- **T3 — the LITTLE THINGS cubes counted as HUDs.** Count DDO 154, DDO 168, DDO 87 as resolved HUDs. Must
  fail: none is a row of the 105 (A1).
- **T4 — velocity-field figures counted as curves.** Count the 11 Gault moment-1 maps (PNG) as rotation curves.
  Must fail: a figure with no tabulated speed at a measured radius is not a curve (A4).
- **T5 — the flow distance counted as measured.** Read AGC 114905's 78.7 Mpc (cz + 150 km/s peculiar velocity)
  as a measured distance and the clause as PRESENT. Must fail: the frozen clause requires a non-flow distance.
- **T6 — channel-map widths / FRIDA profiles counted as resolved kinematics.** Count MIR1's six and FRD1's
  twelve. Must fail: no velocity field, no rotation curve (A2/A3/A4).

Each twin is a script that plants the erroneous count or clause and must exit non-zero on the frozen test; each
twin has a control (the same code path fed the true table) that must exit zero. A twin that passes means the
criteria were wrong: recorded in `DEPARTURES.md`, and the word does not move.

## 10. Failure rules, limits, and what is not claimed

- A short count is a deliverable, not a failure to report. Every non-admissible dataset is printed one line
  each with the test it fails.
- No number is borrowed from a paper the record does not hold; no paper value enters a graded value; untracked
  material is flagged as provenance only.
- An unreadable file, a missing archive member or an expired link is reported as a limit, never as an absence.
- Nothing here claims G10c passes or fails; nothing moves the tally; nothing adopts a screen, footing, slope or
  length. kappa, 5.41 and L* stay FITTED. Footings never pooled.
- No file is deleted, no record file and no sibling lane is edited.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no
gate word.
