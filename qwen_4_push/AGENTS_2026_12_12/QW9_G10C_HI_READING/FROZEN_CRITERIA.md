# QW9_G10C_HI_READING — FROZEN CRITERIA

Lane `qwen_4_push/AGENTS_2026_12_12/QW9_G10C_HI_READING/`. Written and committed alone, before any script,
number or output exists in this folder. Frozen question, thresholds, controls, twins, words and failure rules.
Information only: this lane adopts nothing, changes no gate word, edits no record file and no sibling lane.

Law, footings, constants: kappa = 1/2, the share 5.41 and L* are FITTED. Canonical a0 = 9.3603e-11 m/s^2, alt
a0 = 1.1312e-10 m/s^2. Footings are never pooled. Cold dark energy is a gravitating field component, never a
particle. No network. No fabricated number; every value printed by a committed script.

## 1. The frozen question

**What resolved 2-D HI data does the record hold that meets PRX1's D10c, and what is the G10c reading on whatever
admissible data the record holds?**

D10c, quoted verbatim (`closure_2026_12_08/PRX1_open_row_preregistration/PREREG_OPEN_ROWS.md` §5(a)):

> Resolved 2D HI (interferometric velocity fields giving kinematic inclinations and rotation curves) for HUDs of
> the 105, at least 12 objects, plus AGC 114905's measured inclination and distance from such data. Produced by
> radio interferometer teams.

The statistic D10c's own §5(b) fixes: `hcr1.py` unchanged, the J corner, except that each resolved object's
measured inclination and R_t replace the population values for that object; line −0.10 on the 105-HUD upper
95 % end, and the same line on AGC 114905's own interval. "Information only: the resolved subset alone."

**Not G10c's line, and not graded here:** the SLACS central fraction (G10c's other half; QW7_G10C_IMF_CEILING's
ceiling numbers 30.214 % / 30.559 % Salpeter against 31.0 %, and the 7.42826 C_l mis-scale, are named in the
report only so they are not confused with this row).

## 2. Admissibility tests (applied to every candidate in the record, one row per object)

A candidate object is **ADMISSIBLE** only if all five hold; each test prints its own verdict and its source file.

- **A1 — of the 105.** The object's name is a row of HCR1's 105-HUD table
  (`closure_2026_12_08/HCR1_hud_joint_corner/hcr1_table.csv`). AGC 114905 is the D10c companion row and is not
  one of the 105; FRIDA/FRD1 objects (AGC 242019 and the eleven others) are not one of the 105.
- **A2 — resolved 2-D HI on record.** A committed interferometric product or a committed transcription of one:
  a cube-derived per-object fit (FMX1 v5b, RHC1 v1), a published per-ring/3D-Barolo table (MP2019/MP2020,
  Shi+2021, Siljeg+2024, MALS), or the record's own cube reduction. Single-dish widths (ALFALFA W50, RAW10's
  91-row rebuild), channel-map half-widths (Mirashi+2026 via MIR1), optical axis ratios and Σ_HI-only profiles
  (FRIDA I) are NOT resolved 2-D velocity fields and are excluded here, with the reason printed.
- **A3 — measured inclination.** The inclination is measured from that data (kinematic fit, 3-D tilted ring, or
  HI-morphological fit to the moment-0 map). Population/statistical inclinations, single-dish-derived tilts and
  optical-only b/a are not admissible as D10c inclinations.
- **A4 — rotation curve.** At least one measured circular speed at a measured radius from that same data
  (permissive), and at least two velocity nodes with a fitted curve rather than a single outer-ring "ROT-ONLY"
  value (strict).
- **A5 — distance on record.** A distance for the object exists in the record (flow distances count; a
  primary/TRGB distance is noted where it exists, and the record has none for any HUD).

Two counts are reported side by side and neither is privileged after the fact:

- **N_strict** = objects passing A1–A5 with a ≥2-node curve (A4 strict);
- **N_permissive** = objects passing A1–A5 with ≥1 node (A4 permissive).

**AGC 114905 clause** (separate from the count): its measured inclination and its distance must both be on
record from such data. The lane prints the measured i (with source), the distance (with source and whether it is
flow or primary), and grades the clause PRESENT / ABSENT.

## 3. The count test (frozen)

- **D10c's floor is 12 objects of the 105.** PASS-eligible on the count iff N_strict ≥ 12 AND the AGC 114905
  clause is PRESENT. The permissive count is printed beside it; if N_permissive < 12 the count is short on both
  readings and no choice between strict and permissive can rescue it.
- **Shortfall** = 12 − N, printed with the names of what is missing and where the record says so (public cube
  sets, paper tables, unfetched programmes, prospective target lists).

## 4. The reading (frozen statistic, both footings, never pooled)

Base chain: HCR1's J corner, read from its committed `hcr1.json`
(inc `T35/SBown/pop`, q0 0.35, rt 0.7145579629533432, sig 4.0, adc on, H0 74, hi 1.0, he 1.33, ml 0.5, geom
point). Baseline per-row Δ from HCR1's committed `hcr1_table.csv` columns `D_B_can_J` / `D_B_alt_J`.

Substitution, per admissible object, exactly D10c §5(b): the row's **measured inclination** replaces the
population inclination and the row's **measured R_t** replaces the population R_t (0.7146); every other J element
is untouched. R_t,measured is fitted from the object's own resolved rotation-curve nodes to
V_c(R) = V_f (1 − exp(−R/R_t)), expressed in the chain's own units (R_t / R50,HI at H0 74). If the two-node fit
is not identifiable (V_outer ≤ V_inner), R_t is held at the J level for that row and the row is flagged
R_T NOT MEASURED (a printed departure, never silent).

- **R1** — the D10c statistic: the 105-row median of the substituted set, 4000-resample bootstrap (HIW1's
  `boot_median`, seed 11, 2.5/97.5 percentiles), and its **upper 95 % end against −0.10**, both footings.
- **R2** — the same with the permissive set (adds the ROT-ONLY row if it passes A1–A5).
- **R3** — information only, as D10c §5(b) says: the resolved subset alone (n = N), same substitution, median
  and 95 % interval.
- **R4** — AGC 114905's own interval: HCR1's `agc114905` function, measured i = 31.0 (Mancera Piña+2024
  31 ± 2) and D = 78.7 Mpc (the record's own value), M/L ×0.5, helium 1.33; plus its +2 s end, both footings.
- **R5** — information only: the resolved-subset numbers the record already prints (FMX1's −0.580 / −0.619,
  RHC1's −0.788 / −0.827), quoted with their own words, not recomputed as this lane's number.

## 5. Words (frozen, in this order)

1. **NO-DATA** — D10c's datum is ABSENT: either N < 12 on both readings, or the AGC 114905 clause is ABSENT.
   The word is closed with the exact absence statement: what exists, what is short, and what is missing.
2. **PASS** — D10c's datum is PRESENT (N ≥ 12 strict and the AGC 114905 clause PRESENT) **and** the reading
   reaches the line on both frozen ends: R1's upper 95 % end ≥ −0.10 **and** R4's +2 s end ≥ −0.10, both
   footings.
3. **D10C-READS-STANDS** — the datum is PRESENT and the reading does not reach the line. This branch cannot
   arise on this record's data (it is printed only if the datum were ever present); it exists so that a present
   datum can never be reported as a PASS by omission.

Only outcome 1 or 3 can be reached without a present datum; only 2 or 3 with one. The row's gate word (FXG10's
NO ROUTE / FAILS) is not touched by any branch: this lane reads D10c's datum, it does not regrade G10c.

## 6. Controls (each prints measured value and threshold separately; a control that fails stops the word)

- **K0 law:** max over log y ∈ [−4, 4] of |g_l(y)/y − (1/2 + sqrt(1/4 + 1/y))| < 1e-12.
- **K1 HCR1 reproduction:** with zero substitutions, this lane's per-row recomputation must reproduce HCR1's
  committed `D_B_can_J` and `D_B_alt_J` per row (max |Δ| < 1e-9), and its medians/95 % ends must reproduce
  `hcr1.json` (−0.4221 [−0.5017, −0.2848] canonical; −0.4590 [−0.5400, −0.3229] alt) to 1e-4.
- **K2 substitution neutrality:** substituting each admissible row's own population value (i = the row's J-corner
  inclination path, R_t = 0.7146) must return that row's HCR1 Δ unchanged (< 1e-9) — the edit path changes
  nothing but the two frozen quantities.
- **K3 count arithmetic:** |H| = 105 (HCR1 table rows), N_strict and N_permissive recomputed from the printed
  per-object table (not typed), 12 − N printed; the membership test recomputed from the table, never from memory.
- **K4 source identity:** every measured i and every curve node used equals its source file's value (FMX1 table
  ∪ RHC1 table ∪ HRC1 inputs ∪ Shi t2, as named per row) to 1e-9.
- **K5 AGC 114905 reproduction:** the lane's `agc114905` recomputation reproduces HCR1's −0.6581 / −0.6968 and
  s = 0.11904 to 1e-4.
- **K6 pins:** sha256 of every input file printed and compared to the value recorded in `SOURCES.md`; a mismatch
  stops the run (exit 2).
- **K7 column allow-list:** the audit parses only named columns; the printed list of fields actually read is a
  subset of the frozen allow-list.
- **K8 no-fetch:** the run opens no network socket (the script imports nothing that fetches and prints
  `network: NONE`).

## 7. Twins (must FAIL on content; controls must pass)

- **T1 — the count with AGC 114905 folded in.** Count the 11 Gault cubes (10 HUDs + AGC 114905) as "12 resolved
  objects" and read the count as met. Must fail: AGC 114905 is not one of the 105 (A1).
- **T2 — channel-map widths as rotation curves.** Count MIR1's six Mirashi objects as resolved curves. Must fail:
  channel-map half-widths are not rotation curves (A2/A4) and none is one of the 105 (A1).
- **T3 — FRIDA's twelve as kinematics.** Count FRD1's twelve Σ_HI profiles as resolved 2D HI. Must fail: no
  velocity, no inclination, no curve (A2/A3/A4).
- **T4 — drop "of the 105".** Count all 15 HRC1 resolved rows (5 of the 105, AGC 114905, AGC 242019, seven
  Akerit UDGs). Must fail on A1.
Each twin is a script that plants the erroneous count and must exit non-zero on the frozen test; each twin has a
control (the same code path fed the true table) that must exit zero.

## 8. Failure rules and what is not claimed

- A shorter count is a deliverable, not a failure to report. No number is borrowed from a paper the record does
  not hold; no paper value enters unless it is transcribed in a committed record file (the UDL1 census's
  PROVISIONAL look-ups are cited as provenance, never used as numbers).
- A dataset that exists but is not admissible is printed with the reason it fails (A1–A5), one line each.
- Nothing here claims G10c passes or fails; nothing here moves the tally; nothing here adopts a screen, a
  footing, a slope or a length. kappa, 5.41 and L* stay FITTED.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no
gate word.
