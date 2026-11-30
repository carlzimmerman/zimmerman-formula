# RKB1 CRITERIA: the checks RGK1 left unrun (row 13's alt R_3 brackets, ONE1's share brackets, KO2's B1 / B2 for row 12, a neighbour kernel that passes row 13's frozen KA-N line)

Frozen 2026-11-30, committed alone before any script or number of this lane exists. Never edited; any change is a new
dated section in AMENDMENTS.md (numerical amendments before any graded number is disclosed; anything decided after a number
is marked POST HOC and kept apart). TEST lane, not blind for row 13 (section 8). Adopts nothing, relabels nothing, changes
no scorecard word. Rule 6 stays ADOPTED whatever this finds. Footings canonical (a0 = 9.3603e-11 m/s^2) and alt
(1.1312e-10), side by side, never pooled. Kappa = 1/2 and the share 5.41 are FITTED. Cold dark energy is a gravitating field
component, never a particle. Nothing here says the data favour the framework or the standard model.

Source of the list: `CLAUDE_HANDOFF_RULE6_2026-11-29.md` item 2, first bullet; RGK1 RESULT.md "Not run".
RGK1 = `closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule/` (criteria 9d568f2392, cited "RGK1 FC line n"; AMENDMENT A1
8899dadc2f). Its code paths are reused as copies; nothing in RGK1, ONE1, KO2, SRH1 or XJ1 is edited. KO2's cache as rebuilt
by RGK1 is read-only (outside the repo); new caches go in the session scratchpad, never committed.

## 1. Questions

- (a) Row 13 (ONE1's chain, layout A on lens and neighbours): the gate status on the ALT footing with R_3 read at
  M_b x 10^-0.2 and x 10^+0.2 (RGK1 FC section 5; RGK1 FC lines 50-52).
- (b) Row 13: the gate status with the share X replaced by ONE1's share values 53.64, 80, 10.82, 5.41 (ONE1 FROZEN_CRITERIA
  line 34 and AMENDMENT A2), both footings.
- (c) Row 12 (KO2's chain, A3's comparison with layout A): the reading under KO2's B1 (window 115 Mpc) and B2 (far-band
  closure zero) designs (KO2 FROZEN_CRITERIA line 113; RGK1 FC lines 76-79), both types, both footings.
- (d) Row 13: is there a neighbour kernel, from a ladder fixed here, that passes RGK1's frozen KA-N line for the ONE1 chain
  (RGK1 FC lines 98-100: |table - direct| <= 1e-3 |direct| + 1e-4 max|direct|, 300 configurations per footing)? If so,
  re-grade row 13 (layout A_c, both footings) with it, label rule unchanged. **Any reading of (d) is POST HOC by
  construction:** RGK1's canonical graded numbers and both A1 numbers are known (section 8).

## 2. The kernel ladder for (d), and the kernel used by (a) and (b)

RGK1's generalised kernel (`build_H_gen` / `H_gen`, tables nd x NW in (delta, w), linear interpolation, nodes log M 7.0 to
13.0 by 0.25, z 0 to 0.8 by 0.2) is copied; only the table size and node spacing change, in this fixed order:

| rung | tables nd x NW | nodes (log M step, z step) |
|---|---|---|
| L1 | 960 x 1281 | 0.25, 0.2 |
| L2 | 1920 x 2561 | 0.25, 0.2 |
| L3 | 960 x 1281 | 0.125, 0.1 (log M 7.0 to 13.0, z 0 to 0.8) |

- For each rung, in order, KA-N is computed for both footings (layout A_c at the PD1 share) **before any neighbour sum, fit
  or gate number of that rung exists**, by RGK1's `ka_n` (same 300 configurations, seeds, direct evaluation). The first rung
  that passes the frozen line on BOTH footings is K*. Rungs after K* are not built. Also reported per rung: the count outside
  KO2's line (0.01 |direct| + 0.003 max) and the largest deviation over max.
- If no rung passes, (d) reads **NO PASSING KERNEL IN THE LADDER** (no re-grade is printed for (d)), and (a) and (b) are run
  on the A1 resolution (480 x 641, RGK1's nodes) and labelled as A1 labels them (KA-N graded at KO2's line), each word marked
  "(A1 kernel, KO2's line)".
- (a) and (b) use K* when it exists. Under (b), KA-N is recomputed at each bracket share on K* (or the A1 kernel) and
  reported; a bracket whose KA-N fails the line in force prints NO VERDICT for that bracket.

## 3. Row 13: chain, gate, words

- **Chain:** a copy of RGK1's `rgk1_one1.py` (SRH1 / ONE1 prefix executed read-only; own-lens tables from the layout file;
  ONE1's tiered scan, five shuffles, fitted k, 9-node lambda grid `lams9`), with the kernel of section 2 and, under (b), the
  layout file and lambda grid built at the bracket share. Nothing else changes.
- **Gate (ONE1's, unchanged; RGK1 FC lines 45-48):** at 1.6 R_h, G-K1 |R_s,data - R_s,model| <= 2 sigma for all, late and
  early; G-K2 profile chi^2 <= 9.49; G-K3 type difference <= 2 sigma. Status PASS if all hold, else FAIL naming the lines.
  Also reported per configuration: the KO1R tie rule and the k = 1 bracket (data-only sigma), as RGK1 reports them.
- **(d) words**, per footing, on K*: **KiDS host-free: PASSES** or **FAILS (lines)**; then **READING UNCHANGED** if it
  equals the committed PASSES, else **READING CHANGED**; then FRAGILE if the k = 1 bracket, the KO1R bracket, or the R_3
  brackets of (a) (alt) differ in status. Canonical R_3 brackets are not re-run (RGK1's frozen run gave them on the coarse
  kernel: PASS / PASS); they are cited, marked "coarse kernel".
- **(a) words (alt):** each of A_m, A_p reads its gate status; **R_3 BRACKETS HOLD (alt)** if both equal the alt A_c
  status, **R_3 BRACKET FLIPS (alt): <which>** otherwise.
- **(b) words**, per footing and share: the gate status each share gives. ONE1 treated all four as reported readings, never
  graded. Here: X = 53.64 and X = 80 (ONE1's frozen brackets) count as brackets: **SHARE BRACKETS HOLD** if both equal the
  A_c status on that footing, **SHARE BRACKET FLIPS: <which>** otherwise (which makes row 13 FRAGILE on that footing).
  X = 10.82 and X = 5.41 (ONE1 A2's added readings, other shares, not brackets of PD1's) are reported with their status and
  do not set FRAGILE. Under ONE1's own counted-once halo the record reads 53.64 PASS / PASS, 80 FAIL / PASS, 10.82 and 5.41
  FAIL / FAIL; that comparison is reported line by line.
- **Share in the layout:** X enters only through SRH1's `halo()` (X and the turnaround mass X M_b / (1 - f_b), hence r_ta
  and the reference's scale radius), the neighbours' baryon fraction f_b = 1 / (1 + X), and ONE1's `lam_grid(X)`. R_3 (FLD1's
  shells) and the law's halo do not depend on X. The v* class does not depend on X.

## 4. Row 12: chain and words for B1 and B2

- **Columns for B1.** A copy of KO2's `ko2.py` (as RGK1's rerun copy) run only through its neighbour pass, writing in a new
  scratchpad cache the per-lens 230 Mpc columns (float32, as KO2) and the 115 Mpc columns (float64), with KO2's kernel table
  file read from RGK1's cache. It exits after the pass.
- **Planting.** A copy of RGK1's `rgk1_ko2B.py`, layout A_c only. The planted sky is unchanged from RGK1: own cells of
  layout A plus every pool neighbour within KO2's primary window (230 Mpc) and reach, five shuffles subtracted. Only the
  instrument changes: **B1** fits the plant with the primary design built on the 115 Mpc neighbour columns (normal matrix
  from them); **B2** fits it with the primary design whose ext amplitude leaves out the neighbours' far band (KO2's
  `design(kind, closure="zero")`), normal matrix from the 230 Mpc columns.
- **Statistic and word (RGK1 FC lines 66-74, unchanged):** R_A the noiseless recovered R_ext under the bracket design;
  R_data and s_jk from KO2's data fit under the same design (as in `ko2.json`), s_tot = sqrt(s_jk^2 + 0.05^2);
  d = (R_data - R_A) / s_tot. **LAYOUT CONSISTENT** if |d| <= 2; **LAYOUT MISSES (data above)** if d > 2; **LAYOUT MISSES
  (data below)** if d < -2; flag NOT SEPARATED FROM THE LAW if |R_A - floor| < 2 s_tot, floor KO2's for the primary design
  (0.9999).
- **Bracket word**, per type and footing: **B1 HOLDS / B1 FLIPS**, **B2 HOLDS / B2 FLIPS**, against RGK1's primary word for
  layout A (late: LAYOUT CONSISTENT; early: LAYOUT MISSES (data above), both footings). A flip makes that type FRAGILE (late
  is already FRAGILE through B3). Also reported: B1 and B2 with KO2's cross-shear as noise; R_3 brackets are not re-run.

## 5. Known answers (each must pass, or the dependent word is not printed: NO VERDICT for that item)

- **KA-W0 (row 12 chain):** the copy, run with the primary and untied designs, reproduces RGK1's layout-A_c noiseless primary
  R_ext exactly as committed: late / early 0.1402 / 0.1388 (canonical), 0.1396 / 0.1387 (alt), and every R and s of
  `rgk1_ko2B_A_c.json` (primary, secondary, untied; every tag) to 1e-6.
- **KA-X (columns):** the 230 Mpc columns written by the pass equal RGK1's cache files byte for byte, and the pass's pair
  counts equal `ko2.json`'s (real 230, real 115, shuffled).
- **KA-B1d / KA-B2d (data readings):** the data fit under B1 and B2 reproduces `ko2.json`'s "B1 window 115" and "B2 closure
  zero" R and s for both types and footings to 1e-6.
- **KA-B4 on B1 and B2:** the law planted everywhere (every base column at amplitude 1) returns R = 1 to 1e-6.
- **KA-L1, KA-L2 (layout, RGK1 FC lines 93-96)** for every layout file this lane builds; at a bracket share X_b, KA-L2's cold
  mass at r_ta must equal X_b (not PD1's share) to 1e-9 (**KA-L2X**).
- **KA-O1, KA-O2 (row 13 chain, RGK1 FC lines 97-103)** recomputed in the copy on each footing it grades: KA-O2 to 1e-6
  (independent of the kernel); KA-O1 with ONE1's halo through the kernel in use (K* or A1), R_s within 0.005 and z within 0.05
  of ONE1's stored primary, same status. ONE1's own KA2, KA3, KA4, KA6, KA7 recomputed by the prefix, all pass.
- **KA-A1 (row 13 chain):** at the A1 resolution the copy's alt A_c gate z values equal RGK1's `rgk1_one1_A1.json` to 1e-6
  (only checked if (a) / (b) fall back to the A1 kernel).
- **KA-N:** section 2.

## 6. Wrong twins (each must fail; if a twin passes, the item it guards prints no word)

- **T1 (kernel):** RGK1's frozen coarse tables (240 x 321, rung L0) through this lane's KA-N must FAIL the frozen line
  (RGK1 recorded 62 of 300 outside on canonical).
- **T2 (B1 columns):** the B1 data fit built from the 230 Mpc columns in place of the 115 Mpc ones must FAIL KA-B1d.
- **T3 (share):** a bracket layout built without clearing SRH1's `halo()` cache (so PD1's share is kept) must FAIL KA-L2X.
- Lean: `RKB1_MUTATE.lean` (the inverted word rule, |d| > 2 called CONSISTENT, and the KA-N line with the inequality
  reversed) must fail to compile.

## 7. Lean certificate

`RKB1.lean` (exact rationals or Real inequalities, compiled in `fable_independent_2026/lean_2026` with `lake env lean`, lakefile
not modified): the word rule of section 4 as a function with its three cases exhaustive and exclusive; s_tot >= 0.05; the
KA-N line monotone in the tolerance (a pass at the frozen line implies a pass at KO2's line, since 1e-3 <= 1e-2 and
1e-4 <= 3e-3); the FRAGILE rule (a flip in any bracket sets it); and the hand-checked distances d of the graded readings as
rational inequalities, from the numbers printed. Compile logs `compile.txt` (exit 0), `compile_MUTATE.txt` (exit 1).

## 8. What I had seen before writing this (disclosure)

RGK1's FROZEN_CRITERIA, AMENDMENT_A1, RESULT (all its numbers: the canonical frozen run's A_c / A_m / A_p gate z values on
the coarse kernel, both A1 readings, the k = 1 alt early line +2.14, the row-12 table with R_pred 0.140 / 0.139 primary and
0.369 / 0.376 untied), INVENTORY, and the code of `rgk1_one1.py`, `rgk1_ko2B.py` (fit section), `rgk1_layout.py`; ONE1's
RESULT bracket lines (quoted in section 3); KO2's RESULT table (data B1: late 0.571 +- 0.179, early 0.565 +- 0.076; B2: late
0.229 +- 0.154, early 0.393 +- 0.064, in s_tot); ROF1's run commands and its KA-W0 values. No number of layout A under KO2's
B1 or B2 design, of layout A at any bracket share, of the alt R_3 brackets, or of any kernel finer than 480 x 641 exists or
has been seen.

## 9. Priors (mine, before any run)

- (d): a rung passes, 65 % (L1 45 %, L2 or L3 20 %). If it does, PASSES / PASSES with z moving under 0.02 from A1: 90 %.
- (a): R_3 BRACKETS HOLD (alt), 85 % (on canonical the brackets moved z by under 0.25).
- (b): 53.64 PASS on both footings 75 %; 80 FAIL on canonical 40 % (layout A sits below ONE1's halo, so a larger share helps
  less than under ONE1); 10.82 and 5.41 FAIL on both, 80 %. SHARE BRACKETS HOLD on alt 55 %, on canonical 45 %.
- (c): B1 lifts the data to 0.57 in both types while R_A moves little: late B1 FLIPS (MISSES, data above) 55 %, early B1
  HOLDS 90 %. B2: late HOLDS 80 %, early HOLDS (still above) 70 %.

## 10. Compute and outputs

`nice -n 19 python3 -I -B`, at most two of this lane's processes at once (another lane's jobs are running and are not
touched), background and checkpointed (SIGTERM-safe), caches in the scratchpad. Outputs `rkb1_*.json` / `.out`; logs in
`logs/*.txt` with home paths replaced by placeholders; RESULT.md (words first, numbers per footing, checks, POST HOC apart,
priors against outcome, compute). Commits with explicit paths only; nothing pushed by this lane.

Kappa = 1/2 and 5.41 FITTED. Rule 6 is a rule, not a solution of the action. Not a derived closure. Adopts nothing.
