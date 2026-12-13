# FROZEN_CRITERIA — QW9_G13A_SHEAR_READING

Lane `qwen_4_push/AGENTS_2026_12_12/QW9_G13A_SHEAR_READING`, qwen_4_push wave 2026-12-12.
This file is committed **ALONE**, pathspec-only, through a private `GIT_INDEX_FILE`
(`write-tree` / `commit-tree` / `update-ref` CAS), before the lane contains any script, candidate
row, number, `.out`, `.json`, twin or control. No threshold, test, word or acceptance rule below may
move after this commit; every deviation is a `DEPARTURES.md` entry (D1..Dn). **Adopts nothing;
changes no gate word.** `kappa = 1/2`, the share `5.41` and `L*` are **FITTED**. Footings are never
pooled; every number below is per footing.

## 1 · The frozen question

`closure_2026_12_08/PRX1_open_row_preregistration/PREREG_OPEN_ROWS.md` §1 (adopted by Carl's
decision 2026-12-09b) fixes G13a's deciding data and its word. Verbatim:

> **Form B side, D13-B:** outer tangential shear at 1.42-3 Mpc around the same eRASS1 G-OUT-M3
> clusters from a survey other than KiDS-1000 or a deeper KiDS release (for example KiDS-Legacy,
> DES Y6, HSC, Euclid). Produced by those survey teams. Whether such a profile is public: UNKNOWN
> WITHOUT A FETCH.

> **Form B:** ZN4's G-OUT-M3 Z, the frozen grader with only the shear profile and its covariance
> replaced; line |Z| <= 2 in both h cells. PASSES if |Z| <= 2 in both cells, else FAILS.

The dispatch word-space is `PASS / NO-DATA`. Three frozen questions, one run:

- **(Q1) Audit.** Does the committed record hold a shear measurement that meets D13-B — an
  *independent* outer tangential-shear measurement of the same eRASS1 G-OUT-M3 clusters, in the
  frozen grader's form? Every candidate found in the record is graded against the five
  admissibility tests of §5.
- **(Q2) Label.** Compute the G13a form-B label under the registered definition (§6) on the best
  input the record holds, and print every cell, footing and variant used.
- **(Q3) Absence.** If no admissible measurement exists, close **NO-DATA** with the exact absence
  statement: *what datum, from where, at what precision* (§7 gives the frozen precision algebra).

The record already carries three statements this lane takes as given and does not re-derive:
G13a reads **FAILS / FAILS** on the closure sheet (`closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md`,
G13a row: ZN4 +4.41 statistics-only, line Z <= 2); its theory-side routes are exhausted
(`QW5_CLUSTER_U_DYN`, 2589cd6c97: alpha_req 0.75/0.60 > alpha_hold 0.15/0.30, f_need 1.84/2.03 > 1);
and the record itself calls the row data-decided on D13-B (`IMPOSSIBILITY_SCOPE_2026_12_13.md` §4:
"G13a's pass is |Z| <= 2 in both h cells on D13-B (an independent shear survey)").

## 2 · Arrival check (PREREG §0.1), stated before any number is read

- **No D13-B datum arrives with this lane.** No network, no fetch, no new data, no simulation. The
  lane reads committed files only, as of the freeze commit. It therefore cannot discharge PREREG §0
  item 1 for any dataset, and it cannot move a gate word.
- **A dataset that departs from D13-B's description is read as information only** (PREREG §0.1).
  That is the reading this lane applies to every candidate that fails an admissibility test.
- **The lane's own audit is not an arrival.** Finding a candidate in the record, grading it and
  reporting it is a reading of existing data, exactly like `KLC1` was: a RESULT for Carl's
  decision, never a word change.

## 3 · What counts as a candidate (frozen scan)

The scan is over the whole committed record, not a chosen subset. Roots, frozen:

- every top-level directory matching `closure_*`, `cw_lanes_*`, `astra_*`, `qwen_4_push`,
  `rebuild_2026_10_22`, `particle_path_a`, `covariant_push_*`, `compatibility_matrix_*`;
- `real_research/data/lensing_rar` (file listing only: catalogue names and sizes);
- the repository root's `*.md` files.

File filter, frozen: extensions `.md .py .out .json .txt .lean .log .csv .sh .yml .yaml`; size
<= 4 MB; skip directory names `.git`, `node_modules`, `build`, `.lake`, `raw`, `__pycache__`,
`as4_scratch`; unreadable paths are counted, not skipped silently.

Token sets, frozen (a file is a *hit* if it contains any token of group A and any token of any other
group; the hit list is reported with its count and a sha256 of the sorted list):

| group | tokens |
|---|---|
| A — the row | `G-OUT-M3`, `G13a`, `row 20`, `outer shear`, `outer cluster shear`, `tangential shear`, `DeltaSigma`, `Delta Sigma`, `excess surface density`, `ESD` |
| B — survey / provenance | `KiDS-1000`, `KiDS-Legacy`, `Legacy`, `HSC`, `DES Y3`, `DES Y6`, `DES-Y3`, `Euclid`, `Planck`, `ACT` |
| C — the h cells | `h0672`, `h0686`, `0.672`, `0.686` |
| D — covariance | `covariance`, `jackknife`, `bootstrap` |

The candidate table is built from the hits by reading them; every candidate row must quote, for each
graded field (sample, radius, provenance, covariance), a string that the validator finds verbatim in
a named committed file. A quote that is not found is a **HALT** (the candidate row is not allowed to
exist), never a repaired citation. The scan is descriptive; the *graded* artifacts are the candidate
table and the label.

## 4 · The record's vocabulary the audit uses, defined once

- **h cells.** ZN4's grader carries two readings of the dimensionless Hubble parameter in the
  measurement's `Sigma_crit` and in the model: `h = 0.672` (`h0672`) and `h = 0.686` (`h0686`)
  (`rebuild_2026_10_22/X7_cluster_core_significance/x7_measure.py`: `HS = {"h070": 0.70, "h0672":
  0.672, "h0686": 0.686}`, `HX = ("h0672", "h0686")`). Every graded cell is one (footing, f*, h).
- **cell Z.** `Z = (meas - pred) / s`, the grader's own ratio (`VG13` `vg13.py`: `Zcell`), where
  `meas` is the stacked OUTER band amplitude of the shear profile and `pred` is the model's. `s` is
  the frozen covariance reading (`s = s_CAL x A / A_CAL`, KLC1 §3). `Z` is dimensionless.
- **footing.** canonical `a0 = 9.3603e-11 m/s^2`; alt `a0 = 1.1312e-10 m/s^2`. Read side by side,
  never pooled, never averaged.
- **f\*.** the record's two graded stellar-share cells, `0.034` (primary) and `0.0615`.
- **OUTER band.** the grader's bins 6-7, `1.42-2.06` and `2.06-3.0` Mpc (physical), per `KLC1` §3.

## 5 · The five admissibility tests (a candidate is ADMISSIBLE iff all five pass)

| id | test | pass condition |
|---|---|---|
| **A1a** | same lens sample (part 1 of test A1) | the measured set is the record's G-OUT-M3 sample: the 109 clusters of ZN4's heaviest catalogue-`MGAS500` tercile of the 326 eRASS1 primary clusters, or at least **104 of the 109** (the `KLC1` acceptance rule allows up to 11 dropped). A gas-mass *range* selection, a different cluster catalogue, or a different survey's cluster list is **not** the same sample. |
| **A1b** | same radial band | the statistic is the stacked excess surface density in the grader's two OUTER bins, `1.42-2.06` and `2.06-3.0` Mpc physical, with the grader's own weights and `Sigma_crit` convention. A dex level over `2-3` Mpc, a `1.9-3.3` comoving band, or any other binning is **not** the same band. |
| **A2a** | survey | the shear catalogue is **not** `KiDS_DR4.1_SOM_gold` (KiDS-1000): either another survey, or a deeper release of KiDS (PRX1 names KiDS-Legacy explicitly). |
| **A2b** | provenance | the profile is **produced by that survey's team** and on the record as its numbers (PRX1: "Produced by those survey teams"), not produced by a record lane re-running the record's own estimator on a catalogue on disk. |
| **A3** | covariance | a covariance, or per-bin errors with their correlation, that can replace the grader's `s`; diagonal errors only, with no covariance and no correlation, is a **FAIL**. |
| **A4** | grader-compatible | the profile can be poured into ZN4's G-OUT-M3 grader with **only** the shear profile and its covariance replaced (PRX1 §1(b)), yielding `meas`, `pred` and `s` per h cell. A statistic that is not the grader's band amplitude cannot produce a G-OUT-M3 `Z`. |
| **A5** | numbers on the record | the datum is numbers on the record (a table, points with errors, or stored arrays), not a literature citation, a paper pointer, or a figure without errors. |

Tests are graded as a 5-tuple; a candidate's row prints the tuple and the failing ids. The verdict is
computed from the tuple by the script, not typed. **The five tests are A1, A2, A3, A4, A5; A1 and A2
are each split into two parts (a, b) and every part must pass.**

## 6 · The label (Q2), frozen

For every graded input, per footing and per cell:

    Z_cell = (meas - pred) / s                 (bar: 1e-9 against any stored Z)

**Primary cell: f\* = 0.034.** The word is read there. `f* = 0.0615` and the six frozen `KLC1`
variants (`F0615`, `LEAK0`, `RANDOFF`, `PZ03`, `MLO`, `MHI`) are printed beside; a variant that
gives the other word marks the input **FRAGILE** and is named. The word is never read from a variant.

    PASSES  iff  |Z(h0672)| <= 2  AND  |Z(h0686)| <= 2      at f* 0.034
    FAILS   otherwise

An input that cannot produce `meas`, `pred`, `s` for both h cells is `NOT GRADER-COMPATIBLE` and has
no label; its own reported statistic is printed in its own words and its own cells.

## 7 · The absence algebra (Q3), frozen formulas

For an input with measured band amplitude `A`, model `pred`, error `s`, and ratio `r = A / pred`:

    A*(|Z| = 2)  = pred + 2 s                     r* = A*(2 sigma) / pred
    s*(|Z| = 2)  = (A - pred) / 2                  factor = s* / s
    shortfall    = Z - 2                           (in sigma)

The same three formulas are applied, unchanged, to any candidate's **own** statistic (for a dex
level `L` with error `s_L`, `L* = 2 s_L`, `s_L* = L/2`). The absence statement prints, per footing:

- the datum that is missing, named to the field (survey, sample, band, covariance);
- the precision that datum would need, as `A*` / `r*` / `s*` in the frozen band units, and as the
  same three numbers in the candidate's own statistic where the candidate is not grader-compatible;
- the record's own nearest numbers, with their files, so the absence is stated against real
  measurements and not against a blank.

## 8 · The words, exact

The lane word is **one of three**, in this order:

1. **`PASS`** — at least one candidate passes A1a-A5 **and** its label under §6 is `PASSES` on at
   least one footing. Beside it: the candidate, the footing, the four cell Z values.
2. **`FAILS`** — at least one candidate passes A1a-A5 and **no** admissible candidate reads
   `PASSES`; the row's D13-B question is then answered FAILS. (Not expected; the branch exists so
   that an admissible measurement cannot be reported as an absence.)
3. **`NO-DATA`** — **no candidate passes A1a-A5.** The PASS branch is not reached and the absence
   statement of §7 is issued.

**Beside the word, always printed and never folded into it:**

- **The registered label on the best input the record holds** (§6), per footing, with every cell.
- **The nearest admissible-by-name input** (`KLC1`, KiDS-Legacy) and the exact test it fails.
- **The independent readings the record does hold**, each in its own statistic and its own cells,
  labelled INDEPENDENT-BUT-NOT-D13-B, with the failing tests. Their *sign* is reported, never
  converted into a G-OUT-M3 `Z`.
- **The like-for-like word**, unchanged: `CANNOT BE DECIDED` (PRX1 §1(c) last row; `D13-L1` and
  `D13-L2` are absent — `HSB1` A1/A2).
- **The gate word, unchanged:** G13a stays `FAILS`. This lane writes no gate word.

`NO-DATA` is not `PASSES`, not `FAILS` and not a new gate word: it says the D13-B datum is absent
from the record, and it prints what the datum is.

## 9 · Controls (each must PASS) and twins (each must FAIL on content)

| id | control | bar |
|---|---|---|
| **C1** | every stored cell Z recomputed from its own `meas`, `pred`, `s` | `1e-9` absolute; mismatch is a HALT |
| **C2** | the label rule on the record's own base cells reproduces the record's printed words (`ZN4` +4.408/+4.074; `KLC1` +3.663/+3.379 = FAILS) | exact words, Z to `1e-9` |
| **C3** | the candidate table's quotes are found verbatim in the named committed files | every quote; a miss is a HALT |
| **C4** | the admissibility verdicts recomputed from the 5-tuples equal the printed verdicts | exact |
| **C5** | the absence algebra: `Z(A*) = 2` and `Z(s*) = 2` recomputed from the printed `A*`, `s*` | `1e-12` |
| **C6** | the scan is reproducible: same tool version, same roots, same token sets, same file count | count and sha256 of the sorted G-OUT-M3 hit list identical on a re-run |
| **C7** | byte-copy and no-op re-save of the primary results JSON | `CHECKER PASS` on both |

| twin | false assertion that must fail (exit 1) |
|---|---|
| **T1** | "an admissible D13-B measurement exists in the record" (asserts a passing 5-tuple for at least one candidate) |
| **T2** | "KLC1's KiDS-Legacy profile reads PASSES at f* 0.034" |
| **T3** | "the KiDS-1000 profile reads |Z| <= 2 in both h cells" |
| **T4** | "the independent HSC measurement (ESH1) is on the same 109-cluster sample" |
| **T5** | "the ACT x HSC-Y3 stack (OCS1R) is a G-OUT-M3 measurement" |
| **T6** | "an independent reading in the record sits within 2 sigma of form B's band amplitude" |

A twin that passes means these criteria are wrong: it is stated in `DEPARTURES.md` **first** and the
word is not claimed.

## 10 · Failure and honesty rules

1. **Control failure** (C1-C7): the affected section is `NOT EVALUABLE`; its word is not claimed;
   the would-be numbers are printed beside with the failing control named.
2. **Quote failure** (C3): the candidate row is withdrawn, the miss is printed, and the absence
   statement is narrowed accordingly. A withdrawn row never becomes an absence by default.
3. **No number without its script, its captured `.out` and its input label.** No network. No file
   deleted. No absolute path in a committed output. Footings never pooled.
4. **A negative result is the deliverable.** If the record holds no admissible measurement, that is
   the answer, with the datum named; it is never softened into "needs more work".
5. **The row's word is not this lane's to write.** G13a stays `FAILS`; `KLC1`'s reading, `ESH1`'s
   reading and `OCS1R`'s reading stay information rows.

## 11 · What this lane does NOT do

- It does not fetch, download, or simulate a shear catalogue; it does not build a new estimator
  (that is the successor lane's job, if the absence stands).
- It does not re-grade G13a, G13b-d, G11a, G2, G10c or G15, and it does not touch PRX1.
- It does not convert an independent survey's dex level into the grader's `Z`, and does not pool
  footings, surveys or samples.
- It does not claim the record's cold component is a particle, and does not derive `kappa`.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing;
changes no gate word.
