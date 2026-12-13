# QW5_RECORD_FIXES — FROZEN CRITERIA

Lane `qwen_4_push/AGENTS_2026_12_12/QW5_RECORD_FIXES`, wave 2026-12-12.
Committed ALONE, before any script, roster, checker, capture, twin or number exists in this
folder. Information only: adopts nothing, changes no gate word, edits no record file, applies
no correction.

## 1. The frozen question

Assemble the exact **record-correction dossier** named by every wave-5/6/7 lane's
`DEPARTURES.md`: for each record-level correction, the exact location, the exact issue with
its numbers, the proposed diff **as text (never applied)**, the lane that reported it, and
whether it would move a gate word (it must not; any that would is flagged).

The output is a **DOSSIER** — the owner's patch list. This lane applies no correction and
moves no gate word. It re-runs no lane, certifies no physics, retires no row, re-reads no
target, and writes no gate word (PASSES / FAILS / NOT DECIDED / NO-GO / RETIRED are quoted
from the record where needed, never issued).

## 2. Inputs (read-only)

- Every `qwen_4_push/AGENTS_2026_12_12/QW5_*/DEPARTURES.md` (47 files exist at the freeze),
  and every `QW5_*/SOURCES.md` where present.
- The record files those departures cite: `closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md`,
  `closure_2026_12_08/FRZ1_record_freeze/FREEZE.md`, `astra_63_push/README.md`,
  `astra_63_push/THEORY.md`, `closure_2026_12_03/ARA7_mutation_search_two_readings/engine/RESULT_FULL_RUN.md`,
  and the lane files named in each item below.
- Nothing outside the repository. No network. No lane is re-run.

## 3. The frozen roster (16 items)

Each item is a record-level correction **reported by a lane's DEPARTURES** (or, for R8, by a
lane REPORT that corrects another lane's reading). The roster is fixed here before the checker
runs; an item that cannot be verified is reported UNVERIFIED and stays on the roster.

| id | reporting lane | departure | subject |
|---|---|---|---|
| R1 | QW5_PACKAGE | D4 | G0b's frozen row carries two unequal clauses (`D_3 >= 1` vs delivered `>= 5.41 M_b`) |
| R2 | QW5_PACKAGE | D3 | the parent-aggregation convention tension in `CLOSURE_SHEET.md` |
| R3 | QW5_ACTION_TERM | D1 | `THEORY.md`'s printed shell term is the ENERGY integrand, not the Lagrangian |
| R4 | QW5_ACTION_TERM | D5 | `QW5_G11A_WITNESS` prints `C_law_fold` 0.104806 vs its own JSON 0.10619842 |
| R5 | QW5_G2_PATH | D4, D5 | the `+0.119` range is the alt max; the G2 row says L* 24 pc vs the adopted 25 pc |
| R6 | QW5_VERIFY_NUM | D6 (finding F4) | LENS K4(v) at 30 kpc: REPORT 8.680050e-11 vs capture 4.910690e-11 (ratio 1.7676) |
| R7 | QW5_S14B_TRACE | D1 | O2's frozen weak-gradient identity is FALSE as stated (inner-face flux omitted) |
| R8 | QW5_J_FORM | REPORT §6 (beside the word) | A4's eta = 10 zeros are REAL, correcting `QW5_J_DERIVE`'s float-artifact reading |
| R9 | QW5_TC_SWITCH | REPORT §4 (record-level) | the record's l = 0 / l = 1 equations differ by a measured factor 3 |
| R10 | QW5_FORMATION_CONT | D2(a) | the QW4 "tangential contact" reading was wrong: the contacts are generic folds |
| R11 | QW5_FORMATION_TAU | REPORT §10 | node-centred convergence REFUTED; only the edge family has a limit |
| R12 | QW5_SHORTTIME | D3, D4 | the frozen clause count (4) is exceeded (6) and E4's discretization residual |
| R13 | QW5_CHAIN5 | D1 | the printed `LocalMovingContinuation` carries `+2 C_u/u`; the refined form is `-2 C_u/u` |
| R14 | QW5_P_ELIM | D5 | `THEORY.md`'s `F[C,Q]` paragraph's Euler equation has the opposite sign to its printed radial equation |
| R15 | QW5_BOLTZ2 | D6, D7 | the frozen L1(b) line is miscalibrated and L1(c) is ill-posed at the frozen k |
| R16 | QW5_G0B_POST | D5 | there is no 2400-shell device surface at log M_b = 10.75; the benchmark is interpolated |

## 4. The verification rule (frozen)

Every item must be checked **against the lane file that reported it, the words**. The checker
implements six rules; an item counts as VERIFIED only if all six pass.

- **V1 — provenance.** The lane named in the roster exists; its `DEPARTURES.md` (or REPORT for
  R8/R9/R11) carries the departure marker frozen in the roster (`D4`, `D5`, `D3`, `D6`/`F4`,
  `D1`, `§6`, `§4`, `D2(a)`, `§10`, `D3`, `D4`, `D1`, `D5`, `D6`, `D7`, `D5`).
- **V2 — verbatim quote.** Every quoted string in the item appears **byte-for-byte** in the
  cited file exactly as the dossier prints it. Unicode, backticks and spacing are part of the
  quote. A paraphrase, a re-typeset formula or a normalised dash fails V2.
- **V3 — numbers.** Every number in the item either (a) appears verbatim in a cited file, or
  (b) is recomputed by the checker from numbers that do appear, to the frozen tolerance:
  **1e-6 relative** (or the precision the departure itself states, when coarser). A number
  that matches neither fails V3.
- **V4 — gate word.** The item's gate-word field reads `none`. The dossier contains no
  sentence that issues or moves a gate word; where an item's owner decision *would* move one,
  the item says so explicitly and still proposes no such change.
- **V5 — diff as text.** The item carries at least one block tagged `proposed diff (not
  applied)`, holds the exact old text and the proposed new text, and the dossier contains no
  line that claims a correction was applied. (The checker greps for application markers such
  as `APPLIED:` and fails on any occurrence outside the words "not applied".)
- **V6 — completeness.** The summary table has exactly one row per roster id; every roster id
  appears exactly once as an item heading; no roster id is missing or duplicated.

## 5. Words (this lane's only words)

- **VERIFIED** — an item whose quotes, numbers, provenance and gate-word field all pass
  V1-V6. This is a statement about **document agreement**, not about physics.
- **UNVERIFIED** — an item whose text or numbers cannot be checked against the file that
  reported it. Reported, never dropped; not counted in the delivered total.
- **CONTRADICTED** — a departure whose own text is wrong (a misquotation, a wrong arithmetic
  claim, or a citation to a file that does not say it). Reported with the correct value.
- No `PROVED`, no `REFUTED`, no gate word is issued by this lane about the record's physics.
  The only verdicts in this dossier are VERIFIED / UNVERIFIED / CONTRADICTED.

## 6. Twins and controls (frozen)

Each twin must **FAIL on content**; each control must **pass**.

- **T1 QUOTE ALTERED** — one quoted string changed by one character (a digit in `0.10619842`).
  Must fail V2.
- **T2 INVENTED CORRECTION** — an item attributed to a departure that does not exist (a
  non-existent `QW5_PACKAGE` D9 saying the G0b clauses are equivalent). Must fail V1.
- **T3 ARITHMETIC** — the `C_law/share` factor stated as `1.6570` instead of `1.657726...`.
  Must fail V3.
- **T4 GATE WORD** — an item whose gate-word field reads `PASSES` (a word moved). Must fail V4.
- **T5 UNVERIFIABLE CITATION** — an item quoting a file that does not exist. Must fail V2.
- **C1 BYTE COPY** — a byte-identical copy of the roster. Must pass.
- **C2 REORDERED** — the roster with items in reverse order (same content). Must pass V6.
- **C3 REFLOWED DOSSIER** — a copy of the dossier with all prose re-wrapped at a different
  column but every quote and number identical. Must pass V2/V3.

A twin that passes means the criteria are wrong; that is reported in `DEPARTURES.md`.

## 7. Failure rules

- A failed V-rule is reported per item and per rule, with the offending text printed.
- The lane word is `DOSSIER DELIVERED` only if at least 14 of the 16 roster items are
  VERIFIED and no item is silently dropped. Otherwise the word is `DOSSIER PARTIAL`, with the
  unverified items named.
- Any item that **would** move a gate word is flagged `GATE-WORD RISK`; the dossier still
  proposes no such change, and the flag is counted in the report.
- Nothing here changes `D_3`, `tau*`, L*, 5.41, kappa, rule 6, or any row's word.

## 8. Deliverables

`FROZEN_CRITERIA.md` (this file, committed alone first), `CORRECTIONS_2026_12_12.md` (the
dossier), `REPORT.md`, `DEPARTURES.md`, `SOURCES.md`, `scripts/` (builder + checker),
captured `.out` files, `corrections_items.json` (the machine-readable roster the checker
consumes), `QW5_RECORD_FIXES_results.json`, `twins/` and `twins/controls/`. Scratch stays in
`_scratch/` and is not committed.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
