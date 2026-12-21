# RHOC2 — can every row of the gate card pass, on either footing? (frozen criteria)

Date: 2026-12-21. Committed alone, after RHOC1's result (f635b0b141) and before any RHOC2 lane opens a source
number. The lead has read RHOC1's pinned numbers for these rows (that is RHOC1's output) and the starting points
named in §1; no lane has run. Information only: adopts nothing, changes no gate word, edits no frozen criterion and no
other session's lane. κ = ½, the cold share 5.41 and L* = 24 pc are FITTED. The two footings
(canonical, a₀ = 9.360324825e-11 m/s²; alt = critical-density, a₀ = 1.131203541e-10 m/s², RHOC1 Q0)
are never pooled. Nothing here says the data favour the framework.

## 0. Rows and lanes

One lane per row that is not a clean PASS on both footings, one writer per folder, each folder
`closure_2026_12_21/RHOC2_all_rows_swing/<ROW>/`:

| folder | row | card word (canonical / alt, RHOC1) | why it is here |
|---|---|---|---|
| `G0b/` | G0b | FAILS, POSTULATED / same | a fail |
| `G2/` | G2 | FAILS (standing), waits DR5 / same | a fail; alt z_N 2.9916 against > 3 |
| `G8/` | G8 | PASS (decision row) / same | added by RHOC1: its PASS rests on Carl's decision of 2026-12-04, which chose criterion B after the row was graded under criterion A (light-cone), which FAILS |
| `G10c/` | G10c | FAILS, NO-DATA / same | a fail |
| `G11a/` | G11a | FAILS, NO-GO / same | a fail; alt needs 1.0093x the supply |
| `G13a/` | G13a | PASSES, FRAGILE / same | a fragile pass, re-registered and signed after its numbers were known (disclosed) |
| `G15/` | G15 | NOT DECIDED / same | undecided |
| `G16/` | G16 | NOT DECIDED / same | undecided; RHOC1 also carries here RKZ3's alt-only vertical exclusion, which FRZ1 files under G16 |
| `R21/` | R21 (not a card row) | PASSES / FAILS (6.37 against 2.87) | added by RHOC1: the one standing, certified, alt-only fail off the card; graded for the price of the critical-density footing, never added to the card |

Rows G1, G3, G4, G5, G6, G7, G9, G12 and G14 are clean passes on both footings by their frozen lines (RHOC1) and get
no lane; RHOC1's notes that G6 and G14 pass by construction are carried into the synthesis, not re-graded.

## 1. The three questions, per row, per footing

- **QA (admissible reading).** Is there a reading of the row ALREADY ADMISSIBLE under the frozen
  rules under which the row passes? A reading is admissible iff it is (i) written in the row's
  frozen criterion, a committed pre-registration (PRX1 and its addenda A1-A4 under
  `closure_2026_12_08/PRX1_open_row_preregistration/`, the DR4 pre-registration and its
  amendments) or a dated decision of Carl's, each committed before the data it grades, or (ii) the
  record's adopted reading of the row. A reading invented here, or chosen after its number was
  seen, is NOT admissible: it is reported as "would need rule change X", with X the frozen text it
  would change (file:line), never as a pass.
- **QB (datum in hand).** Is there a public datum ALREADY IN HAND (stored in the repository, or in
  `_external_data/`, with its provenance on record) under which the row passes by its frozen line?
  No download. A web page may be read only to check the public status of a datum the record
  names (release date, archive state), with URL and date recorded; no data file is fetched.
- **QC (what is missing).** If QA and QB are both no: exactly what is missing, as one or more of
  NEW DATA (the named datum, who produces it, the earliest date on record), CARL'S DECISION (the
  decision, and the frozen rule it would change, file:line), or PROVEN NO-GO (the proof: file,
  Lean file if any, its premises, and whether a premise is itself a decision that could be
  revisited).

The record is checked before anything is proposed: `qwen_4_push/AGENTS_2026_12_12/
FINAL_CLOSURE_2026_12_12.md` (§2, §42, §48-§52), the PRX1 pre-registration, `closure_2026_12_20/
DR4_OVERLOOKED_REVIEW_2026-12-20.md`, `muse_glimmer_push/MGL17_fail_survey/RESULT.md`, and for G11a
MGL13 to MGL19 (`muse_glimmer_push/MGL13_threshold_fmin` to `MGL19_base_relocation`: another
session's lanes, local, information only, read and cited, never edited).

## 2. Verification (a pass is checked as hard as a fail)

A candidate PASS on a footing is reported as PASS-AVAILABLE only if all hold:
1. the number is reproduced from the record's stored outputs, or by re-running an existing
   harness on stored inputs (one nice'd process, at most about ten minutes, no download), and the
   reproduction is printed beside the record's value;
2. the frozen line is quoted verbatim with file:line and the number is graded against that text,
   not a paraphrase;
3. the reading's admissibility (§1 QA) is shown by commit order (`git log` dates of the criterion
   against the data it grades);
4. a planted mutation (the number moved past the line by the margin plus 10 %, or the line moved)
   flips the word, and the flip is printed.
A candidate FAIL or NO-GO is checked the same way: the deciding number reproduced or pinned, the
frozen line quoted, and the proof's premises listed.

## 3. Words, per row and per footing (never pooled)

- **PASS-AVAILABLE**: QA or QB yields a pass verified by §2.
- **NEEDS DATA (D)**: no admissible pass; the named datum would decide it under an admissible reading.
- **NEEDS DECISION (X)**: no admissible pass; a pass would need Carl's decision changing frozen rule X.
- **NO-GO**: a proof on record closes every admissible reading; premises listed.
A row may carry more than one of the last three (for example NEEDS DATA under the frozen rule and
NEEDS DECISION for a faster route). Each lane also prints the row's current card word, unchanged.

## 4. Output and closing synthesis

Per lane: `RESULT.md` (lead line: the word per footing; then QA, QB, QC; the §2 checks; what would
flip the row) and any check script it ran. The lead's `RHOC2_all_rows_swing/RESULT.md`: one
seventeen-row table (card word canonical / alt; RHOC2 word canonical / alt; what would flip each
non-pass) and one paragraph answering whether all seventeen can pass, on which footing, and at what
price (data, decisions, rule changes), with RHOC1's off-card failures of the critical-density
footing listed beside it.

Lanes write only inside their own folder and do not commit; the lead checks each finished lane (its numbers against
their pins, its check script re-run) and commits each folder with explicit paths. A lane that cannot finish its §2
checks reads INCOMPLETE on that footing and is pushed only if the rest of it is clean.

Termination line: RHOC2; information only; changes no gate word; κ = ½, 5.41 and L* FITTED;
footings never pooled.
