# QW5_DIFF_TRIAGE — FROZEN CRITERIA (triage protocol)

Lane folder: `qwen_4_push/AGENTS_2026_12_12/QW5_DIFF_TRIAGE/`. Wave 5, 2026-12-12.
This file is the frozen protocol. It is committed alone, before any script, capture,
number or results file exists in this folder. It is append-only in spirit: if a rule
must change, a dated addendum is appended; no earlier rule is edited.

## 1. The frozen question

`QW5_VERIFY_NUM` (`VERIFY_REPORT.md`, `verify_results.json`) reports 7 numeric DIFFs in
6 findings (F1..F6) plus 5 protocol-adjacent notes (N1..N5) from nine wave-4 numeric
lanes. For each finding and note this lane must:

1. open the **owning lane's committed** script, report, capture(s) and results JSON
   (read-only) and locate every occurrence of the disputed number;
2. determine the **authoritative value** — the value the committed run actually
   produces under the lane's own frozen hypothesis set and stated settings;
3. classify the finding as exactly one of:
   - **TYPO** — the REPORT mis-transcribes a value that the committed script/capture
     prints correctly (digit dropped, transposed, wrong last digits at the printed
     precision, a 63-hex string for a 64-hex digest);
   - **PRECISION** — the REPORT and the run agree at the run's precision, but the
     REPORT rounds/truncates at a different digit, or prints a value at a precision
     the capture does not support (a rounding defect, not a wrong measurement);
   - **STALE** — the REPORT sentence or row reflects a superseded run, setting,
     script state or earlier correction and no longer matches the committed run of
     record;
   - **REAL** — the REPORT and a faithful rerun of the committed script disagree on
     the value itself in a way none of the above explains (different physics, state
     or hypothesis set), i.e. a genuine numeric discrepancy to be flagged to the
     owner;
4. state the **exact correction text** — the literal old string and the literal new
   string, and **where the record should say it** (file, section/table/row). The
   correction is a recommendation in this dossier only; no owner-lane file is edited.

## 2. Authoritative-source rule (per finding)

The hierarchy is fixed before looking at any value:

- **Primary:** the owning lane's committed `.out` capture produced by the committed
  script under the settings the script/lane declares, and the lane's
  `<LANE>_results.json`.
- **Secondary:** the committed script's code path — it defines what the run computes;
  a value printed nowhere but implied by the code is not authoritative unless this
  lane re-executes that exact code path in a scratch copy and records the output.
- **Tertiary:** `REPORT.md` prose. A REPORT number is *derived* only if both the
  committed capture and a fresh rerun are silent; otherwise the REPORT is either
  confirmed or corrected.
- If the REPORT quotes a *record* (another lane's file) rather than the lane's own
  run, the quoted record file is the authority for that quote, and the lane's own
  run is reported separately as the lane's number.
- A number is "authoritative" only with (a) the exact command, (b) the exact output
  line or JSON key, and (c) the hypothesis set/settings it depends on. All three
  are quoted in the dossier.

## 3. Re-execution rule (no lane file is run in place)

Every rerun is made in a scratch copy **outside the repository**
(`$HOME/.hermes/cache/scratch/qw5_diff_triage/<LANE>/`), byte-identical to the
committed lane folder, with the repository's record directories exposed read-only.
No owner-lane file is edited, ever. Fresh captures go to `_scratch/` inside this
lane folder and are **not committed**. Only the dossier, its JSON and any triage
script that is itself a deliverable are committed.

## 4. F4 special protocol (the one substantive-looking DIFF)

F4: `QW4_LENSING_HALF` K4(v), canonical R = 30 kpc: REPORT says
`4G DeltaSigma = 8.680050e-11 m/s^2`, `DeltaSigma = 1.55649834e+08 Msun/kpc^2`;
the committed capture `qw4_lensing_num.out` prints `4.910690e-11` and
`88058024.422708`. Ratio 1.7676 in both columns; the other five rows (canonical
100/300 kpc, alt 30/100/300 kpc) match.

Frozen procedure, in this order:

1. Copy the lane to scratch; run the committed `qw4_lensing_num.py` unchanged and
   confirm the committed `.out`/JSON reproduce byte-for-byte (modulo timing).
2. Instrument the exact K4(v) block in a scratch copy — do not alter the committed
   script — and print the six rows (footing v in {canonical, alt} x R in
   {30,100,300} kpc) at full double precision, together with the intermediate
   quantities: `r_M`, the core mass, the line-of-sight cutoff `1e6 r_M`, the
   quadrature `n`, `DeltaSigma_SI`, `4G DeltaSigma`, and the conversion to
   Msun/kpc^2.
3. Test **state dependence on v (footing)**: the canonical and alt rows must each be
   recomputed with both a0 footings; never pooled. Report both.
4. Test **state dependence on radius**: recompute `4G DeltaSigma(R)` on a dense R
   grid around 30 kpc (e.g. 1..1000 kpc) and report the value and local slope; state
   explicitly whether any R in the halo's valid range reproduces 8.680050e-11, and
   whether 8.680050e-11 / 4.910690e-11 = 1.7676 corresponds to a known ratio
   (radius ratio, mass ratio, footing ratio, quadrature/core choice, or an earlier
   script state).
5. Audit the git history of `qw4_lensing_num.py`, `qw4_lensing_lib.py`, the `.out`
   and the REPORT: did the K4(v) block, the lib's `DeltaSigma`, the constants
   (`KPC`, `MSUN`, `A0`) or the REPORT row change between commits? Compare every
   historical blob's K4(v) behaviour in scratch if a change exists.
6. Decide one of:
   - **STALE** if 8.680050e-11 is reproduced by an identifiable *earlier* committed
     state of the lane or by a superseded setting, and the current run is
     self-consistent;
   - **REAL** if no committed state, setting, footing, radius or documented
     quadrature reproduces it and the current run contradicts the report on content;
   - TYPO/PRECISION only if a digit-level explanation fits.
7. Report the six row values and the state dependence explicitly, including the
   canonical/alt separate values at 30 kpc and the ratio to the reported number.

## 5. Controls and falsifiers

- **C1 (capture reproduction):** each rerun's `.out` must reproduce the committed
  numbers at the lane's printed precision; a byte-level diff is recorded (timing and
  termination-line differences are listed, not silently ignored).
- **C2 (typo falsifier):** for any TYPO/PRECISION verdict, show the two strings
  character-by-character and demonstrate the claimed edit distance or rounding.
- **C3 (stale falsifier):** for any STALE verdict, identify the superseded state by
  commit (blob hash) or setting and reproduce the stale value from it.
- **C4 (REAL falsifier):** for a REAL verdict, show at least the full precision
  disagreement, the absence of any digit/precision explanation, and the state
  variables tried (v, R, settings, commit state).
- **C5 (no edits):** `git status --porcelain` over every owner lane must show no
  tracked modification attributable to this lane at the end of the run.

## 6. Words

Lane words for this dossier (verification-lane grammar):
**CONFIRMED** (the committed run reproduces the REPORT at its printed precision) /
**TYPO** / **PRECISION** / **STALE** / **REAL** / **OPEN** (the evidence needed to
classify is not on the record and could not be produced in scratch; the exact missing
evidence is named). A finding that changes no gate word must say so. This lane
adjudicates transcription, not physics: a reproduced error is still an error.

## 7. Deliverables and failure rules

- `CORRECTIONS_2026_12_12.md` — per-finding verdict, authoritative value with its
  source line, classification, and exact correction text + destination; the F4
  row table and state-dependence section; the non-numeric notes N1..N5; a
  "no gate word changed" statement.
- `corrections_results.json` — machine-readable: one object per finding/note with
  `id, lane, verdict, authority, reported, authoritative, correction_old,
  correction_new, destination, evidence`.
- `_scratch/` — scratch only, untracked, never committed.
- Failure rule: an unclassifiable finding is reported OPEN with the exact missing
  evidence; no value is invented, no owner file is touched, no gate word is written.

Frozen outcomes: **ALL SIX CLASSIFIED (with values)**, plus any REAL discrepancy
flagged loudly for the owner. A negative result (e.g. "F4 is REAL") is a valid
deliverable.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
