# NVA1 — FROZEN CRITERIA: non-vacuity audit of the Lean record behind the derivation spine

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

Committed alone, before any audit file, witness or table.

## Why

HIL1 (origin aaad9fd41d) proved in Lean that the variation class of BHS1 A7 holds only the zero variation: the
class asked the analytic level of Mathlib's smoothness scale together with compact support. A7's theorems were true,
on the three standard axioms, with no `sorry`, and their mutation twins failed as required. None of those checks
sees an empty or trivial hypothesis class. This lane asks the same question of every Lean statement the spine cites.

## Question

For each cited Lean theorem: can its hypotheses be met, and where it quantifies over a class of functions or fields,
does that class hold more than the trivial element?

## Input (frozen)

- `NVA1_INPUT_LIST.txt`: the 298 Lean names cited in backticks by DRV1's `SPINE.md` as it stands on origin at
  aaad9fd41d, in five parts (A1 72, A2 55, B 109, C 51, D 11). A name such as `Law.x` means the declaration `x` of the
  module `DRV1/Law.lean`; the auditor resolves each name to a file and line. A name that resolves to a module, a
  definition or a structure is recorded as such.
- Part D also takes, as controls with known answers: every theorem of `BHS1/Stationary.lean` (A7; expected
  DEGENERATE where it quantifies over `VarOK`), HIL1's `hilbert_variation`, `total_action_stationary`,
  `gravity_certified_from_action` (expected WITNESSED), and the master theorems of GRAVCERT and of FPC1's full chain
  with GCW1's models.
- Sources are read from the working tree; every file read must be byte-identical to origin's copy, or the difference
  is reported.

## Verdict per theorem (frozen words)

- **NO HYPOTHESES**: a closed statement, or one whose arguments carry no proposition.
- **PARAMETERS ONLY**: every hypothesis is an equality or inequality among real (or natural, rational) parameters.
  A numeric instance satisfying all of them at once is proved in the lane's Lean file.
- **WITNESSED**: a Lean theorem (in the record, named; or new in the lane) gives values of every argument that satisfy
  all hypotheses at once. Where a hypothesis is a class the statement quantifies over universally (variations, test
  functions, perturbations, admissible fields, solutions), the witness is not the zero or constant element, unless the
  statement is about that element by design (then said so).
- **DEGENERATE**: Lean proof that such a class holds only trivial elements.
- **EMPTY**: Lean proof that the hypotheses contradict each other.
- **CONDITIONAL ON AN OPEN ITEM**: a hypothesis is an existence statement or a named `Prop` that the record itself
  lists as open or as cited (a minimiser, a solution, a decay bound, a literature theorem). Named, with the place the
  record says so. Not a defect. If the spine row that cites the theorem carries the word PROVED and does not state
  the condition, the entry is flagged **ROW TEXT TO CHECK**.
- **NOT DECIDED**: with what was tried and what is missing.

A witness may reuse one from the record (for example the footing models of FPC1 and GCW1, `StaticSphere.pointMass`,
`Background.exists_bg`); it is then cited by name and the auditor checks that it meets the hypotheses of the theorem
in question, in Lean.

## Scans over the whole Lean record (part D)

All `.lean` files under `fable_independent_2026/lean_2026/` (not `.lake`) and the Lean files of the 2026-12-10 and
2026-12-11 lane folders.

- SC1. Every use of the top of the smoothness scale (`ContDiff ℝ ⊤`, `ContDiffOn`, `ContDiffAt`, `ContMDiff`, and
  `ω`): hypothesis or conclusion; if a hypothesis, whether it meets compact support, vanishing on an open set or a
  boundary condition that analyticity makes rigid.
- SC2. Every Prop-valued `structure` and every `def … : Prop` that appears as a hypothesis of a listed theorem:
  where it is proved or given a model; or that it is nowhere.
- SC3. Every hypothesis of a listed theorem that restricts a point to a set defined in the record (chart domains,
  parameter windows): the set is shown non-empty for parameters the theorem allows.
- SC4. Hypothesis pairs of the kind "f = 0 on S" with "f ≠ 0 somewhere" or "0 < x" with "x ≤ 0" after unfolding one
  level of the record's own definitions.

## Lane word (frozen)

- **NO FURTHER EMPTY OR DEGENERATE CLASS FOUND**: no theorem outside `BHS1/Stationary.lean` is DEGENERATE or EMPTY,
  and NOT DECIDED is at most 10 % of the listed theorems. The count of NOT DECIDED and of CONDITIONAL ON AN OPEN ITEM
  is stated beside the word.
- **FURTHER DEFECTS FOUND: n**: n theorems outside `BHS1/Stationary.lean` are DEGENERATE or EMPTY. Each is listed
  with its Lean proof, which the lead compiles and reads against the class definition before the word is written.
- **AUDIT INCOMPLETE**: NOT DECIDED above 10 %.

Beside the word, never part of it: the number of ROW TEXT TO CHECK flags (for DRV1; this lane changes no spine word),
and the result of the controls.

## Checks

- Controls: the A7 theorems that quantify over `VarOK` must come out DEGENERATE and the HIL1 theorems WITNESSED. If
  a control comes out wrong the audit is not trusted and the word is AUDIT INCOMPLETE.
- Every new Lean file compiles with exit 0 against the record's modules; `#print axioms` on every new theorem shows
  `[propext, Classical.choice, Quot.sound]` or fewer; no `sorry`, `admit`, `axiom`, `native_decide`.
- Run of record by the lead: the import closure of the lane's files compiled from source into an empty folder
  outside the repository, then the lane's files, then the axiom report.
- Lead's sample: 30 entries drawn with a fixed seed (20261211) across the parts; for each, the statement is read in
  source and the witness is checked against it. Every DEGENERATE, EMPTY and ROW TEXT TO CHECK entry is read by the
  lead.
- Twin: one witness per part is replaced by the zero element; the corresponding non-triviality statement must fail
  to compile.

## Limits (stated now)

- A witness shows a theorem is not empty. It does not show the hypotheses describe nature, nor that the theorem is
  the one the spine's prose claims; the spine's wording was graded by DRV1.
- PARAMETERS ONLY instances are numeric; they are not the footing values unless said.
- The list is what the spine cites by name. Lemmas the cited theorems use internally are covered only through the
  theorem that uses them.
- No spine word, gate word or count is changed by this lane. Defects found are reported to DRV1 as a patch file.
