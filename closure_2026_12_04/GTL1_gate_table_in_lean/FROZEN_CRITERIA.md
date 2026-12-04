# GTL1 FROZEN CRITERIA: form B's gate table G0-G15 as a Lean ledger

> The registered Gaia DR4 wide-binary label is UNDECIDED on both footings. kappa = 1/2 and the share 5.41 are FITTED.
> Footings are never pooled. Rule 6 and the stiffness P9 stay ADOPTED. Cold dark energy is a gravitating field
> component, never a particle. This lane computes no new physics, relabels nothing and adopts nothing.

Committed ALONE, before any script, fact file or Lean file. A later change is an append-only dated line in
`DEPARTURES.md` that says what had been seen when it was made.

## 0. Why

The owner's rule for calling the framework complete
(`prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-12-02m_ALL_GATES_NAME_AND_SEARCH.md`, section "The session's reading",
item 1) needs every gate G0-G15 to read PASSES and a Lean certificate that compiles while its planted twin fails. The
record's gate table for form B
(`closure_2026_12_03/ARA3_action_search_all_gates/formB_full_gates/TABLE.md`) reads 9 PASSES / 6 FAILS /
1 NOT DECIDED and carries no Lean certificate of its own. This lane builds a ledger: for every gate row and sub-row on
each footing, the frozen line, the quoted number, the margin, and, where the word is an inequality between quoted
numbers, a Lean theorem with a planted twin.

## 1. Pinned inputs

- Every source is read at ONE pinned commit, origin/main **21899674e4cb3ccc25f0b362cec5f1cc739ea429**, with
  `git show <commit>:<path>`. The sha256 of each file at that commit is recorded in `gtl1_facts.json`.
- Sources: TABLE.md, evidence.json and check_evidence.py of ARA3's `formB_full_gates/`; ARA3 `FROZEN_CRITERIA.md`
  section 3 (gate definitions); ARA2 `FROZEN_CRITERIA.md` rows S1, S2, H1-H3; FBR1 `RESULT.md`, `G8B_H2_AT_P9.md`,
  `G0B_AT_P9.md` (rows at P9); and each committed file that TABLE.md cites for a number, read at the pinned commit (a
  line that moved since ARA3's own pin is read where it now stands and the move is reported).
- Quoted beside a row, never substituted for the row's own grader: HFG1 `RESULT.md` (G11a on host-free lenses), MWD1
  `RESULT.md` (G12, design B), the registered DR4 wide-binary label (G15).
- The DR4 release folder `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/` is NOT opened. Where TABLE.md's
  deciding number for a row comes from that folder (G12, G15), the number is read from TABLE.md's own verbatim excerpt
  at the pinned commit, and the record's existing Lean certificate for those numbers
  (`closure_2026_12_02/DR4RES1_results_deposit/DR4RES1.lean`) is cited.
- The quarantined folders named in the lane brief, `project_apeiron` and `_external_data/` are not read.

## 2. The rows

- Every gate G0-G15 and every sub-row of TABLE.md's gate table (G0a, G0b, G8a-G8c, G10a-G10d, G11a-G11c, G13a-G13d),
  plus the four rows TABLE.md lists outside the gate list (R25, R21, R36, RKZ) as information rows.
- Each row is written once per footing: canonical (a0 = 9.36e-11 m/s^2) and alt (a0 = 1.13e-10 m/s^2). A row TABLE.md
  marks "both" becomes two ledger lines. Where the source gives one number for both footings, both lines carry it and
  say so. No number is averaged or pooled across footings.
- The "word in the record" is TABLE.md's word column at the pinned commit, never changed here.

## 3. Lane words (one per ledger line)

- **CERTIFIED**: the row's word reduces to inequalities between quoted numbers (the frozen line and the deciding
  number), or, for a gate with sub-rows, to TABLE.md's stated reading rule applied to the sub-rows' quoted words; a
  Lean theorem with those literal numbers compiles; its planted twin fails. A row may also be CERTIFIED by citation:
  an existing Lean theorem of the record states the same inequality with the same numbers; it is named, its literals are
  checked against this lane's facts by the audit, and its file and twin file are compiled here unchanged. Where a row's
  line has a clause that is not a number comparison (for example "derived", "computed for the family's action"), that
  clause is a property of the input and is listed as a carried precondition; the certificate covers the step from the
  quoted numbers to the word.
- **NOT AN ARITHMETIC ROW**: the word does not reduce to an inequality between quoted numbers (a construction, a
  derivation, a carried scorecard word, a NOT CONSTRUCTIBLE statement, a line that the row's quoted sources do not
  state). The ledger says what a certificate would need and whether Lean elsewhere in the record covers it.
- **MISMATCH**: the quoted numbers do not give the quoted word under the quoted line. Reported in full; nothing is
  changed. A quoted number that is inconsistent with another quoted number while the word still follows is reported as
  a NOTE, not a MISMATCH.

## 4. Lean

- One file `GateTable.lean` (Mathlib, numbers as exact rationals in `ℚ`, no floats), one theorem per certified row named
  by gate and footing; every literal that comes from a source is tagged `/- fact <id> -/`; the only untagged literals
  allowed are the structural constants 0 and 1 (a ratio "of the bound" is compared with 1) and the 10-power scaling
  written inside a tagged rational.
- One theorem counts the gates whose word is PASSES from the sixteen quoted gate words, and one counts the PASSES gates
  that carry a certificate here or by citation.
- Twins: `GateTable_MUTATE.lean` holds one twin per certified theorem: the deciding number moved across the line, or,
  for an aggregation or count, one quoted word or the claimed count changed. Each twin is its own declaration, so
  Lean reports each failure separately; `gtl1_twins.py` maps every compiler error to its twin and records per twin
  whether it failed. A twin that compiles is reported as NOT BITING and its row is not counted as certified.
- Compile exactly as `closure_2026_12_03/KFP1_kappa_half_formula_chain/lean_run.txt`: from
  `fable_independent_2026/lean_2026` run `lake env lean <relative path>`. Nothing inside that folder is edited; no
  `lake update`, no `lake clean`. `lean_run.txt` records the command, the sha256 of each .lean file and the full
  output. The cited files are compiled the same way, unchanged.
- A certificate certifies the step from the quoted inputs to the word. It does not certify the inputs, the physics,
  the data or the code that produced the numbers.

## 5. Audit

`gtl1_audit.py` checks: every tagged literal in both Lean files equals its fact's value exactly (as a rational); every
fact's excerpt is a verbatim substring of its cited line at the pinned commit, has at most 20 words, and contains the
fact's value string; every file's sha256 at the pin matches `gtl1_facts.json`; every cited theorem exists at the pin
with the cited literals. A planted-error run (one wrong literal in a copy of the Lean text, one wrong source line in a
copy of the facts) must be caught; its output is `gtl1_audit_MUTATE.out`. The audit passes iff every check passes and
both planted errors are caught.

## 6. Margins

For every arithmetic line the ledger gives the distance from the deciding number to the line in the row's own units
and as a ratio (number / line). For a FAILS row it says which number would have to move, by how much, for the word to
change; where several clauses fail, each failing clause is listed (moving one alone does not change the word).

## 7. Wording

Words for rows are TABLE.md's (PASSES / FAILS / NOT DECIDED). Nothing here says data confirm, support, rule out or
settle anything; nothing is called closed, derived or adopted; the name the owner reserves for a form that passes every
gate is not written in this lane's files.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
