# GTL3 FROZEN CRITERIA: every PASSES row and sub-row of form B's gate table, in Lean (after the G8 decision)

> kappa = 1/2 and the share 5.41 are FITTED. Footings (canonical a0 = 9.36e-11, alt 1.13e-10 m/s^2) are never pooled.
> Rule 6 and P9 stay ADOPTED. Cold dark energy is a gravitating field component, never a particle and never cold dark
> matter. This lane changes no gate word, relabels nothing and adopts nothing. The G8 change is the owner's decision of
> 2026-12-04 (`closure_2026_12_04/OWNER_DECISION_2026-12-04_G8_PACKAGE.md`), which this lane only transcribes.

Committed ALONE, before any script, fact file or Lean file. A later change is an append-only dated line in
`DEPARTURES.md` that says what had been seen when it was made.

## 0. The instruction

The owner, 2026-12-05 UTC, verbatim: "i need all my passes certified in lean please.. and failures too". This lane
takes the PASSES rows. The FAILS and NOT DECIDED rows belong to the sister lane GTL4; the operator inequality behind
G8b belongs to lane H2N4 (`closure_2026_12_04/H2N4_h2_bound_in_lean/`). Neither is duplicated here; both are cited.

## 1. Pin and what was seen before freezing

- Every source is read at ONE pinned commit, origin/main **21f11e37cc1f2eafba383932e4253f95ae4c9584**, with
  `git show 21f11e37cc:<path>`; the sha256 of each file at that commit goes into `gtl3_facts.json`.
- Seen before this file was written (not blind): ARA3 `formB_full_gates/TABLE.md` (whole) and ARA3 / ARA2
  `FROZEN_CRITERIA.md` gate sections; the G8 decision; H2N3 `REVIEW.md` (limits L1-L5, section 7); GTL1 `RESULT.md`,
  `LEDGER.md`; GTL2 `RESULT.md`, `FROZEN_CRITERIA.md`, `GTL2.lean`, `gtl2_facts.json`; C5 `README.md` and
  `c5_health.py` part 2 (FRW) and `c5_health.out`; V3X `README.md` table; V3W `w1_ppn.py` lines 1-130 and `README.md`
  lines 26-40; `FINAL_THEORY_2026_11_07.md` lines 1-45; FBC1.lean theorem list; `SV2_causality.lean`; CSA1
  `FROZEN_CRITERIA.md` section 5; FRZ1 `FROZEN_CRITERIA.md` gate lines; JNT2 `FROZEN_CRITERIA.md` (G1); XJ1 `RESULT.md`
  lines 72-82; FORM_B_SIX_RULES lines 66-76; SCORECARD rows 20-22; H2N4 `RESULT.md` (local commit 26eca5021f, after
  the pin, not on origin at the time of reading).
- Not read: `project_apeiron`, the two quarantined LCDM folders, `real_research/data/widebinaries/dr4ea1/`,
  `_external_data/`, the release-day folder under `dr4_push_2026_11_05/`.

## 2. Rows in scope (per footing; canonical and alt each get their own ledger line)

After the decision, the PASSES gates are G1, G3, G4, G5, G6, G7, G8, G9, G12, G14 on both footings, and the PASSES
sub-rows are G0a, G8a, G8b (with limits), G8c (criterion B), G10a, G10b (alt only), G11c. Outside the gate list:
R21 on canonical. In scope:

- **New work (deliverable C):** G0a, G7, G8a, G8c (criterion B), G14, R21 canonical, G5's mass-ratio leftover, G9's
  hypotheses, and the gate word G8 from its sub-rows.
- **Listed, not redone (deliverable D):** G1, G3, G4, G5, G6, G9, G12 (GTL1, GTL2); G10a, G10b alt, G11c (GTL1).
- **G8b:** transcribed with its limits; its operator step is H2N4's. This lane says what H2N4 delivered and what it
  would still have to deliver for G8b to count as certified; it does not certify G8b.

## 3. Words (exactly one per row and footing)

- `CERTIFIED`: a Lean theorem on exact quoted numbers, or the formalised statement, compiles; its planted twin fails;
  every number is compared with a line the record froze, quoted with `path:line`.
- `CERTIFIED UNDER STATED HYPOTHESES`: as above, but the step from the record to the theorem passes through named
  hypotheses. Every hypothesis is listed with (i) its source in the record and (ii) whether the record tests it
  (TESTED with the test's `path:line`, or NOT TESTED).
- `CITED`: Lean already in the record states it. The file is recompiled unchanged (bytes equal to the pin), its
  `_MUTATE` twin is recompiled and must fail, and the ledger says exactly what the theorem states and what it does not.
- `BLOCKED: NEEDS A FROZEN LINE`: the record froze no pass line or definition for the word. The lane writes the
  smallest definition that would make the row certifiable, labelled PROPOSED, and compiles the theorem that would
  certify the row under it in `GTL3_PROPOSED.lean`. That file is never counted as a certificate. If more than one
  smallest definition is natural and they give different words, every one is written with its outcome.
- `BLOCKED: NOT A MATHEMATICAL STATEMENT`: the lane says what kind of statement it is and what evidence the record
  holds.
- Rows already certified by GTL1 / GTL2 keep their lanes' words (`CERTIFIED`, or the scope those lanes stated) and are
  listed with theorem names, file and twin.

A row counts as "carrying a certificate" iff its word is CERTIFIED, CERTIFIED UNDER STATED HYPOTHESES or CITED.
BLOCKED rows do not count. Counts are per footing and never pooled.

## 4. Deliverables and what each must meet

**A. `G8_ROWS_REVISED.md`.** Rows G8, G8a, G8b, G8c as they read after the decision. Each cell: `path:line` at the
pin and a verbatim excerpt of at most 20 words. Must print: G8c by criterion B PASSES; criterion A FAILS beside it;
the words "chosen after grading"; G8b's limits L1-L5; the Jeans sentence and its pointer to G0; the new count line
10 / 5 / 1. `check_g8_rows.py` re-reads every excerpt from git at the pin (path tracked, line exists, excerpt a
verbatim substring, at most 20 words), checks that every required element above is present, and checks that no
`path:line` in the file lacks an excerpt; `--twin` plants errors (a changed excerpt, a wrong line, criterion A's line
removed, "after grading" removed, one limit removed) and each must be caught. TABLE.md is not edited.

**B. The revised table's logic in Lean (`GTL3.lean`).** Sub-row words as data per footing (G8 as decided, every other
row as TABLE.md); TABLE.md's reading rule (TABLE.md:25-27: FAILS if any sub-row FAILS, else NOT DECIDED if any is not
decided, else PASSES) as a function; theorems: each of the sixteen gate words per footing; counts 10 / 5 / 1 per
footing; a structure for G8c that carries both readings (criterion A word, criterion B word, a flag that B was chosen
after grading) whose certified instance has A = FAILS, B = PASSES, flag = true, and a theorem that the revised table
object is built from that instance (a table with A dropped, or with the flag false, is a different object and the
theorem does not hold for it). Twins (each must fail): G8c set back to FAILS gives 9 / 6 / 1 and breaks the count
theorem; criterion A recorded as PASSES; the flag false; G8b set back to NOT DECIDED; G10b canonical PASSES moving
G10's word (it must not).

**C. Per row (section 2), the word of section 3.** G0a and G8a by the GTL2-G5 route: a sympy script executes the
record's own expression lines (cited `path:line`, read from git at the pin, never from the working tree) to produce the
reduced equations or the quadratic action; Lean states the algebra on them; the audit checks that each Lean expression
equals the sympy string. Planned targets, stated before any script is written:
- G0a: from V3W's reduced static spherical Lagrangian (`w1_ppn.py` L_GR, L_P, Wfun), in the weak-field scaling
  (Phi, Psi, P and a0 all O(epsilon)), with Lambda = mu_K = 0 and the gamma_L term absent, the epsilon^2 Lagrangian
  and its Euler-Lagrange equations; Lean: the P equation and the integrated Phi equation give g^2 / (a0 + g) = g_N.
  Hypotheses listed (static, spherical, weak field, vacuum exterior with flux normalisation, Lambda = mu_K = 0, the
  screening term negligible, zero slip from GTL2).
- G8a: C5's FRW part (`c5_health.py` lines 494-659), executed at the pin with the record's own beta = 0 reduction,
  gives the reduced kinetic matrix; it must equal C5's committed line exactly; Lean: with the record's K(Q) =
  mu_K^2 (Q - 1)^2 (so K'' = 2 mu_K^2) and eta = 0, no entry is negative for a, K, N > 0, H != 0. Minkowski tensor
  sector: the lane's own transverse-traceless ansatz substituted into C5's Lagrangian line; positive kinetic
  coefficient and omega^2 = k^2. What is not covered (Minkowski scalar sector, WKB scope) is listed as hypothesis.
- G8c criterion B: CITED (`SV2_causality.lean`, twins `SV2_causality_MUTATE.lean`), plus GTL3's statement that an
  instantaneous leg (dt = 0, |dx| > 0) lies outside the light cone, so that both readings are stated.
- R21 canonical: 2.87 against the gate Delta chi^2 <= 4 (FRZ1's gate, as JNT2's G1 route and XJ1 quote it).
- G7, G14, G5 ratio: expected BLOCKED: NEEDS A FROZEN LINE with PROPOSED definitions in `GTL3_PROPOSED.lean`.
- G9: hypotheses of the GTL1 / GTL2 certificates listed with tested / not tested.

**D.** Already certified rows listed, not redone. **E.** `LEDGER.md` (one line per PASSES row and sub-row per
footing: word, line graded against, theorem names, file, twin result, assumed, remaining) and `RESULT.md` (counts by
word per footing first, then the list of what the owner would have to decide).

## 5. Twins, audit, compile

- One twin per GTL3 theorem, each its own declaration in `GTL3_MUTATE.lean` (and `GTL3_PROPOSED_MUTATE.lean`); a twin
  that compiles is NOT BITING and its theorem does not count. A script maps every compiler error to its twin.
- Each sympy script has a planted twin that must change its compared string.
- `gtl3_audit.py`: every tagged literal in the Lean files equals its fact (exact rational); every fact's excerpt is a
  verbatim substring of its line at the pin, at most 20 words, containing the value string; the file sha256 at the pin
  matches; the Lean expressions equal the sympy strings; cited Lean files are byte-equal to the pin. A planted-error
  run (one wrong literal, one wrong source line) must be caught.
- Compile from `fable_independent_2026/lean_2026` with `lake env lean <relative path>`, under `nice`, one process at a
  time, after checking swap use is under 3,000 M. Nothing in that folder is edited; no `lake update`, no `lake clean`.
  No `sorry`, no new `axiom`; `#print axioms` for main theorems. `lean_run.txt` records commands, sha256 and output.

## 6. Wording

Words for gates stay TABLE.md's and the decision's. Nothing here says data confirm, support, rule out, close or prove a
theory; nothing is called closed, derived (by this lane) or adopted. A Lean lemma "is proved in Lean" and nothing more.
PROPOSED definitions are for the owner's own dated decision; this lane adopts none.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
