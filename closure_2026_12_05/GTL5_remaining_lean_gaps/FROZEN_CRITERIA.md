# GTL5 FROZEN CRITERIA: the leftovers of GTL4, and one index of every row of form B's gate table in Lean

Committed ALONE, before any script, fact file, Lean file, run or number of this lane.

> kappa = 1/2 and 5.41 FITTED. Footings never pooled (canonical a0 = 9.36e-11, alt 1.13e-10 m/s^2). Rule 6 and P9
> stay ADOPTED. Cold dark energy is a gravitating field component, never a particle. This lane changes no gate word,
> relabels nothing and adopts nothing. A lemma may be proved in Lean; no theory is derived or closed here. A
> certificate checks the step from the quoted numbers to the word. It does not check the numbers, the physics, the
> data or the code that produced them.

## 0. The owner's instruction (2026-12-05 UTC), verbatim

"i need all my passes certified in lean please.. and failures too"

GTL3 (`closure_2026_12_04/GTL3_every_passing_row_in_lean/`) and GTL4 (`closure_2026_12_04/GTL4_every_failing_row_in_lean/`)
did the rows. This lane takes only what GTL4 left open and that waits on no owner decision, and then writes one index.
Counts quoted for form B (10 PASSES / 5 FAILS / 1 NOT DECIDED) are BY DECISION (the owner's G8 package,
`closure_2026_12_04/OWNER_DECISION_2026-12-04_G8_PACKAGE.md`); wherever G8 or G8c is shown, criterion A (the light
cone) is printed beside it as FAILS, and the choice of criterion B is marked as made after grading.

## 1. The pin

Every source is read at commit **16c4c513617bf6edf68961d8c529e1cccdecbcfe** (`git show <pin>:<path>`), with the file's
sha256 at the pin recorded beside each fact. Lean files of earlier lanes are compiled from the working tree, and the
index records whether their bytes equal the pin's.

## 2. Item 1: row 36 (NGC 147 and IC 1613)

GTL4 left NGC 147 and IC 1613 uncertified ("their uncertainties are not printed in the files read"). RB2
(`closure_2026_11_09/RB2_form_b_hosted_rows/`) prints them in its committed output `rb2.json` (per-system rows under
`footings.canonical` and `footings.alt`): for each object Delta (iso, strong), sd, k_i, s_i and s_strong. The frozen
lines are RB2 `FROZEN_CRITERIA.md:83-84` (LOW iff Delta_iso + 2 s_i < 0, s_i = sqrt(sd^2 + (0.15 k_i)^2)) and `:89-90`
(TIDES CAN REACH iff at the strong edge B's residual + 2 (its uncertainty) >= 0, else TIDES CANNOT REACH); 0.15 is
`rb2.py:48` (UPS_PRIOR).

Certificates, per footing, per object: (a) LOW; (b) TIDES CANNOT REACH; (c) the printed s_i satisfies the frozen
formula, |s_i^2 - (sd^2 + (0.15 k_i)^2)| <= 1e-12 (s_i is a float result of hypot; the bound is the float tolerance, not
a frozen line); and the row: all four objects of row 36 (DF2, DF4 from GTL4's `R36_*`, restated here with the same
facts) are LOW and TIDES CANNOT REACH on that footing. Twins: an s_i or s_strong moved so that the line is not crossed.
Stated hypotheses: IC 1613 has no host (r_J null in rb2.json), so the strong-edge residual is the isolated one; NGC
147's strong edge is RB2's projected / SE2 reading (r_J / r_1/2 5.10 canonical, 5.33 alt at the strong edge, as
printed); the shared estimator, M/L and no gas term (SCORECARD row 36) are not tested here. If the per-object numbers
are not where named, the lane says exactly which number is missing and does not invent one.

## 3. Item 2: G11b, scorecard row 13, on alt

RGK1 (`closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule/`) stopped its frozen run after the canonical footing
(compute budget; AMENDMENT_A1.md, `rgk1_one1.out`): "[alt] FROZEN READING of row 13: NOT COMPLETED". Completing it is
a re-run of the same script, `rgk1_one1.py` without `--a1`, resuming from the frozen run's own checkpoint
`rgk1_one1_partial.json` (canonical complete, alt absent). Data on disk (KiDS bright sample, LePhare, lr_lenses,
cfg110_perlens, cfg96_stack, brouwer2021_rar, ko1_shape.json, ONE1 / XJ1 / SRH1 / FRZ1 / FLD1 files). Estimated cost from
RGK1's logs: about 45-60 CPU-minutes for alt, peak about 1.6 GB.

**How it is run, unchanged.** The script computes REPO as two folders above its own folder and reads and writes beside
itself. It therefore cannot run from `F/work/` (three folders deep) without a change. It is run from F itself (two
folders deep, so REPO resolves to the repository root): byte-identical copies (sha256 checked against the pin) of
`rgk1_one1.py`, `rgk1_layout_eval.py`, `rgk1_layout.npz`, `rgk1_layout.json` and the checkpoint `rgk1_one1_partial.json`
are placed in F; the command is
`cd closure_2026_12_05/GTL5_remaining_lean_gaps && caffeinate -i nice -n 17 python3 rgk1_one1.py > work/rgk1_one1_run.log 2>&1`.
Its outputs (`rgk1_one1.json`, `rgk1_one1.out`, the updated checkpoint) land in F; nothing is written elsewhere (the
SRH1 / ONE1 / FRZ1 prefixes it executes write nothing before their markers; checked by reading them). Gate: memory
free >= 20 % before starting. Stop rule: if it passes 2 CPU-hours it is sent SIGTERM (it checkpoints) and the item reads
BLOCKED with the cost so far.

**Checks before the alt line counts.** (i) The canonical lines the resumed run prints equal RGK1's committed
`rgk1_one1.out` canonical lines character for character. (ii) Alt's KA-O1 and KA-O2 (known answers against ONE1's and
XJ1's stored rows) pass as printed; if either fails, alt reads NO VERDICT by RGK1's section 6 anyway, and the lane says so.

**The alt line.** RGK1 FROZEN_CRITERIA section 6: any failing known answer (KA-N included, frozen line 1e-3 |direct| +
1e-4 max |direct|) gives NO VERDICT. The certificate: the printed count of KA-N configurations outside the line > 0 ->
NO VERDICT (alt); if the count is 0 and every known answer passes, the label is the printed gate status, certified
from the printed z values against ONE1's frozen gate lines as RGK1 applies them. Then NO VERDICT -> NO POWER -> NOT
DECIDED is the owner's placement (FORM_B_SIX_RULES.md:206) and TABLE.md's map, a stated hypothesis, as in GTL4. Twin:
the count set to 0 with NO VERDICT claimed (or the status reversed). The A1 post hoc reading stays post hoc and sets no
word.

## 4. Item 3: G10c, the HUD sub-claim

HIW1 (`closure_2026_11_19/HIW1_udg_hi_width_red_team/`) froze three words (FROZEN_CRITERIA.md:56-59): LOW EXPLAINED BY
CONVERSION iff on the central chain the 95 % upper end is >= -0.10 for H AND for F; LOW STANDS iff at the most favourable
corner the upper end is < -0.10 for H AND for F; NO VERDICT otherwise. HIW1's criteria make canonical the word and alt
reported (:13); `hiw1.out` prints both footings' central and corner intervals and both words.

Certificates, per footing: the word function on the four printed upper ends gives NO VERDICT (neither clause holds),
with a twin per footing (one end moved across -0.10 so a clause holds). Also stated: TABLE.md's "-0.65" is the
canonical central HUD median -0.647 (hiw1.out, CDT1) to two decimals, and the alt counterpart in the record is -0.686
(hiw1.out) / -0.68 (CDT1 RESULT). What is NOT certified, and why, is written in the index: no frozen line maps the HUD
medians to FAIL, so G10c's FAILS rests on AGC 114905 and Malin 1 (GTL4). FRAGILE is not certified (single-element
variants are printed for canonical only, and the variant rule's arithmetic is in code, not in the criteria).

## 5. Item 4: the index

`GTL5_INDEX.md`, a checked Markdown ledger (a Lean file importing the earlier lanes' loose files is not possible
without touching the Lean project). One line per row per footing: the 32 rows and sub-rows of TABLE.md (G0, G0a, G0b,
G1-G7, G8, G8a, G8b, G8c, G9, G10, G10a-G10d, G11, G11a-G11c, G12, G13, G13a-G13d, G14, G15) and the four rows outside
it (R25, R21, R36, RKZ): 36 per footing. Columns: frozen-table word; word by decision (G8 / G8b / G8c only, with
criterion A's FAILS beside, chosen after grading); theorem(s) as `file:name`; twin(s) as `file:name`; status; why.

**Statuses** (weakest first): NOT CERTIFIED (say why) < WAITS ON AN OWNER LINE (name it: GTL3's P7, P14a / P14b, P5r;
GTL4's P1, P2; whether H2N5's discretised G8b certificate counts) < CITED < CERTIFIED UNDER STATED HYPOTHESES <
CERTIFIED. A row carries the status of the earlier lane that certified it, unless this lane changes it with a reason.
A gate's own line carries the weaker of its aggregation theorem and the sub-rows its word rests on: for FAILS, the best
certified failing sub-row; for PASSES and NOT DECIDED, every sub-row it needs. A sub-claim that waits (for example G5's
mass ratio, P5r) is named on its row without lowering a row whose word does not rest on it; the line says which.

**The check** (`gtl5_index_check.py`, output `gtl5_index_check.out`): (1) every `file:name` theorem exists as a
`theorem` / `lemma` declaration in that file; (2) every named twin exists in its twin file; (3) every named certificate
file compiles today with exit 0, no `sorry`, standard axioms where `#print axioms` is present; every twin file exits
non-zero with an error inside each named twin's declaration; (4) the index's frozen-table words equal TABLE.md's word
column at the pin, and the decision words equal the G8 package; (5) every row and footing appears exactly once; (6) the
counts by status per footing are printed. A planted-error copy of the index (a wrong theorem name, a wrong word, a
missing row) must fail the check (`gtl5_index_check_MUTATE.out`).

## 6. What counts as a certificate (as GTL4)

1. Every number in a theorem is an exact rational in Q, tagged in the Lean source `/- fact <id> -/`; the fact file
   (`gtl5_facts.json`, from `gtl5_sources.py`) holds path:line, a verbatim excerpt of at most 20 words containing the
   value, and the file's sha256 at the pin. Structural constants of a quoted line (0, 2, -0.10 written as a line fact)
   are listed if untagged.
2. Each certificate has a twin in `GTL5_MUTATE.lean` (`TWIN_<name>`) that must fail inside its own declaration.
3. `GTL5.lean` compiles with exit 0, no `sorry`, no new axiom; `#print axioms` shows at most propext,
   Classical.choice, Quot.sound. Compile outputs start with the sha256 of the file compiled.
4. `gtl5_audit.py` re-reads every fact at the pin (and the run's own outputs in F for item 2, by sha256), checks every
   tagged literal, every twin's planted change, and is itself run on a planted-error copy that must fail.

## 7. Words of this lane (per leftover, per footing)

CERTIFIED / CERTIFIED UNDER STATED HYPOTHESES / BLOCKED (with the exact command and cost) / NOT CERTIFIED (the missing
number named). MISMATCH: a quoted word that its quoted numbers do not give under its quoted line; reported first in
RESULT.md, nothing changed.

## 8. Mechanics and limits

- Lean: `cd fable_independent_2026/lean_2026 && lake env lean ../../<file>.lean`; never edit the project, no `lake
  update`, `lake clean` or new build targets. One Lean process at a time, `caffeinate -i nice -n 17`, after
  `memory_pressure | tail -1` reads >= 20 % free.
- Writes only inside this folder. No network, no fetch. Commits with explicit paths; no push.
- Changes after this commit go in an append-only `DEPARTURES.md`, each committed alone before it is used.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
