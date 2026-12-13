# QW5_GATE_PATHS · FROZEN_CRITERIA

Lane QW5_GATE_PATHS, qwen_4_push wave 2026-12-12. Committed ALONE, before any script, number,
result JSON or build output exists in this folder. A later change is a dated line in `DEPARTURES.md`,
never an edit of a frozen line.

**This lane changes no gate word, adopts nothing, and computes no new physics.** It reads the record
and maps the requirement space: what each gate demands, as a number, and which minimal sets of named
ingredients could deliver it.

## 0 · kappa, footings, words

- kappa = 1/2 is FITTED. The share 5.41 and L* are FITTED. Rule 6 is ADOPTED, not derived.
  P14 and P16 are postulates pending screen selection.
- Footings are NEVER pooled: canonical a0 = 9.3603e-11 m/s^2, alt a0 = 1.1312e-10 m/s^2. Every
  numeric cell is per footing; a row whose two footings differ prints both. A single number is
  allowed only where the record states the quantity is footing-independent, and the row says so.
- Lane words, exactly: PROVED (scope) / PROVED MODULO <named step> / OPEN (step) / REFUTED /
  NOT EVALUATED / STATEMENT FALSE. Gate words are the record's: PASSES / FAILS / NOT DECIDED /
  NO-GO (PROVEN) / RETIRED. This lane copies them; it never issues or moves one.
- The verdict vocabulary is fixed in §5 and nowhere else: SINGLE PATH EXISTS (named) /
  INCOMPATIBILITY (pair, numbers) / OPEN.

## 1 · The question, frozen

For every gate row of the record (G0a-G0b, G1-G9, G10a-d, G11a-c, G12, G13a-d, G14-G16):

1. the observable, the frozen data/rule, the current word on each footing, the measured gap as a
   number, the exact inequality or number a passing framework must deliver, the record file that
   carries the row, and whether the row is retired/scoped;
2. then the candidate framework completions as MINIMAL SETS: each path is a named list of
   ingredients, each ingredient classified DERIVED (cite the lane), POSTULATED (named and
   falsifiable) or RULED-OUT (cite the dead door). No ruled-out door may be re-proposed.

## 2 · The matrix: columns, frozen

| column | definition |
|---|---|
| `id` | the record's gate id, G0a ... G16, verbatim |
| `parent` | G0, G10, G11 or G13 where the row is a sub-row; `-` for a parent-equivalent row |
| `observable` | the quantity the row measures, in one line, no interpretation |
| `frozen_rule` | the record's PASSES line: inequality, band, or clause, quoted from the cited file |
| `word_can`, `word_alt` | the record's word per footing, copied verbatim from FRZ1/FREEZE plus the dated decisions |
| `measured` | the record's deciding number(s), per footing, with the lane that measured them |
| `gap` | `required - measured` in the row's own units, and `ratio = required / measured`, per footing; where the row is a band or a clause the gap is stated as the distance to the nearest line; where no number exists the cell is `NO NUMBER` and the row is NOT-DECIDED-type |
| `requirement` | the exact inequality or number a passing framework must deliver, not a restatement of the observable |
| `record_file` | repo-relative path of the file that carries the row's word and number |
| `status` | `live` / `retired` / `scoped` / `data-only` |

Parent rule (the record's): a parent row PASSES only if every sub-row PASSES; a parent FAILS if any
sub-row FAILS. G0 reads through G0b, G10 through G10c, G11 through G11a, G13 through G13a. The
matrix prints parents for the tally and never re-derives a word from a number.

Row inventory, frozen: 26 leaf rows —
G0a, G0b, G1, G2, G3, G4, G5, G6, G7, G8, G9, G10a, G10b, G10c, G10d, G11a, G11b, G11c, G12,
G13a, G13b, G13c, G13d, G14, G15, G16 — plus the 4 parents G0, G10, G11, G13. Any file that does
not carry exactly these ids is rejected by the checker.

## 3 · Row classes, frozen

- **Framework-movable** (a completion can change the word): G0b, G2, G10c, G11a, G13a, G16.
  Maximum framework coverage of a path is therefore **6** rows.
- **Data-only** (only a named dataset or an instrument repair can change the word): G10b, G10d,
  G11b, G13b, G13c, G13d, G15. A path may count one of these only if the path itself names the
  deciding dataset from PRX1 and the reading rule; otherwise it counts 0.
- **G0a, G10a, G11c** are passes at sub-row level that a path must preserve (regression rows), as
  are the ten parent passes G1, G3, G4, G5, G6, G7, G8, G9, G12, G14. A path that changes any of
  these thirteen from PASSES to anything else has a **conflict** and cannot be ranked above a path
  with no conflict at equal coverage.

## 4 · Path enumeration and scoring, frozen

A **path** is a named minimal set of ingredients plus its gate arithmetic. Each ingredient carries
exactly one status:

- `DERIVED` — a committed lane proves it; the ingredient cites lane + file. `DERIVED-SLICE` is
  allowed for a result proved only on the record's reduced system (static, annulus, prescribed Q)
  and must name the slice.
- `POSTULATED` — named, with its free parameter(s) counted and its falsifier named. One postulate
  per independent free quantity; a postulate that fixes two quantities counts two.
- `RULED-OUT` — never usable in a live path; present only in the dead-door table with its citation.

**Ruled-out doors, frozen by citation** (the record's no-gos; a path that names one is rejected):
aether vector / second scalar / new W / gated cold component / velocity-keyed stiffness /
mean-field Door B / ARGON kappa-modulus / form-B substance (GAS1, ELA1) / class F repair (HCK1 A5) /
form-B-G screen (unstable C5 lift, fails G6).

For each path, frozen fields:

- `gates_moved`: one entry per row, `from` word -> `to` word, with the lane number that moves it.
  A row counts as moved only if the path delivers the `requirement` column, not a control, not a
  post-hoc fit, not a retirement dressed as a pass.
- `passes_at_risk`: the thirteen regression rows (§3) that the path's own ingredients threaten,
  each with the reason and, where the record has one, the number.
- `n_postulates`: the count from the ingredient table.
- `falsifier`: the measurement, inequality or no-go that would kill the path, with the number that
  would fire it.
- `falsifiability`: grade 2 (an existing record number or no-go already fires it), 1 (a named
  measurement or derivation not yet on disk decides it), 0 (no stated kill).

**Ranking, frozen**: lexicographic, in this order —
(1) `gates_moved` count, descending; (2) `n_postulates`, ascending; (3) `passes_at_risk` count,
ascending; (4) `falsifiability`, descending; (5) `id`, ascending. The rank in the JSON must equal
the rank the checker recomputes from these fields. No weighting, no composite score.

## 5 · The verdict, frozen

Exactly one of:

- `SINGLE PATH EXISTS (named)` — one path's ingredients deliver every framework-movable row and the
  path names how the data-only rows are decided; no other path is needed.
- `INCOMPATIBILITY (pair, numbers)` — two constraints cannot both be satisfied; each is stated with
  its own number, its own file, and the factor by which they miss. The incompatibility is scoped to
  the hypotheses under which the numbers were derived, and the scope is printed.
- `OPEN` — neither of the above is established; the missing step is named.

The verdict is one of these three words and nothing softer.

## 6 · Controls, twins, failure rules

Every committed `.json` under this lane is read by `gate_paths_check.py`, which must exit 0 on the
deliverable and on every file in `twins/controls/`, and exit non-zero on every file in `twins/`.

Frozen firing rules (each twin mutates exactly one):

- T1 a gate word differs from the record's frozen word;
- T2 an ingredient marked DERIVED/DERIVED-SLICE has no committed lane citation;
- T3 a live path names a ruled-out door;
- T4 a row pools the two footings into one number where the record's words or numbers differ;
- T5 a `gap` or `ratio` disagrees with `required` and `measured` beyond 1e-6 relative;
- T6 a row has no `record_file`, or a path ingredient has no citation;
- T7 the tally does not equal the count of the row words, or the stored rank differs from the
  recomputed lexicographic rank.

A twin that passes means the criteria were wrong: it is reported in `DEPARTURES.md` and the checker
is repaired before any word is issued. Controls must compile (checker exit 0) while differing in a
legal way (key order, an extra legal path, a legal note field).

## 7 · Hygiene

- No network, no fabricated number. Every number in `REPORT.md` is printed by a committed script in
  this folder or copied from a cited record file with that file named; a copied number keeps its
  lane name and its footing.
- No absolute repo paths in any committed file; every path is repo-relative.
- `_scratch/` is untracked and never committed.
- Pathspec commits only; `git diff --cached --name-status` before every commit; foreign files
  unstaged with `git restore --staged <path>`; `git index.lock` polled in a bounded loop, never
  deleted; history never rewritten; no file deleted.
- Every committed `.md` and `.out` ends with the termination line, verbatim:
  `qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.`

## 8 · What this lane does not do

It does not derive a new action, does not evaluate a gate, does not re-run another lane's solver,
does not regrade a row, does not retire a row, and does not adopt a path. It reads the record,
prints the matrix, names the minimal sets, ranks them by the rule above, and states one verdict
from §5. The next lane that builds a candidate owes its own criteria frozen first.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
