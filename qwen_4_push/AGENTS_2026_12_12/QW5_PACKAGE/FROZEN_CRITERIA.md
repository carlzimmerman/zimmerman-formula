# QW5_PACKAGE · FROZEN_CRITERIA

Lane `qwen_4_push/AGENTS_2026_12_12/QW5_PACKAGE`, qwen_4_push wave 2026-12-12.
Committed ALONE, before any script, number, result JSON, capture or build output exists in this
folder. A later change is a dated line in `DEPARTURES.md`, never an edit of a frozen line.

**This lane changes no gate word, adopts nothing, derives no new physics.** It assembles the
decision dossier: the adoptable item list, the tally under every combination of those items, the
maximal reachable tally, the owner-decision list, and the residual proved-impossible set. It reads
the record and the committed wave-5 lanes; it writes only this folder.

## 0 · kappa, footings, words

- kappa = 1/2 is FITTED. The share 5.41 and L* are FITTED. Rule 6 is ADOPTED, not derived.
  P14 and P16 are postulates pending screen selection.
- Footings are NEVER pooled: canonical `a0 = 9.3603e-11 m/s^2`, alt `a0 = 1.1312e-10 m/s^2`.
  Every numeric cell is per footing; a quantity that is footing-independent says so where it is
  used, and the population accounting `F`, `S`, `A` is the record's footing-independent number.
- Lane words, exactly: PROVED (scope) / PROVED MODULO <named step> / OPEN (step) / REFUTED /
  NOT EVALUATED / STATEMENT FALSE. Gate words are the record's: PASSES / FAILS / NOT DECIDED /
  NO-GO (PROVEN) / RETIRED. This lane copies them; it never issues or moves one.
- The dossier's own vocabulary is fixed in §6: CLAIMED / ADMISSIBLE / WITNESSED maxima,
  IMPOSSIBLE (scope), OWNER DECISION, ABSENT.

## 1 · The frozen question

Given the record's seventeen gate rows and the wave-5 lanes' committed findings, enumerate every
subset of the named adoptable items, compute the seventeen-row tally each subset produces under the
record's own word rules, and answer exactly four things:

1. the ADOPTABLE ITEM LIST: every named item that could move a gate, with its exact cost
   (postulates, pass-conflicts, data requirements, falsifier);
2. the tally under every COMBINATION of those items, with the constraint that no combination may
   violate a pass it does not explicitly replace;
3. the MAXIMAL tally reachable, and the rows that are PROVED-IMPOSSIBLE regardless;
4. the OWNER DECISION LIST, ranked lexicographically by tally, then postulates, then conflicts,
   and the honest sentence.

No new physics is computed. Every number is either read from a committed record/lane file named
inline, or is arithmetic on those numbers performed by this lane's committed script.

## 2 · The rows: inventory and the tally convention

### 2.1 Inventory (frozen, copied from `QW5_GATE_PATHS` FROZEN_CRITERIA §2)

26 leaf rows, verbatim:
G0a, G0b, G1, G2, G3, G4, G5, G6, G7, G8, G9, G10a, G10b, G10c, G10d, G11a, G11b, G11c, G12,
G13a, G13b, G13c, G13d, G14, G15, G16; plus the 4 parents G0, G10, G11, G13.

The seventeen-row tally counts, in this order:
**G0, G1, G2, G3, G4, G5, G6, G7, G8, G9, G10, G11, G12, G13, G14, G15, G16**,
where each parent is REPRESENTED by its carried sub-row: G0 reads through G0b, G10 through G10c,
G11 through G11a, G13 through G13a. This is the record's own convention: the FRZ1 closure sheet's
seventeen rows are G0b, G1-G9, G10c, G11a, G12, G13a, G14, G15, G16, and its tally is
10 PASSES / 5 FAILS / 2 NOT DECIDED with the five fails G0b, G2, G10c, G11a, G13a
(`closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md` §2). The adopted tally reads the same
seventeen with G0b counted as a scoped no-go: 10 / 4 / 2 / 1
(`astra_63_push/README.md` line 9; `astra_63_push/WAVE4_CLOSE.md` §Decision).

### 2.2 Baseline words (frozen; the record's, per footing identical)

| row | baseline word | row | baseline word |
|---|---|---|---|
| G0 (G0b) | NO-GO (PROVEN) | G9 | PASSES |
| G1 | PASSES | G10 (G10c) | FAILS |
| G2 | FAILS | G11 (G11a) | FAILS |
| G3 | PASSES | G12 | PASSES |
| G4 | PASSES | G13 (G13a) | FAILS |
| G5 | PASSES | G14 | PASSES |
| G6 | PASSES | G15 | NOT DECIDED |
| G7 | PASSES | G16 | NOT DECIDED |
| G8 | PASSES | | |

Baseline tally, recomputed by the script: **10 PASSES / 4 FAILS / 2 NOT DECIDED / 1 NO-GO = 17**.
The literal-frozen reading (G0b as a fifth fail) is **10 / 5 / 2 = 17**; both are printed, never
pooled. The adopted reading (G0 as scoped no-go) is the primary.

### 2.3 The pass set and the regression surface

- The ten baseline passes are G1, G3, G4, G5, G6, G7, G8, G9, G12, G14.
- The thirteen regression rows are those ten plus the three sub-row passes G0a, G10a, G11c.
- A row counts as MOVED only if the item delivers the row's `requirement` column (the record's own
  passing line), not a control, not a post-hoc fit, not a retirement dressed as a pass
  (`QW5_GATE_PATHS` FROZEN_CRITERIA §4). This lane adds nothing softer.

### 2.4 Aggregation convention (A primary; B printed as a sensitivity)

- **Convention A (the record's tally convention, primary).** A parent row's word is the carried
  sub-row's word: G0 = G0b, G10 = G10c, G11 = G11a, G13 = G13a. A parent whose carried sub-row
  PASSES is counted PASSES.
- **Convention B (the record's stated parent rule, sensitivity).** A parent PASSES only if EVERY
  sub-row passes. Then G10, G11 and G13 can never read PASSES while G10b, G10d, G11b and
  G13b-G13d are NOT DECIDED, and the 17-row pass ceiling is lower.
- The two conventions are in tension inside the record (CLOSURE_SHEET §2 states the parent rule;
  its own tally counts G11a and G13a as the failing rows). Both tallies are computed and printed
  for every combination; the headline uses A, and the B headline is printed beside it.

## 3 · The adoptable item list (frozen before any number)

An **item** is one named object or one named decision that a completion could adopt, with exactly
one binary state: IN (adopted) or OUT. An item is admitted to the roster only if (i) a committed
lane or record file names it, (ii) its gate effect is stated by that lane against the record's own
`requirement` column, and (iii) it uses no ruled-out door. Items are scored at the SUB-ROW level
and then aggregated by §2.4.

Frozen status vocabulary for an item's ingredient: DERIVED (a committed lane proves it, cited) /
DERIVED-SLICE (proved on the record's reduced system, slice named) / POSTULATED (named, free
parameters counted, falsifier named) / DATA (a named dataset not on disk) / OWNER-DECISION (a
reading or a retirement the record owner makes; no postulate). A postulate that fixes two
independent quantities counts two.

**Ruled-out doors, frozen by citation** (`QW5_GATE_PATHS` FROZEN_CRITERIA §4, `BRIEF.md` §Doors
closed): aether vector / second scalar / new W / gated cold component / velocity-keyed stiffness /
mean-field Door B / ARGON kappa-modulus / form-B substance (GAS1, ELA1) / class F repair (HCK1 A5) /
form-B-G screen. An item naming one is not adoptable and is not enumerated.

### 3.1 The roster (nine binaries)

| id | item | ingredient status | postulates | credits (sub-rows) | leaf regressions at risk | data / decisions |
|---|---|---|---|---|---|---|
| I1 | TERM: `S_Sigma` + `P_EX` + `P_DON` | POSTULATED x2 + one action term written | 2 | G0b, only with I10 | none certified (six exact zeros; `Delta p` bounded on G8) | energy outlet missing; covariant lift OPEN |
| I2 | G11A_READ: the supply condition read on the W1 table (`S`), not the universal set (`F`) | OWNER-DECISION | 0 | G11a (see §3.3, post-hoc flag) | none | 1 owner decision; measured donor depletion missing |
| I3 | D15_RETIRE: a registered post-DR4 wide-binary sample reads LAW_FIRST_EXCLUDED | DATA + OWNER-DECISION | 0 | G15; G2 leaves as RETIRED | G6 (inherited, form-B-G only) | D15 not on disk |
| I4 | D16_SHAPE: an equation fixing the round cold shape at a disc + D16 | POSTULATED x1 + DATA | 1 | G16 | G12, G10a | D16 not on disk |
| I5 | CLUSTER_U: the cluster U-profile with a dynamical realization at f = 1 | DERIVED-SLICE + POSTULATED x1 | 1 | G13a | 4 key-level cluster keys (not row-level) | none |
| I6 | TWO_LENGTH: a G8-healthy in-band shape at `r_e` with a long length at the G6 floor | POSTULATED x2 | 2 | G2 | G1, G3, G5, G9 (+ G6 by the fitted long length) | the shape does not exist |
| I7 | Q2NEG: a record-supplied central charge profile with `q2 = -0.02` | POSTULATED x1 | 1 | none | none (G10c row conflict printed) | a record `Q_in` below `0.12 x_ta` |
| I8 | SYMMETRISER: a Kreiss symmetriser making J a theorem | POSTULATED x1 or a derivation | 1 | none | none | the boundary form |
| I10 | G0B_READ: the owner re-reads G0b's target from `D_3 >= 1` to the charitable `Q_req = C_law - 5.41 M_b` | OWNER-DECISION | 0 | enables I1's G0b credit | none | 1 owner decision |

### 3.2 The non-adoptable row (not enumerated)

| id | item | status |
|---|---|---|
| I9 | CENTRAL_OUT: a G10c central-mass mechanism outside the positive-cusp carrier class | **ABSENT** — no such mechanism exists in the record; every candidate is a ruled-out door (second scalar, new W, gated cold component, particle species -> G7) or a proved no-go (R5 slip removes lensing mass; the carrier's origin-regular family is empty; `q2 = 1` has no `C^2` solution; `0 < q2 < 1` has negative density; `q2 <= 0` is a hole). It is not a binary: it is a statement in the residual impossible set. |

### 3.3 Scoring rules frozen for I2

I2 is scored twice, and both tallies are printed:

- **I2-strict**: the record's compensated table that clears the six W1 CENTRAL rows is a post-hoc
  fit, so under §2.3 it moves no row (credit 0). I2 still dissolves the K1 supply conflict.
- **I2-generous**: the record's own table (or the fixed-shape solution at `m >= m_min`) is accepted
  as the completion's response, so G11a moves to PASSES (credit 1).

The headline maxima are printed for both, labelled. No other item is scored twice.

## 4 · The tally algebra (frozen)

For a subset `S` of the roster:

1. **credited(S)** = the set of seventeen-row rows an IN item moves to PASSES under §2.3.
2. **broken(S)** = the set of baseline-pass rows an IN item puts at risk with no certification in
   the same subset (a row-level risk that no item in `S` explicitly re-derives). A key-level risk
   is a conflict, not a break.
3. **violations(S)** = broken(S) \ credited(S). A combination is **ADMISSIBLE** iff
   `violations(S)` is empty. This is the frozen form of "no combination may violate a pass it does
   not explicitly replace": a row may leave the pass column only if the same subset explicitly
   replaces it (credits it back), and no item in the roster replaces G1, G3, G5, G9 or G12.
4. **Tally(S)** on the seventeen rows:
   `passes = 10 + |credited| - |broken|`;
   `fails = 4 - |credited ∩ {G2,G10,G11,G13}| + |broken| + [G2 fails]`; with G2's status resolved
   as PASS if credited, RETIRED if I3, FAILS otherwise;
   `not_decided = 2 - |credited ∩ {G15,G16}|`;
   `no_go = 1 - |credited ∩ {G0}|`;
   `retired = [G2 RETIRED]`.
   The script asserts the five cells sum to 17 for every subset, and that the baseline reproduces
   10 / 4 / 2 / 1.
5. **postulates(S)** = sum of the `postulates` column of the IN items.
6. **conflicts(S)** = the number of leaf regressions at risk (row-level and key-level), excluding
   rows already counted in `broken`, plus the inherited G6 conflict of I3 when I3 is IN.
7. **decisions(S)** and **data(S)** = counts of the OWNER-DECISION and DATA entries of the IN items.

## 5 · The combinatorics, frozen

- The roster is the nine binaries of §3.1: I1, I2, I3, I4, I5, I6, I7, I8, I10.
- **Every** subset is enumerated: 2^9 = 512 combinations. No subset is pruned before the tally;
  inadmissible subsets are computed and flagged, not dropped.
- For every subset the JSON carries: the id string, the sorted in/out list, the five tally cells,
  the credited rows, the broken rows, the violations, the postulates, the conflicts, the decisions,
  the data count, the admissible flag, and the rank key.
- The full 512-row table is written to the results JSON and a flat CSV; the REPORT prints every
  distinct tally cell and the Pareto frontier, not 512 lines of prose.

## 6 · The maxima and the words, frozen

- **CLAIMED maximum**: the highest `passes` over all 512 subsets, with its subset named.
- **ADMISSIBLE maximum**: the highest `passes` over the admissible subsets (§4.3).
- **WITNESSED maximum**: the highest `passes` over subsets all of whose credited rows are delivered
  by an object that exists and is constructed on record (post-hoc fits and unconstructed
  postulates excluded). Under §3.3 the record's table counts as a fit, so I2 contributes 0 here.
- **IMPOSSIBLE (scope)**: a row whose `requirement` column is unreachable by every subset, for a
  named structural reason with a number. The scope is printed with every entry.
- **OWNER DECISION**: a choice only the record owner can make (a reading, a retirement, a target
  re-read). It is never a postulate and never a pass by itself.
- Ranking of packages, frozen, lexicographic: (1) `passes` descending; (2) `postulates` ascending;
  (3) `conflicts` ascending; (4) number of decisions ascending; (5) id string ascending. No
  weighting, no composite score. One package per distinct tally at the frontier is printed.

## 7 · Controls, twins, failure rules

The checker `package_check.py` reads `package.json`, every file in `twins/` and every file in
`twins/controls/`. It must exit 0 on `package.json` and on every control, and non-zero on every
twin. Frozen firing rules, each twin mutating exactly one field:

- T1 a baseline word differs from the record's frozen word, or the baseline tally is not
  10 / 4 / 2 / 1;
- T2 an item is marked DERIVED/DERIVED-SLICE with no committed citation, or an item names a
  ruled-out door;
- T3 a combination's tally does not equal the recount of its own credited/broken rows;
- T4 a row pools the two footings into one number where the record's numbers differ;
- T5 a combination marked ADMISSIBLE has a non-empty violation list (a pass violated it does not
  replace);
- T6 a `passes` cell is negative, a cell total differs from 17, or a stored rank differs from the
  recomputed lexicographic rank;
- T7 the stored maximum is not the maximum of the stored 512 rows, or the IMPOSSIBLE set contains a
  row that some stored combination credits.

A twin that passes means the criteria were wrong: it is reported in `DEPARTURES.md` and the checker
is repaired before any word is issued. Controls must compile (checker exit 0) while differing in a
legal way (key order, an extra legal item documented as OUT, a legal note field).

## 8 · Hygiene

- No network; no fabricated number; no number without a rerunnable script in this folder or a cited
  record file named inline with its commit pin.
- No absolute repo paths in any committed file; every path repo-relative.
- `_scratch/` is untracked and never committed; `twins/` and `twins/controls/` are committed.
- Pathspec commits only; `git diff --cached --name-status` before every commit; foreign files
  unstaged with `git restore --staged <path>`; `.git/index.lock` polled in a bounded loop, never
  deleted; history never rewritten; no file deleted.
- Every committed `.md`, `.out` and `.json` carries the termination line, verbatim:
  `qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.`

## 9 · What this lane does not do

It does not derive a term, solve a profile, regrade a row, retire a row, choose a reading for the
owner, or adopt anything. It produces the decision dossier: the item list with costs, the
combination table, the maxima, the impossible residual and the ranked owner-decision list. The
parent verifies every number by rerunning the scripts before any synthesis or gate word.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
