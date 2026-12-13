# QW6_MASTER_CERT — DEPARTURES (append-only; corrections and statement-time decisions)

Lane `qwen_4_push/AGENTS_2026_12_12/QW6_MASTER_CERT`, qwen_4_push wave 2026-12-12.
`FROZEN_CRITERIA.md` committed alone first (`8cf811aa84`) and not edited after the run.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.

---

**D1 — the frozen file's termination line (formatting only).** `FROZEN_CRITERIA.md` was committed
alone with its closing termination sentence line-wrapped at "adopts / nothing". The exact
single-line string required by the wave is now appended verbatim as the file's last line. No
criterion, threshold, statement or register was changed; this is a formatting addendum only, made
before any capture of this lane was committed, and it is recorded here rather than hidden. The
exact string is also printed in every capture, `REPORT.md`, `SOURCES.md`, this file and every twin.

**D2 — conjunct count is 25, not the 24 frozen, by the criteria's own allowance.** Criteria §2
allowed "plus `Astra63.Unheld.snapshot` only if its printed statement is self-contained (decided at
statement time)". The printed statement is self-contained (see `qw6mc_statements.out`), so C18 is
the Unheld snapshot. Nothing was dropped; one conjunct was added. The numbering after C17 shifts by
one: the criteria's C18–C24 are this lane's **C19–C25**, and C18 is the new member. The mapping is
printed in `REPORT.md` §2 and in the results JSON.

**D3 — the two named premises N2 and N3 are restated here, not imported.** QW5_J_FORM (symmetriser)
and QW5_CARRIER_STATIONARY (stationary member) are **not** in the lane's frozen component list, so
their vocabulary is restated in `MasterGravityCert.lean` as `SymmetriserExists` and
`StationaryMember`, with the source theorems cited in `SOURCES.md` §3. They are premises of the
master theorem, never theorems of this lane. If a later lane imports those two modules, the
premises can be replaced by their theorems without touching any conjunct.

**D4 — oleans assembled from the lanes' own outside-repo builds.** Following the lane-20 rule
("a single `LEAN_PATH` assembling their oleans from the lane builds; an absent olean is rebuilt
first"), modules whose olean exists in a named lane-build folder and is not older than its source
are **copied**; all others are **compiled from source in this run**. Provenance is printed per
module in `qw6mc_build.out`. `MasterGravityCert.lean` itself is compiled from source. No olean is
used without its source in the closure and its SHA-256 in `qw6mc_anchors.out`.

**D5 — two lane-20 neighbours are not composed.** `QW6_LEAN_LAGRANGE` is not used: its own build
capture ends `QW6_LEAN_LAGRANGE BUILD FAILED` (`qwen_4_push/AGENTS_2026_12_12/QW6_LEAN_LAGRANGE/qw6lag_build.out`).
`QW6_S2B_R3` is not used: it has no build or axiom capture in its folder. Neither is in this lane's
frozen component list. They are named here so the exclusion is not silent.

**D6 — `QW6_PHANTOM_HEALTH` is available and is not composed.** Its own build is OK (`qw6build`
17 theorems, non-standard 0), and lane 20's prose names it, but the lane's frozen component list
(the task's list) does not include it. It is left out; adding it later is one conjunct plus one
axiom line and changes no other member. Recorded, not silently dropped.

**D7 — four premises are printed but consumed by no conjunct.** `share` and `hshare` (no frozen
component reads the mass share), `hSymmetriser` and `hStationary` (no component theorem in the
frozen list consumes them). They are hypotheses of the conditional certificate, not lemmas; the
master theorem is weaker in those slots, not stronger. `REPORT.md` §1 prints the consumption table.

**D8 — twin T4 uses `example`, not `theorem`.** `QW5ShortTime.MethodOfLines` is a `Type`
(a structure with data fields), not a `Prop`, so a `theorem` cannot conclude it. The twin and its
control use `example`, which tests the same content (an arbitrary-data bundle cannot be obtained
from one fixed-data bundle).

**D9 — the closure label.** `qw6mc_build.out` counts 149 modules as "record/component": the
fourteen component lanes live outside this lane folder, so the script's lane-local count is 0 (the
only lane-local module is `MasterGravityCert.lean`, compiled separately and not counted in the
closure). No module is omitted.

**D10 — first build attempt failed on the lane's own parser, not on Lean.** The first run of
`build_qw6mc.py` reached `MasterGravityCert exit 0` and the 26-line axiom audit, then stopped at
the hypothesis-capture reader, which looked for the six premise names in the first `#check` line
only (the printed signature wraps over three lines). The reader was corrected to read the whole
binder block; no Lean file, statement, number or capture of that failed run was committed. The run
of record is the one whose captures are in this folder.

**D11 — no absolute repo path in any committed output.** All captures are sanitised
(`REPO/` stripped, `<out>` and `<home>` substituted), verified by scanning the committed `.out`
files and the JSON.

**D13 — an independent full-from-source build was added after the run of record.** The lane's
run of record assembles 146 oleans from the components' own outside-repo builds (D4). To close the
gap between that and criteria §3's "from source" wording, the same closure was rebuilt with every
one of its 151 modules compiled from its own source (1525.8 s, all exit 0), and
`MasterGravityCert.lean` was compiled against it (exit 0, 21.9 s) with the master theorem at
exactly `[propext, Classical.choice, Quot.sound]`. The capture is `qw6mc_fullsource.out`; no number,
statement or word of the run of record changed.

**D12 — the rule for a future share-reading component.** If a component that reads the mass share
is ever added to the frozen list, it must be added as a conjunct and `share`/`hshare` will then be
consumed; until then D7 stands.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
