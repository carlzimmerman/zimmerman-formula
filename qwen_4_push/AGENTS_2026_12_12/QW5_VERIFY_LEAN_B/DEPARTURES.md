# QW5_VERIFY_LEAN_B — departures (D1..D12)

Every departure is procedural; none moves a threshold, a claim or a lane number. Information
only; adopts nothing; changes no gate word.

**D1 — Lane copies staged outside the repository; one line of each copy's build script is
changed.** The committed build scripts derive the repository root from their own location
(`LANE/../../..`) and write their `.out` captures into `LANE/`, which would overwrite
committed lane files if run in place. Each lane folder was therefore copied byte-identically
to a scratch tree outside the repository, and in the COPY only the single line
`REPO = os.path.abspath(os.path.join(LANE, '..', '..', '..'))` becomes
`REPO = os.environ['QW5B_REPO']`. sha256 of the committed script, of the untouched copy and
of the patched copy, plus the single changed line, are recorded in
`<scratch>/manifest.json` by `V5_stage.py`; every lane's copy showed `copy mismatches 0` for
all non-`_scratch` files. No build logic, threshold, flag or audit step was changed. The
committed lane scripts and every lane file are untouched (`git status` clean for the lane
folders after the run).

**D2 — Bridge scope added by the owner mid-run.** The eight lanes had already been built
when the owner extended the scope to `astra_63_push/Bridge.lean` (commit `a1c1173e52`). The
three criteria (three declarations on standard axioms; both sed twins failing on content;
`bridge_examples.py` exact for both interfaces and each failing the other's identity at
u = 24/25) are the owner's own words, transcribed into `FROZEN_CRITERIA.md` §10, committed
append-only (`0efb9beff2`) before any Bridge number was written in this folder. The Bridge
build itself was run after the directive and before that commit; the ordering is stated here
rather than presented as criteria-first. No lane result and no threshold depends on it.

**D3 — Wall seconds and peak memory are graded non-substantive.** FROZEN_CRITERIA.md §6,
frozen before any run, classes them as environment-dependent. Every value is reported with
both numbers; no MATCH rests on them. The machine ran concurrent sibling lanes (load well
above idle) during the rerun.

**D4 — Captures sanitized, no number changed.** `V5_collect.py` rewrites the scratch root,
the home directory and the repository root inside the copied captures to `<scratch>`,
`<home>` and repo-relative text at generation time, and the `mktemp -d` object directory of
`check_bridge.sh` to `<tmp>` (the twin file names and line:column positions are kept, e.g.
`<tmp>/Sign.lean:67:4: error: ring failed`). Numbers, exit codes and axiom sets are
byte-identical to the raw captures (raw files remain in the scratch tree). The only
absolute-path-shaped text left in this lane's files is the sanitizer's own generic regex in
`V5_collect.py`, which names no machine, user or repository.

**D5 — Private helper theorems are outside the exported audit.** `QW4_SphAction.lean`
declares seven `private theorem`s (`sq_eq_zero_real`, `neg_sq_ne_zero`, `sq_ne_zero_real`,
`Qwitness_vals`, `w0_hasDerivAt`, `w0_units`, and a parser false positive `of` from a
docstring line). Private names are mangled and are not listed by the namespace walk, so the
coverage check is stated for PUBLIC lane theorems only (all present). The independent
`sorry` scan covers the whole proof text, private helpers included; any `sorryAx` inside a
used helper would propagate to the public theorems that consume it, all of which are
standard.

**D6 — ELV1_CENTER's committed memory line is the pre-fix print.** The lane's own REPORT
QD5 note records that the committed capture printed Darwin `ru_maxrss` bytes with a `1e6`
divisor (`3148.202 GB`). The committed script now prints bytes and the correct GB value; the
rerun therefore prints `3.150 GB` for the same quantity. Measured bytes: 3148201984
(committed) vs the rerun's reading; the difference is environment-dependent and does not
touch a claim.

**D7 — A1_CENTRES peak RSS: two measures, both reported.** The lane script prints its own
`RUSAGE_CHILDREN` reading (5658.2 MiB in the rerun against the claimed 5656.9 MiB, 0.02 %
apart); the outer `/usr/bin/time -l` reports 6,525,353,984 bytes for its largest single
process. Both are environment-dependent; the lane's claimed number reproduces on the lane's
own measure at its printed precision.

**D8 — `--mutate-measure` exits 1 by design.** The MOVING_ACTION covariant script's mutation
mode is a frozen twin: a firing mutation makes it exit 1 and print the failed rows. The audit
reads exit 1 as the REQUIRED outcome (13/16 with B2, B3, B4), not as a build failure; the
un-mutated control exits 0 with 16/16.

**D9 — Bridge `Sign` twin mutates the `(1-|p s|)` sites only.** The literal sed in
`check_bridge.sh` changes the three `(1-|p s|)` occurrences; the three `(1-|p 0|)` occurrences
(the force line) are untouched. The twin still fails on content at `linear_combination`
(`ring failed`), which is the frozen requirement. Recorded as an observation: the mutation is
exactly the one the owner stated (`(1-|p|)` -> `(1+|p|)`), and it is not claimed to flip the
`p 0` sites.

**D10 — CARRIER_BUILD has no Lean module.** The lane folder contains no `.lean` file and no
Lean twin. Its Lean-side content is a citation: `Astra63.all_inner_amplitudes` in
`astra_63_push/Supply.lean` (pin 74fbabafbb) and `FDP1A2.lean`, which lives at
`closure_2026_12_10/FDP1_field_depletion_cost/A2/FDP1A2.lean` (pin 3d321cf948), not in
`astra_63_push/`. The audit records NOT APPLICABLE for the Lean build and verifies both
citations exist as named; it does not re-derive the lane's numeric K-checks (that is the
numeric verification lane's scope).

**D11 — No lane or record file edited; no history rewritten.** The only repository writes are
this lane's own folder; all builds ran in a scratch tree outside the repository with the
record Lake project's `.lake/build` folder off `LEAN_PATH`. `astra_63_push/Fold.lean` and
`astra_63_push/gravity/` are untracked sibling files; they were not touched.

**D12 — One audit-tool bug found and fixed before any result was written.** The first draft
of `V5_audit.py` parsed the S12D module line without its extra `warnings <n>` field and
counted the 44-line namespace audit against the lane's 25 module `#print axioms` lines; it
also mis-read a docstring sentence ("theorem of this lane; ...") as a declaration. The parser
was fixed (optional `warnings`/wall fields, comment-block skipping, module vs namespace
axiom-line claims separated) and the audit re-run from the captures: all seven lanes MATCH.
No capture, lane or claim was changed by the fix.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.
