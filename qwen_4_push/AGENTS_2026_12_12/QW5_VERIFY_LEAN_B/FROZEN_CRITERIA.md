# QW5_VERIFY_LEAN_B — frozen verification protocol

Lane: independent rebuild + audit of the Lean lanes `QW4_S12D_HELD`, `QW4_ELV1_CENTER`,
`QW4_B7_NOVIKRUSAL`, `QW4_GAMMA_LIMIT`, `QW4_HEALTH_CONST`, `QW4_CARRIER_BUILD`,
`QW4_MOVING_ACTION`, `QW4_A1_CENTRES` (all under `qwen_4_push/AGENTS_2026_12_11/`).

This file is the frozen criteria. It was committed ALONE, before any copy, build, audit
line, number or `.out` capture for this lane existed. Nothing in it may be loosened after a
run; a finding that the criteria were wrong is a DEPARTURES entry, never a threshold move.

Information only. This lane re-runs and audits; it never "fixes" a lane, never edits a lane
file, and never writes a gate word. A DIFF is a finding, not a repair order.

## 1. What is verified

For each Lean lane above, against a FRESH execution:

1. the lane's own committed build script exits 0 and prints the lane's `BUILD OK` line;
2. every `#print axioms` line and every namespace axiom-walk line is exactly
   `[propext, Classical.choice, Quot.sound]` (or the empty set / strict subset of it);
   non-standard axioms 0; no `sorryAx` anywhere in the build output;
3. zero `sorry` / `admit` / `axiom` / `native_decide` / `unsafe` / `implemented_by` in lane
   proof code (lane's own source scan, re-run) AND an independent grep of the compiled
   source files for a `sorry` outside comments;
4. the declaration count (the namespace audit's theorem count, and the module's `#print
   axioms` line count where the lane claims one) matches the lane's REPORT/results claim;
5. twins FAIL on content (non-zero exit, the error located inside the twin file, not an
   import/object-file error) and controls COMPILE (exit 0, no error), as claimed;
6. SHA-256 anchors of the record sources the lane read are unchanged before = after;
7. `QW4_CARRIER_BUILD`: no Lean module exists in that lane (it claims none); the audit
   records the file inventory and checks the lane's Lean-side citations
   (`astra_63_push/Supply.lean`'s `Astra63.all_inner_amplitudes`, `FDP1A2.lean`) exist as
   named, and that the lane makes no Lean build claim it cannot carry;
8. `QW4_MOVING_ACTION` additionally: the `--mutate-measure` frozen script twin reports
   13/16 checks with exactly B2, B3, B4 broken, and the un-mutated control reports 16/16.

## 2. Build environment (fixed before the run)

- Lean `4.34.0-rc2` (`leanprover/lean4:v4.34.0-rc2`), Mathlib revision
  `85e3a25e006c35636f0e53b0e9296caca2685bc0` (both read from the record Lake project's
  `lean-toolchain` / `lake-manifest.json`, not assumed).
- The record Lake project is `fable_independent_2026/lean_2026` (repo-relative).
  `LEAN_PATH = <out>:<Mathlib and its dependencies only>`; every path component under the
  record project's `.lake/build/lib/lean` is REMOVED, so no record-built olean can satisfy
  an import. Record modules that a lane imports are compiled from source into `<out>`
  (the lane build scripts do this themselves, in import-closure order).
- `<out>` is an empty folder OUTSIDE the repository, created for this lane.
- One Lean process at a time; `LEAN_NUM_THREADS=1`; `nice -n 10`.

## 3. Staging (never run scripts inside the committed lane folders)

Each lane folder is COPIED to a scratch area outside the repository. The copy's build
script differs from the committed file in EXACTLY one line —
`REPO = os.path.abspath(os.path.join(LANE, '..', '..', '..'))` becomes
`REPO = os.environ['QW5B_REPO']` (the repo root supplied by environment so the copy, which
sits outside the repo, still resolves record sources and the Lake project). Nothing else is
edited; the sha256 of the committed and of the patched copy are both recorded. All build
outputs the scripts write into `LANE/` land in the scratch copy, never in the repo.

## 4. Per-lane commands (frozen)

Run from the scratch copy of the lane folder, `<out>` empty and outside the repo:

| lane | command | lane's own capture files |
|---|---|---|
| QW4_S12D_HELD | `python3 build_s12d.py <out>` | s12d_build/axioms/twins/anchors.out |
| QW4_ELV1_CENTER | `python3 build_qw4ec.py <out>` | qw4ec_build/axioms/twins/anchors.out |
| QW4_B7_NOVIKRUSAL | `python3 build_qw4b7.py <out>` | qw4b7_build/axioms/twins/anchors.out |
| QW4_GAMMA_LIMIT | `python3 build_qw4gl.py <out>` | qw4gl_build/axioms/twins/anchors.out |
| QW4_HEALTH_CONST | `python3 build_qw4hc.py <out>` | qw4hc_build/axioms/twins/anchors.out |
| QW4_CARRIER_BUILD | (no Lean build — file inventory + citation audit) | none |
| QW4_MOVING_ACTION | `python3 build_qw4.py <out>` then `python3 qw4_covariant_lift.py` and `python3 qw4_covariant_lift.py --mutate-measure` | qw4_build/axioms/twins/anchors.out, qw4_covariant_control.out, qw4_covariant_mutate_measure.out |
| QW4_A1_CENTRES | `python3 build_qw4a1.py <out>` | qw4a1_build/axioms/twins/anchors.out |

A build that exceeds ~900 s wall is reported as a TIMEOUT finding for that lane (not
silently skipped). Builds run strictly sequentially; free memory is checked before each.

## 5. Frozen claim targets (what "MATCH" is measured against)

Read from each lane's REPORT.md and results JSON BEFORE any run; these are the numbers the
rerun is diffed against, at the lane's own printed precision.

- QW4_S12D_HELD: S12dCov exit 0, 0 errors, 0 sorry-warnings, 0 warnings; 25 `#print axioms`
  lines all standard; `AUDIT QW4S12D: theorems 44, non-standard 0`; source scan 0;
  twins TW1–TW4 4/4 fail; controls C1–C4 4/4 compile; 11 record anchors unchanged;
  `QW4_S12D_HELD BUILD OK`; peak 2.34 GB (environment-dependent).
- QW4_ELV1_CENTER: 19 record modules + 3 lane modules from source, all exit 0;
  `AUDIT QW4EC: theorems 44, non-standard 0`; source scan 0; twins 4/4; controls 4/4;
  19 record anchors unchanged; `QW4EC BUILD OK`; peak 3148201984 bytes.
- QW4_B7_NOVIKRUSAL: 2 record + 1 lane module exit 0; `AUDIT QW4B7: theorems 35,
  non-standard 0`; source scan 0; twins 3/3; controls 3/3; 2 record anchors unchanged;
  `QW4_B7_NOVIKRUSAL BUILD OK`; peak 6074.2 MiB.
- QW4_GAMMA_LIMIT: 4 record + 1 lane module exit 0; `AUDIT QW4.GL: theorems 29,
  non-standard 0`; source scan 0; twins 3/3; controls 3/3; 4 record anchors unchanged;
  `QW4_GAMMA_LIMIT BUILD OK`; peak 2982.9 MiB.
- QW4_HEALTH_CONST: 14 record + 1 lane module exit 0; `AUDIT QW4HC: theorems 16,
  non-standard 0` (13 named theorems + 3); frozen path checks 10/10 PASS; source scan 0;
  twins 3/3; controls 3/3; 14 record anchors unchanged; `QW4_HEALTH_CONST BUILD OK`;
  peak 3400056832 bytes (3242.5 MB).
- QW4_CARRIER_BUILD: zero `.lean` files, zero twin/control Lean files, no Lean build claim
  beyond the cited `Supply.lean` / `FDP1A2.lean` certificates.
- QW4_MOVING_ACTION: 2 record + 4 lane modules exit 0; `AUDIT QW4: theorems 52`,
  `AUDIT QW4Witness: theorems 67`, `AUDIT Astra63.Unheld: theorems 5`,
  `AUDIT Astra63.Moving: theorems 12`, non-standard 0 each; source scan 0; twins 3/3;
  controls 3/3; 2 record anchors unchanged; `QW4 BUILD OK`; peak 3513745408 bytes;
  covariant control 16/16; `--mutate-measure` 13/16 with B2, B3, B4 the broken rows.
- QW4_A1_CENTRES: 2 record + 1 lane module exit 0; statement comparison 8/8 IDENTICAL to
  `QW4A1_STATEMENTS_FROZEN.txt`; `AUDIT QW4A1: theorems 16, non-standard 0`; source scan 0;
  twins 3/3; controls 3/3; 2 record anchors unchanged; `QW4A1 BUILD OK`; peak 5656.9 MiB.

## 6. Comparison rule (frozen before the run)

A lane is **MATCH** only if every substantive field reproduces:

- exit codes of every module, error counts, `sorry`-warning counts;
- each `depends on axioms` sets, exactly as printed, and the audit summary counts;
- theorem/declaration counts, twin/control outcome labels (and the twin failure being an
  error in the twin file), anchor counts and unchanged status;
- the lane's terminal `... BUILD OK` line, exit status of its script.

**Non-substantive fields** (cannot be demanded at the lane's precision because they are
machine/load dependent): wall seconds, absolute paths, dates, and peak resident memory. For
these the rule is: reproduced-vs-different is REPORTED, with both values, but a memory or
wall difference alone does not turn MATCH into DIFF. Every other difference is a DIFF.

A number matches iff it reproduces at the lane's printed precision (e.g. `theorems 44` must
be 44; a byte count must be equal to the byte count, not to a re-scaled GB figure). Results
JSON: a claim is matched iff the rerun's corresponding value is deeper-equal apart from
timestamps and paths.

The `#print axioms` claim "25 lines" is also checked against an independent count of
`theorem`/`lemma` declarations in the lane's source, and every source theorem name is
checked to appear in the namespace audit's output (coverage check, not a new threshold).

## 7. Failure rules (any one is a DIFF finding, printed prominently)

- build script non-zero exit, or missing `... BUILD OK`;
- any axiom outside `{propext, Classical.choice, Quot.sound}`, any `sorryAx`, any
  theorem in the audit marked NON-STANDARD;
- any `sorry`/`admit`/`axiom`/`native_decide`/`unsafe`/`implemented_by` in lane proof code;
- declaration count different from the claim, or a claimed theorem missing from the audit;
- a twin that compiles, or fails only on an import/object-file error;
- a control that does not compile;
- an anchor SHA-256 changed before = after;
- the imported record-source closure different from the claimed one (a module silently
  dropped or added), or the record Lake `.lake/build` folder on `LEAN_PATH`;
- a build wall time > ~900 s (TIMEOUT finding).

## 8. Words used in this lane

Per lane row: **MATCH** / **DIFF** (with the exact values) / **NOT APPLICABLE** (no Lean
claim exists, e.g. `QW4_CARRIER_BUILD`) / **TIMEOUT**. The lane summary is
`QW5_VERIFY_LEAN_B: N/8 lanes MATCH` with mismatches named. This lane adopts nothing and
changes no gate word; a MATCH certifies that the lane's Lean build reproduces, not that any
physical claim is true.

## 9. Deliverables

`FROZEN_CRITERIA.md` (this file, alone first), `VERIFY_REPORT.md` (table lane | claim |
audited | MATCH/DIFF, discrepancy section first), `verify_results.json`, the rerun `.out`
captures, `V5_rerun.sh` (the exact rerun script), `DEPARTURES.md`, `SOURCES.md`.

## 10. Addendum — Bridge scope, added by the owner mid-run (before its results were written)

The owner extended this lane's audit scope after the eight lanes above had been built and
before any Bridge result text existed in this folder. Read-only record files, audited only,
never edited:

- `astra_63_push/Bridge.lean` (commit `a1c1173e52`), `astra_63_push/check_bridge.sh`,
  `astra_63_push/bridge_examples.py`. The implication audited is
  H1–H6 -> `Astra63.Unheld.snapshot` -> `99/100 <= f`.

Frozen criteria (the owner's words, transcribed before the build):

1. Rebuild with `astra_63_push/check_bridge.sh` — fresh isolated object directory, warnings
   as errors (`-DwarningAsError=true`); `Unheld.lean` is compiled from source into that
   object directory first, `Bridge.lean` second.
2. `#print axioms` on its three declarations (`fromRadial`, `frozen`, `spherical`) exactly
   `[propext, Classical.choice, Quot.sound]`.
3. Both twins (`Sign`: `(1-|p|)` -> `(1+|p|)`; `Planar`: dropped `2*deriv C/(1-s)`) FAIL on
   content — non-zero exit, error inside the generated twin file, not an import error.
4. `astra_63_push/bridge_examples.py` passes its own checks for both interfaces, and each
   interface fails the other's interior identity at u = 24/25.
5. Supplementary (this lane's own strictness, no new threshold): a second rebuild with the
   record Lake project's `.lake/build` folder OFF `LEAN_PATH`, so `Unheld.olean` can only
   come from the fresh compile; a `sorry`/`admit`/`axiom`/`unsafe` scan of `Bridge.lean` and
   `Unheld.lean`; and an exact-rational recomputation of the two cross-interface residuals
   at u = 24/25 (they must be NON-ZERO).

Comparison and failure rules are §6 and §7 unchanged: any non-standard axiom, any twin that
passes, any missing example check, any `sorry`, any changed statement, or a compile failure
is a DIFF finding. The words are §8 unchanged.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.
