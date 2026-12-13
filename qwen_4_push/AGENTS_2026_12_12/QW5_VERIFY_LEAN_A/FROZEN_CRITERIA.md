# QW5_VERIFY_LEAN_A — frozen verification protocol

Lane: `qwen_4_push/AGENTS_2026_12_12/QW5_VERIFY_LEAN_A/`. Wave 2026-12-12, independent verification
lane (Lean lanes A). Committed ALONE before any build, script, capture or number exists in this folder.

Question frozen here: do the seven lanes below reproduce their published claims on a fresh
from-source build, with the record lake build folder off `LEAN_PATH`, and with every theorem's
axioms inside the standard set? This lane never edits a lane file, adopts nothing, and changes no gate word.

## 1. Lanes, claimed quantities, build entry points

Claims are taken verbatim from each lane's `REPORT.md` / `<LANE>_results.json` at the pinned commit
(commits listed in VERIFY_REPORT.md provenance). "theorems" = the lane's own AUDIT count of `thmInfo`
constants under the lane namespace.

| lane | namespace | build script (run from a scratch copy of the lane folder) | claimed theorems | claimed record modules | claimed anchors | claimed twins | claimed controls | claimed last line |
|---|---|---|---|---|---|---|---|---|
| QW4_S18_INTEGRATED | `QW4S18` | `build_s18.py <OUT>` | 61 | 66 (lane 2) | 66 | 2/2 fail | 2/2 compile | `QW4_S18_INTEGRATED BUILD OK` |
| QW4_SYMCRIT_P | `QW4SP` | `build_qw4_symcrit.py <OUT>` | 57 | 59 (lane 2) | 59 | 3/3 fail | 3/3 compile | `QW4SYMCRIT BUILD OK` |
| QW4_SLIP_LIFT | `QW4LIFT` | `build_qw4lift.py <OUT>` | 33 | 70 (lane 3) | 70 | 4/4 fail | 4/4 compile | `QW4_SLIP_LIFT BUILD OK` |
| QW4_CHART_DENSITY | `QW4CD` | `build_chart_density.py <OUT>` (no `--keep`) | 84 | 69 (lane 4) | 69 | 2/2 fail | 2/2 compile | `QW4_CHART_DENSITY BUILD OK` |
| QW4_WLAW_LOCAL | `QW4W` | `build_qw4_wlaw_local.py <OUT>` | 39 | 68 (lane 3) | 68 | 3/3 fail | 3/3 compile | `QW4_WLAW_LOCAL BUILD OK` |
| QW4_S2B_WEAK | `QW4.S2bWeak` | `build_qw4s2b.py <OUT>` | 35 | 6 (lane 5) | 6 | 5/5 fail | 5/5 compile | `QW4_S2B_WEAK BUILD OK` |
| QW4_S14B_DOMAIN | `QW4.S14B` | `build_qw4s14b.py <OUT>` | 34 | 22 (lane 2) | 22 | 3/3 fail | 3/3 compile | `QW4_S14B_DOMAIN BUILD OK` |

Toolchain frozen at Lean 4.34.0-rc2 (commit 6a10ac8c22be), Mathlib `85e3a25e006c` per the record
`lake-manifest.json`. A lane audited on any other toolchain/mathlib revision is NOT EVALUATED.

## 2. Build construction (identical for every lane)

1. Scratch mirror OUTSIDE the repository: `mirror/` holds a copy-on-write clone of
   `fable_independent_2026/lean_2026` (with `mirror/.../lean_2026/.lake/build` removed so no
   precompiled record module exists anywhere), clones of `closure_2026_12_11` and `closure_2026_12_10`,
   and a real copy of the lane folder at `mirror/qwen_4_push/AGENTS_2026_12_11/<LANE>/`. The lane's own
   build script is run UNMODIFIED from that copy, so its `REPO = LANE/../../..` resolves to the mirror.
   The committed lane folders in the repository are read-only inputs and are never written.
2. `OUT` is a fresh empty directory outside the repository. The build must compile the import closure
   of the lane's Lean files from source, one Lean process at a time, `LEAN_NUM_THREADS=2`.
3. `LEAN_PATH` independence check: reproduce `lake env printenv LEAN_PATH` from the mirror root, apply
   the script's own filter, and assert that no entry lies under `<mirror>/fable_independent_2026/lean_2026/.lake/build`.
   Failure of that assertion is a DIFF ("record build folder on LEAN_PATH") even if the build passes.
4. Builds run SEQUENTIALLY. Before each: free physical memory >= 12 GB. A build whose wall time exceeds
   900 s is reported as a TIMEOUT finding (never skipped silently, never counted as a pass).
5. A non-zero exit, a missing/other last line, or a lane build whose own final line is FAILED is a DIFF.

## 3. Audit criteria per lane (all must hold; any failure is a DIFF with exact values)

A1. Build exit 0 and last line exactly the lane's claimed last line.
A2. Every record module and lane module compiled from source: exit 0, 0 `: error`, 0 sorry warnings,
    module counts equal to the claimed record/lane module counts.
A3. Declaration count: independent environment walk over every non-internal `thmInfo` constant whose
    name is prefixed by the lane namespace must equal the claimed theorem count. Cross-check: number of
    `theorem`/`lemma` declarations in the lane's Lean sources (reported, not gated).
A4. Axioms: every theorem's axiom set, computed twice — (i) by the lane's own `collectAxioms` audit and
    (ii) independently by literal `#print axioms <name>` for every name — must be a subset of
    `{propext, Classical.choice, Quot.sound}`. Non-standard axioms 0. `sorryAx` absent from every set and
    from the audit output. The count of theorems using strictly fewer than the three is recorded.
A5. Sorry/source scan of the lane's Lean sources with comments stripped (`--` line comments and nested
    `/- -/` block comments): 0 code lines matching `sorry`, `admit`, `axiom`, `native_decide`,
    `unsafe`, `implemented_by`.
A6. Twins: every file matching `twins/*.lean` must fail to compile with non-zero exit AND at least one
    `: error` line naming the twin file itself (not an unknown-module/import error). Count must equal the
    lane's claimed twins-failing count. Rebuilt independently from the scratch copy, with the same
    `LEAN_PATH`.
A7. Controls: every file matching `twins/controls/*.lean` must compile with exit 0 and no `: error`.
    Count must equal the lane's claimed controls-compiling count and equal the twin count.
A8. Anchors: SHA-256 of every record source in the import closure recomputed now must equal the SHA-256
    the lane published in its `qw4*_anchors.out` for the same module names; the count must equal the
    claimed anchors count. Files must also be unchanged before = after our run.
A9. Lane files untouched: `git status --porcelain` for the lane path shows no modification to tracked
    lane files (untracked `_scratch/` excepted).

## 4. Comparison rule and words

- MATCH: every quantity in section 3 equals the lane's printed claim at the lane's precision; counts are
  exact integers; axiom sets are compared as sets; exit codes exact.
- DIFF: any quantity differs. Report the claim, the audited value, and the exact capture line. A DIFF is
  a finding, never repaired: no lane file is edited, no claim is "fixed".
- NOT EVALUATED: build could not be constructed (e.g. missing source, toolchain mismatch).
- TIMEOUT: build exceeded 900 s; the lane's counts are then NOT EVALUATED and the timeout is a finding.
- ADVISORY (not graded MATCH/DIFF): peak resident memory and wall time, which depend on the machine;
  audited values are printed in VERIFY_REPORT.md beside the lane's claims.
- Every lane's verdict is stated per row in VERIFY_REPORT.md: `lane | claim | audited | MATCH/DIFF`.
- The discrepancy section of VERIFY_REPORT.md lists every DIFF first, with values and capture file.

## 5. What this lane will not do

- No edits to `qwen_4_push/AGENTS_2026_12_11/**` or any record file; no lakefile change.
- No `git add -A`, no history rewrite, no file deletion in the repository. Commits are pathspec-only,
  preceded by `git diff --cached --name-status`; foreign staged files are unstaged, never committed.
- No gate word written or changed; no adoption; no new physics claim. This lane reports only.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
