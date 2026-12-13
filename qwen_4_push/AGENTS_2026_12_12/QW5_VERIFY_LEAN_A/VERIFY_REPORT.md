# QW5_VERIFY_LEAN_A — VERIFY_REPORT

Independent rebuild and audit of seven Lean lanes from wave 2026-12-11. Protocol frozen first and alone in
`FROZEN_CRITERIA.md` (commit `8d5d158ac8`). Every lane was rebuilt from source in a scratch mirror outside
the repository, with the record lake build folder off `LEAN_PATH`, then audited independently. No lane file
was edited; no claim was repaired.

Toolchain of every audited run: Lean 4.34.0-rc2 (commit `6a10ac8c22be`), Mathlib `85e3a25e006c` per the
record `lake-manifest.json`. All seven builds: exit 0, empty `OUT`, sequential, one Lean process at a time,
`LEAN_NUM_THREADS=2`, free memory >= 38 GB at every start, wall < 900 s (no TIMEOUT).

## 1. Headline

**ALL SEVEN LANES MATCH THEIR REPORT CLAIMS. 343 theorems audited, 0 DIFF, 0 non-standard axioms, 0 sorry,
0 TIMEOUT.**

| | count |
|---|---|
| lanes audited | 7 / 7 |
| theorems audited (`thmInfo` under each lane namespace) | 343 |
| theorems on exactly `[propext, Classical.choice, Quot.sound]` | 343 |
| theorems on a strict subset of the standard axioms | 0 |
| non-standard axioms | 0 |
| `sorryAx` occurrences in any axiom set | 0 |
| record modules compiled from source | 360 |
| lane modules compiled from source | 21 |
| anchor SHA-256 values recomputed equal | 360 / 360 |
| twins failing on content | 22 / 22 |
| controls compiling | 22 / 22 |
| lanes whose declaration count equals the claimed count | 7 / 7 |
| DIFF findings | 0 |

## 2. Table — lane | claim | audited | verdict

`thm` = theorems under the lane namespace; `rec` = record modules compiled from source; `anchors` =
record sources whose SHA-256 was recomputed equal to the lane's published list; `twins`/`ctrls` = failing
twins / compiling controls; `last` = the lane's claimed build verdict line.

| lane | check | claim | audited | verdict |
|---|---|---|---|---|
| **QW4_S18_INTEGRATED** | thm | 61 | 61 | MATCH |
| | rec (lane) | 66 (2) | 66 (2) | MATCH |
| | axioms | standard only, non-standard 0 | 61/61 exactly `[propext, Classical.choice, Quot.sound]`, non-standard 0 | MATCH |
| | sorry | 0 | 0 code lines; 0 sorry warnings | MATCH |
| | twins / controls | 2 / 2 | 2 fail / 2 compile | MATCH |
| | anchors | 66 unchanged | 66/66 SHA-256 equal, before = after | MATCH |
| | last | `QW4_S18_INTEGRATED BUILD OK` | exit 0, same line | MATCH |
| **QW4_SYMCRIT_P** | thm | 57 | 57 | MATCH |
| | rec (lane) | 59 (2) | 59 (2) | MATCH |
| | axioms | standard only, non-standard 0 | 57/57 exactly the three, non-standard 0 | MATCH |
| | sorry | 0 | 0 code lines; 0 sorry warnings | MATCH |
| | twins / controls | 3 / 3 | 3 fail / 3 compile | MATCH |
| | anchors | 59 unchanged | 59/59 equal, before = after | MATCH |
| | last | `QW4SYMCRIT BUILD OK` | exit 0, same line | MATCH |
| **QW4_SLIP_LIFT** | thm | 33 | 33 | MATCH |
| | rec (lane) | 70 (3) | 70 (3) | MATCH |
| | axioms | standard only, non-standard 0 | 33/33 exactly the three, non-standard 0 | MATCH |
| | sorry | 0 | 0 code lines; 0 sorry warnings | MATCH |
| | twins / controls | 4 / 4 | 4 fail / 4 compile | MATCH |
| | anchors | 70 unchanged | 70/70 equal, before = after | MATCH |
| | last | `QW4_SLIP_LIFT BUILD OK` | exit 0, same line | MATCH |
| **QW4_CHART_DENSITY** | thm | 84 | 84 | MATCH |
| | rec (lane) | 69 (4) | 69 (4) | MATCH |
| | axioms | standard only, non-standard 0 | 84/84 exactly the three, non-standard 0 | MATCH |
| | sorry | 0 | 0 code lines; 0 sorry warnings | MATCH |
| | twins / controls | 2 / 2 | 2 fail / 2 compile | MATCH |
| | anchors | 69 unchanged | 69/69 equal, before = after | MATCH |
| | last | `QW4_CHART_DENSITY BUILD OK` | exit 0, same line | MATCH |
| **QW4_WLAW_LOCAL** | thm | 39 | 39 | MATCH |
| | rec (lane) | 68 (3) | 68 (3) | MATCH |
| | axioms | standard only, non-standard 0 | 39/39 exactly the three, non-standard 0 | MATCH |
| | sorry | 0 | 0 code lines; 0 sorry warnings | MATCH |
| | twins / controls | 3 / 3 | 3 fail / 3 compile | MATCH |
| | anchors | 68 unchanged | 68/68 equal, before = after | MATCH |
| | last | `QW4_WLAW_LOCAL BUILD OK` | exit 0, same line | MATCH |
| **QW4_S2B_WEAK** | thm | 35 | 35 | MATCH |
| | rec (lane) | 6 (5) | 6 (5) | MATCH |
| | axioms | standard only, non-standard 0 | 35/35 exactly the three, non-standard 0 | MATCH |
| | sorry | 0 | 0 code lines; 0 sorry warnings | MATCH |
| | twins / controls | 5 / 5 | 5 fail / 5 compile | MATCH |
| | anchors | 6 unchanged | 6/6 equal, before = after | MATCH |
| | last | `QW4_S2B_WEAK BUILD OK` | exit 0, same line | MATCH |
| **QW4_S14B_DOMAIN** | thm | 34 | 34 | MATCH |
| | rec (lane) | 22 (2) | 22 (2) | MATCH |
| | axioms | standard only, non-standard 0 | 34/34 exactly the three, non-standard 0 | MATCH |
| | sorry | 0 | 0 code lines; 0 sorry warnings | MATCH |
| | twins / controls | 3 / 3 | 3 fail / 3 compile | MATCH |
| | anchors | 22 unchanged | 22/22 equal, before = after | MATCH |
| | last | `QW4_S14B_DOMAIN BUILD OK` | exit 0, same line | MATCH |

## 3. Discrepancies

**No DIFF fired. There is no lane, count, axiom, twin, control or anchor discrepancy to report.**

The only differences are the advisory memory and wall values (frozen section 4 grades neither):

| lane | peak memory, lane's claim | peak memory, this rebuild | note |
|---|---|---|---|
| QW4_S18_INTEGRATED | 6.52 GB | 6.53 GB | same script, same closure |
| QW4_SYMCRIT_P | 6.08 GiB | 6.09 GiB | |
| QW4_SLIP_LIFT | 6.53 GB | not measured | the lane's build script prints no peak line; its REPORT quotes `qw4lift_run.out` |
| QW4_CHART_DENSITY | 5.86 GB | 6.05 GB | |
| QW4_WLAW_LOCAL | 6,544,375,808 bytes | 6,541,000,704 bytes | -0.05% |
| QW4_S2B_WEAK | 3127.5 MiB | 3124.5 MiB | |
| QW4_S14B_DOMAIN | 3153.5 MiB | 3152.4 MiB | |

| lane | build wall (this machine) |
|---|---|
| QW4_S18_INTEGRATED | 263.6 s (second full build, r2; first build ~570 s, see DEPARTURES D3) |
| QW4_SYMCRIT_P | 484.0 s |
| QW4_SLIP_LIFT | 435.0 s |
| QW4_CHART_DENSITY | 384.5 s |
| QW4_WLAW_LOCAL | 356.6 s |
| QW4_S2B_WEAK | 52.0 s |
| QW4_S14B_DOMAIN | 60.5 s |

## 4. Axiom capture per theorem set

Two independent audits per lane, over every non-internal `thmInfo` constant whose name is prefixed by the
lane namespace:

1. an environment walk with `collectAxioms` (`AW_AX`/`AW_COUNT`/`AW_BAD`, lane-script style, our own code);
2. a literal `#print axioms <name>` line for every theorem, generated after (1) enumerated the names.

Both were compared as sets per theorem; they agree on every theorem, and every set is exactly
`[propext, Classical.choice, Quot.sound]`. No `sorryAx` appears in any output.

| lane | namespace | theorems printed | exactly the three | strict subsets | non-standard | capture |
|---|---|---|---|---|---|---|
| QW4_S18_INTEGRATED | `QW4S18` | 61 | 61 | 0 | 0 | `captures/QW4_S18_INTEGRATED/independent_axioms.out` |
| QW4_SYMCRIT_P | `QW4SP` | 57 | 57 | 0 | 0 | `captures/QW4_SYMCRIT_P/independent_axioms.out` |
| QW4_SLIP_LIFT | `QW4LIFT` | 33 | 33 | 0 | 0 | `captures/QW4_SLIP_LIFT/independent_axioms.out` |
| QW4_CHART_DENSITY | `QW4CD` | 84 | 84 | 0 | 0 | `captures/QW4_CHART_DENSITY/independent_axioms.out` |
| QW4_WLAW_LOCAL | `QW4W` | 39 | 39 | 0 | 0 | `captures/QW4_WLAW_LOCAL/independent_axioms.out` |
| QW4_S2B_WEAK | `QW4.S2bWeak` | 35 | 35 | 0 | 0 | `captures/QW4_S2B_WEAK/independent_axioms.out` |
| QW4_S14B_DOMAIN | `QW4.S14B` | 34 | 34 | 0 | 0 | `captures/QW4_S14B_DOMAIN/independent_axioms.out` |

Each lane's own audit output from the rebuild is beside it as `qw4*_axioms.out`; its `AUDIT <NS>: theorems
N, non-standard 0` line equals the independent count in every lane.

## 5. Twins and controls (independent rebuild)

Every twin failed with a non-zero exit and an error inside the twin file (never an unknown-module/import
error); every control compiled with exit 0 and no error.

| lane | twins failing | failure kinds (inside the twin file) | controls compiling |
|---|---|---|---|
| QW4_S18_INTEGRATED | 2/2 | `T1_analytic_class` Type mismatch; `T2_boundary_at_f_zero` unsolved goals | 2/2 |
| QW4_SYMCRIT_P | 3/3 | `W1_symcrit` linarith no contradiction; `W2_gauge_slice`, `W3_boundary_dropped` unsolved goals | 3/3 |
| QW4_SLIP_LIFT | 4/4 | `twin_law_flux_zero`, `twin_mean_to_pointwise`, `twin_mu_first_in_A`, `twin_time_factor_dropped`: linarith no contradiction | 4/4 |
| QW4_CHART_DENSITY | 2/2 | `T1_gauge_fixed`, `T2_source_dropped`: unsolved goals | 2/2 |
| QW4_WLAW_LOCAL | 3/3 | `QW4W_T1`, `QW4W_T2`, `QW4W_T3`: Type mismatch | 3/3 |
| QW4_S2B_WEAK | 5/5 | `W1_pw_constant`, `W2_midpoint_direction`, `W3_uniqueness_no_admissibility`, `W4_split_constant`: Type mismatch; `W5_incomplete_convergence`: application type mismatch | 5/5 |
| QW4_S14B_DOMAIN | 3/3 | `T1_zero_space_admitted` synthInstanceFailed (missing `Nontrivial E`, the mutation); `T2_inner_dirichlet` Type mismatch; `T3_trace_without_l2` linarith no contradiction | 3/3 |

Captures: `captures/<LANE>/independent_twins.out` (our rebuild) and `qw4*_twins.out` (the lane's own).

## 6. Anchors and lane-file hygiene

- For every lane the SHA-256 of each record source recomputed against the real repository equals the value
  the lane published in `qw4*_anchors.out`, with the claimed count (360/360 total). The regenerated anchor
  lists are byte-identical to the committed ones.
- Each lane's build capture states `before = after: True`; our rebuild reproduced it.
- `git status --porcelain qwen_4_push/AGENTS_2026_12_11/` shows no modified tracked lane file (only the
  pre-existing untracked `_scratch/` folders). No lane file, record file or lakefile was edited.
- Provenance: every lane's `FROZEN_CRITERIA.md` commit is the FIRST commit touching that lane and contains
  exactly one file (checked with `git show --name-status`):

| lane | lane pin | criteria commit (single file) |
|---|---|---|
| QW4_S18_INTEGRATED | `dd358485a1` | `adb488d709` |
| QW4_SYMCRIT_P | `82e3ede6cf` | `12900db82b` |
| QW4_SLIP_LIFT | `50a2a51327` | `f117b7d645` |
| QW4_CHART_DENSITY | `598f19aa23` | `676b2f1324` |
| QW4_WLAW_LOCAL | `d069450d3b` | `21468f8594` |
| QW4_S2B_WEAK | `8ed75104a4` | `4b64143650` |
| QW4_S14B_DOMAIN | `376a5b35a7` | `185b18f8d6` |

## 7. Method (so the check can be rerun)

- Scratch mirror outside the repo: copy-on-write clone of `fable_independent_2026/lean_2026` with its
  `.lake/build` REMOVED, clones of `closure_2026_12_11` and `closure_2026_12_10`, a clone of
  `deepseek_push/AGENTS_2026_12_10/SPINE3` (S14B's committed script indexes `S14b_formdomain` there), and a
  copy of the lane folder at the same `REPO` depth (`mirror/qwen_4_push/AGENTS_2026_12_11/<LANE>/`).
  `qw5_make_mirror.sh` builds it; `qw5_verify_lane.py` runs the lane's own build script UNMODIFIED from
  that copy into a fresh empty `OUT` and performs the independent audit; `qw5_aggregate.py` writes
  `verify_results.json`.
- `LEAN_PATH` check per lane: `lake env printenv LEAN_PATH` contains ZERO entries under
  `.../lean_2026/.lake/build` (`captures/<LANE>/leanpath_check.txt`); only Mathlib and its dependency
  packages remain. The record's precompiled modules therefore cannot be imported.
- Declaration counts: independent environment walk equals the lane's claimed count in all seven lanes;
  every written `theorem`/`lemma` declaration was also found in the audited set (no theorem declared
  outside the audited namespace). Composition note in `DEPARTURES.md` D6.
- Reading rules applied uniformly (no threshold moved): `DEPARTURES.md` D1 (termination line appended
  after the verdict in the S2B and S14B captures), D2 (memory/wall advisory), D3 (S18 built twice for a
  clean wall), D4 (S14B extra record folder in the mirror), D5 (S14B twin T1's synthInstance failure is
  the mutation itself).
- Full per-lane machine data, including every theorem name and its two axiom sets, is in
  `captures/<LANE>/lane_result.json`; the summary is `verify_results.json`.

## 8. Limits of this verification

- This audit checks that the lanes' Lean content compiles from source, under the pinned toolchain, with
  standard axioms only, no sorry, and the claimed declaration/twin/control/anchor counts. It does not
  re-derive the lanes' non-Lean work (sympy derivations, numeric tables, prose scope claims), which is
  outside Lean-lane-A scope.
- Axiom auditing is namespace-scoped exactly as the lanes define their counts: a theorem declared outside
  the audited namespace would not be counted, but the written-declaration cross-check found none.
- The audit does not adopt anything, does not write a gate word, and asserts no physics claim beyond
  reproduction of the lanes' own compiled claims.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
