# QW5_VERIFY_LEAN_A — SOURCES

Every file read for this verification lane, with its commit pin. Read-only; nothing in this list was modified.

## Wave files (read first)

- `qwen_4_push/AGENTS_2026_12_11/BRIEF.md` (wave 2026-12-11 shared brief), read at commit `6dfecff195`.
- `qwen_4_push/AGENTS_2026_12_12/WAVE5.md` (wave 5 dispatch), read at commit `6dfecff195`.
- `qwen_4_push/AGENTS_2026_12_11/WAVE_STATUS.md` is sibling-lane status only; not used as evidence.

## Lanes audited (each lane folder read-only at the commit that last touched it)

| lane | last commit touching the lane | criteria commit (first commit of the lane) |
|---|---|---|
| QW4_S18_INTEGRATED | `dd358485a1` | `adb488d709` |
| QW4_SYMCRIT_P | `82e3ede6cf` | `12900db82b` |
| QW4_SLIP_LIFT | `50a2a51327` | `f117b7d645` |
| QW4_CHART_DENSITY | `598f19aa23` | `676b2f1324` |
| QW4_WLAW_LOCAL | `d069450d3b` | `21468f8594` |
| QW4_S2B_WEAK | `8ed75104a4` | `4b64143650` |
| QW4_S14B_DOMAIN | `376a5b35a7` | `185b18f8d6` |

Every criteria commit was checked with `git show --name-status --format=` and contains exactly one file, that
lane's `FROZEN_CRITERIA.md` (criteria-first, committed alone).

Files read inside each lane: `REPORT.md`, `<LANE>_results.json`, `FROZEN_CRITERIA.md`, the lane's Lean
sources (the files matched by its build script's lane glob), `twins/*.lean`, `twins/controls/*.lean`,
`build_*.py`, and the captured `qw4*_build.out`, `qw4*_axioms.out`, `qw4*_twins.out`, `qw4*_anchors.out`.
The seven committed build scripts were run UNMODIFIED from scratch copies:

| lane | script |
|---|---|
| QW4_S18_INTEGRATED | `build_s18.py` |
| QW4_SYMCRIT_P | `build_qw4_symcrit.py` |
| QW4_SLIP_LIFT | `build_qw4lift.py` |
| QW4_CHART_DENSITY | `build_chart_density.py` (without `--keep`) |
| QW4_WLAW_LOCAL | `build_qw4_wlaw_local.py` |
| QW4_S2B_WEAK | `build_qw4s2b.py` |
| QW4_S14B_DOMAIN | `build_qw4s14b.py` |

## Toolchain (record files, read-only)

- `fable_independent_2026/lean_2026/lean-toolchain` -> Lean 4.34.0-rc2 (commit `6a10ac8c22be`).
- `fable_independent_2026/lean_2026/lake-manifest.json` -> Mathlib `85e3a25e006c35636f0e53b0e9296caca2685bc0`.
- Record Lean sources reached by the seven import closures: listed module by module in each lane's
  `captures/<LANE>/qw4*_build.out`, with the repo-relative source path and the SHA-256 list in
  `captures/<LANE>/qw4*_anchors.out` (360 record sources in total, 360 SHA-256 values recomputed equal).
- `deepseek_push/AGENTS_2026_12_10/SPINE3/S14b_formdomain.lean` is in S14B's committed import closure
  (its build script indexes that folder); it is staged in the scratch mirror and its SHA-256 is one of
  the 22 S14B anchors.

## Lane's own deliverables (this lane, not sources of physics)

- `FROZEN_CRITERIA.md` (commit `8d5d158ac8`, committed alone first).
- `VERIFY_REPORT.md`, `verify_results.json`, `captures/**`, `qw5_verify_lane.py`, `qw5_aggregate.py`,
  `qw5_crosscheck_captures.py`, `qw5_make_mirror.sh`, `DEPARTURES.md`, `SOURCES.md`.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
