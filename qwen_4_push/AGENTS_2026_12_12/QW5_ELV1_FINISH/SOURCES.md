# QW5_ELV1_FINISH — SOURCES

Lane QW5_ELV1_FINISH, wave 2026-12-12. Every file read before the lane's statements were frozen, and
every file the build consumes, with the commit that carries its present content (`git log -1 --format=%h
-- <path>` on main at the time this lane ran; sibling commits interleave on this branch, so a pin
identifies content, not ancestry). Information only: this adopts nothing and changes no gate word.
kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

## Wave documents (read first)

| file | pin |
|---|---|
| `qwen_4_push/AGENTS_2026_12_11/BRIEF.md` | 393f0a9049 |
| `qwen_4_push/AGENTS_2026_12_12/WAVE5_STATUS.md` | 28a211c376 |
| `qwen_4_push/AGENTS_2026_12_12/WAVE5.md` (dispatch record) | 6dfecff195 |

## The read-only lane this one finishes (QW4_ELV1_CENTER, wave 2026-12-11)

| file | pin |
|---|---|
| `qwen_4_push/AGENTS_2026_12_11/QW4_ELV1_CENTER/REPORT.md` | 2463162d9b |
| `qwen_4_push/AGENTS_2026_12_11/QW4_ELV1_CENTER/DEPARTURES.md` | 2463162d9b |
| `qwen_4_push/AGENTS_2026_12_11/QW4_ELV1_CENTER/FROZEN_CRITERIA.md` | 3b39241092 |
| `qwen_4_push/AGENTS_2026_12_11/QW4_ELV1_CENTER/SOURCES.md` | 189b35c0c3 |
| `qwen_4_push/AGENTS_2026_12_11/QW4_ELV1_CENTER/QW4EC_Form.lean` | 189b35c0c3 |
| `qwen_4_push/AGENTS_2026_12_11/QW4_ELV1_CENTER/QW4EC_Centr.lean` | 189b35c0c3 |
| `qwen_4_push/AGENTS_2026_12_11/QW4_ELV1_CENTER/QW4EC_Mor.lean` | 189b35c0c3 |
| `qwen_4_push/AGENTS_2026_12_11/QW4_ELV1_CENTER/QW4_ELV1_CENTER_results.json` | 56d18580ee |

`QW4EC_Form.lean` and `QW4EC_Centr.lean` are IMPORTED by this lane (read-only, compiled from source in
this lane's build closure, SHA-256 anchored before = after). Nothing of theirs is copied, edited or
re-derived. `QW4EC_Mor.lean` is read for the Morawetz result only; this lane does not use it.

## The record ELV1 modules (read; all read-only)

Repo root has no `ELV1.lean`; the record's Lean project lives at `fable_independent_2026/lean_2026/`
and its library root file is `fable_independent_2026/lean_2026/ELV1.lean`.

| file | pin |
|---|---|
| `fable_independent_2026/lean_2026/ELV1.lean` | 086f34dcf3 |
| `fable_independent_2026/lean_2026/ELV1/Galaxy5.lean` | 79be5250c6 |
| `fable_independent_2026/lean_2026/ELV1/Slice6.lean` | 04cca06cfe |
| `fable_independent_2026/lean_2026/ELV1/Wave4.lean` | bfc559f1e2 |
| `fable_independent_2026/lean_2026/ELV1/Energy4.lean` | bfc559f1e2 |
| `fable_independent_2026/lean_2026/ELV1/Domain3.lean` | 00b834c7ab |
| `fable_independent_2026/lean_2026/ELV1/Integrate5.lean` | 79be5250c6 |
| `fable_independent_2026/lean_2026/ELV1/Grow7.lean` | 086f34dcf3 |
| `fable_independent_2026/lean_2026/ELV1/IdentityG5.lean` | 79be5250c6 |
| `fable_independent_2026/lean_2026/ELV1/Smooth5.lean` | 79be5250c6 |
| `fable_independent_2026/lean_2026/ELV1/Hardy3.lean` | bfc559f1e2 |
| `fable_independent_2026/lean_2026/ELV1/Witness6.lean` | 04cca06cfe |
| `closure_2026_12_10/ELV1_variation_and_bianchi/RESULT_A6.md` | 086f34dcf3 |

The build additionally consumes the rest of the import closure (read by the compiler, not by this
lane's author): `ELV1/Variation3.lean`, `ELV1/FormB3.lean`, `ELV1/Nulls3.lean`, `ELV1/Morawetz4.lean`,
`ELV1/Slice5.lean`, `ELV1/Window6.lean`, `ELV1/NoGo5.lean`, `DRV1/Law.lean`. Their SHA-256 anchors
are printed in `qw5ef_anchors.out`; none of them is edited.

## Toolchain

| item | value |
|---|---|
| Lean | 4.34.0-rc2 (`fable_independent_2026/lean_2026/lean-toolchain`, pin f5265e3daa) |
| Mathlib revision | 85e3a25e006c35636f0e53b0e9296caca2685bc0 (`lake-manifest.json`, pin 358768f02a) |
| lakefile | pin 161272dab5 (read only; never edited by this lane) |

## What this lane's own files consume

`QW5EF_Ptwise.lean` imports `QW4EC_Form`, `QW4EC_Centr`; `QW5EF_Bound.lean` imports `QW5EF_Ptwise`;
`QW5EF_Energy.lean` imports `QW5EF_Bound`. The twins and controls import `QW5EF_Energy`. No other
import is used, and no record or sibling file is modified.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts
nothing; changes no gate word.
