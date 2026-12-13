# QW9_QNM_LEAVER — SOURCES

Every record file read, with the commit whose tree contains the content used.
Pins obtained with `git log -1 --format=%h -- <path>` at the lane's committed
state (`main` = `51f79d065b` at the start of the run, plus sibling commits).

| file | pin | what was taken |
|---|---|---|
| `qwen_4_push/AGENTS_2026_12_11/BRIEF.md` | `393f0a9049` | house rules: frozen-criteria-first, pathspec commits, deliverable list, lane words, footing rule, termination line |
| `qwen_4_push/AGENTS_2026_12_12/WAVE5.md` | `6dfecff195` | wave-5 termination line (2026-12-12) |
| `qwen_4_push/AGENTS_2026_12_12/QW8_QNM_SOLVER/FROZEN_CRITERIA.md` | `03b96eee97` | the frozen question this lane succeeds; §3.2 SdS axial-potential assumption; §3.4 `Lambda` provenance; §3.5 S1/S2 constructions; §6 failure rules; §7 named OPEN steps ("Leaver continued fraction in SdS") |
| `qwen_4_push/AGENTS_2026_12_12/QW8_QNM_SOLVER/REPORT.md` | `25d8306163` | anchor `0.3736716843 - 0.0889623158 i`; the `2.02e-1` SdS `Lambda -> 0` failure; the projection floor `y_end^{-2\|Im omega\|/f'(r_c)}`; the `|c1| <= 45` bound; the LIGO `0.10` grade |
| `qwen_4_push/AGENTS_2026_12_12/QW8_QNM_SOLVER/scripts/qw8qnm_core.py` | `86ff683ce4` | the validated Schwarzschild S1 (inward tortoise shooting, two-term horizon projection, Newton) — copied in structure, re-derived for `Lambda > 0` |
| `qwen_4_push/AGENTS_2026_12_12/QW8_QNM_SOLVER/QW8_QNM_SOLVER_results.json` | `86ff683ce4` | the anchor and the SdS failure numbers used as comparison targets |
| `qwen_4_push/AGENTS_2026_12_12/QW8_STRONG_LAB/FROZEN_CRITERIA.md` | `953892737d` | tier (b) lines: `\|db/b\| <= 1.7e-6 / 9e-7`, `\|d omega/omega\| <= 1e-5 x 0.10 = 1.0e-6`, `0.17/0.09/0.10` PROVISIONAL transcriptions |
| `qwen_4_push/AGENTS_2026_12_12/QW8_STRONG_LAB/REPORT.md` | `1e69d0ea1d` | tier (b) **OPEN** status and its word table; the shadow PASS numbers |
| `qwen_4_push/AGENTS_2026_12_12/QW5_B7_LAMBDA/REPORT.md` | `51ff441cfd` | `f = 1-2M/r-Lam r^2/3`, two positive roots `2M < r_h < 3M < r_c < 3/sqrt(Lam)`, `kappa_i = \|3M-r_i\|/r_i^2`, `f'(r_h) > 0 > f'(r_c)` |
| `qwen_4_push/AGENTS_2026_12_12/QW5_B7_LAMBDA/QW5B7_Lambda.lean` | `17265a3dda` (as cited by `QW8_QNM_SOLVER` §3.6; `git log -1 -- <path>` on `main` returns no commit for this path, the file is present in the worktree) | `QW5B7L.fL_eq_record`, `exists_two_roots` — cited, never re-proved |
| `closure_2026_12_10/BHS1_black_hole_solution/bhs1_numbers.py` | `5d86eb3910` | lines 33-36: `Lambda = 3 Omega_L H0^2/c^2`, `H0 = 67.40`, `Omega_L = 0.6847` |
| `closure_2026_12_10/BHS1_black_hole_solution/bhs1_numbers.json` | `5d86eb3910` | committed `SdS: Lambda r_g^2 (M87*) = 1.0045373880144221e-26`; EHT widths `0.17 / 0.09` (PROVISIONAL); `a0` on both footings (diagnostic only) |

Nothing else was read from the record for a number. No file outside
`qwen_4_push/AGENTS_2026_12_12/QW9_QNM_LEAVER/` was edited; no Lean file, lakefile,
record file or sibling lane was touched; nothing was deleted.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
