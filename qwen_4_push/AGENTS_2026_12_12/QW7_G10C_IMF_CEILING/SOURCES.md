# QW7_G10C_IMF_CEILING · SOURCES

Every input this lane reads, pinned by commit and (where it is data) by sha256. All are **read-only**:
no record file, no sibling lane file and no lakefile is edited by this lane.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing;
changes no gate word.

## 1 · The record's own scripts and numbers

| source | what is taken | pin |
|---|---|---|
| `astra_63_push/core/test_core.py` | the `f = 1` central-redistribution construction (`profile`, `solve_cell`, `split`, `mesh`, `cylinder`) and its carrier admissibility gates (`max|p| < 1`, `min rho > 0`, `min dQ >= 0`) | frozen at `44c0bfb48d` (`CRITERIA.md`, same commit) |
| `astra_63_push/core/results.json` | the committed `f = 1` medians: 41.89 / 30.19 (c\|canonical), 42.27 / 30.54 (c\|alt), and all six cells × five fractions | `736004a2ef` |
| `astra_63_push/core/RESULT.md` | the 41.89% / 30.19% table, the 81/161 aperture bound and the rank pair (J1644+2625, `(c/s)^4 = 10`) | `736004a2ef` |
| `qwen_4_push/AGENTS_2026_12_12/QW6_SLACS_SERSIC_IMF/` | `scripts/qw6ssi_common.py` + `qw6ssi_lens.py` (the extended-baryon law arms and the AC arm) and `QW6_SLACS_SERSIC_IMF_results.json` (the 19.932/22.365/25.033/26.913/27.606/30.478% medians) | criteria `45ba1f1648`; results `514989889c`, control ledger `d58edb4018` |
| `qwen_4_push/AGENTS_2026_12_12/QW5_MEMBER_VS_LENS/` | `scripts/qw5mvl_common.py` (`member_stored`, `m2d_dim`, the estimator `f_DM = m2d/(1+m2d)`) and `QW5_MEMBER_VS_LENS_results.json` (the 1.096/1.142/0.625/0.651% member numbers) | `fdebbb9ebe` |
| `qwen_4_push/AGENTS_2026_12_12/QW5_LENS_Q2/` | the `q2 < 0` member's `f_DM` (context only, not graded here) | `254b868860` |
| `qwen_4_push/AGENTS_2026_12_12/QW6_GATE_SCOPE/` | `G10c`'s deciding numbers are the HUD endpoints; SLACS is "a different test" — the scope that forbids this lane to move the gate word | `fca8f30938` |

## 2 · The record's documents (quoted, never edited)

- `qwen_4_push/AGENTS_2026_12_12/FINAL_CLOSURE_2026_12_12.md` §2 (`f = 1` ceiling 41.89% = 1.444x;
  aperture 50.31% = 1.203x) and §3 (the proved-impossible set), with §20/§21's identity-corrected
  **4.93/6.32 points**.
- `qwen_4_push/AGENTS_2026_12_12/IMPOSSIBILITY_SCOPE_2026_12_13.md` §2 (the G10c challenge: "the ceiling
  is NOT yet a single-IMF statement", 4.11/6.00 points).
- `qwen_4_push/neon_suggestions/08_CLOSURE_SYNTHESIS_POST_WAVE6.md` §2 (Path C2: the identity remap
  `1 - 0.7763/1.75 = 55.64%`, 4.9 points off).
- `qwen_4_push/neon_suggestions/01_BREAK_THE_14_OF_17_CEILING.md` §2.1–§2.2 (the identity statement and
  the 30.19% Salpeter reading).
- `qwen_4_push/AGENTS_2026_12_12/WAVE5.md` and `qwen_4_push/AGENTS_2026_12_11/BRIEF.md` (house style).

## 3 · Data

`real_research/data/slacs_auger2009_lenses.tsv`
sha256 `d78d7627d6bbcc0789bde334ca607f760b40b5b7f8a1d04720eae8206f2d7b6d`, N = 70.
Re-checked at run time by `qw5mvl_common.slacs_lenses()`; every script in this lane aborts if the digest
or N changes.

## 4 · Constants used, and their status

| constant | value | status |
|---|---|---|
| `a0` canonical | `9.360324825027975e-11 m/s^2` | footing, FITTED via Λ |
| `a0` alt | `1.1312035414413022e-10 m/s^2` | footing, FITTED via Λ |
| κ | 1/2 | FITTED |
| cold share | 5.41 `M_b` | FITTED |
| L* | — | FITTED |
| `α_IMF` | 1.75 | the task's stated Salpeter/Chabrier normalization (the table's own `F_s/F_c` median is 1.7664) |
| targets | Salpeter 0.310, Chabrier 0.605 | the committed Auger+2009 medians |
| identity target | `1 - (1-0.310)/1.75 = 0.6057142857142858` | derived |
| identity floor | `1 - 1/1.75 = 0.4285714285714286` | derived |
| budget bound | `5.41/(1+5.41) = 0.8439938` | derived (all charge inside `R_E`) |

Two footings, never pooled. Two IMFs, never pooled. Three arms (S, AC, `f = 1`), never pooled.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
