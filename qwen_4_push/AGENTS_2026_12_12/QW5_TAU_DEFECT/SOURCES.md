# QW5_TAU_DEFECT — SOURCES

Lane `qwen_4_push/AGENTS_2026_12_12/QW5_TAU_DEFECT`, wave 2026-12-12. Every record file
read by this lane, with the commit that last touched it (read-only; nothing in the record
was modified). Information only; adopts nothing; changes no gate word.

## Brief and wave state

| file | commit |
|---|---|
| `qwen_4_push/AGENTS_2026_12_11/BRIEF.md` | `393f0a9049` |
| `qwen_4_push/AGENTS_2026_12_12/WAVE5_STATUS.md` | `9bc6ee4169` |

## The lane's question and its data (read-only)

| file | commit | what was taken |
|---|---|---|
| `qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_TAU/FROZEN_CRITERIA.md` | `8595b59060` | the frozen D1-D5 definitions, the L1-L4 laws, the acceptance rule, the 5% family criterion |
| `qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_TAU/REPORT.md` | `e930afd0f8` | the OPEN word, the named missing step (p_def), the edge limits 210.1824 +- 0.2422 / 242.2951 +- 0.2792, the N = 7680 STEPCAP point 210.2490 / 210.2504, the LOO numbers |
| `qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_TAU/qw5_tau_core.py` | `fc15888157` | the frozen label families and the `LadderEngine` audit schema; imported read-only (sha256 anchored) |
| `qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_TAU/qw5_tau_ladder.out` | `e930afd0f8` | the six-rung ladder table (C1 reproduction) |
| `qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_TAU/QW5_FORMATION_TAU_results.json` | `e930afd0f8` | `data.ladder` (the tau values used in every fit) and `data.fits` (the published L1/L2/L3/L4 and LOO values, C1) |
| `qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_TAU/_scratch/runs/*.npz` + `*.json` | produced by the committed core at `fc15888157` / `e930afd0f8` (untracked scratch, read-only) | the per-step audit arrays (`tau`, `J_min`, `Ji`, `Xi`, `pair`) for all 39 ladder runs: the fold geometry (alpha, c, J profile) and the matched-time delta_J |
| `qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_CONT/REPORT.md` | `f63dc6b0f7` | T1(b) the fold at the inner pair (0,1); T1(d) alpha = 1.000, R^2 = 1.000; T1(g) the O(d_lambda) core-charge mechanism and "near-marginal differential infall" |
| `qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_CONT/qw5_cont_core.py` | `f63dc6b0f7` | the benchmark loader (`load_benchmark`), `AuditEngine`, the read-only import chain |
| `qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_CONT/QW5_FORMATION_CONT_results.json` | `f63dc6b0f7` | the published five node/canonical stops (G0 of the predecessor, not re-run here) |
| `qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_CONT/FROZEN_CRITERIA.md` | `c6fb782dd6` | the frozen crossing definitions (not modified) |
| `qwen_4_push/AGENTS_2026_12_12/QW5_CAUSTIC_TRANSPORT/REPORT.md` | `18b1c63de5` | S4d/P5: the non-degenerate quadratic cusp law, slopes -0.497264 / -0.495856, coefficient ratio 0.99999996 — the exact p = 1/2 alternative tested at R4/TW4 |
| `qwen_4_push/AGENTS_2026_12_12/QW5_CAUSTIC_TRANSPORT/FROZEN_CRITERIA.md` | `cc04fe2637` | the frozen S4d statement (hypothesis A != 0, w(lambda_*) > 0) |
| `qwen_4_push/AGENTS_2026_12_11/QW4_FORMATION/formation_core.py` | `f162bb221e` | the frozen engine: `Engine.reset`, the acceleration `-(1+lambda)/X^2 + W'(p)`, the SplitSolver, the monitors, the dt rules (read-only; sha256 `32ec3dd762ac83f1`) |
| `qwen_4_push/AGENTS_2026_12_11/QW4_FORMATION/FROZEN_CRITERIA.md` | `a5cf645c36` | the frozen model definition sections 5-7 (read-only; sha256 `46ab93d7747ca4d9`) |

## sha256 anchors (checked before and after every section)

Printed by every script; all unchanged in every run of this lane:

```
formation_core.py            32ec3dd762ac83f1...
qw5_cont_core.py             268cfe1fd883a7d4...
qw5_tau_core.py              e2996d9339ae6cef...
QW5_TAU FROZEN_CRITERIA.md   abe92d0fac1a24ad...
QW5_TAU ladder capture       96ee6855ae0a26a4...
QW5_TAU results JSON         b1124d5dbd02bb74...
QW5_CONT REPORT.md           8c3413669b1ace7b...
QW5_CAUSTIC REPORT.md        f3cafd6cd554abd3...
```

## Physics record read (not used numerically here)

The standing definition of the defect uses the engine's acceleration form only; no
carrier, gate or closure file is consumed. The lane did **not** read or use any G0b, D_3,
5.41 or L* file, and claims nothing about them.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
adopts nothing; changes no gate word.
