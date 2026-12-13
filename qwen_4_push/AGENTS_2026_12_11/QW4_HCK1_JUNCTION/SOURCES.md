# QW4 HCK1 JUNCTION — sources read (read-only; every record file with its commit pin)

Lane folder: `qwen_4_push/AGENTS_2026_12_11/QW4_HCK1_JUNCTION/`. Read-only everywhere else. No network.

## The record this lane grades

| File | Commit pin | What was taken |
|---|---|---|
| `closure_2026_12_10/HCK1_held_clock_p18/RESULT_A5.md` | `3c9a137423` | The A5 words; the junction caveat (thinnest margin 1.06e-6 at eta = 1000; the lead's probe 1.7e-6 / 3.7e-7 / 1.6e-7 at 1000 / 2000 / 3000; 89 / 708 / 823 / 911 of 930 count mismatches); the Row values re-measured here |
| `closure_2026_12_10/HCK1_held_clock_p18/FROZEN_CRITERIA_A5.md` | `4155a945ec` (criteria origin `77235b51da` per RESULT_A5) | The R-S3 rule ("A4's S3 with the repair"), the class-J Lagrangian, the convexity bound eps <= 1/(K(1+u_max)^2), the frozen grid and the 1e-6 zero rule |
| `closure_2026_12_10/HCK1_held_clock_p18/hck1_a5.py` | `3c9a137423` | The L2 Lagrangian, the pencil M = M0 + lam M1 + lam^2 M2, the boundary rows Rext / rows_int, `lop` (QZ), the Row F/L/S computations, the grid |
| `closure_2026_12_10/HCK1_held_clock_p18/HCK1_A5.lean` | `3c9a137423` | Read for the theorem names cited in the A5 patch (RJ_convex, RJ_static, RJ_uncapped, RJ_bounded, RF_cap, RF_unbounded) — not recompiled here (no Lean lane in QW4) |
| `closure_2026_12_10/HCK1_held_clock_p18/DEPARTURES.md` | `3c9a137423` | A4-D2(i),(ii) (window escape; eigenvector-basis collapse at the clock/metric root crossing) and the last A5 entry (the lead's above-1000 probe) |
| `closure_2026_12_10/HCK1_held_clock_p18/HCK1_A5_S12D_PATCH.md` | `3c9a137423` | The DRV1 patch text (written, not applied) — quoted in REPORT.md and not applied here |
| `closure_2026_12_10/HCK1_held_clock_p18/FROZEN_CRITERIA_A4.md` | `a3a6afba96` | S3's Lopatinskii definition, the scan, the "no zero with Re s-hat in [0.05, 1]" window, Delta_GR = -2 mu beside |
| `closure_2026_12_10/HCK1_held_clock_p18/RESULT_A4.md` | `d3ec8477c9` | The A4 S3 result (KL HOLDS at 192 states; zeros only at eta = 10) and the first-run artefacts |

## Context read (not graded)

| File | Commit pin | What was taken |
|---|---|---|
| `closure_2026_12_11/SPINE4_lean_foundations/S12d/RESULT.md` | worktree, **not committed** (`git status` = `??`, `git log` empty; read at the working-tree state of 2026-12-12 00:3x) | DRV1 S12d OPEN under A9; the screened moving-source obstruction; P18/P18H candidate premises — the DRV1 beside |
| `closure_2026_12_11/SPINE4_lean_foundations/S12d/MovingSource.lean` | same | Lean 15/15 standard axioms, exit 0, the `2 v_z^2 < 1` obstruction (quoted, not recompiled) |
| `closure_2026_12_10/DRV1_derivation_spine/SPINE.md` | `d1ed594f3e` | SPINE CLOSED: NO / SPINE COMPLETE: NO; 26 PROVED, 2 POSTULATE, 1 FITTED, 5 OPEN (S2b, S10c-disc, S12d, S13d, S14b) — the row the patch would touch |
| `qwen_4_push/AGENTS_2026_12_11/BRIEF.md` | worktree (wave brief, read first) | House style, commit discipline, the deliverable list |

## Pins and the moving tree

The repository is shared and sibling lanes commit concurrently. Every record file above was read at the pins
listed; the `closure_2026_12_11/SPINE4_lean_foundations/S12d/` folder was present as an untracked worktree folder
when read and had no commit pin. No record file was modified by this lane; `git diff --name-only` over
`closure_2026_*/**` after this lane's writes shows nothing from this lane.

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
