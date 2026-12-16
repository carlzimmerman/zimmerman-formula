# MONKEY LAB v5 LAUNCH — x7, x8, x9 (2026-12-15, 15:22 EST)

Information only; the criteria are D12 in `qwen_4_push/QW_MONKEY_LAB/action/CRITERIA.md`
(commit 5c4c7b1c99, committed before any of the three runs started). kappa = 1/2, 5.41 and
L* FITTED; footings never pooled; adopts nothing; changes no gate word.

## What was launched

- **x7** — `--run x7 --rows xcop --phi --pvar comp --fit click --max-ops 200` (fresh; seed 20261214),
  pid 80300.
- **x8** — `--run x8 --rows xcop --phi --pvar depth --fit click --max-ops 200` (fresh; seed 20261214),
  pid 80309.
- **x9** — `--run x9 --rows xcop --phi --pvar comp --fit click --max-ops 200`, resumed from a copy
  of `action_runs/x4/state.pkl` (gen 6,445; 60-member population around the gen-2429 champion),
  pid 80342.
- x5 (pid 62526) and x6 (pid 62543) continue under D11.

## Prep

- `action_runs/x9/state.pkl` = copy of x4's state; the stored incumbent score was recomputed
  under the D11 click fitness before the copy was saved: 2.9857 (x4's stored 2.6562 was a chi
  score; re-derived n_ops 95 vs the recorded 105), best gen 2429.
- x9 log confirms: `resuming x9 at generation 6445`.
- Smoke at launch: all five engines alive; state files advancing; x7/x8 hall entries appearing
  from gen 0/2/6.

## First numbers (15:26 EST, a few minutes in)

- **x9**: one new hall entry at gen 6458 — search **2.554** (was 2.9857 at resume), sealed
  **2.05 / 1.966**, max family |z| **3.4**, ops 103, click False. A better-than-x4-champion
  neighbour found within 13 generations.
- **x7**: gen ~30; hall gen 23 search 246.11, sealed 5.584 / 5.219, max|z| 14.0, ops 39 (x5 took
  942 generations to reach 246.07).
- **x8**: gen ~40; hall gen 18 search 329.14, sealed 6.197 / 5.811, max|z| 14.3, ops 29.
- **x5**: new hall entry gen 5152 — search 246.04, sealed 5.584 / 5.219, ops 32 (tiny gain).
- **x6**: unchanged at 227.64 / gen 1292.
