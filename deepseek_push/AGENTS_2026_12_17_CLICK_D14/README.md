# CLICK-D14 lane — the G11a click search restarted under the corrected (sealed-third) rule

Information only. A click is a CANDIDATE for a frozen lane, never a result. No gate word moves.
Criteria: `FROZEN_CRITERIA.md` committed alone (`7966af7700`) before any state or run existed.

## What was wrong and what is new

- D14 (`QW11_MONKEY_REPIN/DEPARTURES.md`): the pinned `grading.sealed_rule` scored the sealed
  quantities (A)-(C) on the full family mask instead of the sealed third. Re-graded (340 hall
  entries): own-footing passes 43 -> 1; both-footing clicks 0 -> 0.
- The single surviving corrected one-footing pass is **v3 G11a|canonical gen 163
  `min(lz1, neg(lrta))`**: corrected sealed **0.712012** < law 0.886730, family-mean 0.798618,
  null 0.890471, (A)-(D) all true; alt corrected sealed 1.038774, fails.
- New lane runs the pinned engine with `grading.sealed_rule` swapped in-process for the corrected
  rule (`d14_click_runner.py`; pinned files untouched). K0 control reproduced on the seed formula
  to 6 decimals: canonical 0.712012 / 0.886730 / 0.798618 / 0.890471 (ABCD TTTT, own pass True);
  alt 1.038774 (ABCD FFFF).

## Runs (click_runs_v4, env CLICK_RUNS_V3 points there)

| run | keys | seed | rng |
|---|---|---|---|
| v22 | G11a\|canonical, G11a\|alt | 200 mutants (1-4 steps) of `min(lz1, neg(lrta))` each | 20261245 |
| v23 | G11a\|alt only | same | 20261246 |

State copied from `click_runs_v3/v3` (splits, shuffles, nulls, G11a hall entries carried;
other targets' keys dropped). Launched 16:22 EST (pids 57959, 57988); verified advancing:
v22 gen 989,150 / v23 gen 989,154 at 16:23; first progress: alt search best 0.7260 (v22) /
0.6765 (v23), null_best 0.8283.

**28 engines now** (previous 26 + v22 + v23). Soft kill as frozen: if no corrected own-footing
pass on `G11a|alt` appears within 100,000 generations, stop and report the corrected frontier.
