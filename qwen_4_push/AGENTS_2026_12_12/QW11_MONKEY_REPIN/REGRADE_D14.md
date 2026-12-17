# D14 re-grade of the v3 click halls (2026-12-17)

Information only. A click is a CANDIDATE for a frozen lane, never a result. No gate word moves.
kappa = 1/2, 5.41 and L* FITTED; footings never pooled. The defect and the correction are logged
as **D14** in `DEPARTURES.md`. Script `regrade_d14.py` (pinned files imported read-only; the
corrected `sealed_rule` swapped in its own process only); full output `regrade_d14.json`,
summary `regrade_d14.out`. Runtime about 10 s.

## Method

Every distinct hall entry (target|footing, formula) of every `click_runs_v3` run with a
`state.pkl` is graded twice with identical inputs: `(a, b)` refit on its own search half, the
run's **current** best null genome per key (the report's convention), the other footing refit
on its own search half against its own null, and the 5-gate card (`click_engine_v3.grade_entry`).
`pinned` = `sealed`, `law_alone`, `null_sealed` on the full family rows; `corrected` = the same on
`masks & split`. (B) and (D) are identical in both. Sanity: the pinned `sealed` reproduces the
stored hall value exactly for every v8 entry checked, and C2 reproduces DeepSeek's numbers under
both readings. Stored pass flags differ from the pinned recomputation only through the null
genome (the hall stored the null that was best when each entry was written); the corrected
failures are on (A) and (B), which do not involve the null.

## Result

| run | entries | own pass (stored) | own pass (pinned, current null) | own pass (corrected) | median Δsealed |
|---|---|---|---|---|---|
| v3 | 171 | 0 | 0 | 1 | +0.154 |
| v4 | 8 | 0 | 0 | 0 | +0.458 |
| v5 | 1 | 0 | 0 | 0 | +0.458 |
| v6 | 1 | 0 | 0 | 0 | +0.458 |
| v7 | 47 | 0 | 0 | 0 | +0.460 |
| v8 | 39 | 9 | 39 | 0 | +0.446 |
| v9 | 11 | 0 | 0 | 0 | +0.406 |
| v10 | 19 | 0 | 0 | 0 | +0.393 |
| v11 | 2 | 0 | 0 | 0 | +0.400 |
| v12 | 5 | 0 | 0 | 0 | +0.370 |
| v13 | 6 | 2 | 2 | 0 | +0.400 |
| v14 | 3 | 0 | 0 | 0 | +0.439 |
| v15 | — | no hall or no state | | | |
| v16 | 6 | 0 | 0 | 0 | +0.438 |
| v17 | 5 | 0 | 0 | 0 | +0.369 |
| v18 | 7 | 2 | 2 | 0 | +0.460 |
| v19 | 5 | 0 | 0 | 0 | +0.247 |
| v20 | 1 | 0 | 0 | 0 | +0.236 |
| v21 | 3 | 0 | 0 | 0 | +0.460 |

Totals over 340 entries: own-footing passes **43 -> 1** (pinned -> corrected); both-footing clicks
**0 -> 0**; gate-card passes G2 **91 -> 91**, G13a **23 -> 23**, G11a **1 -> 0**. Sealed scores rise
under the correction (median +0.370): the full-row number was pulled down by the search rows the
`(a, b)` were fitted on.

- **MONKEY_V16's "first one-footing pass" does not survive.** v8 G11a|canonical gen 745,125
  `min(div(div(lz1, log(log(lz1))), lrta), lMb)`: pinned sealed 0.681 (A-D true; G11a gate true);
  corrected sealed **1.017** against law 0.887 and family-mean 0.799, so (A) and (B) fail and the
  G11a gate-card pass is gone. Its four constant-numerator variants fail the same way. Islands
  v12-v15 were seeded from this formula on the strength of that pass.
- **One entry gains:** v3 G11a|canonical gen 163 `min(lz1, neg(lrta))`, corrected sealed 0.712
  < law 0.887, family-mean 0.799, A-D true on canonical; it fails on alt. No click.
- **C2** (click_ga.py): canonical sealed 0.5695 -> 0.7144
  (law 0.8867, family-mean 0.7986, null 3.0028),
  alt 0.5901 -> 0.6359; passes both readings on both
  footings. It was selected on the sealed rows, so it is not a candidate
  (`deepseek_push/AGENTS_2026_12_15_MONKEY/CLICK_CANDIDATE_G11A_AUDIT_2026_12_17.md`).

## Words

D14 **LOGGED**; hall **RE-GRADED**. Under the adjudicated (sealed-row) reading the lab has
**0 clicks, 1 one-footing pass** (v3 gen 163, canonical only), and **no G11a gate-card pass**.
G11a stays FAILS. Engines still running on the pinned grading keep writing full-row numbers;
re-grade before quoting any hall line.
