# Audit of the G11a click candidates C1 / C2 (2026-12-17)

Audited: `CLICK_CANDIDATE_G11A_2026_12_17.md` and `qwen_4_push/AGENTS_2026_12_12/QW11_MONKEY_REPIN/pinned/click_ga.py`
(local commit 1dd39039dd). Information only; no gate word moves; pinned files untouched.

## Verdict: NOT A CLICK CANDIDATE (sealed third used as the search objective)

QW11 FROZEN_CRITERIA §4(a): one third of each sealable family's rows "are sealed at run creation
with the run's seed and are **never scored in the search**." §3: `(a, b)` come from the search half
and "no scaling is allowed on the sealed half."

`click_ga.py` selects formulas by `fit(t) = max of the four click ratios + 0.0005 * size`, and the
ratios are computed by `grading.sealed_rule(...)` on each footing (function `ratios`, used inside
`fit`). Every candidate in every generation is therefore ranked by its score on the sealed rows
(under the pinned code, by its score on the full family masks, which include the sealed rows).
Tournament selection, elitism and the stop rule `HIT: click score < 1` all act on that number.

So the formula C2 was chosen by the very quantity the click rule uses as its held-out test.
About 300 trees per generation over 20 + 120 + 28 generations (runs 20261240-42), i.e. of order
5 x 10^4 sealed-scored trees, with free tree structure and free numeric constants (0.543, 0.564).
A pass found this way is in-sample. `(a, b)` still come from the search half, but the formula's
shape and constants were tuned on the sealed rows, which is exactly what §4(a) forbids.

The report's point that "both readings pass" (full-mask `sealed_rule` and the corrected
`masks & split` reading) does not rescue it: under either reading the sealed rows were inside the
GA's objective, so neither sealed number is out-of-sample.

What survives:
- The grading defect the report found is real and needs its D-number: `grading.sealed_rule`
  uses `ms = full family masks`, not `masks & split`, contrary to §4 and its own docstring; every
  v3 hall "sealed" number is a full-mask number. That is a separate finding and stands.
- C1 / C2 are search-half fits of possible interest as **seeds**, not as candidates.

## Consequences

- C1 and C2 carry no click status. G11a stays FAILS (universal no-go), unchanged.
- Islands v20 / v21 seeded from C2 (rng 20261243 / 20261244) inherit a sealed-tuned seed: any
  hall entry they produce on the v8 split is not a clean click candidate. A clean test of C2
  needs rows that were never in the GA's objective (new data, or a family outside the G11a target
  scored as an off-target card); a re-split of the same rows does not help, because all rows of
  the target families were in the objective.
- `click_ga.py` line `LAB = "/Users/..."` hard-codes a home path; the commit cannot be pushed as
  is (no home paths in the repo). Fix forward with a path relative to the script before pushing.

## Words

C1/C2: **SEALED-TUNED, NOT A CANDIDATE.** Grading defect (full masks in `sealed_rule`):
**CONFIRMED, needs D-number.** No gate word moves; footings never pooled.
