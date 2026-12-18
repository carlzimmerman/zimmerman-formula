# CLICK-D14 — G11a click search under the adjudicated (D14-corrected) rule

Information only. A click is a CANDIDATE for a frozen lane, never a result. No gate word moves.
kappa = 1/2, 5.41 and L* FITTED; footings never pooled. Frozen BEFORE any state or new run
exists in this lane.

## The rule (text unchanged; implementation corrected per D14)

QW11 FROZEN_CRITERIA §4 verbatim: on **each** footing separately, with (a, b) frozen from that
footing's search half, (A) sealed < law_alone; (B) sealed < family_means; (C) sealed < 0.8 *
null_SEALED; (D) every family |z| <= 2; a target clicks only if every family passes on BOTH
footings (+ its datum tests). Per **D14** (`QW11_MONKEY_REPIN/DEPARTURES.md`), the sealed
quantities (A)-(C) are scored **on the sealed third** (masks & split), as the §4 text says —
grading.sealed_rule as pinned scored them on the full family mask. This lane implements the
text: the runner swaps `grading.sealed_rule` in-process (same corrected_rule as
`regrade_d14.py`); the pinned files are imported read-only and never edited.

## Runs (new directory; new names)

- State dir: `qwen_4_push/QW_MONKEY_LAB/click_runs_v4/` (env CLICK_RUNS_V3 points to it).
- `v22`: target G11a, both keys (`G11a|canonical`, `G11a|alt`).
- `v23`: target G11a, alt only (`G11a|alt`).
- Source state: `click_runs_v3/v3/state.pkl` (splits, shuffles, nulls, G11a hall entries carried;
  other targets' keys dropped).
- Seed: 200 mutants (1-4 mutate steps) of `min(lz1, neg(lrta))` — the one corrected
  one-footing pass: v3 G11a|canonical gen 163, corrected sealed 0.7120 < law 0.8867, family-mean
  0.7986, null 0.8905, (A)-(D) all true; alt fails (corrected sealed 1.0388).
- rng seeds: v22 20261245, v23 20261246. Engine: pinned click_engine_v3 (unmodified), --no-qwen.

## Controls

- K0: the corrected rule reproduces the D14 re-grade numbers on identical inputs: v3 gen 163
  (0.712012 / 0.886730 / 0.798618 / 0.890471, ABCD TTTT, own_pass True; other_pass False) and
  v8 gen 745,125 (corrected sealed 1.017 vs law 0.887, not a pass).
- K1: pinned/ file hashes unchanged before and after the run.

## Words and kill

- Per entry: `own_pass` (corrected), `other_pass` (corrected, other footing refit);
  `CLICK-CANDIDATE (corrected)` iff both. Reporting only; no gate word.
- Soft kill: if neither run has produced a corrected own-footing pass on `G11a|alt` within
  100,000 generations, the lane stops and reports the corrected frontier.

Information only; adopts nothing; changes no gate word.
