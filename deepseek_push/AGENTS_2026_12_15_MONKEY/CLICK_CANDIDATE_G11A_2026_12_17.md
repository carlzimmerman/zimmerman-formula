# FIRST CLICK CANDIDATE (G11a target) — 2026-12-17

Information only: a click is a CANDIDATE for a frozen lane, never a result. No gate word moves.
kappa = 1/2, 5.41 and L* FITTED; footings never pooled; criteria (QW11 FROZEN_CRITERIA §4)
unchanged; the pinned engine/grading files untouched.

## The candidate (C2)

`min(div(div(log(sqrt(max(neg(div(0.543, log(div(sub(log(tanh(mul(fg, tanh(fg)))), lyN), lSig)))),
sqrt(div(fg, div(fg, lyN)))))), log(max(log(lz1), min(lSig, mul(lSig, sqrt(lMb)))))), lrta), lMb)`

size 38; target G11a (families SPARC + KiDS-G11a + KiDS-ISO); no datum test in the target.

| footing | (a, b) from its search half | sealed | law | family-mean | null_sealed | (A)(B)(C)(D) | z SPARC / G11a / ISO |
|---|---|---|---|---|---|---|---|
| canonical | 0.00328, 0.00674 | **0.5695** | 0.9219 | 0.7986 | 1.3339 | T T T T | +0.85 / -0.02 / +0.89 |
| alt | -0.01929, 0.00752 | **0.5901** | 0.9773 | 0.8077 | 0.7535 | T T T T | -1.92 / -0.65 / +0.39 |

- `grading.target_status` `pass_all` = **True** on both footings (the pinned code path; click
  ratios canonical 0.713 / 0.618 / 0.534 / 0.443, alt 0.731 / 0.604 / 0.979 / 0.962).
- An earlier candidate C1 (gen 120, run 20261241, `min(div(div(log(max(neg(div(0.564, ...`, size 38)
  also passes both footings (canonical sealed 0.5984, alt sealed 0.6016 = C ratio 0.998).

## How it was found

`click_ga.py` (new, pinned dir): a direct GA on the CLICK SCORE itself (both footings,
`grading.sealed_rule`, `fit_ab` on the search half, the v8 state's splits/nulls), population 300,
mutate/cross on the engine's own tree grammar. Run 20261240 (F** start): best 1.392 -> 1.2145
(20 gens, pop 100); run 20261241: 1.3825 -> 1.044 at gen 70 -> **C1 at gen 120** (pass both);
run 20261242 (start C1): C1 1.015 -> **C2 at gen 28, score 0.998, pass both** (HIT). The pinned
engine's hill-climb scores the search half only; this is why 900k generations of engines never
got there.

## DEFECT FOUND in the pinned grading.py (needs a D-number; not edited here)

`grading.sealed_rule` computes `S`, `law_alone` and `null_S` with `ms = {k: fmask(tab,k)}` —
the FULL family masks — not `masks[k] & split` (the sealed third). FROZEN_CRITERIA §4 says the
sealed quantity is scored **on the sealed rows** (three times: (B) "applied to the sealed
rows", (C) "scored on the sealed rows", (D) "on the sealed rows"); the grading.py docstring
says the same; and the v2 engine (`click/click_engine_v2.py` line 371) scored `subset(...,
'sealed')`. Consequence: every v3 hall entry's `sealed`/`null_sealed` is a full-mask number
(search rows in-sample), not the sealed-third number.

Both readings pass for C1 and C2 (recomputed with `masks & split`):

| candidate/footing | sealed-row S | law | family-mean | null (sealed-row) | pass |
|---|---|---|---|---|---|
| C1 canonical | 0.7428 | 0.8867 | 0.7986 | 3.0028 | T T T T |
| C1 alt | 0.6444 | 0.8271 | 0.8077 | 0.9288 | T T T T |
| C2 canonical | 0.7144 | 0.8867 | 0.7986 | 3.0028 | T T T T |
| C2 alt | 0.6359 | 0.8271 | 0.8077 | 0.9288 | T T T T |

So the click candidate does not depend on which reading is adjudicated. The defect must still be
logged (audit rule: a defect in the machine gets a D-number and a re-grade; the pinned files
themselves stay untouched here).

## Status

- CLICK CANDIDATE 1 (C1) and 2 (C2); 0 gate words moved; G11a stays FAILS / universal no-go
  unless the owner re-registers.
- v20 (both keys from v8 state, both pops = 200 mutants of C2, rng 20261243) and v21
  (G11a|alt-only, pop = 200 mutants of C2, rng 20261244) launched 09:42 EST (pids 36819 /
  36842), resumed gen 927,903; run_config written. 26 engines live.
- Defect note: grading.py `ms = {k: masks[k]}` in `sealed_rule` (full family masks) vs
  FROZEN_CRITERIA §4 "on the sealed rows"; all v3 hall "sealed" numbers are full-mask numbers;
  both readings pass C1 and C2. Needs a D-number / re-grade decision by the owner; pinned
  files untouched.
