# FROZEN_CRITERIA — QW10_G15_SIGMA

Lane `QW10_G15_SIGMA`, qwen_4_push wave 2026-12-12. Frozen **before** any script, number, `.out`,
`.json` or twin output exists in this folder; committed **alone**. Nothing here is revised after a
number is seen; a revision would be a new dated file. **Adopts nothing; changes no gate word.**
`kappa = 1/2`, the share `5.41` and `L*` are **FITTED**. Footings are never pooled; every number
below is per footing.

## 1 · The frozen question

`QW9_G15_DR4_LANDING` closed with G15's PASS branch **NOT REACHED — UNREACHABLE AT ANY N** at the
filed `gamma_hat`, because the `sigma_b` a PASS would need is `0.007966667` canonical /
`0.011400000` alt, **below** the record's frozen systematic floor `sigma_sys(b) >= 0.020`
(A3(b)/O12). This lane attacks that floor.

> **The question.** Recompute the DR4 `gamma_hat` systematic budget from **its own committed
> components** — the ladder object `0.04124999999999912` / `0.02999999999999936` — and decide
> whether any component is **double-counted**, **mis-scaled**, or **legitimately reducible**. The
> arithmetic target for a PASS at the filed `gamma_hat` is `sigma_b <= 0.007966667` canonical /
> `0.011400000` alt. If an admissible reduction brings `sigma_sys(b)` to or below that target on at
> least one footing, recompute `z_A` and grade; if not, close **FLOOR-IRREDUCIBLE** with the exact
> component table.

No catalogue is re-fitted and no pipeline is re-run in this lane: the audit is of the **committed
budget's arithmetic**, and every input is a committed record object. This is a stated boundary, not
an omission (`DEPARTURES.md` D1).

## 2 · The audit object (read-only, committed)

| object | file (repo-relative) | sha256 (first 16) | commit pin |
|---|---|---|---|
| the ladder object | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/sigma_sys_dr4.json` | `fcf81c89b0378d97` | `8dd8f50f84` |
| the scorer / rule | `dr4_push_2026_11_05/DP3_release_day/dr4_outcome_map.py` | `f5df0243fa7d4b56` | `7b3d933e3f` |
| the ladder recipe | `dr4_push_2026_11_05/DP3_release_day/dp3_sigma_sys.py` | `5fc753c0e24d502b` | `cdd71a3246` |
| the floor's source | `prep_2026/gaia_dr4_prep/PREREGISTRATION_DR4.md` (§1.5) | `20677265fdace8e1` | `a553a4a663` |
| A2/A3 (the σ_sys ruling) | `prep_2026/gaia_dr4_prep/NOTE_2026-10-22_FORK_SCORING_PRE_DR4.md` | `e25be2cf54bdd933` | `3d82af0a7e` |
| the estimator | `prep_2026/gaia_dr4_prep/wide_binary_pipeline.py` | `7c884e0e0a4cb9cb` | `2a18b570e8` |
| the stage-a information call | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/O12r.out` | `124f8aeab7a9e92f` | `8dd8f50f84` |
| the registered pipeline log | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/pipeline_dr4.log` | `4ff43eba1e320515` | `f099fe2f8c` |
| G15's row | `closure_2026_12_08/PRX1_open_row_preregistration/PREREG_OPEN_ROWS.md` | `c0e888f2fb0a6a6c` | `c80879dc2c` |
| the sheet | `closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md` | `be91a6b44a6c9441` | `e2ea58155d` |
| QW9's result | `qwen_4_push/AGENTS_2026_12_12/QW9_G15_DR4_LANDING/REPORT.md` | — | `1d81ca21df` |

**The filed values the audit starts from** (`sigma_sys_dr4.json`): `b = 0.04124999999999912` /
`0.02999999999999936`; `spread = 0.08249999999999824` / `0.05999999999999872`; `base_gamma =
1.1399999999999948` / `1.1524999999999945`; `base_sigma_fit = 0.04874999999999896` /
`0.046249999999999014`; shifts `V1 (R_chance < 0.001) = +0.08249999999999824` /
`+0.05999999999999872`, `V2 (sep 3–20 kAU) = +0.027499999999999414` / `+0.03249999999999931`,
`V3 NSS-off single-seed = −0.03249999999999931` / `−0.02999999999999936`; seed-mean entry
`1.1417999999999948` / `1.1578499999999945` (`Delta_bar = +0.001800000000000006` /
`+0.005349999999999997`, SE `0.0022235290941773284` / `0.0020152606556483135`); `b_single_seed =
0.057499999999998774` / `0.04499999999999904`; `a = 0.020`; `e = 0.019237398472766138` /
`0.013817913720360397`; `g2 = 0.02216990983204` / `0.021937857868149686`; `sigma_build =
0.009565819461017647` / `0.009014965770491705`. The label's own inputs (`pipeline_dr4.log`, quoted
by QW9 and QW6): `gamma_hat = 1.1375 / 1.1575`, `sigma_fit = 0.0475 / 0.0487`, `k = 3`, anchors
`1.1614 / 1.1917`, gate ceilings `0.048 / 0.058`, `Newton = 1.000`.

**The rule, copied not reinterpreted** (`dr4_outcome_map.py: sigma_b_from_ladder`):

    (b) = max(0.020, 1/2 x (max - min) over {base, V1, V2, V3 seed-mean})
    sigma_b = sqrt(sigma_fit^2 + sigma_sys(b)^2)
    PASS (LAW_FIRST_EXCLUDED) iff (anchor - gamma_hat) >= 3 sigma_b

**The floor's source** (`PREREGISTRATION_DR4.md` §1.5, quoted): `sigma_sys = 0.02` (frozen
allowance), *"covering: eccentricity-model mismatch ±0.015 …, a0-footing spread ≤ 0.005, residual
shape/g_ext dependence"*; and A2's itemised quadrature budget `(f)` names `ecc 0.015, footing
0.005, shape 0.0373`. A3 fixes `(b)` as the primary definition, `(a)`, `(e)`, `(g2)` as robustness
checks, `(c)`, `(d)`, `(f)` as context only.

## 3 · The arithmetic, fixed before the run

- **The PASS targets.** `t_c = (1.1614 − 1.1375)/3 = 0.007966666666667`; `t_a = (1.1917 −
  1.1575)/3 = 0.011400000000000`. A PASS at the filed `gamma_hat` at **any** `N` requires
  `sigma_sys(b) <= t` on at least one footing (since `sigma_b >= sigma_sys(b)` identically).
- **The floor.** `0.020` is the frozen allowance of §1.5 and the `max()` of `(b)`; it is also
  definition `(a)`. It is **not** a lower bound on every filed definition — `(e)` sits below it —
  and it is **not** necessarily the term that sets today's `(b)`.
- **The double-count candidate.** `sigma_fit` carries the base fit's statistical error at weight 1;
  the half-spread carries the same fit inside `(max − min)` at weight `1/4`. Whether that `1/4`
  term may be subtracted depends on the covariance between the base and the rung fits.
- **The rung structure.** `V1` keeps `6,599` of the `7,416` base pairs and `V2` keeps `4,994`; both
  are **post-filter subsamples** of the base (nested), hence positively correlated. `V3` is a
  separate NSS-off catalogue.

## 4 · The pre-registered audit tests

| id | test | bar / rule |
|---|---|---|
| A1 | recompute `(b)`, `(e)`, `(g2)` from the committed components | exact (`1e-15`; equality reported) |
| A2 | endpoint decomposition: which entry attains `max`, which `min`; is `(b) = 1/2 (V1 − base)`? | exact |
| A3 | floor activity: `(b) − 0.020`; recompute `(b)` with `max()` removed | printed, exact |
| A4 | the reductions already applied: single-seed → seed-mean, `V6` included/excluded (quoted `O12r.out`) | printed with direction and size |
| A5 | the double-count test (the only test that can lower `(b)`): `b_indep = sqrt(b^2 − (sigma0^2 + sigma1^2)/4)` (independence) and `b_nested = sqrt(b^2 − (sigma1^2 − sigma0^2)/4)` (nested, `Cov = sigma0^2`); shift significance under the three covariance readings | independence admissible **only if** the rung is disjoint from the base — it is not; `b_nested` is the admissible bound, `b_indep` printed as a bound only |
| A6 | floor decomposition: linear `0.015 + 0.005 = 0.020`, quadrature `0.0158113883`; strike the cross-footing `0.005` (footings never pooled) → `0.015`; both against `t_c`, `t_a` | exact |
| A7 | the filed-definition table `(a)`, `(b)`, `(e)`, `(g2)`, and `(c)`/`(d)`/`(f)` quoted; the **smallest** filed systematic against the targets | exact / quoted |
| A8 | scenario table S0–S7 (§5) with `sigma_sys`, `sigma_b`, `z_A`, PASS-reachable-at-any-`N`, pairs needed | exact |
| A9 | PASS-target identity and the reachability algebra: `t = (A − gamma_hat)/3`; pairs factor `(sigma_fit/t)^2` at `sigma_sys = 0`; the any-`N` condition `sigma_sys <= t` | exact |

**A5's admissibility rule, fixed here:** a statistical subtraction from `(b)` is admissible only for
a variance **demonstrably counted twice**, and only with the covariance the rung structure permits.
Because `V1` and `V2` are nested subsamples, the independence form `(sigma0^2 + sigma1^2)` is
**not** the permitted covariance; the permitted upper bound on the removable variance is
`sigma1^2 − sigma0^2` (equal per-pair weights, `Cov = sigma0^2`). The independence form is computed
and printed **as a bound**, never used to claim a reduction.

## 5 · The word — exact definitions

**The lane word is one of two, read from the audit table:**

- **`FLOOR-REDUCIBLE`** — at least one correction **admitted by A5/A6** (a demonstrably
  double-counted variance removed under the permitted covariance, or the cross-footing `0.005`
  struck) brings `sigma_sys(b)` to or below the PASS target `t_c` or `t_a` on at least one footing.
  Beside the word: the corrected `sigma_sys(b)`, `sigma_b`, `z_A`, the scenario, and the pair
  factor needed.
- **`FLOOR-IRREDUCIBLE`** — no such correction does. Beside the word: the exact component table,
  the **largest admissible** reduction, and the **maximal conceivable** bound (which may admit the
  inadmissible independence form and a floor struck to `0.015`, printed as a bound only).

**The scenario table, fixed here (S0–S7), per footing:**

| id | scenario | `sigma_sys(b)` |
|---|---|---|
| S0 | filed | `(b)` |
| S1 | drop `V1` (the largest rung) | `max(0.020, 1/2 (V2 − base))` |
| S2 | drop the `max(0.020, ·)` floor only | `1/2 (max − min)` |
| S3 | drop `V1` **and** the floor | `1/2 (V2 − base)` |
| S4 | nested-compatible de-noise | `b_nested` |
| S5 | independence de-noise, floor at `0.020` | `max(0.020, b_indep)` |
| S6 | independence de-noise **and** floor struck to `0.015` | `max(0.015, b_indep)` |
| S7 | zero systematic | `0.0` |

In every scenario the lane also prints `sigma_b`, `z_A`, whether a PASS is reachable at any `N`
(`sigma_sys <= t`), and the pairs needed when it is. **The filed label and the G15 row word are
reported unchanged**; this lane issues no gate word.

## 6 · Controls (each must PASS) and twins (each must FAIL on content, exit 1)

| id | control | bar |
|---|---|---|
| C1 | `(b)` rebuilt from `base_gamma`, the shifts and the seed-mean entry | exact `0.0` on both footings |
| C2 | `sigma_b`, the four edges, `z_N`, `z_A` from the filed inputs | exact `0.0` |
| C3 | the record's `dr4_outcome_map.py` run unchanged with the filed `--sigma-json` | floats `1e-12`, words exact |
| C4 | `dr4_outcome_map.py --self-test` exit 0; `DP3_MUTATE=1` exit 1 | exit codes |
| C5 | the five sha256 pins of §2 | exact |
| C6 | `PREREGISTRATION_DR4.md` §1.5 parsed for `0.02`, `0.015`, `0.005`; linear and quadrature arithmetic | exact text + arithmetic |
| C7 | endpoint identity: `max = V1`, `min = base`, `(b) = 1/2 (V1 − base)` | exact |
| C8 | `t = (A − gamma_hat)/3` on both footings | `1e-15` |
| C9 | every filed definition `(a)`, `(b)`, `(e)`, `(g2)` is above `t` on its own footing; the smallest filed systematic named | exact |
| C10 | `(e)` (delete-one jackknife) and `(g2)` recomputed from the committed components | exact `0.0` |

| twin | false assertion that must fail |
|---|---|
| T1 | "`sigma_sys(b)` **is** the `0.020` floor (`(b) = 0.020`)" |
| T2 | "removing the `max(0.020, ·)` floor lowers `sigma_sys(b)` today" |
| T3 | "the `V1` rung shift is within `1 sigma_fit` on both footings" |
| T4 | "the ladder half-spread is pure statistical noise, i.e. it de-noises to `0` on both footings" |
| T5 | "striking the cross-footing `0.005` brings the floor below the canonical PASS target" |
| T6 | "some correction admitted by A5/A6 lifts `z_A` to `>= 3`" |
| T7 | "a PASS is reachable at any `N` after the maximal conceivable correction" |
| T8 | "the smallest filed systematic (`e`) is below the PASS target on canonical" |

A twin that passes means these criteria are wrong: it is stated in `DEPARTURES.md` **first** and the
word is not claimed.

## 7 · Failure and honesty rules

1. **Any control fails**: the affected section is `NOT EVALUABLE` and its word is not claimed.
2. **The committed ladder object does not reproduce** (A1): the discrepancy is printed, not
   repaired; the word is not claimed on a repaired number.
3. No number is reported without its script, its captured `.out` and its input label. No network.
   No file is deleted. Footings are never pooled. No fabricated numbers.
4. The floor, the anchors, `k`, the gate ceiling, the guard and `(b)` are the record's; this lane
   changes none of them and adopts no new definition.
5. The record's own numbers are quoted with their file and pin; the lane's numbers are recomputed
   from the committed components and printed to full precision.

## 8 · What this lane does NOT do

- It does not create, read or simulate D15, and does not read any catalogue as a fresh sample.
- It does not re-run the pipeline, re-fit any rung, or choose a kernel, an anchor or a band.
- It does not re-grade G15 or G2; it does not change any gate word or the adopted tally.
- It does not adopt a new `sigma_sys` definition. The `(a)`/`(e)`/`(g2)` comparison is information
  only; `(b)` stays the primary.
- It does not pool footings, average them, or transfer a canonical number to alt.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
