# QW9_G15_DR4_LANDING — REPORT

Lane `QW9_G15_DR4_LANDING`, qwen_4_push wave 2026-12-12. Criteria `FROZEN_CRITERIA.md`, committed **alone**
as `f3ca248a31` before this folder held any script, number, `.out` or results JSON. Run:
`python3 -B qw9_land.py derive` → `qw9_land.out` + `QW9_G15_DR4_LANDING_results.json` (exit 0, total wall 58.0 s;
the pipeline subprocess 57.8 s in the committed run, 43.7-104.2 s across this lane's runs on the shared box;
`/usr/bin/python3` 3.9.6, numpy 1.26.2). Twins `python3 -B qw9_land.py twin
T1…T7`, each exit 1. **Information only: adopts nothing; changes no gate word.** `kappa = 1/2`, the share
`5.41` and `L*` are **FITTED**. Footings never pooled; every number below is per footing.

---

## 1 · The word

**WORD: `UNDECIDED`.**
**G15's PASS branch: NOT REACHED — `UNREACHABLE AT ANY N` on both footings at the record's own measured
`gamma_hat`.**

The registered 7,416-pair DR4 catalogue, run through the record's own unmodified pipeline and its own
unmodified scorer, returns the filed label **`UNDECIDED` on both footings** (`z_A = +0.380 / +0.598` against a
3-sigma line). The PASS branch needs `(A - gamma_hat)/sigma_b >= 3`; today's shortfall is **2.620099 /
2.402084 `sigma_b`**, and at today's central value **no sample size can close it**: the `sigma_b` a PASS would
need is `0.007966667 / 0.011400000`, both **below** the record's own frozen systematic floor
`sigma_sys(b) >= 0.020` (A3(b)/O12). The largest `z_A` attainable at any `N` is **1.195 / 1.710**.

So G15 reads on existing data what the sheet already says it reads — **CANNOT BE DECIDED WITH DATA IN HAND** —
and this lane adds the reason it cannot be otherwise at this central value, the exact distance, and what would
have to move.

**The Newton-side number re-derives exactly:** `gamma_v - 1 = (1/2)(s/L*)^2 = 8.161142016417e-06` at
`s = 20 kAU`, `L* = 24 pc` (C6's four committed cells reproduced to `0.0` relative), **`7.521308482330e-06` at
the record's FITTED `L* = 25 pc`**. And a datum sitting exactly on that prediction would read **`UNDECIDED` on
the canonical footing and `LAW_FIRST_EXCLUDED` (PASSES) on the alt footing** — the two footings' PASS edges sit
on opposite sides of Newton (D4).

---

## 2 · Q1 — the registered label on the record's own catalogue

**The inputs, checked before use.** Catalogue `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/wide_binaries_dr4.csv`,
**7,416 pair rows**, sha256 `43badf73…27b3` (the frozen hash); pipeline
`prep_2026/gaia_dr4_prep/wide_binary_pipeline.py`, sha256 `7c884e0e…07c9` (the `7c884e0e…` hash PREREG §2(b)
freezes); scorer `dr4_push_2026_11_05/DP3_release_day/dr4_outcome_map.py`, sha256 `f5df0243…1a749`. All three
match (C5).

**The record's own pipeline, unmodified, `--catalog` only, seed 20261216, `NM = 3,000,000`:** exit 0, pipeline
self-test PASS, wall 44.0 s, stdout captured verbatim in `qw9_pipeline.out`. It prints

| footing | `gamma_hat` | `sigma_fit` | bins | `chi2/bin` | `kappa` | filed | `|d|` |
|---|---|---|---|---|---|---|
| canonical | **1.1375** | **0.0475** | 6 | 1.16 | 0.9932 | `1.1375 ± 0.0475` | **0.00e+00** |
| alt | **1.1575** | **0.0487** | 7 | 0.39 | 0.9872 | `1.1575 ± 0.0487` | **0.00e+00** |

(C2 PASS, exact.) With the **filed** `sigma_sys(b)` — `0.04124999999999912` / `0.02999999999999936`, the
frozen ladder object — the label is:

| cell | canonical | alt |
|---|---|---|
| `gamma_hat` | `1.1375` | `1.1575` |
| `sigma_fit` | `0.0475` | `0.0487` |
| `sigma_sys(b)` | `0.04124999999999912` | `0.02999999999999936` |
| **`sigma_b`** | **`0.06291114766081`** | **`0.05719868879616`** |
| gate `sigma_sys(b) <` | `0.048` PASS | `0.058` PASS |
| `edge_lf = A - 3 sigma_b` | `0.9726665570` | `1.0201039336` |
| `edge_sc = 1 + 3 sigma_b` | `1.1887334430` | `1.1715960664` |
| `edge_subNewton = 1 - 3 sigma_b` | `0.8112665570` | `0.8284039336` |
| `z_N = (g-1)/sigma_b` | **`+2.185622`** | **`+2.753560`** |
| `z_A = (A-g)/sigma_b` | **`+0.379901`** | **`+0.597916`** |
| robustness (a)/(e)/(g2) | `UNDECIDED / UNDECIDED / UNDECIDED` | `UNDECIDED / SCREENED_EXCLUDED / UNDECIDED` |
| **label** | **`UNDECIDED`** | **`UNDECIDED`** |

This is the filed cell to `0.00e+00` on every float and exact on every word (C1), and the record's own scorer
run unchanged returns the same words and the same floats (C3; scorer `--self-test` 20/20 exit 0, `DP3_MUTATE=1`
exit 1 — C4). **`z_N = +2.19 / +2.75` and `z_A = +0.38 / +0.60` are reproduced, not re-derived.**

---

## 3 · Q2 — is G15's PASS branch reached? No, and not at any `N` at this `gamma_hat`

The PASS branch is `LAW_FIRST_EXCLUDED`: `(A - gamma_hat) >= 3 sigma_b`, `A = 1.1614 / 1.1917`, `k = 3`.

| quantity | canonical | alt |
|---|---|---|
| PASS edge `A - 3 sigma_b` | `0.9726665570` | `1.0201039336` |
| today's `gamma_hat - edge` | **`+0.1648334430`** | **`+0.1373960664`** |
| `z_A` today | `+0.379901` | `+0.597916` |
| **shortfall to 3 sigma_b** | **`2.620099 sigma_b`** | **`2.402084 sigma_b`** |
| `sigma_b` a PASS would need: `(A-g)/3` | **`0.007966666667`** | **`0.011400000000`** |
| frozen `sigma_sys(b)` floor (A3(b)/O12) | `0.020` | `0.020` |
| **largest `z_A` at any `N` = `(A-g)/0.020`** | **`1.195000`** | **`1.710000`** |
| `gamma_hat` needed at the floor: `A - 0.060` | `1.1014` (lower by `0.0361 = 0.760 sigma_fit`) | `1.1317` (lower by `0.0258 = 0.530 sigma_fit`) |
| **reachable at any `N`?** | **NO** — the needed `sigma_b` is below the floor | **NO** — the needed `sigma_b` is below the floor |

The bound is the frozen criteria's own: `sigma_sys(b) = max(0.020, 1/2 spread)` identically, so
`sigma_b >= 0.020` at any pair count and `z_A <= (A - gamma_hat)/0.020`. **At the record's measured central
value the PASS branch is unreachable on both footings**, by `2.62 / 2.40 sigma_b` today and by the floor at any
`N`. The hypothesis set is printed: `sigma_fit -> 0` (`sigma_fit ~ N^(-1/2)`, PREREG's assumption) and
`sigma_sys(b)` at its frozen floor (D7).

**It is not structurally dead — it is dead at this central value, and the two footings differ.**

| beside (information) | canonical | alt |
|---|---|---|
| if the truth were **Newton** (`g = 1`): `sigma_b <= (A-1)/3` | `0.0538`, not met today (`0.0629`) → `sigma_fit 0.034538`, **1.891x pairs = 14,027** | `0.0639` — **MET TODAY** (needed `sigma_fit 0.056420 > 0.0487`) |
| if a label is wanted **wherever `gamma_hat` lands**: `sigma_b <= (A-1)/6` | `0.0269`; impossible at today's `sigma_sys(b)=0.04125` — the systematic itself must fall below `0.0269` | `0.03195`; `sigma_sys(b)` already below, `sigma_fit` needed `0.010991` → **19.633x pairs (145,597)** |

These reproduce PREREG §2(b)'s own table (`0.0538 / 0.0639`, `0.0269 / 0.0320`, and its "about 1.9 x" /
"about 19.6 x" — C9 PASS on all ten `sigma` cells and all four pair factors).

**Anchor variants (INFORMATION ONLY; the registered anchor stays `1.1614 / 1.1917`).** At the filed `sigma_b`:

| anchor object (source) | `z_A` can | `z_A` alt | `sigma_b` needed (can/alt) | any-`N` (can/alt) |
|---|---|---|---|---|
| **registered Arm A floor `1.1614 / 1.1917`** (PREREG §2) | `+0.3799` | `+0.5979` | `0.007967 / 0.011400` | no / no |
| K-AQUAL band floor `1.161400 / 1.189200` (QW8_BAND_TOP §1) | `+0.3799` | `+0.5542` | `0.007967 / 0.010567` | no / no |
| K-AQUAL band top `1.181400 / 1.224200` (QW8_BAND_TOP §1) | `+0.6978` | `+1.1661` | `0.014633 / 0.022233` | no / **yes** |
| K-AQUAL asymptote `1.177377080 / 1.212800198` (QW8_BAND_TOP) | `+0.6339` | `+0.9668` | `0.013292 / 0.018433` | no / no |
| K-ROUTEA asymptote `1.153673808 / 1.190797893` (QW8_DR4_KERNEL §3) | `+0.2571` | `+0.5821` | `0.005391 / 0.011099` | no / no |
| a0-line asymptote `1.097505438 / 1.119849231` (QW8_DR4_KERNEL §3) | `-0.6357` | `-0.6582` | negative | no / no |

**No recorded anchor object reaches `z_A = 3`** at the filed `sigma_b`; the largest is the K-AQUAL band top's
`+1.166` alt, which is above the `0.020` floor (`0.022233`) and so would be reachable at larger `N` **only if
`sigma_sys(b)` itself fell below `0.022233`** — at today's `0.030` no finite `sigma_fit` reaches it. In the
a0-line kernel `z_A` is **negative** (the data sit above the law), so there the law-first branch cannot fire at
all. That is the QW8 kernel story seen from the gate's side; this lane adopts no kernel and no anchor.

---

## 4 · Q3 — the Newton-side number re-derived, and what a datum on it would read

The record's number is the CFG740 isolated hedgehog (`D7d`/C6 C1): **`gamma_v - 1 = (1/2)(s/L*)^2`** with
`s = 20 kAU = 20e3 × 1.495978707e11 m` and the record's `PC = 3.0857e16 m`.

| `L*` (pc) | `iso = (1/2)(s/L*)^2` | C6 `CFG740_isolated` | rel | note |
|---|---|---|---|---|
| **24** | **`8.161142016417e-06`** | `8.161142016416764e-06` | `0.0` | **the record's `8.1e-6`** |
| **25** | **`7.521308482330e-06`** | — | — | **the record's FITTED `L*`** (`-7.840 %`) |
| 50 | `1.880327120582e-06` | `1.880327120582423e-06` | `0.0` | C6's second grid point |
| 90 | `5.803478767230e-07` | `5.803478767229699e-07` | `0.0` | C6's third grid point |

(C6 PASS, bar `1e-12` relative, four committed cells; the object is footing-independent because it depends on
`r/L*` only — the committed 24-pc value is identical on both footings.) C6's **Route F full-field** values at
24 pc are `8.1180 / 8.1083 / 8.1039 / 8.0984e-6` canonical and `8.1209 / 8.1134 / 8.1095 / 8.1045e-6` alt, so
`8.1e-6` is the correct 2-s.f. rendering of the whole family; the isolated formula reproduces it exactly.

**What label would a datum sitting exactly on that prediction read** (filed `sigma_b`, registered anchors)?

| `L*` | canonical | alt |
|---|---|---|
| 24 pc (`g = 1.000008161142`) | **`UNDECIDED`**, `z_A = +2.565393` | **`LAW_FIRST_EXCLUDED`**, `z_A = +3.351333` |
| 25 pc (`g = 1.000007521308`) | **`UNDECIDED`**, `z_A = +2.565404` | **`LAW_FIRST_EXCLUDED`**, `z_A = +3.351344` |

The canonical PASS edge is `0.434477 sigma_b` **below** Newton; the alt edge is `0.351475 sigma_b` **above** it.
So **a perfect Newton-side measurement would not reach G15's PASS branch on the canonical footing** — it would
read `UNDECIDED` at `z_A = 2.57` — while on the alt footing it would. That asymmetry is the frozen criterion's
own (different anchors and `sigma_b`), is stated nowhere in the record, and is recorded as D4. This is the one
place where the re-derived `8.1e-6` changes the reading of the row rather than merely confirming it.

---

## 5 · Controls and twins

| id | control | number | verdict |
|---|---|---|---|
| C1 | filed label reproduced from the filed inputs | `max|d| = 0.00e+00` on `sigma_b`, 4 edges, `z_N`, `z_A`; words + robustness exact | **PASS** |
| C2 | the record's fits reproduced by the unmodified pipeline | `1.1375 ± 0.0475` / `1.1575 ± 0.0487`, `|d| = 0.00e+00` | **PASS** |
| C3 | this lane's label function == `dr4_outcome_map.py` run unchanged | `max|d| = 0.00e+00`, words exact | **PASS** |
| C4 | `dr4_outcome_map.py --self-test` exit 0; `DP3_MUTATE=1` exit 1 | `20/20` checks; exit `0` / `1` | **PASS** |
| C5 | catalogue rows + sha256, pipeline sha256, scorer sha256 | `7416`; `43badf73…`, `7c884e0e…`, `f5df0243…` all match | **PASS** |
| C6 | `iso(20 kAU, L*)` vs C6's committed `CFG740_isolated`, 24 / 50 / 90 pc | `rel = 0.0` at all three | **PASS** |
| C7 | `sigma_sys(b)` rebuilt from the record's ladder by A3(b)/O12 | `0.041250000000 / 0.030000000000`, `d = 0.0` (run-1 reading failed — **D1**) | **PASS** |
| C8 | `sigma_b^2 = sigma_fit^2 + sigma_sys^2`; `z_N`, `z_A` identities | `0.00e+00` | **PASS** |
| C9 | this lane's algebra vs PREREG §2(b)'s own table (10 `sigma` cells + 4 pair factors) | all within `5e-4` / `0.1` | **PASS** |

**Twins — 7 of 7 bite on content** (each exit 1; captures in `twins/T#.out`, codes in
`twins/exit_codes.txt`):

| twin | false assertion | what the run prints |
|---|---|---|
| T1 | the registered DR4 label is `LAW_FIRST_EXCLUDED` (G15 PASSES) | labels `UNDECIDED / UNDECIDED`; `z_A +0.3799 / +0.5979` |
| T2 | the PASS branch is reached at today's `sigma_b` (`z_A >= 3`) | `+0.379901 / +0.597916`; shortfall `2.620099 / 2.402084` |
| T3 | the `sigma_b` needed for a law-first label is **above** the `0.020` floor | `0.007967 / 0.011400` — both **below** |
| T4 | a datum on the Newton-side prediction reads PASS on **both** footings | canonical `UNDECIDED`, alt `LAW_FIRST_EXCLUDED` |
| T5 | the Newton-side number is `L*`-independent to 10 % | `8.161142e-6` vs `1.880327e-6` — `(50/24)^2 = 4.34x` |
| T6 | the catalogue's `g` sits below the law-first edge | `1.1375 > 0.9727`, `1.1575 > 1.0201` |
| T7 | the K-AQUAL band **top** raises `z_A` past 3 | `+0.6978` canonical, `+1.1661` alt |

No twin passed, so the criteria are not wrong on that test (D1 is a control-implementation defect, found and
disclosed, not a criteria failure).

---

## 6 · What the word does and does not say

**Does say.** On the record's own 7,416-pair DR4 catalogue the registered G15 label is `UNDECIDED` on both
footings, reproduced to `0.00e+00` from a fresh run of the record's own pipeline and its own scorer. G15's PASS
branch is **not reached**: the data sit `2.620099 / 2.402084 sigma_b` short of the 3-sigma law-first line, and no
sample size would reach it **at the measured central value**, because the `sigma_b` required
(`0.007966667 / 0.011400000`) lies below the record's own frozen systematic floor of `0.020`. The Newton-side
number re-derives as `(1/2)(s/L*)^2`: `8.161142016417e-06` at `L* = 24 pc`, `7.521308482330e-06` at the fitted
`25 pc`; a datum on it would read `UNDECIDED` canonical, `LAW_FIRST_EXCLUDED` alt.

**Does not say** G15 FAILS. The FAIL branch (`SCREENED_EXCLUDED`) needs `gamma_hat >= 1 + 3 sigma_b = 1.1887 /
1.1716`; today's `1.1375 / 1.1575` are `2.19 / 2.75 sigma_b` above Newton but do not reach it (the alt cell's
margin is `0.0141 = 0.246 sigma_b`, the one live edge in the whole object). `UNDECIDED` is neither survival nor
exclusion, and the row's word stays `CANNOT BE DECIDED WITH DATA IN HAND`.

**Does not say** the record's `8.1e-6` is wrong: it is reproduced exactly at its own evaluation point. It says
the record's evaluation point is `L* = 24 pc` while the record's fitted `L*` is `25 pc` (D3), and that this
`6.4e-7` difference is immaterial here.

**Does not say** which anchor or kernel the record should use. The anchor variants are printed as information;
the registered anchor is `1.1614 / 1.1917` and no variant was substituted into the word.

**Does not say** D15 can be dispensed with. It cannot: the row's decider is a post-DR4 sample, and this lane had
none (D2).

---

## 7 · Remaining open steps, named

1. **D15, the post-DR4 sample (DR5).** The only object that can move G15. Its label is read by
   `dr4_outcome_map.py` unchanged with the same anchors and `k = 3`.
2. **The systematic floor is the binding constraint at today's central value.** `sigma_sys(b) >= 0.020` makes
   the PASS branch unreachable at `gamma_hat = 1.1375 / 1.1575` at any `N`. Reaching it needs **either**
   `gamma_hat <= 1.1014` (canonical, `0.76 sigma_fit` below today) / `<= 1.1317` (alt, `0.53 sigma_fit` below),
   **or** a decision to lower the `0.020` floor — a criteria change, not a data change, and not this lane's.
3. **If the truth is Newton, the canonical footing needs about `1.891x` pairs** (`sigma_fit 0.034538` at
   today's `sigma_sys(b)` = `14,027` pairs); the alt footing already carries the needed `sigma_b`
   (`0.0639 > 0.0572`). So in that case the binding input is the error budget on canonical and the central
   value on alt — while at today's measured central value the binding input is the central value on both.
4. **A label *wherever* `gamma_hat` lands** needs `sigma_b <= (A-1)/6` = `0.0269 / 0.03195`; on canonical that is
   below today's `sigma_sys(b)` (`0.04125`), so the systematic itself must come down; on alt it is `19.633x`
   pairs (`145,597`). PREREG's own table, reproduced.
5. **The `8.1e-6` evaluation point** (`L* = 24` vs the fitted `25 pc`) and **the K4 law-form fork / the v3s
   identification** of that screened number (D3, D9) — record decisions, not computed here.
6. **The `sigma_sys(b)` 50-seed NSS-off sweep** was not re-run (D5); `(b)` is taken as filed, with the ladder
   reproduction as C7.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
