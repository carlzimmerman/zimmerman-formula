# QW10_G15_SIGMA — REPORT

Lane `QW10_G15_SIGMA`, qwen_4_push wave 2026-12-12. Criteria `FROZEN_CRITERIA.md`, committed **alone**
as `0175e8b9d5` before this folder held any script, number, `.out`, `.json` or twin output. Run:
`python3 -B qwen_4_push/AGENTS_2026_12_12/QW10_G15_SIGMA/qw10_audit.py audit` → `qw10_audit.out` +
`QW10_G15_SIGMA_results.json` (exit 0); controls `… controls` → `qw10_controls.out` (10/10, exit 0);
twins `… twin T1…T8` → `twins/T#.out`, each **exit 1**. `kappa = 1/2`; the share `5.41` and `L*` are
**FITTED**. Footings never pooled; every number is per footing. **Information only: adopts nothing;
changes no gate word.** No network; no catalogue was re-fitted in this lane (`DEPARTURES.md` D1).

---

## 1 · The word

**WORD: `FLOOR-IRREDUCIBLE`.**

The DR4 `(b)` budget is not a floor-plus-ladder sum in which the floor binds. It is **exactly one rung**:

| quantity | canonical | alt |
|---|---|---|
| filed `(b)` (`sigma_sys(b)`) | **`0.04124999999999912`** | **`0.02999999999999936`** |
| `= 1/2 ×` the `R_chance < 0.001` shift | `1/2 × +0.08249999999999824` | `1/2 × +0.05999999999999872` |
| `(b) − 0.020` | **`+0.02124999999999912`** | **`+0.00999999999999936`** |
| `(b)` with `max(0.020, ·)` removed | `0.04124999999999912` (**|d| = 0.0**) | `0.02999999999999936` (**|d| = 0.0**) |
| `(b) / 0.020` | `2.0625` | `1.500` |

The `0.020` floor is **inactive on both footings**: removing it changes `(b)` by exactly `0.0`. It is
also **not** the smallest filed systematic — the record's own `(e)` reads `0.019237398472766138` /
`0.013817913720360397`, below `0.020`. So the premise under attack is not the operative mechanism at
today's numbers; the ladder's largest rung is.

**The word's exact sense** (`FROZEN_CRITERIA.md` §5): `FLOOR-IRREDUCIBLE` means no correction this
audit admits brings `sigma_sys(b)` to or below the PASS target on either footing. It does **not** mean
no component of the budget can move: partial reductions exist and are printed below — the nested
de-noise removes `7.08 % / 17.79 %` of `(b)`, and the cross-footing `0.005` is strikable. They are
insufficient, not absent.

**No admissible correction reaches the PASS target** `t = 0.007966666666666677` /
`0.011400000000000002` (the `sigma_b` a PASS would need at the filed `gamma_hat`):

| correction | canonical `sigma_sys` | alt `sigma_sys` | vs target (can / alt) |
|---|---|---|---|
| filed | `0.04124999999999912` | `0.02999999999999936` | `5.178× / 2.632×` above |
| **largest admissible** (nested-covariance de-noise, A5; cross-footing `0.005` struck, A6) | **`0.03832937026615409`** | **`0.024661774571185544`** | **`4.811× / 2.163×` above** |
| **maximal conceivable** (independence de-noise — *inadmissible* — and floor struck to `0.015`) | **`0.01675885959723955`** | **`0.015`** | **`2.104× / 1.316×` above** |

The floor strike in the admissible row is admitted but **inactive**: `b_nested = 0.03832937026615409 /
0.024661774571185544` is still above `0.020`, so the correction that carries the number is the nested
de-noise alone. Only in the maximal-conceivable row does the struck floor (`0.015`) actually set the
alt value.

Even the maximal conceivable correction is still above the target on **both** footings, and at
`N → ∞` it reads **`SCREENED_EXCLUDED`** — a FAIL word — never `LAW_FIRST_EXCLUDED` (`§4`, S6).

**The exact component table** is `§2`; the scenario table is `§4`; the double count is `§3.2`.

**Beside the word — a stronger exact consequence (not a frozen test; `DEPARTURES.md` D2).** At the
filed central values the **lone** law-first interval for `sigma_b` is empty:

| footing | `(gamma_hat − 1)/3` | `(A − gamma_hat)/3` | non-empty? | `(A+1)/2` | `gamma_hat` |
|---|---|---|---|---|---|
| canonical | `0.045833333333333316` | `0.007966666666666677` | **NO** | `1.0807` | `1.1375` |
| alt | `0.05249999999999999` | `0.011400000000000002` | **NO** | `1.09585` | `1.1575` |

A lone `LAW_FIRST_EXCLUDED` needs `(gamma_hat − 1)/3 < sigma_b <= (A − gamma_hat)/3`, which is
non-empty only if `gamma_hat < (A + 1)/2`. Both filed values sit above their midpoints. Therefore
**no value of `sigma_b` — no floor, no systematic, no sample size — produces G15's PASS word at the
filed central values.** As `sigma_b` falls the label moves `UNDECIDED → SCREENED_EXCLUDED →
BOTH_EXCLUDED`, and both latter words are FAILS. Reducing the floor cannot buy a PASS; on the alt
footing the record's own filed `(e)` already crosses the screened edge (`sigma_b 0.05062237390308088`,
`z_N = 3.111`). This is an exact algebraic consequence of the frozen row semantics, printed beside
the frozen tests; it changes no word (`§5`, `§6`).

---

## 2 · The exact component table (A1–A3, A7)

**The ladder, per footing** (`sigma_sys_dr4.json`, pinned; the audit recomputes every entry from
`base_gamma` + the committed shifts):

| entry | canonical | alt | shift can | shift alt |
|---|---|---|---|---|
| `V0` base | `1.1399999999999948` | `1.1524999999999945` | — | — |
| `V1` `R_chance < 0.001` (N 6,599) | `1.222499999999993` | `1.2124999999999932` | **`+0.08249999999999824`** | **`+0.05999999999999872`** |
| `V2` sep 3–20 kAU (N 4,994) | `1.1674999999999942` | `1.1849999999999938` | `+0.027499999999999414` | `+0.03249999999999931` |
| `V3` NSS-off seed-mean | `1.1417999999999948` | `1.1578499999999945` | `+0.001800000000000006` | `+0.005349999999999997` |
| (`V3` single-seed, information) | `1.1074999999999955` | `1.1224999999999952` | `−0.03249999999999931` | `−0.02999999999999936` |
| **max / min** | **`V1` / `V0`** | **`V1` / `V0`** | | |
| **full spread** | **`0.08249999999999824`** | **`0.05999999999999872`** | | |
| **`(b) = max(0.020, ½ spread)`** | **`0.04124999999999912`** | **`0.02999999999999936`** | | |

`(b)` equals `0.5 × (V1 − V0)` to `|d| = 0.0` on both footings (A2, C7). The `V3` seed-mean entry
(`Delta_bar = +0.001800000000000006` / `+0.005349999999999997`, SE `0.0022235290941773284` /
`0.0020152606556483135`) is the record's filed NSS-off entry per OWNER_DECISION_2026-11-05c; it is not
the extreme on either footing.

**The other filed definitions, recomputed from the same entries** (A1, C10):

| definition | canonical | alt | note |
|---|---|---|---|
| `(a)` frozen allowance | `0.020` | `0.020` | the floor and the PREREG §1.5 allowance |
| `(b)` primary | `0.04124999999999912` | `0.02999999999999936` | max(0.020, ½ spread) |
| `(e)` delete-one jackknife | `0.019237398472766138` | `0.013817913720360397` | recomputed exactly, `|d| = 0.0` |
| `(g2)` `sqrt(0.020² + sigma_build²)` | `0.02216990983204` | `0.021937857868149686` | recomputed exactly, `|d| = 0.0` |
| `(c)` full spread (context) | `0.08249999999999824` | `0.05999999999999872` | quoted from the same object |
| `(d)` inter-group spread (context) | `0.174` | `0.174` | quoted, NOTE_2026-10-22 A2 |
| `(f)` itemised quadrature (context) | `0.085 / 0.099 / 0.131` | `0.070 / 0.086 / 0.122` | quoted, NOTE_2026-10-22 A2 (triples 0 / 0.05 / 0.10) |

**The label's own inputs** (`pipeline_dr4.log`, the registered fit): `gamma_hat = 1.1375` / `1.1575`,
`sigma_fit = 0.0475` / `0.0487`, anchors `1.1614` / `1.1917`, `k = 3`, gate `0.048 / 0.058`,
`Newton = 1.000`. Hence:

| quantity | canonical | alt |
|---|---|---|
| `sigma_b = sqrt(sigma_fit² + (b)²)` | **`0.06291114766080752`** | **`0.05719868879616002`** |
| `z_N = (gamma_hat − 1)/sigma_b` | `+2.1856221848208297` | `+2.753559623740424` |
| `z_A = (A − gamma_hat)/sigma_b` | **`+0.3799008743070394`** | **`+0.5979158040122066`** |
| label | **`UNDECIDED`** | **`UNDECIDED`** |

This is the filed cell, reproduced to `0.0` by the record's own scorer run unchanged (C3; its
`--self-test` 20/20 exit 0, `DP3_MUTATE=1` exit 1 — C4).

**Hypothesis set for every number in this table:** the committed ladder object
`sigma_sys_dr4.json` (`fcf81c89b0378d97`, the 1e6-master `dp3_sigma_sys.py` run); the registered
pipeline fit from `pipeline_dr4.log` (`4ff43eba1e320515`, the 3e6-master run); the frozen rule
`max(0.020, ½ spread)`; anchors and `k` from `dr4_outcome_map.py`; no catalogue re-fit, no new
systematic. `(c)`, `(d)`, `(f)` are quoted, not recomputed.

---

## 3 · What is and is not reducible (A4–A7)

### 3.1 The floor is not active, and it is not the smallest filed systematic

`(b) − 0.020 = +0.02124999999999912` canonical and `+0.00999999999999936` alt; removing `max()`
changes `(b)` by `0.0` on both (A3, twin T2). The **`(e)`** definition is `0.019237398472766138` /
`0.013817913720360397` — below `0.020` — so "`sigma_sys(b) >= 0.020`" is a property of `(b)`, not a
universal lower bound of the record's budget. The object therefore does not contain a floor that
"causes" the PASS shortfall by itself; what causes it is that **every** filed definition, including
the ones below `0.020`, is above the target (table below).

### 3.2 The double count is real, but bounded — and the floor is the ratchet that would absorb it

The base fit's statistical error is counted **twice** — read as a variance-like systematic, the only
reading under which a subtraction is even defined: once in `sigma_fit` (weight 1) and once inside the
half-spread, because `(b) = ½(max − min)` and the **minimum is the base itself** on both footings
(A2). If the two fits were independent, the removable variance would be `(sigma0² + sigma1²)/4`:

| form | canonical | alt | status |
|---|---|---|---|
| `b_indep = sqrt(b² − (s0²+s1²)/4)` | `0.01675885959723955` | `0.0` | **INADMISSIBLE** — the rung is a subsample, not an independent experiment |
| `b_nested = sqrt(b² − (s1²−s0²)/4)` | `0.03832937026615409` | `0.024661774571185544` | **admissible bound** (equal per-pair weights, `Cov = s0²`) |

with `s0 = 0.04874999999999896` / `0.046249999999999014`, `s1 = 0.057499999999998774` on both
footings (the ladder's own `sigma_fit` values). The `V1` shift is `1.692308 / 1.297297` in units of
`s0` — it already **fails the record's own 1-`sigma_fit` stability rule** (twin T3) — and the shift
significance brackets the interpretations: `1.094390 / 0.813092` under independence,
`2.705736 / 1.756228` under the nested equal-weight covariance. The independent de-noising assumes
away the very correlation that the nested design guarantees; it is printed as a **bound, not used**.
The admissible correction removes `7.08 %` of `(b)` canonical and `17.79 %` alt — it leaves
`0.03832937026615409 / 0.024661774571185544`, both still above `0.020` and `4.811×/2.163×` above the
target.

And the floor then **ratchets**: if the ladder term were driven below `0.020` (as `b_indep` is on
canonical, `0.016759`), `max(0.020, ·)` restores `0.020`. So the floor is not a reducible component of
the arithmetic; it is the fixed value that any successful ladder reduction would land on, and `0.020`
is itself `2.510×/1.754×` above the target.

### 3.3 The floor's own terms, and the one legitimate accounting correction

`PREREGISTRATION_DR4.md` §1.5 (pinned `20677265fdace8e1`) defines `sigma_sys = 0.02` as a **frozen
allowance** covering `eccentricity-model mismatch ±0.015` (gate-measured flat-vs-thermal shift
`−0.015`), `a0-footing spread ≤ 0.005`, and residual shape/g_ext dependence; A2's itemised
quadrature budget `(f)` names `ecc 0.015, footing 0.005, shape 0.0373`. The two named numbers sum to
`0.020` **exactly** (`0.015 + 0.005 = 0.020`); read as independent and combined in quadrature they
give `0.015811388300841896`. Either reading is above the targets:

| floor reading | value | `/ t_c` | `/ t_a` |
|---|---|---|---|
| linear `0.015 + 0.005` | `0.020` | `2.510460` | `1.754386` |
| quadrature `sqrt(0.015²+0.005²)` | `0.015811388300841896` | `1.984693` | `1.386964` |
| strike the cross-footing `0.005` | `0.015` | `1.882845` | `1.315789` |

The `0.005` **a0-footing spread is a between-footing difference**, and the standing rule is that
footings are never pooled; on that reading it is not an uncertainty of either footing's own
measurement, and striking it is the **one legitimate correction to the floor's own value** this audit
finds. It lowers the floor to `0.015` — still `1.883×/1.316×` above the target, and it changes today's
`(b)` by **nothing**, because `(b) = 0.04125 / 0.0300` is above the floor already (`DEPARTURES.md` D6).

No other component is mis-scaled: `(b)` already uses the **halved** convention (a full-spread reading
of the same ladder would be `0.0825 / 0.06`, twice the filed `(b)`); `(e)` and `(g2)` reproduce from
the committed entries to `0.0` (C10); `(a)` is a stipulated flat allowance. There is no component that
is both demonstrably double-counted and large enough to matter.

### 3.4 The record has already taken every downward step

| move | canonical | alt | direction |
|---|---|---|---|
| single-seed `(b)` → seed-mean `(b)` (11-05c) | `0.057499999999998774 → 0.04124999999999912` | `0.04499999999999904 → 0.02999999999999936` | **down** (`−39.4 % / −50.0 %`) |
| include the information-only `V6` RUWE rung (`O12r.out`) → the filed three-rung call | `0.05125 → 0.04124999999999912` | `0.03375 → 0.02999999999999936` | **down** (`−24.2 % / −12.5 %`) |

(`V6`-included values are the 4-dp quoted spreads `0.1025 / 0.0675` halved, from `O12r.out`; that
call's `(b)` is never used per OWNER_DECISION_2026-11-15b Q5.) The filed `(b)` is therefore the
**reduced** object. Any further lowering is a new criteria decision of the same kind, not an
arithmetic repair.

### 3.5 Every filed definition is above the target — so a definition swap cannot help

| definition | canonical `sigma_sys` | `/ t_c` | alt `sigma_sys` | `/ t_a` | canonical label | alt label |
|---|---|---|---|---|---|---|
| `(a)` | `0.020` | `2.510×` | `0.020` | `1.754×` | `UNDECIDED` | `UNDECIDED` |
| `(b)` filed | `0.04124999999999912` | `5.178×` | `0.02999999999999936` | `2.632×` | `UNDECIDED` | `UNDECIDED` |
| `(e)` jackknife | `0.019237398472766138` | `2.415×` | `0.013817913720360397` | `1.212×` | `UNDECIDED` | **`SCREENED_EXCLUDED`** |
| `(g2)` | `0.02216990983204` | `2.783×` | `0.021937857868149686` | `1.924×` | `UNDECIDED` | `UNDECIDED` |

The **smallest** filed systematic anywhere in the object is `(e)` alt `0.013817913720360397` — still
`1.212×` above the alt target, and on canonical `(e)` is `2.415×` above. No filed definition is a route
to a PASS at the filed central value. And note the direction: the only definition that crosses a
3-sigma line is `(e)` **alt**, which reads `SCREENED_EXCLUDED` — the **FAIL** branch, not PASS. A
lower systematic moves G15 toward FAILS, never toward PASSES (`§1`).

---

## 4 · The scenario table (A8): every admissible and every conceivable correction

`sigma_b` uses the label's own `sigma_fit` (`0.0475 / 0.0487`). The `N → ∞` columns set
`sigma_fit = 0` at the scenario's `sigma_sys`.

| scenario | `sigma_sys` can | `z_A` can | label can | `N→∞` label can | `sigma_sys` alt | `z_A` alt | label alt | `N→∞` label alt | PASS at any N? |
|---|---|---|---|---|---|---|---|---|---|
| **S0 filed** | `0.04124999999999912` | `0.379901` | `UNDECIDED` | `SCREENED_EXCLUDED` | `0.02999999999999936` | `0.597916` | `UNDECIDED` | `SCREENED_EXCLUDED` | **NO / NO** |
| S1 drop `V1` | `0.020` | `0.463728` | `UNDECIDED` | `SCREENED_EXCLUDED` | `0.020` | `0.649612` | `UNDECIDED` | `SCREENED_EXCLUDED` | **NO / NO** |
| S2 drop floor only | `0.04124999999999912` | `0.379901` | `UNDECIDED` | `SCREENED_EXCLUDED` | `0.02999999999999936` | `0.597916` | `UNDECIDED` | `SCREENED_EXCLUDED` | **NO / NO** |
| S3 drop `V1` + floor | `0.013749999999999707` | `0.483315` | `UNDECIDED` | `SCREENED_EXCLUDED` | `0.016249999999999654` | `0.666153` | `SCREENED_EXCLUDED` | `SCREENED_EXCLUDED` | **NO / NO** |
| **S4 admissible de-noise** | `0.03832937026615409` | `0.391572` | `UNDECIDED` | `SCREENED_EXCLUDED` | `0.024661774571185544` | `0.626507` | `UNDECIDED` | `SCREENED_EXCLUDED` | **NO / NO** |
| S5 independence de-noise at floor | `0.020` | `0.463728` | `UNDECIDED` | `SCREENED_EXCLUDED` | `0.020` | `0.649612` | `UNDECIDED` | `SCREENED_EXCLUDED` | **NO / NO** |
| **S6 maximal conceivable** | `0.01675885959723955` | `0.474491` | `UNDECIDED` | `SCREENED_EXCLUDED` | `0.015` | `0.671145` | `SCREENED_EXCLUDED` | `SCREENED_EXCLUDED` | **NO / NO** |
| S7 zero systematic | `0.0` | `0.503158` | `UNDECIDED` | `BOTH_EXCLUDED` | `0.0` | `0.702259` | `SCREENED_EXCLUDED` | `BOTH_EXCLUDED` | **NO / NO** |

**Sixteen cells, all NO.** The best `z_A` reachable by any correction is `0.671145` alt (S6) — still
`4.47×` short of 3 and, at `N → ∞`, `SCREENED_EXCLUDED`. The zero-systematic limit (`S7`) gives
`z_A = 0.503158 / 0.702259` and `BOTH_EXCLUDED` at `N → ∞`. In no scenario does the label ever become
`LAW_FIRST_EXCLUDED`; the only verdict words ever reached are FAIL words. The `N → ∞` limit of the
filed scenario (`S0`) is `SCREENED_EXCLUDED` on both footings — more pairs at the filed systematic
would **fail** G15, not pass it.

**Pairs needed if the systematic were zero** (A9): `263,635.353` canonical
(`(0.0475/0.007966667)² × 7,416`) and `135,337.435` alt — `35.55× / 18.25×` the DR4 sample, the same
factors QW6 printed — and both **irrelevant** here because no scenario's `sigma_sys` is at or below
the target, so `sigma_b` never falls to `t` at any `N`.

---

## 5 · Controls and twins

| id | control | result |
|---|---|---|
| C1 | `(b)` rebuilt from `base_gamma`, the shifts, the seed-mean entry | `max|d| = 0.0` | **PASS** |
| C2 | `sigma_b`, four edges, `z_N`, `z_A` from the filed inputs | `max|d| = 0.0` | **PASS** |
| C3 | `dr4_outcome_map.py` run unchanged with the filed `--sigma-json` | exit 0; words exact; `max|d| = 0.0` | **PASS** |
| C4 | scorer `--self-test` exit 0; `DP3_MUTATE=1` exit 1 | `20/20`; exit `0` / `1` | **PASS** |
| C5 | eight sha256 pins | `8/8` match | **PASS** |
| C6 | PREREG §1.5 text + arithmetic (`0.02`, `±0.015`, `≤0.005`) | all matched; `0.015+0.005=0.020` exact; quadrature `0.015811388300841896` | **PASS** |
| C7 | `max = V1`, `min = base`, `(b) = ½ shift` | exact, both footings | **PASS** |
| C8 | `t = (A − gamma_hat)/3` | `max|d| = 1.04e-17` | **PASS** |
| C9 | every filed `(a)/(b)/(e)/(g2)` above target | `0.019237398472766138 > 0.007967`; `0.013817913720360397 > 0.0114` | **PASS** |
| C10 | `(e)` jackknife and `(g2)` rebuilt | `max|d| = 0.0` | **PASS** |

**Twins — 8 of 8 bite on content** (`twins/T#.out`, `twins/exit_codes.txt`, each exit 1):

| twin | false assertion | what the run prints |
|---|---|---|
| T1 | `sigma_sys(b)` **is** the `0.020` floor | `0.04124999999999912 / 0.02999999999999936`; margins `+0.02125 / +0.010` |
| T2 | removing `max(0.020,·)` lowers `(b)` | `b_nofloor = b`; `|d| = 0.0 / 0.0` |
| T3 | the `V1` shift is within `1 sigma_fit` | `1.692308 / 1.297297` |
| T4 | the half-spread is pure noise, de-noising to `0` | `b_indep 0.01675885959723955 / 0.0`; `b_nested 0.03832937026615409 / 0.024661774571185544` |
| T5 | striking `0.005` brings the floor below the canonical target | `0.015 / 0.007967 = 1.882845` |
| T6 | an admissible correction lifts `z_A` to `>=3` | `0.391572 / 0.626507` |
| T7 | a PASS is reachable at any `N` after the maximal conceivable correction | `0.016758860 / 0.015` vs `0.007967 / 0.0114` |
| T8 | the smallest filed systematic `(e)` is below the canonical target | `0.019237398472766138 / 0.007966667 = 2.414736` |

No twin passed, so the criteria are not wrong on those tests; all controls reproduce.

---

## 6 · What the word does and does not say

**Does say.** The DR4 `(b)` budget `0.04124999999999912 / 0.02999999999999936` is **exactly one half
of one rung** — the `R_chance < 0.001` shift — and the `0.020` floor is inactive (`(b) − 0.020 =
+0.02125 / +0.010`; removing `max()` changes `0.0`). The base-variance double count exists but its
largest admissible correction leaves `0.03832937026615409 / 0.024661774571185544`, still above the
floor and `4.811× / 2.163×` above the PASS targets. The one legitimate floor correction — striking
the cross-footing `0.005` — leaves `0.015`, still `1.883× / 1.316×` above the targets and changes
today's `(b)` by nothing. Even the maximal conceivable correction (`0.01675885959723955 / 0.015`,
which requires an inadmissible covariance *and* a floor struck to `0.015`) is above the targets on
both footings. **No filed definition** `(a)/(b)/(e)/(g2)` is below the target: the smallest is `(e)`
alt `0.013817913720360397`, `1.212×` above. And at the filed central values the lone-law-first
interval is empty, so **no `sigma_b` whatsoever yields PASS**; reductions move the label only to the
FAIL words.

**Does not say** the record's ladder is wrong. It is internally exact: `(b)`, `(e)`, `(g2)` all
reproduce from the committed components to `0.0` (C1, C10), and the scorer reproduces the filed cell
to `0.0` (C3). It does **not** say `sigma_sys` should be raised, nor that the floor is physically
meaningless: `0.020` is a stipulated allowance whose eccentricity term is gate-measured.

**Does not say** G15 FAILS. The filed label is `UNDECIDED` on both footings, and the FAIL words are
reached only if `sigma_b` is *reduced* below `0.0525` alt / `0.045833` canonical — which the record has
not done. `UNDECIDED` is neither survival nor exclusion; the G15 row word stays **CANNOT BE DECIDED
WITH DATA IN HAND**.

**Does not say** a PASS is impossible forever. It says a PASS is impossible **at the filed central
values** for any `sigma_b`. A lower `gamma_hat` can pass: QW9's own floor condition is
`gamma_hat <= 1.1014` canonical / `1.1317` alt at `sigma_sys = 0.020`; the empty interval adds the
weaker necessary condition `gamma_hat < 1.0807 / 1.09585` for a lone law-first label. D15 with a
lower central value is the route; this lane has none.

**Does not say** the three named `(c)/(d)/(f)` context definitions matter less than `(b)`; it quotes
them as the record does and uses `(b)` because A3 fixes it as primary.

---

## 7 · Remaining open steps, named

1. **The `R_chance` rung's provenance.** `(b)` is one half of that one shift (`+0.0825 / +0.0600`).
   It removes 817 of 7,416 pairs (11 %) and moves `gamma_hat` up; QW6 §7.1 names the estimator /
   asymptote-refit explanation as untested. Until it is explained, `(b)` is one number with one cause,
   not a budget of independent terms.
2. **Master-MC reproducibility.** The `V2` rung reads `1.1675` in the record's 1e6-master ladder and
   `1.1850` in the pipeline's 3e6-master fit (`Δ = 0.0175`); QW6's re-fit on the stored tables gives
   canonical spread `0.0800` → `(b) = 0.0400` against the filed `0.04125`. The audit uses the filed
   object; the `0.00125` difference in `(b)` is disclosed (`DEPARTURES.md` D4) and changes no word.
3. **The eccentricity-model `0.015`.** Gate-measured flat-vs-thermal shift; narrowing it needs a new
   eccentricity measurement, not arithmetic. It alone is `1.883×/1.316×` above the targets.
4. **The `a0`-footing term `0.005`.** An owner decision on whether a between-footing spread belongs
   in a per-footing `sigma_sys`; this lane reads no, and the effect is `0.005` only.
5. **D15 (DR5).** The only data route. At the filed central values, a PASS needs a lower `gamma_hat`
   (`<= 1.1014 / 1.1317` at the floor, QW9), not a lower floor.
6. **The alt screened edge.** Under the filed `(e)` alt already reads `SCREENED_EXCLUDED`
   (`sigma_b 0.05062237390308088`, `z_N = 3.111`); the label sensitivity should be recorded beside
   G15 as information only. No gate word is changed here.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
