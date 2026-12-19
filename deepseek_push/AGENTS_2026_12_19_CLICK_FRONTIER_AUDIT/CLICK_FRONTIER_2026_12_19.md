# CLICK FRONTIER AUDIT — v24 / v25 / v26 / v28 (2026-12-19)

**Information only. A click is a CANDIDATE for a frozen lane, never a result. No gate word
moves; nothing is adopted. kappa = 1/2, 5.41 and L\* fitted; footings never pooled.**

Rule applied everywhere below: QW11 FROZEN_CRITERIA §4 verbatim with the D14 correction
(sealed quantities on the sealed rows) — the rule the four runs were produced under, swapped
in-process by `d14_click_runner.py` and re-implemented byte-for-byte in
`cf_lib.corrected_rule`. Reproduction check: for all 272 hall entries the refit (a, b),
`sealed`, `law_alone`, `family_means` and the A/B/D booleans reproduce the stored values
exactly — 0 mismatches.
Read at 2026-12-19 14:30:11 (the runs are live; gen counters below are that snapshot).

## 0 · Bottom line

1. **Halls read**: v24 109, v25 105, v26 58, v28 **0** — v28 has written no
   `hall_of_fame.jsonl` in 7,560 generations since the seed. 272 entries total.
2. **Exactly 2 entries pass every null-free test of their own target on BOTH footings**
   ((A) sealed<law, (B) sealed<family_means, (D) every |z|≤2, plus datum tests):
   - `v24` gen 51682 (`CENTRES|alt`) `add(sqrt(log(lz1)), fg)`.
   - `v25` gen 324 (`G10c|alt`) `exp(neg(sub(sub(lSig, lyN), lz1)))`.
3. **v24 gen 51682 is a genuine click candidate for CENTRES on every test that can be
   recomputed.** With SPARC *included* — the click definition; the CENTRES **gate** card
   omits SPARC — (A), (B) and (D) pass on both footings, and (C) is recorded True on its own
   footing (`null_sealed` = 0.8890, threshold 0.7112, margin 6.76%).
   (C) on the **canonical** footing is the one test that cannot be recomputed: the engine
   never stores the null genome of a generation. Proxy nulls (all 172 distinct genomes of the
   current null population) put the canonical threshold at ≥ 0.5682 against sealed = 0.4587,
   i.e. C would pass with ≥ 19.26% margin. **Strongly indicated, not established** — and not
   robust: the *same* genome found under v24's `G2|alt` key fails (C) (its `null_sealed` is
   0.7491, not 0.8890), and under v25's independent sealed third it fails (B) and (D) on
   canonical. The halls carry this genome six times and it clears once (§4e).
4. **Its content is a family step, not a law.** `sqrt(log(lz1))` is exactly 3.0 on the 153
   SPARC rows (z = 0 exactly ⇒ log10(0+1e-9) = -9 ⇒ sqrt = 3) and 1.05 (SLACS) / 1.75 (X-COP)
   elsewhere;
   with b = -0.1118 the fit turns that into a SPARC-vs-rest step of ~0.26 dex. The pure step
   `sqrt(log(lz1))` **fails (B) on both footings** (sealed 0.5334 vs baseline 0.5162 canonical,
   0.7380 vs 0.6709 alt); the pass is carried by the `fg` term, and on its own footing (B) passes
   by only 1.16%.
5. **The G2 gate is passed by the law itself**: the genome `R = 1` scores gates_passed = 1 on
   every one of the six targets (G2). 46 of the 82 gate-passes in these halls are G2-only,
   and 51 of the 52 G2 passes have raw output exactly 0.0 at the two band rows.

## 1 · What was read

| run | `hall_of_fame.jsonl` | entries | state gen | state evals | seed | targets |
|---|---|---|---|---|---|---|
| v24 | yes | 109 | 2,849,225 | 1,139,690,000 | 20261247 | ALL, G13a, CENTRES, G10c, G2 |
| v25 | yes | 105 | 62,286 | 24,914,400 | 20261250 | ALL, G13a, CENTRES, G10c, G2 |
| v26 | yes | 58 | 61,057 | 24,422,800 | 20261251 | G11a |
| v28 | **absent** | 0 | 2,849,540 | 1,139,816,000 | 20261247 | CENTRES |

Sources: `qwen_4_push/AGENTS_2026_12_12/QW11_MONKEY_REPIN/pinned/{grading.py, click_engine_v3.py, data_v3.json}` (read, never edited), the four run dirs under
`qwen_4_push/QW_MONKEY_LAB/click_runs_v4/`, and `d14_click_runner.py` (read, for the rule).
No file outside this lane dir was written; no git command was run.

## 2 · Per run, per key

`best search` = lowest search-half score in that key's hall (the entry's generation in
brackets); `null there` = the null population's score in the same entry; `gates` = max
`gates_passed` in the key; `pass` = entries with `pass_this_footing` True (own footing only).

| run | key | n | best search (gen) | null there | max gates | pass | best-search formula |
|---|---|---|---|---|---|---|---|
| v24 | ALL\|alt | 19 | 0.8874 (354360) | 0.9674 | 2 | 0 | `sub(sqrt(lyN), div(min(min(lz1, sq(sub(...` |
| v24 | ALL\|canonical | 13 | 0.8802 (8831) | 1.0308 | 0 | 0 | `sq(add(div(lz1, min(lz1, neg(lrta))), s...` |
| v24 | CENTRES\|alt | 17 | 0.6506 (646662) | 0.6900 | 1 | 1 | `sqrt(add(max(log(mul(log(lz1), lSig)), ...` |
| v24 | CENTRES\|canonical | 10 | 0.7549 (1283923) | 0.7446 | 1 | 1 | `min(lz1, exp(mul(-0.487, lSig)))` |
| v24 | G10c\|alt | 5 | 1.2240 (244) | 1.3710 | 2 | 0 | `sub(lyN, lSig)` |
| v24 | G10c\|canonical | 2 | 1.2526 (25) | 1.5221 | 1 | 1 | `sub(lSig, lyN)` |
| v24 | G13a\|alt | 8 | 0.6802 (1013036) | 0.8254 | 1 | 0 | `div(exp(div(neg(lVb), lrta)), add(fg, s...` |
| v24 | G13a\|canonical | 16 | 0.8012 (223927) | 0.8211 | 1 | 0 | `min(max(-1.213, lrta), mul(lyN, sub(tan...` |
| v24 | G2\|alt | 12 | 0.6506 (81968) | 0.7116 | 1 | 0 | `sqrt(add(max(log(mul(log(lz1), lSig)), ...` |
| v24 | G2\|canonical | 7 | 0.7618 (93159) | 0.7959 | 1 | 0 | `min(sq(div(-0.547, lSig)), lz1)` |
| v25 | ALL\|alt | 28 | 0.8996 (44790) | 0.9843 | 1 | 0 | `sub(mul(lyN, lz1), max(sub(add(fg, sqrt...` |
| v25 | ALL\|canonical | 13 | 0.9402 (5571) | 0.8533 | 1 | 0 | `mul(sq(lMb), sub(sub(lMb, exp(fg)), log...` |
| v25 | CENTRES\|alt | 3 | 0.6763 (8472) | 0.7425 | 1 | 0 | `add(sqrt(log(lz1)), fg)` |
| v25 | CENTRES\|canonical | 14 | 0.7255 (11943) | 0.7043 | 1 | 0 | `sq(add(sqrt(log(lz1)), fg))` |
| v25 | G10c\|alt | 8 | 1.1631 (344) | 1.3453 | 2 | 0 | `sub(lSig, lyN)` |
| v25 | G10c\|canonical | 6 | 1.3000 (575) | 1.1254 | 2 | 0 | `sub(lSig, lyN)` |
| v25 | G13a\|alt | 2 | 0.7650 (26) | 0.9322 | 1 | 0 | `sqrt(lz1)` |
| v25 | G13a\|canonical | 17 | 0.8077 (6377) | 0.7507 | 1 | 0 | `max(sub(-1.14, div(fg, lMb)), lrta)` |
| v25 | G2\|alt | 8 | 0.6763 (2368) | 0.7425 | 1 | 0 | `add(sqrt(log(lz1)), fg)` |
| v25 | G2\|canonical | 6 | 0.7255 (21219) | 0.7043 | 1 | 0 | `sq(add(sqrt(log(lz1)), fg))` |
| v26 | G11a\|alt | 40 | 0.6631 (7926) | 0.7492 | 2 | 0 | `div(log(add(lSig, 0.249)), sub(mul(lrta...` |
| v26 | G11a\|canonical | 18 | 0.6578 (5731) | 0.8903 | 1 | 0 | `div(exp(div(-0.475, lSig)), sub(lz1, lr...` |

A key's best-search genome and its `pass_this_footing` genome are different objects: the
engine appends a hall entry only when the search score improves, so the click-passing
genomes (v24 gens 25, 43, 51682) are **not** the best-search genomes of their keys. Reading
`hall_of_fame.jsonl` as "the frontier" therefore misses the population's best click
candidates, and reading it as "all candidates" overstates the search frontier.

## 3 · The click rule as applied, and the frontier

A target clicks iff, on **both** footings, with (a,b) refit on that footing's search half of
the target's families: (A) sealed < law_alone, (B) sealed < family_means, (C) sealed <
0.8·null_SEALED, (D) every family |z| ≤ 2, **and** the datum test of every non-sealable
family of the target. Target family sets (`click_engine_v3.TARGET_DEFS`):

- **ALL** — SPARC, SLACS, X-COP, KiDS-ISO, KiDS-G11a, G13a, HUD-G10c, G2
- **G13a** — SPARC, G13a, X-COP
- **CENTRES** — SPARC, SLACS, X-COP
- **G10c** — SPARC, HUD-G10c
- **G2** — SPARC, G2, SLACS, X-COP
- **G11a** — SPARC, KiDS-G11a, KiDS-ISO

Null-free tests failed per entry (A, B, D and the target's datum tests, summed over both
footings; (C) excluded — not reconstructible):

| failures | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---|---|---|---|---|---|---|---|---|
| entries | 2 | 39 | 56 | 56 | 27 | 7 | 26 | 2 | 57 |

### 3a · Closest candidates (top 24 of 272)

Margins are relative and signed so that positive = passing: A = 1 - sealed/law_alone,
B = 1 - sealed/family_means (canonical and alt), |z|max = the worst family z. `C own` is the
hall's recorded (C) on the entry's own footing only.

| # | run | gen | key | formula | fails | which | A can | B can | B alt | \|z\|max | C own |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | v24 | 51682 | CENTRES\|alt | `add(sqrt(log(lz1)), fg)` | 0 | — | 86.29% | 11.14% | 1.16% | 0.74 | True |
| 2 | v25 | 324 | G10c\|alt | `exp(neg(sub(sub(lSig, lyN), lz1)))` | 0 | — | 40.94% | 1.2e-12 | 2.0e-12 | 1.18 | False |
| 3 | v25 | 22 | CENTRES\|alt | `sqrt(sqrt(lz1))` | 1 | can:D | 80.25% | 1.73% | 5.62% | 2.03 | False |
| 4 | v25 | 43 | CENTRES\|canonical | `sqrt(sqrt(lz1))` | 1 | can:D | 80.25% | 1.73% | 5.62% | 2.03 | False |
| 5 | v25 | 188 | G2\|alt | `sqrt(sqrt(lz1))` | 1 | can:D | 80.25% | 1.73% | 5.62% | 2.03 | False |
| 6 | v25 | 199 | G2\|canonical | `sqrt(sqrt(lz1))` | 1 | can:D | 80.25% | 1.73% | 5.62% | 2.03 | False |
| 7 | v25 | 23 | CENTRES\|canonical | `log(div(div(lz1, lyN), neg(lVb)))` | 1 | can:B | 78.19% | -8.52% | 2.00% | 1.50 | False |
| 8 | v25 | 11313 | CENTRES\|canonical | `sub(sqrt(log(lz1)), neg(sq(fg)))` | 1 | can:B | 77.42% | -12.33% | 4.97% | 1.93 | False |
| 9 | v25 | 11423 | CENTRES\|canonical | `sq(sub(sqrt(log(lz1)), neg(fg)))` | 1 | can:B | 76.49% | -16.98% | 5.51% | 1.66 | False |
| 10 | v25 | 11943 | CENTRES\|canonical | `sq(add(sqrt(log(lz1)), fg))` | 1 | can:B | 76.49% | -16.98% | 5.51% | 1.66 | False |
| 11 | v24 | 38 | G2\|alt | `sqrt(max(sqrt(lz1), lrta))` | 1 | alt:B | 84.87% | 1.91% | -1.48% | 0.65 | False |
| 12 | v24 | 78 | G2\|alt | `sqrt(sqrt(lz1))` | 1 | alt:B | 84.87% | 1.91% | -1.48% | 0.65 | False |
| 13 | v24 | 82 | CENTRES\|alt | `sqrt(sqrt(lz1))` | 1 | alt:B | 84.87% | 1.91% | -1.48% | 0.65 | False |
| 14 | v24 | 58 | G2\|alt | `sqrt(sqrt(tanh(lz1)))` | 1 | alt:B | 84.87% | 1.93% | -1.50% | 0.66 | False |
| 15 | v24 | 118452 | CENTRES\|alt | `add(max(sqrt(log(lz1)), mul(lyN, ...` | 1 | alt:B | 86.78% | 14.33% | -1.68% | 0.83 | True |
| 16 | v24 | 117442 | CENTRES\|alt | `add(max(sqrt(log(lz1)), mul(lyN, ...` | 1 | alt:B | 86.78% | 14.29% | -1.72% | 0.83 | True |
| 17 | v24 | 116572 | CENTRES\|alt | `add(max(sqrt(log(lz1)), mul(lyN, ...` | 1 | alt:B | 86.77% | 14.24% | -1.77% | 0.83 | True |
| 18 | v24 | 116482 | CENTRES\|alt | `add(max(sqrt(log(lz1)), mul(lyN, ...` | 1 | alt:B | 86.76% | 14.18% | -1.83% | 0.83 | True |
| 19 | v24 | 116272 | CENTRES\|alt | `add(max(sqrt(log(lz1)), mul(lyN, ...` | 1 | alt:B | 86.74% | 14.05% | -1.96% | 0.83 | True |
| 20 | v24 | 65622 | CENTRES\|alt | `add(max(sqrt(log(lz1)), add(lyN, ...` | 1 | alt:B | 86.60% | 13.16% | -2.85% | 0.83 | True |
| 21 | v24 | 28 | G2\|alt | `sqrt(sqrt(mul(lz1, neg(lMb))))` | 1 | alt:B | 84.67% | 0.61% | -3.80% | 0.70 | False |
| 22 | v24 | 42 | CENTRES\|alt | `log(log(lz1))` | 1 | alt:B | 84.61% | 0.25% | -4.73% | 0.79 | False |
| 23 | v24 | 43 | CENTRES\|canonical | `log(log(lz1))` | 1 | alt:B | 84.61% | 0.25% | -4.73% | 0.79 | False |
| 24 | v24 | 22 | CENTRES\|alt | `log(sub(-1.296, div(fg, lz1)))` | 1 | alt:B | 85.19% | 3.98% | -5.14% | 0.87 | False |

The two zero-failure rows are the whole frontier. Everything else fails at least one
null-free test on at least one footing; 24 of the 39 one-failure entries fail only (B) on the
**alt** footing — the tighter of the two baselines for CENTRES (alt family_means 0.671 vs
canonical 0.516, while law_alone is *lower* on alt, 2.861 vs 3.346).

### 3b · Knife-edge passes: (B) resolved by numerical noise

A (B) pass whose margin is at the 1e-12 level is a **tie with the no-parameter baseline**, not
an improvement. Those genomes have ill-conditioned (a,b) (|b| up to 4.6e5): the pair
degenerates into the per-family mean.

| entry | footing | B ratio (sealed/fam_mean) | margin | \|b\| |
|---|---|---|---|---|
| v24 gen 25 `sub(lSig, lyN)` | canonical | 0.999999999997097 | 2.9e-12 | 4.23e+03 |
| v24 gen 184 `add(div(lz1, fg), sub(sub(l...` | canonical | 0.999999999988751 | 1.1e-11 | 4.23e+03 |
| v24 gen 204 `sq(sub(sub(lyN, 0.945), lSig))` | canonical | 0.999999999997593 | 2.4e-12 | 631 |
| v24 gen 214 `sub(sub(lyN, 0.945), lSig)` | canonical | 0.999999999988751 | 1.1e-11 | 4.23e+03 |
| v24 gen 244 `sub(lyN, lSig)` | canonical | 0.999999999997097 | 2.9e-12 | 4.23e+03 |
| v25 gen 324 `exp(neg(sub(sub(lSig, lyN),...` | canonical | 0.999999999998774 | 1.2e-12 | 4.59e+05 |
| v25 gen 324 `exp(neg(sub(sub(lSig, lyN),...` | alt | 0.999999999997991 | 2.0e-12 | 4.59e+05 |

These are exactly the entries whose `pass_this_footing` is True without being a click: v24
gen 25 (G10c|canonical) and v25 gen 324 (G10c|alt) clear (A)-(D) on their own footing only
because (B) is a tie.

## 4 · v24 gen 51682 — `CENTRES|alt`, `add(sqrt(log(lz1)), fg)`

### 4a · The click test, SPARC included, both footings

| footing | (a,b) | A | B | D | sealed | law_alone | family_means | B margin | \|z\|max | SPARC | SLACS | X-COP |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| canonical | (0.3836, -0.1118) | True | True | True | 0.4587 | 3.3463 | 0.5162 | 11.14% | 0.74 | pass | pass | pass |
| alt | (0.3898, -0.1234) | True | True | True | 0.6631 | 2.8608 | 0.6709 | 1.16% | 0.39 | pass | **FAIL** | pass |

Stored on its own footing: `pass_this_footing` = True, `gates_passed` = 1 (CENTRES only). Alt is the
entry's own footing; **canonical had never been graded on SPARC for this genome** — the
CENTRES gate card grades SLACS + X-COP only. It passes there too.

### 4b · Per family (sealed rows; `fam_mean` = search-half weighted mean baseline)

| footing | family | n_sealed | sealed | law | fam_mean | A | B | z |
|---|---|---|---|---|---|---|---|---|
| canonical | SPARC | 51 | 1.0011 | 1.1329 | 1.1369 | True | True | +0.743 |
| canonical | SLACS | 23 | 0.3004 | 4.7849 | 0.3016 | True | True | +0.714 |
| canonical | X-COP | 4 | 0.0748 | 4.1210 | 0.1101 | True | True | +0.293 |
| alt | SPARC | 51 | 1.5727 | 1.6225 | 1.5767 | True | True | +0.096 |
| alt | SLACS | 23 | 0.3931 | 4.0646 | 0.3874 | True | False | -0.388 |
| alt | X-COP | 4 | 0.0235 | 2.8953 | 0.0485 | True | True | -0.067 |

The aggregate (B) hides a per-family (B) failure: on alt, SLACS alone loses to its own
family-mean baseline (0.3931 vs 0.3874), and the three-family mean still passes by 1.16% because
SPARC and X-COP beat their baselines. The frozen rule is the aggregate, so this is a pass —
a 1.2% pass.

### 4c · (C): what is missing and how much it matters

`state.pkl['nulls'][key]` holds the null population **now**, never the null genome that was
best at generation 51682. Searching the 200 current genomes for the entry's `null_search` =
0.728386: **no exact match** (best now 0.690028). The exact canonical (C) number therefore cannot be
produced from the stored files. The bound:

| quantity | canonical | alt |
|---|---|---|
| sealed (this candidate) | 0.4587 | 0.6631 |
| null_sealed recorded at gen 51682 | **not stored** | 0.8890 |
| null_sealed over 172 proxy nulls: min / median / max | 0.7102 / 0.7826 / 3.8137 | 0.7179 / 0.8792 / 13.4415 |
| 0.8·null_sealed threshold | ≥ 0.5682 | 0.7112 |
| C margin (1 - sealed/threshold) | ≥ 19.26% | 6.76% |

The proxies are legitimate nulls (same rule, `fit_ab_shuffled` on each footing's shuffled
search half). Their alt range brackets the recorded 0.8890, so they are representative of the
population the gen-51682 null came from; every one of them would give (C) on the canonical
footing. That is evidence, not the test.

### 4d · What the genome is: a family step plus fg

Data structure it exploits (identical on both footings, computed from `data_v3.json`):

| family | n | rows with z = 0 | fg min - max | distinct fg |
|---|---|---|---|---|
| SPARC | 153 | 153 | 0.02 - 0.95 | 153 |
| SLACS | 70 | 0 | 0.00 - 0.00 | 1 |
| X-COP | 12 | 0 | 0.50 - 0.50 | 1 |
| HUD-G10c | 105 | 105 | 0.63 - 0.96 | 104 |
| KiDS-G11a | 8 | 0 | 0.50 - 0.50 | 1 |
| KiDS-ISO | 12 | 0 | 0.50 - 0.50 | 1 |
| G2 | 2 | 2 | 0.00 - 0.00 | 1 |

So `log(lz1)` is the constant -9 on SPARC and HUD-G10c (z = 0 exactly) and a real number
elsewhere, while `fg` is a SPARC/HUD indicator (0 exactly for SLACS, 0.5 constant for X-COP
and KiDS). That makes the genome a **family label**, and the (a,b) fit turns the label into
a family mean:

| family | mean raw output | mean prediction | mean y |
|---|---|---|---|
| SPARC | 3.457 | -0.003 | -0.005 |
| SLACS | 1.055 | +0.266 | +0.266 |
| X-COP | 1.748 | +0.188 | +0.218 |

with b ≈ -0.112 the prediction is a SPARC-vs-rest step of ~0.26 dex — exactly the SLACS offset.

Decomposition on the same target, both footings, same rule and refit:

| genome | can sealed | can fam_mean | can B | alt sealed | alt fam_mean | alt B |
|---|---|---|---|---|---|---|
| `full: add(sqrt(log(lz1)), fg)` | 0.4587 | 0.5162 | True | 0.6631 | 0.6709 | True |
| `z-step only: sqrt(log(lz1))` | 0.5334 | 0.5162 | False | 0.7380 | 0.6709 | False |
| `fg only: fg` | 1.7084 | 0.5162 | False | 1.9493 | 0.6709 | False |
| `z-step + fg/10` | 0.5162 | 0.5162 | True | 0.7229 | 0.6709 | False |

The pure redshift step — the T6 artifact class of FROZEN_CRITERIA §8, *"a formula that only
separates families … must not pass (B)"* — **fails (B) on both footings**, exactly as T6
requires. The full genome passes because the `fg` term adds a within-SPARC slope that shaves
11.14% (canonical) and 1.16% (alt) off the family-mean baseline. The pass is real under the frozen
letter, thin under it, and its mechanism is the artifact class the freeze set out to exclude.

### 4e · Same genome, different key, different draw — the pass is not robust

`add(sqrt(log(lz1)), fg)` occurs **6 times** in the halls, all with search ≈ 0.6761. Graded
under the frozen rule they do not agree:

| entry | key | footing | A | B | D | C (recorded) | null-free | click |
|---|---|---|---|---|---|---|---|---|
| v24 gen 5408 | G2\|alt | canonical | True | True | True | not graded | fail G2 | no |
| v24 gen 5408 | G2\|alt | alt | True | True | True | **False** | fail G2 | no |
| v24 gen 51682 | CENTRES\|alt | canonical | True | True | True | not graded | pass | null-free, C not graded |
| v24 gen 51682 | CENTRES\|alt | alt | True | True | True | True | pass | **YES** |
| v25 gen 2368 | G2\|alt | canonical | True | False | False | not graded | fail B,D,G2 | no |
| v25 gen 2368 | G2\|alt | alt | True | True | True | **False** | fail G2 | no |
| v25 gen 8472 | CENTRES\|alt | canonical | True | False | False | not graded | fail B,D | no |
| v25 gen 8472 | CENTRES\|alt | alt | True | True | True | **False** | pass | no — C fails |
| v25 gen 11803 | CENTRES\|canonical | canonical | True | False | False | True | fail B,D | no |
| v25 gen 11803 | CENTRES\|canonical | alt | True | True | True | not graded | pass | null-free, C not graded |
| v25 gen 21109 | G2\|canonical | canonical | True | False | False | True | fail B,D,G2 | no |
| v25 gen 21109 | G2\|canonical | alt | True | True | True | not graded | fail G2 | no |

The halls carry this genome 6 times; 1 of those clears its own target. Two independent
failures of the *same* genome:

- **The (C) test is a property of the key, not of the candidate.** v24 gen 5408 found this
  genome first (`G2|alt`, search 0.6761); gen 51682 found it again (`CENTRES|alt`, search 0.6761).
  The G2 target's sealable families are the same three — the G2 rows are a datum, never
  sealed — so `sealed` on the alt footing is identical (0.6631). The two entries differ only in
  which key's null population was ahead: `null_sealed` 0.7491 for `G2|alt` against 0.8890 for
  `CENTRES|alt`. C therefore **fails** at gen 5408 (0.8·0.7491 = 0.5993 < sealed 0.6631) and
  **passes** at gen 51682 (0.8·0.8890 = 0.7112 > sealed 0.6631). Same candidate, same footing, same
  sealable families, opposite click.
- **The pass is split-dependent.** v25 found the same genome under `CENTRES|alt` at gen 8472
  (search 0.6763) with its own sealed third. On canonical it now fails (B) (0.6164 vs 0.5713, -7.88%)
  and (D) (SLACS z = -2.11); on alt all null-free tests pass and (C) fails (null_sealed
  0.7900, threshold 0.6320). Nothing about the genome changed between v24 and v25 — only the draw.

So the honest reading of §4a: **this genome clears the rule on v24's draw and on the CENTRES
key's null population; on v24's G2 key and on v25's draw it does not.** The click verdict is
a property of (genome, split, null population); in these halls the genome has been drawn six
times and cleared once.

## 5 · Gate card vs click: the CENTRES gate does not contain SPARC

`grading.GATES['CENTRES'] = ['SLACS','X-COP']`, while `TARGET_DEFS['CENTRES'] =
['SPARC','SLACS','X-COP']`. A CENTRES **click** needs SPARC; the CENTRES **gate** does not.
For the 44 CENTRES-target entries, 10 of 88 footing evaluations disagree between the two:

| run | gen | formula | footing | gate (SLACS+X-COP) | click null-free (+SPARC) | SPARC passes |
|---|---|---|---|---|---|---|
| v24 | 42 | `log(log(lz1))` | canonical | fail | pass | False |
| v24 | 637842 | `add(log(mul(log(lz1), lSig)), fg)` | canonical | fail | pass | True |
| v24 | 637842 | `add(log(mul(log(lz1), lSig)), fg)` | alt | pass | fail | False |
| v24 | 638052 | `add(log(mul(log(lz1), lSig)), t...` | canonical | fail | pass | True |
| v24 | 646262 | `add(max(log(mul(log(lz1), lSig)...` | canonical | fail | pass | True |
| v24 | 646662 | `sqrt(add(max(log(mul(log(lz1), ...` | canonical | fail | pass | True |
| v25 | 3923 | `sub(sqrt(sqrt(lz1)), max(0.583,...` | alt | pass | fail | False |
| v25 | 4083 | `sub(sqrt(sqrt(lz1)), max(0.564,...` | alt | pass | fail | False |
| v25 | 4293 | `sub(sqrt(sqrt(lz1)), max(0.567,...` | alt | pass | fail | False |
| v25 | 4673 | `sub(sqrt(sqrt(lz1)), max(0.574,...` | alt | pass | fail | False |

5 of these are the damaging direction — the gate says pass and the full click fails once
SPARC is in the family set. 5 are the reverse: the three-family aggregate dilutes a
SLACS/X-COP failure that the two-family gate sees. Either way `gates_passed` and "is this a
CENTRES click" are different questions, and a hall entry's `gates_passed` must not be read as
progress towards a click. For gen 51682 the two agree on alt and this audit closes the
canonical gap by hand.

## 6 · The G2 gate-card shortcut

`GATES['G2'] = ['G2']`: one family, two rows (`WB-G2-band-lo`, `WB-G2-band-hi`), both
`kind='band'` and both with **lz1 = 0, fg = 0**. §4b grades them by the band alone,
`1 <= R_pred <= R_hi`, with R_hi = 1.0347377 / 1.0596022, i.e. log10R_pred in [0, 0.014830] / [0, 0.025143].
The lower edge is **1.0 = the law's own prediction**, and `grading.datum_tests` closes the
floor with TOL = 1e-9 (DEPARTURES D8).

Counted over the 272 hall entries:

| quantity | value |
|---|---|
| raw output in-band at the band rows on both footings | 52 |
| … of those, raw output exactly 0.0 on both footings | 51 |
| entries whose G2 gate passed | 52 |
| entries whose ONLY passed gate is G2 | 46 |
| entries with gates_passed ≥ 1 | 82 |
| gates_passed of the law genome (R = 1) | 1 (G2), all six targets |

Genomes that hit 0 at the band rows (a sample of the 51): `fg`, `lz1`, `sq(fg)`, `sqrt(lz1)`,
`sqrt(sqrt(lz1))`, `max(lz1, lyN)`, `min(lz1, 0.031)`, `sqrt(sqrt(mul(lz1, neg(lMb))))`, and
`sub(sqrt(lyN), div(lz1, lz1))`. The last is the sharpest: `ev('div')` guards the denominator
with 1e-9, so `div(lz1, lz1)` is **1 where lz1 ≠ 0 and 0 where lz1 = 0** — a free z=0
indicator. With it — and with its `div(min(lz1, c), lz1)` variants — gens 327890 / 342700 / 349160 in v24 collect
the G13a *and* CENTRES gate passes on top of G2, from a genome whose only content is
`z == 0`.

**Defect or intended?** Not a coding defect: `datum_tests` implements §4b verbatim, and the
floor closure is documented. It is a defect of the **gate card as a discriminator**, frozen
into the criteria: a band whose floor is the no-effect prediction cannot distinguish a model
from the law, and the law would outrank every 0-gate candidate on the §5 ranking key. It is
not a route into a click — the click rule never reads `gates_passed`, and none of the 46
G2-only entries passes (A)-(D) on both footings. What it does corrupt is `gates_passed` as a
ranking key: 46 of the 82 gate-passes in these halls carry no information.

## 7 · v28 — the seeded island

No `hall_of_fame.jsonl`: v28 has run 7,560 generations since the seed (state gen 2,849,540) and logged
nothing, because both seeded populations start **above** the inherited hall's last search
score — the engine logs only improvements:

| key | inherited hall last search (gen) | seeded pop best | pop median | logs only below |
|---|---|---|---|---|
| CENTRES\|alt | 0.650593 (646662) | 0.676128 | 1.0221 | 0.650592 |
| CENTRES\|canonical | 0.754896 (1283923) | 0.765826 | 0.9018 | 0.754895 |

So the island is not at the frontier of its own hall: it re-starts from the gen-51682 genome
(search 0.676128 on alt), which is 0.025535 *worse* than the best alt genome v24's hall already holds,
and 0.010930 worse on canonical. Until the mutants recover that ground no entry can appear, and
the seeded genome's click pass is not re-tested by any new row of the hall.

## 8 · What this audit does not establish

- (C) on the canonical footing of gen 51682 is **not** computed. The null genome of that
  generation is not in `state.pkl` and replaying 2.8M generations is not an audit. Proxy
  nulls give a ≥ 19.26% margin; the test itself remains open.
- No gate word moves and nothing is adopted. v24 gen 51682 is a **candidate** for the CENTRES
  lane and nothing else. Its content is a family step plus a gas-fraction slope, which is why
  the size of the (B) margin matters more than the fact of the pass.
- The halls hold only search-score improvements, so "no entry" is not "no genome of that
  kind was visited", and v28's inherited `hof` (27 CENTRES entries carried in `state.pkl`) is
  not evidence of v28 progress. This audit reads the hall files, which is why v28 contributes
  0 entries.
- The click verdict is **not a property of the genome**: (C) is measured against the null
  population of the *key* the genome was found under, and (A)-(D) against the *draw* of the
  sealed third. §4e shows the same genome passing under one key/draw and failing under
  another. Any follow-up should re-grade a candidate on a fresh split and a fixed null
  population before treating it as a lane candidate.
- (B) knife-edge passes are called out separately (§3b): a 1e-12 (B) pass is a tie with the
  no-parameter baseline, not evidence for a genome.

## Appendix A · Every hall entry with `gates_passed` ≥ 1

The five gates of the card (G13a, G2, G10c, G11a, CENTRES) cover seven families: G13a, G2,
HUD-G10c, KiDS-G11a, KiDS-ISO, SLACS, X-COP. `fam` columns count how many of those seven pass
their own (A)+(B)+(D) — or their datum test for the two non-sealable ones — on that footing.
**SPARC is not among the seven**: it belongs to every target family set but to no gate, so a
7/7 row says nothing about the SPARC control. `gates can / alt` counts gates passing on that
footing; `gates_passed` (GP) is the engine's key and needs both.

| run | gen | key | formula | GP | gates | gates can / alt | fam can / alt (of 7) |
|---|---|---|---|---|---|---|---|
| v24 | 4 | G10c\|alt | `sq(fg)` | 2 | G13a+G2 | 2 / 2 | 3 / 3 |
| v24 | 5 | G10c\|canonical | `fg` | 1 | G2 | 1 / 1 | 2 / 1 |
| v24 | 6 | G13a\|alt | `lz1` | 1 | G2 | 1 / 1 | 1 / 1 |
| v24 | 7 | G13a\|canonical | `lz1` | 1 | G2 | 1 / 1 | 1 / 1 |
| v24 | 28 | G2\|alt | `sqrt(sqrt(mul(lz1, neg(lMb))))` | 1 | G2 | 2 / 1 | 2 / 1 |
| v24 | 36 | G13a\|alt | `max(lz1, lyN)` | 1 | G2 | 1 / 1 | 1 / 1 |
| v24 | 38 | G2\|alt | `sqrt(max(sqrt(lz1), lrta))` | 1 | G2 | 2 / 1 | 2 / 1 |
| v24 | 46 | G13a\|alt | `sqrt(lz1)` | 1 | G2 | 1 / 1 | 1 / 1 |
| v24 | 58 | G2\|alt | `sqrt(sqrt(tanh(lz1)))` | 1 | G2 | 2 / 1 | 2 / 1 |
| v24 | 78 | G2\|alt | `sqrt(sqrt(lz1))` | 1 | G2 | 2 / 1 | 2 / 1 |
| v24 | 82 | CENTRES\|alt | `sqrt(sqrt(lz1))` | 1 | G2 | 2 / 1 | 2 / 1 |
| v24 | 306 | G13a\|alt | `sqrt(max(lyN, lz1))` | 1 | G2 | 1 / 1 | 1 / 1 |
| v24 | 51682 | CENTRES\|alt | `add(sqrt(log(lz1)), fg)` | 1 | CENTRES | 1 / 1 | 2 / 1 |
| v24 | 93019 | G2\|canonical | `min(sq(div(-0.563, lSig)), lz1)` | 1 | G2 | 1 / 1 | 2 / 2 |
| v24 | 93159 | G2\|canonical | `min(sq(div(-0.547, lSig)), lz1)` | 1 | G2 | 1 / 1 | 2 / 2 |
| v24 | 248033 | CENTRES\|canonical | `min(lz1, 0.031)` | 1 | G2 | 1 / 1 | 2 / 2 |
| v24 | 248793 | CENTRES\|canonical | `min(lz1, 0.032)` | 1 | G2 | 1 / 1 | 2 / 2 |
| v24 | 327890 | ALL\|alt | `sub(sqrt(lyN), div(lz1, lz1))` | 2 | G13a+CENTRES | 2 / 2 | 4 / 4 |
| v24 | 342700 | ALL\|alt | `sub(sqrt(lyN), div(min(lz1, 0.117), l...` | 2 | G13a+CENTRES | 2 / 2 | 5 / 4 |
| v24 | 346860 | ALL\|alt | `sub(sqrt(lyN), div(min(lz1, 0.103), l...` | 1 | CENTRES | 2 / 1 | 4 / 2 |
| v24 | 347320 | ALL\|alt | `sub(sqrt(lyN), div(min(lz1, 0.109), l...` | 1 | CENTRES | 2 / 1 | 4 / 3 |
| v24 | 348020 | ALL\|alt | `sub(sqrt(lyN), div(min(lz1, 0.111), l...` | 1 | CENTRES | 2 / 1 | 5 / 3 |
| v24 | 348900 | ALL\|alt | `sub(sqrt(lyN), div(min(min(lz1, sq(su...` | 1 | CENTRES | 3 / 1 | 5 / 2 |
| v24 | 349160 | ALL\|alt | `sub(sqrt(lyN), div(min(min(lz1, sq(su...` | 2 | G13a+CENTRES | 3 / 2 | 5 / 3 |
| v24 | 354360 | ALL\|alt | `sub(sqrt(lyN), div(min(min(lz1, sq(su...` | 1 | CENTRES | 3 / 1 | 5 / 2 |
| v24 | 1280113 | CENTRES\|canonical | `min(lz1, exp(mul(-0.492, lSig)))` | 1 | G2 | 1 / 1 | 2 / 1 |
| v24 | 1280383 | CENTRES\|canonical | `min(lz1, exp(mul(-0.491, lSig)))` | 1 | G2 | 1 / 1 | 2 / 1 |
| v24 | 1280603 | CENTRES\|canonical | `min(lz1, exp(mul(-0.489, lSig)))` | 1 | G2 | 1 / 1 | 2 / 1 |
| v24 | 1282193 | CENTRES\|canonical | `min(lz1, exp(mul(-0.486, lSig)))` | 1 | G2 | 1 / 1 | 2 / 1 |
| v24 | 1283923 | CENTRES\|canonical | `min(lz1, exp(mul(-0.487, lSig)))` | 1 | G2 | 1 / 1 | 2 / 1 |
| v25 | 4 | G10c\|alt | `fg` | 1 | G2 | 1 / 1 | 2 / 1 |
| v25 | 5 | G10c\|canonical | `fg` | 1 | G2 | 1 / 1 | 2 / 1 |
| v25 | 7 | G13a\|canonical | `lz1` | 1 | G2 | 1 / 1 | 1 / 2 |
| v25 | 8 | G2\|alt | `sqrt(lz1)` | 1 | G2 | 1 / 1 | 2 / 2 |
| v25 | 17 | G13a\|canonical | `sqrt(neg(lz1))` | 1 | G2 | 1 / 1 | 1 / 2 |
| v25 | 22 | CENTRES\|alt | `sqrt(sqrt(lz1))` | 1 | G2 | 1 / 2 | 2 / 3 |
| v25 | 25 | G10c\|canonical | `sq(fg)` | 2 | G13a+G2 | 2 / 2 | 3 / 2 |
| v25 | 26 | G13a\|alt | `sqrt(lz1)` | 1 | G2 | 1 / 1 | 1 / 2 |
| v25 | 27 | G13a\|canonical | `sqrt(lz1)` | 1 | G2 | 1 / 1 | 1 / 2 |
| v25 | 33 | CENTRES\|canonical | `sqrt(min(sqrt(div(lz1, -1.311)), sq(l...` | 1 | G2 | 1 / 1 | 2 / 2 |
| v25 | 34 | G10c\|alt | `sq(fg)` | 2 | G13a+G2 | 2 / 2 | 3 / 2 |
| v25 | 43 | CENTRES\|canonical | `sqrt(sqrt(lz1))` | 1 | G2 | 1 / 2 | 2 / 3 |
| v25 | 188 | G2\|alt | `sqrt(sqrt(lz1))` | 1 | G2 | 1 / 2 | 2 / 3 |
| v25 | 199 | G2\|canonical | `sqrt(sqrt(lz1))` | 1 | G2 | 1 / 2 | 2 / 3 |
| v25 | 324 | G10c\|alt | `exp(neg(sub(sub(lSig, lyN), lz1)))` | 1 | G2 | 1 / 1 | 1 / 2 |
| v25 | 537 | G13a\|canonical | `max(sqrt(lz1), lyN)` | 1 | G2 | 1 / 1 | 1 / 2 |
| v25 | 2211 | ALL\|canonical | `add(lMb, div(sub(log(lVb), log(fg)), ...` | 1 | CENTRES | 1 / 1 | 2 / 2 |
| v25 | 2271 | ALL\|canonical | `add(lMb, div(sub(-1.719, log(fg)), lVb))` | 1 | CENTRES | 1 / 1 | 3 / 2 |
| v25 | 2341 | ALL\|canonical | `add(lMb, div(sub(lVb, log(fg)), lVb))` | 1 | CENTRES | 1 / 1 | 2 / 2 |
| v25 | 5571 | ALL\|canonical | `mul(sq(lMb), sub(sub(lMb, exp(fg)), l...` | 1 | CENTRES | 1 / 1 | 1 / 3 |
| v25 | 10170 | ALL\|alt | `sub(mul(lyN, lz1), max(sub(fg, div(lz...` | 1 | G2 | 2 / 2 | 2 / 3 |
| v25 | 10290 | ALL\|alt | `sub(mul(lyN, lz1), max(sub(add(fg, lz...` | 1 | G2 | 3 / 1 | 3 / 1 |
| v25 | 10330 | ALL\|alt | `sub(mul(lyN, lz1), max(sub(add(fg, sq...` | 1 | G2 | 2 / 1 | 2 / 1 |
| v25 | 13960 | ALL\|alt | `sub(mul(lyN, lz1), max(sub(add(fg, sq...` | 1 | G2 | 3 / 1 | 4 / 1 |
| v25 | 14240 | ALL\|alt | `sub(mul(lyN, lz1), max(sub(add(fg, sq...` | 1 | G2 | 3 / 1 | 4 / 1 |
| v25 | 14500 | ALL\|alt | `sub(mul(lyN, lz1), max(sub(add(fg, sq...` | 1 | G2 | 3 / 1 | 4 / 1 |
| v25 | 14940 | ALL\|alt | `sub(mul(lyN, lz1), max(sub(add(fg, sq...` | 1 | G2 | 3 / 1 | 4 / 1 |
| v25 | 23490 | ALL\|alt | `sub(mul(lyN, lz1), max(sub(add(fg, sq...` | 1 | G2 | 3 / 1 | 4 / 1 |
| v25 | 44790 | ALL\|alt | `sub(mul(lyN, lz1), max(sub(add(fg, sq...` | 1 | G2 | 3 / 1 | 4 / 1 |
| v26 | 1 | G11a\|canonical | `lz1` | 1 | G2 | 1 / 1 | 1 / 1 |
| v26 | 8 | G11a\|alt | `div(min(add(fg, 1.771), div(-0.942, -...` | 1 | G11a | 1 / 1 | 1 / 1 |
| v26 | 10 | G11a\|alt | `div(min(add(fg, 1.771), lz1), sub(mul...` | 2 | G2+G11a | 2 / 2 | 2 / 2 |
| v26 | 12 | G11a\|alt | `div(max(add(fg, 1.771), lz1), sub(mul...` | 1 | G11a | 1 / 1 | 1 / 1 |
| v26 | 20 | G11a\|alt | `div(lVb, sub(mul(lrta, lVb), max(lz1,...` | 1 | G11a | 1 / 1 | 1 / 1 |
| v26 | 24 | G11a\|alt | `div(min(exp(lSig), lz1), sub(mul(lrta...` | 2 | G2+G11a | 2 / 2 | 3 / 2 |
| v26 | 148 | G11a\|alt | `div(min(log(lSig), lz1), sub(mul(lrta...` | 1 | G2 | 1 / 1 | 2 / 2 |
| v26 | 167 | G11a\|canonical | `div(fg, lyN)` | 1 | G2 | 1 / 1 | 2 / 1 |
| v26 | 277 | G11a\|canonical | `exp(div(fg, neg(lSig)))` | 1 | G13a | 1 / 1 | 1 / 1 |
| v26 | 406 | G11a\|alt | `div(min(log(lSig), lz1), sub(mul(lrta...` | 2 | G13a+G2 | 2 / 2 | 3 / 3 |
| v26 | 436 | G11a\|alt | `div(log(lSig), sub(mul(lrta, 1.15), d...` | 1 | G13a | 1 / 1 | 2 / 2 |
| v26 | 458 | G11a\|alt | `div(log(lSig), sub(mul(lrta, 1.13), d...` | 1 | G13a | 1 / 1 | 2 / 2 |
| v26 | 500 | G11a\|alt | `div(log(lSig), sub(mul(lrta, 1.128), ...` | 1 | G13a | 1 / 1 | 2 / 2 |
| v26 | 549 | G11a\|canonical | `exp(div(-0.43, lSig))` | 1 | G13a | 1 / 1 | 1 / 1 |
| v26 | 554 | G11a\|alt | `div(log(lSig), sub(mul(lrta, 1.089), ...` | 1 | G13a | 1 / 1 | 2 / 2 |
| v26 | 683 | G11a\|canonical | `exp(div(-0.409, lSig))` | 1 | G13a | 1 / 1 | 1 / 1 |
| v26 | 775 | G11a\|canonical | `exp(div(-0.412, lSig))` | 1 | G13a | 1 / 1 | 1 / 1 |
| v26 | 951 | G11a\|canonical | `exp(div(-0.416, lSig))` | 1 | G13a | 1 / 1 | 1 / 1 |
| v26 | 4111 | G11a\|canonical | `div(exp(div(-0.485, lSig)), sub(lz1, ...` | 1 | G13a | 1 / 1 | 1 / 1 |
| v26 | 4207 | G11a\|canonical | `div(exp(div(-0.483, lSig)), sub(lz1, ...` | 1 | G13a | 1 / 1 | 1 / 1 |
| v26 | 4227 | G11a\|canonical | `div(exp(div(-0.477, lSig)), sub(lz1, ...` | 1 | G13a | 1 / 1 | 1 / 1 |
| v26 | 4237 | G11a\|canonical | `div(exp(div(-0.474, lSig)), sub(lz1, ...` | 1 | G13a | 1 / 1 | 1 / 1 |
| v26 | 5731 | G11a\|canonical | `div(exp(div(-0.475, lSig)), sub(lz1, ...` | 1 | G13a | 1 / 1 | 1 / 1 |

82 entries. 23 of them pass a gate on **one** footing only (a gate needs both); 46 pass G2
and nothing else. Not one of them is a click: the click rule never reads `gates_passed`.

---

Files in this lane: `cf_lib.py` (rule + parsers), `frontier_audit.py` → `frontier_audit.json`,
`gen51682_probe.py` → `gen51682_probe.json`, `make_report.py` → this file. Read-only over the
record; written only under this lane dir.
