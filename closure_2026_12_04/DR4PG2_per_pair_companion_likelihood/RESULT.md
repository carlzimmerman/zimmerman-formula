# DR4PG2 result: a per-pair companion likelihood from DR4TR1's forward model

**POST HOC with respect to the data velocities (seen by DR4PG1). Information only. No data run was made.** The registered
Gaia DR4 wide-binary label stays UNDECIDED on both footings. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and
P9 stay ADOPTED. Nothing is adopted. Nothing here says the data confirm, support, rule out, close or prove anything.

Order of work (local commits): criteria alone b1f7e8952e; code before any mock sky d8dce85aad; skies, tables, calibration,
twins, second path and forecast a4c4dbfd61 ( `pg2_cal.out` / `pg2_cal.json`, `pg2_tables_*.out`). No departures.
A smoke test on NR sky 0 and C sky 0 (TP6c) was run before the calibration, with no code change after it. No network; nothing
written outside this folder; `dr4ea1/` never read. `pg2_data.py` is committed unrun: it refuses to run because a mock-sky
line failed.

## The word

| footing | estimand | word |
|---|---|---|
| canonical | gamma (TP6, declared shape) | **NO WORD** (K1 and K2 failed on planted TP6 skies; no data run) |
| canonical | A_BL | **NO WORD** (K1, K2 and twin a failed on planted BL skies; no data run) |
| alt | gamma (TP6) | **NO WORD** (K1 and K2 failed on planted TP6 skies; no data run) |
| alt | A_BL | **NO WORD** (K1, K2 and twin a failed on planted BL skies; no data run) |

The frozen rule (criteria section 9) allows a data run only when every mock-sky line passes. Ten did not, so there is no
data number in this lane.

## In plain words

**The companion model now works on mock skies.** DR4PG1's estimator was pulled by the record's central population of hidden
companions by +0.57 in A_TP6 (+3.2 sigma). Here each pair's velocity is a mixture of three states: no companion, a companion
on one star, a companion on both. Each state's velocity distribution comes from 2,048 runs of the full forward model for that
pair, with its own distance, magnitudes, masses, orbit pool, photocentre wobble, RUWE and vetoes. The likelihood is
conditioned on the pair's observed RUWE bin, and the companion fraction scale f is free.

On the same kind of companion skies the new rung LC reads:
- -0.19 to -0.30 sigma from zero (DR4PG1's L2: +3.1 to +3.6 sigma).
- A/sigma >= 2 in 0 to 2 % of skies (L2: 87-95 %).
- f = 0.97, where the truth is 1.0, with a companion share of 0.266.
- A goodness of fit that never rejects at p < 0.05 (L2 rejects in 100 % of skies).

It also holds when the population is wrong:
- On DR4TR1's HI corner (more companions, shorter periods, more low-mass companions, e < 0.5), it reads -0.42 to -0.46 sigma
  with f 1.55.
- On the LO corner, it reads +0.44 to +0.49 sigma with f 0.64.
- Both are inside one error, and coverage is 0.63-0.73.

An independent second path agrees to 0.10 sigma (SD) with a mean offset of 0.03 sigma.

**What fails is the template, not the companions.** On skies with a template planted and no companions, LC reads low:
- TP6: 0.943 (canonical) and 0.925 (alt) where the truth is 1. That is -0.52 / -0.84 sigma-bar against a mark of 0.2.
  Coverage is 0.60 / 0.49.
- BL: 0.842 and 0.802, that is -4.8 / -7.5 sigma-bar. Coverage is about 0.

The cause is the template model: one per-pair shift ln(1 + A (b - 1)), with b from a first-order (score-matched) response.
That is DR4PG1's K1 shortfall again, larger for BL in this version, because the score-matched b sits about 15 % above
DR4PG1's median-ratio b. A first-order response overshoots for large boosts. The same shift model, applied to companion
states whose wobble is not boosted, costs more when a template and companions are both present: the TC skies read 0.75 / 0.78
(TP6) and 0.70 / 0.68 (BL) where the truth is 1.

So the accuracy problem has moved. Companions are handled to within half an error on every population tried. A boost is not
yet recovered to the 0.2-sigma mark.

## Calibration table (U+V, rung LC; mock skies only; sigma-bar = mean reported sigma_A)

| line | TP6c | TP6a | BLc | BLa |
|---|---|---|---|---|
| K1 Newton / planted (mark 0.2) | -0.004 / **-0.52 FAIL** | -0.003 / **-0.84 FAIL** | -0.015 / **-4.76 FAIL** | -0.007 / **-7.47 FAIL** |
| K2 coverage Newton / planted (63-73 %) | **74.0** / **60.0 FAIL** | 73.0 / **49.0 FAIL** | 72.5 / **1.0 FAIL** | 73.0 / **0.0 FAIL** |
| K3 SD / sigma_CR(L2) (within 25 %) | 0.874 PASS | 0.880 PASS | 0.882 PASS | 0.883 PASS |
| K4 Newton skies with p < 0.05 (<= 10 %) | 2.0 % PASS | 1.5 % PASS | 1.5 % PASS | 1.5 % PASS |
| **K5** central companions C: mean / cover | -0.30 / 0.617 PASS | -0.28 / 0.567 PASS | -0.19 / 0.667 PASS | -0.20 / 0.667 PASS |
| **K6** HI corner: mean / cover | -0.45 / 0.700 PASS | -0.46 / 0.700 PASS | -0.42 / 0.733 PASS | -0.43 / 0.733 PASS |
| **K6** LO corner: mean / cover | +0.46 / 0.633 PASS | +0.44 / 0.633 PASS | +0.49 / 0.633 PASS | +0.48 / 0.633 PASS |
| twin a (planted within 1 sigma-bar) | -0.52 PASS | -0.84 PASS | **-4.76 FAIL** | **-7.47 FAIL** |
| twin b (C: mean within 0.5, A/sigma >= 2 in <= 10 %) | -0.30, 0 % PASS | -0.28, 0 % PASS | -0.19, 1.7 % PASS | -0.20, 1.7 % PASS |
| twin b, DR4PG1's L2 on the same skies (not gated) | +3.17, 88 % | +3.12, 87 % | +3.57, 95 % | +3.58, 93 % |
| twin c (trend: LC / L0, sigma-bar) | +0.06 / +39.2 PASS | +0.06 / +39.0 PASS | +0.05 / +36.2 PASS | +0.05 / +36.4 PASS |
| twin d (mass +5 %: L1, L2, LC) | 0.000 PASS | 0.000 PASS | 0.001 PASS | 0.001 PASS |
| second path (mean / SD of A1 - A2; marks 0.1 / 0.3) | +0.027 / 0.102 PASS | +0.025 / 0.097 PASS | +0.033 / 0.097 PASS | +0.039 / 0.097 PASS |

The K2 Newton value of 74.0 % for TP6c is one percentage point over the band. On Newton skies the reported sigma is about
9 % larger than the scatter: SD / sigma-bar is 0.91-0.93.

Sky counts: NR 200, planted 100 per template, C 60, HI 30, LO 30, TC 30 per template. The twins use NR skies 0-39. The second
path uses NR 0-39 and C 0-29.

## Companion fractions (mock skies; no data run, so no data fraction)

| skies (truth) | fitted f, median | model share of pairs with a companion |
|---|---|---|
| Newton NR (f = 0) | 0.001 (at the bound 0 in 92 of 200) | 0.000 |
| central C (f = 1) | 0.969 | 0.266 |
| HI corner | 1.548 | 0.452 |
| LO corner | 0.643 | 0.170 |
| planted, no companions | 0.000 | 0.000 |
| TC (template + C) | 0.96 (TP6), 0.87-0.88 (BL) | 0.24-0.26 |

The table skies (f = 1.5, central shape) leave 36-49 % of passing pairs with at least one companion. The rest are thrown out
by the vetoes and redrawn.

## Error budget in gamma (U+V, TP6; mock skies)

- Statistical bound at L2 with this lane's template response: sigma_CR(A) 0.109 (canonical) and 0.088 (alt), that is 0.0079
  in gamma on both footings.
- LC on Newton skies: scatter 0.095 / 0.077 in A, 0.0069 in gamma. Mean reported sigma 0.104 / 0.084.
- Freeing the companions (f) costs about 10-15 % in sigma on companion skies: sigma-bar 0.122 / 0.099 against 0.104 / 0.084.
  Under companions, sigma_gamma is 0.0089 (both footings).
- Systematics measured on mock skies:
  - Companion population wrong: -0.45 to +0.49 sigma (HI / LO corners).
  - Central companions: -0.2 to -0.3 sigma.
  - Template response: -0.06 / -0.08 in A for TP6 (-0.004 / -0.007 in gamma) and -0.16 / -0.20 for BL.
  - Template plus companions together: -0.25 / -0.22 in A for TP6 (-0.018 / -0.020 in gamma).
  - A distance trend of D_UV's size: +0.06 sigma.
  - A +5 % mass scale: 0.00.

## Forecast (printed before any data run would have been allowed; U+V, LC, under the central companions)

| | canonical | alt |
|---|---|---|
| TC_TP6 skies with A/sigma >= 3 | 1.000 | 1.000 |
| C skies with (1 - A_TP6)/sigma >= 3 | 1.000 | 1.000 |
| TC_BL skies with A_BL/sigma >= 3 | 1.000 | 1.000 |
| C skies with (1 - A_BL)/sigma >= 3 | 1.000 | 1.000 |
| C skies with (A_floor - A_TP6)/sigma >= 3 (declared shape at the band floor) | 1.000 | 1.000 |
| mean sigma_gamma | 0.0089 | 0.0089 |
| mean A on TC skies (truth 1): TP6 / BL | 0.754 / 0.700 | 0.779 / 0.678 |

There is power to spare even under companions. The last row shows the catch: under companions a planted boost reads 22-32 %
low, so the 3-sigma separations hold for A but not for an unbiased gamma.

## What limits it now

1. **The template response.** One per-pair shift with a first-order response does not recover a planted boost to 0.2 sigma.
   It fails worst for BL, the large boost. The cure, untried here, is a per-pair planted density on a grid in A (paired skies
   at A = 0, 0.5, 1, 1.5, interpolated) in place of a shift. It also needs the template applied inside the companion-state
   tables, so that a boost acts on the orbit and not on the wobble.
2. **The companion model on real data is untested.** On mocks the model is its own truth, up to a wrong shape (K6). DR4TR1
   and DR4TD1 found that the forward model misses the data in close pairs: the RUWE a close partner's light adds, and a
   detector that is too distance-dependent. The data's goodness of fit (line set before any data run: p >= 0.01) is where
   that would show. It was not reached.
3. Not limiting: counting statistics (+-0.007-0.009 in gamma), the distance trend, the mass scale, and the numerics (second
   path within 0.1 sigma).

## Two readings, at equal strength

No data number exists in this lane, so there is no excess to read. For DR4PG1's excess, this lane adds one thing at equal
weight to both readings:
- *Contamination:* the record's companion population is now absorbed without bias on mocks, so a companion model of this
  kind can be put to the data.
- *A real boost:* that same estimator would currently read a real boost 6-30 % low.

## Compute

- Skies: 12,967 CPU-s, 54 min wall.
- Tables: about 3 min.
- Calibration: 75,676 CPU-s, 5.3 h wall at 4 niced processes. Fits under 4-way load averaged about 30 s, against 1-2 s
  alone; the memory-mapped tables are random-access.
- About 6.3 h wall in all. Memory free stayed at 93 %.
- Work files (6.5 GB of tables, skies) are under `work/`, git-ignored.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
