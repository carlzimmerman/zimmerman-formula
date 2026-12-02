# OCR1 AMENDMENT A1: one frozen headline statistic, form B against LCDM's own prediction, with its forecast

2026-12-02. Committed alone, before any Gaia DR4 row is read by this lane (the DR4 fetch queue has not returned a
row; ESA has answered HTTP 429 all afternoon). Asked for by the owner through the coordinating session ("crispy
differentiation"; "a win only counts as undeniable if it was frozen first"). Criteria sections 1-10 unchanged; this
adds one statistic, its rule and its forecast. Adopts nothing.

## What I had seen when writing this (disclosed)

- The twin gate's full run had not finished. A dev run (4 seeds, 40 draws) is not a gate.
- A dev check of the pipeline on the DR3 BHB file (its own DR3 proper motions, 20 draws): s = -0.175, V30..V60 =
  198.4 / 188.7 / 181.5 / 175.8. DR3, not DR4; seen before this choice. It is the reason this file says it.
- The predictions below and the forecast `ocr1_forecast.py` / `ocr1_forecast.out` (mocks only).

## Candidates and the two predictions (computed from the sealed files through MWB1 and LFL1, unchanged)

| statistic | form B canonical | form B alt | LCDM predicted halo (4 masses x 5 baryon variants) | gap B to LCDM |
|---|---|---|---|---|
| halo slope s = ln(V60/V30)/ln 2 | -0.0904 .. -0.0866 | -0.0840 .. -0.0806 | -0.1865 .. -0.1151 | 0.025 can / 0.031 alt |
| V60 / V20 | 0.889 .. 0.897 | 0.897 .. 0.904 | 0.811 .. 0.877 | 0.012 / 0.020 (two tracers) |
| disc slope 15-22 | -0.172 .. -0.149 | -0.159 .. -0.137 | -0.215 .. -0.144 | overlap: 0 |
| disc slope 15-27.5 | -0.157 .. -0.137 | -0.145 .. -0.126 | -0.209 .. -0.138 | overlap: 0 |

Form B's flat asymptote shows as the shallow halo slope; LCDM's predicted halo falls faster at 30-60 kpc for every
mass. That is the only place the two bands part.

## Forecast sigma (DR4-like mocks, `ocr1_forecast.out`, 3 seeds per truth, 100 draws)

| route | sigma_s total | stars only | 
|---|---|---|
| HB (1,444 DESI BHB, line of sight) | 0.064 | 0.051 |
| HR (10,000 RRab, DR4 proper motions) | 0.044 | 0.015 |

The density profile (a_out +- 0.115) and the anisotropy errors dominate HR; more stars do not help.
**Forecast separation (band gap / sigma_s), HR: 0.57 sigma canonical, 0.70 sigma alt. Under 2 sigma: this test
cannot give a crispy win or a crispy loss with today's density profile.** It is still the best statistic found; the
V60/V20 ratio is worse (about 0.4 sigma) and the disc slopes do not separate at all.

## The headline (frozen)

**H1 = s from the HR route** (the fitted exponent of V_c = V40 (r/40)^s over 20-80 kpc; criteria section 5), with
sigma_s = half the 16-84 % width of its 300 draws (stars + density profile + beta). HB's s is reported beside it as a
second number, not a label of the headline.

d_B = distance of s from form B's band for the footing, in sigma_s (0 inside); d_L = the same for LCDM's predicted band
-0.1865 .. -0.1151 (one band, both footings).
- **B PREFERRED**: d_B <= 2 and d_L >= 3
- **LCDM PREFERRED**: d_L <= 2 and d_B >= 3
- **BOTH EXCLUDED**: d_B >= 3 and d_L >= 3
- **LEVEL**: anything else.
Per footing, canonical and alt, never pooled. FRAGILE if a criteria section 7 bracket of HR changes the word. If HR's
gate D1 fails or TW-H HR fails as frozen, the word is NO VERDICT with the as-computed word printed after it.
**Reachability, stated plainly (at sigma_s = 0.044).** B PREFERRED needs d_L >= 3 (s >= +0.017) and d_B <= 2
(s <= +0.001 canonical, +0.007 alt): **unreachable on both footings**. LCDM PREFERRED needs d_B >= 3 and d_L <= 2:
reachable only for s in about -0.275 .. -0.222 (canonical; alt -0.275 .. -0.216). BOTH EXCLUDED: s below about -0.32
or above about +0.05. Otherwise LEVEL. The rule is asymmetric because form B's band is narrow and sits next to the
LCDM band's shallow edge: this statistic can only tie with or lose to LCDM's prediction. Expected word: LEVEL.
Status: INFORMATION, as criteria section 1.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
