# R1: independent repeat on sets A, B and X (2026-12-21)

**Verdict (COMPUTED).** The settling cloud's gain over the round relation on set B repeats (+17 to +35 in ten versions), but at 1.8 to 2.1 errors, not 2.5.
FITS, NOT A THEORY is borderline. My first run, made before I opened the lead's fit files, misses one A13 condition by a hair (leftover beyond two lengths -0.54 +- 0.25, 2.2 errors): NOT FOUND.
Seven of ten versions give FITS, NOT A THEORY; three of those seven are FRAGILE. Treat it as FITS, NOT A THEORY, FRAGILE.
H1 NOT CONFIRMED and H3 CONFIRMED, FRAGILE repeat. H2 repeats on set B; on A and B together the action's field stays rejected, but the common size leans below 0.
Information only. No gate word moves. kappa = 1/2 and 0.02 stay FITTED; nothing was fitted to set B. Footings are not pooled.

## What was done
- `r1_field.py`: own solver (finite volumes in ln r and cos theta), own mass model, own enclosed mass. Mass is counted inside a SPHERE, stars exponential in height (0.196 Rd^0.633), gas a Gaussian layer. Thin rings instead: `B_ring`.
- `r1_fit.py`: likelihood in ln V, mass-to-light marginalised, a0 free or at each footing, whole galaxies resampled 1000 times. Reused from D2: `d2_core.py` (masks, noise) and `d2_gas.py` (gas layer, random motion). Eleven curves already corrected (three of them "probable") get no random-motion term.
- Order of work: runs B, A, AB, X, second noise, own tables and rings were written before the lead's fit files were read. The BRIEF2 numbers were known from the start. The options q, lin were added after, to explain differences; `plus` follows D2's ablation and uses the lead's beam matrices.

## Size A of the action's disc effect (a0 free; common | own sizes)
| | lead B | mine B | lead A and B | mine A and B |
|---|---|---|---|---|
| clean | +0.09 +- 0.31 | -0.26 +- 0.27, +0.08 +- 0.30 | -0.09 +- 0.22 | -0.46 +- 0.18, -0.16 +- 0.20 |
| inside, to 65 deg | +0.87 +- 0.40 | +0.46 +- 0.40, +0.84 +- 0.38 | +0.59 +- 0.30 | +0.09 +- 0.30, +0.48 +- 0.28 |
| inside, above 65 | +0.91 +- 0.52 | +0.29 +- 0.35, +0.64 +- 0.30 | +1.31 +- 0.37 | +0.65 +- 0.31, +0.84 +- 0.28 |
| beyond | -0.80 +- 0.39 | -0.87 +- 0.28, -0.64 +- 0.36 | -0.88 +- 0.20 | -0.96 +- 0.19, -0.84 +- 0.22 |

- H1: difference -0.17 +- 0.53 on B. NOT CONFIRMED.
- H2: first column holds. Second column: -0.46 is 2.6 errors from 0, so the strict word of my first run is WEAK. With second noise (-0.20 +- 0.19) or the lead's pieces (-0.36 +- 0.21) it is CONFIRMED. A = 1 and +0.75 are rejected by more than 3 errors every time.
- H3: CONFIRMED. FRAGILE: own sizes reach 1.8 errors on B, second noise 1.6.

## Gains over the round relation, clean, a0 free
| | lead | mine, first run | second noise | fitted in speed, lead's pieces |
|---|---|---|---|---|
| settling, A | +30.6 = 2.6 e | +21.8 = 1.3 e | +12.0 = 0.9 e | |
| settling, B | +32.8 = 2.5 e, +14.4 w/o best 3 | +26.3 = 1.9 e, +9.4 | +17.5 = 1.8 e, +4.5 | +34.4 = 2.1 e, +13.8 |
| settling, X | +19.3 = 1.8 e | +12.2 = 0.9 e, -1.2 | +6.1 = 0.7 e | |
| hollow, B | +42.5 = 1.3 e | +1.5 = 0.0 e | -2.1 | +37.4 = 1.1 e |
| round cloud, B | -16.1 = -1.6 e | +16.3 = 1.4 e | +0.6 | +9.0 = 0.7 e |

Settling on B: over the action +85 = 3.1 e (lead +60). Leftover inside -0.15 +- 0.38, beyond -0.54 +- 0.25 (own -0.44 +- 0.28). Canonical a0 +20.4 = 1.5 e, alternative +24.8 = 1.7 e; with second noise the canonical gain is only +7.3.
All words: `r1_words.out`. All runs: `r1_table.out`.

## Differences explained
- Hollow cloud: speed against ln V. In ln V, NGC5585 (-25) and UGC11820 (-21) cancel the gain; fitted in speed it returns (+30.5). It depends on the noise model.
- Round cloud: sign differs in the clean sample and I did NOT trace it. My sphere masses and flux agree with the lead's within 0.2 per cent (median), and the lead's own ingredients in my fit still give +17. The word is the same: the inner leftover is +1.16 +- 0.38, NOT FOUND in all ten versions.

## Check of the action's tables T
Own solver, all 153 galaxies: median rms difference in ln V 0.002 inside and 0.004 beyond; the effect is 0.061. 90 per cent of galaxies are within 0.018 and 0.030.
Outliers (IC2574 0.12, UGC01281 0.10, UGC08286 0.07) are a fault on MY side: my gas inversion puts 6 to 11 times the catalogue gas there, mostly outside the last point. Refitting set B with my own tables: settling +27.6.

## Weak
The gain is under or near 2 errors. Beyond two lengths it nearly vanishes without the best three (+1.8). Set X adds little. Data, mass models and the D2 gas layer are shared with the lead.

Rerun: `python3 r1_field.py mass; python3 r1_field.py field ABX; ./run.sh; python3 r1_table.py; python3 r1_words.py; python3 r1_why.py; python3 r1_table_check.py`
