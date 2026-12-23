# Blind second program: edge against inside, within single discs

162 galaxies (130 Apertif, 32 WALLABY), ordinary mass above 10^9. Own program (`lib.py`, `sample.py`, `core.py`). Choices in `CHOICES.md`, written before the real run. Footings never pooled.

## Main table (d = edge miss minus inside miss, slope on gas share x, dex per dex)

| model | d | errors | edge alone | inside alone | word |
|---|---|---|---|---|---|
| law, canonical | -0.069 +- 0.022 | -3.1 | -0.043 +- 0.023 | +0.026 +- 0.024 | BREAKS |
| law, alt | -0.067 +- 0.022 | -3.0 | -0.045 +- 0.023 | +0.022 +- 0.023 | BREAKS |
| halo tied to star mass | -0.004 +- 0.022 | -0.2 | -0.009 +- 0.021 | -0.007 +- 0.024 | HOLDS |
| halo tied to all ordinary mass | -0.025 +- 0.022 | -1.1 | -0.061 +- 0.022 | -0.036 +- 0.027 | HOLDS |

Error on canonical: redrawing 0.0195, star masses 0.005, gas 0.003, sizes 0.008, planted zero 0.003.

**Lane word: REPEATS on canonical, REPEATS on alt. Not FRAGILE: e1 to e8 all give REPEATS.**
**The law's own word BREAKS is fragile:** it sits on the 3-error line and is STRAINED in e3, e6, e7, e8.

| variant | n | canonical | alt | halo by stars | halo by all matter |
|---|---|---|---|---|---|
| e1 | 176 | -0.072 (-3.3) | -0.070 (-3.2) | -0.017 | -0.037 |
| e2 Apertif | 130 | -0.088 (-3.7) | -0.086 (-3.7) | -0.023 | -0.045 |
| e3 no first ring | 125 | -0.052 (-2.2) | -0.050 (-2.1) | +0.008 | -0.011 |
| e4 | 175 | -0.067 (-3.1) | -0.065 (-3.0) | -0.002 | -0.025 |
| e5 | 161 | -0.070 (-3.2) | -0.068 (-3.1) | -0.004 | -0.026 |
| e6 | 107 | -0.076 (-2.9) | -0.073 (-2.8) | -0.001 | -0.023 |
| e7 | 162 | -0.046 (-2.8) | -0.045 (-2.7) | -0.010 | -0.024 |
| e8 | 135 | -0.066 (-2.8) | -0.064 (-2.7) | -0.006 | -0.026 |
| WALLABY alone | 26 | +0.026 +- 0.065 | +0.028 +- 0.065 | +0.075 | +0.061 |

No halving: e3 keeps 75 per cent of the slope, e8 95 per cent. WALLABY alone would say CANNOT TELL.

## Attacks (canonical; sizes in dex per dex)

| attack | measured | verdict |
|---|---|---|
| **random star-mass errors, one per galaxy, 0.15 dex** | fake -0.016 (law true, 1,050 made-up samples); 0.11 gives -0.009, 0.20 gives -0.025 | **most dangerous** |
| distance goes with gas share | slope falls to -0.052 +- 0.017 with log D in the fit | real worry, not explained |
| first ring | -0.065 to -0.052 on the same galaxies | loses a fifth |
| full smearing, no correction at all | fakes +0.009 (main), -0.009 (e3), -0.007 (e8) | cannot make it |
| bulges: atlas light profiles in place of plain discs | -0.066; point-like bulges -0.071 | harmless |
| reach (r_last over disc length) | grows with x (+0.11 +- 0.04); in the fit -0.085 | strengthens it |
| warps | 143 steady discs -0.069; 19 warped -0.114 | harmless |
| single galaxies | drop-one -0.076 to -0.065; without the 8 most helpful -0.043, without 8 opposite ones -0.106 | no single culprit |

Five most influential: NGC4430 (last speed drops 96 to 79 +- 16, likely broken edge), PGC030282 (fine; largest x), UGC08560 (gas tilt 61, starlight about 36: suspect), NGC4592 (47 rings to 700 arcsec, falling and rising again: suspect), PGC1960313 (fine; pulls the other way).

**With the star-mass effect taken out** (my step, not in the rules; the plan step showed it before the real run): -0.053 (-2.4) and -0.051 (-2.3). Still REPEATS, law STRAINED. Then e3 is -0.038 (-1.6) / -0.036 (-1.5) = CANNOT TELL, so the word would be FRAGILE.
Made-up samples judged by the law: law true -0.016, halo by stars true -0.066, halo by all matter true -0.045. Seen: -0.069.

## What I think is wrong or unfair in the rules
1. The 0.003 for the planted zero is too small. Random star-mass errors of the size APF1 itself assumes fake a slope of the same sign, about -0.016. "Star masses cannot mimic it freely" is only true for a shift shared by all.
2. The smearing warning has the wrong sign for the main layout: here gas-rich discs are, if anything, less well resolved (beam over disc length 3.5 against 2.9).
3. REPEATS is easy to get: anything from about -0.044 to -0.106 passes. SPARC's own number may carry the same star-mass effect.
4. "Inside" is thin: one ring in 79 of 162 galaxies, only the innermost ring in 33.

## Limits of this program
Star-mass effect assumes 0.15 dex scatter. Halo model 2 is my own construction. SPARC names were matched by name only. Per-variant star-mass corrections rest on 80 samples each (+- 0.002 or a little more).
