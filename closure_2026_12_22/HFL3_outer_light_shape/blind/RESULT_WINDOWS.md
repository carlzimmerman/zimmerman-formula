# HFL3, windows with the measured outer light: blind repeat

Information only. Footings never pooled. kappa = 1/2, 5.41 and L* are fitted. Of this lane I opened only shape/F.json.

## Verdict

With the measured, rounder outer light, sharp balls (P) land on the all-red number: 0.146 (canonical), 0.161 (alt), measured 0.146 +- 0.015.
That is an average of a miss below and a miss above. By column the baseline lies 3.1 errors low, on, and 1.5 high (canonical); 2.9 low, on, and 2.3 high (alt).
With the measured errors alone the three columns give chi^2 12.0 (canonical) and 14.5 (alt) for 3 columns: a poor fit in mass trend. Most of the input ranges are wide enough to cover it.

## f with F = 0.42, 0.48, 0.74

| column | measured | P can | P alt | gauss can | gauss alt | poisson can | poisson alt |
|---|---|---|---|---|---|---|---|
| 10.0-10.5 | 0.202 +- 0.039 | 0.078 | 0.086 | 0.052 | 0.057 | 0.024 | 0.027 |
| 10.5-11.0 | 0.110 +- 0.022 | 0.119 | 0.131 | 0.089 | 0.097 | 0.050 | 0.055 |
| 11.0-11.5 | 0.163 +- 0.022 | 0.195 | 0.214 | 0.158 | 0.173 | 0.102 | 0.112 |
| all red | 0.146 +- 0.015 | 0.146 | 0.161 | 0.114 | 0.125 | 0.069 | 0.076 |

P, all F at lo (three columns, then all red): canonical 0.067 0.101 0.164, 0.123; alt 0.074 0.111 0.179, 0.135.
P, all F at hi: canonical 0.092 0.140 0.234, 0.174; alt 0.101 0.154 0.256, 0.191.
F = 1 returns my earlier numbers for all windows and both footings: PASS (differences below 1e-15).

## Range and words, P

"Half the bin" is read as 0.25 dex. The frozen list of HFL1 says 0.1 dex, so both are given.

| column | can, 0.25 dex | word | can, 0.1 dex | word | alt, 0.25 dex | word | alt, 0.1 dex | word |
|---|---|---|---|---|---|---|---|---|
| 10.0-10.5 | 0.030-0.146 | WITHIN THE BRACKETS | 0.037-0.122 | SHORT (FRAGILE), 2.03 errors | 0.033-0.161 | WITHIN THE BRACKETS | 0.041-0.134 | WITHIN THE BRACKETS |
| 10.5-11.0 | 0.051-0.218 | ON THE NUMBER | 0.068-0.178 | ON THE NUMBER | 0.056-0.239 | ON THE NUMBER | 0.075-0.195 | ON THE NUMBER |
| 11.0-11.5 | 0.098-0.340 | ON THE NUMBER | 0.128-0.284 | ON THE NUMBER | 0.108-0.372 | WITHIN THE BRACKETS | 0.141-0.311 | WITHIN THE BRACKETS |
| all red | 0.069-0.261 | ON THE NUMBER | 0.091-0.215 | ON THE NUMBER | 0.076-0.285 | ON THE NUMBER | 0.099-0.236 | ON THE NUMBER |

Ratios to the baseline, all red, canonical: mass 1.316 / 0.892; n = 6 / 2.5 1.111 / 0.769; size 1.147 / 0.860; F hi / lo 1.189 / 0.842; mean q -0.03 / +0.03 0.996 / 1.004; bin mass +0.1 / -0.1 dex 1.229 / 0.812.

## Method

Every variant was recomputed with F in place. The l = 2 response is linear, so f(F) = f(1) + (F-1) f(ramp part), each part computed with the full window program.
Half-light radius for the ramp = the round one (major axis x sqrt(q)). The step beyond linear is the F = 1 one.

## Criticism

1. My earlier x 1.5 / x 0.7 bracket was a sharp step at 2 half-light radii, not a ramp. Here I used the ramp asked for (1 at 1.5, F from 6).
2. ON THE NUMBER for all red is a weak word: the light column goes the other way, and the window is a free choice that moves f from 0.069 to 0.146.
3. ON THE NUMBER ignores the input range, which spans a factor of 2.4 to 3.8 for all red.
4. Two brackets move star mass, so mass is counted twice.
5. Mean q does almost nothing because the estimator divides by the mean squared ellipticity.
6. Poisson may be 2 to 3 per cent low, gauss about 1 (grid). The factor F enters through the l = 2 recipe only; higher moments were not given it separately. Neighbours are not covered.

Scripts: w_ramp.py, w_fcore.py, w_outer.py; numbers in out/.
