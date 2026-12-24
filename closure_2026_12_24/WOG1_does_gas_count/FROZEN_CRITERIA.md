# WOG1 frozen criteria: with what weight does gas count, from small discs to big ones?

2026-12-24. TEST lane of GPN1. Information only; adopts nothing; no gate word moves. Written with made-up speeds only (`wog1.py forecast`, `wog1_comp.py forecast`); no measured speed read by this lane yet.

**Question.** Put V^4 = a0 G (stars + w gas), gas = 1.33 HI. At a finite ring this is the galaxy law with the gas's ordinary pull times w. Is w one number, or does it run with mass, and which rival makes such a run?

**Samples.** (1) FASHI line widths by GSH1's own cuts and width rule, with ordinary mass from 10^8 (8,824 discs, canonical is the ruling footing; alt beside it). (2) ALFALFA by DSC2's table (3,634). (3) SPARC, outermost measured ring (115). (4) CGS1's companions, two steps. Steps for widths: 10^8 to 9, 9.5, 10, 10.5, 11, 11.5; SPARC 7.5 to 9.25, 10.25, 11.5; companions 9.7 to 10.5, 11.3.

**How w is read.** In each step: slope (beta) of the law's miss on x = log(gas/stars) less its middle value at that ordinary mass, own level per 0.25 dex. The w of a step is the weight that makes beta zero. So w comes from the mix and not from the level of the speeds. Errors: 150 redraws plus GSH1's own list of shared errors, taken as shared between steps.

**The one number:** w1 in w = w0 + w1 (log M - 10.2), fitted to all six FASHI steps at once with the full error table. Beside it w in the lightest and the heaviest step.

**Forecasts, FASHI, canonical: beta in the six steps** (true masses drawn round the listed ones with errors in stars 0.12 dex, hydrogen flux, distance; hydrogen flux limit is in, since the real discs are used)

| rival | beta, light to heavy | w |
|---|---|---|
| (e) law, everything counted | -0.003 -0.006 0.000 0.000 -0.002 +0.004 | 1.4 0.9 1.0 1.05 1.0 1.3 |
| (c) halos by star mass, lensing | -0.018 -0.038 -0.044 -0.051 -0.040 -0.012 | 1.0 0.5 0.4 0.3 0.3 0.8 |
| (c) Moster | -0.018 -0.038 -0.044 -0.051 -0.042 +0.014 | 1.0 0.5 0.4 0.3 0.3 1.6 |
| (c) Behroozi | -0.038 -0.044 -0.037 -0.037 -0.026 +0.019 | 0.7 0.4 0.5 0.5 0.5 1.8 |
| halos by ordinary mass | -0.006 0.000 +0.011 +0.011 +0.024 +0.052 | above 1 |
| (d) calm charge, supply with stars (eta 2) | -0.034 -0.032 -0.017 -0.008 -0.004 +0.005 | 0.75 0.5 0.7 0.9 1.0 1.3 |
| (a) star masses wrong by k x, k = 0.25, free | -0.039 -0.040 -0.035 -0.046 -0.056 -0.057 | 0.7 0.5 0.5 0.4 0.1 -0.1 |
| (b) one weight, 0.4, free | -0.050 -0.052 -0.045 -0.040 -0.033 -0.020 | 0.4 to 0.6 |

Error of beta in a step: 0.004 to 0.011 by chance, 0.019 to 0.024 in all, nearly all of it shared by the steps. So the SHAPE of the run is known far better than its height.
Companions (true slopes, light / heavy step): law +0.002 / +0.005; lensing -0.081 / -0.052; Moster -0.084 / -0.075; Behroozi -0.082 / -0.061; calm eta 2 -0.059 / -0.033; one weight 0.4 -0.036 / -0.015; stars wrong 0.5 -0.080 / -0.100. SPARC: errors 0.057, 0.035, 0.036; too coarse to tell rivals apart, a check only.

**Grades.** Chi-square of beta over the steps with the full error table; as errors: up to 2 FITS, 2 to 3 STRAINED, above 3 BREAKS. Rivals (a) and (b) have one free number and pay 2 for it. Two rivals are told apart if chi-square (with that price) differs by 6 or more.

**Words, first that holds, on FASHI:**
1. GAS COUNTS FULLY: w = 1 in all steps fits.
2. ONE WEIGHT FITS ALL (w0): w = 1 does not fit, a constant does, and letting w run gains less than 4 in chi-square.
3. GAS COUNTS IN SMALL DISCS BUT NOT IN BIG ONES: running gains 4 or more, w1 below 0, w in the lightest step within 2 errors of 1, w in the heaviest more than 2 errors below 1.
4. w RUNS THE OTHER WAY (added here, since halos by star mass can do it): running gains 4 or more, w1 above 0.
5. CANNOT TELL: anything else.

**Method checks before the word:** made-up skies of (e), (b) 0.4, (c) lensing, (a) 0.5 must each be graded FITS for their own rival, and (e) must not be called running (gain below 4), in at least 9 of 10 skies.

**FRAGILE if the word changes** on alt, or in any of: width lean 0 or -0.008; neighbours kept; tilt 60 to 80; star masses from z light; ring times 0.7 or 1.4; signal to noise 30; beyond 60 Mpc; star error 0.20; g - r below 0.65; ALFALFA's discs; the lightest step left out.

**Known before.** GSH1: -0.062 +- 0.019 over all discs, weaker above 10^10.25, strong in blue discs, gone in the reddest third; its output holds slopes in mass steps, not opened by this lane. OGW1 (22 December, after the fact): a weight on the extra pull only, 0.03 (up to 0.47) for all FASHI discs together, no steps, no rivals. SOC1: gas-rich ultra-diffuse galaxies fall below the law even with w = 0. CGS1: -0.059 for all companions together, by-mass slopes not looked at. New here: steps, the rivals' runs, and their grades.

WOG1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
