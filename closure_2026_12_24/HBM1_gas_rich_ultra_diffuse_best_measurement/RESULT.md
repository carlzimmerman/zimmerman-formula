# HBM1 result: how slow are the gas-rich ultra-diffuse galaxies, with every uncertainty in one number?

2026-12-25. Rules `FROZEN_CRITERIA.md` (committed alone first), `DEPARTURES.md` D1 to D5. Information only; adopts nothing; no gate word moves (G10c stays as it is). kappa = 1/2, 5.41 and L* are FITTED. Footings never pooled. Cold dark energy, never a particle. One program; a second, blind one is owed. Not blind.

## Word: TWO ANSWERS on both footings, FRAGILE

The two samples, fitted apart, differ by 2.4 (canonical) and 2.5 (alt) of their joint errors, more than the page allows. FRAGILE: either sample alone would read LOW. Numbers are log10 of the pull read over the pull of the law on ordinary matter, 95 per cent, errors outside the fit included.

| | canonical | alt |
|---|---|---|
| A, the record's 105 (99 raw Arecibo spectra) | **-0.27** [-0.43, -0.11] | -0.31 [-0.46, -0.15] |
| B, Zhou et al. 2026 (112, published widths) | **-0.53** [-0.69, -0.36] | -0.58 [-0.74, -0.41] |
| both together (not the word, since they differ) | -0.39 [-0.53, -0.22] | -0.42 [-0.55, -0.29] |

**The miss is real in both samples and smaller than the record's usual -0.5 to -0.65.** No counted row brings the joint upper end to -0.10.

## Why the two differ (after the fact)
- **Published widths of faint lines read slow.** 346 lines of known speed laid on real line-free stretches of the same spectra: the line fit is off by -0.017 +- 0.009, the half-peak width by -0.052 +- 0.008, and by -0.107 +- 0.018 below signal to noise 10. Noise lifts the peak, so half of it is met too far in.
- **A read the way B is** (published W50) drops to -0.36.
- **B's widths raised by 0.08** (between the two figures above): B -0.46 [-0.61, -0.29]. A and B then lie 1.9 errors apart, inside the page's limit. Together **-0.37 [-0.49, -0.22] canonical, -0.40 [-0.53, -0.26] alt**; -0.38 if raised by 0.05, -0.35 by 0.11 (canonical).
- That correction is a stand-in. B's own signal to noise is not published, and its raw lines were not on disk.
- By telescope, B reads -0.49 (FAST) and -0.59 (Arecibo); beyond 40 Mpc -0.54.

**Best present reading, after the fact: about -0.37 +- 0.07 canonical, -0.40 +- 0.07 alt. The galaxies feel about 0.4 of the pull the law gives them.**

## Ordinary halos miss too
Through the same fit: R1 + NFW -0.36 [-0.50, -0.22], R2 + DC14 -0.30 [-0.42, -0.12]. The miss does not choose between the law and ordinary halos.

## Rows (joint, canonical / alt)
| row | canonical | alt |
|---|---|---|
| every gas disc follows the stars | -0.32 [-0.45, -0.17] | -0.35 [-0.48, -0.19] |
| no pressure support | -0.42 [-0.55, -0.26] | -0.47 [-0.60, -0.32] |
| star discs thin, q0 0.2 | **-0.23 [-0.37, -0.105]** | -0.26 [-0.41, -0.13] |
| q0 0.5 | -0.40 [-0.53, -0.26] | -0.43 [-0.56, -0.30] |
| no weight for being found | -0.42 [-0.55, -0.24] | -0.47 [-0.60, -0.32] |
| turbulence 10 km/s | -0.39 [-0.52, -0.25] | -0.43 [-0.57, -0.27] |
| B from W20 | -0.32 [-0.46, -0.14] | -0.37 [-0.50, -0.22] |
| shown: gas tilts unrelated to the stars | -0.48 [-0.60, -0.36] | not run |

Closest to the line: thin star discs, whose upper end clears it by 0.005. The fit itself prefers thick ones (q0 0.48, at the edge of its prior).

## What the fit learned
- About two thirds of the gas discs follow the stars' tilt (0.65, 0.32 to 0.97); A alone 0.89, B alone 0.40. ORI1's hand estimate was a half.
- Turbulence 8.6 km/s (7.8 to 9.2). Spread between galaxies 0.24 dex in pull. The curves still rise at the gas radius.
- **ZUD1's split by recipe (-0.63 or -0.17) closes to -0.39 or -0.32** once W50 and W20 are each modelled for what they are.

## Controls
| control | result |
|---|---|
| 1. 16 planted skies | off by +0.023 +- 0.011 (line 0.06), truth in the 68 per cent interval in 62 per cent, in the 95 in 88: PASS |
| 2. 15 real SPARC discs of known tilt | +0.046 (line 0.10): PASS |
| 3. a0 x 10 | -0.485 (-0.4 to -0.6): PASS |
| 4. RAW10's own row | -0.506 / -0.545: as on record |

Control 1 failed twice first, both times before a real number was seen: a table too coarse (D1), and a rule for being found that leaned towards the law by 0.05 to 0.17 (D3). Both failed outputs are kept.

## Limits
- Law-obeying skies still read +0.05 in the mean: the real miss could be a little deeper than quoted.
- Several nuisances sit at the edge of their priors: thickness, rise of the curve, survey limits.
- Point-mass pull at three half-light radii, as in RAW10 and ZUD1; the disc's correction is taken as an error.
- Chain noise is about 0.02; the alt joint chain drifted most (0.57 of its own spread between halves).
- 0.05 of the error does not shrink with more galaxies (calibration, gas and star masses, distances, disc shape).

## What would make it better
1. **Raw spectra of Zhou's 45 Arecibo galaxies**, public in the archive RAW10 used, about 1 to 2 MB. They replace the stand-in correction by a line fit. Needs Carl's yes to a download.
2. **Gas tilts from resolved maps.** By hand, not from planted skies: 16 galaxies with tilts good to 4 degrees give about +- 0.07 on their own, free of the tilt model, before the 0.05 that all share.

## Files
`hbm1_lib.py` (model), `hbm1_controls.py`, `hbm1.py` (runs), `hbm1_sum.py` -> `hbm1_sum.out`, `hbm1_runs.out`; after the fact `hbm1_after.py`, `hbm1_widths.py`, `hbm1_fake_lines.py`, `hbm1_cal.py`. Chains' summaries sit in `_external_data/hbm1/` (git-ignored).

## Addendum, 2026-12-25: HBM2
The raw spectra of 44 of Zhou's 45 Arecibo galaxies were fetched and line-fitted (`../HBM2_zhou_arecibo_lines_refit/RESULT.md`): there the word is LOW on both footings. This page's after-the-fact -0.37 / -0.40 is replaced by HBM2's -0.30 / -0.33, also after the fact. The word above stands as this page's.
