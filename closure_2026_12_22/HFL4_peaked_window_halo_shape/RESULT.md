# HFL4 RESULT: halo shapes of red galaxies under the peaked window law

**SHORT on both footings, by more than any other law tried except the round reading: 0.024 on canonical and 0.026 on alt against Euclid's 0.146 +- 0.015 for all red galaxies, 8.3 and 8.2 errors too little, 7.1 and 6.9 at the top of its range.** PEAK_STATUS
It is SHORT in every mass column, and for all red galaxies even if the faint outer light were as flat as the body of the galaxy (0.035 / 0.038).
**What repairs this family of laws at the Sun is what rounds its halos.** The weight that spares flat layers takes the stretch away.

SHORT means that ordinary matter alone does not make the measured stretch under this law. It does not exclude the law: its own lane (`../PKW_peaked_windows/`) already states that with ordinary matter alone it fails the lenses, so more mass is needed there anyway. This page says what shape that mass must have.

2026-12-22. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are fitted, m is chosen by hand. Footings canonical and alt, never pooled. Not blind: a hand calculation had already pointed to 0.03 to 0.06 and SHORT before the rules were frozen (f97133012c).

## Result

Law [input range], measured minus law in errors at the middle / at the nearer edge, word.

| | measured | m = 3, canonical (the lane's word) | m = 3, alt (the lane's word) | m = 4, canonical / alt |
|---|---|---|---|---|
| red, log M* 10 to 10.5 | 0.202 +- 0.039 | 0.008 [0.004, 0.016], +4.9 / +4.7, SHORT | 0.009 [0.004, 0.017], +4.9 / +4.7, SHORT | 0.007 / 0.008, SHORT |
| red, 10.5 to 11 | 0.110 +- 0.022 | 0.017 [0.009, 0.031], +4.2 / +3.5, SHORT | 0.019 [0.010, 0.034], +4.1 / +3.4, SHORT | 0.016 / 0.017, SHORT |
| red, 11 to 11.5 | 0.163 +- 0.022 | 0.036 [0.022, 0.061], +5.7 / +4.6, SHORT | 0.038 [0.024, 0.065], +5.6 / +4.4, SHORT | 0.033 / 0.035, SHORT |
| **all red** | 0.146 +- 0.015 | **0.024 [0.014, 0.042], +8.3 / +7.1, SHORT** | **0.026 [0.015, 0.045], +8.2 / +6.9, SHORT** | 0.022 / 0.023, SHORT |

## Next to the other laws

All red galaxies, same galaxies, same measured outer light (`../HFL3_outer_light_shape/`), canonical / alt. The pull at the Sun is the extra part 1.1 kpc above the disc, in Msun/pc^2, from the quick look of the peaked-window lane (a rough disc, not yet repeated).

| law | halo stretch (measured 0.146 +- 0.015) | extra pull toward the disc at the Sun |
|---|---|---|
| soft windows, m = 0 (S-gauss) | 0.114 / 0.125 | 58.3 / 65.9, far too much |
| peaked, m = 3 | 0.024 / 0.026 | 15.8 / 18.1, about right |
| peaked, m = 4 | 0.022 / 0.023 | 11.9 / 13.7 |
| present field of the theory | 0.047 / 0.051 | not computed on that disc |

A galaxy's faint outer light is a flattened thing seen from outside; a window centred on its rim reads it partly as a layer. A weight that counts layers for little (1/27 in the middle of a flat sheet at m = 3) also counts that rim for little.
Far out, in the weak limit, the l = 2 part of the extra density is K q/r^2 of the round part with K = 5.33 for m = 0, 2.47 for m = 2, 2.06 for m = 3 and 1.77 for m = 4; the present field has between 3 and 4.5. The exponent m trades one row for the other. No m was found that serves both, among m = 0, 2, 3, 4 and with visible
matter alone.

## What the missing mass has to do (after the fact, `hfl4_rest.out`)

With the stars as listed the law makes 0.60 to 0.65 of the round signal (alt 0.66 to 0.71). Whatever makes the rest has to carry 0.32 +- 0.04 (alt 0.36 +- 0.05) of the starlight's stretch, lying along the galaxy. With 1.7 times the stars it is 0.43 +- 0.08 (alt 0.38 +- 0.10).
So round hot gas cannot be all of it, and a joint model of this law with cold dark energy has to give that cold dark energy a stretch of about a third of the starlight's.

Simulated ordinary cold halos have 0.20 to 0.285 for red galaxies ([arXiv:1507.04301](https://arxiv.org/abs/1507.04301), abstract and Table 3). With such a remainder this law comes to 0.088 to 0.115 (alt 0.079 to 0.102) for all red, 2 to 4.5 errors short; the present field comes to 0.112 to 0.140 (alt 0.106 to 0.129).
By the same simulations a cold halo with no law has 0.20 to 0.285, above the measured number, so the simulated value may not suit this sample.

## Independent repeat

BLIND_PEAK

## Certified (HFL4.lean, exit 0, standard axioms only; the false twin fails 3 of 3)

Certified is the small algebra behind the weight, not the numbers above. For a lone Gaussian lump c = 1 - r^2/(3 s); a stretch r^2 g P2 has the Laplacian (r^2/s^2 - 7/s) times itself; a small stretch therefore changes c by 4/3 of the relative change of the density; in the round far pull the slope of the
weight drops out for any weight; a flat Gaussian layer reads 1/3 and a thread 2/3, which at m = 3 count 1/27 and 8/27.

## Checks

All pass (`hfl4_checks.out`): the strength function, solved here on its own, agrees with that lane's table; a compact round galaxy gives the galaxy law within 0.1 per cent and no stretch; m = 0 gives back HFL2's soft window; the far coefficients come out 2.04 and 1.77 (hand calculation 2.06 and 1.77);
halving every grid step moves the shape by 0.96 per cent (m = 3, line 1) and 0.06 per cent (m = 4). Both mutations FAIL as they must: the strength times 2/3, and the part of the potential that comes from the Laplacian left out.

**The first run was wrong in places and was replaced.** In 43 of 304 tables the shape signal blew up for very flat or very extended light. The middle values were not touched; some of the ranges were. Cause, repair and test are in `DEPARTURES.md`; the first output is kept (`hfl4_predict_first_run.out`).

## Limits

- Ordinary matter only, the galaxy alone; neighbours are in the measurement and not in the prediction.
- The first-order solver treats the galaxy's flatness fully but the potential only through its l = 2 part, as HFL2 does.
- One lensing measurement with uncalibrated shapes, read off figures. Lensing is taken equal to dynamics.
- No cut at small windows; a cut at 24 or 90 parsecs is far below the sizes that matter here. This is an argument, not a computation.
- The outer-light factors carry the doubts listed in HFL3. They do not matter for this word: with a factor of 1 it stays SHORT for all red.

## Where things are

`hfl4_peak.py` (solver), `hfl4_checks.py`, `hfl4_tables.py`, `hfl4_predict.py/.out/.json` (words), `hfl4_rest` (after the fact), `HFL4.lean`, `HFL4_false_twin.lean`, `DEPARTURES.md`. `cache/` is not committed; `hfl4_tables.py` rebuilds it.
