# HBM2 frozen criteria: Zhou's 45 Arecibo galaxies, read from their raw lines

2026-12-25. Committed alone, before the spectra are on disk. Follows HBM1 (TWO ANSWERS, FRAGILE). Information only; adopts nothing; no gate word moves. kappa = 1/2, 5.41 and L* are FITTED. Footings canonical and alt, never pooled. Cold dark energy, never a particle. Carl approved this download on 2026-12-25.

## Why
HBM1's second sample used published widths, which read faint lines slow. For its 45 Arecibo galaxies the raw spectra are public. This page replaces the stand-in correction by a line fit.

## Known before (not blind)
All of HBM1: A -0.265 / -0.309; B -0.533 / -0.582; B's Arecibo rows from published widths -0.591 (canonical, fit's own error 0.096). Guess by hand: the 45 rise by about 0.1, to -0.48.

## Fetch
NED only: one search page and one ALFALFA spectrum (Haynes et al. 2018) for each of the 45 rows typed UDG-ALFALFA in Zhou's Table 2, by AGC number. Nothing else. A galaxy with no spectrum there is dropped and named. Into git-ignored `_external_data/hbm2/`, with hashes in this folder.

## Samples
- **A**: HBM1's, unchanged (99).
- **C**: the 45, raw lines, HBM1's line fit unchanged; centre from the published velocity; noise by A's rule; masses, radii, axis ratios, distances as HBM1's B.
- **F**: the 67 FAST rows, published widths. Beside only.
No galaxy is dropped for how its line looks. A spectrum whose noise cannot be measured is dropped and named.

## Model, priors, errors
HBM1's program imported unedited, with D1 to D4. Outside errors as HBM1's (calibration 0.034, stars 0.0125, gas 0.020, Hubble constant 0.018, disc 0.025). Each number's error includes them.

## Controls (no word if one fails)
1. Fake lines of known speed laid on C's own line-free stretches: mean of (log speed fitted - log speed laid), doubled to pull, within 0.05.
2. The spectrum is the right one: the integrated flux agrees with the flux behind Zhou's hydrogen mass, middle ratio within 0.85 to 1.15.
3. HBM1's A run repeated through this folder's program within 0.03.

## Words, one per footing
- **TWO ANSWERS**: A and C differ by more than 2 of their joint errors (HBM1's rule).
- **LOW**: they agree and the joint A + C upper end (95 per cent) is below -0.10.
- **REACHES THE LINE**: they agree and it is at or above -0.10.

**FRAGILE** if a counted row changes the word: every gas disc follows the stars; q0 0.2; q0 0.5; no weight for being found; turbulence 10 +- 1.5; no pressure support. In each row A and C are fitted apart as well, so the split is judged again.

**Beside, no word:** A + C + F; C from published widths on the same galaxies; how far the line fit moves C; F's widths raised by that same amount; ordinary halos (R1 + NFW, R2 + DC14) on A + C.

One program, HBM1's. The blind second one stays owed.
