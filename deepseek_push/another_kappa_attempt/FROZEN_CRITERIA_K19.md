# K19 frozen criteria: two statements of the flagship paper about data, checked

2026-12-26. Committed alone, before the program exists. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L\* are FITTED. Footings canonical (a0 = 9.360324825e-11) and alt (1.131203541e-10) m/s^2, never pooled. No download: SPARC as in the repo (`real_research/data/sparc_data`), and committed results.

## Why

Reading the flagship paper (version 1.22) again before a new version showed two statements about data that may not hold.

- **A. "A literal single classical draw per galaxy is excluded by the scatter of the radial-acceleration relation": 0.105 dex predicted, 0.056 dex observed.** The 0.056 dex is the error-weighted scatter that is left after each galaxy's stellar mass-to-light ratio was fitted to its own rotation curve (QX8's grader). A galaxy with its own a0 could hide in that fit. So the two numbers may not be like for like.
- **B. "kappa_meas = 0.530146 +- 0.037425".** It combines 0.551 +- 0.043 and 0.465 +- 0.076. The record withdrew both on 19 October 2026 (mixed Hubble constants, bulge mass-to-light ratio held fixed) and names CFG493 as the current value.

**What was seen before this file.** The record's own numbers: 0.054088 / 0.053718 dex (canonical / alt, algebraic law, weighted), 0.151412 / 0.156644 dex (the same grader, all points equal), SB2's scatter of log a0 of 0.176 dex, CFG493's result, and the pulls of the candidates against CFG493 (part B holds no blind number). For part A no planted number has been seen. My guess, written first: with the mass-to-light ratio fitted, a planted draw leaves about 0.03 dex, so the exclusion falls.

## A. The planted draw

1. The grader is QX8's, as re-programmed in `QW7_RAR_EVIDENCE/scripts/rar_qx8_convention.py`: law g = g_N/2 + sqrt(g_N^2/4 + a0 g_N); one U_d per galaxy on 0.30 to 1.20 in steps of 0.01, U_b = 1.4 U_d, chosen by the least weighted mean square; weights 1/(eV/V)^2; pooled error-weighted rms of log10(g_obs/g_law).
2. One sky: every galaxy gets a0_i = a0 |X|/sqrt(3), X a 3D unit Gaussian (the draw the paper speaks of; its rms is a0). The "observed" acceleration at each radius is the law's with a0_i at the U_d the grader chose for the real galaxy. **No noise.** The grader then reads this sky with the one a0 and U_d free again.
3. 200 skies per footing, seed 20261226.
4. **Word per footing:**
   - **THE EXCLUSION STANDS** if in at least 95 of 100 skies the planted rms lies above the rms observed on the real galaxies (0.054088 / 0.053718). Noise only adds.
   - **THE EXCLUSION FALLS** if in fewer than 95 of 100.
   The joint word is the weaker one.
5. Reported beside it, with no word: the same with every point equal (observed 0.151412 / 0.156644); the same with the quoted velocity errors added, independent from radius to radius; the scatter of log a0 that a draw means (0.2099 dex) against SB2's measured 0.176 dex and the published 0.19 +- 0.03 that SB2 repeats.

**Checks that must pass, or the word is NOT EVALUABLE:**
- KA1: the grader gives back 0.054088 / 0.053718 (weighted) and 0.151412 / 0.156644 (equal) to 2e-6.
- KA2: a sky with a0_i = a0 for all reads below 1e-6 dex.
- KA3: with U_d held at the galaxy's value and log a0_i centred on log a0, the planted rms over all points, equal weight, is 0.0758 dex to 10 per cent (K4's sample-averaged sensitivity, 0.075831).

**Sabotage** (`KAPPA19_MUTATE=1`): U_d is held in the graded branch. The planted rms must rise by at least a quarter on both footings. If it does not, the fit hides nothing and the check of this file is empty.

## B. The measured kappa

1. The value is CFG493's combined one, read from its JSON: kappa and its error per footing. Pulls are taken in log10 a0, as CFG493 takes them: (log10 kappa_candidate - log10 kappa_measured)/sigma_dex.
2. Known answers: CFG493's own pulls of 1/2 and 1/sqrt(pi) on both footings, to 1e-3.
3. Reported: the pulls of K11's eleven candidates and of kappa = pi, how many lie within 2, and alpha = 2 kappa. No word: CFG493's verdict stands (CONSISTENT BUT NOT DISCRIMINATING on both footings).
4. K8, K9 and K11 stay as run; their data rows are replaced by this page wherever they are quoted.

Neither part touches the derivation inside TVP, which uses no data.
