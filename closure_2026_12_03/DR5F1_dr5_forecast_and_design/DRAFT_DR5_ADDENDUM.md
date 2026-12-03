# DRAFT, NOT IN FORCE: proposed additions to the Gaia DR5 pre-registration (the rise test in clean pairs)

**DRAFT for the owner to approve, change or reject. Nothing here is registered, frozen or adopted.** It proposes rows to
*add* beside `prep_2026/gaia_dr5_prep/PREREGISTRATION_DR5_CLEAN_SUBSET.md` (DOI 10.5281/zenodo.24764094). **Every existing
row of that registration stands unchanged:** the prediction gamma = 1.0725 / 1.0900, the lowest-RUWE-third sample, the
errors, the gates, and the words SUPPORTED / EXCLUDED / UNDECIDED. This draft does not alter, reinterpret or outrank them.
If approved, it would be filed as a new dated file, committed alone before any DR5 byte exists, and its rows reported
beside the existing ones with no weight on them. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED.
Forecast basis: DR5F1 `RESULT.md` (mock skies only).

## A1. The added statistic: the rise at zero contamination

- **Rise:** r_b per bin on 0.3-0.5-0.75-1-1.5-2 | 2-3-5-7-10-15-20-30 kAU (the DR4CP1 fast ratio against the DR4SX1
  extended thermal model). Delta_b = r_b(data) - mean of 64 conditioned Newton skies built on the same kept pairs. Level
  L = weighted mean of the close bins, M = the same over the mid bins, rise R = M - L.
- **Headline: the DR4CP1 contamination ladder**, R = R0 + s L over RUWE_max terciles x fainter-star G terciles per sample
  (frozen merge rule). It uses one joint effective-variance fit over the samples, with a random per-sample offset of
  variance tau^2. Errors are multiplied by sqrt(chi2 / dof) if that exceeds 1.
- **tau fixed in advance:** 0.018 (proposed; the owner may set it). It is not re-estimated after the data are opened.
- **Samples:** U (d < 250 pc) and V (250-500 pc) built by the frozen DR4 builder on DR5 with the same cuts; no third shell.

## A2. The companion screen (applied before any velocity is formed)

- A pair is removed if either star has, in DR5 or in a named external catalogue listed before the data are opened: a
  non-single-star solution (orbital, acceleration or stochastic), an epoch-astrometry companion flag (to be defined on DR5's
  epoch products before any velocity is formed), multi-epoch RVS variability above a threshold, or a resolved companion
  within 1 arcsec in high-resolution imaging.
- The screen's flags, thresholds and external catalogues are written down and hashed before any DR5 velocity exists. The
  screen's measured removal fraction by RUWE tercile is printed.
- The ladder runs on the kept pairs. The removed pairs are analysed as a separate "flagged" sample for information.

## A3. Twins (frozen with the rows; computed before any data rise is printed)

- **Gate:** the DR4 version reproduces DR4CP1's 18 / 2 / 54 of 100.
- **Boost twin:** TP6 boost of the footing plus companions, analysed as the data. The power is printed.
- **Companion twin:** companions alone. It passes if the rise is detected in <= 5 of 100 under DR4CP1's model and under
  a stronger stress model (twice the added velocity).
- **Newton twin:** |mean R0| < 0.5 mean sigma(R0). If the ladder slope runs away in more than 10 of 100 Newton or
  perfect-screen skies, the word is printed as NO WORD (ladder not identified), beside the rule's reading.
- **Zero-boost twin:** the boost code path at zero amplitude reproduces the companion twin's rate.

## A4. Words (per footing; R_TP6 = the TP6-size rise in this statistic for the kept pairs)

- **RISE SURVIVES AT ZERO CONTAMINATION:** R0 >= 3 sigma(R0), and the companion twin passes.
- **NO RISE AT ZERO CONTAMINATION:** |R0| < 2 sigma(R0) and |R0 - R_TP6| >= 2 sigma(R0).
- **RISE BELOW SLIGHT BOOST** (information): R0 - R_TP6 <= -3 sigma(R0).
- **UNDECIDED:** otherwise. **NO WORD (twin failed)** if any frozen twin fails.
- The all-pairs rise and the clean-set rise (DR4CP1 definition, and a > 2 arcsec variant) are printed beside as
  information, with no word.

## A5. Power, stated in advance (from DR5F1's mock skies; PROVISIONAL)

With DR5 errors and a 95 % screen, a true TP6 boost reads RISE SURVIVES in about 58 / 64 of 100 skies (canonical / alt)
with no between-sample scatter. That falls to 50 / 56 at tau 0.009 and 22 / 31 at tau 0.018. The false alarm is 1-2 of
100. **UNDECIDED is the expected word unless the screen is near-complete and the between-sample scatter is near zero.**
This is said now, as in the existing registration's section 4.

## A6. Options for the owner

1. Approve A1-A5 as written, to be filed as a new dated file, committed alone.
2. Change tau (0 / 0.009 / 0.018), the screen's components, or the words' thresholds.
3. Reject: the existing registration stands alone, as it does now.

Drafted 2026-12-03 by lane DR5F1. NOT IN FORCE.
