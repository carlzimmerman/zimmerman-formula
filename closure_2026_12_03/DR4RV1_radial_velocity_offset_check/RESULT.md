# DR4RV1 result: NO POWER (twin TW3 failed) in all three pools

**POST HOC. Information only. No registered word changes in either direction.** Newton only; no a0 enters, so no footing is
used (footings never pooled). kappa = 1/2 FITTED. Nothing is adopted. Nothing here says the data confirm, support, rule out
or close anything. Criteria: `FROZEN_CRITERIA.md`, committed alone first (1d15127aea). Departures D0-D3 in `DEPARTURES.md`
(a 3-resample smoke run was seen before the final run; bootstrap B = 80 not 200; wider k ranges; added information rows).

## In plain words

The radial-velocity check cannot answer the question with the data in hand, for two separate reasons. First, the pairs whose
radial velocities are precise enough to see orbital motion (combined RV error below the circular speed: 3,698 pairs, mostly
close and bright) carry almost no sky-plane excess themselves: on exactly those pairs the proper-motion scale is
k_PM = 1.015 +- 0.015. The sky-plane offset lives mainly in the pairs without precise radial velocities (k_PM 1.082 +- 0.005
over all 23,308 sample U pairs at 0.3-30 kAU; 1.116 +- 0.007 over the pairs lacking two RVs). So there is no PM-sized offset
in the RV-capable subset for the radial velocities to repeat or fail to repeat. Second, the radial-velocity scale k_RV is
dominated by systematics this lane can only bracket: a 20 % change of the Gaia RV error scale moves k_RV by about 0.2, and
the star-dependent line shifts (gravitational redshift plus convective blueshift, modelled from memory) move it from 1.15
(no shift) to 0.43 (twice the nominal shift). At the nominal settings k_RV = 0.88 +- 0.05, below 1, which suggests that the
nominal line-shift model is too large or the RV errors are overstated. It does not suggest an excess.

## Numbers (primary selection: both RVs, 0.3-30 kAU, erv < vc; alpha = 1.39; f_err = 1; c_sys = 1; bootstrap B = 80)

| pool | n | k_RV | k_PM | k_RV / k_PM | k_PM - k_RV (sigma) | word |
|---|---|---|---|---|---|---|
| close 0.3-2 kAU | 2,870 | 0.914 +- 0.048 | 1.004 +- 0.019 | 0.909 +- 0.052 | +1.7 | NO POWER |
| mid 2-30 kAU | 828 | 0.61 +- 0.23 | 1.040 +- 0.022 | 0.59 +- 0.23 | +1.8 | NO POWER |
| all | 3,698 | 0.877 +- 0.047 | 1.015 +- 0.015 | 0.864 +- 0.051 | +2.6 | NO POWER |

NO POWER is reached by the frozen line "(k_PM - 1) < 2 sigma(k_RV)": in every pool the PM offset on these pairs is smaller
than twice the RV error (all: 0.015 vs 0.094).

Robustness (k_RV / k_PM, all pool): Q (RV quality top third removed, 2,465 pairs) 0.831 +- 0.060 / 1.028 +- 0.016;
R (RUWE top third removed, 1,835) 0.795 +- 0.068 / 0.990 +- 0.017; QR (1,385) 0.737 +- 0.063 / 1.005 +- 0.019;
thermal eccentricities 0.844 +- 0.049 / 0.983 +- 0.014; theta >= 4 arcsec 0.773 +- 0.069 / 1.038 +- 0.014.
Close pool: Q 0.852 / 1.028; R 0.809 / 0.968; QR 0.775 / 0.993.

Error bracket (k_RV): all 1.075 (f_err 0.8) / 0.877 (1.0) / 0.613 (1.2); close 1.088 / 0.914 / 0.696; mid 1.03 / 0.61 /
below 0.02 (no solution). Error scale calibrated on 7,945 noise-dominated pairs (erv > 2 vc, k fixed at 1): f_err = 0.990,
giving k_RV = 0.888 +- 0.046 (all), 0.923 +- 0.060 (close). Line-shift bracket (all): c_sys 0 gives 1.149 +- 0.041,
c_sys 2 gives 0.428 +- 0.071.

Information (D2), k_PM by the same code without the RV requirement: close 1.072 +- 0.008 (14,899 pairs), mid 1.096 +- 0.009
(8,409), all 1.082 +- 0.005 (23,308); pairs lacking two RVs 1.116 +- 0.007 (9,533); both-RV pairs with no error cut 1.056 +- 0.006
(13,775). The sky-plane offset is seen by this code at about the size the earlier lanes report. It shrinks as the selection moves
toward bright stars with precise RVs.

Second path (outlier-mixture likelihood, `rv1_second_path.out`): close 0.980 +- 0.025, mid 0.615 +- 0.112 (outlier fraction
at the grid edge 0.30), all 0.945 +- 0.025. Against the median fit, all differs by 0.068, which is 1.3 sigma combined, so the
**second-path gate passes**. Its brackets: f_err 0.8 / 1.2 give 1.050 / 0.840; c_sys 0 / 2 give 1.110 / 0.980. The second path
is less sensitive to the line-shift term because its outlier component absorbs part of it.

## Twins (mock pairs on the real primary pairs, their own errors)

- TW1 planted 5 % in all three components: k_RV 1.031 +- 0.044, k_PM 1.058 +- 0.012. **PASS**
- TW2 sky-only artefact (k_PM 1.07, k_RV 1): k_PM 1.052 +- 0.014, k_RV 0.946 +- 0.048, word NO POWER. **PASS** (k_PM read
  low by 1.3 sigma)
- TW3 RV errors underestimated by 20 %: fitted at f_err 1, k_RV = 1.116 +- 0.052 (a false excess of 2.2 sigma, as intended).
  Refit at the true f_err 1.2 gives 0.902 +- 0.043, 2.3 sigma below 1. **FAIL** (the second half of the gate).
- TW4 close-pool Delta rv x 1.15: close 1.288 +- 0.056 (5.2 sigma), mid 1.03 +- 0.24. **PASS**

TW2 and TW3 both read k_RV low on Newton-like mocks (0.95, 0.90), and TW1 reads 1.03 for a planted 1.05. Each twin is a single
realisation, but the pattern hints at a k_RV bias of a few per cent downward in this estimator (a possible cause is the screen
interacting with the line-shift term). That bias is smaller than the systematic bracket above.

## Caveats

- The extract holds no rv_nb_transits, rv_renormalised_gof or grvs_mag, so "RV quality" here means only the per-star error.
- The line-shift model (0.636 M^0.2 - 0.35 M^3 km/s) and the f_err bracket are PROVISIONAL, from memory. No magnitude-dependent
  Gaia RV zero point is modelled. k_RV depends on these far more strongly than on statistics.
- Sample U already carries the frozen builder's RV screen. The screen is modelled exactly in the mocks, but it removes the RV
  tails that hidden companions would produce.
- RVS spectra of pairs closer than a few arcsec may be blended. The theta >= 4 arcsec row moves k_RV down (0.77), not up.
- B = 80 bootstrap resamples. The mid-pool errors are rough, and several mid rows have no solution inside k > 0.02.
- The primary subset is brighter and more massive than the full sample. Its small k_PM is a property of this subset under this
  statistic (alpha 1.39, the pairs' own masses with 5 % scatter). It is not a re-measurement of the earlier lanes' numbers.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
