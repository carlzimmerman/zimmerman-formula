# PZA1: our wide-binary value with Gaia's own parallax correction

**With Gaia's star-by-star correction our value would read 1.110 (canonical) and 1.145 (alt), instead of 1.1375 and 1.1575.** The registered values and the label UNDECIDED do not change. Rules: `CRITERIA.md`, committed alone (2d01a3fc84) before the corrections were fetched.

| | canonical | alt | median distance |
|---|---|---|---|
| as registered | 1.1375 +- 0.0475 | 1.1575 +- 0.0487 | 179.4 pc |
| **each star's own correction** | **1.1100 +- 0.0462** | **1.1450 +- 0.0450** | 177.5 pc |
| one shift for all (-0.060 mas) | 1.1175 +- 0.0450 | 1.1450 +- 0.0450 | 177.5 pc |
| wrong sign (deliberate error) | 1.1500 | 1.1625 | 181.4 pc |

- Fit errors only; the total errors of the registered result are 0.063 / 0.057. The value is read off a grid with steps of 0.0025.
- The change is -0.0275 / -0.0125, about 0.6 / 0.3 fit errors, inside the range written down beforehand (-0.02 to -0.035 / -0.01 to -0.02).
- Checks: without a correction the frozen pipeline gives the registered values exactly; the wrong sign raises both. All 14,832 stars have a correction (median -0.060 mas, 90 per cent between -0.067 and -0.050).
- Membership is fixed. Pairs just beyond 250 pc that would now come inside are not on disk and are not counted.

**What it means.** Part of the excess over Newton (1) was a distance effect. What is left is 0.11 / 0.145. Hidden companions raise the value as well: the published triple population gives 1.03 through the same pipeline (TRIP1). The two are not combined here.

**Not new in kind.** DR4PZ1 (3 December) already moved all parallaxes by up to +0.048 mas and found -0.020 / -0.0075. New here is only the correction Gaia gives for each star.

**Published notes.** The result notes that quote 1.1375 / 1.1575 do not say that the parallaxes were uncorrected. The DR4 results note says so since its version 2.1 (22 December 2026, [10.5281/zenodo.25536872](https://doi.org/10.5281/zenodo.25536872)).

Run: `python3 pza1_fetch.py pza1_bias.csv` (Gaia archive, anonymous), `python3 -B pza1.py RUNDIR`.

Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
