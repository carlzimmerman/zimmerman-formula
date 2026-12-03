# DR4CT1 departures (append-only)

## D-CT1-01 (2026-12-03, written with the code, before the result was read): known-answer tolerance

Section 2 says the KA cell must equal DR4SX1's `sepbins_data` ratio "exactly". The code divides each velocity by the bin's
model median before taking the median, so the two can differ in the last bit; it tests |difference| < 1e-12. The printed
difference is 0.0, so the check holds exactly as frozen.

## D-CT1-02 (2026-12-03, written after the run): the section-6 fit's error inflation

Section 6 did not say whether the close-cell fit Delta = a + b log10 theta + c |Delta G| inflates its errors. The code
multiplies the parameter errors by sqrt(chi2/dof) when chi2/dof > 1 (65.1 / 26, factor 1.58), as ASX1's slope fits did.
Without inflation the two slopes read b -0.041 +- 0.022 (z -1.85) and c +0.003 +- 0.003 (z +0.98); the neighbour
signature (both |z| >= 2 with the stated signs) is NOT SEEN either way. Section 6 carries no word.
