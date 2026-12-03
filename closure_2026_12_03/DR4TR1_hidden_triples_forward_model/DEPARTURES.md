# DR4TR1 departures (append-only)

## D-TR1-01 (before any gamma-hat number and before any model number was compared with data)

Seen at this point: one test realisation (k = 0) of sample U, central population and TW0, used to check the code (K1 identity PASS).

1. **Newton reference for the RUWE subsets.** The criteria (section 3) split the Newton reference by the data's RUWE and the
   companion mock by its own RUWE proxy. With zero companions that difference is not zero (the proxy's single-star RUWE_0 draw
   splits the pairs differently from the data's RUWE), so TW0 as written could not pass on the subset rows. Changed: the
   Newton reference for rows 5-12 is the TW0 mock (zero companions, the same orbit, noise and RUWE_0 draws, split by its own
   RUWE proxy at the same edges), paired with each population's mock. Since the Newton r_b does not depend on RUWE, this has the
   same expectation and less noise. TW0 then bites on rows 1-4 and 13-20 (TW0 against the host's Newton mock, exact to 1e-12);
   on rows 5-12 it is zero by construction (stated, not counted as a bite).
2. **More realisations.** The machinery runs in about one second per sky, and a gamma-hat fit on a brightness third scatters by
   0.05-0.2 per realisation, so R = 32 / 16 would leave model errors comparable to the data errors and make "within 2 sigma"
   easier. Raised to R = 64 for the central population and the Newton reference, R = 32 for every bracket, corner and twin.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.

## D-TR1-02 (after the run; record only, changes no word)

Three twins failed as frozen, so the printed word is NO WORD (twin failed); the frozen rule's own reading (UNDECIDED on both
footings) is shown as information. Nothing was rerun or retuned to rescue them.

1. **TW0** failed in one realisation of 64 (k = 25, 250 pc catalogue, gamma-hat): differences up to 0.09 in gamma-hat. Cause:
   the cut-7 test uses H4's RUWE proxy, whose single-star part RUWE_0 is a Gaussian draw that occasionally reaches 1.4 with no
   companion; such a star is then redrawn, which changes the redraw stream against the host's Newton mock. Every r_b row (64
   realisations, both samples) and the other 63 gamma-hat realisations are exactly zero. The estimators do return Newton when no
   companion is present; the zero-companion mock is not bit-identical in rare cases because the detector's own noise rejects.
2. **TW2** (fraction x 2) moved the combined mid-pool excess by 2.99 x, outside the frozen 1.4-2.6 window. The twin bites, but the
   window was mis-set: selection by redraw makes the SURVIVING companion fraction grow faster than the input fraction (stars with
   an inner companion after selection, U: 0.088 / 0.122 / 0.203 / 0.306 at s_f 0.75 / 1 / 1.5 / 2), and the excess per surviving
   companion also grows slightly.
3. **TWm** (row 2 + 5 sigma) moved row 2 TOWARD the model populations (the data sit below most of them), so one population (the LO
   corner region) lies 2.0 sigma from the mutated value and the central chi2 rose by only 4.2. The frozen mutation direction was
   badly chosen. Information only, not a replacement: the opposite mutation (row 2 - 5 sigma) is outside 2 sigma for all ten
   populations (|z| 3.8-15.7) and raises the central chi2 by 45.

The second path PASSED on both footings.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
