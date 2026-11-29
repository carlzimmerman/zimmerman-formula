# CIA1 amendment A5: the third published stellar mass, and what was already published about this disc and its class

Committed alone, before its script. 2026-11-28, after version 1.3 of the note was deposited (DOI 10.5281/zenodo.24640922).
POST HOC. The governing result does not change: under CFG809 [CI](2-1) is NOT DETECTED, log M_gas < 11.20, NO SIDE 8 of 8.
kappa = 1/2 FITTED; one disc excludes no model; not theory closed.

## Why this amendment exists

The owner asked whether anyone else had a prediction for this disc that came as close, and then asked for a literature search.
The search found no registered prediction for this disc by anyone else. It found four earlier published results that bear on
the comparison, and it turned up a fault in the note: versions 1.0 to 1.3 speak of "two published stellar masses", but a third
is published and is in this record (CFG572's criteria of 2026-10-09 list it as a reported-only branch): the ASPECS value,
log M_star = 11.1 +- 0.1. With it the stars alone exceed the measured circular speed.

Stated before the script is run: the numbers below were first worked out in conversation, before this amendment was written.
Nothing here is a test. The look-ups that are not read from a file in this repository or from a paper's own PDF text are
labelled PROVISIONAL in the look-up record that is committed with the script.

## A5-1 The third stellar mass

Branch M_star 11.10, reported only and not a sealed branch (the seal has 10.89 and 10.76). For the six readings already in
the record, three gas shapes and two footings (36 branch-readings), with the same baryon functions (`v2s`, `v2g`), the same
sigma (the flux error and the plan's 0.2 dex stellar systematic, as in `delta_v`) and the same 2 sigma wording:

- the speed the stars alone give at R_e, against the measured 206 km/s and against what each row asks;
- for the four sealed rows, the sealed reference L-ref and the zero-acceleration row N0: whether the row is FLOOR at this
  stellar mass, Delta, Delta/sigma, the count in tension, and which row is nearest;
- the share of V_c^2 the baryons leave.

The speed each row asks does not depend on the stellar mass; the script checks that the sealed values at 10.89 and 10.76 agree.
Whatever prints is reported, including every count against the framework rows.

## A5-2 What was already published

From the look-up record (sources, how each value was read, and how many times):

1. **The gas of this disc, measured from dust (Aravena et al. 2020, ASPECS).** The tabulated molecular gas masses, as
   logarithms, against the sealed requirement ranges at both stellar masses and against the two readings of this lane.
2. **The empirical gas scaling relation (Tacconi et al. 2018).** log t_depl (Gyr) = 0.09 - 0.62 log(1+z) -
   0.44 log(sSFR/sSFR_MS) + 0.09 (log M_star - 10.7), the paper's "best" fit; the size term is left out. Applied to this
   disc with the published star-formation rate, for the published main-sequence offset and for zero offset, and for the
   three stellar masses: M_gas = SFR x t_depl.
3. **MOND on six discs of the same class (Milgrom 2017).** His two interpolating functions with his a_0 = 1.2e-10 m/s^2,
   first checked against the six values of each function in his Table I, then applied to this disc's acceleration at R_e.
   His own six values and his statement on a larger a_0 at z ~ 2 are quoted from the paper.
4. **LCDM simulation and the kinematic sample (Uebler et al. 2021; Nestor Shachar et al. 2023).** Quoted from the abstracts.

## A5-3 Wording

- None of these is a registered prediction for this disc. Each is named for what it is: a measurement, an empirical
  relation, an analysis of other discs made after their data were published, a simulation comparison, a fit.
- Arithmetic done here on someone else's published formula is labelled as this lane's arithmetic, not as that paper's number.
- The note says in the same place that the gas of this disc had been measured before the seal, and that the framework's
  conclusion about a larger a_0 at z ~ 2 was reached for the class in 2017.
- No word stronger than the lane's labels.
