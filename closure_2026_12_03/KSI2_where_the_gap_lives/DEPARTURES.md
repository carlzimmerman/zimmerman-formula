# KSI2 departures

Found by the run or by the independent review (an Opus subagent, which read the script against the criteria and found no
material defect). None changes a word.

## D1 (found by the run): the redshift split's recount

**What happened.** ISO1's counting code draws each lens's background lines of sight from lenses of the same set whose
comoving distance differs by more than 500 Mpc. In the half z < 0.25 (comoving distance about 420-1,000 Mpc), most lenses
have no such partner, so the draw never ends. The first run hung there and was stopped.

**The repair.**
- Each z half takes W10's recount (`iso1_nb_iso.npz`, partners drawn over all of W10), restricted to that half's
  redshift groups. The groups' z bins have edges at 0.10 + 0.05 k, so the cut at 0.25 is exact.
- The counts are additive over groups. KA-ZED checks that the two halves sum to W10's ex230 and Ng exactly: PASS.

**The other splits** keep the frozen per-half recount.

## D2 (MINOR, review): the jackknife count for the sky halves

- Each sky half lies in 25 patches, but its sigma was computed over all 50. That makes the half's covariance about 2 %
  larger (sigma 1.0104 times), so each half's G1M pass test is about 1 % more lenient.
- No half sits near its pass line: the sky halves' G1M read 4.1-6.3 sigma.
- Delta and its sigma are unaffected.

## D3 (MINOR, review): when the linear difference is used

- The word switches to the linear amplitude difference whenever any jackknife replicate's log A is undefined. That is
  broader than "if a G1M amplitude is <= 0", and is the same reading as KSI1's D3.
- No G1M amplitude or replicate was <= 0 in this run, so every word was read in log A.

## D4 (from KSY1's D2): G3M and chi^2 are not readings of the sky in this data form

- The ratio B21 x ESD_H / ESD_W10 divides by a W10 profile that is consistent with zero in mass bin 1 at 2.6 Mpc. That
  is why Delta G3M's sigma is NaN and why the halves' chi^2 and G3M swing.
- G1M, which carries every word, is well defined: the W10 profile is at least 4 sigma positive there.

## D5 (MINOR, review): reporting gaps

- p is printed in `ksi2.json`, not in `ksi2.out`.
- A NaN log A is written to the JSON as NaN.
- KRR1's known answers KA1-KA5 inside each half's `build()` are not re-reported.
- The re-measured profile code has no known answer of its own (the same as KSI1's D4).

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
