# KSI1 departures

All were found after the criteria were committed (origin 825ec29243): by the run itself, or by the independent review (an
Opus subagent that read the script against the criteria, KSY1, ISO1 and KRR1, and found no material defect). No number of
a reading was changed by any of them.

## D1 (MATERIAL to the frozen word): KSY1's staging check K2 reads FAIL

- **What failed.** `KSY1_kids_outer_systematics/ksy1_stage.json`, check K2, its second clause. The planted 1 / R profile,
  averaged over a bin's pairs, was compared with the profile at the bin's weighted mean R to 2 %. It reads 2.15 %.
- **What passed.**
  - K2's first clause, exact recovery to 1e-8: it reads 7e-13.
  - K1 (CFG110's sums reproduced, max relative difference 0).
  - K3 (patches equal CFG96's).
- **The cause, as KSY1's session found it (KSY1 D1, origin 8499183abb).** The criteria name the stacked bin, but
  KSY1's staging code evaluated the clause per lens and bin cell; some of those cells hold only 2-3 sources. On the
  stacked bin the clause reads 0.80 % at most, a PASS. An earlier version of this entry put the failure down to the
  tolerance being too tight; that reading is replaced by KSY1's.
- **With K2 read on the stacked bin,** KSI1's only failing check is the bite (2.7 sigma against 3). The frozen word stays
  NO VERDICT, and the word under the gates stays NO POWER.
- **Frozen consequence.** Section 1 of the criteria makes this NO VERDICT on both footings. The run prints that word, and
  keeps the would-be words beside it.
- **Ownership.** KSY1's own session owns the staging and its departure. This lane only records that it read the check as
  frozen.

## D2 (MINOR, review): neighbours with LOGMSTAR <= 0 are left out of the I veto

- The catalogue has exactly one such row (LOGMSTAR = 0.0, a placeholder value). No C lens has a missing LOGMSTAR.
- The effect is nil, but the rule was not in the criteria.

## D3 (found by the run): log A is undefined when a group's amplitude is <= 0

- **What happened.** The first run stopped with a TypeError at the Delta step: a group's amplitude was <= 0 for one of the
  sets. The review had flagged that possibility (its point 4).
- **The change.**
  - The rerun prints such an amplitude as "A = ...".
  - It reports beside every log difference the linear difference A_S - A_M with its jackknife sigma.
  - If log A of G1M is undefined, the word rule reads the linear difference in its place. The sign means the same thing.
- **Effect on the words:** none. They are fixed by D1 and by the power floor.

## D4 (MINOR, review): what the known-answer checks cover

- **KA-W10** reproduces ISO1's chi^2 through the model harness. At W10 the data ratio is 1 by construction, so the
  re-measured profile code (`esd`, the jackknife, `data_cov`) is not exercised by any known answer.
- **What covers it instead:** its correctness rests on KSY1's staging checks and on the review's reading of the code
  (bin-major order equal to KRR1's; mass bins equal to KRR1's; KG2SUN cancels in the ratio).

## D5 (MINOR, review): the bite's weights

- The pooled ratio is sum(WGt) / sum(WW) over lenses, bins and the four G1M radii. It is therefore weighted by the
  estimator's own source weight x Sigma_crit^-2, not by lens count.
- The criteria said "lens-weighted", which can be read either way.

## D6 (MINOR, review): the patches in the Delta jackknife

- The jackknife runs over the 25 patches that hold matched lenses. I also occupies all 25.
- The other 25 patches hold no lens of M, C or I. They enter only through the W10 normalisation, which is nearly common
  to both sides of Delta.

## D7 (scope note, review): the match

- Six DESI galaxies are matched by two W10 lenses each. They are treated independently.
- No cut compares the spectroscopic z with the lens photo-z:
  - 112 lenses of M and 40 of I differ by more than 0.1 in z;
  - the smallest matched spectroscopic z is 0.0033, where the 3 Mpc veto radius covers a wide angle.
- The criteria ask for no such cut, so none is applied.

## D8 (MINOR, review): ISO1's counting code and its own failure handling

- If ISO1's flag check had failed inside the exec, its `finish()` would have written `iso1_nb.json` / `.out` into this
  folder and stopped silently. It did not fail: the KA-recount passed.
- No read path changes under the wrapper.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

## D9 (found after the result, from KSY1's D2): G3M and chi^2 are not defined in this data form

- **The problem.** D_S = B21 x ESD_rec,S / ESD_rec,W10 divides by the re-measured W10 profile. In mass bin 1 at
  R = 2.60 Mpc, which lies inside G3M, that profile is -0.03 +- 0.16, consistent with zero, so the ratio there is
  unstable. KSY1's session found and documented this as its D2.
- **What it breaks.** The G3M amplitudes and the chi^2 of every set: C's -1.4 dex and I's negative amplitude, and the
  chi^2 of 360-660.
- **What it does not break.** At G1M the W10 profile is at least 4 sigma positive in every bin. G1M decides this lane's
  word, so the word is unaffected.
- **Correction.** RESULT.md withdraws the earlier reading of I's G3M as a hole the veto carves, and says to read only the
  G1M column.

## D10 (found after the result, by an independent review of the KIL1 draft, finding 4): the veto's volume

- The I veto is a 3 Mpc physical, +-1000 km/s cylinder, fixed in the criteria. At z = 0.15 it holds about 6.6 times the
  volume of B21's stated 3 Mpc sphere, and about 2.0 times W10's 3 Mpc, |dchi| < 10 Mpc window.
- Both masses are DESI's LOGMSTAR. The threshold is >= 0.1, against B21's > 0.1.
- The 81 % count is therefore a count of neighbours in that cylinder, not of B21's rule failing. RESULT.md's corrections
  section says so.
- The words do not change. I fixed only who enters the I set, and I is under the power floor in any case.
