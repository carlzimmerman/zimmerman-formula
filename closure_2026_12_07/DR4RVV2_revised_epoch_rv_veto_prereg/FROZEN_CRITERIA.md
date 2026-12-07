# DR4RVV2: revised epoch-RV stability veto for the DR4 wide binaries (registration)

Registered by the coordinating session on the owner's words of 2026-12-07 (about 03:28 UTC): "register the revised veto
now". Committed by itself, before any pair velocity of an RV-defined subset is read by anyone. This is the separate
registration that `closure_2026_12_05/DR4RVV1_epoch_rv_stability_veto_prereg/DEPARTURES.md` D10 names. DR4RVV1's
criteria, thresholds, statistic, scorer and outputs are not edited. Times are UTC.

The question: does the wide-binary excess of the registered DR4 read stay on pairs whose stars show no radial-velocity
variability in Gaia DR4's per-transit velocities, or does it fall to what hidden companions at the DR4 rate predict?

## 0. What has been seen, and what has not

Seen by the coordinating session before this file was written (so this design is NOT BLIND to any of it):
- DR4RVV1's criteria (ac219a7d95), departures D1-D10, forecast and `RESULT.md`.
- DR4RVV1's label-blind calibration (`calibration.json`, origin 3d86dc2ad4): f by 1-mag G_RVS bin 0.937, 0.899,
  1.003, 1.127, 0.973, 0.903, 0.937, 1.064 (bins 4-12), 1.288 (12-13), 4.541 (13-14); 8,255 calibrating stars.
- DR4RVV1's counts stage (`counts.out`, `counts.json`): QUIET 1,735, ACTIVE 2,979, NE 2,702 pairs; fainter-star G_RVS
  median 12.10 / 13.90 / 14.86; total-mass median 1.73 / 1.12; light-half share 0.136 / 0.605; C2 clean-star FAIL rate
  0.2909 (n 3,259) FAIL against 0.25; C3 0.406 against 0.325, z 2.04, n 155, PASS; power on the realised QUIET list
  S = 1.058 canonical (mu_N 1.0372, sd_N 0.1005, mu_B 1.1435) and 1.398 alt (mu_N 1.0412, sd_N 0.0994, mu_B 1.1802).
- The converter's report: 397,175 transits kept, 304,931 valid, 91,243 invalid with bit 9.
- The fetch session's label-blind table of FAIL rules by G_RVS bin (`closure_2026_12_03/DR4EA1_epoch_screen/
  ea1rv_failrules.txt`, origin of eab064c6e7), in full. The lines this design rests on:
  - bit-9 majority rule: 0 stars at G_RVS < 12; 47 of 2,110 at 12-13; 674 of 1,209 at 13-13.5; 1,142 of 1,454 at
    13.5-14. In the C2 clean set: 2 of 565; 187 of 315; 360 of 413.
  - median valid transits per star: 25 to 47 below 13; 17 at 13-13.5; 2 at 13.5-14.
  - clean-set FAIL by chi2 or range: 14 to 21 stars per bin at 8-12 (about 4 to 6 %); 105 of 565 at 12-13 (59 chi2,
    101 range); 20 of 58 at 6-7.
  - 507 stars with epoch rows have a G_RVS estimate outside 4-14; DR4RVV1 gave them f = 1.
- The registered DR4 full-sample read: gamma-hat 1.1375 +- 0.0629 canonical, 1.1575 +- 0.0572 alt (gate G15 NOT
  DECIDED), and the record's other DR4 wide-binary lanes.

NOT seen by anyone: a pair velocity, gamma-hat, kappa, anchor median or velocity difference of any RV-defined subset.
DR4RVV1's `--score` has not been run. The Figshare rival study has not been opened.

NOT BLIND in one more sense: every list below is a part of the full sample whose gamma-hat is known. A list holding a
share s of the pairs is correlated with the known value at about sqrt(s). The words below are read against mock skies
drawn on the same pairs, which is the registered comparison; the known full-sample value is printed beside every read.

## 1. Inputs

The same inputs as DR4RVV1, unchanged: the converted epoch directory (DR4RVV1 D5-D9), the frozen catalogue of 7,416
pairs, the star table, `rvv1_lib.py`, `rvv1_forecast.py`, the range and dropped-one tables, `tia1_calib.json`. No new
fetch, no network. G_RVS means the scorer's estimate `rvv1_lib.grvs_est` throughout.

## 2. The per-star rule: DR4RVV1's section 2 (with D2, D3, D5) plus three changes

Unchanged: valid transits only; evaluable needs >= 5 valid transits over >= 2.0 yr; L1 (chi2, with the dropped-one
line when N >= 6), L2 (trend, 4 sigma), L3 (range), double-lined FAILS; e' = f x e.

- R1, the RV-informative range. A star with G_RVS >= 13.5, below 4.0, or not finite is NOT EVALUABLE whatever its
  transits hold. Reason (label-blind, seen): at 13.5-14 the median star has 2 valid transits, under the minimum of 5,
  and stars outside 4-14 had no calibration at all.
- R2, the bit-9 majority rule by magnitude. A star with >= 5 transits of which >= 50 % are invalid with bit 9 is
  RV-ACTIVE only when G_RVS < 13.0 (as DR4RVV1). At 13.0 <= G_RVS < 13.5 such a star is NOT EVALUABLE. Reason: bit 9
  marks a transit the archive's own model calls an outlier. At 13-13.5 it fires on 59 % of the clean set, so there it
  is a noise flag. A star whose transits are mostly flagged cannot be called quiet either: its remaining valid
  transits were selected for agreeing with each other.
- R3, the calibration bins. C1's formula is unchanged (`rvv1_lib.calibrate`: median chi2 of all valid transits against
  the chi2 median). Bins: the eight 1-mag bins from 4 to 12 as before; six 0.25-mag bins from 12.0 to 13.5. The
  calibrating stars are those evaluable under R1 and R2 with a finite chi2. From the faint end, a 0.25-mag bin with
  fewer than 100 calibrating stars is pooled with its brighter neighbour. A 1-mag bin with fewer than 10 keeps f = 1.

Nothing else in the per-star statistic changes. Bright stars are left as they were: the 6-7 bin's clean FAIL rate of
20 in 58 is seen and is not repaired here; it moves a few dozen pairs out of the quiet list and into ACTIVE.

## 3. Pairs and lists

Labels as DR4RVV1: QUIET (both stars PASS), ACTIVE (either FAILS), NE otherwise.
- List Q2 (primary) = the QUIET pairs.
- List Q1 (secondary, weaker) = pairs with no FAIL star and at least one PASS star. Q1 contains Q2. A Q1 pair outside
  Q2 is screened on one star only; every Q1 number carries the words "one-star screen".
Read on each list, as DR4RVV1 section 3: gamma-hat and kappa from the registered fit, the anchor-bin median, the group
medians, and the list minus its complement as a median-vtilde difference.

## 4. Controls

- K0, reproduction (before anything else): with R1, R2 and R3 switched off the new scorer must return DR4RVV1's counts
  exactly (1,735 / 2,979 / 2,702; C2 0.2909 at n 3,259; 3,434 FAIL of 10,519 evaluable stars). If not, stop.
- K1: the eight factors below G_RVS 12 must equal DR4RVV1's to 1e-9. If not, stop.
- C1: the calibration (`--calibrate`) is committed before `--counts`.
- C2b, per-bin false alarms (label-blind, one pass, before C2): in each 0.5-mag bin holding >= 50 clean evaluable
  stars, if the clean FAIL rate is above 0.25, every star of that bin becomes NOT EVALUABLE. Labels are rebuilt once;
  the calibration is not redone; the pruned bins are printed. Clean set as DR4RVV1: evaluable, not in
  nss_multiplicity, RUWE in the lowest third.
- C2: after C2b, the clean FAIL rate must be <= 0.25 (line unchanged) and the mock single-star rate <= 0.02 (carried
  from DR4RVV1's forecast, 0.013; the star test is the same code).
- C3: nss_multiplicity stars FAIL more often than the rest by > 2 binomial sigma. Under 30 such stars: NOT EVALUABLE,
  printed beside the word; it blocks nothing.
- C4: DR4RVV1's C4 as changed by its D4, per list.
- M1, planted companions on the real cadence (label-blind, at the counts stage): to the valid transits of a seeded
  random 500 PASS stars add K sin(2 pi t / P + phase) with P = 100 d and K = 5 x that star's median e'; at least 0.90
  must turn FAIL. With K = 0 no status may change. Seed 20261207300.
- T-list: on the 32 P-0 skies the list's mean gamma-hat must lie in [0.95, 1.05].
- T3 on the data (status shuffle within 0.5-mag bins), as DR4RVV1, at the score stage.
DR4RVV1's mock twins T1-T3 are carried: they test the estimator and the star test, which are the same code.

## 5. Power first

At the counts stage, before any pair velocity of a list is read: 32 skies each of P-0, P-DR4 (H_N), and the
registered-size boost per footing (H_B), DR4RVV1's seeds and machinery, on each realised list. One change, required
by R1 and R2: the mock veto tests only stars whose data status under this registration is PASS or FAIL. A star that is
NOT EVALUABLE in the data is never tested in the mock. H_N is read on list pairs the mock does not call ACTIVE.
S = (mu_B - mu_N) / sd_N per list and footing. S < 2 is NO POWER for that list on that footing.

Stated before the run (the coordinating session's estimate, not a result): Q2 should hold about 1,700 to 1,900 pairs
and read S near 1.1 canonical and 1.4 to 1.5 alt, so NO POWER is the expected word on Q2 on both footings. Even if
every DR4RVV1 ACTIVE pair turned quiet (4,714 pairs) S would reach about 1.75 canonical and 2.3 alt. Q1 is larger;
a rough scaling puts it near 1.3 to 1.8 canonical and 1.8 to 2.3 alt. The frozen sample of 7,416 pairs is the limit.

## 6. Words (per list, per footing; DR4RVV1's numeric lines, unchanged)

g = gamma-hat on the list; mu_N, sd_N, mu_B, sd_B from section 5 on the same pairs. The mock scatter carries the
list's sampling error, so each distance below already holds the error of the measured number.
- NO WORD: K0 or K1 stops the run, C1 not committed, C2 or C4 fails, C3 fails, M1 or T-list fails.
- NO POWER: S < 2.
- EXCESS PERSISTS ON RV-QUIET PAIRS: (g - mu_N) / sd_N >= 2 and (mu_B - g) / sd_B < 2.
- EXCESS FALLS TO THE COMPANION PREDICTION: (mu_B - g) / sd_B >= 2 and |g - mu_N| / sd_N < 2.
- BETWEEN: anything else, stated with both distances.
The lane's word is Q2's. Q1's word is printed beside it with "one-star screen"; two lists are read, so a Q1 word is
one of two tries and is stated as such. Under NO POWER the score stage still runs once and prints g, both distances
and the known full-sample value as information; the word stays NO POWER.
If C2 fails after C2b, the word is NO WORD, nothing is scored here, and DR4RVV1's D10 terms stand as written.

## 7. The scorer and the order of work

`rvv2_score.py EPOCH_DIR` with stages `--calibrate`, `--counts`, `--score`: DR4RVV1's scorer with sections 2 to 5 of
this file and nothing else changed; it imports DR4RVV1's library read-only and writes only into this folder.
1. `--calibrate`, committed. 2. `--counts` (K0, K1, C2b, C2, C3, M1, T-list, lists, make-up, FAIL / PASS / NE by
0.5-mag bin for all stars and for the clean set, S), committed. 3. The coordinating session checks the counts
commit. 4. `--score`, once, both lists in the one run. A second scoring run is not made.
The epoch directory is read only by the session that holds it. Machine rules as DR4RVV1 section 10.

## 8. Limits, stated before the read

- The veto sees short-period companions (DR4RVV1's forecast: 0.87 of them at periods under 100 d, 0.11 at 1,000 to
  10,000 d). A quiet pair can still hold a long-period companion; H_N models that.
- The quiet pairs are brighter and heavier than the sample, and the record's excess sits in the light half.
- Stars with fewer than half of their transits flagged by bit 9 are still judged on their valid transits only.
- The reach is about 1 to 2 sigma between the two predictions. A word here moves no gate by itself.

kappa = 1/2 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
