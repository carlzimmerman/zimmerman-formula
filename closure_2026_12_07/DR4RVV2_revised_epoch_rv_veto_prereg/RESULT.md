# DR4RVV2 result: NO WORD (the known-multiples control fails); the numbers are printed as information

Criteria `FROZEN_CRITERIA.md` (origin 12d1b6ddc5, committed alone first). Departure D1 (`DEPARTURES.md`, origin
04e0892cd1, committed alone after the counts and before the score). Scorer `rvv2_score.py` (origin 82cf6efd68; score
stage bbab779827), calibration 17e76473c0, counts 111aef7981, the one scoring run 51e36f1ce5 (2026-12-07, 03:58 UTC;
`score_done.json` blocks a second run). Built and run by the session that holds the epoch directory; checked by the
coordinating session from the committed files. Lean `RVV2.lean` exit 0, `RVV2_MUTATE.lean` exit 1.

Information only. The registered Gaia DR4 wide-binary label stays UNDECIDED on both footings; gate G15 stays NOT
DECIDED. NOT BLIND to the full-sample value (1.1375 +- 0.0629 canonical, 1.1575 +- 0.0572 alt): each list is a part
of that sample.

## The word

**NO WORD on both lists and both footings.** Control C3 fails: stars in nss_multiplicity FAIL the veto at 0.163
(17 of 104) against 0.115 for the rest (898 of 7,788), z 1.32 against the line of 2. The word was fixed in D1 before
any velocity was read.

Everything else behaved: K0 reproduces DR4RVV1's counts exactly; K1; C2 0.0854 (215 of 2,518) against 0.25, where
DR4RVV1 read 0.291; M1 500 of 500 planted companions caught; T-list; C4 in all four cells.

## The numbers (information; gamma-hat g on each list against the two predictions drawn on the same pairs)

| list, footing | pairs | g +- fit error | companion sky mu_N +- sd | boost sky mu_B +- sd | (g - mu_N) / sd_N | (mu_B - g) / sd_B | S |
|---|---|---|---|---|---|---|---|
| Q2 canonical | 1,673 | 1.0475 +- 0.100 | 1.0438 +- 0.1026 | 1.1482 +- 0.1065 | +0.04 | +0.95 | 1.02 |
| Q2 alt | 1,673 | 1.0200 +- 0.095 | 1.0423 +- 0.0998 | 1.1755 +- 0.0911 | -0.22 | +1.71 | 1.34 |
| Q1 canonical | 4,893 | 1.1500 +- 0.060 | 1.0346 +- 0.0621 | 1.1509 +- 0.0527 | +1.86 | +0.02 | 1.87 |
| Q1 alt | 4,893 | 1.1675 +- 0.061 | 1.0391 +- 0.0569 | 1.1619 +- 0.0598 | +2.26 | -0.09 | 2.16 |

Q2 = both stars tested and passing. Q1 = no failing star and at least one passing ("one-star screen"); it contains Q2
and is one of two tries.

| list, footing | frozen word | the numeric lines' reading (D1: POST COUNTS, C3 FAILED; never the lane's word) |
|---|---|---|
| Q2 canonical | NO WORD | NO POWER (S 1.02) |
| Q2 alt | NO WORD | NO POWER (S 1.34) |
| Q1 canonical | NO WORD | NO POWER (S 1.87) |
| Q1 alt | NO WORD | EXCESS PERSISTS ON RV-QUIET PAIRS (one-star screen, one of two tries) |

## Other sets and checks (information)

- The same fit on the other labels: ACTIVE (858 pairs) 1.085 +- 0.144 canonical, 1.2625 +- 0.191 alt; NE (4,885
  pairs, of which 3,220 are Q1's one-star pairs) 1.1975 +- 0.056 canonical, 1.185 +- 0.056 alt.
- Q2 against NE, two disjoint sets, with the combined error of both: -0.150 +- 0.115 canonical (1.3 sigma) and
  -0.165 +- 0.110 alt (1.5 sigma). The coordinating session's arithmetic from the printed fits, post hoc.
- T3 on the data (statuses shuffled inside 0.5-mag bins, which keeps the make-up): Q2 minus its complement in median
  vtilde -0.0243, shuffled -0.0184 +- 0.0062 (share at or beyond 0.18); Q1 -0.0312, shuffled -0.0229 +- 0.0067
  (0.14). The quiet label adds -0.006 +- 0.006 and -0.008 +- 0.007 beyond what the make-up alone gives.
- C4's two Newtonian-window numbers (kappa, anchor median), as distances from the skies:
  - Q2: within 2 sd of all three skies (no companions, DR4-rate companions, boost) on both footings.
  - Q1: within 2 sd of the no-companion sky; 2.6 and 3.2 sd below the DR4-rate companion sky (canonical; 2.9 and 3.2
    alt); within 2 sd of the boost sky on canonical only (anchor -2.3 sd on alt).
- Make-up: Q2 is bright and heavy (light-half share 0.121, fainter-star G_RVS median 12.05); Q1 0.347 and 13.84; NE
  0.641 and 14.57.

## Both readings, at equal strength

- **Law reading.** On the one list with power, 4,893 pairs with every star that shows RV variability removed, g is
  1.150 / 1.1675: on the boost prediction (0.02 / -0.09 sd) and 1.86 / 2.26 sd above the companion prediction. Its
  Newtonian-window numbers sit below the DR4-rate companion sky by about 3 sd. What cuts against reading more into
  it: the list is two thirds of a sample whose value was already known; C3 failed, so the veto removed few of the
  known multiples and the list is close to unscreened; the companion model is provisional and failed its own mock
  calibration in DR4FM1; it is one of two tries.
- **Companion reading.** Where both stars are tested, 1,673 pairs, g is 1.0475 / 1.0200: on the companion prediction
  (+0.04 / -0.22 sd) and 0.95 / 1.71 sd under the boost prediction. The excess sits in the pairs that hold an untested
  faint star (NE 1.1975 / 1.185), where a hidden companion cannot be excluded. What cuts against reading more into
  it: S is 1.02 / 1.34, so the list cannot tell the two predictions apart; Q2 against NE differs by 1.3 / 1.5 sigma
  only; Q2 is heavy and bright, and the record already had the excess in the light half; the shuffle shows the quiet
  label itself adds nothing detected beyond that make-up.

Neither reading is carried by this lane. The split it was built to make (screened against unscreened) is, in this
sample, the same split as bright and heavy against faint and light.

## Limits

- The frozen sample: 7,416 pairs, 3,772 with epoch velocities for both stars at all.
- The veto sees short periods only; C3 says it flags 16 % of the stars Gaia's own tables call multiple.
- Stars at G_RVS 13.25 to 13.5 carry an error factor of 6.07, so their PASS is a weak statement.
- The mock companion population (P-DR4) is provisional.

## Not done

- No repair of C3 (D1). DR4RVV1's own `--score` stays unrun.
- No second scoring run, no change of list, bin or threshold after the read.

## Files

`FROZEN_CRITERIA.md`, `DEPARTURES.md`, `rvv2_score.py`, `test_rvv2_pool.py` / `.out`, `calibration.json`,
`counts.json` / `.out`, `score.json` / `.out`, `score_done.json`, `RVV2.lean`, `RVV2_MUTATE.lean`, `compile.txt`,
`compile_MUTATE.txt`, this file.

kappa = 1/2 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
