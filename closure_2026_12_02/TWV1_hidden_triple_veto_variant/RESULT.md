# TWV1 result (V0-V3 and A1 R1-R4; A2 pending its fetch)

Information only. The registered DR4 result (canonical 1.1375 +- 0.0475, alt 1.1575 +- 0.0487, 7,416 pairs,
statistical error only, no label) is unchanged. No theory verdict. kappa = 1/2 and 5.41 FITTED. Footings never pooled.
Rule 6 stays ADOPTED. Adopts nothing. Departures D1 (counts before the code commit) and D2 (idle fit gate) in
DEPARTURES.md.

## Section 5 sentence (V1 removed 2.99 %, under the 10 % line)

On the registered DR4 catalogue, no veto built from the 19 DR4 multiple-star tables we hold can remove more than 222
(3.0 %) of the pairs. A veto removing about three-quarters of a sample is therefore not a table veto on a catalogue
like this one; the difference lies in the base selection or in vetoes outside these tables.

## Rows

| row | what | pairs kept | canonical | alt | VET1 word |
|---|---|---|---|---|---|
| ref | registered primary | 7,416 | 1.1375 +- 0.0475 | 1.1575 +- 0.0487 | |
| V1 | union of 19 tables | 7,194 | 1.1375 +- 0.0475 (shift -0.00) | 1.1525 +- 0.0437 (-0.10) | No contamination signal |
| V2 | the 222 removed, alone | 222 | | | NOT EVALUABLE (N < 1000) |
| R1 | RUWE < 1.15 both stars | 7,193 | 1.1300 +- 0.0475 (-0.16) | 1.1375 +- 0.0450 (-0.41) | No contamination signal |
| R2 | R1 + V1 | 6,984 | 1.1375 +- 0.0475 (-0.00) | 1.1450 +- 0.0450 (-0.26) | No contamination signal |
| R3 | the 223 RUWE-removed, alone | 223 | | | NOT EVALUABLE (N < 1000) |

V3, random 1,554 of 7,416 pairs (the public claim's kept N), 5 draws: canonical 1.05 to 1.29 (sigma_fit 0.10 to
0.12), alt 1.04 to 1.29 (sigma_fit 0.09 to 0.13). R4, random 7,193 pairs, 5 draws: canonical 1.12 to 1.15, alt 1.13
to 1.16.

## A1 section 4 sentence (R1 word: No contamination signal)

On our 7,416 DR4 pairs, RUWE < 1.15 does not move gamma-hat (canonical 1.1375 to 1.1300, alt 1.1575 to 1.1375; 7,193
kept); the drop to about 1 in the public analysis is not reproduced by this cut alone here.

## Plain notes

- RUWE < 1.15 removes only 223 pairs (3 %) here, because the registered sample already holds RUWE < 1.4 and the stars
  are bright and nearby.
- At 1,554 pairs the frozen pipeline's sigma_fit is about 0.10 to 0.12, and a random subset of that size can land
  anywhere from about 1.05 to 1.29. A quoted +-0.04 at that N comes from a different estimator; the two errors are not
  comparable without his method.
- Not covered: gbms_multiples, vari_eclipsing_binary, isolation, his RV and CMD cuts; the IPD cut (A2) waits for its
  fetch.
