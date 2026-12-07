# DR4RVV2 DEPARTURES

## D1 (2026-12-07, after the counts commit, before `--score`; no pair velocity of any list has been read)

Written by the coordinating session and committed by itself before the score stage is run.

### Seen at the counts stage (`counts.out` / `counts.json`, local 215ba81e5c, origin 111aef7981)

The coordinating session's check of the counts commit (it reads `counts.json` and `calibration.json` only):
- K0 PASS, exact: 1,735 / 2,979 / 2,702; C2 0.2909 at n 3,259; 3,434 FAIL of 10,519 evaluable.
- K1 PASS: the eight factors below G_RVS 12 equal DR4RVV1's (max difference 0). 0.25-mag factors 1.131, 1.205, 1.359,
  1.529, 1.686, 6.072 (n 461, 533, 554, 512, 394, 141); none pooled.
- C2b: no bin pruned. C2 PASS: clean FAIL rate 0.0854 (215 of 2,518), recomputed from the by-bin table.
- **C3 FAILS**: nss_multiplicity stars FAIL at 0.163 against 0.115 for the rest, z 1.32, n 104 (line: z > 2).
- M1 PASS: 500 of 500 planted companions turn FAIL; with K = 0, 500 of 500 unchanged.
- Stars: evaluable 7,892, FAIL 915, PASS 6,977, NE 6,940 (R1 6,203; R2 674).
- Pairs: Q2 1,673, ACTIVE 858, NE 4,885; Q1 4,893. Labels and Q1 recomputed from the star statuses: identical.
- Make-up (fainter G_RVS median / total-mass median / light-half share): Q2 12.05 / 1.745 / 0.121; Q1 13.84 / 1.409 /
  0.347; ACTIVE 13.16 / 1.365 / 0.439; NE 14.57 / 1.105 / 0.641.
- Power, recomputed from the 32 skies per hypothesis; T-list PASS in all four cells (P-0 mean 1.007 to 1.015):

| list, footing | mu_N | sd_N | mu_B | sd_B | S |
|---|---|---|---|---|---|
| Q2 canonical | 1.0438 | 0.1026 | 1.1482 | 0.1065 | 1.02 |
| Q2 alt | 1.0423 | 0.0998 | 1.1755 | 0.0911 | 1.34 |
| Q1 canonical | 1.0346 | 0.0621 | 1.1509 | 0.0527 | 1.87 |
| Q1 alt | 1.0391 | 0.0569 | 1.1619 | 0.0598 | 2.16 |

The registration's estimate of Q1's size was wrong: it holds 4,893 pairs, not the rough 3,600 behind its S estimate.

### The word is fixed now

Section 6 reads "NO WORD: ... C3 fails". So the lane's word is **NO WORD on both lists and both footings**, fixed here
before any velocity is read. C4 (score stage) can add a reason; it cannot change the word. Without C3 the lines would
read NO POWER on Q2 (both footings) and on Q1 canonical; Q1 alt is the one cell where S clears 2.

### The silent point, decided before the run

Section 6 names only a C2 failure as leaving the lists unscored, and says nothing of a C3 failure. Decision: the score
stage runs once, as section 7 orders. Reasons:
- only C2 was registered as blocking the run;
- the scorer's score stage, written before the counts existed, prints the numbers under NO WORD;
- the owner's words in the coordinating chat (2026-12-07, about 03:50 UTC): "run the score as soon as counts check out".
  The counts check out as an implementation of the registration; one registered control fails, and that is carried
  by the word.
Every number the score stage prints is information under NO WORD. It moves no gate and no label.

### Beside the word, defined now (POST COUNTS, never the lane's word)

"The numeric lines' reading": per list and footing, what section 6's lines read when C3 is left out of the NO WORD
list (C2, C4, M1 and T-list still count). It is written after C3 was seen to fail and before any velocity. It is
printed beside the frozen word so a reader can see what the numbers say; it carries the label POST COUNTS, C3 FAILED.

### No repair of C3 is attempted

Any replacement set for C3 would be chosen after seeing it fail. The nss list on disk carries no solution types, and
no GO covers fetching them.

### What C3's failure says, both ways at equal strength

- Veto reading: the veto flags only 16 % of the stars Gaia's own tables call multiple, 1.4 times the rest. That fits
  DR4RVV1's forecast (0.11 of companions caught at 1,000 to 10,000 d). A quiet label then removes few companions, and
  the lists are close to unscreened samples. M1 shows the machinery does catch a 100-day companion at 5 sigma.
- Control reading: nss_multiplicity mixes astrometric and spectroscopic solutions and only 104 of its stars are
  evaluable here, so z 1.32 cannot tell a weak response from none. The control may be the weak part, not the veto.

DR4RVV1's own `--score` stays unrun. Nothing here uses the last clause of its D10.

kappa = 1/2 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
