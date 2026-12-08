# EBM4 result: EBM2's rising-tail test graded with Devine's own tail shape

Criteria: `EBM4_CRITERIA.md`, committed alone in 273e976777 before any script or number. Post hoc with respect to
EBM2 and EBM3; not blind. No new fetch. Opened on Carl's words "test it with his own tail shape". Information only:
adopts nothing, changes no gate word (G2 stays FAILS, G15 stays CANNOT BE DECIDED). kappa = 1/2, 5.41 FITTED.
Footings never pooled. Mocks are not a measurement of gravity.

## 1. Frozen words

| | canonical | alt |
|---|---|---|
| **OURS** | **TAIL CARRIES PART OF OUR READING** | **TAIL CARRIES PART OF OUR READING** |
| **HIS** | **NOT EVALUABLE (K2)**; as computed, STAYS PUT | **NOT EVALUABLE (K2)**; as computed, STAYS PUT |
| **PRIMARY** | **NOT EVALUABLE (K2)**; as computed, ACCOUNTS FOR PART OF IT | **NOT EVALUABLE (K2)**; as computed, ACCOUNTS FOR PART OF IT |
| T_o at A = 1 (his tail as published) | 1.0242 +- 0.0025 | 1.0242 +- 0.0042 |
| share of our excess | 0.142 | 0.149 |
| T_h at A = 1 | 1.0000 +- 0.0030 | 1.0000 +- 0.0030 |
| A* (T_o reaches our 1.17 / 1.1625) | BEYOND THE SCAN (A = 4 gives 1.118) | BEYOND THE SCAN (A = 4 gives 1.116) |
| mean kappa at A = 1 | 0.9996 | 1.0005 |

**K2 failed by 0.001.** At A = 0, his statistic's three-seed mean C in the widest bin is 0.979, and the frozen line is
1 +- 0.02. So the HIS and PRIMARY words read NOT EVALUABLE (K2), as frozen. The as-computed HIS word does not hang on
K2. With his own shape the added pairs all sit at v~ >= 1.5, and his statistic takes medians of v~ < 1.5 only. So his
C_wide is unchanged to every printed digit, at every amplitude and on every seed: it is blind to this tail by
construction.

## 2. The scan (truth Newton, shape S2, three seeds 3401-3403, paired against A = 0)

| A | ours canonical T_o | ours alt T_o | his T_h |
|---|---|---|---|
| 1 | 1.0242 +- 0.0025 | 1.0242 +- 0.0042 | 1.0000 |
| 2 | 1.0525 +- 0.0072 | 1.0533 +- 0.0060 | 1.0000 |
| 3 | 1.0850 +- 0.0050 | 1.0833 +- 0.0071 | 1.0000 |
| 4 | 1.1183 +- 0.0042 | 1.1158 +- 0.0060 | 1.0000 |

Our reading rises by about 0.028 for each unit of A. To reach the real 1.17 needs A of about 6: a tail six times
the one he published, on a sky that is Newtonian.

## 3. Information rows

- **S2b, his shape bin by bin:** T_o 1.0225 / 1.0200, T_h 1.0000. The pooled shape is not hiding a separation trend.
- **S2c, his shape continued below 1.5 by continuity** (q = 0.552, 1,304-1,318 added pairs per seed):
  T_o 1.0425 / 1.0408 and T_h 1.0183 / 1.0178. Once the population reaches below 1.5, his statistic moves too, and the
  gap between the two estimators stays near 0.02.
- **I2, planted boost plus his tail (seed 3401):** ours goes from 1.1325 to 1.1600 (canonical) and from 1.1550 to
  1.1775 (alt). The real values are 1.1700 / 1.1625. His C_wide is unchanged (1.0878 / 1.0988).
- **I3, his four widest bins at A = 1 against his real values:** mock 0.994, 1.008, 0.986, 0.979; real 1.002, 1.004,
  1.009, 1.088; chi2 11.07. A Newtonian sky with his tail does not give the step he sees in his widest bin.

## 4. Controls

| control | result |
|---|---|
| K0: the mock tail matches his published tail in all ten bins | PASS (largest miss 1.0e-4) |
| K1: ours at A = 0 recovers Newton | PASS (0.9950 / 0.9933, se 0.008) |
| K2: his C at A = 0 within 0.02 of 1 above 850 AU | **FAIL**: widest bin 0.979 (seed mean 0.9862, 0.979 in the last two bins) |
| K4: the import reproduces EBM2's S2 cell exactly | PASS (C_wide 0.99291729..., n_U 713) |
| MUTATE: added pairs take bound pairs' v~ | reads as required: D_o -0.0008 / -0.0017, D_h -0.0007. The shift is the tail's doing |
| Lean | `EBM4.lean` exit 0; `EBM4_MUTATE.lean` exit 1 (certifies the as-computed codes) |

## 5. What it says

- With his own shape, his published tail lifts our estimator by 0.024 on a Newtonian sky. That is 14-15 % of our
  excess and 16-17 % of the gap between the two estimators. It accounts for the same part as EBM2 found with the
  wrong shape (18-20 %), and slightly less.
- His statistic cannot see a tail that lives only above v~ 1.5. That is one reason the two estimators can differ on
  the same pairs. But at the size he publishes, it explains about a sixth of the difference.
- A boosted sky plus his tail reads 1.16 / 1.18 through ours, close to the real pairs. A Newtonian sky plus his tail
  reads 1.02. Neither reading is adopted here.
- With EBM1 (companions) and EBM2 / EBM3 (other tail models), the rest of the 0.15 gap is still not accounted for
  by any contaminant model tested at a size his data allow.

## 6. What EBM4 does not do

- It does not say what the tail is, and it does not test his alpha_grav.
- S2 adds nothing below v~ 1.5. S2c is one guess at that part.
- One kick-free bound base, three seeds. K2's failure leaves his statistic's own zero point in the widest bin at the
  0.02 level.

## 7. Files

`ebm4.py` (imports ebm2.py unchanged, sha-checked), `ebm4_mocks.json` / `.out`, `ebm4_fit.out`, `ebm4.json`,
`ebm4_words.out`, `ebm4_MUTATE.json` / `.out`, `ebm4_lean.py`, `EBM4.lean`, `EBM4_MUTATE.lean` and their `.out`
records, and `rows/*.fit.json`, with paths written `<repo>`. Mock CSVs and pipeline logs are not committed. No
departures.
