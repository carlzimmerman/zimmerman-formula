# Carl's decision 2026-12-10: the erratum to FRZ1's G11a row is applied

**Carl's decision (2026-12-10):** apply the erratum candidate raised by G11R1 (`closure_2026_12_09/G11R1_g11a_grader_reconciliation/RESULT.md`, origin 936b9643bb, item 2).

FRZ1 is a hashed freeze (`closure_2026_12_08/FRZ1_record_freeze/FREEZE_HASHES.txt`). This file corrects the frozen G11a row going forward; it does not rewrite the frozen file. Wherever the record quotes G11a, this file's numbers supersede the FRZ1 row.

## The error

The FRZ1 rows G11 and G11a (CLOSURE_SHEET.md lines 48-49) quote FBR1 (e5a27bfff3):
- the 0.5-1.1 Mpc group short by +0.142 dex (+6.2 sigma) canonical and +0.139 (+6.0 sigma) alt;
- 1.3-2.7 Mpc described as over-predicted.

Those numbers pair one sample's measurements with another sample's stack:
- the a1 neighbour excess was counted on SLS1's 40,667 host-free lenses;
- the stack is ISO1's 181,477 isolated lenses.

The frozen row defines a1 as the measured neighbours around the stacked lenses. By that definition the row's numbers are ISO1's.

## The corrected row (canonical / alt)

| Quantity | FRZ1 as frozen (FBR1) | Corrected (ISO1, the record's correction per PRX1) |
|---|---|---|
| CENTRAL chi2 | 319.0 / 316.9 | **199.1 / 195.8** |
| G1M (0.5-1.1 Mpc) | +0.142 / +0.139 | **+0.185 / +0.181** |
| G3M (1.3-2.7 Mpc) | -0.316 ("over-predicted") | **+0.273 / +0.272** |
| Shape | model high at 1.3-2.7 Mpc | **model low at every radius beyond 0.5 Mpc** |

Positive means the data exceed the model.

## What does not change

- **The G11a word stays FAILS / FAILS.** The chi2 is still above the line 73.7.
- **The tally is unchanged:** form B 10 / 4 / 2 + 1 NO-GO by Carl's decision of 2026-12-10, and 10 / 5 / 2 on the letter.
- **The G11 parent row's "what would close it" now reads:** more lensing at every radius beyond 0.5 Mpc, not a radial reshaping.
- **G11R1's profile result stands:** no non-negative layout scaled by M_b at 0.3-3 Mpc closes G11a alone (best chi2 98.7 / 95.1).
- **The jackknife-covariance reading of RAW11's raw stack (chi2 58.8) is a different measurement.** It is not the gate's covariance and is not adopted here. Lane GPC1 is testing whether it is legitimate.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts no theory.
