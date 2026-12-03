# OCR1 AMENDMENT A2: TW-H judged with the truth drawn as the error is drawn; the slope bias corrected

2026-12-02. Committed alone after the as-frozen twin run (f61af751a2) and its diagnostic (`ocr1_twin_diag.py`,
`ocr1_twin_diag.out`), before any RR Lyrae number on real data (DR3 or DR4) exists and before any DR4 row is read
(ESA still answers 429; the data folder is empty). Criteria and A1 otherwise unchanged. Adopts nothing.

## As-frozen reading (reported first, always)

TW-H HR **FAILS** (pull means -0.33, -0.34, -0.22, -0.12; pull sd 0.31, 0.27, 0.28, 0.29, below 0.6). As frozen, the HR
route, and so the A1 headline, reads **NO VERDICT (KNOWN ANSWER)** on both footings. KA-J, TW-H HB, TW-DC, MU-H (HB, HR)
and MU-DC pass or are detected.

## Why the fail was checked (a fail is verified as hard as a pass)

The HR error is 300 draws of stars + density profile (RRL3R covariance) + beta. The frozen twin held the profile and
beta at their nominal values in the truth, so its scatter holds only the star part (forecast: stars only 0.015 of
sigma_s 0.044). The pull width can then only be about 0.3. The diagnostic, 20 seeds each:
- (a) fixed truth, stars-only error: pull sd 1.01, 1.12, 1.08, 0.94, so the star part is calibrated. Pull means -1.20,
  -1.07, -0.61, -0.24: **V30 and V40 read low** by about 1 star-sigma (about 1.5 %).
- (b) truth drawn per seed from the same profile covariance and beta errors, full error: pull means -0.45, -0.34,
  -0.08, +0.06; pull sd 1.25, 1.04, 1.08, 1.18. Inside every frozen threshold.

**Slope bias** (s_hat - s_true, from the printed V30 and V60): HR +0.0083 +- 0.0045 (as-frozen twin, 20 seeds),
+0.0122 +- 0.0030 (diagnostic a, 20 seeds); HB -0.0181 +- 0.0096 (as-frozen twin). The HR bias moves s toward form B,
the HB bias toward LCDM's band. Neither was in A1's forecast.

## The changes

1. **TW-H is judged on the drawn-truth twin (b)** for each route, with the frozen thresholds (pull mean |<= 0.5|, pull
   sd in [0.6, 1.5]). HR passes as run. HB's drawn-truth twin is run the same way before any DR4 word; if it fails, HB
   reads NO VERDICT (KNOWN ANSWER) (it is reported only, never the headline).
2. **Bias correction of the headline.** s_HR,corr = s_hat - 0.0109 (the inverse-variance mean of the two HR bias
   numbers, +0.0109 +- 0.0025); sigma_s,corr = sqrt(sigma_s^2 + 0.0025^2). A1's labels and thresholds apply to
   s_HR,corr. The uncorrected s and its word are printed beside it. HB's s is reported as s_hat + 0.0181 (error
   +- 0.0096 added in quadrature), uncorrected beside it. The correction was measured on the TW-H mock (6,000 RRab,
   DR4-like errors); the real sample's counts and errors differ, and that is stated beside the word.
3. The bias in V30 / V40 is printed beside the P5 labels of HR (no correction of the P5 points: the scorers run
   unchanged on the files as built).

Thresholds were chosen after the diagnostic was seen (disclosed); they concern the machinery only. No data number of
the lane exists yet except the DR3 BHB dev peek disclosed in A1.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
