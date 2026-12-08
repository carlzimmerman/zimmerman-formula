# CSC1 departures (dated)

## D1, 2026-12-08: K0c missed its frozen line; the frozen word is NOT EVALUABLE; one post-result confirmation run

- **What failed.** K0c required the factor route (10^0.017 on every cluster, on top of ZN4's +0.005) to reproduce
  RTG13's GASP job to 1e-6 in Z. It reproduced it to 1.3e-4 (worst cell, f* 0.034 h 0.672). The data side is identical
  to 4e-16. Only pred differs, by at most 1.5e-5. The likely cause is float rounding: the product
  10^0.005 x 10^0.017 per cluster against one factor 10^0.022 inside the grader's numerical solves. The 1e-6 line
  assumed bitwise equality, which the two routes do not give. By section 7 of the criteria, a failed control means
  **NOT EVALUABLE** on both footings. That is the frozen word. It stands, and this departure does not change it.
- **Confirmation (post-result, `csc1_d1.py`, `csc1_d1.out`).** The generous corner's pred job was re-run with the gas
  edge entered through RTG13's own text route (GAS 0.022, the R1 factors on top, offsets x 0). This route needs no
  factor-route check. The corner's pred moves by at most 6e-8. Generous corner Z:
  - canonical: +2.064, +1.968, +1.751, +1.673;
  - alt: +2.051, +1.954, +1.739, +1.660.
  Both read REACHES THE LINE (f* 0.0615). LCDM at the same corner reads -3.91 / -3.86, the same as csc1.
- **The reading that this departure supports, not a frozen word:** REACHES THE LINE on both footings, at f* 0.0615.
  The margin below the line is 0.25 / 0.33 in Z (canonical h 0.672 / 0.686). That is about 2,000 times the size of
  the K0c discrepancy.
- **Implementation note.** The word function compares Z rounded to 1e-6 with 2, so the planted model at exactly
  Z = 2 is read as on the line. No corner cell lies within 0.01 of 2 except f* 0.034 h 0.686 (+1.968 / +1.954), and
  that f* does not decide the reading because its h 0.672 cell is over the line.
