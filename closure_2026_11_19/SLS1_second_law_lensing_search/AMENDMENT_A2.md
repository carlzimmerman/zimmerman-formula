# SLS1 AMENDMENT A2 (2026-11-19, after graded run 1; forced by frozen checks; kept as sls1_grade_run1_KA2_fail.out)

Run 1 failed two frozen checks, so every label in it is NO VERDICT. All its numbers were seen (disclosed in full: the
file is kept). Fixes, dictated by the checks, not chosen; no sample, statistic, threshold or label rule changes:
1. KA2 (numeric projection of the lens alone vs ILC1's law cells, 1e-3) failed at 3.2e-2. Cause traced: the cylinder
   projection itself agrees with the analytic law to 5e-5 (checked at X = 0.1 to 1000); the annulus cell
   mu(R1) - mu(R2) + 2 int mu dln(rho) cancels heavily and was read by linear interpolation on the 90-point rho grid
   (4e-3 to 3e-2). Fix: mu is carried from the 90-point grid to a 16x finer grid by a cubic spline in ln rho before the
   cell is formed (test: 9.5e-5 on one lens). Applies to every neighbour cell and to KA2 alike.
2. MU1 for the tertile slopes (M_b, z) failed (mean of S/sigma +1.29 and +0.55): the null used each shuffled tertile's
   own mean x, which differ only by chance and carry the real within-cell M_b (z) trend into the null. A label shuffle
   keeps the label positions: the shuffled tertiles are placed at the real tertiles' mean x. The halves nulls passed
   (means +0.07 to +0.17, sd 1.22 to 1.25: the jackknife sigma runs about 20 % small; labels are read with the frozen
   jackknife sigma, and the inflation is stated in RESULT.md).
Reported beside, labelled POST HOC (after run 1 was seen): the environment-split prediction of H1 with the uncorrected
bracket (a) (the frozen prediction uses the corrected bracket, whose completeness factor reaches 72 at z 0.43); the
environment split inside KiDS-N and KiDS-S; environment x colour and environment x (LePhare sSFR < -15) crosses;
environment quartiles.
