# SLS2 AMENDMENT A2 (2026-11-20, after full run 1; kept as sls2_run1_frozen_plant.out / .json)

Run 1 passed KA1, KA2 (1.514 / 1.380), KA3 (140,810 / 40,667, host-free set identical to hostscan.py), MU-SWAP (both
footings) and MU-PLANT for late types, and FAILED MU-PLANT for early types (planted s 0.5 recovered as +0.012 +- 0.175 /
+0.005 +- 0.174), so every label in run 1 is NO VERDICT. All run-1 numbers were seen.
Cause (algebra, not a code fault): the frozen plant keeps the real residual about the class's FREE-amplitude G fit,
while s is fitted at FIXED A_ref. The recovered value is then 0.5 + s_real - A_fit / A_ref + (1 - A_fit / A_ref) x
(projection of the m0 model on the s direction); with early A_fit / A_ref = 1.087 that gives about 0, as seen. The arm
did not test recovery; it showed that s is sensitive to the level offset between hosted and host-free classes.
Replacements (both are recovery tests of the estimator as frozen):
 (i) residual about the class's own s fit at fixed A_ref, plant s_p = 0.5 (exact bookkeeping check);
 (ii) noise plant: the stacked data vector replaced by A_ref m(s_p = 0.5) plus Gaussian noise with the class's
      jackknife covariance x 1.5625, 300 draws; passes if the mean is within 0.5 sigma of 0.5 and the scatter is 0.6 to
      1.5 times the quoted sigma.
The frozen plant is still printed. Added, POST HOC, because the failure shows the A_ref dependence: s with A and s both
free on the hosted class (no host-free reference). Also: run 1 peaked at 4.9 GB resident memory (limit 3 GB); the
table build is chunked smaller and the peak is printed at each stage. The 15,000-lens subset outputs named in A1 were
deleted, as A1 said they were not kept.
