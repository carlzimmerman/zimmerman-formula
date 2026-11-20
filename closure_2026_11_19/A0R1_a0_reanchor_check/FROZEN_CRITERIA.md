# A0R1 FROZEN CRITERIA: do the rotation curves accept a0 re-anchored on the framework's own CMB fit? (2026-11-19, scratch, untracked)

Written before any A0R1 number is computed. kappa = 1/2 FITTED; not theory closed. Footings never pooled. Adopts nothing:
the footings stay as they are unless the owner decides otherwise.

## Why
Lane CSA1 (tonight) and the lead's check found that both footings are kappa = 1/2 applied to Planck 2018's numbers
(H0 67.4, Omega_Lambda 0.6847): canonical 9.3603e-11 = c sqrt(G rho_Lambda) / 2, alt 1.1312e-10 = c sqrt(G rho_crit) / 2.
With kappa = 1/2 on CSA1's own CMB fits the same two definitions give 9.5565e-11 / 1.1460e-10 (tau prior, L6T) and
9.6939e-11 / 1.1559e-10 (tau free, L6P). A0R1 asks only whether raw rotation curves can tell these from the footings.

## Data
SPARC: `real_research/data/sparc_data/*_rotmod.dat` (175 galaxies) and `real_research/data/SPARC_Lelli2016c.mrt` (Q, Inc).
Cuts (the survey team's standard ones, stated as their assumption): Q <= 2, Inc >= 30 deg, errV / Vobs <= 0.10, R > 0,
V_bar^2 > 0. Baryons: V_bar^2 = sign(Vgas) Vgas^2 + U_d Vdisk^2 + U_b Vbul^2, with U_d = 0.5, U_b = 0.7 (the record's
choice, PD1 `pd1.py`). g_obs = Vobs^2 / R, g_bar = V_bar^2 / R. No per-galaxy fitting of any kind.

## Statistic
Residual D = log10 g_obs - log10 g_law(g_bar; a0), g_law = g_bar / 2 + sqrt(g_bar^2 / 4 + a0 g_bar).
- S1: rms of D over all points. S2: the same with each galaxy weighted equally. Both reported; S1 is primary.
- a0* = the a0 that minimises S1 on a grid 0.60e-10 to 1.60e-10 (step 0.002e-10); its statistical error from 1000 bootstrap
  resamples of galaxies (seed 20261119). Also reported: a0 where the mean of D is zero.
- Mass-to-light systematic: repeat with U_d = 0.4 and 0.6 (U_b = 1.4 U_d). Reported as a range of a0*, not a verdict.

## Verdict, per footing and per re-anchored value
Paired bootstrap (same resamples) of Dr = S1(re-anchored) - S1(footing), giving sigma_Dr:
- DISFAVOURED if Dr > 0 and Dr / sigma_Dr >= 2
- PREFERRED if Dr < 0 and |Dr| / sigma_Dr >= 2
- NOT SEPARATED otherwise (the rotation curves accept both).
The same three words are given for S2 beside, without weight.

## Checks that the test has teeth
- M1: a0 = 2 x footing must read DISFAVOURED. M2: a0 = footing against itself must give Dr = 0 exactly.
- K1: the count of points and galaxies after cuts is printed; the standard cuts are known to keep about 2,700 points in
  about 150 galaxies (from the literature, not re-derived); a count far from that is a parsing error and stops the run.

## Not claimed
Acceptance here says only that rotation curves at fixed mass-to-light cannot tell a 2-4 % change in a0. It does not
derive kappa, does not move a footing, and does not touch the deposited LTP1 prediction (frozen on the footings).
