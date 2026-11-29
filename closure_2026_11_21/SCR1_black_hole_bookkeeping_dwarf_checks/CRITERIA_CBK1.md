# CBK1 (scratch, not a record lane): cosmic bookkeeping of "dark energy converts into the galaxy halos"

Written 2026-11-21 before the code exists. Disclosure: by hand I estimated the converted amount at
Omega_conv ~ 0.16-0.29 (today's critical density). No DESI score was computed before this file was hashed.

Hypothesis (owner, 2026-11-21): once galaxies form, dark energy converts into cold dark energy around them until each
halo holds the law's share. Energy is conserved at conversion: what the halo gains, dark energy loses at that moment;
the new cold dark energy then dilutes as a^-3. The switch (black holes, collapse, ...) is not specified; only the
timing shape matters here.

Inputs (record)
- Halo share per galaxy baryon X: 59.5 (ONE1 share, primary), 41.4 (KiDS inner window), 97.8 (KiDS middle) - AMT1.
- Already there before conversion X_del: 5.41 (whole cosmic share, most favourable) and 1.06 (delivered, COL1/FLD1).
- DESI DR2 w0-wa chains on disk (desi-bao-all + Planck + ACT lensing + SN: pantheonplus, union3, desy5sn).

Inputs (literature, from memory, PROVISIONAL; bracketed wide)
- Baryons in galaxies today Omega_bgal = stars + cold gas incl. helium: 0.003 (low), 0.0045 (mid), 0.006 (high).
- Timing shape: cosmic stellar mass build-up from the Madau & Dickinson 2014 SFRD fit, return fraction 0.27,
  normalised to 1 today. Control shape: a step at z = 1.

Model (flat; Omega_m,early = 0.31 carried by the CMB; H0 drops out of shapes)
- comoving converted density C(a) = (X - X_del) * Omega_bgal * S(a) (S = timing shape, S(1) = 1).
- rho_new(a) = C(a) a^-3; rho_DE(a) = rho_DE,early - Int_0^a a'^-3 dC(a').
- Dark sector beyond CMB matter: rho_eff(a) = rho_DE(a) + rho_new(a); rho_DE,early set so rho_eff(1) = 0.69.
- Map to CPL by least squares of ln rho_eff(a)/rho_eff(1) over z 0-1.5 (a 0.4-1); record the max projection
  residual (dex); flag "POOR PROJECTION" if > 0.01.

Score
- Gaussian Mahalanobis distance in (w0, wa) from each chain's weighted mean and covariance, 2 dof, as sigma.
- Calibration: LCDM (-1, 0) printed beside it (DESI's published 2.8 / 3.8 / 4.2 for Pantheon+ / Union3 / DESY5).

Words, on the primary case (X 59.5, X_del 5.41, Omega_bgal 0.003, Madau shape: the cheapest conversion)
- "EXCLUDED BY DESI" if > 5 sigma on all three SN sets.
- "WORSE THAN LCDM" if every set is above LCDM's own sigma but not all > 5.
- "FITS DESI AS WELL AS OR BETTER THAN LCDM" if every set is at or below LCDM's sigma.
- otherwise "MIXED".
Also printed, not scored: matter today Omega_m,early + Omega_conv, against low-z Omega_m ~ 0.3 (DESI BAO alone,
from memory, provisional).
