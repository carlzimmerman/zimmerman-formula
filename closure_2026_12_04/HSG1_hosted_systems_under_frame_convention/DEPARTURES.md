# HSG1 departures (append-only)

Criteria `FROZEN_CRITERIA.md` (a686801027).

- **D1 (2026-12-04, a second own-R_3 test added after the first run).** The frozen test compares JDB1's R_3 with RB2's
  primary Jacobi radius, which is computed in the law (the dwarf carrying its own law halo). After the first run showed
  that most classical dwarfs and many ultra-faint and M31 dwarfs then "have an R_3 of their own", I added, beside it and at
  equal weight, the baryons-only Jacobi radius that KFR2's S3 used (kfr2_check.py:313; host V_h 200 / 230 km/s, NGC 1052
  and NGC 1035 at the law's flat speed of their baryons). Printed as test A (frozen) and test B (added). No word of test A
  was changed. The two tests are the two self-consistent states of the same body (with its halo it has its own R_3 and
  keeps the halo; without it, it has none and moves): RESULT.md says so.
- **D2 (2026-12-04, Mach near or below 1 at mu_K = 0).** The frozen section 5 does not use the Mach number. At the bracket's
  low end (50 km/s) and mu_K = 0 a few moving bodies are transonic: canonical Sagittarius 1.06, Andromeda XIX 1.27; alt
  Sagittarius 0.92, Andromeda XIX 1.06, Andromeda XXIII 2.56, Andromeda I 2.79; DF2 1.11 / 0.96; DF4 about NGC 1035 0.61 /
  0.53. There the linear moving response keeps part of the boost (MVS1: 2 / Mach^2 above 1, the hedgehog x 2/(1 + sqrt(1 -
  Mach^2)) below). At P9, the adopted point, every body here is on the dust branch (Mach infinite) and carries none. Words
  are graded at P9; the mu_K = 0 low-speed cells are listed in RESULT.md and not re-graded.
- **D3 (2026-12-04, DF4's second host).** DF4's projected distance to NGC 1052 (165.3 kpc) lies beyond NGC 1052's R_3
  (113.9 / 113.8). TSD4 (closure_2026_11_19) treats NGC 1035 (projected 21.5 kpc; baryons 0.5 / 1.5 / 3e10) as DF4's host.
  Added as a second host line at the low end 0.5e10 (R_3 41.6 / 41.7 kpc). Row 36's word does not depend on it (IC 1613
  stays LOW with no host).
- **D4 (KA5 line).** KFR2's INFO R_3 values are quoted to three figures; my direct use of JDB1's fit gives the LMC-like case
  35.0 against 35.2 kpc (0.6 %). The frozen line is 1 %; it passes as frozen. Noted only because the fit and KFR2's
  normalisation (through 23 pc at 1 Msun) differ by 0.2 % in R_3 at the Milky Way.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
