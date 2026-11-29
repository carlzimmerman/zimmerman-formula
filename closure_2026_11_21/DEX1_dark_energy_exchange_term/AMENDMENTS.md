# DEX1 AMENDMENTS (criteria sha256 5f73ad81a72b998bec91744d63d2f2fa65838534ebe6a5b808155be6123dab88; criteria not edited)

All amendments are POST HOC (made after the first numbers were printed). None changes a check, a threshold or a word.

- A1 (POST HOC, code bug in a reported-only line): the redshift at which each DESI chain mean's CPL w(z) crosses -1
  was first computed with a wrong formula. Fixed to w0 + wa (1 - a) = -1. Reported only, not graded.
- A2 (POST HOC, implementation detail): K-STATIC for form (ii-b) is evaluated per ACT2 cell as the force on the held
  field at R_k divided by its weight N g, at the smallest allowed 1 + w for that cell (1 + w_min at R_k). The criteria
  name the check and the 1e-3 threshold but did not say at which 1 + w; the smallest allowed value is the worst case.
- A3 (POST HOC, disclosure): the hand estimate in the criteria's section 0 put the local dark-energy change near a
  galaxy at ~1e-13; the computed upper value is 4e-11 (the hand estimate used r = 100 kpc and a 5 Gyr switch; the code
  uses each cell's R_k and t_sw = 0.1 Gyr). No check uses this number.
- A4 (POST HOC, reading): for (ii-b) the clock-side dEc = a^3 q in `dex1_derive.py` is the definition of the injection
  (ACT2's E2 work rate), not a derived result. The derived content is that the dark-energy equation
  phidd + 3 H phid + V' = -q / phid makes the total conserved (residual 0) and that the sign flip does not (MU1).
