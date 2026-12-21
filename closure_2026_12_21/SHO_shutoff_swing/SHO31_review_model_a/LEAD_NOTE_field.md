# Lead note (2026-12-21): the registered G2 band belongs to one field, 1.778e-10 m/s^2

SHO31 compares model A with G2's band at three Galactic fields and concludes that it fails "in the Sun's measured field (2.32e-10)". That comparison holds the band fixed.
The band was itself computed at one field (`prep_2026/gaia_dr4_prep/aqual_efe_full_solve_2026.py`, lines 45 to 46: g_ext/a0 = 1.8996 canonical, 1.5764 alt):

| footing | y_extN of the band | actual field with the band's own kernel |
|---|---|---|
| canonical | 1.28903 | 1.778e-10 |
| alt | 0.99240 | 1.780e-10 |

So the band, and the field gate G1 names, are one and the same: 1.778e-10. The 1.90e-10 of the committed pair estimator is the odd one out.

**What this changes in the reading**
- **Consistent with the gates as written (1.778e-10 everywhere):** canonical is in the band on the record's two settings (1.1737, 1.1794) and just above it with all 84 populations (1.1826 +- 0.002, edge 1.1814).
  Alt, with SHO25's length, is above the band on the 4-population setting (1.2331, edge 1.2267) and inside on the others (1.2102, 1.2141). A length of 7.53 to 7.87 kAU would repair alt.
- **At the measured field** (2.32 +- 0.16, or about 2.2 from the Galaxy's rotation, estimated separately by the lead) the band would have to be computed again. A stronger field lowers the law's own boost too, so the band
  would move down with it. "Fails at 2.32" is true against the registered band only; whether model A would sit in a band computed at 2.32 is not known.
- **For the record in general:** G1's text, the G2 band and the pair estimator use fields that differ by 7 per cent, and all lie below the measured one. This touches every theory that is graded
  on G2 by its own prediction. It does not touch form B's words: form B predicts Newtonian binaries and fails G2 at any field. No gate text is changed here.
