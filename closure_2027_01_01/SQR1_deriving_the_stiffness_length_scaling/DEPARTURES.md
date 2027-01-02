# SQR1 departures

**D1 (operational, written before any number of this lane was computed).** Details the frozen page left open, fixed in
`sqr1.py` before its first run:
- (a1) "the first radius going out where the mean |g| falls to a0/10" skips the body's centre, where |g| also goes to
  zero: radii beyond 1 kpc in the Milky Way, beyond 0.5 R in the spherical bodies, beyond 0.5 R_h in the satellites.
  A satellite where the total field never falls to a0/10 beyond 0.5 R_h takes the host's v_Q^2 (the host reading).
- (b1) satellites: the satellite's own depth at its centre is taken with the external-field pull g_lo (finite, with its
  Newtonian tail nu_e G M/r beyond the grid), since the isolated law's depth has no finite value.
- (b3) satellites: the least curvature at r = R_h is taken from the angle-mean field, kappa = (g_s/R_h + g_ext/d)/g_tot,
  g_tot = sqrt(g_ext^2 + g_s^2) (the self and host tangential Hessians added; the host's curvature 1/d).
- Route constants: q is computed as l_route / r_M (not l/(eps_M r_M)); the one constant C absorbs eps_M, so no PASS or
  FAIL changes. In the satellites each route's length is multiplied by eps_M / C, so that it meets eps_M r_M on the median
  of the test set.
- Hessian in the Milky Way by centred differences of ODF1's Field: steps 0.25 kpc in R, 0.05 kpc in z.

**D2 (operational, after the first run stopped with an error and before any route number was printed).** The Milky Way's
finite differences ask ODF1's Field for points beyond its last latitude centre (near the pole, in the "outer" region, and
above the plane by the 0.05 kpc step). Such points are moved onto the last latitude centre at the same radius. The
known answers K2 to K5 had been printed (all PASS); no number of any route had been.

**D3 (program error, found AFTER the first full run's numbers were seen).** Route (b2) computes the raw length
|g|^2/(4 pi G a0 rho_c) (eps_M left to the route constant, D1) but capped it at 10 kpc, while the frozen page (and STF1B)
cap eps_M times it at 10 kpc. In the Milky Way the raw length is about 20 kpc near the Sun, so every Milky Way cell sat at
the cap and (b2) looked flat there (q/C = 0.97 to 1.03 on every cell). Fixed: the raw length is capped at 10 kpc / eps_M.
The first run's outputs are kept as `sqr1_<foot>_before_D3.out`. The first run's (b2) word was FAILS on each footing
from the spherical small bodies alone (medians inside 0.24 to 0.35 of C), which the fix does not touch; the fix cannot
turn a word to PASS and is reported beside the corrected numbers. No other route is touched.

**D4 (operational).** A third process (sabotage S1) was started by mistake beside the two footings, against the page's
"two processes at most"; it was stopped by its own pid within a minute, before it printed a number, and rerun later.

**D5 (reading the words, after the numbers).** The frozen words leave a gap: route (a2) PASSES the 20 per cent line (by
construction) and needs no body label, but it fails the satellite clause of DERIVED WITH ONE ADDITION (its satellite
reading hangs on the frame: 7 own / 24 host in the host's static frame, 31 own freely falling), and ONLY BY HAND's letter
("no route passes, or only label routes pass") does not cover it either. No word is invented to fill the gap: RESULT.md
says that no word of the page fits by the letter and states what is true. This is a reading, not a changed line.
