# ORI1 departures from FROZEN_CRITERIA.md

All four below were written into `ori1.py` before its first run (code commit before any number).

- D1 (before any number): T1's model CDF includes each object's W50 measurement error, relative and Gaussian: Leisman's
  e_W50 / W50 for HUDs and FRIDA, 5 % for S14 (our W50 has no stored error), SPARC's eV / V (floor 3 %) for S175. The
  criteria name the noise only for K1. Without it, the PIT of a noisy catalogue would not be uniform.
- D2 (before any number): K0b reads HIW1's central HUD median from its own `hiw1_table.csv` and does not re-run HIW1
  (about 25 min). The criteria allow this ("or state why not and use its tables only").
- D3 (before any number): the exponential-gas bracket takes the root of Sigma(R_HI) = 1 Msun/pc^2 with h < R_HI / 2
  (R_HI several scale lengths). If no root exists, h = R_HI / 2.
- D4 (before any number): the T2 SPARC recipe puts all the stars in one exponential disc (M_star = 0.5 L36, Rdisk).
  The criteria's "+0.7 bulge" needs a separate bulge luminosity, and the mrt table does not give one. Like for like,
  the HUD recipe has no bulge either.
- D5 (after the first run's K1 FAIL, +0.149): a bug in the K1 plant. The planted catalogue drew a new tilt and a new q
  but kept the real galaxy's central surface brightness. The selection model then rebuilt mu0_face from the new q and
  the old mu0, so the plant was inconsistent with itself. Fix: the planted mu0 follows the planted tilt (same face-on
  value). Only the control changed; no real-data code or setting was touched. The first run had already written T1
  lines to a scratch log, which was set aside unread and was not used.
