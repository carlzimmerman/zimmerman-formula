# FMX1 departures

Criteria: FROZEN_CRITERIA.md (local f99538c93b, origin 0d215a3f19; committed alone before any FMX1 code or number).

- **D1 (with the code, before any mock or control number):**
  (a) *Mock truth.* RHC1's `mock.py` plants the law with the gravity of an UNTRUNCATED exponential gas disc of mass
  1.33 M_HI, but samples every cloud (all of the flux, M_HI) inside the truncation radius R_t = 4 R_g. The mock's gas
  surface density is then 1 / f higher than the planted law assumes (f = 1 - (1 + x) e^-x = 0.91 at x = 4; 0.80 at
  FMX1's x = 3), so a correct fit of such a mock reads Delta < 0 for a gas-dominated disc: part of RHC1's -0.11 law-mock
  bias may be the generator, not the fit. `mock5.py` keeps RHC1's generator unchanged except that the planted g_N is the
  truncated disc's own (`fm.disc_gN` on the truncated profile normalised to 1.33 M_HI), and adds the K1V offset.
  (b) *Mock size.* "Half major extent of the 3-sigma mask" is read as r98 = the 98th percentile of |major-axis offset|
  over the mask footprint (kinematic PA), deconvolved by the beam's half width: R_HI = sqrt(r98^2 - (bmaj/2)^2).
  (c) *Grid fits.* At each grid i the 3-D fit is started twice (warm start from the neighbouring grid i with V scaled by
  the sin i ratio, and a cold start from the line width) and the lower chi2 kept, to avoid local minima in PA.
  (d) The record's AGC 114905 C+D cube is fitted after the freeze beside the 11 Gault cubes as information (K0 is
  information by section 4); the Gault cube of AGC 114905 counts in the word.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing.
