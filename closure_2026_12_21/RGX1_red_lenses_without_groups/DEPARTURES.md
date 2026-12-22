# RGX1 departures (criteria 2c57798e7b)

Written before any shear of a subset was read:
- D1. The first crowding count failed its known answer KA3: at unmasked random points Lambda averaged +0.431 +- 0.023 instead of 0. Cause: the 2 to 4 Mpc background ring runs over masked sky (bright stars, tile edges), the ring's area was taken as full, and the
  background came out about 14 per cent low. Fix: the usable area of the 500 kpc circle and of the ring is measured on a 0.01 degree grid (a cell is usable if a KiDS source lies within 30 arcsec of its centre) and both counts are divided by it. The line on Lambda, the
  completeness and the flags are taken from the repaired count only. The rule for the line (80 per cent of X-ray hosts, 35 per cent cap) is unchanged.
- D2. KA3's random points were accepted if they had at least 12 sources within 1 arcmin, but the mean is only about 19, so the test itself preferred dense places (+0.124 +- 0.024 left after D1). Points are now accepted by D1's own rule (a source within 30 arcsec). The
  count for the lenses is not touched by this.
- D3. The planted excess of the twins was sized with weights from a noise-free run and came out larger than the promised A = 2.1 (2.4 to 2.5). It is now sized with the weights of the real sample; both twins are run again. Leftover cross shear in the red sample is A 0.12 +- 0.09.
