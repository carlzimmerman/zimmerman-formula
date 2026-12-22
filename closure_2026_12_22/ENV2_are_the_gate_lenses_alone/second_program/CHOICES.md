# ENV2 second program (blind): choices, written before any company of a real lens was counted or any real split read

- **Real redshifts:** DESI's own list first, then the group catalogue with Z_ASSIGNED_FLAG 0 (DESI) or -1 (SDSS). Position match within 1 arcsec, one object per KiDS galaxy. Lenses with a real redshift 0.05 to 0.5.
- **Star masses:** the scale of list V8 (+0.056 dex), moved to the real redshift by the luminosity distance, for lens and neighbour alike. The four bins stay the gate's (mass as listed). The DESI catalogue's own masses are not used for real neighbours, so its two scales do not enter; for the simulation each flag was put on the KiDS scale apart.
- **3 Mpc** is physical at the lens; 500 km/s is c dz/(1+z).
- **Lens signal:** own pair program; weights w k^2; calibrated n(z) mixed over the sources behind Z_B > z + 0.2; no shear calibration factor (it drops out of R). 30 random points per lens, in the lens's patch and at its redshift, taken off with the lens's weight.
- **Same mass and redshift:** 20 cells per mass bin (redshift fifths, mass quarters inside); NONE SEEN is weighted to ALL.
- **R:** ring-by-ring ratios joined with inverse-variance weights, the size of the signal in that weight taken from a smooth curve through the own stack of the whole list V8: R = sum T N/s^2 / sum T A/s^2. Rings belong to a range by their centre (rings 3 to 8, 9 to 12, 13 to 15 of the gate).
- **Errors:** 50 patches, 300 redraws, standard deviation. If the signal of ALL is not 3 errors from zero, the ratio has no meaning and the word is CANNOT TELL; the difference NONE - ALL in units of the V8 stack is printed beside it and sets no word.
- **Control 4** adds the simulation's extra pull of lenses with company to lenses drawn by lot at the simulated share. The two outer ranges vote.
- **The simulation** draws its photometric errors and its chance of a DESI redshift from the sky, the latter by brightness only, not by crowding.

## Seen before the split (all from controls)
- Control 2 fails in the middle range: random points +0.148 +- 0.053 Msun/pc^2 at 0.4 to 1.1 Mpc (2.8 errors; lens signal 2.65). They are taken off; a row leaves them in.
- **The lenses with a DESI redshift are not a fair sample of the gate's list.** Beyond 1.1 Mpc they carry 0.20 +- 0.10 of the whole list's level and those without a redshift 2.34 +- 0.16 (same field, same photometric distances). DESI skips crowded spots. So ALL has hardly any signal beyond 1.1 Mpc and R there cannot be measured. Lenses weighted by 1/(chance of a redshift) go in as a row for information.
- The simulation expects company SEEN round about 80 per cent of the lenses and only about 1.5 per cent truly alone.
