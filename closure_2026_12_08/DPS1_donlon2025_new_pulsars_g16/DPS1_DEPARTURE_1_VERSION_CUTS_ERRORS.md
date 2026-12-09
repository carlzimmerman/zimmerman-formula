# DPS1 departure D1 (PRE-RESULT): catalogue version, units row, the paper's 3 kpc fit range, noise term

Committed with the predictions, before the sealed file is opened. Read so far: the paper's abstract, its method,
data and data-availability passages, the catalogue's README and column header, and the open file (names, positions,
distances, errors, which value each row carries). No measured acceleration, period derivative or spin-down.

1. **Version.** The repository holds v1 (arXiv), v2 (updated distances) and v3; the README calls v3 "the final
   version that was used in the published version of the paper". v3/data.csv is graded; v1 and v2 are not.
2. **Units row.** The file's second line holds units, not a pulsar; it is skipped. 53 pulsar rows remain (J0737-3039A
   and B are separate rows sharing one orbital value; both are among the 69 rows' pulsars).
3. **Adopted value.** The catalogue prints no per-row adopted value. The README advises the orbital value "in most
   cases". The criteria's rule applies unchanged: orbital (ALOS_PB) if present, else spin (ALOS_PS).
4. **"Excluded from its own fit" (criteria section 2), read literally.** The paper fits its potentials only to
   pulsars "within 3 kpc of the Sun" (section "The Oort limit and local dark matter density", A, "Fitting Procedure"). The four new pulsars beyond 3 kpc at the catalogue's distances
   (J0218+4232 3.15, J1721-2457 10.0, J2010-1323 3.13, J2229+2643 5.0 kpc) are therefore dropped from the word set and
   graded beside, as the set "all new incl. beyond 3 kpc". This drops one of the two new orbital values (J0218+4232).
5. **Kept by the same rule:** J2322-2650 (planet; the paper keeps it, the planet is in its timing solution); J1012-4235
   (the paper says an orbital solution exists, but the catalogue carries only its spin value: graded as spin).
6. **Information row, no word:** the paper's fits add a random-acceleration noise term of about 1.6 mm/s/yr (section
   "Fitting Procedure"). The PRIMARY grade is repeated with 1.6 mm/s/yr added in quadrature to every error.
7. **Geometry and units.** GL, GB and DIST from the catalogue (README: DIST is "a curated distance list", to be used
   instead of 1/PX). mm/s/yr -> 3.16881e-11 m/s^2. Sign: the paper's eq. 1 (Pdot / P = a_los / c) makes a_los
   positive when the pulsar accelerates away from the Sun, PSR1's convention; no flip.
8. **Exclusion by name and position** matched 25 rows by name and none by position alone; 28 new pulsars; 24 in the
   word set (23 spin, 1 orbital).

Adopts nothing.
