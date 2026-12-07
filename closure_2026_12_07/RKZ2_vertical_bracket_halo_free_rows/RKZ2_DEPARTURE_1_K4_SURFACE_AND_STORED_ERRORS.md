# RKZ2 departure D1 (method; committed alone, before any code of the lane has run and before any number)

Written 2026-12-07 after reading how the inputs are stored (structure only: key names and code, no measured value).

1. **K4's surface.** The criteria check the enclosed baryon mass against the Gauss flux of the N table through spheres
   of 2, 4 and 5.5 kpc. PSR1's tables start at R = 0.5 kpc, so a sphere's polar cap is not covered. K4 is instead run
   on two annular cylinders, R 1 to 6 kpc and R 6 to 12 kpc, each with |z| <= 3 kpc: the outward flux of the N table
   through the inner wall, the outer wall and both caps, divided by 4 pi G, against the census density integrated over
   the same volume. Line unchanged: within 2 %, all five rows. This checks the same thing (the density used for
   M_b(<r) is the density the N table was solved from, in the same units).
2. **The measurement's total error.** `kzd1_dr4.json` already stores, for each scalar, the pair [value, total error],
   the total being KZD1's bootstrap variance plus its rank-1 systematic terms (its criteria section 4 and its own
   departures). That stored total is used as sigma_m as it stands; it is not rebuilt. Stage 1 reads only the error,
   not the value. For the ratio K(2.0)/K(1.1) the error is the one KZD1's headline block stores.
3. **Heights in the pulsar block.** Unchanged from the criteria.

Nothing else changes. kappa = 1/2 FITTED. Adopts nothing.
