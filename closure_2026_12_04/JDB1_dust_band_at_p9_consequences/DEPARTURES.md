# JDB1 DEPARTURES (append-only)

## D1, 2026-12-04, after the criteria commit, before any script ran or any number was computed

- **What.** Q3 fixes rho~_min (the Galactic phantom's box minimum) as the density in the growth rate, as FBR1 D2 did.
  The inventory found (V3X `FROZEN_CRITERIA.md` lines 79-80) that the same file also states the phantom AT the Sun,
  rho_gal,Sun = 0.0447 / 0.0514 Msun/pc^3 (upper bracket), about 8 times the box minimum (0.0055 / 0.0062).
- **Change.** The e-fold time and the clump mass are also printed at rho_gal,Sun, BESIDE the primary (rho~_min). No
  word depends on which one is used (no measurement's word in section 5 takes the growth rate as input except through
  the clump mass, where a factor 8 is far inside the 1e3 reach margin). Stated before any number.
