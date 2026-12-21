# Correction to MWD1 (2026-12-21, lane GDL1)
MWD1 assumes h_nu = 3 kpc at all radii (criteria section 4; bracket 2.5 to 3.5). GDL1 (`closure_2026_12_21/GDL1_giant_density_length/RESULT.md`) measures about 3.0 kpc at 9-12 kpc but about **1.5 kpc at 12-18 kpc**, outside
that bracket. MWD1's curve is therefore about 7 to 11 km/s too low from 12 to 18 kpc
(about 6 on GDL1's motions-only estimate, h about 1.9 kpc).
- The as-computed LEVEL on **canonical** is not robust: with the measured value, to 18 kpc, LFL1 reads PREDICTED HALO PREFERRED (Delta -15.1) with MWD1's errors, LEVEL (-8.3) once the error of h_nu is added. **Alt** stays LEVEL.
- The lane word, NO VERDICT (DISTANCE SCALE), does not change. ODS1's stage 2 uses the same assumption and inherits this.
- Do not quote this curve as agreement with form B canonical beyond 12 kpc. No existing file of this lane was edited. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
