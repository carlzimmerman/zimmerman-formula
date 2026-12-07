# RKZ3 departure D1 (method; committed alone, before any field table of the lane has been read and before any number)

Written 2026-12-07 while the field tables are being built by a separate agent. No table has been opened.

1. **Enclosed baryon mass.** RKZ2 integrated the census density over spheres. Here the tables reach |z| = 18 kpc and
   the innermost cell, so M_b(<r) is taken as CFG516 defines it for the sealed readings: the Gauss flux of the Newton
   table through the sphere of radius r, divided by 4 pi G (CFG516 `flux_mass`, "3-D spherical enclosed baryon mass").
   Points nearer the axis than the table's innermost radius are evaluated at that innermost radius.
2. **C4 for RM-phi cannot be run like for like.** The sealed RM-phi is the flux mass of CFG553's PD field, built with
   its `nu_mono` kernel. This lane's RM-phi is the flux mass of the exact field with the record's law, and no exact
   solve exists for the other kernel. So C4 compares the two as they are, on McMillan baryons (row `mcm`, rebuilt at
   the larger extent): line unchanged, K(1.1) within 3 %. If it fails, RM-phi is declared NOT BUILT and the bracket is
   RM-v with the exact field, as the criteria already allow. C4 for RM-v is unchanged (CFG553's kernel, 3 %).
3. **MUTATE.** Unchanged: heights 0.11 kpc; C4 (RM-v) must fail.

Nothing else changes. kappa = 1/2 FITTED. Adopts nothing.
