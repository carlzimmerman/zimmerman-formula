# JLS1 departures (append-only)

## D0: points the criteria left open, fixed as the code does them

Written with the code, before any candidate number was seen. None of these moves a line or a grader.

1. **(c) range choice.** The disformal word is graded at D_max for each r_s on the (d2) grid. The r_s whose move is
   largest (G1M logA change plus |Delta Z_out|) is reported, so the word errs toward MOVES.
2. **(d1) range choice.** The same rule at |eta - 1| = 1e-4.
3. **e2 cluster normalization.** A is per unit of 5.41 x M_b, where M_b is `baryons_record`'s baryons inside each
   cluster's r_ta, per h. The galaxy normalization is the harness's M_b. Lobe and deficit are applied on top of the
   cut S1 model.
4. **e2 feasibility.**
   - The available density is sampled at 200 points across the deficit shell.
   - Galaxies use the lens histograms of the four bins, with the CENTRAL shifts (+0.095, early type +0.15), as the
     harness stacks them.
   - The mean cold density is 5.41 x 6.2045e9 (1 + z)^3 M_sun / Mpc^3 (`mc_common.RHO_B0`, physical at the bin's z).
5. **(f) grid.** eps in steps of 0.02 on [0, 1] and A in 51 steps on [0, min(A_max, 3)], for every (r_s, e2 shape)
   pair. This is coarser than (d2)'s and (e2)'s own grids, and is stated as such.
6. **Card bookkeeping.**
   - A G10a row that reads NOT GRADED leaves G10 at FAILS: it already fails through G10c.
   - A Pal 4 shift marks G6 as NOT GRADED.
   - (d2) and (f) mark G4, G8 and G9 as NOT GRADED: there is no covariant action, as frozen.
7. **The fast grader** is the record's `grade` written as quadratic forms in the amplitudes (the model is linear in
   them). K0 checks it against `NS['grade']` to 1e-9.
8. **Information regrade data.** The auditor's regrade is taken from `K1000 / RAW11_D8_reweighted / <footing> /
   pairweighted` in `raw11_w10_pair_regrade.json`.
