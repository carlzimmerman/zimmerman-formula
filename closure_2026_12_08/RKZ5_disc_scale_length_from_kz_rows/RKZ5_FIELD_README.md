# RKZ5 field tables (built blind: no K_z at z = 1.1 kpc for any new variant, no chi-squared)

These tables were built against the frozen `RKZ5_CRITERIA.md`: section 2, and controls C1, C2 and C3 of section 4,
plus the halo route test of section 2. kappa = 1/2 FITTED. The footings are never pooled. Nothing is adopted. A halo
is a comparison model only. This builder grades nothing. C4, MUTATE and the words belong to the grader.

## Files

- `rkz5_field.py` builds every table and runs the controls. It writes `rkz5_field.out` and `rkz5_fields/`.
  - Re-run with `nice python3 -I -B rkz5_field.py` from the repo root.
  - It uses one thread and takes about 380 s.
- `rkz5_fields/` holds 112 `.npz` tables (98 MB) and `manifest.json`. The manifest gives each file's sha256, the grid,
  the extent, and each variant's R_d, Mb, A, stellar mass, column and circular speed.
  - `N__<v>.npz`: Newton on the baryons.
  - `L_canonical__<v>.npz` and `L_alt__<v>.npz`: the exact AQUAL field, mu = x/(1+x).
  - `H_M085__<v>.npz`, `H_M101__<v>.npz`, `H_M117__<v>.npz`, `H_M138__<v>.npz`: Newton on the baryons plus LFL1's
    cautun20 contracted halo at each M200.
  - `<v>` = `V_rd160`, `V_rd180`, `V_rd200`, `V_rd220`, `V_rd240`, `V_rd264`, `V_rd290`, `V_rd320`, and the same eight
    with `Li_`. That is 16 variants x 7 tables.
- Format, grid and extent are RKZ3's.
  - The script imports `rkz3_field.py` read-only and uses its `extract`, `at`, `column_R0`, `flux_circ` and
    `corner_density` (the last for the A check only).
  - Grid: PSR1's `Grid(2.0)`, 380 x 332 cells.
  - R runs from 0.05 to 17.55 kpc. |z| runs to 18.43 kpc, mirrored.
  - Keys: `R`, `z`, `g_R`, `g_z` (m/s^2, signed), `meta` (a JSON string).
  - `meta` carries R_d, the bulge and its Mb, A, s1, norm, Sigma0, the stellar mass M, the stellar grid mass, the column
    at R0, a0 and the Picard status.

## Census family

- Shape E is `mwh1_shapes.make_comp("E", Sigma0, Mb, R_d)`: a single exponential disc with Lian's vertical profile.
- Sigma0 = 33.062855103266195, read from `mwh1_inputs.json` (the spec of H3 and H1).
- Bulge V = corner H3's Mb, 1.562104e10. Bulge Li = corner H1's Mb, 6.980807e9.
- Gas: McMillan's (`psr1_field.rho_gas`).
- The amplitude follows MWH1's own rule, recomputed for each variant:
  - M = `disc_mass("E", Sigma0, R_d)` + Mb, as in `mwh1_census.corner`, where M = M_disc + Mb_eff.
  - s1 = M / 5.43e10.
  - norm = Mg_mcm / Mg_shape(R_d, Mb), on CFG514's grid.
  - A = s1 x norm.
  - At V_rd264 this gives A = 1.004611968 and M = 4.701468e10, equal to corner H3 (difference 0).

| variant | A | M stars (Msun) | Vc(R0) N / L_can / L_alt (km/s), information |
|---|---|---|---|
| V_rd160 | 1.004664 | 1.0080e11 | 250.1 / 284.2 / 289.4 |
| V_rd180 | 1.004651 | 7.6955e10 | 218.8 / 254.9 / 260.2 |
| V_rd200 | 1.004638 | 6.3844e10 | 198.7 / 236.0 / 241.3 |
| V_rd220 | 1.004628 | 5.5958e10 | 184.8 / 222.9 / 228.2 |
| V_rd240 | 1.004620 | 5.0912e10 | 174.8 / 213.3 / 218.6 |
| V_rd264 | 1.004612 | 4.7015e10 | 165.9 / 204.8 / 210.0 |
| V_rd290 | 1.004606 | 4.4371e10 | 158.8 / 197.9 / 203.0 |
| V_rd320 | 1.004601 | 4.2543e10 | 152.7 / 191.8 / 196.9 |
| Li_rd160 | 1.004689 | 9.2163e10 | 240.6 / 275.3 / 280.6 |
| Li_rd180 | 1.004682 | 6.8314e10 | 207.8 / 244.7 / 250.1 |
| Li_rd200 | 1.004675 | 5.5203e10 | 186.5 / 224.7 / 230.0 |
| Li_rd220 | 1.004669 | 4.7318e10 | 171.7 / 210.7 / 215.9 |
| Li_rd240 | 1.004664 | 4.2272e10 | 160.8 / 200.3 / 205.5 |
| Li_rd264 | 1.004659 | 3.8374e10 | 151.1 / 190.9 / 196.0 |
| Li_rd290 | 1.004655 | 3.5731e10 | 143.3 / 183.2 / 188.3 |
| Li_rd320 | 1.004652 | 3.3903e10 | 136.5 / 176.4 / 181.4 |

**Not recomputed per R_d:** the Valenti bulge.

- MWH1's own rule gives Valenti's effective bulge as Mb_eff = 2.0e10 - (D - VAL_SUB), where D is the model disc's mass
  in the Valenti region (`mwh1_census.valenti_eff`), and D depends on R_d.
- The criteria and this lane's brief hold Mb at corner H3's value for every R_d, so that was done here.
- A shorter disc would put more disc mass in the Valenti region, and MWH1's rule would then lower bulge V. This was not
  computed: `valenti_region_disc` allocates arrays of about 60 million points.
- Li_rd264 is not corner H1. H1 is shape L, M = 2.686e10.

## Halo route

- `psr1_field.baryon_profile(tab, "B1_s1")` takes M_b(r) = max-accumulate(R Vb^2 / G) on the tab's P2_R grid
  (5 to 27 kpc).
  - Vb^2 = Vc_P2^2 - G M_NFW/R, where Vc_P2 is CFG553's `Pred.vc`, the in-plane circular speed at the first z cell.
  - In effect, this is the baryons' Newtonian in-plane circular speed.
- Density route (`density_baryon_profile`): Vb^2 = R dPhi/dR from the variant's own Newton solve, at the first z cell
  centre, interpolated linearly to P2_R. It then goes through the identical accumulate, interpolation and core
  expression.
- The record's function returns **0 inside 5 kpc**, because `np.interp(..., left=0.0)` acts before the r^3 factor.
  The density route keeps this unchanged. That is why the profile ratio prints nan at r = 1 and 3, and why K_z at
  R = 4.5 (r = 4.63) agrees exactly.
- **Test on H3, s = 1** (V_rd264), K_z(R, 1.1) against RKZ3's stored `H_M*__H3_s0`, at R = 4.5, 5, 6, 7, 8, 8.122 and 9:
  - The largest |difference| is 0.006 % over 4 M200 x 7 R (line 0.5 %).
  - M_b(r) differs from the tab route by -0.06 % to -0.20 % at r = 5 to 27.
  - The test passed, so H tables were built for all sixteen variants. Each uses its own density-route profile.
- **First-run bug (stated, not tuned):**
  - The first run used -dPhi/dR, which has the wrong sign. The profile was clipped to zero, the test read 13.7 % and
    no halo was built.
  - The sign was corrected and the whole build re-run. No tolerance or route was changed.

## Controls (`rkz5_field.out`): 53 / 53 PASS

- **A check.** V_rd264's A and M equal corner H3's, with a difference of 0.
- **C1.** V_rd264 against RKZ3's stored `N`, `L_canonical` and `L_alt` `__H3_s0`, in g_z at R0, z = 0.2, 0.5, 1.0
  and 1.1: the relative difference is 0 (bit-identical) everywhere.
- **C2.** The stellar column at R0 over all z is 33.2150 to 33.2179 on all sixteen variants, +0.460 % to +0.469 %
  against 33.0629. The offset is A - 1 (MWH1's grid-mass rescaling). The bulge adds nothing measurable at R0.
- **C3.** `flux_circ` (psr1_grade's K0(f): 5 boxes, 3 loops) on all 32 L tables. The worst |deviation| is 0.019 %.
- **Halo route test.** 0.006 %, as above.

## Solver

- AQUAL Picard converged in 13 to 15 iterations, with a last change of 3.3e-10 to 9.9e-10 (tolerance 1e-9).
- Mean time per solve, single thread under nice: Newton 0.7 s, AQUAL canonical 10.1 s, AQUAL alt 10.5 s.

## Information beside the tables

A short disc at a fixed column is heavy:

- R_d = 1.6 gives a stellar mass of 1.0e11 (V) and an in-plane Newton Vc(R0) of 250 km/s, rising to 284 / 289 km/s
  under the exact field.
- This is printed as information only (criteria section 7). No word.
