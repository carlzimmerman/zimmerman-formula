# RKZ3 field tables (built blind: no K_z at z = 1.1 kpc at R0 was computed for any new variant)

Built against the frozen `RKZ3_CRITERIA.md`, sections 2 and 4. kappa = 1/2 FITTED. Footings never pooled. Adopts nothing.
A halo is a comparison model only.

## Files

- `rkz3_field.py` builds every table and runs controls C1, C2 and C3. It writes `rkz3_field.out` and `rkz3_fields/`.
  Re-run with `nice python3 -I -B rkz3_field.py`. It uses one thread and takes about 155 s.
- `rkz3_fields/` holds 66 `.npz` tables (57 MB) and `manifest.json`, which gives each file's sha256, the grid and the extent.
  - `N__<v>.npz`: Newton on the baryons.
  - `L_canonical__<v>.npz` and `L_alt__<v>.npz`: the exact AQUAL field, mu = x/(1+x), with a0 from `psr1_field.A0_SI`.
  - `H_M085__<v>.npz`, `H_M101__<v>.npz`, `H_M117__<v>.npz`, `H_M138__<v>.npz`: Newton on the baryons plus LFL1's
    contracted halo (cautun20) at each M200.
  - `<v>` is one of `H1_sm`, `H1_s0`, `H1_sp`, `H2_*`, `H3_*`: 9 variants x 7 tables.
  - `N__mcm`, `L_canonical__mcm`, `L_alt__mcm`: PSR1's McMillan row (`psr1_field.census_density("mcm")`) at the same
    extent, for C4.
- Format: as PSR1's tables.
  - `R` and `z` in kpc. `g_R` and `g_z` in m/s^2, signed (negative = toward the centre, or toward the plane for z > 0).
  - `meta` is a JSON string carrying the corner, s, the disc Sigma0 x s, the bulge Mb, the amplitude A, the MWH1 tab
    sha256, the Picard status and a0.
  - `RegularGridInterpolator((R, z), g_R)` works on them directly.

## Extent

- R runs from the innermost cell centre, **0.050 kpc**, to 17.550 kpc: 176 cells, dR = 0.1.
- z runs from -18.43 to +18.43 kpc: 160 centres per side, mirrored.
- Extraction is the script's own `extract()`, written next to `psr1_field.out_arrays`.
  - It keeps the same cell-centre values.
  - It also keeps the first centre at or beyond each limit (17.5 kpc and 18 kpc), so that the limits fall inside the
    interpolation range. `out_arrays` keeps only centres at or below its limits.

## Solver and grid

- PSR1's `psr1_field.py` is imported read-only through importlib, and `main()` is not run. The script uses its
  `Grid(2.0)` (the production grid), `cell_mass`, `solve`, `rho_gas`, `rho_stars_mcm`, `cfg_grid_mass`, `baryon_profile`,
  `cautun_dm`, `c200` and `add_sph`.
- Grid: 380 x 332 cells.
  - R: dR = 0.1 kpc to 20 kpc, then x1.04 per cell.
  - z: first cell 0.005 kpc, then x1.03 per cell.
  - The box reaches about 3045 kpc, with the monopole Dirichlet boundary.
- AQUAL: Picard with relaxation 2/3. Tolerance 1e-9 on the largest relative change of |g| (R < 30, z < 10). Every solve
  converged in 14 to 15 iterations, with a last change of 3.5e-10 to 8.5e-10.
- Timing per solve, single thread under nice, with the machine heavily loaded: Newton 0.5 s, AQUAL canonical 6.6 s,
  AQUAL alt 6.0 s. The whole build took 155 s.
- No grid ladder was rerun. PSR1's K0(c) ladder on the same solver and grid is the convergence reference.

## How the corner densities were reconstructed

MWH1's corners are `mwh1_inputs.json` `census` H1, H2 and H3. Each has `spec` = {kind comp, disc L/L/E,
Sigma0 33.0628551, Mb}. MWH1 builds the density this way:

- `mwh1_run.py` lines 22-31 install MWC1's hook on its own census table.
- The hook replaces CFG553's baryon line (`mwc1_common.py` lines 166-168) with `s1 * hook(stars) + gas`.
- `hook` (`mwc1_common.py` lines 149-160) returns `norm * f`, where:
  - `f = make_comp(disc, Sigma0, Mb)` (`mwc1_common.py` line 111, extended for shape E by `mwh1_shapes.py` lines 18-22);
  - `norm = Mg_mcm / Mg_shape` on CFG514's grid.
- s1 = M / 5.43e10, which is the tab's `s_list[2]`.
- `mwh1_grade.py` line 97 states the same formula: `s1 * MGM / mg(f)`.

In this script (`corner_density`):

- stars = A x make_comp(disc, s x Sigma0, Mb), with A = s1 x norm held fixed at the corner's s = 1 value.
  - The disc is therefore scaled by s, while the bulge mass, the gas and the amplitude are unchanged.
  - A = 1.004588 (H1), 1.004527 (H2), 1.004612 (H3).
- gas = McMillan 2017 HI + H2 (`psr1_field.rho_gas`).
- `mwh1_shapes.py` is imported read-only. It extends the same `mwc1_common` module object in memory, which the script
  asserts.
- s = 1 - 2.10/33.06 = 0.936479, 1, 1 + 2.10/33.06 = 1.063521.
- Halo: as PSR1, `cautun_dm(M200, c200(M200), baryon_profile(tab_<corner>.json, "B1_s1"), r)`, from the corner's s = 1
  tab for all three s values (the approximation stated in the criteria).

All three corners are defined at R0 = 8.122: each tab has `settings.R0_kpc` 8.122.

## Controls (`rkz3_field.out`): 40 / 40 PASS

- **C1.** R_APO_L_Lia was re-solved (N and L_canonical). Against the committed `psr1_fields` tables at R0, z = 0.2, 0.5
  and 1.0, every relative difference in g_R and g_z is 0 (bit-identical).
- **mcm consistency.** The same holds for N, L_canonical and L_alt: 0 at the same points.
- **C2, grid masses.**
  - The stars + gas grid mass reproduces MWH1's tab B1_s1 `Mb_grid` to 4e-16 (H1) and 0 (H2, H3).
  - The hook norm reproduces MWH1's logged norm exactly.
- **C2, stellar grid mass against the stored `M`: NOT within 1e-6.** It is +3.981e-3 for every corner.
  - This follows from MWH1's own construction, not from a reconstruction error.
  - The hook rescales the composite to McMillan's GRID stellar mass, Mg_mcm = 5.451618e10, not to 5.43e10.
  - The stellar grid mass is therefore s1 x Mg_mcm = M x 1.003981, which the script matches to 2e-16.
  - The script prints this check as PASS on the record's own definition (s1 x Mg_mcm), with the offset against `M`
    stated beside it. Nothing was tuned.
- **C2, stellar column.** The column at R0 over all z (stars including the bulge) is 33.0628551 x s x (1 + 4.59e-3 /
  4.53e-3 / 4.61e-3) for H1 / H2 / H3, within 1 % for all nine variants.
  - H1: 31.105 / 33.215 / 35.324.
  - H2: 31.103 / 33.213 / 35.322.
  - H3: 31.105 / 33.215 / 35.325.
  - The offset is A - 1, the same grid-mass rescaling. The bulge adds nothing measurable at R0.
- **C3.** psr1_grade.k0f's K0(f) was applied (same 5 boxes, 3 loops and formulas, copied into `flux_circ`) to all 20 L
  tables (9 variants and mcm, both footings).
  - Worst flux deviation: 0.005 %.
  - Worst circulation: 0.023 %.
