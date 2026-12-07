# PSR1 field tables and evaluation script (blind: no pulsar measurement was read)

Built against the frozen `PSR1_CRITERIA.md` (not edited). kappa = 1/2 FITTED. Footings never pooled. Adopts nothing.
A halo is a comparison model only.

## Files

- `psr1_field.py`: builds every table and runs the K0 controls; writes `psr1_field.out` and `psr1_fields/`.
  Re-run with `nice python3 -I psr1_field.py` (one thread, about 95 s).
- `psr1_fields/<model>[_<footing>]__<census>.npz`: 40 tables, each holding `R` (kpc), `z` (kpc, -5.6 to 5.6), `g_R`, `g_z`
  (m/s^2, signed: `g_R` < 0 is toward the Galactic centre, `g_z` < 0 is toward the plane for z > 0) and `meta` (JSON).
  The grid covers R 0.5 to 17.5 kpc. `manifest.json` lists each file's sha256.
- `psr1_eval.py`: `python3 -I psr1_eval.py <repo root> <csv name,l_deg,b_deg,d_kpc> <out csv> [--mutate-los]`.
  - It writes one row per pulsar and table: `dalos = [g(pulsar) - g(Sun)] . n`, with n the unit vector from the Sun to
    the pulsar (positive means the pulsar accelerates away from the Sun). Beside it are the vertical part
    `(g_z(P) - g_z(Sun)) n_z` and the in-plane part; the two add up to `dalos`.
  - A pulsar outside R 1 to 16 kpc or |z| <= 5 kpc gets `NOT COVERED`.
  - `--mutate-los` reverses n and writes to `<out>_MUTATE.csv`.

## Solver

The solver is new: no record solver solves AQUAL with the law's mu. CFG514 / CFG516 / CFG553 / CFG574 are QUMOND with
the exponential nu.

- **Method.** Axisymmetric finite volume, cell-centred, with a 5-point stencil in (R, z >= 0) and symmetry at R = 0 and
  z = 0.
- **AQUAL.** It solves `div[mu(|grad Phi|/a0) grad Phi] = 4 pi G rho` with `mu = x/(1+x)`.
  - mu is set on cell faces from the full gradient: the normal difference, plus the transverse component averaged from
    the neighbouring cells.
  - Iteration is Picard with relaxation 2/3, a sparse LU at each step, and a start from the algebraic law applied to the
    Newtonian gradient.
  - It stops when the largest relative change of |g| (R < 30, z < 10 kpc) falls below 1e-9, after 15 to 16 iterations.
- **Boundary.** Dirichlet at about 3000 kpc in R and z, using the monopole of the total mass:
  - Newton: -GM/r;
  - AQUAL: the integral of the algebraic law's g, which is the deep-regime sqrt(G M a0) ln r.
- **Grid ladder** f = 1, 1.5, 2. The production grid is f = 2: 380 x 332 cells.
  - R: uniform dR = 0.1 kpc to 20 kpc, then grows by x1.04 per cell.
  - z: first cell 0.005 kpc, then grows by x1.03 per cell; dz is 0.008 / 0.034 / 0.154 kpc at z = 0.1 / 1 / 5.
- **Densities** are integrated over each cell with 3 x 3 Gauss points.

## Census rows

All rows come from MWC1 `run/mwc1_inputs.json`. Halo-free rows are those in its `rows` list with `halo_free` true: 16 rows.
The Q_ point twins and C_MUTATE are not in that list.

| label | tag | total M* |
|---|---|---|
| low | R_Lian_F_Lia | 1.9029e10 |
| middle (lower) | R_Lian_F_Val | 3.2299e10 |
| middle (upper) | R_APO_L_Lia | 3.2849e10 |
| high | R_APO_L_Val | 4.4661e10 |
| information | mcm (McMillan 2017) | 5.43e10 |

- With 16 rows the median falls exactly halfway between rows 8 and 9, so both are taken.
- The high row and the upper middle row use the APOGEE normalisation, which MWC1 calls disputed. They are kept because the
  criteria say "halo-free".
- Baryons are MWC1's `B1_s1` variant: s x hook(stars) + McMillan HI + H2, with s = M / 5.43e10 and the hook composite
  rescaled to McMillan's mass on CFG514's grid.
  - Densities are imported read-only from `mwc1_common.py` (`density_for`, line 131).
  - The McMillan stars and gas formulas are copied from CFG514 `cfg514_directional.py` lines 61-88.
  - The reconstruction reproduces the `Mb_grid` stored in MWC1's tab to 2e-16.
- R0 = 8.122 kpc (CFG514 line 55).
- **z_Sun = 0.** The census models are symmetric about the plane and state no z_Sun. `psr1_eval.py --zsun-kpc` exists
  as information only.

## Model definitions and sources

- **L**: AQUAL as above. a0 = 9.360324825027975e-11 (canonical) and 1.1312035414413022e-10 (alt) m/s^2. Isolated, with no
  external field.
- **H**: LFL1's predicted halo, unchanged. One table per M200 in {0.85, 1.01, 1.17, 1.38}e12: `H_M085`, `H_M101`, `H_M117`,
  `H_M138`.
  - Source: functions `nfw_M`, `c200`, `cautun_dm`, `baryon_profile`, `halo_V` copied from
    `closure_2026_11_28/LFL1_like_for_like_milky_way/lfl1_score.py`, lines 40-75. The inputs are
    `closure_2026_11_25/SBP1_seal_paper/SBP1_lcdm_inputs.json`: Dutton & Maccio c(M), Cautun+20 contraction and
    f_b 0.157.
  - The contraction's baryon profile M_b(r) is LFL1's own: it comes from the census's MWC1 tab file (`tab_<tag>.json`,
    variant B1_s1, P2 radii 5 to 27 kpc), and below 5 kpc it is scaled as (r/5)^3, as LFL1 does.
  - The dark mass M_dm(<r) is added as a round Newtonian field to the axisymmetric Newtonian baryon field N.
  - The copy reproduces the seal note's deposited cautun20 rows exactly (max relative difference 0).
  - DR4LFC1 (`closure_2026_12_02/DR4LFC1_lfl1_inner_reach_correction`) corrects only what LFL1 can read. It does not
    change the halo.
  - **LFL1 does not fix a single M200.** G12 takes the best of the four masses against the rotation curve. Per census
    row, MWC1's `out/<tag>/rows.json` gives the best mass as 0.85e12 (low, middle lower), 1.17e12 (middle upper, mcm) and
    1.38e12 (high), the same on both footings. It is stored in each table's `meta`.
  - All four masses are delivered; the coordinator chooses. The K_z differences between the four masses are under 1 %
    at z = 0.2 kpc.
- **Hfit** (information): the round NFW that the record fitted to the rotation curve for the same census. This is CFG553's
  fit to Ou+24 (`cfg553_predict.py` lines 125-127), stored as `NFW_fit` (variant B1_s1) in MWC1's tab. It is added to N.
- **N** (information): Newton on the baryons alone.

## Departures from the brief

1. **Hfit is not McMillan 2017's own halo.**
   - MWC1 and MWS1 do not encode McMillan's published NFW anywhere I could find. The only rotation-curve-fitted round NFW
     on the record is CFG553's fit to Ou+24, refitted per census, and that is what Hfit uses.
   - Its fitted concentrations are 18 to 57, not McMillan's.
   - It is information only.
2. **H is four tables, not one.** The reason is the mass choice described under H above.
3. **z_Sun = 0** (see Census rows).
4. **MUTATE.** The criteria's parenthetical "(pulsar and Sun swapped)" is not the same as reversing n.
   - Swapping both the positions and n leaves Delta a unchanged.
   - As the brief says, `--mutate-los` reverses n only, which flips the sign of every value.
5. **Uncommitted inputs.** H and Hfit read MWC1's per-census tab files. They are on disk, but MWC1 did not commit them;
   their sha256 values match MWC1's committed `tab_sha256_manifest.txt`, and `run_all.sh` rebuilds them. The `mcm` tab is
   committed.
6. **Size.** The tables are float64, about 28 MB in all.

## Controls (`psr1_field.out`): 80 / 80 pass

| control | result |
|---|---|
| (a) exponential disc, Newtonian K_z at R0 against the Hankel integral (z = 0.1 to 1.5) | max 0.024 % |
| (b) AQUAL on a Plummer sphere against the algebraic law, both footings | max 0.17 % (at R = 1 kpc); |g| at 45 deg 0.008 % |
| (c) ladder f = 1.5 against f = 2, K_z and g_R at R0, z = 0.2 / 0.5 / 1.0, all 40 tables | max 0.047 % |
| (d) V_c(R0), N against MWC1's tab baryons | +0.33 % (low row) to -0.02 % |
| (d) V_c(R0), Hfit against MWC1's tab NFW | within 0.07 % |
| (d) V_c(R0), H against LFL1 `halo_V` on MWC1's tab | within 0.22 % |
| (e) a pulsar placed at the Sun | Delta a = 0 exactly, for every table |

- For L, (d) is not graded: MWC1 stores no AQUAL field with the law's mu. Its PD (QUMOND, exponential nu) is printed
  beside; L lies 1.0 to 1.4 % above it.

## Size of the separation (production grid, R0)

- K_z of L exceeds H by about 35 to 98 % at z = 0.2 kpc, by 19 to 66 % at 1.0 kpc and by 12 to 53 % at 1.5 kpc (all
  rows, both footings, all four masses). g_R(R0, 0) of L is 14 to 30 % below
  H. The full table is in `psr1_field.out`.
- This is larger than the criteria's stated expectation (10 to 20 %), for two reasons:
  - on the halo-free censuses, neither model is matched to the measured V_c(R0);
  - H's halo adds little near the plane, while L's phantom disc boosts K_z by about nu ~ 1.5.
