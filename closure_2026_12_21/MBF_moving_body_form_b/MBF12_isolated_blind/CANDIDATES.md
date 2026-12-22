# MBF12_isolated_blind (part B, blind lane): CANDIDATES, committed alone before any number

Lane MBF12 of the MBF start and isolated-galaxy addendum, part B, blind. Written on 2026-12-22 before any script of
this lane was run and before any count, push size or exposed radius was computed.

Information only: adopts nothing, moves no gate word; the rows keep their grading. kappa = 1/2, 5.41 and L* are FITTED.
The footings (canonical a0 = 9.3603e-11 m/s^2, alt a0 = 1.1312e-10 m/s^2) are never pooled. The clock's charge is cold
dark energy, a gravitating field component, never a particle. Nothing here says the data favour the framework.
This lane concerns the mu_K = 0 version, where the action delivers the law; it does not evaluate P9.

## What this lane has read (blindness)

- The addendum `../FROZEN_CRITERIA_START_AND_ISOLATED_ADDENDUM.md`: its header and sections B2, B3, B4 and L only.
  Not B1, not part A.
- `covariant_push_2026_10_22/V3_FULL_PICTURE.md` lines 25-60 (the action and its weak-field equations).
- `campaign_fresh_gravity/OWNER_DECISION_2026-11-12_EXTERNAL_FIELD_READING.md` (the Milky Way's external field, Carl's
  decision of 2026-11-12).
- Data and model files only: SPARC (`real_research/data/SPARC_Lelli2016c.mrt`, `SPARC_table.README.md`,
  `SPARC_table.txt`, `sparc_data/*_rotmod.dat`); EFT1's `eft1_data.json` and its `INVENTORY.md` (for column meanings);
  the Chae et al. 2021 Table 3 file named by that inventory (`real_research/reviews/directional_efe_2026/laneB_data/
  chae21_env.csv`, a parsed published table, read as data); the record's Milky Way census inputs
  (`closure_2026_12_07/MWC1_milky_way_census_bracket/run/mwc1_inputs.json`, read for its census masses and gas note
  only); tracer tables `real_research/data/mw_rc_ou2024_table1.tsv`, `mw_rc_eilers2019_table1.tsv`,
  `mw_halo_bird2022_jeans.txt`, `globular_clusters/baumgardt_gc_parameters.tsv`, `dsph/lvd_dwarf_mw.csv`.
- No other file of the MBF folder, no U1, no EFC1 RESULT, no KSD1, no MVS1.

## B-1, analytic plan (derived here from the weak-field equations; sympy where useful)

Equations used (V3_FULL_PICTURE, section 2, weak field):
`4 pi G rho_tau = -[div(J_Y grad Xi) + mu_K^2 Xi]` with `J_Y = mu(x) - 1`, `x = |grad Xi| / a0`, `mu(x) = x/(1+x)`;
`lap phi = 4 pi G (rho_b + rho_tau)`; `D v_tau/Dt = -grad phi + grad Xi`; `D v_b/Dt = -grad phi`; mu_K = 0 here.

Steps:
1. Split every field into a part made by the galaxy (int) and a part made by distant structure (ext). The galaxy's own
   charge is held: `Xi_int = phi_int + C`. The baryons' centre of mass falls at `-grad phi_ext`.
2. Relative push on the charge: `P = (D v_tau/Dt) - (D v_b/Dt)`, written in terms of `grad Xi_ext`.
3. The external field in the law: combine Poisson and the hold equation into
   `div(mu(|grad Xi|/a0) grad Xi) = 4 pi G rho_b + lap(Xi - phi)` and read off which vector adds to `grad phi_int`
   inside mu (the EFE vector `E`), and what the remainder term is.
4. The identity tested: `P == E` as vectors. Cases: (a) a distant source whose charge is held at the galaxy's place,
   `Xi_ext = phi_ext + C'`; (b) a source whose charge is not held there; (c) the deep limit of the hold equation
   (`J_Y -> -1`). For each, the size of the push in terms of the source's Newtonian field and of the actual field.
5. Restoring force: shift the held charge rigidly by `d` against its baryons (no external field), using the hold
   equation's translation covariance, and derive the force per unit charge. Check numerically: (i) the net force on a
   displaced spherical shell that encloses the baryons (shell theorem), (ii) the sign of the local force for radial and
   transverse shifts (tidal tensor of the baryons), (iii) the size of the restoring force against `g_bar(r)`. From this,
   state whether a rigid push of size `g_X` meets a restoring force, and where it cannot be balanced.
6. Word per B3: PUSH-EQUALS-EFE (the identity holds) or PUSH-DIFFERS (with the term that differs).

The drain time `t_f(r) = 2.3 sqrt(2 r / g_X)` is taken as given by B2 (it is checked in B-3 by the open lane, not here).
Control C1 checks only its kinematic core: a body under constant `g_X` covers `r` in `sqrt(2 r / g_X)`.

## B-2, the bound: data, choices and cuts

**SPARC.**
- Mass models: `sparc_data/*_rotmod.dat` (175 galaxies). `V_bar^2 = V_gas |V_gas| + Ups_d V_disk |V_disk| +
  Ups_b V_bul |V_bul|`, `g_bar(r) = V_bar^2 / r`.
- **Upsilon, stated:** Ups_disk = 0.5, Ups_bulge = 0.7 at 3.6 micron (Lelli et al. 2016 / McGaugh et al. 2016, the
  standard SPARC mass-model choice); gas as given in the rotmod files (helium included there). Sensitivity
  (information): stellar Upsilon scaled by +-0.1 dex.
- **External field per galaxy:** Chae et al. 2021 Table 3, `log_eN_maxclu` (primary; it is EFT1's `U` column, checked
  to match exactly as control C4). The INVENTORY states `e_N = g_N,ext / a0` with Chae's a0 = 1.2e-10 m/s^2, so the
  SI Newtonian field is `g_N,ext = 10^U * 1.2e-10`. Per footing `e_N,f = g_N,ext / a0_f`.
- **Readings** (B2):
  - (i) Newtonian-source: `g_X = nu(e_N,f) e_N,f a0_f`, `nu(y) = 1/(1 - exp(-sqrt(y)))`;
  - (ii) actual-field: `g_X = g_N,ext` (the number taken as the actual field, in SI; footing-independent);
  - (iii) baryons-only source: the record's SPARC field is itself a Newtonian field of baryons (the INVENTORY: observed
    plus modelled missing baryons, no halo machinery). So (iii) for SPARC is the Newtonian-source treatment of that
    baryon field and coincides with (i) on maxclu; the noclu variant (observed baryons only, missing baryons spread
    uniformly) is reported beside it as information.
  - Information: `e_N` taken directly in footing units (no 1.2e-10 conversion), and `e_N` moved by +-0.288 dex (the
    INVENTORY's median quoted error).
- Galaxies with no `e_N` on disk (not in Chae's Table 3) are counted as missing. The 82-galaxy EFT1 subset and the
  Q <= 2, Inc >= 30 subset are reported beside as information.
- **Per galaxy:** exposed at a cut `c` (`c = g_X` or `c = 4 g_X`) when `g_bar(R_last) < c`; exposed in time when also
  `t_f(R_last) <= T` with `T = 10 Gyr` (counted) and `T = 3 Gyr` (information), 1 Gyr = 3.15576e16 s.
  The exposed radius `r_t(c)` is the outermost crossing of `g_bar(r) = c` (log-log interpolation between points);
  if no point has `g_bar >= c`, `r_t` is reported as inside the first point. Points beyond the exposed radius: the
  count of points with `r > r_t(c)`, and the count of those with also `t_f(r) <= T`.
- Counts per footing, per reading, per cut (g_X, 4 g_X) and per time (10, 3 Gyr), out of the galaxies with `e_N`.
  Galaxy names listed at the strictest cut (g_X, 3 Gyr).

**Milky Way.**
- **Baryon model:** the record's census control C0 (`mcm`, McMillan 2017 stars, 5.43e10 Msun) with McMillan 2017's
  HI + H2 gas, which the record keeps "unchanged in every census" (its gas note). Components coded from McMillan 2017's
  published parameters: bulge (rho0 98.4 Msun/pc^3, r0 0.075 kpc, rcut 2.1 kpc, alpha 1.8, q 0.5), thin disc
  (896 Msun/pc^2, Rd 2.50 kpc, zd 0.3 kpc), thick disc (183 Msun/pc^2, Rd 3.02 kpc, zd 0.9 kpc), HI (53.1 Msun/pc^2,
  Rd 7 kpc, Rm 4 kpc, zd 0.085 kpc), H2 (2180 Msun/pc^2, Rd 1.5 kpc, Rm 12 kpc, zd 0.045 kpc). Midplane radial
  Newtonian pull by direct summation over each disc surface, softened by its scale height; bulge by its monopole.
  The low end of the record's census bracket (L1, stars 2.64e10 Msun) is run beside by scaling the stellar parts, gas
  unchanged. No hot corona (not part of the census); stated as not run.
- **External field:** (ii) actual field 1.191e-12 m/s^2 (Carl's adopted reading, GRADED); (i) the same number as a
  Newtonian source, `e_N,f = 1.191e-12 / a0_f`, `g_X = nu(e_N,f) e_N,f a0_f` (information); (iii) baryons-only source
  `e_N = 0.0027` read on the canonical footing (`g_N = 0.0027 * 9.3603e-11` in SI, converted per footing) with the
  Newtonian-source treatment (information; 0.0027 on both footings reported beside).
- **Tracer sets:** (1) the DR4-era rotation-curve region (G12): on-disk curves Ou 2024 (last point 27.31 kpc) and
  Eilers 2019; the region is graded at R <= 30 kpc, with 35 kpc as information; (2) outer halo tracers: Bird 2022 K
  giants (last-bin median 73 kpc) and BHB (52 kpc), and the outer globular clusters (Baumgardt R_GC); (3) the
  satellites (LVD `distance_gc`, confirmed galaxies and all entries). A set is exposed when at least one of its
  tracer radii has `g_bar(r) < g_X` and `t_f(r) <= 10 Gyr`; members exposed and their `t_f` are listed. R_3 = 99.5 kpc
  is stated beside.
- **Illustration:** a 4e8 Msun dwarf (point mass and a Plummer sphere with half-mass radius 1 kpc) at the same three
  Milky Way readings of `g_X`; as information, the same dwarf as a Milky Way satellite at 50, 100 and 250 kpc with
  `g_X` the Milky Way's own pull there on the law (census baryons, no external field).

## Words (from B3, per footing and per reading)

- Analytic step: PUSH-EQUALS-EFE or PUSH-DIFFERS (with the term).
- Lane word: ISOLATED-EXPOSED (n) when PUSH-EQUALS-EFE and at least one SPARC galaxy or Milky Way tracer set is exposed
  in time at its last measured radius (n out of the galaxies with e_N; with the 3 Gyr and r_t/2 counts and the Milky
  Way sets); ISOLATED-SAFE when there is no push where the law has an external-field effect or nothing is exposed in
  time; NOT EVALUABLE with what is missing.

## Controls and mutation

- C1: constant-acceleration kinematics behind t_f (numeric integration).
- C2: a high-surface-density spiral (NGC 2841) must come out unexposed at all readings.
- C3: Milky Way model totals (stellar 5.43e10 within a few per cent; baryonic V at R0 = 8.18 kpc reported).
- C4: EFT1's U equals Chae's maxclu for every shared galaxy.
- C5: the analytic identity residual `P - E` is zero symbolically for a held source with generic functions.
- C6: shell theorem for the rigidly shifted charge (net force on an enclosing shell vanishes numerically).
- **Mutation (required):** drop `grad Xi_ext` from the charge's force law (`D v_tau/Dt = -grad phi + grad Xi_int`).
  The push must vanish and the analytic check `P == E` must fail. Outputs written to separate `*_MUTATE.*` files.

## Expectation (before any number)

Reading (i) multiplies a small field by nu, so it gives the largest push and the most exposure; reading (ii) the least.
Low-surface-brightness, gas-rich dwarfs with long HI curves are the likeliest to be exposed. The expectation is not a
criterion and nothing above is changed after numbers are seen; departures go to DEPARTURES.md.

## Process

At most 2 processes at a time, `nice -n 10`, under 4 GB each. Commits with explicit paths inside this folder only; no
push. This file is committed alone before any script.
