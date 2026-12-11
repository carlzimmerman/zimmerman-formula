# FXG13 A5 FROZEN CRITERIA: A4's finite-mu runs, decided with a shock-capturing carrier fluid

Carl's decision (2026-12-11): keep pushing; the data decide. This file is committed alone, before any A5 script, Lean
file or number. **Information only: adopts nothing and changes no gate word** (card 10 / 4 / 2 / 1). kappa = 1/2, 5.41
and L* are FITTED. Footings are never pooled.

## Why A5

- FXG13 A4 (`../A4/`, origin a42c792a4c) gave NOT DECIDED on both footings, only because its finite-mu runs (3, 1, 0.3
  per Mpc) were invalid. The carrier push is a Gamma = 2 pressure, P = (K/2m) rho^2, and a collisionless shell code
  cannot carry a pressure through shell crossings.
- Every valid A4 run fell short. Pure free fall in the held well gave a median lift of -0.072 / -0.026 of C_tot at
  1.42 / 3.0 Mpc (canonical), against the needed +0.439 / +0.269.

## The model

- **Two cold components.** Each accreted cold shell's charge is split:
  - a fraction phi is a **carrier fluid**: barotropic, P = (K/2m) rho_c^2, with K = 4 pi G, m = mu^2 and rho_c the
    fluid's own density (positive by construction). Its pressure acceleration -P_x / rho_c = -(K/m) rho_c,x is the
    lock's push on the carrier.
  - the rest, 1 - phi, is **collisionless**, as A4's shells (no push).
- **Why not FDP1 A2's split.** With a phantom fixed at each instant by the law from baryons + carrier, a non-negative
  carrier is impossible at fixed record total. For the canonical median KiDS cluster the law already gives about 21
  M_b,t inside r_ta from the baryons alone, against the record's 4.4. FDP1 A2's carriers are negative over 84-98 % of
  radii. The fraction phi is therefore a bracket, not a derived number: **phi = 1 and phi = 0.5**.
  - phi = 0 is A4's free fall and is rerun as control K4.
- **Gravity:** g = -G (M_b(r) + C_core(r) + M_fluid(<r) + M_shells(<r) + M_pending(<r)) / r^2.
  - The gas is held at the chain's z = 0 profile, and there is no Lambda (both as A4).
  - The core is A4's: q < 0.02 held at min(C_rec, 0.02 C_tot).
  - Pending fluid (shells not yet turned around) sits at its turnaround radius r_q, as A4's inactive shells do.
- **History (A4's):** r_q = r_ta q^(4/3), t_q = t0 q^(3/2), t0 = pi sqrt(r_ta^3 / (8 G (M_b,t + C_tot))). Fluid is
  deposited at rest into the cell holding r_q at t_q. The collisionless part is 1500 shells, exactly A4's integrator
  (with A4's D1 fixes).

## The fluid scheme

- 1-D spherical finite volume, MUSCL-Hancock with minmod limiting and an HLL flux.
- Variables: rho_c and rho_c u. The barotropic system needs no energy equation; shocks dissipate through the HLL flux.
- Geometric source: P dA in the momentum equation. Gravity enters as a source.
- Grid: 384 logarithmic cells from 0.005 r_ta to 3 r_ta. Reflecting inner boundary; outflow outer boundary (escaped
  mass is counted outside).
- Time step: CFL 0.4 on |u| + c with c^2 = (K/m) rho_c, and A4's shell step; the shared step is the smaller.
- Density floor: 1e-12 of the initial mean density, counted in the mass check.

## Validation, before any record number (both must PASS, or the word is NOT DECIDED)

- **V1, shock tube (Gamma = 2 barotropic, the shallow-water dam break with an exact solution).** Planar, h_L = 1,
  h_R = 0.5, u = 0, 400 cells, t = 0.2 on unit length. The L1 error of rho against the exact Riemann solution must be
  at most 0.02 relative.
- **V2, static n = 1 polytrope.** Self-gravity only: rho = rho_c sin(mu r) / (mu r) inside pi/mu.
  - After 3 sound-crossing times of pi/mu, the L1 deviation of rho must be at most 0.03 relative.
  - The half-mass radius must hold to 2 %.
  - Test at mu = 1 per Mpc.

## Runs

- **Clusters:** A4's 5 KiDS quantile clusters (0.1 to 0.9 in M_b,t) and 7 X-COP clusters, both footings (ZN4's chain via
  OTA1's driver, read-only, f* 0.034).
- **Grid:** mu = 3, 1 and 0.3 per Mpc (A4's frozen finite values) x phi = 1 and 0.5.
- **Targets:** A4's. T(R) = U-shape's C_S(R) / C_tot and Rec(R) = C_rec(R) / C_tot at R = 1.42 and 3.0 Mpc. The lift is
  C(<R, t0) / C_tot - Rec(R).
- **Span:** the time within [t0/2, t0] with C / C_tot >= T at both R.

## Validity of a run

A run is invalid if any of these happens: a NaN, a negative density beyond the floor, a total-charge error above 1e-9
(fluid + shells + core + pending + escaped against C_tot), or failing to reach t0 within 2e6 steps. Fluid escaping
past 3 r_ta is physical: it is counted outside, not as invalid.

## Words (per footing, the same as A4)

- **TRANSIENT REACHES U-SHAPE** if, at some (mu, phi), at least 3 of the 5 KiDS clusters reach at t0 and V1, V2 and
  every run of that (mu, phi) are valid. Then grade, as frozen in A4: all 15 keys in four cells, X-COP, and G11a on
  FXG11's harness (read-only).
- **FALLS SHORT** if no (mu, phi) reaches and all runs are valid. Report by how much: the best median lift against the
  needed, at both R.
- **NOT DECIDED** otherwise (a validation fails, or a run is invalid and none reaches).

## Controls

- **K0:** the chain base is unchanged.
- **K1:** point-mass collapse time to 1e-3.
- **K2:** charge conservation to 1e-9.
- **K4:** phi = 0 reproduces A4's mu-infinity fractions on the median KiDS cluster to 1e-9.
- **K5 (resolution):** the median KiDS cluster at mu = 1, phi = 1, on 192 and 384 cells. The lift at 1.42 Mpc must agree
  to 0.03.
- **MUTATE (numbers):** pressure off (K/m = 0, a pressureless fluid) at mu = 1, phi = 1 on the median cluster. The lift at
  1.42 Mpc must change by more than 0.01.
- **Memory:** peak RSS at most 6 GB.

## Lean (`FXG13A5.lean`, standard axioms only, zero sorry)

1. `helmholtz_core`: s(r) = sin(mu r) satisfies s'' = -mu^2 s (HasDerivAt). So r rho = A sin(mu r) solves the n = 1
   hydrostatic equation (r rho)'' = -mu^2 (r rho).
2. `core_radius`: sin(mu (pi / mu)) = 0 for mu > 0, and sin(mu r) > 0 on (0, pi/mu). The carrier's static core ends at
   pi / mu.
3. `pressure_inward_iff`: with rho > 0, a = -P_x / rho < 0 if and only if P_x > 0. A positive-density pressure pushes
   inward only where the pressure rises outward.
4. `sound_speed_gamma2`: d/drho ((K/2m) rho^2) = (K/m) rho (HasDerivAt).
5. The words by `decide` from the per-mille numbers.

**MUTATE twin:** `helmholtz_core` with s'' = +mu^2 s. It must fail to build.

## Guess written before any number (not used in any word)

FALLS SHORT, further than A4's free fall. An accretion shock in the carrier halts infalling fluid at about pi/mu or
beyond, so every lift at 1.42 Mpc is at most free fall's.
