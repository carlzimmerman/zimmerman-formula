# FDP1 A2 FROZEN CRITERIA: is FXG13 A3's U-shape a HELD static state of action (A)?

Carl's decision (2026-12-10): keep pushing; data decide; Lean certifies. This file is committed alone, before any A2 code,
Lean or number. **Information only: adopts nothing, changes no gate word.** kappa = 1/2, 5.41 and L* FITTED. Footings
(canonical a0 9.3603e-11, alt 1.1312e-10 m/s^2) never pooled. Cold dark energy is a gravitating field component.

## The held class (spherical extension of the record's 1+1 equations; DJN1 / CTS1 / FDP1 A1)

A held state has v = 0 and a_c = 0. From FDP1 A1's exact identity a_c - g = S_x, held means S_r = Phi_r = g. The lock
rho = -(m/K) S gives the carrier rho = rho_0 - (m/K)(Phi - Phi_0) (H), with m >= 0 uniform. The phantom obeys
S_r = W'(P) = g. Gauss (K = 4 pi G) gives g = G(M_b + M_rho)/r^2 + K P. So g is a function of g_N' = G(M_b + M_rho)/r^2
alone, and for the record's law it is g = nu(y') g_N', with y' = g_N'/a0 and nu(y) = 1/2 + sqrt(1/4 + 1/y): the record's
W written in the Newtonian field of the non-phantom sources (forced: g = F(g - K P), so F must be form B's). The cold
charge is N(<r) = M_rho(<r) + 4 pi r^2 P(r). Given any cold layout N(<r) and baryons M_b(<r), the split is unique:
M_tot = M_b + N = (r^2 a0 / G) h(y'), with h(y) = y nu(y) increasing, so y' and M_t' = M_b + M_rho = r^2 a0 y'/G follow,
and M_rho = M_t' - M_b.

**Conditions** of a held state, at every r in (0, r_ta]:
- **(C1) carrier positivity:** rho = dM_rho/dV >= 0. The carrier is the dust density multiplying S.
- **(C2) held relation:** rho = rho_0 - (m/K)(Phi - Phi_0) for one m >= 0 and one rho_0.
  - Tested by least squares of rho against Phi on the cluster's grid over [0.05, 1] r_ta, with m constrained >= 0.
  - Passes if the rms residual is <= 0.05 of (max rho - min rho) on that range.

## Steps

**(1) Lean (`FDP1A2.lean`, standard axioms only, no unfinished proof).**
- `h_split`: the implicit split. With dM_tot = (2 r a0/G) h + (r^2 a0/G) h' dy and dM_t' = (2 r a0/G) y + (r^2 a0/G) dy:
  dM_rho = dM_tot/h' - dM_b - (2 r a0/G)(h/h' - y).
- `hprime_gt_one`: h' > 1 for y > 0, with h' = 1/2 + (y/2 + 1)/(2 s) and s = sqrt(y^2/4 + y).
- `h_gt_y_hprime`: h > y h' for y > 0.
- `flat_zone_negative`: where the cold is flat (dM_tot = dM_b >= 0), dM_rho < 0 for every y > 0, every a0 > 0 and every
  baryon profile. So U-shape's flat part, beyond its switch r_s < r_ta, forces a NEGATIVE carrier density in any held
  state: (C1) fails there, on both footings, with no data.
- `held_affine`: (H) from the held condition and the lock (as A1).
- Words by `decide`.
- MUTATE twin: `hprime_gt_one` with the 1/2 dropped (claims (y/2 + 1)/(2 s) > 1, false at large y) must fail.

**(2) Numbers (`fdp1a2.py`).** ZN4's cluster chain is reached read-only through OTA1's driver, as FXG13 A3 does: per
cluster's baryons M_b(<r), r_ta, the record's counted-once cold, and U-shape. KiDS clusters and X-COP, both footings
(h cells h0672 = canonical, h0686 = alt, f* 0.034).
- For U-shape and for the record's layout (the control, step 3) compute M_rho, rho, Phi, (C1) and (C2) per cluster.
- Report:
  - the fraction of clusters passing (C1) and (C2);
  - the median carrier minimum over min(r_s, r_ta) < r < r_ta;
  - the median fitted m and its mu = sqrt(m) in 1/Mpc (beside the record's late window 0.912-1.00 / 0.759-0.765).
- K: the planted held layout (rho = rho_0 - (m/K)(Phi - Phi_0) with m = 1/Mpc^2, solved self-consistently on one
  cluster's baryons) passes (C1) and (C2). The phantom-only layout (M_rho = 0) has rho = 0, which (C2) accepts only with
  m = 0, and this is printed.
- MUTATE: U-shape with the flat part replaced by U's continued law (no switch) must change the (C1) count.

**(3) Control.** The record's layout through the same tests. G0b says rules 5 and 6 are not solutions; A2 confirms or
refines that for the held class.

**(4) Reachability.** If no held state exists, U-shape can only be transient. A1 already forbids its inward shift
relative to free-falling matter. If held states exist, the criteria ask whether one forms in place, with the profile set
at turnaround and no inward transfer (argued from A1's bound: a held carrier forms without flux only if its charge
inside every free-fall shell never exceeds the start).

## Words (per footing)

- **U-SHAPE IS A HELD STATE** if (C1) and (C2) pass in every cluster.
- **U-SHAPE IS NOT A HELD STATE (condition)** if (C1) fails by `flat_zone_negative` in every cluster whose switch lies
  inside r_ta, or if (C2) fails in more than half the clusters. The failing condition is named.
- **NOT DECIDED** otherwise.
- The control gets the same three words, with **RECORD LAYOUT** in place of U-SHAPE.
