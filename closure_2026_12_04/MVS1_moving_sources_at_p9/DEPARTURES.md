# MVS1 departures (dated, append-only)

Criteria `FROZEN_CRITERIA.md` (2dfb60217b). kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay
ADOPTED. Adopts nothing.

## D1, 2026-12-04, after the first run (kept as `mvs1_RUN1.out` / `.json`), before any word was read

- **What happened.** KA1 and KA2 failed on check code, not on the physics.
  - KA1: omega^2 was declared real, so sympy could not reduce sqrt(omega^2) conj(sqrt(omega^2)) to omega^2. The
    non-Newtonian part already had residual 0. Fix: omega^2 declared positive (every moving mode has omega = k.u != 0;
    omega = 0 is KA2's limit, taken separately).
  - KA2(c): the check compared the static P9 denominator with k^2 - mu^2 - 2/L^2 including the O(k^-2) term that
    the criteria put outside the comparison ("+ O(k^-2)"); the residual was exactly that term, 4/(L^4 k^2). Fix: the
    comparison is now the limit k -> infinity of the difference (agreement through O(k^0)).
  - KA2(b): a simultaneous substitution {V: K L^2/2, K: 4 pi G} left K inside V; fixed to sequential substitution.
    The axis kernel came back from sympy as a Meijer G function; it is now checked numerically at a = 0.3, 0.7, 0.95
    against ln(1/a^2)/(1 - a^2) (|difference| < 1e-12).
- **What had been seen.** The first run printed every row as NO VERDICT. Its Part B numbers were printed (none changed
  afterwards: no number of Part B depends on the fixed lines).

## D2, 2026-12-04, while writing INVENTORY.md, before any script

- The criteria cite D10 README:30-32 for the static sigma values at L* 24 pc. The lines are 35-36. Same numbers.

## D3, 2026-12-04, after the second run (kept as `mvs1_RUN2.out` / `.json`), words seen

- **What happened.** The frozen order (section 7) puts rule 2 (computed) before rule 3 (argument). The code evaluated
  the F-own cells by rule 3 only. By rule 3's letter Saturn failed (its own validity ratio at its surface is 7.0: a
  planet moving at 9.6 km/s through the Sun's hedgehog has R_A = 8.2e5 km, 14 Saturn radii), so G1 and G3 F-own read
  MOTION NOT TESTED, while G6 and G12 read UNCHANGED by argument without the stars' own cores being looked at.
- **The change (applying the frozen order, no line changed).** F-own cells now go through rule 2 first: the moving
  bodies' own cores in the row's static background (planets Earth, Mars, Jupiter, Saturn in the Sun's hedgehog at
  L* 24 pc; stars at sigma_obs in each cluster's own static phantom; a 1 Msun star at 229.8 km/s in the Milky Way's
  clock), core = min(cap at the cell's operator, supply over 4.57 Gyr), monopole counted at the nearest graded body (the
  record's convention), validity of each body's field at the nearest graded body. G9's F-own cells stay on rule 3 (the
  Sun at rest has w = 0; co-moving planetary cores enter neither observable).
- **Effect on words.** Cells: G1 / G3 F-own x free MOTION NOT TESTED -> UNCHANGED (Jupiter's core 7e10 kg); G1 / G3
  F-own x op MOTION NOT TESTED (Saturn) -> MOTION NOT TESTED (Jupiter's core at op, 2.0e19 kg, 3.2 x Mars's line);
  G6 F-own x op UNCHANGED -> MOTION NOT TESTED (stars collect 17-73 % of the cluster's phantom onto their own cores);
  G12 UNCHANGED by argument -> UNCHANGED by rule 2 (4e-9 of a star's mass). **No row's word changed** (G1 CHANGED BY
  MOTION, G2 / G3 / G9 MOTION NOT TESTED, G6 CHANGED BY MOTION, G12 UNCHANGED, as in the second run).

## D4, 2026-12-04, after the criteria commit, before INVENTORY.md

- Lane G9P1 (`closure_2026_12_04/G9P1_preferred_frame_gate_hypotheses/`, commits a2170f0315, d3dcc38718) landed in
  parallel: a covariant beta = 0 moving-source solution at linear order, mu_K symbolic, alpha1 = alpha2 = 0, P = 0, no
  background charge. Under rule 1 it is a record moving solution for G9 (and agrees with this lane's KA3). It is cited
  in INVENTORY.md and in the G9 cells; it changes no criterion.
