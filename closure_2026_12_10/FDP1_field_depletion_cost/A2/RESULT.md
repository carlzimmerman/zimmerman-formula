# FDP1 A2 RESULT: is FXG13 A3's U-shape a held static state of action (A)?

Criteria a401fa7aee (committed alone, before any code); code and Lean 3d321cf948; control fix 82602a3f12 (departure D1).
Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

## Words

| footing | U-shape | control (record's rule-6 layout) |
|---|---|---|
| canonical (a0 9.3603e-11) | **U-SHAPE IS NOT A HELD STATE** (C1 carrier positivity in the flat zone; C2 held relation) | **RECORD LAYOUT IS NOT A HELD STATE** |
| alt (a0 1.1312e-10) | **U-SHAPE IS NOT A HELD STATE** (C1 carrier positivity in the flat zone; C2 held relation) | **RECORD LAYOUT IS NOT A HELD STATE** |

## Why (Lean, FDP1A2.lean, 8 theorems, standard axioms only, 0 sorry; MUTATE twin exit 1)

In the held class (a_c = 0, so S_r = g) the lock gives the carrier as rho = rho_0 - (m/K)(Phi - Phi_0)
(`held_affine`). The phantom follows from the law in the Newtonian field of baryons plus carrier, so any cold layout
splits one way into carrier and phantom (`h_split`: u = h(y'), h(y) = y/2 + sqrt(y^2/4 + y)). Since h' > 1
(`hprime_gt_one`) and h > y h' (`h_gt_y_hprime`), a flat cold zone (dC/dr = 0) forces dM_rho/dr < 0, a negative
carrier density, for any baryon profile and any a0 (`flat_zone_negative`). U-shape is flat from its switch
(r_s/r_ta 0.20-0.27) to r_ta in every cluster, so C1 fails there without data. The numbers confirm it and add C2.

## Numbers (fdp1a2.py on ZN4's chain via OTA1's driver, read-only; 666 profiles; K0 chain base unchanged)

| layout | footing | sample | n | C1 pass | C2 pass | median rho_min/max | negative fraction | C2 rms | fitted mu /Mpc |
|---|---|---|---|---|---|---|---|---|---|
| U-shape | canonical | KiDS | 326 | 0 | 0 | -0.079 | 0.58 | 0.141 | 0.756 |
| U-shape | canonical | X-COP | 7 | 0 | 0 | -0.051 | 0.55 | 0.147 | 0.314 |
| U-shape | alt | KiDS | 326 | 0 | 0 | -0.101 | 0.61 | 0.137 | 0.751 |
| U-shape | alt | X-COP | 7 | 0 | 0 | -0.062 | 0.57 | 0.145 | 0.311 |
| record | canonical | KiDS | 326 | 0 | 0 | -0.738 | 0.93 | 0.172 | 0.000 |
| record | canonical | X-COP | 7 | 0 | 0 | -0.135 | 0.84 | 0.161 | 0.297 |
| record | alt | KiDS | 326 | 0 | 0 | -1.000 | 0.98 | 0.221 | 0.000 |
| record | alt | X-COP | 7 | 0 | 0 | -0.174 | 0.86 | 0.162 | 0.240 |

- Flat zone all negative: 326/326 KiDS and 7/7 X-COP on both footings, as the theorem requires.
- Planted held control: no bounded solution at mu = 1/Mpc (runaway, printed); at mu = 0.3/Mpc it converges and passes
  C1 and C2 (rms 5.4e-4, mu recovered 0.300003/Mpc), with the carrier 124 times the baryons at r_ta (D1).
- Phantom-only layout: carrier zero to grid accuracy (3e-38 kg/m^3), fitted m 3e-62, as frozen.
- MUTATE (no switch): the C1 count does not change (0 and 0), so the frozen check FAILS (D2); the carrier minimum does
  change, -0.004 against -0.079 / -0.101.

## Reachability (step 2)

No held state exists, so U-shape can only be a transient of (A). A1 forbids its inward shift relative to free-falling
matter for any W; whether a transient could carry it Eulerianly stays A1's open item. "Formed in place at turnaround" is
not available: the layout it would have to freeze into is not a static solution.

## Control (step 3)

The record's rule-6 layout is not a held state either, and fails harder (carrier negative over 84-98 % of radii).
G0b's "rules are not solutions" is confirmed for the held class. A held carrier that is bounded at cluster scale needs
mu well below the record's late window (0.3/Mpc converges, 1/Mpc runs away) and is then about 100 times the baryons:
the held class does not contain a cluster layout close to the record's.

## Files

FROZEN_CRITERIA.md, fdp1a2.py, fdp1a2.json, fdp1a2.out, run_a2.txt, run_a2_err.txt (empty), FDP1A2.lean,
FDP1A2_MUTATE.lean, FDP1A2_lean.out, FDP1A2_MUTATE_lean.out, DEPARTURES.md (D1, D2). Run 35 s, peak RSS 0.09 GB;
Lean peak RSS 2.26 GB.
