# RGR1 RESULT (full write-up: README.md)

- **(a) C2 / +(alpha/2)(div a)^2:** **C2 FAILS (A-UV, A-STATIC)** as frozen. Both fails are weak:
  - A-UV fails only for negative charge at M_theta = 11, where a bounded rate rises from 1.975 to 2.071 H0;
  - A-STATIC fails on a mis-set 1e-12 threshold (2.9e-12 at r = 30 l; the deviation is e^-8e22 at galactic radii).
  - Otherwise: 3 DOF, no ghost, and the outside model's formula HOLDS.
  - **DISPERSION ON MINKOWSKI: NONE** (omega^2 = 0 identically, because rho0 multiplies everything).
  - ISL bound l <= 38.6 um (Lee et al. 2020).
- **(b) 1+1D fold (GDS1's stage 3):** **FOLDS** for C1 at beta_max(P9), for C2 at 38.6 um and for both. The fold time is
  unchanged on zero-charge and charged streams, and the flux cap is not reached. All controls pass, including a
  planted-pressure positive control; the MUTATE twin bites.
- **(c) constraint count:** **DONE AT DOF1's LEVEL: COUNT 3 HOLDS; R3 (e2 > 0): NO RANK CHANGE**. The fully nonlinear
  constraint algebra is **NOT DONE**; README says what it would take.

Departures D1 (A-UV magnitudes), D2 (solver defect, first run kept), D3 (R3 identity checked at exact rational
points). Lean exit 0 / MUTATE exit 1. kappa = 1/2 FITTED. Adopts nothing.
