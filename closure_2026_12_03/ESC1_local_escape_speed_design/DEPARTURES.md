# ESC1 DEPARTURES (append-only)

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

## D1 (2026-12-03, recorded after esc1.out was read, before esc1_c2_grid.py was run): C2's point mass as run

- Criteria section 6, C2, asks for the point mass and the SIS "through ESC1's own integrator (inner tabulated-V path and
  outer mass path)". As run in `esc1.py`, the SIS goes through the tabulated path (V constant on the sealed grid) but the
  point mass takes its exact 1/r^2 force inside 60 kpc; only the outer mass path and the quadrature are tested for it.
  Both pass at 2.2e-16.
- `esc1.py` also printed, as information, the point mass read through the sealed grid with V^2 linear in R: 1.16e-3,
  just above C2's 1e-3. That is not the path the sealed curve takes (`esc1.py` interpolates V linearly in R, MWB1's
  convention). `esc1_c2_grid.py` (written after this entry) runs the point mass through the grid with V linear in R and
  reports the sensitivity of form B's v_esc(R0) to the interpolant (linear V against a cubic spline).
- What a strict reading means: if the point mass through the tabulated grid is taken as part of C2, and its deviation
  exceeds 1e-3, C2 fails and the frozen word becomes NO WORD on both footings. RESULT.md states the word with this
  departure beside it and gives both readings. The bands overlap by tens of km/s on every convention, so no reading of
  the interpolation (a 1e-3 effect, under 1 km/s) changes whether they overlap.
- Result of `esc1_c2_grid.py` (read after this entry was written): the point mass through the sealed grid with V
  linear in R deviates 2.18e-3 (largest at the inner grid, where 1/R is steepest), above C2's 1e-3. Form B's own
  v_esc(R0) moves by 1.0e-4 to 1.4e-4 (0.06-0.07 km/s) between linear V and a cubic spline in R, both footings.
- Reading carried into RESULT.md: **as frozen (strict C2), NO WORD on both footings; under D1 (C2 read as a test of the
  integrator, which passes at 2.2e-16 for both analytic cases), NOT SEPARABLE on both footings.** The overlap of the
  two bands (tens of km/s) is far larger than the interpolation effect on the real curve (under 0.1 km/s).

## D2 (2026-12-03, found while writing RESULT.md): Monte Carlo realisations at N = 10,000

- Criteria section 5 says 300 realisations per cell. `esc1.py` ran 300 for N <= 3,000 and 150 for N = 10,000 (to keep
  the run light). Those six cells' sigma(v_esc) carry about 6 % (rather than about 4 %) sampling error on the 16-84 %
  half-width; C6 used them and passed at 0.05 %. No word depends on these cells (the bands overlap; no tail count is
  needed for any word).
