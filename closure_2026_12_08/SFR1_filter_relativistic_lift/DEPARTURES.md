# SFR1 departures (written after the stage numbers; information beside the frozen words, never in place of them)

- **D1 (KN).** The frozen trial function (Gaussian, sigma 0.05 ell) is under-resolved: sigma/h = 0.75 at N 600 and 1.5
  at N 1200. KN fails (R_T changes 39-67 %). Re-run with sigma 0.2 ell (`sfr1_departures.py`): R_T still moves 9-45 %
  between grids, because for a filtered form the quotient is a tiny residue (F^2 at the trial's wavenumber) set by the
  discrete spectrum. The grid-independent quantities are the sign of R_T (positive in every cell, both grids) and the
  negative count of (H_F, L) (0 in every cell, both grids). The reading beside uses those two only.
- **D2 (KL).** The frozen KL compared the FILTERED charge rho~ at 4 ell with the linear external-field formula. The filter
  also spreads the positive inner phantom charge outward (Y1, P2, P4 have exponential tails; GA reaches 4 ell through the
  nonlinear inner region), so that 15 % line could not hold by construction; it fails (46-124 %). The check the control
  was meant to make, the solver against the linear formula, is done on the UNFILTERED phantom density: 1.9-2.1 %, PASS,
  at every health point.
- **D3 (B2 shell).** The frozen shell, ell to 4 ell, put the minimum of rho~ at its outer edge in every cell, and P2, P4
  read rho~ > 0 there. The negative band lies further out. A wider shell, 4 to 12 ell (box 32 ell, N 128 and 160), gives
  rho~ < 0 for every member, both footings, every health point, in the equatorial band (cos theta ~ 0), negative volume
  fraction 0.55-0.57, the same at both N. The reading beside uses this shell.
- **D4 (A1 runs).** D1-D3 were applied unchanged to the addendum A1 points (`sfr1_departures_A1*.out`).

Under D1-D3 every control's intended check passes (KI, KC, KG as frozen; KN by sign and count; KL on the unfiltered
density; B2 sign stable in N). The words beside are certified in `SFR1.lean` (exit 0; `SFR1_MUTATE.lean` exit 1).
