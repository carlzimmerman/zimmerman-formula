# SHEETS board

2026-12-22. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

## PLAN (written before any program)

Premises, as frozen: space offers the field sheets of one fixed kind (tension, spacing). Weak flux runs along them, strong flux fills space. The same sheets carry the energy of empty space.

Three readings of "weak flux runs along them", all kept on the page:
- **S1 given sheets.** Fixed spacing, flux cannot leave a sheet beyond the spacing.
- **S2 critical pull.** Flux crosses between sheets only where the pull is above g_c. Below it each sheet keeps the flux it has.
- **S3 answering sheets.** The share of space open to the flux answers the pull; the sheets settle where the total is least.

Order: mass (1), direction (2), weight (3), number (4). Stop at the first hurdle that kills.

Refuted if: the pull does not go as the square root of the mass (S1, S3), or the 1/r pull holds only in some directions (S2).
Near rows: K843 (codim-1 sheet, screened by name only), K365, K562 (tension solved for the target), K603 (sheet-bound gravity: switches at a length), K746 (walls as dark energy), K862, K863 (crystal sheet; tuned edge), K615 (WILD's CELLS).
Not blind: the arguments for all three readings were sketched by hand before this plan. One value of s came up by hand (1/6, reading S3 with the deep law only); it is counted.

## Log

- 2026-12-22 21:24. Program and Lean file written after the plan. Page drafted from the hand work while both waited in the queue; the numbers were then checked against `sheets.out`.
- 21:40. Lean clean: five theorems, standard axioms. Control fails.
- 21:56. `sheets.py`: all checks pass. Control fails.
- Hurdle 1: S1 fails (pull goes as the mass; off by 32 per factor 1000). S3 fails for every sheet energy (stable sheets close as the pull grows). S2 passes, with a0 put in as the critical pull.
- Hurdle 2: S2 fails. Parallel sheets: no pull above about 2 r_M. All directions: the mean pull is GM(1 + ln(R_o/r))/r^2, short by 11 at 300 kpc (3 with an edge at the horizon), canonical.
- Stopped there. Hurdles 3 and 4 not reached. Values of s tried: 1 (by hand, 1/6, outside the window).
- FOR MADE, TURN: `share_falls` holds for any medium at rest that answers through (share) x g^2, not only sheets. Form B needs a medium that carries charge, linear in g.

READY FOR REVIEW: VOID (canonical) / VOID (alt)
