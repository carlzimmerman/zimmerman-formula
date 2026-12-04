# H2N1 departures (append-only)

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

## D1 (2026-12-04): route (i) run before the code commit; one comparison bug fixed

- **What:** `h2n1_symbol.py` was executed twice before the code commit (e9e47cfb78), after the criteria commit
  (d10bb6a4cc). The first execution's check S1b (EL(L2) = linearised EL(L) with a generic F) reported non-zero residuals
  that are the chain rule: EL(L2) carries d Theta2 while the linearised EL carries F3(Pi-bar) d Pi-bar. The check was
  corrected to substitute d Theta2 = F3 d Pi-bar; the second execution reads S1b PASS. No pass line changed.
- **Numbers seen before the commit:** all of route (i)'s output (S1-S4, K2a/K2b, TW2-alg, TW3-alg), and one timing
  case of route (ii) (canonical B4, nd 16, l = 1, lower bracket: A_min 8.40, V_min 1.46e-3, lowest omega^2 at mu_K = 0
  3.35, all 96 omega^2 negative at P9). The background build (`h2n1_backgrounds.json`) was also read.
- **Effect:** none on the criteria; the order "code, then calibration, then the run" was not kept for route (i), which
  is disclosed here.

## D2 (2026-12-04): the P9 per-l spectrum on B4 / B5 lies entirely below the Jeans wavenumber

- Seen in the timing case above: on B4's grid (16-24 cells per decade over [1e-2, 1e4] L*) the largest resolved
  wavenumber is about 1e3 / L*, while mu_K L* = 2.2e4 (canonical). Every discrete mode is in the mass (Jeans) branch,
  so all omega^2 are negative at P9 there. The criteria's "bounded or growing like k_max^2" discriminator is therefore
  read against the closed-form floor omega^2 >= -K rho_tau,max (S2: omega^2 = rho (k^2/chi - K) >= -K rho): a mass branch
  stays above that floor on every rung; a gradient instability would fall below it and grow with the ladder. The
  ultraviolet (|xi| >= 10 mu_K) is graded by the pointwise route, as frozen. This is a reading aid for a reported (not
  graded) item; no pass line changes.

## D3 (2026-12-04): K3's comparison read 20-digit strings; fixed to the working precision

- **What:** the first K3 (inside `spec`) compared the uniform-ball omega^2 against the exact rho (M - 1) + rho gamma
  lambda_h using the 20-significant-digit strings the spectrum routine stores, so its deviation (3.2e-20 on both
  footings) is the string rounding, not the code; the frozen line is 1e-25. The routine now also stores the lowest
  omega^2 at the working precision (`_w0_full`) and K3 compares those; a `k3` stage reruns K3 alone. Pass line unchanged.
- **Numbers seen:** K1 on both footings (PASS: min omega^2 2.83325219e-5 / 2.26566656e-5, ladder 0.02313 / 0.02300,
  max relative deviation 2.1e-5 / 1.6e-4) and the first K3 (3.2e-20). No B4 / B5 graded number was read.

## D4 (2026-12-04): the pointwise route moved to mpmath for the ill-conditioned parts

- **What:** the first `point` execution crashed (float64 `solve` on H + G xi xi^T, singular to working precision at
  |xi| = 1e6/r with G |xi|^2 / h up to ~1e25); the second ran but its float64 5x5 determinants returned NaN / 0 roots
  at the extreme scales (route agreement 1.0, colinearity inf), so G5's pencil line read as failed for numerical, not
  physical, reasons. G2 / G3 and the pencil root are now evaluated in mpmath (50 / 60 digits) on every 100th of the
  2000 Fibonacci directions (20 per point and scale); the closed form is evaluated on all 2000 directions in a
  cancellation-free float form and in mpmath beside each pencil root. The frozen text said "2000 directions" for the
  pencil; the pencil now uses 20 per point and scale. Pass lines unchanged.
- **Numbers seen before the change:** the two failed executions' summaries: G1-G4 PASS on both footings and both mu,
  min q 6.4e4 / 4.9e4 (B3), 5.7e-4 / 3.8e-4 (B4), 1.3e-2 / 8.5e-3 (B5), one degenerate point (Minkowski), min c^2
  (formula) 8.4e-23 / 1.5e-23 at B4 s ~ 9.46e3 L*.

## D5 (2026-12-04): POST HOC ladder diagnostic (not graded)

- **Seen first:** the frozen ladder line (20 -> 24 change < 5 %) FAILS for lambda_min(V_l) on B4 (up to 44 %) and B5
  (up to 23 %) on both footings, and the precision line misses on alt (4.45e-10 on lambda_min(A-hat), B5 l = 1, against
  1e-10). Every eigenvalue is positive.
- **Diagnostic added after that:** `h2n1_posthoc_vladder.py` (float64, matches the mpmath values at nd 24 to the printed
  digits) runs nd = 16..96. On B4 lambda_min(V_l) keeps falling roughly as nd^-1.7 (canonical l = 0 lo: 1.48e-3 ->
  7.0e-5), on B5 the upper bracket falls toward 0.5 = gamma: the smallest eigenvalue tracks the high-wavenumber limit of
  V, which is the multiplication operator gamma Theta(r) (the principal symbol), so on a refined grid it approaches
  gamma min Theta over the domain (3e-12 on B4, 1e-6 on B5, canonical), positive but not reached on any ladder the
  criteria could freeze. This reading is post hoc; the frozen word is not changed by it.
