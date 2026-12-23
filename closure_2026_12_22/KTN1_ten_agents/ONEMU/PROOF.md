# ONEMU: the paper part

Units c = 1, K = 4 pi G. n = the clock's lapse, Q = 1/n, X = n - 1 (in weak field the clock's potential). x = pull/a0, p = x/(1+x), so K P = a0 p. Equations checked by machine in `onemu_derive.py`, from the action with one constant mu.

## 1. Equations

Metric adapted to the clock: ds^2 = -n^2 dtau^2 + g^2 (dr + v dtau)^2 + r^2 dOmega^2, nothing depends on tau. The shift equation reads v (n g)' = 0.
- **At rest** (v = 0). Weak field: (r^2 a0 x^2/(1+x))' = K r^2 rho_b - Lambda r^2 - mu^2 r^2 X, X' = a0 x.
- **Flowing** (n g = k): (r^2 a0 p)' = k mu^2 r^2 (n - 1)/n^3, n' = k a0 x. The metric function F and Lambda are not in it. F follows afterwards by one integral, and (clock speed)^2 = n^2 (n^2/k^2 - F).

## 2. What the count says

At the centre: regular, one free number, the level C of the clock. At the join r_j: lapse, metric, and slope of the lapse continuous. Slope, because a jump would be a shell of charge. Far out: X must die away, one condition, since the flowing equation has one growing and one dying solution. So two free numbers (C, r_j) and one condition: **a family with one free number for every kappa.** It is the amount of charge the galaxy holds. If charge at rest must not be negative, r_j is fixed too (section 3) and single solutions are left.

## 3. Where the clock can let go

v = v' = 0 at r_j. Just outside, (v^2/2)'' = X''(flowing) - Phi'' = -K rho_rest (x^2 + 2x), rho_rest the charge density the clock would have had at rest there. So it lets go only where rho_rest <= 0. With rho >= 0 inside, r_j is the place where the charge falls to zero.

## 4. The horizon

The flowing equation is an ordinary equation for n with smooth coefficients. It does not know F. So n is smooth through F = 0, at every a0. It is the minimum condition of the convex functional Int r^2 [G(X') + mu^2 X^2/2], G'' > 0 (weak field form), so for given pull at r_j there is at most one dying solution. VAC1 GAP's trouble at the horizon (a logarithm for a clock held out to it) does not arise: this clock falls through.

## 5. Existence for every kappa (light galaxies)

Limit V H_L << a0. Lengths in r_0 = (G M/H_L^2)^(1/3), X in V^2, V^4 = G M a0, N = r^2 (pull)^2 in these units:
N' = -r^2 (m^2 X + 3), X' = sqrt(N)/r, N(0) = 1, with m = mu V/H_L, and at the join X_j = -sqrt(N_j), N'/N = -2/r.
a0 is gone. At m = 0: N = 1 - r^3, r_j = 0.4^(1/3) = 0.737, N_j = 0.6. There the crossing of the charge through zero is simple, and the condition X_j = -sqrt(N_j) moves one to one with the level C. By the implicit function theorem the solution goes on for small m. Fixed kappa and fixed mu > 0: letting M go to 0 sends m to 0 and V H_L/a0 to 0. **So for every kappa and every mu_K all light enough galaxies have a joined solution.** This is a sketch: the step from the limit back to small V H_L/a0 is argued by continuity and seen in numbers, not written out.

## 6. Why no slow-motion condition can pick kappa

a0 -> t a0, mu -> mu/t, M -> t^3 M, r -> t r, X -> t^2 X, same times, same densities, same Lambda: solutions go to solutions, also changing ones and not round ones. So existence depends on (kappa mu, kappa^-3 M) only. A rule for all masses can fix at most the product kappa mu_K c/H. In the deep limit even the product is absent and the limit is one on V mu/H_L.

## 7. How far a clock can be held (no Lambda, no join asked for)

Weak field. Let u = -X > 0 on 0 < r < R at rest. Then div(q grad u) + mu^2 u = -K rho_b <= 0 with q = x/(1+x) < 1. Let w > 0 be the lowest standing wave of -div(q grad) in the ball, zero at R, with eigenvalue e1. Since q < 1, e1 < pi^2/R^2. Multiply by w and integrate: (mu^2 - e1) Int u w <= 0. So mu^2 <= e1 < pi^2/R^2: **R < pi/mu.** Lambda loosens this by a small amount only while Lambda << mu^2 u.
Beyond that radius X > 0. The charge can still be positive for a stretch there; how long is a number from `onemu_table.py`, part C.

## 8. Full strength

Corrections to the weak field are of order V^2 and mu^2 X r^2, 1e-6 for galaxies. `onemu_full.py` solves the full equations from the centre through the horizon.
