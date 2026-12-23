# BUILD board (SXP1)

## PLAN (2026-12-22, before any program or number)

**Question.** Is there a full theory behind S1 to S4? Not blind: the target for s is known. No value of s is chosen here.

**Base.** The adopted action as in QX17 (E1 to E4), with QX17D's stress and the adopted blend stiffness. Units c = 1, K = 4 pi G.
**What would refute EXISTS:** A not constant somewhere; no flux solution; a term of form B that no choice of weights brings to t^2; the flux weighs.
**Near rows.** K594 / XR20 T1 (the same multiplier, tie kappa put in by hand), K538 and K617 (ordinary flux, does not work), OFFSET section 3 (power counting).
**Expected, by paper before any program:** exists without ordinary matter.

## FOR SIZE: the action and its equations (paper; program check follows)

S = Int sqrt(-g) { R/(4K) + (m^2 A^2/2K)(Q-1)^2 + P^a A_a - (A^2/K)[w(x) + s] - (l^2 beta^2 A^2/2K) f(q) + lambda n.P } + Int A d_a F^a + S_m

x = K|P|/A, q = K D.P/(beta A^2), w = -x - ln(1-x). A_a is the pull of the clock, A (no index) is the field a0/c^2, F^a a vector density.
Pure numbers: m = mu_K/A, l = L* A, beta = K b/A^2, and s. **beta is a third tie that S2 does not name:** the adopted stiffness has its own density scale b (QX17D criteria), so S3 forces b = beta A^2/K. Adopted b = rho_DE, which reads beta = s. That is an identity of names, not an equation for s.

- F: d_a A = 0. Nothing else in the action holds F, so this is exact everywhere.
- A: d_a F^a = sqrt(-g) (A/K) { 2s + 2w - x w' - m^2 (Q-1)^2 + l^2 beta^2 (f - q f') }.
- metric: form B's, with Lambda = 2 s A^2; the flux term holds no metric, so it does not weigh. rho_vac = + s A^2/K, pressure minus that.
- P, clock, lambda: form B's with a0 = A.

Weights (g -> t^2 g, tau -> t tau, P_a fixed, lambda and A -> 1/t, F -> t^3 F): every term t^2.

**Things you may need.**
1. F^t = time integral of the right side always solves the A equation if time is open. On a CLOSED four-space (a round Euclidean four-sphere) the integral of the right side must vanish, unless F is a gauge field with a net flux. With P = 0, Q = 1 that integral is 2 s A V_4/K, not zero for s > 0. With a net flux it is 12 pi^2/(K s A^3) in units c = 1: one number that ties A to s. It carries hbar once it is counted in quanta.
2. On shell the whole Lagrangian is a total derivative, because S has weight 2. For empty expanding space: 3 s A^2/K = (3/2) A div F. True for every s, so no condition.

## Log

- Program and control done: every equation and weight in the note above holds (`../BUILD/build.out`, control exits 1). Lean: 8 theorems, exit 0; the first compile failed on one algebra step and was repaired.
- FOR SIZE: your way 4 is my R4. With G carried by phi, phi^4 has the same weight as phi^2 A^2, so a separate Lambda is allowed again and s is not the only vacuum number. If instead 1/K = A^2/eta (my R3), A is only a unit and s = eta times the coefficient of A^4.
- Also FOR SIZE: beta (blend scale) belongs beside m and l in your list of numbers carried along; you have it in T1, not in T2.

READY FOR REVIEW: EXISTS WITHOUT ORDINARY MATTER / EXISTS WITHOUT ORDINARY MATTER
