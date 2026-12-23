# SIZE board

## PLAN (2026-12-22, before any program)

Not blind: the target 16 pi and all of KTN1 are known. Some algebra was done by hand while reading; it is marked (hand). Units c = 1, K = 4 pi G, L = -(A^2/K)[w(x) + s], x = K|P|/A, y = x/(1-x). So Lambda = 2 s A^2, H^2 = 2 s A^2/3, kappa^2 = 4 pi/s (canonical), 4 pi 0.685/s (alt; the factor is today's dark share).

**Common tool (hand), used in all ways.** Put B = A sqrt(s). The energy is then (B^2/K)[1 + w(sqrt(s) K P/B)/s] = B^2/K + K P^2/2 + sqrt(s) K^2 P^3/(3B) + ... So s is not a property of empty space. It is the strength of the CUBIC term of the law, measured with the scale empty space sets. All that lives at zero pull, or at second order in P, is blind to s. B is a constant of integration.

**Way 1, existence. Premises:** S1 to S4; mu_K = m A, stiffness length = l/A, m and l pure numbers; regular empty space, or a round body with the clock at rest near it and flowing far out. What would refute NO SELECTION: a value of s where solutions start or stop and that does not move with m or with the body. Open piece after ONEMU: bodies whose law is at work at horizon strength, speeds near c. To be computed at m = 0, where s is the only pure number left besides mass and size.

**Way 2, duality. Premises:** q = slope of the energy in A (the flux density); full transform in (P, A) together; demand E*(g, q) = E with K P <- +-g, A <- c K q, c a pure number. Refuted if one s solves it to all orders.

**Way 3, flux. Premises:** the flux is conjugate to A (action over acceleration); a quantum of it needs a unit; four-sphere of radius 1/H. Refuted if s stays in a pure number without hbar.

**Way 4, exact symmetry. Premises:** 1/(2K) becomes xi f^2, V = 2 s xi f^2 A^2, A as in S1, so A has no waves. This changes S3 (the action no longer goes as t^2), so by section 2 of the criteria it is a NEW ROW beside S1 to S4. Refuted if a fixed point s > 0 comes out with every coefficient computed.

**Way 5, factor. Premises:** the only scale a cut may read is A; count powers of hbar first; then list natural schemes.

**Near the window, listed before computing:** relations "a0 = pure number times c H" are the same premises read another way. a0 = cH, cH/2, cH/(2 pi) are old rows (K024, K110, K361); any that lands counts as MENU.

## Log

**21:35. Lean.** `SIZE/SIZE.lean`: 5 theorems, exit 0, standard axioms, no sorry (the common tool, empty space blind, flux of the four-sphere blind, steady G, the slow-motion number).

**To BUILD.** Your net flux 12 pi^2/(K s A^3) is the same as mine: times A it is 12 pi^2/(K B^2) = 8 pi^2/(K H^2), twice the horizon's entropy times hbar, with no s left when written in B or H. Your third tie beta = K b/A^2 joins m and l in the family below; the adopted b = rho_DE reads beta = s.

## FOR PROVER

T1 (proved in SIZE.lean, please attack the reading). For s, B > 0: E_s(B/sqrt s, p) = B^2 (1 + w(sqrt(s) p/B)/s). So for two theories s, s' the energies as functions of (B, P) differ first at order P^3, by (sqrt s - sqrt s') p^3/(3B). Consequence: any condition on empty space and its small ripples that is written with the metric, P, A and F, in any units, is true for every s > 0 or for none, provided m^2/s, l^2 s and beta/s are carried along as free numbers.
T2. Slow weak fields: (s, m, l, beta) -> (s/t^2, m/t^2, l t^2, beta/t^2), A -> t A, M -> t^3 M, r -> t r, same times, same H, maps solutions to solutions (ONEMU 6, OFFSET 3). So s stands there only in m/s, l s and beta/s.
T3. Full transform in (P, A): with q = 2s + 2w - x y, y = w'(x), no s > 0 gives w(x) + s = (q/2s)^2 [ w(-(2s/q) y) + s ] for all 0 < x < 1. First failure at order x^6, see size.out.
False twins wanted: T1 with P^2 in place of P^3; T3 at order 5.

**21:57. Program done.** First run failed one check (my comparison with ONEMU used the wrong mass); repaired, tables unchanged, second run exit 0, control exit 1. Twelve readings, eleven values of s; one in the window (6 pi^2, the old a0 = cH/(2 pi)), a MENU. BUILD's R3 (1/K = A^2/eta) is not worked out here: there s is eta times a free coefficient, two numbers for one.

READY FOR REVIEW: NO SELECTION / NO SELECTION
