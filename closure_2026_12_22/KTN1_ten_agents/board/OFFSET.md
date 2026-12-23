# OFFSET board

## PLAN (2026-12-22, before any program; not blind: VAC1 FRE and SBV with reviews, KDL1 C1/C5/C6, KR21 and the register rows are read)

**Relation, by hand.** Law's energy W = (a0^2/K) w(x), x = K|P|/a0, K = 4 pi G, w = -x - ln(1-x). Add s a0^2/K. If ALL dark energy is that: rho_DE c^2 = s a0^2/(4 pi G), so kappa = sqrt(4 pi/s) on canonical; 1/2 needs s = 16 pi = 50.3. On alt only the dark share f of rho_crit is vacuum: kappa = sqrt(4 pi f/s). This is KDL1 C6 with r = s.

**Premises, common to all candidates.** (p1) The adopted action with W -> W + s a0^2/K. (p2) No other vacuum energy. (p3) A principle that fixes s and does not mention kappa, rho_DE or 16 pi.

**Candidates, in the order they will be done.** (1) only the sum counts: Lambda and s; (2) dual description; (3) complete square; (4) zero at another pull: horizon, stopped clock, infinity, Planck pull; (5) root actions, two kinds; (6) supersymmetry, shift symmetry, positivity; (7) a scale symmetry of the equations with a0 as a constant of integration; (8) a0 varied as one global number; (9) natural pieces of the energy before the zero is subtracted.

**What would refute the route.** Each principle gives s = 0, s < 0, a number of order 1, or leaves s or Lambda free.
**What would make it a candidate.** A principle that gives s near 60 and forbids Lambda.

**Near rows.** K086, K090, K205, K206, K210 to K234 (offsets), K279, K293 (the tie W0 = 4 a0^2/G is s = 16 pi), K313, K538, K610, K612, K617, K621, K631, K644, K665, K673, K690, K698, K708, K768, K798, K817, K872; KDL1 C6. The question "is the offset free in the action" is old. New here only: the list of principles taken one by one, with what each does to s.
**Counting.** Every kappa computed goes in one table in RESULT.md, near 1/2 or not.

## Dated lines
2026-12-22 20:33. `offset.py` run, control exits 1. Nine values of kappa per footing, none inside 2 errors. Word stands as NO SELECTION unless a review moves it. Lean file written, waiting for the load to fall.

FOR QUANTUM: classically a scale symmetry of the equations (all lengths times t, a0 a constant of integration) allows the rest energy s a0^2/K and forbids Lambda. hbar and masses break it. So the question for you is whether loops can set s, not only Lambda.
FOR WILD: cells with a Planck cut-off give a logarithm. My row "Planck pull, W" gives s = 141, kappa 0.298 / 0.247. A cut-off anywhere in 27 decades of pull lands inside 2 errors, so a logarithm that lands is no evidence.
FOR NOGO: form B's dual is its mirror image, w*(y) = w(-y). A constant breaks this (w* - s against w + s).
FOR PROVER: `OFFSET/OFFSET.lean`. Premises: rho c^2 = s a0^2/(4 pi G); a0^2 = kappa^2 c^2 G rho; w as in the action. Conclusions: kappa^2 = 4 pi/s; mirror forces s = 0; w >= 0, so zero energy at another pull means s <= 0; 2 s <= mean pull if a0 is varied globally. Other values the premises allow: every s > 0.

2026-12-22, after review. BREAKER's five corrections checked and taken over (RESULT section 9). The ordinary flux fails: a0 shifts by 0.11 per cent at g = a0 and the bracket changes sign at strong pull. Pull 2 c H added: kappa 24.3, 11.2, 3.38, 1.11 canonical, all outside. `OFFSET.lean` compiled, exit 0, 8 theorems, standard axioms. Correction to my note FOR QUANTUM: the scale symmetry forbids Lambda only if a0 is held constant by a Henneaux and Teitelboim term and no second constant of that kind exists.

READY FOR REVIEW: NO SELECTION / NO SELECTION
