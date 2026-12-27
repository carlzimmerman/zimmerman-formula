# SPS4 frozen criteria: can the action be changed so that calm cold dark energy ignores the host's stirred halo, and at what price?

2026-12-27, on Carl's request. Written and committed alone, before any script of this lane is run. Theory lane, symbolic only. Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled. Cold dark energy, never a particle.

## Starting point

SPS1's action (closure_2026_12_27/SPS1_splash_action_calm_to_stirred): calm polarisation Pi couples to the TOTAL potential Phi. Lone galaxy = law, core = Newton, edge safe for gas, switch S = S(Q) reads only the cold fluid. Weakness (its D12): outside a host's splashback radius the calm fluid answers the host's whole mass, stirred halo included; at large radius the pull is about sqrt(1 + 5.41) = 2.53 times the law from ordinary matter alone.

Goal here: the calm response must read ordinary matter (and perhaps calm itself), never the stirred halo, and SPS1's good results must stay.

## Candidates

- **a1 (QUMOND type).** Pi answers Psi, the Newtonian potential of ordinary matter alone, carried by an auxiliary field (cross term in the action, as in Milgrom's QUMOND). Ordinary matter feels a Newtonian potential of everything plus the calm mass.
- **a2 (AQUAL type).** Pi answers a potential sourced by ordinary matter plus calm, not stirred.
- **a3 (any other bilinear field structure found while planning).** A second long-range potential under which calm and stirred carry charges of opposite sign, chosen so that between calm and stirred its pull cancels gravity. To be worked as a candidate in its own right.
- **b (screening by S or by the stirred fluid's Q).** Pi answers the total potential, with a local factor of S, Q or local densities at the calm point.
- **c (any form where calm ignores stirred).** Including a set of field equations with no action: calm ignores stirred, stirred feels calm.
- **General check G.** For any static action in which every species couples linearly to a set of potentials with a constant field metric K (couplings: ordinary matter b, stirred s, calm c, with Pi entering as -Pi . grad(c . phi)), the pull between species i and j is G times <q_i, q_j> in the inner product K^-1. Work out what "calm ignores stirred" (<c, s> = 0) demands of this inner product, and whether K can be positive (healthy) at the same time. This covers a1, a2, a3 in one statement.

## Items, with PASS / FAIL lines (each candidate)

R1. Action and field equations, Euler-Lagrange by SymPy against the equations written by hand. PASS if they agree identically; FAIL if they differ or no action exists (then say so).
R2. Lone galaxy (S = 1, no stirred), round, at rest: v^4 = G M_b a0 at weak pull and mu(g/a0) g = g_N (simple mu), M_b ordinary matter alone. PASS / FAIL by SymPy.
R3. Halo core (S = 0): ordinary matter and light feel plain Newton of ordinary + stirred matter, no law. PASS / FAIL.
R4. Host outskirts (round host, S = 0 inside r_sp, 1 outside): the pull on ordinary matter is Newton of all mass plus the law's extra from the host's ORDINARY matter only. PASS if SymPy shows the extra does not depend on the stirred mass M_s; FAIL otherwise. Numbers beside it (no vote): ratio to the law from ordinary matter alone and to SPS1, at r_sp, 2 r_sp and 5 Mpc for hosts of 1e12 to 1e15 Msun (SPS1's table), and the large-radius limit.
R5. Edge on gas: no force on ordinary matter except the gradient of the potential it feels, and in round systems that potential is monotone. EDGE OK if both shown (as SPS1); otherwise LOST.
R6. Edge on the cold fluid: the switch force over gravity at an edge of width w (SPS1: r/(2w)). Reported, no vote.
R7. Positivity of calm density where S falls outward (SPS1: no faster than 1/r). Reported.
R8. Health: field metric positive or indefinite; small oscillations of Pi (sign of omega^2); kinetic sign; strong coupling as S -> 0. Word per item OK / PROBLEM / OPEN. An indefinite field metric is a PROBLEM (ghost in any relativistic completion is expected).
R9. Equivalence principle: the table of who pulls whom (ordinary, stirred, calm) with strengths. Word KEPT if ordinary matter, stirred and calm all fall alike in every field; BROKEN otherwise, with where.
R10. Newton's third law and momentum: is the pull of A on B equal and opposite to that of B on A for every pair? PASS / FAIL.
R11. Locality: PASS if the field equations are local differential equations.
R12. G2: which outside field enters the law for wide pairs near the Sun (TTG1 D8: the ordinary pull, 1.262 to 1.541e-10 m/s^2 in the record's five Milky Way models, is where TTG1 found G2 fails). Reported, no vote; G2 is not run here.
R13. Satellite wall (HPS1, CLR1 addendum 6): does any stirred satellite now fall differently from its own stars? Word REOPENS (named place, size by hand) / NO / OPEN.

## Words per candidate

- WORKS: R1 to R5, R10, R11 PASS, no PROBLEM in R8, R9 KEPT, R13 NO.
- WORKS AT A PRICE: R1 to R5, R10, R11 PASS, but R8 has a PROBLEM, or R9 BROKEN, or R13 REOPENS. The price is stated in plain words.
- FAILS: any of R1 to R5, R10, R11 fails.

## Overall verdict line (fixed now)

- REWORK FOUND: at least one candidate WORKS.
- FOUND AT A PRICE: none WORKS, at least one WORKS AT A PRICE.
- NO WORKING REWORK: every candidate FAILS.
- FRAGILE where a word hangs on a choice made by hand (named).

Expectation written before any script (from planning by hand): b fails (outside the edge a local quantity cannot tell ordinary from stirred mass); c without an action fails R10; G is expected to show that a healthy K with <c, s> = 0 needs ordinary and stirred matter to pull alike-but-not-quite (a stirred-stirred extra pull eps > 0) and a strong calm self-pull; a1 is expected to need an indefinite K. Reciprocity is expected to force "stirred ignores calm" whenever "calm ignores stirred". Expected overall: FOUND AT A PRICE. These expectations do not set any word.

## Checks

All derivations in SymPy scripts in this folder with saved outputs. Mutation run: restore the total-potential coupling (calm charge equal to ordinary charge); the outskirts check R4 and the "calm ignores stirred" check must then fail. Mutation outputs in files whose names differ from the main outputs even ignoring case. Caches removed before reruns.

## Lean

A section "Statements for Lean" in RESULT.md. If the pinned setup (fable_independent_2026/lean_2026, as SPS2's build.sh) works: prove at least (i) the calm response to a purely stirred source is zero when <c, s> = 0, and reciprocity; (ii) the price inequality of G; (iii) lone-galaxy and core limits; (iv) no double counting outside the edge; (v) no local screening (b). No sorry, #print axioms saved, at least four altered statements refused, build folders removed.

## Not done

No data, no simulation, no shear test (that needs its own lane; SPS3 tests SPS1). No number fitted. Nothing joins the record; adoption is Carl's call.
