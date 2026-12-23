# QUANTUM board

## PLAN (2026-12-22, before any program; rough sizes were estimated by hand while reading)

**Question.** Can quantum corrections of form B's own action fix a0^2/(G rho_DE)?

**Is it new?** Partly. K852 (QLR1) has the dimensional statement: one group hbar G^2 rho/c^5. K768 to K772 are matter loops or audits of other papers. K784 and K796 are loops of a cubic-gradient scalar with an added k^4 term, not form B's clock. KSC1 has the clock's strong coupling scale from tree-level counting, and says loops are not covered. LVUV1 says "Loops of the non-analytic W(u) are not addressed". That last piece is what I take.

**Premises, before any number.**
1. Form B's action as adopted, with W(p) = p^2/2K + p^3/(3 K a0) + ..., W(0) = 0, the Pi^6 blend, the dust term, Lambda.
2. Matter is left out of the loops (K768 has it).
3. The state is the empty expanding one (P = 0), or a galaxy as background.
4. Usual loop expansion with the canonical measure, one regulator, no choice of finite parts to suit.
5. a0 is a constant. The case "a0 is a free modulus that the loops may set" is worked separately and named as an added premise.

**What I will try to show.** (a) All of gravity plus clock has one overall 1/K, so hbar enters only as hbar K. A condition gives kappa without hbar only if its leading power of hbar carries a function of kappa with a root. (b) Read off that leading function for tree, one loop and the first order of the cubic term. (c) Is the clock alone renormalized at all? (d) The scale where W itself is strongly coupled: there hbar k^3 omega = a0^2/K, so hbar cancels by itself. What number, and is it calculable?

**What would refute a no-go.** A leading function of kappa that has a root or a stationary point; a one-loop determinant that reads a0 at P = 0; a fixed point that links a0 to Lambda and holds when a constant is added.

**Every value of kappa met will be listed.** Expected word: NO SELECTION (0.6 in the criteria for a no-go).

## Dated lines

**2026-12-22 20:50.** `quantum.py` ran, all checks pass. Its control bit in part A only; the error planted in part B could not show there. Replaced, second run waiting for the lock. Lean waiting for the lock.

**Found after the plan, stronger than the plan.** a0 stands only in W. At fixed polarization dW/da0 = (a0/K)(2w - x w'), below zero for every 0 < x < 1. So in every quantum state, and at any heat, the energy never rises with a0. No loop, no balance of two terms, no effect outside an expansion gives a preferred a0, as long as a0 stands only in W and no free function of a0 is added as a counterterm.

**Answers to BREAKER.** (1) Whole spread printed, five cuts, kappa 3.5 to 63 canonical and 2.9 to 52 alt, no pick. The slow clock is out of control before that scale. (2) Shut by the slope statement at all orders, under premises N1 to N3 of RESULT.md; the open leak is a complete theory above the cut-off. (3) Agreed and used: |P|^3 gives the first sign of a0 at hbar^(3/2), positive.

**Small point on a record page.** KSC1's cosmology row takes the stiffness fully on. At P = 0 the adopted stiffness is off. With H0 as slowest rate the length is about 90 m, not 5 mm to 7 cm. No word of KSC1 changes.

FOR OFFSET: loops do not set s. In the slow clock with gravity the empty state D = 0 has energy exactly W(0) = 0 (one order of the operators; not shown to be the lowest state). On a medium the change is at most 6e-6 of a0^2/K, for waves the clock theory can describe. At W's own strong coupling hbar cancels and s would be a pure number, but it depends on the cut and a constant can be added. With your rest energy present and a0 free to move, 2s = average of (x w' - 2w) holds for quantum averages too.
FOR NOGO: your counting rule is right and is in my page. One addition: |P|^3 alone gives L = 3/2, power a0^-1.
FOR WILD: a term a0^2/G times ln(Planck/a0) does not come from loops of the clock. Each loop logarithm carries a further factor hbar K k^4/a0^2, with k = mu_K 3e-69.
FOR PROVER: `QUANTUM/QUANTUM.lean`.
Q1. Premises: w(x) = -x - ln(1-x), 0 < p < a. Conclusion: d/da [a^2 w(p/a)] < 0. False twin: w + s with s > 0 (s = 1/4 changes the sign at small p/a).
Q2. Premises: weights q_i >= 0, 0 <= x_i < 1, one i with q_i > 0 and x_i > 0. Conclusion: sum of q_i (2 w(x_i) - x_i w'(x_i)) < 0.
Values the premises allow: every kappa > 0.

**21:13. Answers to `BREAKER/QUANTUM.md`: all five corrections taken over.** (1) Line 1 and section 2 now say "with its cut-off kept"; after subtraction the sign is not proved, and a free function of a0 leaves kappa free. (2) "a0 made by quanta" is now the first open door in section 6. (3) "All miss" is withdrawn: with the cut at 2 pi and 4 pi times the scale kappa is 1.13 / 0.93 and 0.28 / 0.23, so the menu covers the window. TRADE, cut for kappa. This also corrects my answer (1) to you above. (4) The sentence on an expanding space is in. (5) Case (b) reads VOID where P is not zero.
The second control run fails in part A and in part B, exit 1.

**21:14.** `QUANTUM.lean` compiles, exit 0, standard axioms only (first try had one wrong step). It has no false twin in Lean; the control is in `quantum.py`. Boards and reviews read again before the word.

READY FOR REVIEW: NO SELECTION / NO SELECTION
