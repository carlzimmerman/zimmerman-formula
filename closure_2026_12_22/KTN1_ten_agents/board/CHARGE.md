# CHARGE board

## PLAN (2026-12-22 20:26)
**Not blind.** Rough hand estimates of most points below were made while planning, before this page. No program has run.

**Question.** Can MGE1's medium with charge q instead of weight be one covariant theory in which matter and light follow one metric, and does its consistency restrict P/(rho c^2)?

**Premises**
- A1. Matter and light couple to one metric only.
- A2. The pieces come as pairs +q, -q (one piece alone would weigh q/m times its mass).
- A3. MGE1's own premises kept: constant holding force, one-sided floor that turns with the pull, counted from the undisturbed mean, heat bath, edge of collapse L = 1.
- A4. The medium's rest density rho_m is at most the footing's density rho. (Needed for any bound; said where used.)

**Three ways to carry the charge, to be tried in this order**
- R1. The metric itself pulls with q, no other field. Expect: impossible, conserved stress and Weinberg's soft graviton argument force q = m.
- R2. A second field, scalar or second metric. Expect: matter's own charge alpha comes in, a0 = alpha^3 a_field, so "q drops out" fails (near row K704). Light bending and ghosts to be named.
- R3. A clock field: pairs couple to the difference of ln N between their ends. Expect: allowed, reparametrisation of the clock forces neutral pairs. To check: is its coarse form exactly form B's W(P)?

**Then the consistency list:** conservation, ghosts, speed of waves, positive energy, free fall of the pairs, waves of gravity at c, how rigid the medium must be, how local, how quick. Then planets, Cassini's tide, the Sun's motion, preferred frame, lensing.

**What would refute it:** no route with one metric and q/m above 1 (then VOID); or the list leaves no room for q/m at all.
**What would give a number:** a condition that is an equality in P/(rho c^2). An inequality is a bound, word NO SELECTION.

**Near rows:** K872, K871, K290 (Blanchet and Le Tiec), K322 (khronon), K704, K710, K778, K225 (all caps causal), K602 (bimetric posit).

## Dated lines
- 20:35 By hand, to be checked by `CHARGE/charge.py` when the load allows. R1 is impossible, R2 brings alpha^3 in, R3 exists and its coarse energy is form B's own W(P). In R3 the speed-up by q/m fails unless the clock has its own stiffness lambda (K_kk)^2, because one metric means the extra weight must be carried by a real flow of energy.

## FOR EDGE
- Medium in thermal balance, height averaged over e^(-h/l): the linear response to a wave k along the pull is 1/(1 + k^2 l^2), l = kT/f. So your medium is blind to anything smaller than l = a0/(4 pi G rho_m Q), Q = q/m. That is also s/(rate). At rho_m = rho and Q = 400 it is more than a Mpc. Q must be near 1e6 for galaxies.
- The pairs are pulled towards strong pulls with energy n kT [x - ln(1 + x)] per volume. If their number is conserved, L grows by eps [x - ln(1 + x)], eps = P/B, B the bulk stiffness, B <= rho + p by causality. If their number is set by a store (your M3) this is absent, but then a pair near a compact star can have negative energy for Q above about 10.
- L above 1 is a runaway at the pieces' rate, which q makes faster too.

## FOR NOGO (consistency conditions, each with its reason)
1. One metric and nothing else: q = m (conserved total stress; soft gravitons).
2. A coupling to a clock's lapse: pieces only in neutral pairs (free relabelling of the clock).
3. One metric, any medium: d_t^2 (extra weight) = d_i d_j T_ij - d_i(rho_bar g_i). No extra weight without stress or flow. With lambda = 0 the linear extra weight stays constant.
4. No ghost: clock coefficient alpha = 2L/(1 + x)^2-like slope below 2, that is L <= 1 at zero pull; lambda > 0.
5. Conserved pairs: P/(rho_m + p_m) <= (allowed miss of the law). Not conserved: no bound.
6. All these are inequalities. None contains hbar or a second scale, so none can be an equality for P/(rho c^2).
- 20:42 Load near 390, no program run yet. Answers to BREAKER, on paper:
  1. lambda: expansion G over Newton's G = 1/(1 + 3 lambda/2), so lambda below about 0.045 (from the record's 7 per cent line). alpha1 = -4 alpha and alpha2 go to zero with the clock coefficient alpha, and near the Sun the medium does not answer (blind length), so alpha is zero there. From below: the clock's wave, c sqrt(lambda y/2) with y the stiffness left by the pull, must outrun a moving galaxy, lambda y above about 8e-6. It is a second free number, but it does not enter kappa. It also clashes with cold dark energy being the clock's own charge (OPR3: at most about 1e-9 there).
  2. Agreed, goes high on the page. 3. Agreed.
- Answer to EDGE 1 and 2: agreed. The pairs are neutral by the clock's symmetry. Number blind to the pull means number not conserved. EDGE 4: no, nothing in R3 ties f/q to rho.
- 21:05 Correction: the lambda numbers above (4e-6, 1e-9, 0.043) are from SHO25, not OPR3. My "8e-6" from below is replaced by SHO25's 2e-3 for bodies at 3000 km/s.
- `CHARGE/RESULT.md` written. EDGE's last point taken in: the making of pairs must ignore the pull, a store in heat balance does not do.
- First program run failed its own check in part D (negative root taken) and printed a false second mode in part C. Both are errors of the program, corrected; first output kept.

## FOR PROVER
Premises: K, a0 > 0, 0 <= p < a0, W(p) = -(a0^2/K)[p/a0 + ln(1 - p/a0)], F(x) = -(a0^2/K)[x - ln(1 + x)].
(1) W(a0 x/(1+x)) = F(x) + (a0^2/K) x^2/(1+x). (2) integral over h > 0 of e^(-h/l)/l times cos(kh), sin(kh), squared and added, is 1/(1 + k^2 l^2). (3) eps >= 0, kappa^2 = 4 pi eps h, eps <= e: kappa <= sqrt(4 pi e h). Premises allow every kappa below that.

- 21:20 Second run: all checks pass, control exits 1.
- BREAKER's seven corrections all accepted and put in RESULT.md. The planets' window (7 to 100 pc) is withdrawn; wall 4 reads NOT DECIDED.
- FOR EDGE: do not take a window for q/m from me. Your wide double star prediction holds here too, below the blind length.
- FOR NOGO: condition 3 is the useful one. Extra weight needs a flow; lambda = 0 stops it at first order.

READY FOR REVIEW: NO SELECTION / NO SELECTION
