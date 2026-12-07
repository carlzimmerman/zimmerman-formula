# MAS2 D1: departures from the frozen criteria (POST RESULT; committed alone before any D1 number)

Criteria `MAS2_CRITERIA.md` (4b64df32cc) stay unedited. Everything below was written after the frozen run and two
diagnosis scripts, all listed here with what they showed. Kappa = 1/2 FITTED. Footings never pooled (A in a0 units is
the same on both). Adopts nothing.

## What the frozen run gave (seen)
- Part A (grid engine v2): s1e4 **SATURATES** (A(32) - A(8) = -0.0073; Q5 fails at N 4 and 16, passes at 8 and 32);
  slog **NOT EVALUABLE** (Q5 fails at N 32). Grid values 1.66 to 1.77.
- Part B (quadrature): Q1 3.64e-5 PASS, Q2 1.70e-3 PASS, **Q3 FAIL** (quadrature 2.3307 against the grid's 1.7748), so
  Part B is **GRADER FAILED** by the frozen rule. Rows printed anyway: pair lambda 0.1 1.3386 / 1.6527 / 1.9646 and
  lambda 0.03 1.3386 / 1.6704 / 2.0017 (both GROWS PER LEVEL), Q4 <= 0.0002; mas1best D1 2.3386, D2 2.2152 (lambda
  0.1) / 2.2827 (0.03); ring8 D1 1.5877.
- The mas1best and ring8 jobs were **stopped at 20:59 UTC** before depth 3 (projected 10 to 35 more hours each at the
  frozen settings; the grader had already failed). Their rows are in `run_mas2_B_*.txt`.

## Diagnosis (seen; `mas2_diag_core.*`, `mas2_diag_probe.*`)
1. Q3's peak sits 1.6e-5 from member 0's centre. Inner-cutoff ladder there: rmin 4e-4 **2.3613**, 1e-4 2.3175, 1e-5
   1.8918, 1e-6 **1.8484**, 1e-7 1.8480, 1e-8 1.8479 (frozen rule: rmin 6.65e-4, 2.3307). The 2.33 is a cutoff artefact.
2. Radial scan around member 0 with rmin 1e-6 (max over 150 directions per sphere): 1.849 at r 1e-4, smooth, 1.759 at
   r = eps = 0.05, 1.608 at 0.15; centre 1.848. The frozen-cutoff engine reads 1.46 at r <= 3e-4.
3. Quadrature (rmin 1e-6) against FFT engine v2 (n 160) at the same grid points (60 within 0.5 of member 0): eps 0.05
   max 0.035, 0.017 at points >= 2 eps from the centre; eps 0.15 max 0.061 (inside 2 eps), 0.011 outside.
4. Why the grid reads lower: where y >> 1 (almost everywhere near these bodies at s = 1e4) F is a0 times the unit
   vector of g_N. Near a member, at distances from the in-core null scale (~eps^3/m) up to a fraction of the spacing,
   the member's own F_j = -a0 r_hat, a pure gradient, so P F = F_j + C_j and the sup there is **a0 + |C_j|**,
   approached along a ray. The grid (spacing 0.05 = eps) catches it only where a grid point lies near the ray, so MAS1's
   1.775 is a lower bound for that configuration's sup (1.848). Q3 compared a sup with a grid maximum.
5. Member picture on the pair hierarchies (C_j from 6 points at 1 eps; frozen and refined cutoffs agree to 1e-4 at
   those points): 1 + |C| = 1.345 / 1.659 / 1.971 (lambda 0.1), 1.345 / 1.677 / 2.008 (0.03). The pair's growth is
   not a cutoff artefact.
6. Timing probe (seen): one point each at member 0 + 2 eps z_hat, lambda 0.1, equal top-level masses: mas1best D2
   0.82, D3 1.23; ring8 D2 1.565, D3 **1.974**. A fine (20 x 2000) evaluation at N 512 takes 24 s.

## Departures
- **D1a inner cutoff:** rmin = 1e-5 x the smallest eps_j (frozen: 1e-3 x the smallest member spacing). New control
  **Q7**: at every graded peak, rmin / 100 changes A by <= 0.01.
- **D1b Q3 replaced by Q3'** (pointwise, no sup against grid maximum): quadrature against FFT v2 (n 160, L 4) at 60
  random grid points within 0.5 of member 0 (seed 1) on (i) MAS1 E0 best, eps 0.05; (ii) the same with eps 0.15;
  (iii) Part A's s1e4 N 32 best. Line 0.03 at points >= 2 eps from every member centre. Points inside 2 eps printed
  beside, not graded (the grid spacing equals eps there). (i) and (ii) repeat diagnosis 3 and are known to pass.
- **D1c new control Q6** (an exact answer with the same structure as a member's centre): source
  F_t = a0 w(rho) (-rho_hat + z_hat x rho_hat), w = exp(-rho^2 / 0.3^2). The second term is divergence-free and
  decays, so P F_t = -a0 w rho_hat exactly. Quadrature with subtraction off and the D1 cutoff for eps 0.05 (rmin 5e-7),
  at d = 5e-6 (10 rmin), 1e-4, 1e-2, 0.1, 0.5 from the centre in 4 directions: max error <= 0.01. Beside, as
  information: d = 1e-6 (2 rmin, marginal) and 1e-7 (inside the cutoff, should fail).
- **D1d peak search:** candidates as frozen (0.5, 1, 2 x d_j, 26 directions) plus 1, 2, 5 eps_j around each member
  (26 directions). Screen on a 5 per decade x 150 quadrature, top 50 re-read on 10 x 300, Nelder-Mead (frozen
  settings) on 10 x 300 from the best 10. Graded A = the frozen fine quadrature (20 x 2000) read at the 10 end points
  and the best re-read candidate, the largest taken; where fine and 10 x 300 differ by > 0.01 at that point, a further
  Nelder-Mead on fine from it (maxiter 60). Frozen: screen on 10 x 300, Nelder-Mead on fine. Reason: cost at N 512.
  Parallel over 8 worker processes (one evaluation's shells split over them, the same arithmetic).
- **D1e exact symmetry:** candidates only around the subtree of top-level member 0 for ring8 (rotation by 45 degrees
  about z maps the hierarchy onto itself: copies are unrotated and the ring is 8-fold symmetric) and for the pair
  (mirror z -> -z). mas1best: every member.
- **D1f mas1best masses:** the frozen code set equal top-level masses for D >= 2, against the criteria ("its positions
  and mass ratios"; each member's mass split equally in its copy). D1 follows the criteria: level 1 keeps MAS1's ratios
  at every depth. The frozen mas1best D2 rows and the timing probe used equal masses.
- **D1g stable form:** f(y) = 1 / (sqrt(1/4 + 1/y) + 1/2), identical to sqrt(y^2/4 + y) - y/2, replaces the
  subtracted form at run time (that one loses every digit above y ~ 1e16, reached at depths 4 and 5).
- **D1h Part A re-read:** each Part A best configuration (chosen on the grid, as frozen) gets the D1 peak search.
  Word A re-read with the frozen line (A(32) - A(8) <= 0.10 -> SATURATES) on these values, guarded by Q4 and Q7 at
  each peak in place of Q5. The frozen grid words stand beside.
- **D1i information rows (not graded):** A_out = the sup over points >= 5 eps_j from every member centre (outside 94 %
  of each Plummer mass), best 5 by Nelder-Mead with the constraint; the member picture 1 + |C_j| at the peak's member;
  pair hierarchies at depth 4 and 5 (N 16, 32), beyond the frozen depth.

## Words (frozen lines, D1 values)
Word B per motif and lambda on A(1), A(2), A(3); Word A per rule; overall on the largest graded A of Parts A and B
(depth <= 3): <= 2 CAPPED AT ORDER a0, 2 to 10 SHAPE-AMPLIFIED, MODEST, > 10 LARGE. A failed Q3', Q6 or Q1/Q2 rerun
-> GRADER FAILED for Part B and the Part A re-read; a failed Q4 or Q7 -> that row NOT EVALUABLE.

## D1 mutant (separate outputs `mas2_d1_MUTATE.*`)
The frozen cutoff rule on MAS1 E0 best's search: Q7 must FAIL there (exit 1).

## By-hand expectation (post result, not blind)
Pair rows within 0.01 of the frozen pair rows. mas1best D1 near 1.85, not 2.34. ring8 D3 near 2.0. The overall word
sits at the 2.0 line, a knife edge between CAPPED and MODEST. Pair depth 4 and 5 about +0.3 a0 per level (near 2.3,
2.6). Mechanism expected: A ~ 1 + |C|, with C gaining a near-constant vector per level, because the unit field of g_N
has no scale and each level of a self-similar hierarchy adds the same; growth with the number of levels, not with N.

## Lean
As frozen: `decide` on integer instances (x 1000) of the D1 values against the word lines; a MUTATE file that fails.

## Not covered (stated)
As frozen, plus: the sup near a member is approached along a ray, not attained; Nelder-Mead estimates it from below.
In-core values depend on the softening only through the null scale eps^3 / m.
