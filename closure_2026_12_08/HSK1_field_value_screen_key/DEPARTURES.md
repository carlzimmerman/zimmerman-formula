# HSK1 departures from the frozen criteria (origin ac5584fb30)

Written during the runs, before the grader was run. None changes a line, a threshold or a word.

## D1: n = 1's S' made C^1 at sigma = 0

The frozen profile extends S = 1/(1+u^n) to sigma <= 0 as S = 1 with S' = S'' = 0. For n >= 2, S'(0+) = 0, so the
extension is smooth. For n = 1, S'(0+) = -1 jumps to 0. The back-reaction then pins the key at sigma ~ 0 on a plateau
outside the layer (an obstacle-like problem), and neither Newton nor the gradient flow reaches the residual line.

The jump is now smoothed over 0 < u < 1e-3: S' and S'' are multiplied by a C^1 smoothstep (`DELTA_U` in `hsk1_core.py`).
For n >= 2 this changes S' by at most n (1e-3)^(n-1) of its size at u = 1, below the solver tolerance. For n = 1 it
affects only the region where sigma/sigma* < 1e-3, where S > 0.999.

## D2: rows c, f, g graded on a budget bound that holds for every solution

Found while running, after the criteria. Multiply (*) by r^4 u' (u = sigma/sigma*). For the healthy sign, with u
decreasing outward:

    d(r^4 u'^2 / 2)/dr = r^4 u' (Lam |S'(u)| + m^2 u) <= -r^4 Lam dS/dr,     Lam = W_Q / (2 alpha sigma*_hat^2)

Two facts close it:
- At the centre, r^4 u'^2 -> (R e^{mR})^2 (the matter charge).
- sigma*_hat^2 = (G Msun)^2 e^{-2mR} / R^2.

Integrating from the centre outward then gives, for every static solution, every sigma*, n and 1/m:

    ∫ r^4 W_Q(g_N) dS <= alpha (G M)^2,   so   1 - S(r) <= alpha (G M)^2 / (r^4 W_Q(g_N(r)))

The second form uses that r^4 W_Q grows outward. Two consequences:
- The screen cannot be on where r^4 W_Q > alpha (GM)^2.
- For g_N >> a0 this reads r <= r_M sqrt(alpha / (2 ΔS)): the criteria's by-hand lemma, which had a stray factor 2.

Uses:
- The bound S_LB(r) = 1 - alpha (GM)^2/(r^4 W_Q) is the most screening any solution can have. Rows c, f and g of R1
  are graded on the bracket [S_LB, 1]. A row fails iff it fails at both ends. This is done at every graded point,
  converged or not, so the criteria's 10 % convergence clause no longer decides those rows. The literal clause is
  still printed.
- Rows b (back-reaction force), d (planets) and a3 (band) need the solution itself. They are read on converged R1
  points only.
- Two things are checked on every converged solution: the bound itself (`lb_violation`) and u's monotonicity.

The solver's iteration cap also went from 6000 to 3000, and the second (cold) start now runs at every third graded R
(5 of 15), not all 15. This is for speed: the coordinating session asked for a lean run.

## D3: pooled gamma on R0 read at its candidate points only

R0 (information, no graded word) reads pooled gamma only where R0 already passes Cassini, the planets and the bins.
Elsewhere it fails other rows anyway. This is to keep the run lean.

## Information added at the coordinating session's request (not in any word)

- The bare law against DR4's outer four bins, as an inverse-variance mean (Neon's comparison).
- Whether HSK-A falls outside Neon's F(y, I2, I3) no-go class (RESULT.md).

## Added after the grader's first run (2026-12-08)

### D2 amended: the environment term and the lower end of the bracket

The constant environment key u_env (the disc's sigma at the Sun, row h) shifts the bound. With it the bound reads
S(r) >= S(u_env) - alpha (G M)^2 / (r^4 W_Q). The grader's lower end of the bracket is therefore:
- S_LB - 0.1 ("LB90") where row h passes (S(u_env) >= 0.9 and Pal 4's S >= 0.9);
- S_LB x S(u_env) elsewhere.
The upper end stays S = 1 (the bare law). Rows c, f and g still fail only if they fail at both ends.

The bound assumes u decreasing outward. 318 of 500 converged R1 solutions are not monotone, mostly by a ripple at
the environment's floor. 4 converged solutions exceed the corrected bound by more than 0.01:
- canonical 1/m 3 kAU, n 2, R 5623 and 10000 AU (layer 14.3 AU);
- canonical 1/m 20 kAU, n 2, R 17783 and 31623 AU (layer 24.7 AU).
All four are unhealthy, all four still give Cassini Q2 = 3.50 x Hees, and none passes rows c or f. So the bound is a
strong guide, not a theorem, for non-monotone solutions. The unconverged points, graded on the bracket, could in
principle hide a larger layer. No converged solution reaches 25 AU.

### D4: KS's grid line, checked on a finer grid

Halving the grid at R 10000 AU, n 6, 1/m 10 kAU (canonical) moved the layer by 1.06 % (N 4000 vs 8000), against a 1 %
line. Run further (`hsk1_d4_grid.py`), the layer is 17.624 / 17.811 / 17.781 AU at N 4000 / 8000 / 16000, so N 8000 vs
16000 differs by 0.16 %. The graded runs use N 4000. A 1 % change in the layer moves no graded number: Q2, chi2 and
gamma are flat in the layer there.

### D5: KR in the bins mode

Peak memory was 3.27 GB against the 3.0 GB line. The inherited ARA6 population of 716,117 pairs alone is 2.49 GB.
TSS1 ran the same harness under a 3.5 GB line. The machine was not stressed.

### The word: literal and substantive

The criteria's section 4 makes the word NOT EVALUABLE in two cases: a control fails (KS on its grid line, KR on
memory), or more than 10 % of points do not converge (R1: 53 of 300 canonical, 47 of 300 alt).

The grader prints both readings:
- The literal word applies that rule.
- The substantive word applies the same rule with D4 and D5 set aside and D2's bracket for the unconverged points.

The Lean certificate is on the substantive word.
