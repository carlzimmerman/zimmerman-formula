# MAS2: does the law's extra acceleration grow with more masses or with structure nested across scales? (criteria, frozen before any number)

Owner, 2026-12-07, in chat: "yes queue the multi-mass lane after MAS1". MAS1 (result 7140992589 local, 1bab1d43ea
origin) found A_max 1.775 a0 isolated (6 masses) and 1.73 / 1.84 a0 in the Galaxy's field, CAPPED, on one grid
spanning ~1:60, and named the open case: more masses, and structure across many decades of scale, where the extra
field could grow slowly (about as the log of the range). Kappa = 1/2 FITTED. Footings never pooled. Adopts nothing.

Not blind: I know every MAS1 number. No MAS2 number has been computed.

## Law and figure of merit (as MAS1)
QUMOND, nu(y) = 1/2 + sqrt(1/4 + 1/y), UNSCREENED; isolated (E0) only. A = max over space of |g - g_N| / a0. In a0
units A is the same on both footings (MAS1 K5, 1.4e-14), so one number serves both; m/s^2 printed per footing.
The source field is < a0 pointwise (MAS1's proof); A > 1 comes from geometry only.

## Part A: more masses, one scale (MAS1 D1's engine v2, unchanged, imported read-only)
N in {2, 4, 8, 16, 32} point masses in the unit ball, eps 0.05, s = G M / (a0 R^2) = 1e4 (saturated regime: every
MAS1 family is within 0.01 of its top there) and, separately, s log-uniform in [1e-2, 1e4]. Per N and per s rule: 200
random draws on 64^3 (L = 4), hill-climb the best 5 for 40 steps (MAS1's moves), best re-evaluated at n = 96 / 128 /
160. Seed 20261208.
- Word A: SATURATES if A(32) - A(8) <= 0.10 (with the 160 values); GROWS WITH N otherwise.
- Guard: grid ladder |A(160) - A(128)| <= 0.03 per N, else that N is NOT EVALUABLE.

## Part B: structure nested across scales (new engine: direct quadrature, no grid)
The curl-free part of F at a point x is evaluated directly:
  P F(x) = F(x) / 3 + PV integral of [F(y) - 3 (F(y).n) n] / (4 pi r^3) d^3y,  n = (x - y) / r, r = |x - y|,
on logarithmic shells in r (20 per decade, from 1e-3 of the smallest member spacing to 1e3 of the largest size) times
a Fibonacci sphere of 2,000 directions per shell, after removing each member's own near field and the monopole
analytically exactly as MAS1's engine v2 (curl-free parts, added back at x). The peak is found from candidate points
around the members of the deepest level (each member's nearest-neighbour distance d_j: points at 0.5, 1 and 2 d_j in
26 directions), the best 10 refined by Nelder-Mead.
Hierarchies (motif m, scale ratio lambda, depth D in {1, 2, 3}): level 1 is the motif at size 1; at each further level
every member is replaced by a copy of the motif scaled by lambda (same total mass split equally). Motifs: MAS1's E0
best 6-mass configuration (from `mas1_d1.json`, its positions and mass ratios), the equal pair, and the 64-point ring
reduced to 8 points. lambda in {0.1, 0.03}. eps_j = 0.05 x the member's own level size. s = 1e4 at level 1.
Dynamic range at D = 3: 1e2 (lambda 0.1) to 1e3 (0.03) beyond the motif's own ~1:20.
- Word B (per motif and lambda): GROWS PER LEVEL if A(D) - A(D - 1) >= 0.10 at both steps; SATURATES if
  A(3) - A(1) <= 0.10; otherwise SLOW GROWTH. Beside each: the slope per decade of range.

## Overall word (MAS1's lines, on the largest A in Parts A and B)
A_max <= 2: CAPPED AT ORDER a0; 2 < A_max <= 10: SHAPE-AMPLIFIED, MODEST; > 10: SHAPE-AMPLIFIED, LARGE.

## Controls (must pass before the words they guard are read)
- Q1 (guards B) analytic: the quadrature on a lone Plummer mass (s 1e4, eps 0.05) at r = 0.3 returns F(r) (curl-free)
  to 1e-3 a0, with the member subtraction switched OFF (so the quadrature does the whole job).
- Q2 (guards B) Kuzmin disc (MAS1's K2 set-up, subtraction off): at |z| >= 0.3, within 1e-2 a0.
- Q3 (guards B) cross-engine: the quadrature at MAS1's E0 best configuration reproduces MAS1 D1's A at n = 160
  (1.775) within 0.03, peak found by this lane's peak search.
- Q4 (guards B) quadrature ladder: 40 shells per decade and 8,000 directions change every Part B A by <= 0.01.
- Q5 (guards A) the grid ladder above.
A failed control -> GRADER FAILED for the part it guards.

## Mutation (separate outputs mas2_MUTATE.*)
Kernel [F + 3 (F.n) n] in place of [F - 3 (F.n) n]: Q1 must FAIL.

## By-hand expectation (before any number)
Part A: SATURATES near 1.8 to 2.0. Part B: SLOW GROWTH, +0.05 to +0.15 per level, A(3) under 2.3. Overall: CAPPED or
just into MODEST. Low confidence on Part B.

## Lean
`decide` on integer instances (x1000) of the printed A values against the word lines; a MUTATE file that must fail.

## Not covered (stated)
External field cases (MAS1 shows they move A by < 0.07); depth beyond 3; continuous fractal distributions; the
screened theory (zero in the Solar System); time dependence; tidal anomalies.
