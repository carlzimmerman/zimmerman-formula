# MAS3: which motif gains the most extra acceleration per level of nesting? (criteria, frozen before any MAS3 number)

Owner, 2026-12-07, in chat: "Yes, queue it" (to: a lane that searches for the motif with the largest gain per level).
MAS2 (result 11f9db4aa9 local, 69b52a166e origin) found every nested hierarchy GROWS PER LEVEL under the unscreened
law, best per-level gains +0.52 / +0.54 (MAS1's motif, lambda 0.1) and +0.59 / +0.61 (lambda 0.03), but its motifs were
never tuned for nesting. Kappa = 1/2 FITTED. A in a0 units is footing-free. Not blind: I know every MAS2 number.
Adopts nothing.

## Law, engine, hierarchy (as MAS2's D3, imported read-only)
QUMOND, nu(y) = 1/2 + sqrt(1/4 + 1/y), UNSCREENED, isolated. Direct quadrature (`mas2_d3.py` settings: cutoff 1e-7 x
smallest eps, search kept >= 1e-5 eps off member centres). Hierarchy as MAS2 D1f: level 1 is the motif (its positions
and mass ratios, centred on its centre of mass), each deeper level replaces every member by the motif scaled by lambda,
the member's mass split equally; eps_j = 0.05 x level size; total s = 1e4.

## Search (proxy, then graded)
- Proxy (the member picture, which matched every MAS2 D3 row to 0.007): for a configuration, P = 1 + max_j |C_j|,
  C_j = [P F(x_j + eps_j x_hat) + P F(x_j - eps_j x_hat)] / 2 (the member's own radial term cancels exactly), on the
  10 per decade x 300 quadrature. Objective: per-level gain g = P(depth 2) - P(depth 1), lambda 0.1.
- N in {3, 4, 6, 8}. Per N: 24 random motifs (positions uniform in the unit ball, mass ratios log-uniform in [0.1, 1]),
  seed 20261209; the best 3 hill-climbed for 30 steps (position moves sigma 0.1, mass moves sigma 0.15 dex, kept in the
  unit ball; accept if g rises). MAS1's motif (MAS2's best) is entered as one extra start at N 6.
- Graded: the best motif per N at depth 1 and 2 (lambda 0.1) with MAS2 D3's full peak search; the overall best motif
  (largest proxy g) at depth 1, 2, 3 for lambda 0.1 and 0.03.

## Words (on the overall best motif's graded rows)
Reference: MAS2's best per-level steps at lambda 0.1, +0.518 and +0.542.
- **FASTER MOTIF FOUND**: both graded steps at lambda 0.1 are >= 0.64 (reference + 0.10).
- **NO FASTER MOTIF FOUND**: otherwise.
Beside: its A(3) at both lambda; levels needed for 10 a0 if the per-level gain holds; A_out (>= 5 eps off every mass).

## Controls
- K1: the engine reproduces MAS2 D3's mas1best lambda 0.1 depth 2 (2.3691) within 0.005.
- K2: proxy vs graded: for every graded depth-2 row, |A - P| <= 0.02, else that row NOT EVALUABLE.
- Q4 (40 x 8000) and Q7 (cutoff / 100) at every graded peak, <= 0.01 each, else the row NOT EVALUABLE.
- A failed K1 -> GRADER FAILED.

## Mutation (separate outputs `mas3_MUTATE.*`)
Proxy computed with the difference instead of the mean, [P F(x+) - P F(x-)] / 2 (keeps the member's own term, not
C): on MAS1's motif at depth 2 it must FAIL K2 against MAS2's graded 2.3691 (|P - A| > 0.02) -> exit 1.

## By-hand expectation (before any number)
A modest gain: best per-level step 0.6 to 0.8 at lambda 0.1, so FASTER MOTIF FOUND is about even odds. Larger N should
help (more of the structure on one side of each member). Low confidence.

## Lean
`decide` on integer instances (x 1000) of the graded steps against the 640 line; a MUTATE file that must fail.

## Not covered (stated)
Motifs with more than 8 members; lambda other than 0.1 / 0.03 in the search; depth beyond 3; non-self-similar
hierarchies; the screened theory (zero in the Solar System); external fields.
