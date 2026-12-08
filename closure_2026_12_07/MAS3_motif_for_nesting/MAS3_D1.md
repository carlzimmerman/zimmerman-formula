# MAS3 departure D1 (POST RESULT): search only where the proxy is valid (committed alone, before any D1 number)

Not blind. Known before writing this: the frozen run's K1 (2.3691, PASS), the search (proxy g per N: +0.4787,
+0.5208, +0.5860, +0.6777), the per-N graded rows (steps +0.4812, +0.5219, +0.5937, +0.5533; K2 0.0047, 0.0011,
0.0012, **0.1759 FAIL** on N 8, the overall best), so the frozen word is NOT EVALUABLE. The frozen run's remaining
rows (the N 8 motif at depth 3, lambda 0.03 depth 2) are still running (`mas3_finish.py`, 3 workers, after a stop on a
machine-load request); they stand as frozen whatever D1 finds. Kappa = 1/2 FITTED. Adopts nothing.

## Why (diagnosis, `mas3_diag.py`, run_mas3_diag.txt)
- The N 8 best motif has a member pair 0.0765 apart = **1.53 eps** (eps = 0.05 x level size at every level); the
  N 3 / 4 / 6 bests' closest pairs are 7.87 / 12.78 / 4.89 eps, and their K2 passed (<= 0.005).
- The proxy's top member at depth 2 is member 36 (one of that pair): 2.4666. Its 3-axis member picture moves with
  the sampling radius, 2.7244 / 2.4852 / 2.2771 at r = 0.3 / 1 / 3 eps (axis spread 0.24 / 0.19 / 0.15), while
  member 63 (nearest neighbour 13 eps) reads 2.3170 / 2.2845 / 2.2314 (spread <= 0.07).
- MAS2 D3's peak search restricted to member 36 reads **2.1886** (Q4 0.0000, Q7 0.0001), below the graded 2.2906:
  the proxy failed, not the grader (the same search restricted to member 63 reproduces the graded row, 2.2908
  against 2.2906). The member picture needs C smooth across the +-eps samples; a neighbour inside
  2 eps breaks it, and the hill-climb walked into exactly that.

## The change (everything else as frozen in MAS3_CRITERIA.md)
- **Guard:** a motif is admitted only if, in its depth-1 and depth-2 configurations at lambda 0.1 (the two the proxy
  reads), every member's nearest neighbour is at least **k eps** away. Bracket, two separate searches, never pooled:
  **k = 5** (the record's "outside the matter" distance, A_out's rule) and **k = 3** (a looser end).
- Random starts: drawn as frozen (seed 20261209, one generator per k), redrawn until admitted. Climb steps that break
  the guard are rejected (they count as steps). MAS1's motif (at N 6) and each frozen best motif (at its own N) are
  entered as extra starts if admitted; which were admitted is printed.
- Graded as frozen: the best motif per N at depth 1 and 2, lambda 0.1, MAS2 D3's peak search; K2 on every depth-2 row.
- Depth 3 (lambda 0.1) of the overall best motif is graded **only if** its depth-1 to depth-2 graded step is >= 0.64
  (otherwise the word is already decided, since FASTER MOTIF FOUND needs both steps). Lambda 0.03 rows are not run in
  D1 (compute; stated). This trims the frozen plan's beside-rows, not its word.

## Words (per k, on that k's overall best motif, the frozen lines)
- FASTER MOTIF FOUND: both graded lambda 0.1 steps >= 0.64. NO FASTER MOTIF FOUND: otherwise. NOT EVALUABLE: K2 fails
  on its depth-2 row, or Q4 / Q7 fail on a graded row.
- **D1 word:** the two k agree -> that word; they differ -> DEPENDS ON THE GUARD, both shown. Beside: every per-N
  graded step at both k.

## Controls
- K1 carried: same engine, unchanged code; the frozen run reproduced 2.3691 to 4 decimals.
- K2, Q4, Q7 as frozen.
- K3 (the guard bites): the frozen N 8 best motif must be rejected at both k; if it is admitted, D1 exits 1.
- The unguarded search (k = 0) is the frozen run itself, where K2 failed (0.1759): that is the catch this departure
  answers; it is not rerun.

## By-hand expectation (before any D1 number)
Guarded best graded steps about 0.55 to 0.62 at lambda 0.1: NO FASTER MOTIF FOUND at both k is the likely word.
Low confidence; larger N may still find room at k = 3.

## Lean
`decide` on integer instances (x 1000) of each k's graded steps against 640 and of K3's separations against
3000 / 5000; the MUTATE file (the frozen N 8 pair admitted at k = 3) must fail.

## Compute
2 to 3 workers (the machine-load request of 2026-12-08 00:3x UTC), checkpointed after each (k, N) stage; a rerun
resumes from the saved stages.
