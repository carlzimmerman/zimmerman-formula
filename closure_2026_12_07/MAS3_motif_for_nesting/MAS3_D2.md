# MAS3 departure D2 (POST RESULT): the guarded motifs at lambda 0.03 (committed alone, before any D2 number)

Carl, 2026-12-08, in chat: "Yes, run it" (to: freeze and run the lambda 0.03 check on the two guarded motifs).
Not blind. Known before writing this: every MAS3 number in RESULT.md, including the D1 word NO FASTER MOTIF FOUND
(lambda 0.1; k 5 steps +0.6849 / +0.6095, k 3 +0.6749 / +0.6187), and the frozen N 8 motif's lambda 0.03 beside-rows
(A 1.7374 / 2.3745 / 3.0241, steps +0.6372 / +0.6496), which is why this question exists. MAS2's best lambda 0.03 steps
were +0.59 / +0.61. Law, engine and hierarchy as MAS3 (unscreened, isolated). Kappa = 1/2 FITTED. Adopts nothing.
D2 changes no earlier word: the frozen word stays NOT EVALUABLE and the D1 word stays NO FASTER MOTIF FOUND (lambda 0.1).

## What is graded
- The two D1 overall best motifs, exactly as saved: `mas3_d1_k5.json` search["5|8"] and `mas3_d1_k3.json`
  search["3|8"] (positions and masses read, not re-searched). No new search.
- Each at lambda 0.03, depths 1, 2, 3, with MAS2 D3's full peak search (`M.graded`), Q4 and Q7 as frozen.
- Depth 3 is run whatever the first step reads (the word needs both steps; the depth-3 number is wanted beside).

## Words (per motif, the frozen 0.64 line on both lambda 0.03 steps)
- **FASTER AT LAMBDA 0.03**: steps 1->2 and 2->3 both >= 0.64.
- **NOT FASTER AT LAMBDA 0.03**: otherwise.
- **NOT EVALUABLE**: K2 fails on its depth-2 row, or Q4 / Q7 fail on any graded row.
- **D2 word**: the two motifs agree -> that word; they differ -> DEPENDS ON THE GUARD, both shown.
Beside: A(3), A_out(3), levels for 10 a0 at the second step's gain.

## Controls
- K2 (as frozen): the member-picture proxy at lambda 0.03 depth 2 against the graded depth-2 A, |A - P| <= 0.02.
- K4 (the guard still holds): every member's nearest neighbour in the lambda 0.03 depth-1, 2 and 3 configurations
  is >= that motif's guard k (5 or 3) eps; printed. If it fails, that motif's word is NOT EVALUABLE.
- K5 (engine): depth 1 does not depend on lambda; the lambda 0.03 depth-1 A must equal D1's saved A1 (1.7432 / 1.7410)
  within 0.0005, else GRADER FAILED and exit 1.
- Mutant (`--mutant`, separate outputs `mas3_d2_MUTATE.*`): the line applied to the frozen N 8 motif's saved lambda 0.03
  steps (+0.6372 / +0.6496) with its K2 failure (0.1759) ignored must read FASTER; the script then checks that the true
  rule (K2 enforced) reads NOT EVALUABLE for it, and exits 1 if the two agree (they must differ).

## By-hand expectation (before any D2 number)
Lambda 0.03 lifts both steps by about 0.03-0.08 over lambda 0.1 (MAS2: +0.07; the frozen N 8 motif: +0.08). From
+0.68 / +0.61 that gives about +0.72 / +0.66: FASTER AT LAMBDA 0.03 for both motifs is a little better than even
(about 60 %). Low confidence.

## Lean
`decide` on integer instances (x 1000) of each motif's two steps against 640; a MUTATE file that must fail.

## Compute
Two processes, one per motif, 2 workers each (4 in all); each depth-3 row about 6-9 h. Checkpointed after every row in
`mas3_d2_k5.json` / `mas3_d2_k3.json`; a rerun resumes.

## Not covered
Other lambdas; a search at lambda 0.03 (the motifs were tuned at lambda 0.1); depth beyond 3; screening; external fields.
