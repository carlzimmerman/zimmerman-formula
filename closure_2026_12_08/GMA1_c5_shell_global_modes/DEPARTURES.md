# GMA1 departures from the frozen criteria (origin 33f070195d)

All dated 2026-12-08. None changes a threshold, a line or a word.

**D1. Control cells at N_w = 200 only for l = 0** (written after the first K1 cells printed, before any C5 number).
A 2,200-point cell takes about 70 s per regulator value on the loaded machine. K1 and K2 run at N_w = 100 for every
l, footing and eps in {0.1, 3}, and at N_w = 200 for l = 0 (two K1 cells at l = 1 that finished before the change are
kept). The criteria name N_w = 100 and 200 for the grid without saying the controls need both; K3 is graded on the C5
(and MUT) cells, which run at both. The order of the run was changed to C5, MUT, K1, K2 so the primary cells come
first. The regulator sweep (1e-6, 1e-8, 1e-10) runs on C5; MUT, K1 and K2 use 1e-8 (K1 and K2 have no screened core,
so H is regular there).

**D2. K3 applied as frozen; the R_T reading printed beside** (written after the grid printed, before RESULT.md).
The first grader draft checked K3 on R_T only, which is narrower than the frozen sentence ("halving the step changes
R_T and Gamma_max by < 1 %"). It was corrected before any word was written down. K3 as frozen FAILS: R_T passes in
32/32 C5 cells, Gamma_max in 2/32, so both footings read NOT EVALUABLE as frozen. The GHOST reading, which rests only
on the K3-converged trial quotient R_T, is printed beside the word and is not the word.
