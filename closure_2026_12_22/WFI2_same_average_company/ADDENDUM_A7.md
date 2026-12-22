# WFI2 addendum A7 (post hoc): the random draws, and blue galaxies weighed on their own

2026-12-22. Committed before its own numbers, but **after** those of A6 at 2720, 2600 and 3000 (first draw) were read. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings never pooled.

**Why the draws.** The control of A6 changed nothing but the random numbers (more galaxies are loaded, so each gets another draw of "has a redshift") and A4's best chi-square went from 42.8 to 32.8. A word that sits near a line may be a word of the draw. The change at 2720 favours the law in WFI2's main test, so it is tried hard here.

**Why blue on its own.** At 2720 the simulation gives a galaxy of the same star mass a lighter halo, and red galaxies on the sky now read 1.22 +- 0.07 of its pull (as observed). All blue numbers of WFI2 are measured from the red curve. If the red curve of the simulation is no longer the sky's, "blue needs N star masses" measured from it is not what blue galaxies need.

**Part 1, draws.** Five more draws (seeds 2 to 6 for "has a redshift" and the growth rank) of WFI2's main program, A4, the law through A4's numbers, A3 and WFI3 at 2720; five more of WFI3's second program. Reading: a word that is the same in all six stands; if not, "HANGS ON THE DRAW" is added and the word is the one of the median (of x with the median error; for A4 of the best chi-square). The spread of x over draws is added in squares to its error.

**Part 2, blue alone** (`wfi2_a7_alone.py`). Speeds of blue and red classes on the sky against the simulated red curve at the same company, A4's pairs and its weights for missed neighbours, and again without weights; late link 0 and 0.3. Given: the pull f of red and of blue galaxies in units of what fell in (halo of a galaxy of that kind and company), and the star masses N the law must be fed for blue ones, per footing. No word.

**Reading fixed beforehand.** Whatever comes out, the law is not said to lead: it must feed red and blue galaxies with the same number of star masses, and red ones ask for 5 to 9 (`wfi2_red_need.py`).

Termination line: WFI2 A7; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
