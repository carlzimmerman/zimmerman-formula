# WFI2 departures and choices not in the frozen file

Written before any speed was read by real colour:

1. Check 2 failed as worded; corrected in `AMENDMENT_A1.md`, committed alone before its numbers. It then passed.
2. The rows use 2 draws per colour strength and 150 redraws of the sky (main run: 4 and 300), to keep them short. The simulation's redraws use strengths 0, .2, .4, .6, .8, one draw each.
3. Redraws give every host a Poisson weight of mean one. The three lines of sight of the simulation share their weights.
4. In redraws the red classes used are those of the undisturbed run (net company above 0.02).
5. Simulated satellites keep the simulation's own colour at every strength, as in WFI1.
6. "Blue star masses 0.1 dex up or down" moves the class a blue host falls in, not its isolation limit.
7. A first start of the checks hung (forked workers) and was stopped by hand; it had printed nothing.

Written after the result:

8. Check 3 was printed only by eye in the main output; its number is in `wfi2_check3.out`.
9. A3: the share of neighbours with a redshift is well measured for red hosts. For blue hosts of the deep sample it is not (0.88 and 1.10 in the two rings, no error), so the last three "blue offsets with missed neighbours put back" say nothing.
10. A3's first line of code recomputes the hosts kept by the library and asserts that they are the same.
11. A4 was run once. Its rows use 120 redraws of the sky and the simulation's noise from the main run. After its numbers were read, two programs were added as information without a rule of their own: `wfi2_a4_escape.py` (more companions per blue halo) and `wfi2_a4_law.py` (the law through the same 18 numbers).
12. `wfi2_red_need.py` is post hoc and was written after another lane's lensing number was known.
13. `wfi2_red_share.py` is post hoc and has no rule of its own. It was written after the attack of the second program had pointed at the red galaxies. Its count with all targets has no speed cut and is too noisy in the light classes (some entries are not numbers); only the class above 11.2 is readable there, and it shows no extra loss inside 150 kpc from missed redshifts beyond the weights.
14. The attack of the second program ran for about 15 minutes with more than the four workers it was allowed.

Addendum A5 (corrected catalogue):

15. The addendum names four files of the second program. `a4_attack.py 1` was run as well, because `a4_combos.py` reads the worlds it stores.
16. After the corrected numbers had been read, WFI1's addendum A1 (`wfi1_a1.py`) and A2 (`wfi2_a2.py`) were run on the corrected copy too. Post hoc. A1 changes from NEITHER FITS to BOTH FIT; A2 keeps LATE HALOS EXPLAIN IT (speeds alone, chi-square 35.9, 16.5, 6.0, 4.6 for a link of 0, .3, .6, .8).
17. Not run on the corrected copy: the second programs of WFI1 and WFI3, `a4_attack.py` parts 2 and 3, `a4_eaten.py`, `second_attack.py`, `second_stage2.py`, `wfi2_a4_escape.py`, A4's rows, and `wfi3_lensing_ratio.py`.
18. The mean of the nine places is taken with weights 1 / error^2 and the nine as independent (`wfi2_a5_read.py`). The addendum did not say how.

Addenda A6 to A8 (sky area, draws, equal star mass):

19. A first start of A6 was stopped when a run at 2600 failed; the cause and the repair are in `AMENDMENT_A6.md`. Its outputs were not read and are not used.
20. The A6 table of ways gave 2720 for the area before the distance scale was looked at. The sky's volumes use H0 70 and the simulation's 67.8, unconverted, in both programs of WFI2 and in WFI3 since the start. With the conversion 2720 acts like 2990. Found by the blind program of A8, after the numbers; the bracket of A6 covers it.
21. Not run at the new area because it stops on its own assertion with the repaired catalogue: the second program of WFI1 (`blind.py`, a fit without a finite result in one made-up sky). `a4_attack.py` 2 and 3 and `a4_eaten.py` were not run either.
22. A7 part 1 changes the draws of "has a redshift" and of the growth rank. The colour draws inside each run keep their seeds.
23. A8's part 3 (star masses for the law) finds N on a grid with straight lines between its points; the quoted ranges are therefore too narrow. Only the size is used.
24. A8's errors treat hosts as independent. Leaving out patches of sky gives 0.026 instead of 0.022 (second program).
25. The second program of A8 had read this lane's rule files but no program or result. Its first output was saved before anything was changed. It was told of no number.
