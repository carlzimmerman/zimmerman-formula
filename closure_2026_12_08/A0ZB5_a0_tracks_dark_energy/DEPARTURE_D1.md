# A0ZB5 departure D1 (committed alone, after run 1, before run 2)

Run 1 (`a0zb5_run1_K2FAIL.out/.json`, kept) stopped with K2 FAIL, so by the frozen rule both footings read NOT EVALUABLE.
K2 compares the null sd of each statistic, from 400 draws, against sigma_stat to 3 %. The check itself has sampling error:
the scale k comes from 400 null draws and the check uses 400 more, so the ratio scatters by about 5 % (1/sqrt(800) for
each sd, added in quadrature). The line was tighter than the check's own noise. That is a design error in the criteria.
Run 1 gave cal 0.951-1.169.

D1: NCAL is raised from 400 to 20,000 (ratio scatter about 0.7 %). The 3 % line, every other number, word, sample, seed
rule and control are unchanged. Run 2 is the graded run. Run 1's numbers were seen before this departure. Its largest
|S| / sigma_tot was 0.27 against the 2.84 power line, so no calibration error of this size can change a word. This is
stated now, before run 2.

Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 FITTED.
