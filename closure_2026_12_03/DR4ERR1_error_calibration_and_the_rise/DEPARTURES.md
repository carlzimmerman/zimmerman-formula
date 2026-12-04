# DR4ERR1 departures (append-only)

## D-ERR1-01: a label in the K0 printout (wording only)

The K0 line prints "8 pc limit binding for x %". The number is the share of pairs where the distance-consistency bound
min(4 sd, 8 pc), converted to z, is tighter than the stage-C bound (3, or 6 below 4 arcsec). For pairs below 4 arcsec that
includes the 4 sd term as well as the 8 pc term. The truncation used in every fit is the frozen T_i; only the label is loose.
U 23.0 %, V 69.9 %.

## D-ERR1-02: the second path agrees exactly by construction, not only by data

For a Gaussian truncated at fixed limits, the maximum-likelihood score equation for the scale f is the truncated
second-moment equation that the second path solves. So f_moments equals f_M1 to the printed 4 decimals (U 1.1978, V 1.2016)
because the two estimating equations are the same, not because two different estimators agree. What the second path does
check independently is the loading (catalogue csv + stage_A.npz matched by source_id, no lane or ASX1 code), the
truncation limits and the root finding. Its frozen pass mark is met (PASS). It is not a check of the estimator's model.

## D-ERR1-03 (information, after the run): TEb missed its pass mark; no rerun

TEb passed 7 of 10 seeds (pass mark 8), so both words are NO WORD as frozen. The three misses: seed 1, f = 1.0146 +- 0.0058
(2.5 sigma); seed 7, f = 0.9885 +- 0.0056 (2.05 sigma); seed 8, R0 = -0.0184 against 2 sigma_stat = 0.0164. The mean f over
the 10 seeds is 0.9994, so the estimator shows no bias at f = 1. The 10 f values scatter by SD 0.0079, against a mean
Hessian error of 0.0057 (TEa: 0.0109 against 0.0093). The Hessian error is therefore too small by about a third on these
mocks. On the real data, the quoted error is the larger of Hessian and bootstrap (U 0.0071, V 0.0091), so the real-data
errors are not affected in the same way. Two 2-sigma conditions per seed pass about 90 % of the time, which gives 8 of 10 or
better in about 93 % of runs. A miss like this one is not rare, and it is reported as it fell. The seeds and the rule were
not changed.
