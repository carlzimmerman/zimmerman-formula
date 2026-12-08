# PAL1 DEPARTURES

## D1 (2026-12-07; written after K7 FAILED in run 1, BEFORE the author read any word line of run 1)

Run 1 (`run1/pal1.out`, kept) printed `K7 FAIL [True, False]`: the R-S plant at sigma 1.233 read Delta = +0.02. The
check's implementation planted the reading's INTRINSIC sigma as if it were the OBSERVED sigma-hat. With binaries
(f_b 0.3) the single-epoch estimator sits above sigma_int, so an intrinsic-sigma plant is not "what the reading
predicts you would measure", which is what K7 means ("a plant at R-S's sigma reads form-B-side").
Change (K7 only): each plant is the median of the reading's simulated sigma-hat (binaries and per-star error as
calibrated, Ups 1.6), and its error is scaled as before. No word rule, line, input, prior or other check changes.
The word lines of run 1 exist in `run1/pal1.out`; the author had not read them when this note was written; run 2 is the
run of record.

## D2 (2026-12-07; written after run 1 printed K8 FAIL 1.653 GB, BEFORE the author read any word line of run 1)

Peak RSS exceeded the frozen 1 GB budget. Cause: `binary_vlos` drew up to 4 x (nd x N) + 100 candidate orbits in one
vectorised block (about 5e6 x 15 arrays for the 20,000-draw p-value pools). Change: the candidate block is capped at
200,000 per iteration. Same distributions (DM91, flat q, thermal e, same cuts); the random stream differs from run 1,
so run 2's Monte Carlo numbers differ from run 1's at the sampling-noise level. No rule, line or input changes.
