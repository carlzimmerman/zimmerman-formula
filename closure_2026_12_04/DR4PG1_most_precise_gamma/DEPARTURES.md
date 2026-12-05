# DR4PG1 departures (append-only)

## D1 (2026-12-04, before any calibration output and before any data number): code fixes from a smoke test on mock skies

What had been seen: only mock-sky numbers, from a smoke test on Newton skies 0-7, TP6c skies 0-1 and companion sky 0 (U+V row,
template TP6c): main-path A-hat at L0-L2 and L3 with sigma_A about 0.11 at L2 (bound 0.115), the second path's output, the L3
timings. **No data velocity had entered any number.** The changes:

1. **Second path** (`pg1_second.py`). As committed (BFGS on the binned objective, Hessian by differences of the analytic
   gradient with step 1e-4) it did not converge and returned sigma_A from 0 to 0.004 (meaningless). Cause: the histogram CDF
   is piecewise linear, so its slope is the per-bin histogram height (about 25 draws per 0.02 bin), whose noise makes the
   objective non-concave pair by pair and its observed Hessian indefinite. Changes, all inside the second path: the CDF used
   for the bin probabilities is the histogram CDF box-averaged over +-0.06 in x (five-point average); BHHH steps (outer
   product of per-pair scores) with a line search replace BFGS; the error is the sandwich with a wide-step (0.01; 0.2 in A)
   finite-difference Hessian of the smoothed objective, falling back to the inverse outer-product matrix if that Hessian is
   not positive definite. The bins (20 equal-probability bins of each pair's unsmoothed distribution), the parameters and the
   pass mark are unchanged. On the 8 smoke-test Newton skies the paths then differed by -0.06 to +0.04 in A (about 0.3
   sigma_1 SD), which the frozen print of section 8 will measure on 50 skies.
2. **L3 speed** (`pg1_lib.py`). One L3 fit took 338 s. The golden-section search in ln v_c now takes 10 steps (was 18; the
   bracket shrinks to 0.8 % of [ln 0.15, ln 2.0], 0.02 in ln v_c) and the inner Newton loop also stops when an iteration
   gains less than 1e-4 in the objective (after at least 3 iterations). About 35-42 s per L3 fit after the change.
3. Observation recorded before any calibration number: on companion sky 0 the L3 fit (Gaussian-kick companions) read
   A = -2.15 +- 0.20 with f about 0.2 per tercile and v_c 0.29 km/s, while L2 read +0.83 +- 0.17. The L3 model as frozen is
   kept unchanged; twin (b) will grade it on 60 skies.

## D2 (2026-12-04, during the calibration fits, before any data number): compute only, 2 -> 6 processes

On the coordinator's instruction (the other heavy lanes on the machine had finished), the calibration stage was stopped
cleanly after 561 of 712 chunks (every L0-L2 chunk and the first L3 chunks) and restarted with the same command and
`--nproc 6` under nice 10. Checked first: each chunk's result is written to its own file under work/cal/ by an atomic
rename, a rerun skips finished chunks (no partial files were left), and each chunk's fits are deterministic (fixed skies,
fixed per-pair jitters, no random draw inside a fit), so no number depends on the process count or the order. The first
part's log is work/cal_part1.log. What had been seen: mock-sky fit progress lines only (chunk names and timings); no
calibration summary and no data velocity. After the restart swap use stayed flat (1.93 GB, no new swap-outs) with about
14 GB resident for the 7 processes; more than 200 GB free on /. Nothing else changes.

## D3 (2026-12-04, during the calibration fits, before any data number): compute only, 6 -> 4 processes

About 28 minutes after D2 the swap in use had grown from 1.93 to 3.78 GB (of 4.1 GB; about 158,000 new swap-outs); another
program outside this lane held about 29 GB resident. Following the coordinator's rule (drop back to 4 if swap grows), the
stage was stopped cleanly after 571 of 712 chunks (no partial files) and restarted with `--nproc 4` under nice 10; the
second part's log is work/cal_part2.log. In-flight L3 chunks were recomputed from the start (deterministic, so no number
changes). What had been seen: progress lines only; no calibration summary, no data velocity.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
