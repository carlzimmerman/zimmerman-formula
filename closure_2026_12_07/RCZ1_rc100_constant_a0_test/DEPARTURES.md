# RCZ1 departures

## D0, 2026-12-07 (before the outcome is read): code fix, no change to the criteria

A dry run of `rcz1.py score` on a FAKE outcome file (every f_DM = 0.30 +- 0.10, written in the session scratch
folder, not in the lane) showed sigma_boot = 0.0000 for D_diff. Cause: the bin split in `stats()` indexed a 2-D
bootstrap array with a 2-D boolean mask, which pools all resamples into one number. Fix: the bin split now multiplies
by the masks. This brings the code in line with the frozen criteria (bootstrap per resample); it changes no criterion,
threshold or input. `forecast.out` is unchanged by the fix (re-run, identical by `diff`). No real outcome value had
been read when this was found and fixed.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
