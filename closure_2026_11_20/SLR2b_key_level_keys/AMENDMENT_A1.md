# SLR2b AMENDMENT A1 (written after sealing, before any graded number; implementation only)

kappa = 1/2 FITTED; not theory closed. Adopts nothing.

While writing the script I read FLD1's start-redshift runs for log M_b 10.45 (the only mass with z_i 20 and 30 runs),
canonical. R_ta / R_fold in kpc:

| z | z_i 10 | z_i 20 | z_i 30 |
|---|---|---|---|
| 8 | 7.87 / 1.41 | 20.62 / 5.51 | 23.78 / 6.85 |
| 5 | 36.32 / 9.37 | 47.34 / 15.47 | 49.69 / 17.47 |
| 2.5 | 90.92 / 38.71 | 96.00 / 42.24 | 97.59 / 43.12 |
| 0.3 | 232.85 / 113.98 | 233.08 / 115.65 | 235.38 / 116.11 |

The z_i 10 runs (SRH1's choice) underestimate R_ta at z >= 5 by 27 % or more. The K2-T bound of section 3 uses R_ta at
t - Delta t*, which for the forest redshifts falls at z 4-10, so with z_i 10 it would not be an upper bound. Changes:

1. **K2-T bound:** computed from FLD1's z_i 30 run of log M_b 10.45 (R_ta at t - Delta t*, R_fold at t, both from that
   run), per footing. f is a ratio, and FLD1's radii scale as M^(1/3) (the z_i 10 tables give R_ta / R_fold equal to
   0.3 % across log M_b 8-11.5), so one mass stands for all. Where t - Delta t* falls before z 20, R_ta is taken at z 20
   of the z_i 30 run (R_ta grows with time, so this keeps the bound an upper bound for the run's own history).
2. **K2-N and K3:** graded on the z_i 10 tables as frozen (SRH1's R_fold); the z_i 20 / 30 ratio for log M_b 10.45 is
   printed beside as a sensitivity check (reported, not graded).
3. **a0:** `a0kit.footings()` returns 9.3542e-11 / 1.1356e-10 m/s^2. No graded number here is recomputed from a0; every
   a0-dependent input is a record run or edge per footing (FLD1, SRH1, MK1, QSG2), which used 9.3603e-11 / 1.1312e-10.
   The script prints both.

Nothing else changes. The labels' rule, the known answers and the MUTATE twins are as frozen.
