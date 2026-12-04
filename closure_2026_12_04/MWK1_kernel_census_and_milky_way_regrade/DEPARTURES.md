# MWK1 DEPARTURES (append-only)

## D0 (after the criteria commit 8156301d95, before any row number): the twin's direction statement

Criteria section 5 says nu_10 < nu_mono "at every y of the disc". A check on y in 1e-4 .. 1e4 found nu_10 >= nu_mono only
for y > 1405, where both equal 1 to double precision (difference 0.0). No disc point of the Milky Way rows reaches that
y outside the bulge core, and the inequality is strict wherever the kernels differ from 1. The twin is unchanged.
Numbers seen: none from any row.

## D1 (after calibration; no swapped number computed): KZD1's vector re-run in full instead of DR4MJ1's covariance route

Seen: calibration `mwk1_calib.out`. With nu_mono, the KZD1 vector through DR4MJ1's covariance (diag stat^2 + systematic
outer products) gives chi2 RM-v 2.935 / 2.883 and Delta -0.456 / -0.404 (canonical / alt) against KZD1's stored
2.982 / 2.929 and -0.463 / -0.410. chi2 misses the printed one decimal (2.9 against 3.0), so by section 4 the KZD1 row
as routed in section 3 is not reproduced. Its scalars, labels and headline H / H2 are reproduced exactly; every other
row passes.

Change: run KZD1's own `kzd1_run.py` main (module imported read-only) on the raw DR4 rows it used
(`_external_data/kzd1_dr4/`, read only, never written), with its module globals rebound: `HERE` -> this lane's folder
`kzd1_rerun_<kernel>/` (its two output files land there, nothing is written in KZD1's folder) and `PRED` -> the kernel's
rebuilt table (`mwk1_tables_<kernel>.json`, key `kzd1`). The bootstrap (seed 2, 200 draws), every systematic re-run and
the five robustness runs are then KZD1's own. Calibration for this row becomes: with nu_mono the re-run's
`kzd1_dr4.json` labels, primary_detail and headline equal KZD1's stored file to 1e-4 relative. Only if that passes is
the row swapped. DR4MJ1 keeps its own covariance route (that is DR4MJ1's construction, reproduced exactly).
