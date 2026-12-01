# SPM1 result (2026-12-01, Gaia DR3 only; says nothing about DR4)

Criteria 8f257831ae, no amendments; departures D1-D3 in `DEPARTURES.md` (rehearsals on the Heidelberg ARI mirror because
ESA's archive was offline for DR4 preparations; retry back-off; T1 test float comparison).
kappa = 1/2 FITTED; footings never pooled; not theory closed. Nothing here says the data favour the framework.

## Word, as frozen: **SPM1 NOT READY: T2**

- **T1 offline: PASS**, 16 of 16 (`test_spm1_offline.out`). Twins bite: `--mutate 1` (farthest candidate) fails 3 checks,
  `--mutate 2` (all-source table first) fails 1; both exit 1.
- **T2 archive, DR3: FAIL on the frozen tolerances** (`rehearsal_dr3/spm1_t2_curve_check.out`). 241 queries, 120,309 of
  120,309 stars found and written, every row from `gaia_source`. K4 medians 3.29e-8 / 4.00e-8 mas/yr against the frozen
  1e-9. `sb1_curve_a2.py --run dr4` on the file: 40 of 40 bins, edges equal, disc sample 33,743 of 33,743; largest
  |R, v_c, percentile difference| 1.57e-6 km/s against the frozen 1e-6; largest slope difference 1.72e-9 against 1e-9.
- **T3 transport, DR3 -> DR2 neighbourhood, information** (`rehearsal_dr3/spm1_dr3-xmatch-test_report.out`): 2,037 rows
  for 2,000 of 2,000 stars; candidates per star 1 -> 1,964, 2 -> 35, more -> 1; no unbroken tie.

## Why T2 failed (post hoc diagnostic, not a criterion; `rehearsal_dr3/spm1_t2_float32_diagnostic.out`)

Ou+24's file stores `GAIAEDR3_PMRA`, `PMDEC`, their errors and the correlation as 32-bit floats (`>f4`); the archive
returns 64-bit. Rounded to float32, the archive's pmra equals Ou's value for 120,309 of 120,309 stars; the largest
relative difference is 5.9e-8, float32's own precision. The criteria's T2 tolerances (1e-9 mas/yr, 1e-6 km/s) were set
without checking the file's storage type, and are tighter than that file can meet. Stated plainly: the frozen word is NOT
READY and stays so; on the diagnostic, the fetch, the file and the curve path reproduce the DR3 gate to the precision of
Ou's file, and the failure is the test's tolerance, not the transport. No DR4 run depends on this tolerance: on DR4, K4's
own limit (A2.5) is 0.1 mas/yr.

## Not covered
ESA's endpoint itself (offline tonight); DR4's real table and column names (fixed only by the data model published with
the release); A2.8's measurement file for MWB1 (no code builds it yet).
