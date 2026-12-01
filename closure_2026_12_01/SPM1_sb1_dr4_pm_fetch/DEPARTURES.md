# SPM1 departures from FROZEN_CRITERIA.md (8f257831ae)

Written 2026-12-01, before any Gaia DR4 byte exists. None changes a rule of SB1 AMENDMENT_A2 or a selected row.
kappa = 1/2 FITTED; footings never pooled; not theory closed.

- **D1, rehearsal transport.** ESA's Gaia archive was offline on the evening of 2026-12-01 (its page: "temporarily
  unavailable due to preparations for DR4"); the first T3 and T2 attempts got the maintenance page and stopped
  (exit 1, nothing written). T2 and T3 were therefore run against the Heidelberg ARI mirror
  (`https://gaia.ari.uni-heidelberg.de/tap`, tables `gaiadr3.gaia_source` and `gaiadr3.dr2_neighbourhood`) through a new
  option `--tap-url` (pyvo sync, `maxrec` = the 2,000-row cap, so the cap-split rule applies unchanged). `--tap-url` is
  refused with `--release dr4`: the DR4 run goes to ESA's archive by astroquery as criteria section 2 says. So the
  rehearsals test the query text, batching, cap split, selection, file and curve path, and not ESA's endpoint itself
  (which DP5's fetchers have used anonymously before).
- **D2, retry back-off.** Criteria section 2 gives no retry rule; the first version retried 3 times with no wait. It now
  waits 10, 30, 60, 120, 300, 600 s between 7 attempts (an archive under release-day load). Cached batches are never
  re-sent. Transport only.
- **D3, T1 first run.** Run 1 (`test_spm1_offline_run1_K4_FLOAT_EQ.out`) failed one check, "K4 medians", because the
  test compared 0.025 with `==` and |1.05 - 1.0| is not exact in binary floating point. The test now compares to 1e-12;
  `spm1_fetch_pm.py`'s K4 code did not change. Both twins were re-run after the fix and still bite on their own checks.
