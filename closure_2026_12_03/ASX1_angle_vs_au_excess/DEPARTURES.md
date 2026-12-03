# ASX1 departures (append-only)

## D-ASX1-01 (2026-12-03, about 18:40 UTC): the test-2b fetch runs beside DR4EA1

The coordinating session's request said to run the fetch "after any running DR4EA1 or other release-day job". DR4EA1's
fetch is anonymous DataLink, not a TAP job on the owner's login queue, and projects its own finish at 2027-02-05. Asked
about this, the coordinating session answered (verbatim): "Yes beside EA1. 'After DR4EA1' was my over-tight wording: EA1
is anonymous DataLink, not a TAP job on the owner's login queue, and the owner said 'swing it'. Wait for G7 and any other
TAP job to finish, then send your two logged-in TAP jobs one after the other, as you planned." So `asx1_fetch_login.sh`
waits for the release chain's G7 q1 cone fetch and every other lane's TAP fetch, not for DR4EA1.

## D-ASX1-02 (noted with D-ASX1-01): variable count

Criteria section 5 lists eight on-disk variables (G, bp_rp, RUWE, ipd, |b|, ecliptic latitude, parallax error,
distance), but its 3.6-sigma line was set for "9 variables". Amendment A1 then counted 9 + 11 = 20 (3.82 sigma). The true
counts are 8 and 19 (3.57 and 3.80 sigma). Both frozen lines are slightly stricter than the true counts; they are kept
as frozen, and no word moves because of this.

## D-ASX1-03 (2026-12-03, about 22:50 UTC): spurious_class has one group; the fetch needed retries

Every one of the 101,884 fetched stars has `spurious_class` = 0, so Amendment A1's "either star non-zero" group is empty
and variable 7 has no trend to read (`asx1_t2b.out` prints UNDECIDED with nan). It is reported as NOT TESTABLE (one
group). The `asa` job failed twice on the archive side (an empty "Error 200" at 22:11 UTC, then HTTP 500 at 22:23 UTC)
and succeeded on its third try at 22:41 UTC; `ss` succeeded on its first try at 22:45 UTC. Both returned 101,884 rows,
one per uploaded id (sha256 79ae494c... and 142bad6b...). The scan-angle statistics in `gaiadr4.spurious_signal` exist
only for sources with published time series, so variables 8, 9 and 11 cover 13,585 of U's pairs and 17,034 of V's, and
variable 10 covers 19,723 and 22,977. Pairs without them are left out, as A1 says.
