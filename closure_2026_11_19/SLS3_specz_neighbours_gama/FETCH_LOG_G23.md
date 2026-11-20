# GAMA DR4 GKV stellar masses and redshifts, G23 (fetched for lane SLS3; owner approved 2026-11-20, "Yes, download and run")

| date (UTC) | endpoint | file | rows | bytes | sha256 |
|---|---|---|---|---|---|
| 2026-11-20 13:58 | `https://datacentral.org.au/vo/tap/sync` (ADQL, FORMAT=csv, MAXREC=1000000) | gkv_stellarmass_g23.csv | 52,468 | 8,728,276 | 3c8e15fa76ed2cf7d6b7452acfa34f337769461284da53a7c47131f85e48811f |

**Query** (the G09 query of 2026-10-21 with the right-ascension range changed):

```
SELECT x.CATAID, x.RA, x.DEC, m.uberID, m.redshift, m.logmstar, m.dellogmstar, m.nefffilt, m.ppp
FROM gama_dr4.StellarMassesv24_GAMAKidsVikingv02 AS m JOIN gama_dr4.gkvCATAIDMatchv01 AS x ON m.uberID = x.uberID
WHERE x.RA BETWEEN '338' AND '352'
```

## Notes
- A row count (`SELECT COUNT(*)`, 52,468) was taken first and reported to the owner with the size estimate before the download.
- Columns are VARCHAR on this service; the cut is a string comparison, exact here because no other GAMA field has a
  right ascension between 338 and 352.
- The table has no redshift-quality column: it holds the galaxies the stellar-mass fit was run on. The lane using it must
  say how that selection differs from G3CGalv10 (the northern fields' table, r < 19.8, good redshifts).
- The GKV `redshift` is heliocentric; G3CGalv10's Z differs from it by a median of 1.26e-3 (see the G09 fetch log).
- Nothing was executed from this folder. To refetch, rerun the query and compare the sha256.
