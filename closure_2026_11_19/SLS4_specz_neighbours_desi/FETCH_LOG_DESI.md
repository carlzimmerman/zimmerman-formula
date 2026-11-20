# DESI DR1 galaxy redshifts over the northern KiDS strip (fetched for lane SLS4; owner approved 2026-11-20, "Yes, download and run")

| date (UTC) | endpoint | files | rows | bytes | check |
|---|---|---|---|---|---|
| 2026-11-20 15:41 to 15:48 | `https://datalab.noirlab.edu/tap/sync` (ADQL, FORMAT=csv, MAXREC=1000000), table `desi_dr1.zpix` | 39 files `desi_dr1_zpix_kidsn_ra<lo>_<hi>.csv`, 2.5 degrees of right ascension each | 877,544 | 70,306,834 | per-file sha256 in `SHA256SUMS.txt`; sha256 of the 39 files concatenated in name order 35c9eccb9721efa4d0b2033e94f4b2a16b1e42ee25f0d17ef357ce886253bb8b |

**Query, per slice** (`{a}`, `{b}` = the slice's right-ascension edges; slices cover 128.5-141.5 and 155-237.5):

```
SELECT targetid, mean_fiber_ra, mean_fiber_dec, z, program FROM desi_dr1.zpix
WHERE zwarn = 0 AND spectype = 'GALAXY' AND zcat_primary = 't' AND z BETWEEN 0.02 AND 0.6
  AND mean_fiber_dec BETWEEN -4.0 AND 3.0 AND mean_fiber_ra >= {a} AND mean_fiber_ra < {b}
```

## Notes
- Row counts were taken first (`SELECT COUNT(*)`): 113,863 / 185,439 / 188,322 / 194,103 / 195,817 for right ascension
  128.5-141.5 / 155-175 / 175-195 / 195-215 / 215-237.5, total 877,544. The downloaded files reproduce each count exactly;
  every targetid is unique. Programmes: bright 635,449, dark 232,723, other 8,716, backup 656.
- The size told to the owner before the download was 37-61 MB; the files are 70.3 MB (the archive prints every value at
  full precision, about 80 bytes a row).
- A first attempt with one query per 13-22 degree chunk timed out and returned nothing; the service then answered 502 for
  some minutes. The successful pull used small slices, one at a time, with pauses.
- No magnitude or target-class column was fetched: completeness against the KiDS-bright catalogue has to be measured by
  position match. Redshifts are Redrock's, with zwarn = 0 as the only quality cut.
- Nothing was executed from this folder. To refetch, rerun the query per slice and compare `SHA256SUMS.txt`.
