# DR4SF1 RESULT: the chance-alignment score for the pairs the cuts can keep, by the builder's own calls

Criteria: `FROZEN_CRITERIA.md` (committed alone, 5a9a9ce7e7). Departures D0 to D2: `DEPARTURES.md`. This lane computes
a transport-like intermediate (the ratio R of El-Badry's equation 8); it fits nothing, labels nothing and says nothing
about any theory. kappa = 1/2 FITTED; footings never pooled.

## Words

- **E1 (DR3): PARALLEL ROUTE IDENTICAL.**
  - R equal bit for bit to the live DR3 stage-F file on 10,425 of 10,425 needed pairs (the criteria's set) and on
    13,277 of 13,277 (the wider set of departure D2); pairs and features equal for all 213,097 candidates.
  - The unedited builder, run on the partial file, writes a CSV with the sha256 of the committed DR3 CSV
    (6fff64d964ebaa72..., 6,210 pairs), and the same as the reference run on the complete file.
  - Twin T1 (the R of one kept pair set to NaN): a different CSV (6,198 pairs). It bites.
- **E2 (DR4): BUILDER FILE IDENTICAL.** The builder's own stage-F file was written at 19:39:19 UTC (sha256
  8a24c7e4afe0bc2d...). Against it: a, b, th equal for all 307,244 candidates; features equal; R equal bit for bit on
  13,131 of 13,131 needed pairs (`e2_dr4.json`). `sf1_e2.py` on DR3 reads BUILDER FILE IDENTICAL, and its twin (one R
  moved by one unit in the last place) reads BUILDER FILE DIFFERS.

## The DR4 file (written 2026-12-02 18:55 UTC)

| | |
|---|---|
| candidates with s < 200,000 au | 307,244 |
| needed pairs (R computed) | 13,131 (26,262 stars) |
| chance pairs in the training array | 37,572,295 (30 realisations) |
| R < 0.01 among the needed pairs | 12,750 |
| non-finite R among the needed pairs | 0 |
| sha256 of the side `stage_F.npz` | bede73f62f1fa27c954752c9ed22b6cdf30f4eb0838c114f26f04693c09feb38 |
| run time | 979 s on 4 processes beside the builder |

R is NaN for the other 294,113 candidates; each of them fails a cut that no manifest mapping can change.

## Why this was worth doing (timing probe, 600 single queries of the builder's density call on the DR4 inputs)

80 % of the candidates lie closer than 2,000 au; they cost 0.44 s each on average against 0.09 s at 2,000 to
30,000 au, and carry about 94 % of the builder's last stage (about 1,900 core-minutes in all). The frozen cuts keep
only 2,000 to 30,000 au.

## Use

Offered to the release-day session, which accepted (18:40 UTC): it runs its candidate step on this file through its
driver's `--stage-dir`, the bulk cone run starts on that early list, and when the builder's own file exists E2 is run
and the candidate step is repeated on the builder's file and compared byte for byte. If anything differs the builder's
file governs and the early products are discarded. Recorded by that session as a departure in scheduling only.

## Not done

No builder CSV and no fit on DR4 by this lane (departure D2). The bulk-file answer to the builder's correlation query
was written into the launcher and never run.
