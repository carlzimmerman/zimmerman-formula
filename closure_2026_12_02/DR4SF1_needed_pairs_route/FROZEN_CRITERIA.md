# DR4SF1 FROZEN CRITERIA: the builder's own catalogue by scoring only the pairs it keeps

Written 2026-12-02 at about 18:12 UTC and committed alone, before any code of this lane exists. State: the release-day
chain's builder (step G4) has been in its last stage (the chance-alignment score R of El-Badry's equation 8) since
16:44 UTC; no DR4 pair catalogue, candidate list, cone or fit exists. Owner's words (second lead session): "i want to
do the thorough version for sure.. but didnt know if we could side compute something easier to get a first glimpse",
then "keep the main thorough one running though as priority.. we need to keep my mac cranking at full speed".
kappa = 1/2 FITTED; footings never pooled; not theory closed. Nothing here says the data favour the framework.

## 0. What was measured, and what this lane may change

A timing probe on the real DR4 inputs (600 single queries of the builder's own density call) found: 80 % of the
307,244 candidate pairs lie closer than 2,000 au, and those carry almost all of the cost (mean 0.44 s each against
0.09 s at 2,000 to 30,000 au). The frozen cuts keep only 2,000 to 30,000 au. The builder scores every pair because
that is how it is written; its catalogue depends on R only for the pairs that pass every other cut.

This lane changes WHICH pairs get R computed, never HOW, and edits no frozen file. The thorough run is not touched,
slowed by more than 4 low-priority cores, or replaced: it governs.

## 1. The route

1. Inputs, read only: the release-day session's stage files A, D, E and the Sigma_18 map.
2. Features of every candidate and of every chance pair by the builder's own functions (`features`, `sigma18_map`,
   `sigma18_at`), in the builder's order.
3. The candidate density N_c for every candidate, by the builder's own leave-10 %-out loop (same seed, same folds).
4. The chance density N_s by the builder's own `kde_density` (same estimator settings, same training array in the
   same order), evaluated only for the needed pairs: those that pass every frozen cut other than `R_chance<0.01`
   with the triple-search flag unset, which is the set the builder itself tests next.
5. A stage-F file in a side folder with the builder's fields; R is NaN where it was not computed.
6. The frozen builder, unedited, started by a launcher that repoints only its extract folder and report folder to the
   side folder (links to the live stage files) and answers its one archive query (two correlation columns of
   `gaia_source`) from rows read out of ESA's bulk files (decision 2026-12-02c). Output: the side folder's pair CSV.

## 2. Checks

- **E1, on DR3, before any DR4 number is read.** The whole route on the DR3 stage files gives (a) R equal bit for
  bit to the committed DR3 stage-F values on every needed pair, and (b) a pair CSV whose sha256 equals that of the
  builder's own DR3 CSV. Twin T1: the R of one kept pair replaced by NaN; (b) must fail.
- **E2, on DR4, when the builder's own files exist.** R equal bit for bit on every needed pair; the two correlation
  columns equal for every star the builder fetched; the pair CSV's sha256 equal to the builder's.
- Words: **PARALLEL ROUTE IDENTICAL** / **NOT IDENTICAL: <what differs>** for E1; **BUILDER FILE IDENTICAL** /
  **BUILDER FILE DIFFERS** for E2. If E1 does not read IDENTICAL the lane stops and nothing is run on DR4. If E2
  reads DIFFERS the builder's file governs and everything built on the route's file is discarded and re-run.

## 3. What the route's file may be used for before E2

- **A first look for the owner**: the frozen pipeline's own `--catalog` fit of the route's CSV. This is the fit of
  the builder's catalogue BEFORE the release chain's cut 12 (multiple-star tables) and cut 13 (neighbour cones); it
  is a rung of the chain, not the registered primary. Beside it: the same rung on DR3 and DR3's rehearsal primary, so
  the size of the step between the rung and the primary on DR3 is visible. Statistical error only; no label, no
  verdict word; it says "needed-pairs route; the builder's own file not yet compared" until E2.
- **An early start for the release-day session, if it chooses**: it may begin its candidate step on the route's CSV.
  Whatever it builds stands only if E2 reads BUILDER FILE IDENTICAL.
- The first look is told to the owner in chat. It is not sent to the release-day session before its own primary fit
  exists, no number goes in a commit subject, and the result file is committed after the registered fit lines exist.
  It is not deposited as a result; the deposit's notes say it was looked at and when.

## 4. Limits

Read-only on every live folder; side folder under `real_research/data/widebinaries/dr4_extract_bulk/` (git-ignored).
At most 4 cores at the lowest priority while the builder runs. Bulk reads: anonymous HTTPS, at most 8 connections,
at most 5 GB. No socket is open while the builder code or the pipeline runs.
