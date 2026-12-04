# Owner decision 2026-12-03: OORT1 may fetch the CODE catalogue of cometary orbits

Recorded by the coordinating session, committed alone, before Amendment A2 to OORT1's criteria is in force and before any
download. Time of the owner's answer: 2026-12-04, about 02:20 UTC (the evening of 2026-12-03, local).

**The question put to the owner** (coordinating chat, after lane OORT1 read NO POWER twice, with 81 and 87 comets, and after the
look-up `closure_2026_12_03/OORT2S_comet_catalogue_scout/SCOUT.md`, PROVISIONAL, which downloaded nothing):

> "The download itself would be the CODE search result exported as plain text from that host, about 369 rows, size not stated
> (it should be small). [...] Do you approve fetching the CODE catalogue from apollo.astro.amu.edu.pl once the amendment is
> committed?"

**The owner's answer, verbatim:** "Yes, fetch it"

## What this authorises

- One further download for lane OORT1 (`closure_2026_12_03/OORT1_oort_cloud_efe_test/`): the CODE catalogue (Catalogue of
  Cometary Orbits and their Dynamical Evolution; Krolikowska and Dybczynski), as its search result exported as plain text, from
  the host apollo.astro.amu.edu.pl only. If the site delivers the one catalogue as several exports (pages, or one export per
  orbit stage), those count as the one catalogue.
- Reading that site's own pages as far as needed to run the export and to understand it: the search form, the column
  description, the legend of the class codes, the terms of use.
- Anonymous access, a generic client name, no personal or project detail in any request. The files are kept out of git under
  `_external_data/`, with URL, date, size and sha256 logged in the lane's `FETCH_LOG.md`.
- The download happens only AFTER Amendment A2 (cuts, fallbacks, selection twin, overlap reading, size and row caps) is committed
  alone. The caps in A2 bind: above them the fetch stops.

## What it does not authorise

- No other host. The mirror named in the scout is not covered; if the approved host does not answer, the fetch waits for a new
  word.
- No account, no log-in, no acceptance of terms on the owner's behalf. If the full catalogue needs any of these, the fetch stops
  and the question goes back to the owner.
- No other catalogue, table or file.

## What it does not change

- OORT1's frozen statistic, words and thresholds stand. Everything the new catalogue changes goes into Amendment A2, committed
  alone before the catalogue is opened; A2 discloses both earlier looks (81 and 87 comets), so the run is not blind.
- No registered Gaia DR4 word changes. Form B stays the adopted form, with rule 6 and the stiffness P9. Nothing is adopted.
- kappa = 1/2 and 5.41 FITTED. Footings never pooled.
