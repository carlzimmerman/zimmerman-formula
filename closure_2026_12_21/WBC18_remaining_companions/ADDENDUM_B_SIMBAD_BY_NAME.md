# WBC18 addendum B: SIMBAD asked by name

Written 2026-12-21 and committed alone before any of the 185 stars was asked. Until now only four of WBC14's known doubles and
one star without an entry were asked, to see whether the service works at all.

**Why.** Position searches in SIMBAD (step 5) fail on all three servers: Strasbourg is offline after a security incident, the mirrors
at Harvard and in South Africa time out. The name service (Sesame) at Harvard still passes single names on to SIMBAD.

**Question.** For each star every DR3 and DR2 id of its chain, as `Gaia DR3 <id>` and `Gaia DR2 <id>`.

**Reading.**
- `DOUBLE_BY_NAME`: the entry has a "** ", "WDS J" or "CCDM J" name. The star fails (reason `SIMBAD_DOUBLE`).
- `ENTRY_BY_NAME`: SIMBAD has the star, without such a name.
- `NO_ENTRY_BY_NAME`: SIMBAD answered for every id and knows none of them.
- `NO_ANSWER`: the service failed for at least one id and no other id gave an entry.

**What it cannot do.** It does not find an entry at the star's place that carries no Gaia id. So it can remove a star, but it cannot
complete step 5: stars that pass stay `PASS_SIMBAD_PENDING` until a position search has been answered.

**Control.** WBC14 asked SIMBAD by position on 2026-12-18. Of its 10 known doubles at least 5 must come back as doubles, and the share
of its entries without a double-star name that this route also finds is reported as its completeness.
