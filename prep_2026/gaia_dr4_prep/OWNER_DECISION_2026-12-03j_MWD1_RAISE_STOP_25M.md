# Owner decision 2026-12-03j: MWD1 design B fetch, stop raised to 25 M rows (option (i))

The release-day session asked the owner in chat on 2026-12-03 which of MWD1 DEPARTURES D2's three options to take: raise
the stop to 25 M rows, tighten the WHERE, or stop design B. The owner selected **"Raise stop to 25 M (Recommended)"**.
He had first said "swing em bro", which named no option, so the question was put to him explicitly.

The frozen COUNT stop of 20,000,000 rows is raised to **25,000,000**; the WHERE, columns, chunking and every criterion of
FROZEN_CRITERIA.md are unchanged. The COUNT already run (24,615,914) is under the new stop. Committed alone, before any
row of design B's sample.

The fetch runs in the release-day session under the owner's login (DP9 hook; GO MWD1 FETCH, decision 2026-12-03c).
The velocity step stays held for D1. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing else.
