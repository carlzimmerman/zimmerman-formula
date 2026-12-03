# Note, 2026-12-03: the archive cone fetch (G7 cross-check) paused at 46.8 %

Paused (SIGTERM) after about 6.9 h at 46.8 % of units (3,425 queries, 1,811,028 rows), so that lane TWV1's small IPD fetch
(14,832 ids, 8 sync calls) can run; TWV1 waits while any release-chain fetch is alive. The owner asked to clear the
block ("we need to do all of this.."). No registered result depends on this fetch: the C7 spot-check (1,047 pairs) already
reads TRANSPORT IDENTICAL; the fetch only serves the full bulk-vs-archive comparison, which stays owed. It is resumable from
its batch cache (`dr4_extract/dp3_q1/`) with the same command and caps, and is resumed after TWV1's fetch ends.
