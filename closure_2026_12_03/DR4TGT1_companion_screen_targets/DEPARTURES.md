# DR4TGT1 departures (append-only)

## D-TGT1-01 (2026-12-03): twin TWg fails as frozen; its expectation was wrong for a greedy ranking

The frozen pass condition of TWg required "the relative order of every other row of the same hemisphere is unchanged". The
ranking rule (section 3) is a greedy pick across four queues (sample x close / wide): planting a G = 12.0 pair into the U-close
queue and removing the rank-1 pair changes that queue's counts, so the precision gain of every later pick changes and rows of
other queues interleave differently. The other S rows are therefore not in the same relative order: **TWg FAILS as frozen**.
What the twin is meant to show does hold, and is printed as information beside the frozen verdict (`tgt1_list.out`): the rank-1
pair leaves the list, the planted pair enters (rank 586), the set of listed rows changes by exactly those two pairs, and the
order inside every queue is unchanged. The frozen verdict is reported as FAIL; nothing was refitted or re-ranked because of it.
