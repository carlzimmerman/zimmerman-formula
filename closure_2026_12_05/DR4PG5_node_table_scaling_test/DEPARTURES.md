# DR4PG5 departures (append-only; each entry committed alone before it is used)

POST HOC (the data velocities were seen by DR4PG1). Information only. Registered label UNDECIDED on both footings.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

## D1 (compute; before any table of this lane was built and before any bias was read)

**Seen:** only the node-histogram jobs' timing: with 6 processes beside another lane's 6-process search and a 40 GB local
model, a 4,096-sky histogram job takes about 8-10 minutes, so the 16 groups to 65,536 skies need about 5 hours before any
fit. **Change:** the ladder stops at K = 32,768 (histogram groups 0-7, sets 0 and 1); the disjoint 16,384-sky check of the
scatter scaling is not run (s(K) = s(4,096) sqrt(4,096 / K), as frozen); the words use K = 32,768 in place of 65,536
exactly as section 2's last paragraph freezes (FALLS THROUGH THE MARK: |b(32,768)| <= 0.1 + s(32,768); LEVELS OFF: both
doublings 8,192 -> 16,384 -> 32,768 change b by less than s; STILL FALLING: the last doubling lowers |b| by at least
s(16,384)). Histogram jobs beyond group 7 are stopped when sets 0 and 1 are complete.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

## D2 (compute; the coordinating session's budget change, committed before use)

The ladder stays at K = 32,768 as D1 set it (no further cut). Wall budget extended from 5 to 9 hours from the first new
table. If another lane's processes finish and cores free up, up to 8 processes may run under the same floors (memory free
>= 40 %, each <= 1.5 GB resident, disk >= 156 GB decimal). Nothing else changes.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
