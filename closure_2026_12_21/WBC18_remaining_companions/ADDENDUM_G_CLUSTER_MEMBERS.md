# WBC18 addendum G: a published list of star-cluster members

Written 2026-12-22 and committed alone before this lane asked for any star. **Not blind in part:** the session for the corrected records
has already compared the published 262 and 98 with this list (`WIN2_corrected_records/catalogue_recheck/win2_clusters.out`), and I have
read its result. Nothing is known yet about any of the 185.

**Why.** Addendum E counted neighbours with the same distance and motion and named three stars at risk of being fellow members of a
young group. One of its controls failed. A membership list made by others, by another method, is an independent check. The README also
said that the published lists had not been checked for star groups. That was wrong, and it will be corrected.

**List.** Hunt & Reffert 2024 (A&A 686, A42; VizieR J/A+A/686/A42): members of clusters and moving groups from Gaia DR3. Asked by DR3 id
in small queries. No file is downloaded.

**Rule.** For the companion C and the hosts A and B of all 185 systems, every DR3 id of the id chain is asked. One word per system:

- `BOTH_LISTED`: C and at least one host are members of the same cluster or group;
- `COMPANION_ONLY` or `HOST_ONLY`: only one side is a member;
- `NOT_LISTED`.

This is information only. It moves no verdict and no count. A passing star with any word but `NOT_LISTED` is named in the README with the
cluster, its type and the membership probability.

**What the words can show.** A listed member is not shown to be unbound: a true pair inside a cluster has both stars listed. A star that
is not listed is not shown to be alone: the list holds the groups its authors found, and loose young groups are often missing or cut
short. So for the three stars of addendum E, `BOTH_LISTED` would confirm the group from outside, and `NOT_LISTED` would leave the count
of addendum E as the only evidence. It would not clear them.

**Controls.** Each reply must contain a star known to be in the list, or it counts as cut off and is asked again. The same code, run on
the 360 published companions, must return the 26 systems of the other session, with the same clusters and the same side listed. Ids with
the last digit altered must find nothing.
