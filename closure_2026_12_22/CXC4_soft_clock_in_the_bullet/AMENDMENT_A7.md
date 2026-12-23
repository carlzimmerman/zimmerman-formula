# CXC4, amendment A7: the gap in the list. 6.3 per Mpc at wide passes, 7 per Mpc at all. No vote

2026-12-23, 06:27 EST, committed before any run of its list. Information only; adopts nothing; changes no gate word.

**Why.** The closing page's count without lone pairs takes, for each stiffness, the kindest reading of the Bullet there is. Two places of that count were never asked:

- **6.3 per Mpc at wide passes.** Starts 450 and 600 kpc off centre were run at 3.5 and 5 per Mpc (A1) and are being run at 8 and 10 (A6). At 6.3, where light, clusters and rotation curves together stand at only 4.7 and 5.0 errors, the count uses starts up to 300 kpc. Form B's own clock with a halo of about that size (0.5 Mpc) does get through at 600 kpc, seen from above (9.1). So the count may be unfair to the clock there.
- **7 per Mpc.** Between 6.3 (208 from the side) and 8 (12 from the side) the Bullet turns round completely. Nothing was run in between.

**Known before this page.** Everything of A1 to A6 that is in: at 8 per Mpc, 600 kpc off, from above, canonical: 3.0 at 3,580 km/s, started at about 5,000 km/s; at 10 per Mpc, 300 kpc, from the side, canonical: 0.2 at 4,976 km/s. The resting halos of 7 per Mpc end at 0.36 and 0.34 Mpc (alt 0.35 and 0.33).

**Cases** (`cxc4_seven.py`), theta 0.5, each footing with its own a0; collision, search, views and misfit unchanged:

| stiffness | offset at the start | view | speed, km/s |
|---|---|---|---|
| 6.3 per Mpc | 600 kpc | above | 2,700 and 4,740 |
| 6.3 | 450 kpc | above, side | 2,700 |
| 7 | 300 kpc | side, above | 2,700 |
| 7 | 600 kpc | above | 2,700 |
| 7 | 450 kpc | above, side | 2,700 |

18 cases. Every try between the two published speeds is read, as everywhere in this lane.

**With it, on the galaxy side:** light of lone galaxies, clusters and rotation curves at 7 per Mpc for theta 0.4, 0.5 and 0.8, by the same programs as the other settings (`../CLR1_closing_rule/addendum2_seven.py`).

**What it may change.** No word of the page. The page may say "shut at 6.3 per Mpc" only for the starts for which that is true. The closing page's count takes the new readings in, whichever way they go.

**Expected, written now:** 6.3 at 600 kpc from above WINDOW or CANNOT TELL (5 to 40), at 450 SHUT from above and CANNOT TELL or SHUT from the side; 7 at 300 kpc SHUT from above (130 to 190) and CANNOT TELL or SHUT from the side (25 to 120), at 600 WINDOW. With the start speed counted in, all of them 3 errors or more.

Termination line: CXC4 A7; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
