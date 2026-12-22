# Carl's decision, 2026-12-22: gate G12 (the Gaia DR4 Milky Way rotation curve) reads FAILS on the alt footing

**Decision.** From 2026-12-22 the word of G12 is **FAILS** on the alt footing. On the canonical footing it stays **NOT DECIDED**.

**Card.** The two footings no longer have the same card; they are not pooled.

- canonical: **9 PASS / 4 FAILS** (G0b, G2, G10c, G11a) **/ 4 NOT DECIDED** (G12, G13a, G15, G16), unchanged;
- alt: **9 PASS / 5 FAILS** (G0b, G2, G10c, G11a, G12) **/ 3 NOT DECIDED** (G13a, G15, G16).

**Why.** By the rule of 21 December (b) (`CARLS_DECISION_2026-12-21b_G12_WHO_DECIDES.md`) published Gaia DR4 measurements decide this gate; a row goes against form B if every published vote on it does, and one such row is a fail.
Brooks et al. (arXiv:2612.27403) give the Milky Way's mass inside 50 kpc from halo stars with DR4 motions. It means 169.5 +- 3.0 km/s, or 167.7 +- 2.9 and 168.0 +- 3.3 for two other ways to remove the Sagittarius stream.
Form B's sealed band at 50 kpc on alt is 183.8 to 192.4 km/s, which is 4.7, 5.5 and 4.8 sigma higher; the line is 3. No other DR4 value at 50 kpc is published. On canonical the band is 176.1 to 184.5, at 2.2, 2.9 and 2.5 sigma: no vote against
(lane SWP1, `closure_2026_12_21/SWP1_every_paper_since_gaia_dr4/`, origin b2191906b4).

**The note that stands beside the fail.** The vote is fragile. The paper fixes the outer slope of its star counts at 4.55, but the formula it puts it in gives only 3.3 to 4.0 at 35 to 50 kpc, while the counts it cites have 4.55 all the way out. With
those counts its own method gives 176 to 181 km/s, and the vote needs 174.7 or less. This was worked out by this project after the vote was seen, it helps form B, and it does not move the word. A blind second calculation was started on 22 December;
SWP1's RESULT.md will record what it finds, whichever way it goes.

**Order of events.** The rule was public (5fb3b9548d) before the search that found the paper. This decision was taken after the vote was known. It adds a fail.

**The reachable maximum falls by one on each footing:** to **11/17** on the adopted rules (the nine passes, G15 and G16) and **10/17** with the present theory (the nine passes and G15). Under the rule of 21 December (b) a published vote against
form B excludes a pass for as long as it stands. On alt that is Brooks et al. at 50 kpc; on canonical it is Monari et al. (arXiv:2612.31334) at 20 kpc. On canonical this has been so since that rule was adopted; it was not noticed then, and the 12/17
and 11/17 printed until today are too high by one. Check: `g12_reach.py`, where future data that follow form B exactly still leave the gate at NOT DECIDED on both footings.

**What could change it.** On alt, another published DR4 measurement at 50 kpc that does not go against form B makes the votes differ, which reads NOT DECIDED; a corrected version of the paper is scored again. On canonical, one row on which every
published vote goes against form B makes it a fail; Monari et al.'s whole curve, once its covariance is out, is the likeliest.

**Scope.** `STANDING.md` gets one item. Not edited: `README.md`, whose card is that of 21 December; the gate's criteria and table (ARA3); the sealed rows; both scorers; the flagship paper and every deposit kit (a deposited paper changes only by a
new version, which needs its own dated decision). The public website is not synced.

This file is committed alone, before the edits. kappa = 1/2, 5.41 and L* FITTED; nothing here says the data favour the framework.
