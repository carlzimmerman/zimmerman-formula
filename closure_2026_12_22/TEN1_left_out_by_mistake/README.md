# TEN1: the ten companions that the 262 list left out by mistake

2026-12-22. **Eight of the ten would be new, two had been listed before, none fails a check.** Nothing is published here; the live record
(10.5281/zenodo.25525206) says that ten stars are missing, and that stays true. kappa = 1/2 is FITTED.

| Gaia DR4 number | name | G | from its host | word | listed in |
|---|---|---|---|---|---|
| 1032805086248448896 | HD 65734 | 7.54 | 24.7", 3,439 AU | WOULD BE NEW | |
| 5663141154050406016 | CD-22 7360 | 9.91 | 23.9", 4,049 AU | WOULD BE NEW | |
| 1160118323608235904 | | 13.90 | 4.4", 697 AU | WOULD BE NEW | |
| 1675014812826922624 | | 14.58 | 10.5", 1,898 AU | WOULD BE NEW | |
| 2010442137922759168 | | 14.85 | 4.1", 470 AU | WOULD BE NEW | |
| 4501800177812729344 | | 15.23 | 6.8", 1,215 AU | WOULD BE NEW | |
| 1328261452818844160 | | 16.08 | 26.3", 5,021 AU | WOULD BE NEW | |
| 1885215631895364096 | | 16.95 | 4.1", 798 AU | WOULD BE NEW | |
| 431078239638600576 | | 18.62 | 8.5", 1,690 AU | LISTED BEFORE | Shariat et al. 2025 (triple), Zavada & Piska 2020 |
| 2157885341534242176 | | 17.21 | 6.5", 1,241 AU | LISTED BEFORE | SUPERWIDE, unvetted pair (82 %) |

All ten are in the group "Newtonian-bound", also against the centre of mass of their host pair. One (1160118323608235904) has radial
velocities for itself and a host star, and they agree (-1.0 +- 1.6 km/s). None is a listed member of a cluster. Three of the eight lie in
the part of the sky where one list of 2021 could only be read through a merged list that leaves out 0.2 % of its pairs. The masses behind
the groups come from the brightness; lane WMS1 of the same day tests that rule.

**Controls.** 14 stars of the two published lists went through the same run. They cover all 13 publications with a hit, and all 14 came back
with the status, the listings, the parallax, centre-of-mass and velocity results on record. With all positions moved by 60 arcsec and all
numbers altered, nothing was found.

**Departures from FROZEN_CRITERIA.md.**
- The file says "eleven lists with hits"; there are 13 publications. The rule for the controls was applied to all 13.
- The first run read positions and motions from `gaia_source`, which is blank for hosts with an acceleration solution (all among the
  controls), and stopped in the Washington step. They now come from `all_source_astrometry`, the table that the search used.
- Older numbers: every one of the ten has the same number in DR2, DR3 and DR4, so there was no unsearched number left. The Zenodo search was
  repeated today; OpenAlex, searched on 18 December, was not (its free daily allowance was used up).
- Guess on record: one or two fail, about four new. It was too low.

Files: `ten1_run.py` (prepare, run, literature, grade), `ten1_stars.csv`, `ten1_controls.csv`, `ten1_literature.csv`, `ten1_gaia_dr4.csv`,
`ten1.out`. The searches are the recheck's own scripts (`closure_2026_12_21/WIN2_corrected_records/catalogue_recheck/`), unchanged.
