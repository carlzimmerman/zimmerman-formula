# WBC18 addendum D: companions of TESS planet-candidate hosts

Written 2026-12-22 and committed alone before any star was compared with the three tables below. Only their column names and row counts
have been read. This addendum can only remove stars.

**Why.** SIMBAD's name service calls one of the 79 passing stars, 6778010592741413376, TOI-168: TESS listed it as a possible planet host.
Lists of companions of such stars name the planet host as the primary, so our host pair would be listed there, not our companion. The
tables of addendum C were therefore compared with the host stars too (after its run, no match), but later lists of this kind were missing.

**Tables** (VizieR, small queries).

| table | what it lists | rows | epoch | radius |
|---|---|---|---|---|
| Behmard+2022 (J/AJ/163/160/table1) | planet-candidate hosts that have companions | 170 | J2000 | 3.0" |
| Mugrauer+2022 (J/AN/343/24017/table3) | companions of such hosts | 137 | 2015.5 | 1.0" |
| Mugrauer+2023 (J/AN/344/55/table3) | companions of such hosts | 149 | 2015.5 | 1.0" |

**Rule.** All three stars of every system (C, A and B) are compared by position. A match is looked at by hand: if the list joins C and a
host star of ours in one system, in either order, the star gets `CATALOGUED_EXTRA`. Any other match is written down and does not count.

**Controls.** Row counts equal the server's. Five rows of each table, used as if they were our stars, must be found again. Positions
shifted by 60" must match nothing.
