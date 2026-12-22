# WBC18 addendum C: eight more tables of pairs

Written 2026-12-21 after the result (79 of 185 stars passing) was known, and committed alone before any star was compared with the
tables below. Only their column names and row counts have been read. This addendum can only remove stars.

**Why.** The session that corrects the two published lists checked them against eight tables that this lane never used. It found one
star of the published 262 in SLoWPoKES-II that no list of this lane contains. So the 185 stars need the same look.

**Tables** (VizieR, small queries, nothing downloaded in full except answers of a few hundred lines).

| table | rows | epoch | radius | ids |
|---|---|---|---|---|
| SLoWPoKES, Dhital+2010 (J/AJ/139/2566/table3) | 1342 | 2004 | 3.0" | none |
| SLoWPoKES-II, Dhital+2015 (J/AJ/150/57/table3) | 105537 | 2004 | 3.0" | none |
| GAMBLES, Oelkers+2017 (J/AJ/153/259/binaries) | 543 | 2015.0 | 3.0" | none |
| Deacon+2014 (J/ApJ/792/119/table2) | 92 | 2000.0 | 3.0" | none |
| Medan & Lepine 2023, pairs closer than 2.5" (J/AJ/166/218/table1) | 235269 | 2016.0 | 1.0" | DR3 |
| Mugrauer 2019, companions of planet hosts (J/MNRAS/490/5088/table4) | 207 | 2015.5 | 1.0" | none |
| Mugrauer & Michel 2020 (J/AN/341/996/table3) | 221 | 2015.5 | 1.0" | none |
| Mugrauer & Michel 2021 (J/AN/342/840/table3) | 119 | 2016.0 | 1.0" | none |

The two large tables are asked only for the surroundings (30") of the companions, and Medan & Lepine also by every id of the chain.

**Rule.** As in addendum A: a hit counts if the table puts C in one pair **together with A or B**. C listed with another star only is
written down but does not count. Four of the small tables (Deacon, Mugrauer) list companions without their primary: there a
match of C counts, and the named primary is looked at by hand. Same star as before: within the radius and nearer to C than to A or B.
Counted hits get the verdict `CATALOGUED_EXTRA`. The count with and without this addendum is given.

**Controls.**
1. Row counts of the small tables equal the server's. Every query for a large table ends with a star that is known to be in it; an
   answer without that star is not used.
2. Known answers, found by the other session with separate code: 5152057848465273344 must come back from SLoWPoKES-II, and
   2441224471487855616, 332191397950945408, 5554511986503656576 and 5879884071619410304 from Medan & Lepine, each with our own host.
3. Positions shifted by 60", asked again from the server, must give no counted hit.
