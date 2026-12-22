# WBC18 addendum A: more lists of pairs and triples

Written 2026-12-21 after steps 0 to 4 and 6 to 9 of `FROZEN_CRITERIA.md` had been run (79 of 185 stars passing, SIMBAD not
answering), and committed alone before any star was compared with the lists below. It can only remove stars.

**Why.** Two kinds of list were missing from step 4: pairs and triples found directly in Gaia DR2 or DR1, and wide pairs around
stars that Gaia sees wobble. 19 of the 79 stars lie where one of them (Zavada & Piska) searched.

**Lists.**
1. Zavada & Piska 2021 (AJ 163, 33), trinaries and quaternaries from Gaia DR2, |b| > 25 degrees.
2. Their merged list of pairs (`mergedcatalogue2.csv`, DR2 ids only): their own pairs, SUPERWIDE, Zavada & Piska 2020,
   Jimenez-Esteban+2019 and Sapozhnikov+2020.
3. Tokovinin 2022, resolved Gaia triples within 100 pc (J/ApJ/926/1).
4. Nagarajan & El-Badry 2024, wide pairs around astrometric binaries (10.5281/zenodo.12791391).
5. Andrews+2017, wide pairs from Gaia DR1 (J/MNRAS/472/675).
6. Jimenez-Esteban+2019, pairs and groups of bright stars (J/AJ/157/78), and Oh+2017, co-moving stars from DR1 (J/AJ/153/257).

**Rule.** Same two paths as steps 2 and 4 (full id chain; position within 1.0" at the list's epoch, and nearer to C than to A or
B; list 2 has no positions, so ids only). A hit counts if the list puts C in one pair or group **together with A or B**. C listed
only with other stars is written down but does not count: lists 5 and 6 hold loose groups many parsecs across. Counted hits get
the verdict `CATALOGUED_EXTRA`, and the final count is given with and without this addendum.

**Controls.** Row counts equal those of the servers. Positions shifted by 60": 0 matches. The two kinds of path agree wherever a
list has both ids and positions. The same code run on the published 262 and 98 stars must find again at least one star that is
already known to be in list 2 (a SUPERWIDE pair) and one in list 5 or 6 (found the same evening by the session that prepares the
corrected records, with separate code).

**Not checked.** The authors' full DR2 pair file is 737 MB and is not downloaded; list 2 is their own short version of it, limited
to pairs they call unambiguous.
