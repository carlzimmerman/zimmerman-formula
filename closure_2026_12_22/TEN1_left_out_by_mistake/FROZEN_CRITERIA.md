# TEN1 frozen criteria: the ten companions that the 262 list left out by mistake

2026-12-22. Committed alone, before any of the missing checks was run for these stars. Information only: publishes nothing, adopts
nothing, moves no gate word. kappa = 1/2 is FITTED.

## The stars

Version 1.2 of the 262 list (10.5281/zenodo.25525206) says that ten companions are missing because a look-up in Pan-STARRS had failed.
Gaia DR4 numbers:

431078239638600576, 1032805086248448896, 1160118323608235904, 1328261452818844160, 1675014812826922624, 1885215631895364096,
2010442137922759168, 2157885341534242176, 4501800177812729344, 5663141154050406016

**Known before this file.** From the tables of 18 December: no Washington entry in the direction asked then, no double-star name in
SIMBAD (searched by position), no hit by DR4 or DR3 number in Zenodo, OpenAlex or Skydex, all ten found again in their own fields with no
decoy, all ten in the Newtonian group. From 22 December: the Pan-STARRS position fits. **Not known:** their parallax check, and whether
any of the 29 lists has them.

## The checks, with the rules of version 1.2 unchanged

1. **Parallax** (Gaia DR4 `gaia_source`, the rule of addendum B): host pair's weighted parallax at least 10 errors and at least 4.5 mas;
   companion's at least 5 errors; the two differ by less than 3 errors, with 0.05 mas added in square.
2. **Older identifiers**: DR4 to DR3 to DR2 by Gaia's own cross-match tables, for the companions and their hosts.
3. **The 29 lists**, by identifier and by position, with the code of the recheck (`WIN2_corrected_records/catalogue_recheck/`), and its rule
   for what counts: vetted, candidate only, or in none.
4. **Washington Double Star Catalog**, in both directions, first and last measurement.
5. **Zenodo and OpenAlex** by the older identifiers, where they differ.
6. For information, no star removed: listed members of clusters or moving groups; speed against the centre of mass of the host pair;
   radial velocities by the rule of WBC17; whether a star lies in the reach of the two lists that were read only in part.

**Controls.** The same run also gets 14 companions that are known to be listed, chosen by a fixed rule (for each of the eleven lists with
hits, the first star by number that has it, then the next ones by number until there are 14). All must come back with the status they have
in `win2_status.csv`. With all positions moved by 60 arcsec and all identifiers altered the run must find nothing.
If a control fails, no star gets a word until the fault is found and named.

## Words

- **WOULD BE NEW**: passes 1, 4 and 5, and is in none of the 29 lists.
- **LISTED BEFORE**: passes 1, and a list has it (vetted or candidate only).
- **FAILS**: fails 1 or 4; the check is named.

A guess, for the record: 42 of 304 stars failed the parallax rule, and 134 of the 262 that passed had been listed. So about one or two
of the ten should fail, and about four should be new.

## What follows

Nothing is published here. The live record stays as it is; what it says about these ten remains true. If some would be new, they can go
into a later version or the next list, and only on Carl's yes.
