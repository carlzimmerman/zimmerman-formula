# WBM22 result: of WBM20's 338 strongest candidates 27 are known doubles and 37 are suspected ones; for 274 the catalogues we searched report no companion

2026-12-26. Rules first (9765bc3c6c), departures D1 to D5 (7c319153a7), labels of the tables before any row was read (9a1d6b408c). **Information only: adopts nothing, moves no gate word.** No speed was read and no law of gravity tested. No star is named in this folder. **SIMBAD is still OPEN**, so the counts can only shift toward KNOWN or SUSPECTED. **Added 2026-12-29: SIMBAD has answered everything and changes no count (sections 7 and 8).**

## 1. The answer

| class | stars | what it means |
|---|---|---|
| KNOWN | **27** | somebody measured a companion inside 2,000 au that is not the wide partner |
| SUSPECTED | **37** | on a list of candidates only |
| WIDE PARTNER ONLY | 145 | listed as a double, but for the wide partner we have |
| NO COMPANION REPORTED | 35 | found, no companion named |
| NOT FOUND | 94 | in none of the tables, so nothing can be said |

- **Known by:** the Washington list 16, El-Badry et al. 2021 five, the Multiple Star Catalog five, eclipses three, orbits in Gaia DR3 two, speckle or adaptive optics three (a star can have several).
- **Where people have looked, our signs hold up.** Nearer than 100 pc 8 of 27 are known and 10 more suspected; brighter than magnitude 11 it is 11 and 2 of 41. Farther than 100 pc and fainter than 11, few have been looked at.
- In the lists without Gaia numbers 0.7 per cent of stars without any sign have an inner companion (11 of 1,688, same distance and brightness).

## 2. Seen on the way: 72 have a second star of their own in Gaia DR4

Within 1.5 arcsec of 72 of the 338 stands another DR4 star that moves along as a bound one would (middle distance on the sky about half an arcsecond). WBM20's search for third stars missed them: it asked for equal parallaxes within 6 errors and for a slow motion, and where two images overlap Gaia's parallaxes and errors are not good enough for that. 17 of the 72 are already KNOWN or SUSPECTED, **55 are not. That leaves 219 stars where only the signs speak.** This count was not in the rules; its limits (motion within three times the escape speed plus 3 mas a year) were set once and not tuned.

One star of the 338 is probably no candidate at all: a brighter foreground star 1.1 arcsec away, at a quarter of the distance, can make both signs by itself. A second one has a neighbour that does not move along either.

It does not touch the wide-pair reading (WBM21 A1), which uses only stars with a clean RUWE and no double image.

## 3. Tests

| test | result |
|---|---|
| known ones come back by place, tables with one star a row | 8,926 of 8,943 (99.8 %) |
| the same, tables of pairs | 67 %: the place is the first star's only, as said in D1 |
| each batch asked by number holds a star known to be there | yes, all batches used |
| false matches by chance, places moved by 1 to 5 arcmin | 0.05 in the lists without numbers, about 0.2 in all others together |
| tables that came | 348 of 356; the open ones cannot name a companion (LABELS.md) |

El-Badry et al. 2021 was read from the full copy on this computer, because VizieR's was cut off at 50,000 rows.

## 4. Why SIMBAD is missing

The data centre in Strasbourg has taken its servers offline because of a cybersecurity incident (its own notices). Of the two mirrors it names, one cannot be reached and one does not reply. A program asks both every ten minutes. SIMBAD can be asked about 228 of the 338 at most: it does not hold DR4's numbers, and 110 stars have no older one that we know.

## 5. How this may be told

"For 274 of our 338 strongest candidates the catalogues we searched report no companion." **Never "new" or "discovered":** papers without a table in VizieR were not searched, 94 of the 274 were found nowhere, and 55 have their second star in Gaia's own table.

## 6. Files

`wbm22_columns.py`, `wbm22_numbered.py`, `wbm22_place.py`, `wbm22_old_numbers.py`, `wbm22_rows.py`, `wbm22_eb_sep.py` (look-ups); `wbm22_sort.py` (classes); `wbm22_test.py`; `wbm22_neighbours.py`, `wbm22_neighbours2.py` (section 2); `wbm22_simbad.py` (waiting). Tables of stars stay outside the repository.

## 7. Added 2026-12-28: what SIMBAD says

One mirror answered in the night of 27 to 28 December. All 63 batches of the first kind of question (name, place, main type) are in: 338 stars asked for by 466 Gaia numbers. `wbm22_simbad_types.py`, `wbm22_simbad_types.out`.

- **SIMBAD knows 107 of the 338,** every one within 3 arcsec of our place. 56 are plain stars, 40 stars with a large motion, 7 young or variable stars or of odd spectrum, 4 double.
- **The four it calls double** (two by their spectrum, two resolved) **were KNOWN already.** No class changes: 27 known, 37 suspected, 145 wide partner only, 35 no companion reported, 94 not found. None of the 94 is in SIMBAD under a number we have.
- **Still open:** SIMBAD's longer list of types and of names for each star. A star whose main type is plain can still be marked double there, so the counts can only shift toward KNOWN or SUSPECTED. The program goes on asking.
- The rule for reading the types was written after the types had been counted as a whole, and before they were laid beside the stars.

## 8. Added 2026-12-29: SIMBAD's longer lists, and SIMBAD is closed

All 63 batches of names and all 63 of types are in (`wbm22_simbad3.py`, `wbm22_simbad_all.py`, `wbm22_simbad_all.out`).

- **21 stars carry a double-star type or name anywhere in SIMBAD.** 12 of them were KNOWN, 1 SUSPECTED and 8 WIDE PARTNER ONLY already. None had been left without a word. **No class changes: 27 known, 37 suspected, 274 with no companion reported.**
- For the 8, SIMBAD does not say which companion is meant; the tables of step 7 name only the wide partner we have. They stay where they are.
- The lists cover 105 stars, two fewer than the main types; why is not known.
- **The long wait was a fault of ours, not SIMBAD's.** The program asked for the types first, in a form the mirror never answers, and gave up each time before it came to the names. Asked in another way everything came within ten minutes. The same Gaia numbers went to the same mirrors, nothing else.
