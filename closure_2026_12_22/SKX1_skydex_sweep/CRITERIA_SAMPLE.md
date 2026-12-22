# SKX1, part A: how many Skydex findings hold up (rules fixed before any sampled page is checked)

Skydex (skydex.org) is a public site where anybody can post object discoveries. Its own checker looks at format, duplicates and catalogue matches, not at whether a claim is true. This part estimates how often the claims are true.

**Pages.** The live state of 22 December 2026 (commit 7984b8e875): 2,008 pages, 780 follow-ups, 47 waiting requests.

**Whole-site checks (every page that has the needed data).**
1. A Gaia source number contains its own sky cell (number // 34359738368 = HEALPix level 12, nested). It is compared with the position the page states; "agrees" means within 2 arcmin.
2. The stated orbital period is compared with Gaia DR4's own orbit tables; "agrees" means within 1 per cent.
3. Pages on TESS planet candidates are compared with NASA's planet tables.
4. Follow-ups written by somebody other than the finder are counted and sorted.

Order of work, stated plainly: checks 1 to 3 had already been run when these rules were written (they have no pass line, they are counts). No page of the random sample had been checked.

**Random sample.** Population: live pages that claim something positive, i.e. not withdrawn, not ours, and whose claim type does not contain null, limit, refutation, audit, correction or non-detection. 42 pages are drawn with Python's `random.Random(20261222).sample` from the slugs in alphabetical order. The draw is not repeated or edited.

Each page gets one word:

| word | meaning |
|---|---|
| HOLDS | the object or data are real, the central number is reproduced from public data (inside the page's error or 10 per cent), no earlier report found, and the wording is no stronger than the evidence |
| HOLDS, NOT NEW | as above, but an earlier report exists that the page does not credit |
| OVERSTATED | the numbers are right, the interpretation is stronger than the evidence |
| WRONG | the central claim is contradicted by public data |
| NOT CHECKABLE | the decisive data cannot be reached by a database query (images, raw spectra, light curves); what was checked is listed |

A page that calls itself a candidate is judged as a candidate. Where the page's own corrections section already concedes the point, that counts for the page, not against it. "NOT CHECKABLE" is never counted as a pass or as a failure. The result is quoted as counts, with a 95 per cent range (Wilson) for the checkable ones.

**Limits stated in advance.** Database queries only, no image or light-curve files. SIMBAD did not answer on the day of the check; VizieR (Harvard copy), NED, IRSA, Gaia, NASA's planet tables, the Minor Planet Center, JPL and arXiv did. The checks are done by AI agents and by us, not by an outside referee.
