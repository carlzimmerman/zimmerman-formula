# SUP2 FROZEN CRITERIA: do two galaxies pull like the two added up, on sky nobody here has used? And do three?

2026-12-22. Committed alone, before any DECADE shape was on disk and before any group of three was measured. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings canonical (a0 9.3603e-11) and alt (1.1312e-10 m/s^2) graded separately, never pooled.

## 1. Question
SUP1 (`../SUP1_do_two_pull_like_two/RESULT.md`): on KiDS-Legacy a lone pair bends light 1.174 +- 0.174 times as much as its two members taken alone. Laws that read the whole field of ordinary matter at once ask for 0.77, halos in a simulated universe give 0.96, a law acting once per galaxy adds up. LEANS TO ADDING UP, FRAGILE. Part A repeats this on new sky with other shapes. Part B asks the same of lone groups of three or more, where a whole-field law falls short by much more.

## 2. Seen before freezing, and not new
- All SUP1 numbers. So the joined number below is half seen; **DECADE alone is not.**
- Counts only: about 4,020 pairs by SUP1's rules on DECADE sky outside KiDS (3,383 north, 637 south); lone groups of three or more: about 224 on KiDS and 348 on DECADE sky within 0.6 dex. Coarse map of DECADE's selected objects; one test patch of 16,579 objects, no lensing computed.
- Forecast from those counts: error on Q about 0.18 for DECADE alone, 0.125 joined with KiDS.
- That halos of several bodies do not add in MOND is known (Bilek, arXiv:2408.02725). Lensing of groups against galaxies has a long literature; no claim of a first.

## 3. Data
- **Shapes:** DECADE (table delve_dr3.decade_shear, NOIRLab Astro Data Lab): cosmology sample, flags as the authors recommend, six columns, cells within 1.2 degrees of any DESI lone pair or single. Response per distance bin and cap as published (north 0.836, 0.771, 0.741, 0.621; south 0.844, 0.778, 0.748, 0.626). Every source stands at its bin's mean redshift 0.33, 0.505, 0.715, 0.91; a source counts if that is more than 0.2 behind the lens. Errors in response or redshift cancel in Q to first order, because pairs and singles have the same redshifts and use the same sources.
- **Galaxies:** DESI DR1 BGS group catalogue v1.0, star masses on one scale (MSS1's correction). KiDS cells of SUP1 are cut out for Part A.
- **Sky:** cells of 0.1 degree with at least a quarter of the median number of sources; fine cells of 0.02 degree with at least one source for random points. Lenses must stand in such a cell.

## 4. Part A, pairs
SUP1's rules for pairs, singles, matching, centres, rings, weights and jackknife, by its own programs, unedited (`sup1_grade.py`), with five draws of singles pooled from the start (100 singles per member, 50 random points per pair). Sign of the second shape number: fixed on singles only, by which sign gives them a positive signal.

**Joined number:** Q_J = (Q_K / e_K^2 + Q_D / e_D^2) / (1 / e_K^2 + 1 / e_D^2), Q_K = 1.174, e_K = 0.174. Reported whatever DECADE alone says. If Q_K and Q_D differ by more than 3 joint errors, the join is NOT EVALUABLE.

## 5. Part B, groups of three or more
- **Group:** 3 to 8 galaxies with measured redshift, log star mass 10.5 to 11.6, 0.08 < z < 0.45, linked by projected distance below 300 kpc and 500 km/s, all within 0.6 dex. **Lone:** no other measured galaxy above the lightest member less 0.4 dex within 1 Mpc and 1000 km/s of any member; no unmeasured target within 300 kpc of a member brighter than that member + 0.5 mag.
- Shear round the star-mass centroid. Sum: every member replaced by 100 singles (5 draws of 20) matched as in SUP1, each centre shifted by the member's own distance from the centroid. Singles are SUP1's kind up to log star mass 11.6.
- KiDS and DECADE measured apart, joined as in Part A (neither has been seen).
- Q_law: point masses of 1.3 star masses at the real projected places, depths from simulated groups, flux as in SUP1. Q_stuff: the same groups in UniverseMachine on Bolshoi-Planck.

## 6. Hot gas, the law's way out
SUP1's forecast gives systems and singles the same gas per star. Hot gas per halo mass rises with mass in X-ray groups, about as M^0.3. If that gas outweighed the stars everywhere, a whole-field law's Q would rise by N^0.15: 1.11 for pairs, 1.18 for three. **Q_law,gas = Q_law x N^0.15** is graded beside Q_law as the law's best case.

## 7. Words, per footing, for DECADE alone (A), joined (A), joined (B); e = its error
As SUP1 section 6: **LESS THAN THE SUM** (Q + 3e < min(1, Q_stuff)), LEANS LESS (2e); **ADDS UP, WHOLE-FIELD LAW OUT** (Q - 3e > Q_law), LEANS TO ADDING UP (2e); both sides at 2e: BETWEEN; neither: CANNOT TELL. To "LAW OUT" is added "EVEN WITH HOT GAS" if Q - 3e > Q_law,gas.
**One number for everything:** lambda = 0 if a system adds up as the simulated halos do, 1 if it falls short as the whole-field law asks; lambda = (Q_stuff - Q) / (Q_stuff - Q_law) from A joined and B joined, inverse-variance mean. **CLOSED AGAINST WHOLE-FIELD LAWS** if lambda + 3e < 1; **CLOSED FOR A SHORTFALL** if lambda - 3e > 0; otherwise OPEN, with the number. B's groups and A's pairs share no system.
FRAGILE if a stress row gives the opposite direction at 2e, or the word is lost in more than half of the rows. Rows (A): SUP1's eleven where they exist (north and south cap in place of old and fresh sky); sources of the two farthest bins only; pairs also up to 11.6 and 0.6 dex. Rows (B): exactly three; not all red; rings within 400 and beyond 250 kpc.

## 8. Checks before the pair signal of DECADE is read
(a) planted Q of 1.00 and 0.71 returned within 0.01; (b2) singles split by galaxy into two halves agree within 3 errors; (c) cross shear of pairs and singles p > 0.01; (d) **known answer:** the DECADE program run on KiDS sky's own SUP1 catalogue and shapes gives SUP1's Q back exactly; (e) singles on DECADE against singles on KiDS, same star masses: ratio of the sums reported, 1 within 3 errors, otherwise the cause is sought before the pairs are read; (f) MUTATE, one member only gives twice Q; (g) row counts of ten random cells against the server. If (a), (b2), (c) or (d) fails: NOT EVALUABLE.

**Second program, blind:** a separate agent gets the question, the data and these rules, not SUP1's or this lane's results, and writes its own code from the raw shapes. If its word for DECADE alone differs, the milder word is kept.

## 9. Odds on record
DECADE alone: CANNOT TELL 0.72, LEANS TO ADDING UP or more 0.22, LEANS LESS or more 0.06. Joined pairs: LAW OUT 0.2, LEANS TO ADDING UP 0.5, CANNOT TELL 0.28, less 0.02. Lambda: CLOSED AGAINST WHOLE-FIELD LAWS 0.4, OPEN 0.59, CLOSED FOR A SHORTFALL 0.01.
