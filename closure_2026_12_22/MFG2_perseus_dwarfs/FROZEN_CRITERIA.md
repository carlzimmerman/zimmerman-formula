# MFG2 frozen criteria: how far have star clusters sunk in the dwarf galaxies of the Perseus cluster?

2026-12-22. Committed before any radius of a cluster system, or any distance of a cluster, of this sample was read. Repeats MFG1's question on other galaxies, with other data.
Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings canonical / alt (a0 = 9.3603e-11 / 1.1312e-10 m/s^2), never pooled.

## 1. Worlds

L, H and S as in MFG1: the law on stars alone (g^2/(a0+g) = g_N); a movable cold halo of the same pull; the same pull from something stiff. L follows form B's written rule: no effect of an outside pull.
**E** is new: the law on stars alone WITH the pull of the Perseus cluster in it, as AQUAL has it. Simple version, fixed here: the strengthening nu is taken at sqrt(g_N^2 + g_Ne^2), where g_Ne belongs to the
cluster's measured weight (6.65e14 Msun inside 1.79 Mpc, concentration 5) at 1.2 times the distance on the sky. In this sample the outside pull is 0.7 to 2.4 a0 and the galaxies' own ordinary pull 0.005 to 0.2 a0,
so in E the law strengthens the pull 1.8 times, against 12 times (galaxies below 1e8 Msun) and 5 times (above) in L. E is graded like the others.

## 2. What the tables hold

- `J/A+A/703/A184/tablea2` (Saifollahi et al. 2025, arXiv:2503.16367): 1,083 dwarfs; 866 with a number of clusters N; **only 77 with a radius R_GC**, not 1,083. No unit is given for R_GC; the paper plots kpc. If the median of the
  column is not between 0.5 and 10, stop and find out.
- How R_GC was measured: point sources brighter than the turnover of the cluster brightnesses (I_E = 26.6 plus dust, about 1.3e5 Msun), counted in rings; an exponential profile fitted with the background taken off; rings inside three
  first-guess radii; 1,000 repeats, a galaxy is kept if at least 100 of them converge. It is a measurement for each galaxy, **not** a fixed ratio to the galaxy's size, so it can decide something. It needs 10 clusters or more
  (178 galaxies have them; 104 of those got no radius). About 0.4 N clusters enter each radius: chance error about 0.31 in the natural log at the median.
- Galaxies with a radius are richer, heavier and, at equal number and mass, larger than those without (logistic slope 1.9 +- 0.8 per unit of ln size). In the brightest dwarfs clusters inside 500 pc can be missed. The nucleus is not taken out.
- Galaxy data: `J/A+A/697/A12` tables a1 to a3 (Marleau et al. 2025). Mass and radius of the galaxies are taken from A184.
- **Sealed, not queried:** `J/A+A/703/A184/tablea2` columns `Euclid RGC E_RGC e_RGC`; `J/A+A/697/A12/tablea2` columns `ID NGC e_NGC NNSC+GV` (clusters inside 1.5 radii and inside a third of the radius: together with N they give a distance).
  Asked so far: `Euclid RAJ2000 DEJ2000 logMstar Re NGC e_NGC`; the names of the rows with `RGC > 0`; `ID n_ID Morph GC-rich Nucleated Disturbed`; `ID n_ID IEtot Re e_Re n e_n AR muIE-0`; `ID EC(IE) Flag`.

**Not blind.** Known: SSC1's result; the abstract of 2503.16367 (ratio about 1 for diffuse, 1.5 to 2 for compact dwarfs); the abstract of 2612.13539 (clusters sink less than ordinary halos expect in 35 per cent of Perseus dwarfs). Read while
preparing, in words and without values: R_GC grows with stellar mass; R_GC over size falls towards light galaxies; at equal mass R_GC hardly depends on the galaxy's size; above 1e8 Msun nucleated dwarfs have smaller R_GC; single
galaxies scatter widely; two galaxies (EDwC-0403, EDwC-0791) show many point sources inside their half-light radius. The authors expected about 3 kpc at 10^9.5 Msun; for five galaxies their radii are on average below Hubble's. **Not seen:** any value of R_GC of a galaxy or of a stack, any figure, any table body.

## 3. Sample

A radius published; early type; not disturbed; no strong neighbour light (flag below 3); N of 10 or more; stellar mass 1e7 to 4e9 Msun; effective radius 0.9 kpc or more; Sersic index 2.5 or less. **59 galaxies**, 19 of them below
1e8 Msun, 56 with a nucleus. Median mass 3.3e8 Msun, radius 1.9 kpc, N 25.

## 4. Statistic

Sinking time depends on the mass and the size of the galaxy and on nothing else in these tables. So a trend with sinking time "at fixed mass and size" does not exist here, and a rule for start sizes that
depends on mass and size can imitate any smooth trend. What is left is the bend: in L and E clusters of light, large dwarfs sink nearly all the way and those of heavier ones hardly at all, with a sharp change near 1e8 Msun. A power law cannot follow that.

- Observed: y = ln(R_GC / R_e). Error: mean of the two published errors over R_GC, with 0.15 added in squares for the galaxy's own size and mass.
- Expected, per world: start radius s (R_e / 1.9 kpc)^p (M / 3e8 Msun)^q in effective radii, times (M / 1e8 Msun)^k below 1e8 Msun. s from 0.35 to 9, p from -2 to 1.5, q and k from -1 to 1, all free in each world. The start sizes of single galaxies scatter round this rule by a free amount
  (0.1 to 0.9 in ln), and the chance of each y is summed over that scatter: in L and E it is blown up in light galaxies, which is part of what those worlds predict. Search: whole grid, then the best places refined. The break k is there because without it a start rule with a
  break at 1e8 Msun, with no sinking at all, passes for L in up to a third of the made-up samples. One start size for all galaxies is not used: the words of section 2 already say it is wrong.
- From MFG1's orbits to a published radius: `mfg2_emulate.py`. Distances in space after 10 Gyr, weighted with the cluster masses above the turnover (log-normal, 1 magnitude wide), seen from all sides, blurred by 0.1 R_e, then
  the paper's own fit (exponential, rings inside three radii, 10 kpc at most). Clusters that arrive within 0.05 R_e count as one source in every world.
- Orbits: MFG1's program and its final calibration, 10 Gyr, no pull between clusters, for each of the 59 galaxies at its own mass, radius and Sersic index (0.6 to 2.4 in steps of 0.2; MFG1's own grid has 0.8, this sample's median is 1.3), start sizes 0.6, 1, 1.5, 2, 3, 4.5,
  6.5 R_e and cluster masses 1.2e5 to 3e6 Msun, kept as distances in space r3[galaxy, start size, cluster mass, orbit] in kpc. World E: the same with g and nu changed as in section 1. If only grids in mass and radius are at hand, they must cover log M 7.25 to 9.75, R_e 0.9 to 5 kpc and
  Sersic 0.8, 1.2, 1.6 and 2.0, and are read between grid points in the logarithms.
- D = difference of the best -2 ln L of two worlds.
- Printed as information: slope of y on the shrinking that L expects, at fixed ln mass and ln size (1 if L is right, 0 if nothing sinks).

## 5. Words, per footing

- **Each world**: its best -2 ln L minus that of a smooth surface without physics (quadratic in ln mass and ln size, 6 numbers), graded with 1,000 made-up samples from the world's own best fit: p of 0.05 or more HOLDS; 0.0027 to 0.05 STRAINED;
  below FAILS. If the light galaxies need a median start above 4 R_e, the word gets the addition NEEDS FAR STARTS.
- **Two worlds**: |D| of 6 or more and the same sign in at least 95 per cent of 1,000 redraws of galaxies: PREFERRED; |D| of 6 or more only: LEANS; else CANNOT TELL. L against E and H against S get no word (section 6).
- **FRAGILE** if a word changes in any of: friction x 0.67 or x 1.5; stellar masses x 2 or / 2; clusters 8 Gyr old; turnover 0.3 mag brighter or fainter; clusters that arrive stay separate sources (L, E); clusters pull on each other (their mass is about 6 per cent
  of the stars' in the light galaxies); halo cut at 3 R_e (H); clusters beyond the tidal radius removed (medians for light galaxies: 1.8 R_e in E, 4.6 in L); break of the start rule at 6e7 or 2e8 Msun instead of 1e8; a scatter of start sizes of its own below 1e8 Msun; only N of 15 or more; only
  tables' flag 0; without the two galaxies named in section 2; without the 5 galaxies that weigh most in D.
- **Which galaxies got a radius** can bend the result. Check: the ratio of the two papers' counts (inside 1.5 R_e / all) for the 105 galaxies that pass the same cuts with or without a radius. It has little power (told apart in at most 0.3, section 6), so it gets no word of its own;
  but if it speaks against the main word with |D| of 6 or more, the main word becomes CONTESTED.

## 6. What this sample can tell: made-up samples, before any radius was read

`mfg2_power.py`, circular orbits with MFG1's friction (its calibration of 18:22 on 22 December, L 0.77), true start sizes scattering by 0.3 in ln. Share of made-up samples in which the true world wins by 6 or more, lowest and highest over three
true start rules (1.6 effective radii everywhere; 3 kpc everywhere; falling below 1e8 Msun) and both footings, 40 samples each:

| truth | over L | over E | over H | over S |
|---|---|---|---|---|
| L | | 0.00 to 0.15 | 0.90 to 1.00 | 0.97 to 1.00 |
| E | 0.00 to 0.12 | | 0.75 to 1.00 | 0.93 to 1.00 |
| H | 0.23 to 0.82 | 0.12 to 0.78 | | 0.00 |
| S | 0.15 to 0.62 | 0.07 to 0.75 | 0.00 | |

A wrong world wins by 6 or more in at most 0.03. With start sizes scattering by 0.5 instead of 0.3 (canonical, 20 samples each): L over H 0.95 to 1.00, E over H 0.80 to 1.00, H over L 0.50 to 0.75, S over L 0.40 to 0.80, wrong at most 0.05.
Part of this power is the wider spread that L and E make among light galaxies; hence the variation with a scatter of its own for them.
**So the sample can decide one thing: is the wake that sinks clusters made and strengthened as the law on stars says (L or E), or does the extra pull come from a halo or from something stiff (H or S)?** If L or E is true it should show clearly; if H or S is
true, L and E are shut out in 0.07 to 0.82 of the cases. It cannot tell L from E, nor H from S: LOW POWER, no word for these two pairs. All of it hangs on the 19 light galaxies, which are the richest of their kind.

KNOWN-ANSWER TESTS, before opening: the table above is made again with MFG1's final orbits and with the real errors; a pair told apart in fewer than half of the made-up samples, whichever of the two is true, is marked LOW POWER.

## 7. What a galaxy cluster changes

Tides take the outer clusters, most in E; dwarfs that fell in early lost part of their halo (variation of H); stars may have spread after gas loss, which makes R_GC / R_e smaller without any sinking, more so in light galaxies (this imitates L and is not removed by
any variation here: it must be named beside any word that favours L or E). Ages are not known. Clusters between the galaxies are in the background that was taken off.

## 8. Looked at and left out: single clusters in Virgo and Fornax

The table with the 6,653 single clusters of the Perseus dwarfs is not public. The Hubble surveys of the Virgo and Fornax clusters do list single clusters (`J/ApJS/180/54/table4`, `J/ApJS/221/13/table2`), so heavy and light clusters of the
same galaxy could be compared without any start rule. Made-up samples (`mfg2_single_power.py`; 39 Virgo galaxies of 1e8 to 5e9 Msun with 1,225 candidates; canonical, 24 samples a row) say that only the law over the stiff field
would show (0.83; E 0.67): movable halo over stiff field 0.04, law against movable halo 0.08 at most, and a true stiff field is never shown and is beaten by a wrong world in up to 0.12. Those galaxies are heavy and dense: the clusters that sink vanish into the middle, the ones left look the same in every world.
It cannot settle what Perseus leaves open (H against S), so it is no part of this lane. Only the number of candidates per galaxy was asked for; all positions and distances stay unread for a later lane. The paper's own radii of
stacked galaxies (its table 1) stay unread too; they may be printed beside the result after the words, as information.

## 9. Odds written beforehand

L against H and L against S CANNOT TELL 0.60, L or E ahead (LEANS or PREFERRED) 0.20, H and S ahead 0.20. L FAILS 0.10, STRAINED 0.20. E FAILS 0.10. H or S FAILS 0.05. NEEDS FAR STARTS for L 0.15. At least one word FRAGILE 0.85.

## 10. Order

These criteria alone; then the blind sample and its programs; then MFG1's final calibration and orbits, known answers; then the sealed columns are asked for, once; then the words. The programs for made-up samples read no sealed column; `mfg2_sample.py` stops if one is present.
