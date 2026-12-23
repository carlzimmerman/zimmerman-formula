# GWP1 departures and additions

2026-12-23. What differs from `FROZEN_CRITERIA.md` (cb38fd54eb) or was added to it. None changes a line, a rule or a word.

1. **"No limit" is 1e30 in the programs,** not 1e9 as section 6 has it. The known answers were run with 1e9 as frozen and give the stored runs back.
2. **Some runs were seen before the grid was complete.** The first cluster runs (rule A, E_c = 1) were read to time them. After that the order was changed: rule B with loss form L2 first, then the rest. The list of settings, the lines and the grade are as frozen; only the order moved.
3. **The cluster program was made about twice as fast** after the first seven runs (no search in the body's table, eighth power by squaring). A first fast version differed by rounding only and gave 1.8 per cent at one radius against a line of 0.1 per cent; it was changed until it repeats the first program to the last digit. Moving one starting radius by one part in 1e12 in the first program moves the mass at 100 kpc by up to 1 per cent and at 50 kpc by up to 40 per cent, so **single runs at 50 kpc are not trustworthy** and 100 kpc is good to about 1 per cent.
4. **Momentum under L2.** The loss rule keeps the momentum of a place if all matter there loses alike (Lean). With L2 neighbours can differ in whether the push still holds them; then it is kept only nearly.
5. **Galaxy radii** also include R/4 and R/2 (R is the let-go radius). More radii can only make "on the law" harder.
6. **3e11 Msun** (section 5) needs a scale radius, which HEQ4 does not give: 11 kpc, chosen by hand, the row's own trend continued.
7. **Added, no vote:** runs without a loss at history 0.4 for all 11 numbers.
8. **Added, no vote:** `gwp_stir.py`, a known answer for rule B's random speed. The program's own lines, cut out as they stand, read 300 km/s as 299.5, two streams at +-400 as 230.9 (wanted 230.9), and a smooth fall as 2.
9. **Resolution** is TCL2's D2: 24,000 + 8,000 shells and half steps. Section 2 did not name it.
10. **The control on the FRAGILE rows** is printed beside the settings. Without a push the clusters read CANNOT TELL at 50 kpc and with sideways motion 0.2, both by being too heavy, so on those two rows no setting can be asked to do better than that.
11. **Runs that cannot change a word are left out** (`gwp_decide.py`, written after about 80 cluster and 115 galaxy runs had been seen; the runs with a push of long histories take 7 to 9 minutes each). A setting counts only if galaxies HOLD and clusters are not SHUT, so its runs stop once three of twelve galaxies are off the law at one mass, or once the cluster word is certain. Lines, settings, histories and words are untouched. The price: for settings that galaxies refuse, the cluster columns are not always filled.
12. **A second shortening,** after 350 km/s with loss everywhere had galaxies HOLD and clusters CANNOT TELL on both footings: from then on only a setting that FITS clusters and HOLDS galaxies could change the word, so a setting also ended once it could not FIT. The program refuses to do this unless such a setting stands.
13. **A slip in that program,** found and mended before the grade: a word already certain (CANNOT TELL) was not recognised and more was run than needed. No score was touched.
14. **Known answer (a) holds for loss form L1 only.** With L2 the program is another rule even without a limit; section 6 did not say so (the blind reader's note).
15. **The blind program and the setting that carries the word.** The blind reader ran the stirred rule with L2, as asked. The word turned out to rest on 350 km/s with L1. This lane ran those rows with the blind program unchanged (24 cluster runs, 144 galaxies); its author did not.
16. **FRAGILE rows** were run for the two settings that carry the word and, for the galaxies of 1e9 Msun only, for the near miss (150 km/s, L2, tau 2).
17. **Section 5 was not asked,** since there is no window. `gwp_groups.py` was tested on the law alone, which gives FCP1's gap back, and never run on a setting.

Termination line: GWP1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled
