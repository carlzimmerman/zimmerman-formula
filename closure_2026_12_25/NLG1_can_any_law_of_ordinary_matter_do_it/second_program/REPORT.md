# NLG1, second program (written from the page and its addendum alone)

Information only. I did not open any file of the first writer. One repo-wide text search for tables of doubles ran with that folder's lines filtered out; nothing from it was shown.

## The words
- **Class 1 ("more pull is never slower": Newton, MOND of every kind): RULED OUT.** T = 102, chance 0 in 1,000 (0 in 10,000), and below 1 in 100 in every row the page asks for. By the letter it is not fragile. **I would not quote it without the first criticism below:** one of the four checks passes only because of one cluster and one choice.
- **Class 2 ("no steeper than Newton"): the reading is HOLDS (chance 0.085, above 1 in 20), which addendum 1 turns into CANNOT TELL**, since planted breaches are not caught in class 2.

## T, and how many of 1,000 made-up sets reach it
| row | class 1, full room | class 1, half room | class 2, full | class 2, half |
|---|---|---|---|---|
| all bodies (43 dwarfs, 131 clusters) | 102.2, 0 | 158.4, 0 | 6.4, 85 | 12.8, 4 |
| any one body out, the worst case (Pal 14 each time) | 81.9, 0 | 132.9, 0 | 1.1, 636 | 4.4, 300 |
| three dearest dwarfs out | 66.8, 0 | 116.1, 0 | 3.3, 228 | 8.2, 39 |
| dwarfs brighter than M_V -7 only (12) | 10.5, **3** (52 of 10,000) | 25.8, 0 | 0.0, 1000 | 0.0, 1000 |
| room in mass a factor 3 (half room: root 3) | 68.0, 0 | 134.4, 0 | 3.0, 255 | 10.0, 22 |
| no clusters inside 30 kpc (9 left) | 91.3, 0 | 136.4, 0 | 5.4, 82 | 10.2, 10 |
| nine dwarfs corrected for doubles | 97.8, 0 | 149.6, 0 | 6.4, 87 | 12.5, 5 |

Three dearest dwarfs: class 1 Ursa Major II, Ursa Major I, Eridanus IV; class 2 Ursa Major I, Carina III, Canes Venatici II. Single-body rows were done for every body that carries chi-square (67, 103, 19, 52 bodies). No other body can change T, because with room above zero no body can be held from both sides at once.

**Raise in every dwarf's ordinary mass for the chance to reach 1 in 20**

| | full room | half room | no room |
|---|---|---|---|
| class 1 | x 95 (mass-to-light 190) | x 124 | never, up to x 1,000 (best chance 0.036, near x 500) |
| class 2 | none needed | x 62 | x 129 |

In class 2 the chance first falls when the mass is raised (0.001 at x 6 to x 10, full room), then climbs.

**Ten dearest dwarf-cluster pairs** (class 1, full room; price = chi-square of that pair alone; speed ratio against the most allowed): Ursa Major I / Pal 4 28.8 (8.1 against 1.7); Ursa Major II / Pal 14 28.4 (8.9, 1.7); Ursa Major I / Pal 14 26.6 (10.1, 2.1); Eridanus IV / Pal 14 25.8 (8.6, 1.8); Ursa Major II / Pal 4 23.7 (7.2, 1.7); Eridanus IV / Pal 4 23.0 (6.9, 1.7); Ursa Major II / Pyxis 22.2 (5.8, 1.7); Horologium I / Pal 14 16.0 (6.9, 1.8); Ursa Major II / Ter 7 14.0 (7.4, 2.6); Horologium I / Pal 4 13.9 (5.6, 1.7). Class 2: eight of the ten are with Pal 14 or Pal 4, the other two with Pal 13; the dearest is Ursa Major I / Pal 14, 4.8.

**Out of balance:** taking the dearest dwarf out again and again, 18 of 43 must go before class 1 is no longer below 1 in 1,000, and 21 before it is above 1 in 20. Such a dwarf would fly apart in r / S = 4 to 53 million years, middle value 16.

## Checks before the reading
- **Solver:** dual coordinate ascent (Hildreth / Dykstra on half-spaces), rules added as they break. Against scipy's L-BFGS-B on the whole dual, T agrees to 1e-5 in all four readings; worst broken rule 2e-6, worst duality gap 4e-5 over all sets.
- **True laws, 60 skies per class and room.** My formula: S^2 = G M / (8 r) x nu((g_in + g_out)/a0), with g_in = G(M/2)/(4r/3)^2, g_out the Newtonian pull behind a flat 200 km/s curve, three functions x three a0, and Newton; scatter 0.15 dex in mass and 0.05 in size. **Full room: 0 of 120 below 1 in 1,000, 0 of 120 below 1 in 100.** **Half room, class 1: 2 of 60 below 1 in 1,000 (both Newton); class 2: 0 of 60.** So by the addendum's rule the class 1 half room does not count here.
- **Planted breaches, full room, below 1 in 1,000:** dwarfs tripled: class 1 4 of 60, class 2 0 of 60. Clusters on Newton and dwarfs at twice MOND: class 1 45 of 60, class 2 3 of 60.

## Choices where the page is silent
Sun's M_V 4.83. Errors in ln: ln(S/(S - low)) for dwarfs, ln((S + up)/S) for clusters; with plain em/S T is 97.4. A cluster's error is carried through the weighted mean of squares. Crater II and Pegasus IV have only a limit on ellipticity and are taken as round. Names matched by hand: Sgr 2 = Sagittarius II; double names (NGC 104 = 47 Tuc and so on) by their first part; **no cluster with 15 or more stars is left unmatched.** Doubles: Arroyo-Polonio and others 2026, share of doubles free, nine dwarfs. Chance = sets with T at least as large. "Cost most" = fall in T when a dwarf is taken out; ranking by chi-square carried gives the same three.

## Criticism
1. **The bright-dwarf check hangs on NGC 2419, and the page's claim that the clusters' spreads lean high is false for it.** Two thirds of its measured stars lie outside its half-light radius, so the star-weighted spread is 3.67; weighted by light it is 4.78 (the table's central value is 5.1). With light-weighted spreads the bright-dwarf row reads 0.052, and with NGC 2419 out 0.023: **both miss the page's 1 in 100, so the word would be RULED OUT, FRAGILE.** Over all 131 clusters the middle ratio of the two spreads is 1.00, so the main row does not care (T = 94, 0 in 10,000).
2. **The weight sits on faint clusters with 15 to 50 stars** (Pal 14, Pal 4, Pyxis, Ter 7). With Pal 14, Pal 4 and Pyxis out T is still 49 (0 in 10,000), and with 30 stars or more it is 42 (0 in 1,000). With 50 stars or more it is 17 (chance 0.0014), with 100 or more 7.7 (0.007). Taking the largest of four spreads, 30 stars or more, and no body with tidal wounds: 0.003.
3. **The made-up sets are not the hardest case.** They are drawn from the best S, where few rules are tight. I also drew them with every dwarf at the ceiling the clusters allow, harsher than any real law. The main row stays at 0 in 10,000; the bright row becomes 0.022, the 50-star row 0.13. A bound that needs no made-up sets: the dearest pair stands 5.4 errors past its limit; times all 11,266 pairs the chance is at most 0.0005. That supports the main row if the errors are Gaussian in ln.
4. **Does class 1 hold MOND?** Nearly. I averaged the full QUMOND field over Plummer bodies in the pull of a Milky Way with a real disc. Some pairs break the rule: by up to 0.024 in ln S for smooth functions, because a disc's pull falls faster than 1/R^2 for a while, and by up to 0.09 for a function with a sharp corner, whatever the Milky Way's shape. Either room covers this. With no room, class 1 does not strictly hold MOND, so its "never" should not be quoted. Not covered: dwarfs held by the LMC (with them and Sagittarius' clusters out T = 86, chance 0) and laws set by density with a steep slope.
5. **What could still fool the main row:** dwarfs with only an upper limit are left out, so the sample leans to fast ones; the doubles table covers nine dwarfs and none of the three dearest; membership in Ursa Major II, tides on it, and the same mass-to-light for all. None looks able to give a factor 95 in mass.
6. **Class 2 is Pal 14.** Without that one cluster T falls to 1.1. The reading says nothing either way.

The stress rows in 1 to 3 (`twin_step7.out`) were chosen while the reading was coming in, not before. They carry no word.
