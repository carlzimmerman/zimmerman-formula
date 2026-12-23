# THQ1 departures and open choices

Main program `thq1.py`. Times are local, 2026-12-22. "Before" means before any joint count on measured speeds was read.

## Choices the rules leave open (all made before, 21:10)

1. **What is held fixed.** Listed masses, steps and x stay as they are. Every unknown acts on the forecast: the true star mass behind a listed one is listed + star scale + drift (from 10^10.5) + colour slope times (g - r - 0.5) + the error of one galaxy. So the measured three numbers do not depend on the unknowns, and no unknown can enter twice.
2. **Forecast that is taken off.** Each model's own forecast at the listed masses with the unknowns at their middle values, the same for measured and made-up speeds. What is compared is always "three numbers of measured speeds" against "three numbers of made-up speeds", so the slope and the spread that mass errors create are in the forecast.
3. **True masses behind listed ones.** Middle and width from the first and second slope of the log density of the sample in both masses, smoothed by 0.15 dex as in GSH1. The density comes from the wider sample (ordinary mass 10^8.5 to 10^12.5), else the edges at 10^9.5 and 10^11.5 would look like steep slopes. Selection by signal to noise is part of that density; it is not modelled apart.
4. **Distance errors of single galaxies** move star mass, gas mass and ring together. The listed error of FASHI's hydrogen mass is exactly its distance error; so the gas masses get only 0.05 dex of their own on top (GSH1 used both added in squares, 0.066 in all, without the link to star mass and ring).
5. **Molecular gas** pulls with the stars' disc. It does not count as star mass when a halo is picked from a sky.
6. **Star-mass error:** draws at 0.04, 0.06, ... 0.20, a smooth curve between them, read every 0.005.
7. **Unknowns:** the forecast is expanded to second order in each unknown (steps of one error; cross terms left out), from 48 draws with the same random numbers. The answer for the measured speeds is computed again from 96 new draws at the best place without any expansion and printed beside C.
8. **Slope inside a step:** GSH1's robust weights, with a slope in mass beside it.
9. **Errors of the three numbers:** 400 redraws of the discs. For the slope the redraws go through its linear response (checked against plain redraws: 0.0034 and 0.0034, 0.0049 and 0.0048). Errors of the 48 draws are added.
10. **Spread is two-sided,** as the rules say: a model that spreads less than the discs do is charged as well as one that spreads more. DSC2 charged only the second. A count with DSC2's one-sided charge is printed as information if the word is not CANNOT TELL.
11. **Limits:** chi-square with as many degrees of freedom as the mean C of the 40 made-up samples; the ratio of variances is printed. In control 1 the limits come from one set of 40 and are tried on another 40.
12. **Made-up samples:** star-mass error even between 0.04 and 0.20; molecular gas drawn again when below zero; errors for what is not modelled are put on the three numbers.
13. **What each question adds:** C of all three less C without that question. "Alone" is C of that question by itself.
14. **Control 4** is read with its sign: the part of G that the gas share brings in the sky's favour must fall below a quarter. After shuffling it may turn to the law's side. It is run on made-up speeds (Simba true) before the count and on the measured ones after it.
15. **t2** uses WALLABY's own lean and error in place of the frozen ones. **t4** fixes both values. **t11** changes nothing for the law. **t14, t15:** ALFALFA's colour is g - i over 1.35; its density comes from 10^9 to 10^11.5; both samples keep their own rule from width to speed and share all unknowns.
16. **Control 3, DSC2's measure:** level by steps and one-sided spread with DSC2's unknowns, errors, tilt error (2 deg) and no colour slope or molecular gas, but with this lane's draws and density.
17. In Simba and UniverseMachine the galaxy that lends its halo to a disc is kept while one unknown is moved; only its middle value moves.
18. **Which C counts (before, 21:21, after the controls):** the expanded one, because the limits come from it. On a made-up sample that a model fits badly the expansion was off by 7 in 88 (law fitted to Simba's discs), on a good fit by 0.3. If the C from new draws would give another word for the measured speeds, the milder word stands.
19. **t2 (before, 21:21):** GSH1's addendum is in (commit babff50660): WALLABY's lean -0.0153, error 0.0166 in its file (the larger of 0.015 from the fit and 0.017 from redrawn galaxies); the file's numbers are used.

## After the main count was read

20. **Order (21:33 to 22:02).** Forecasts and made-up samples of the rows were prepared before the main count was read, with the committed program; the rows' measured speeds were read after it. t11's forecasts for the law and all of t1's and t12's are those of the main count, because nothing in them changes. The program was not changed after the controls.
21. **thq1_after.py (21:36, after):** the spread left out, and the spread one-sided, each with its own limits from made-up samples, for the main count and for t1, t2, t14. Announced in point 10 before the count, written after it. Changes no word.
22. For less than four minutes four processes ran instead of three; one was stopped and run again later.
