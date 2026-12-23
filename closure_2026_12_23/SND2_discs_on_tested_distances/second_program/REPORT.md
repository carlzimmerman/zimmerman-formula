**Not blind: before starting, the project notes and commit titles handed to the writer showed an earlier slope of these discs (all -0.088 +- 0.022, lone under 3 errors), and that a 2M++ stream map fits the supernovae. No forbidden file was opened, no git command was run.**

# SND2, second program: discs on distances that supernovae can test
**Answer.** The supernovae back the map: b = 0.89 +- 0.17. On the map's distances all discs together keep their slope: -0.078 +- 0.021 (canonical), 3.8 errors. The lone discs do not reach 3 errors: -0.068 +- 0.029. With line shape and size out it is -0.056 +- 0.021, also under 3. The errors leave out what the supernovae allow for distances wrong with place. With that counted, the slope of all discs is about -0.05 +- 0.03 and is no longer established.

**Map.** Local Group: 754 km/s towards l 272, b 31, 3 degrees from the target. **The speed is 14 km/s over the wanted 620 to 740, so this check narrowly failed.** Likely cause: the page's plain light weights leave out that bright galaxies crowd more. With that step added after the fact: 728 km/s, l 273, b 32. The main map was frozen first and not changed.

**Supernovae** (296, 88 cubes). b = 0.894 +- 0.172; with y beside it 0.879 +- 0.168, left on y -0.0149 +- 0.0120. With b held at 1, left on y -0.0133 +- 0.0122. With no map: -0.0263 +- 0.0136.

**Discs** (one / edge / cf4; 2,465 / 1,889 / 672 discs, lone 1,668 / 1,312 / 480)

| | joined | one | edge | cf4 |
|---|---|---|---|---|
| canonical, all | -0.078 +- 0.021 | -0.115 +- 0.040 | -0.047 +- 0.029 | -0.149 +- 0.066 |
| canonical, lone | -0.068 +- 0.029 | -0.129 +- 0.049 | -0.010 +- 0.041 | -0.123 +- 0.079 |
| canonical, shape and size out | -0.056 +- 0.021 | -0.060 +- 0.039 | -0.042 +- 0.025 | -0.123 +- 0.058 |
| alt, all | -0.077 +- 0.020 | -0.114 +- 0.038 | -0.046 +- 0.027 | -0.147 +- 0.062 |
| alt, lone | -0.064 +- 0.027 | -0.129 +- 0.048 | -0.011 +- 0.038 | -0.123 +- 0.079 |
| alt, shape and size out | -0.055 +- 0.020 | -0.059 +- 0.039 | -0.042 +- 0.024 | -0.122 +- 0.059 |

**Controls.** Made-up sky: slope 1.02 (1 wanted). Supernova shuffles 0; planted b = 1 comes back 0.98. Disc shuffles within 2.0 errors of 0 in all six cases; planted +-0.10 comes back 0.096. All passed.

**Rows** (canonical, all / lone; alt is alike, all in `s_6_discs.out`): W50 -0.085 / -0.066; without one -0.061 / -0.035; without edge -0.124 / -0.127; without cf4 -0.070 / -0.050; snr 15 up -0.077 / -0.045; beyond 60 Mpc -0.084 / -0.066; most crowded tenth out -0.070 / -0.064; plain cz_cmb/70 -0.077 / -0.061; listed D -0.113 / -0.107; own row, map shift times b, -0.083 / -0.065. Errors 0.02 to 0.04. Without one, and with the most crowded tenth out, all discs fall to 2.5 and 2.4 errors. The listed distances make the slope about half as large again.

**Attacks, after the fact** (canonical, all / lone)
1. **Strongest: distances wrong with place.** The slope moves by 2.0 for each unit of slope in log distance on y. The supernova leftover (-0.0133, itself only 1.1 errors) would bring it to -0.048 / -0.037. Its error adds 0.025. A leftover of -0.038 / -0.033 would remove the slope; the supernovae put that 2.0 / 1.6 errors away.
2. Star masses 0.1 dex too high for each unit of y would remove it (+0.005 / +0.018). Not tested here.
3. Crowding at the same place on the sky 25 Mpc nearer gives -0.033 / -0.039, farther +0.041 / +0.053. No errors were made for these; they are half the slope in size, so they warn.
4. Map shift times 0 to 2: -0.081 to -0.074. The strength of the map hardly matters.
5. The variant map: b = 0.98 +- 0.17; all -0.078 +- 0.022, lone -0.067 +- 0.028. Its own made-up sky gave 0.93, not 1.
6. Colour and light shape among the terms -0.078 / -0.064; pulled in at 1.5 spreads -0.064 / -0.059; any one cube out -0.086 to -0.072.
7. The effect sits in the most crowded fifth (-0.023 +- 0.007); the other four steps show no steady fall.
8. The sets agree only loosely: chi2 3.2 (all), 4.1 (lone) for 2.

**Choices left open by the page.** Grid: 160 cells of 2.5 Mpc/h, padded to 320. Groups: friends of friends, 350 km/s, overdensity 80, link at most 2 Mpc/h. Strength raised in 18 steps, 12 more rounds, last 5 averaged. Magnitudes corrected by 2.9 z. Deep part: M1 or M2 set and c12.5 at least 0.5. Lone test, terms in log D and distance steps all at cz_cmb/70. Mean count: a curve of second order within each sample. Star and gas masses were not moved for uneven numbers of discs. The spread of a mass step with under 20 discs is that of the whole set. Joined values use weights from redrawn errors, so they wobble by up to about 0.01 between runs.
Large files: `_external_data/snd2b/`. Information only.
