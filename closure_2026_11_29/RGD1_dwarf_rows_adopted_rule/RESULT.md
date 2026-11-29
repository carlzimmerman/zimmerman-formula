# RGD1 RESULT: scorecard rows 35, 36 and 37 under the adopted rule 6. LABELS UNCHANGED on every row and footing

Criteria 347f021a1c (local id), committed alone before any script or number; inventory b5850f9034 before it. No
amendment. TEST lane, not blind. It adopts nothing, relabels nothing and changes no scorecard word. Footings canonical
(a0 = 9.3603e-11) / alt (1.1312e-10), never pooled. Kappa = 1/2 and 5.41 are FITTED. Cold dark energy is a gravitating
field component, never a particle. Nothing here says the data favour the framework or the standard model.

## The words

| row | canonical | alt |
|---|---|---|
| 35, MW ultra-faints and bright M31 dwarfs | LABELS UNCHANGED | LABELS UNCHANGED |
| 36, DF2, DF4, NGC 147, IC 1613 | LABELS UNCHANGED | LABELS UNCHANGED |
| 37, Coma UDGs and MW classical dwarfs | LABELS UNCHANGED | LABELS UNCHANGED |

No bracket (host M_b -0.2 / +0.2 dex, dwarf M_b -0.2 / +0.2 dex) changes a word, so no FRAGILE flag. The priors were
LABELS UNCHANGED at 0.85 (row 35) and 0.95 (rows 36, 37) on each footing.

RB2's labels before and after, both footings: MW ultra-faint B FAILS HIGH; bright M31 B FAILS HIGH; Coma UDGs
B CONSISTENT; MW classical B CONSISTENT. LOW rows TIDES CANNOT REACH: NGC 147, IC 1613, DF2, DF4 (both) and Cassiopeia III
(alt); Crater II TIDES CAN REACH. Lane label B FAILS ON THE HOSTED ROWS. No class label, annotation, LOW flag or reach
word changes anywhere, including outside rows 35 to 37, in the graded run, the brackets, or the reported runs (part a
only, part b only, and C6 with XJ1's cap). So the fails stay fails: the ultra-faints and the bright M31 dwarfs still sit
above B, and DF2, DF4, NGC 147 and IC 1613 still sit below it with tides unable to reach.

## Why nothing moves

- **Part (a), the host's mass.** Rule 6 changes the host's mass only beyond the host's R_3 (123.9 / 116.2 kpc MW, 149.4 /
  140.1 M31, 113.9 / 113.8 NGC 1052 at RB2's 1e11 Msun). Satellites that far out have r_J far outside r_1/2, and the
  Wolf estimator reads the field at r_1/2 only, so the residual does not change. The pericentres (strong edge) lie
  inside R_3. With part (a) alone the largest move of any system's primary residual is 0.0004 dex (Antlia II).
- **Part (b), the dwarf's own halo beyond its own R_3.** It acts on the systems whose r_1/2 lies beyond their own R_3:
  Antlia II (r_1/2 / R_3 = 1.259) and Andromeda XIX (1.037), and weakly Crater II (0.897) through the Plummer law. At
  these masses the law's cold mass at R_3 is close to or above XJ1's turnaround share X (59.5 M_b), so t is near 0 and
  little cold mass is added beyond R_3. The prediction falls and the residual rises. Antlia II rises by +0.139 / +0.140
  dex, but it is an individual row in none of the three. Andromeda XIX rises by +0.008 / +0.024 inside the bright M31
  class (25 systems), and moves that class median by +0.0002 / +0.0028.

## Graded statistics: largest change (graded run and all four brackets) beside the statistic's own uncertainty

| statistic | canonical: RB2 -> RGD1, largest change / uncertainty | alt: RB2 -> RGD1, largest change / uncertainty |
|---|---|---|
| MW ultra-faint C2 median | +0.6339 -> +0.6339, 0.00015 / 0.110 | +0.5924 -> +0.5924, 0.00000 / 0.110 |
| bright M31 C2 median | +0.2728 -> +0.2731, 0.0049 / 0.099 (interval [+0.085, +0.474]) | +0.2313 -> +0.2341, 0.0075 / 0.098 (interval [+0.046, +0.431]) |
| MW classical C2 median | +0.2811 -> +0.2811, 0 / 0.150 | +0.2414 -> +0.2414, 0 / 0.150 |
| Coma UDGs main posterior | +0.3258 -> +0.3258, 0.0005 / 0.202 | +0.2834 -> +0.2837, 0.0005 / 0.201 |
| NGC 147, IC 1613 strong-edge residual | -0.5596, -0.5367 unchanged | -0.5904, -0.5773 unchanged |
| Cassiopeia III (alt) | not LOW | -0.2296 unchanged |
| DF2, DF4 E_B (dex) | -0.7426, -0.9429 unchanged, beside e 0.235, 0.345 | -0.7809, -0.9809 unchanged |
| Crater II strong edge (indiv) | +1.0246, 0.0018 / 0.266 | +0.8720, 0.0012 / 0.275 |

"Uncertainty" is the 95 % width / 3.92 for the class medians, the posterior sd for Coma, s_strong or e for the LOW
rows. The largest move in any graded statistic is 0.0075 dex (bright M31 on alt, at dwarf M_b -0.2 dex), less than a
tenth of its uncertainty. Bright M31's lower 95 % bound on alt stays at +0.046 to +0.048, so the fail stands.

Systems that move most (primary residual, graded run): Antlia II +0.139 / +0.140, Andromeda XIX +0.008 / +0.024,
Crater II +0.003 / +0.003; every other system moves by under 1e-4 dex. At dwarf M_b -0.2 dex (bracket DM): Antlia II
+0.23, Andromeda XIX +0.07 / +0.09, Crater II +0.04. DF4's r_J / r_1/2 falls from 8.67 to 7.76 / 7.83 (part a alone
8.43 / 8.59; part b alone 7.93 / 7.89, since DF4's r_J lies beyond its own R_3 of 12.9 kpc). It is still far outside
r_1/2, so E_B does not change. B would now need NGC 1052 to be 94 / 103 times its adopted-layout mass inside 165 kpc
(RB2: 99 / 105).

## Checks

- **KA0 (reproduction): PASS.** With both changes off, the copied code reproduces rb2.json exactly: 5,375 numbers
  (largest difference 0) and 1,623 words and flags, including every per-system residual, the class statistics, Coma's
  posteriors and knob widths, DF2 / DF4 and all labels. RB2's own KA1 to KA6 pass in every run.
- **RKA1 (layout): PASS.** MW at log M_b 10.825: R_3 99.48 / 99.43 kpc, R_fold 185.81 / 185.78. Mass ratios at 150 / 200
  / 273 kpc match RSC1's targets to 0.0053.
- **RKA2 (junction): PASS.** At log M_b 7: continuity at R_3 1e-10; the turnaround mass equals X exactly; with R_3
  taken to infinity the result equals RB2's gB exactly.
- **Wrong twin (R_fold in place of R_3, run MUTATE): caught.** RKA1 fails (R_3 185.8 kpc, ratio deviation 0.036), and
  `rgd1_MUTATE.out` prints no word.
- **SI hand checks (independent arithmetic):**
  - V_c^4 / (G a0) gives 1.2876e11 / 1.0655e11 Msun for the MW and 2.2521e11 / 1.8635e11 for M31, equal to the layouts'.
  - Leo I's Jacobi radius by a separate bisection in SI gives r_J / r_1/2 = 45.523, against RB2's 45.52.
  - Q at Leo I (262 kpc), recomputed from the junction formula with my own NFW mass function, gives 1.0613 / 0.9708,
    equal to the run's. The host mass there is V_c^2 d Q / G = 2.586e12 / 2.365e12 Msun.
  - sqrt(G M_b / a0) in SI matches XJ1's r_M to 2e-5.
  - Antlia II by hand: R_3 is about 2.5 kpc and the law's cold mass there is about 56 M_b, close to X = 59.5, so t is
    small. Its cold mass at r_1/2 drops from about 71 to about 57 M_b, about -0.1 dex in g, consistent with +0.14.

## The lead's numbers (RSC1), checked

- **Confirmed:** host R_3 124 / 116 (MW) and 149 / 140 (M31); host mass change up to 0.052 / 0.053 dex on row 35 and
  0.033 / 0.013 on row 37; own r_1/2 / R_3 of 1.26, 1.04, 0.90 and 0.82 for Antlia II, Andromeda XIX, Crater II and
  Bootes III.
- **Corrected, on row 36:**
  - RB2 does carry NGC 1052's mass (`MH_1052 = 1e11` in rb2.py and its RESULT.md); only rb2.json lacks it. At that mass
    DF4's host mass changes by +0.025 / +0.009 dex.
  - The 0.032 / 0.056 the brief quotes is the maximum over the scan of log M_b 10.5 to 11.6. I reproduce it, and DF4 reads
    TIDES CANNOT REACH at every scanned mass.
- Antlia II and Crater II are individual rows of RB2, not members of rows 35 to 37.

## POST HOC and limits

- **POST HOC, disclosed:** RKA1's code first also required `surf_kpc`'s R_3 to equal `profile_E`'s R_set to 1e-6. That
  condition is not in the criteria. It failed at 7.3e-6 in the first OFF run, and I removed it before any graded run;
  the deviation is printed.
- **Part (b) rests on an extrapolated R_3.** Below log M_b 6.5, R_3 is XJ1's M_b^(1/3) extrapolation, and Antlia II
  (6.13), Andromeda XIX (6.25) and Crater II (5.51) are all below it. The ±0.2 dex dwarf bracket moves them but changes
  no word.
- Central-value layouts are used per system.
- The screened reading takes part (a) only.
- The host keeps RB2's convention (flat V_c, the law's 1e11 Msun point) and takes only the rule-6 factor Q from XJ1's
  point-mass host layout.
- Coma's host is unchanged: it is a cluster above v*, described by a measured model.
- **Reading C6 (XJ1's code with its cap at X M_b inside R_3; reported):** no word changes. MW ultra-faint moves +0.0009
  / +0.0032 and Tucana II +0.017 / +0.039. Whether the cap belongs to the adopted form is the lead's call.
- **Surprise:** in XJ1's layout the turnaround share is X = 59.49 / 59.50 times M_b, not 5.41. Q can fall below 1 beyond
  R_3 (alt at Leo I 0.971; NGC 1052 at log M_b below 10.8).
- RB2's limits all carry: spherical isotropic Plummer dwarfs, the Wolf estimator, an instantaneous tidal cut, and the
  hosts' conventions. Upsilon_V = 2.

## Files and compute

- `rgd1_rb2.py`: a copy of rb2.py (814021b340) with the switches. `rgd1_grade.py`. `run_all.sh`.
- `runs/rgd1_run_{OFF,ON,A_ONLY,B_ONLY,HM,HP,DM,DP,C6,MUTATE}.{json,out}`.
- `rgd1.out` / `rgd1.json` and `rgd1_MUTATE.out` / `.json`.
- Compute: ten runs, one process at a time at nice 19, 384 s wall in total (about 40 s each). Peak RSS 1.71 GB, most of it
  XJ1's prefix loading its lens catalogue.

Kappa = 1/2 FITTED. Rule 5 and rule 6 are rules, not solutions of the action. Not a derived closure.
