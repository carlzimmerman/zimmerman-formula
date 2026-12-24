# CIG2 blind second program: departures and readings of the frozen page

Written 2026-12-24 from FROZEN_CRITERIA.md, AMENDMENT_A1.md, the data and CIG1's blind modules. `final` has not been run on the real light; the real tangential sums are thrown away on loading in `checks` and `final --planted`. Files: `c_weigh.py` (weighing, lines, law's light), `c_run.py` (modes), `c_checks.out`, `c_run_PLANTED.out`.

## Checks that failed, and stay failed

- **(a) fails for blue.** With 0.15 dex of noise on the mass the motions show, the stars come back at -0.0098 (canonical) and -0.0102 +- 0.0016 dex (alt; line 0.01). The joint a0, averaged over the same draws, is off by +0.014 and +0.015 (line 0.01). Holding A and a0 to the draws' mean is my stricter reading; A1 asks it of the stars only. log A passes (+0.0045, line 0.005), red passes everywhere, and without noise all are exact.
  - Cause, no bug: M g/(g + a0) is not a power law, so even noise shifts the mean log mass, about -0.005 dex; the gas taken off about doubles it.
  - The page does not say where the noise goes. **After** this failure I added a second way, noise on the star masses with the motions following exactly: all pass (-0.001 dex). It is printed beside and does not turn the word.
  - Size: the real scatter round the line is 0.13 (red) to 0.17 (blue) dex, part of it real spread of the stars. So the shift is at most about +0.005 in log A, small against s near 0.045 on planted light.
  - By section 8 this stops the reading. `final` therefore refuses, unless `--a-settled` is given; that is for a decision in a committed note, not mine.
- **(c) fails for blue:** 1.12 against 1.42 and 1.56 (51 galaxies). Red passes (2.05 against 2.08).
  - Likely cause: the redshift flag. With every flag in the group catalogue I get 1.48 for blue (73 galaxies) and 2.09 for red, as the page has it. The 12 blue galaxies with a flag above 0 (redshift not their own) give 5.3, the 10 with flag -1 give 1.34. The page weighs flag 0 only.
  - I have not read KND1 or RBC1, so this is not proven. If it holds, section 2's "1.4 to 1.6 for blue", and what was expected from it, do not hold for the galaxies this lane weighs.

## Changed after the first run of the checks (none after a look at real light)

1. **The JAM table's distances are not on H0 70:** its DA is 1.033 times larger (as for H0 67.7, matter 0.307). The page wants all masses on H0 70, matter 0.3, but also writes r = rhalf x DA. I put radius and mass on H0 70, each galaxy by its own ratio (median 0.968, -0.014 dex). Without this check (c) gives 2.11 (red) and 1.15 (blue), 0.012 dex higher.
2. Two bugs: the root for the joint a0 stopped one fine step early (0.003 dex); lenses without any source behind them gave an empty cell.

## Where the page reads two ways, and what this program does

1. **First row, Qual >= 1:** the first row per mangaid is taken, then Qual asked of it. Counts agree with the page (86, 393). The other order adds one red.
2. **Match:** the nearest flag-0 galaxy within 1.5 arcsec that also agrees in redshift. No galaxy is used twice.
3. **4 robust errors:** counted from the median of the residuals; the whole step is repeated in every bootstrap draw.
4. **(4), scale of the motions:** the weighed masses of the lenses are moved by +-0.03 dex, half the difference counts. Moving the motions' mass itself by 0.03 and weighing again would give 0.019 for 0.014 (blue) and 0.015 for 0.013 (red), on planted stars.
5. **(5), go-between:** old alone and new alone are compared with the main masses on all lenses, Wisconsin's on lenses that have one; the spread is the largest less the smallest of the three differences. For D both colours' parts are added in quadrature.
6. **Rows and (5):** A1.3 is taken as the main reading's error in log A, carried over as it is, for row 7 too.
7. **A in the redraws:** the law's light is worked out again with each redraw's lenses, as in CIG1. The error is that of log A.
8. **Order of the words:** as in the table. If one colour fails low and the other high, the word is FAILS LOW; the numbers show both.
9. **DOES NOT FIT** in one colour takes both words of that footing. In a row it counts as a changed word unless the row has NO POWER.
10. **NO POWER:** for Q1 if s of either colour is above 0.08, for Q2 if s_D is.
11. **Row 9, "half the cold gas inside r":** half of the galaxy's cold gas lies inside r (0.50 for 0.25). The other way (0.125) is printed beside, not counted.
12. **Row 11:** the gas in the lenses' light. With the gas inside r also from the weighed mass: beside, not counted.
13. **Row 6:** asked of the weighed galaxies. Asked of the lenses too: beside, not counted.
14. **Row 7:** mean of the two masses, not of their logs; the gas stays from the new mass.
15. **"New mass as catalogued"** for the gas: CIG1's new mass, on H0 70 like every other.
16. **Joint a0:** the a0 at which log A is zero, not the least-squares a0 of CIG1. Every error part is carried through to a0.
17. **Mean log(M_w / catalogue mass):** lenses count equally; error from weighing, go-between and scale; the scale drops out of red less blue.
18. **Check (c):** mean of the logs, galaxy by galaxy; blue must lie within 0.06 dex of both numbers.
19. **Check (d)** uses the real weighed masses, on light planted from them with the real cross shear as noise.

## Not independent

Lenses, sums, patches, calibration, redraws, the match of the new masses and the light of a point mass are CIG1's blind modules, imported unchanged. A for made-up light was worked out a second time lens by lens without tables: the same to 1e-7. I have seen CIG1's own results (its .out files).

CIG2; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
