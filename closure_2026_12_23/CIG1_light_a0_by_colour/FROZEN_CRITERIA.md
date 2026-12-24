# CIG1 FROZEN CRITERIA: with a second set of star masses, do blue and red lone galaxies bend light with one and the same a0, and which?

2026-12-23. Committed alone, before any CIGALE star mass was matched to these galaxies. TEST lane. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings canonical (a0 9.3603e-11) and alt (1.1312e-10 m/s^2) are graded separately, never pooled. "Cold" always means cold dark energy, never a particle.

## 1. Why
Far from a galaxy the law's bent light goes as the root of (ordinary mass x a0). So a0 from light is only as good as the star masses. NWT12R: moving DESI's star masses by 0.1 dex took our number on lone DESI lenses from 1.00 to 1.20. Between SPARC's a0 (1.2e-10) and canonical lie 0.108 dex of mass, between it and alt 0.026. Our lanes used one set of star masses (FastSpecFit, in DESI's group catalogue). DESI has a second set, made with CIGALE.

## 2. Not blind, and what is
- **Seen:** the light of these same lenses (WFI7, WFI21), and that on the old masses, without gas, the law asks for about 2.4 star masses for red and 1.0 for blue (canonical; 2.0 and 0.8 alt), carried by KiDS. RBC1 closed the red-blue question for speeds on the old masses; this lane does not reopen it, it changes the masses under the light.
- **Not seen:** any CIGALE mass of these lenses, or its offset from the old one on them. GH9 (CIGALE 0.19 dex below an SDSS table) and EUC12 used other galaxies.

## 3. Lenses and light, all on disk
- `_external_data/wfi21/store`: lens_new / sums_new / bins_new (DECADE, 47,345) and lens_kids / sums_kids (KiDS Legacy north, 27,766). Lone by WFI2's rule, old log star mass 10.6 to 11.7, z 0.05 to 0.30, red or blue by the catalogue's label. TARGETID by row number `k` in the group catalogue (copy ML).
- Rings 60 to 300 kpc (the first seven). Lone galaxies' rule hides light only beyond 300 kpc (WLS1), so nothing beyond is used for a word.
- Shear, source weights, calibration, random points and errors as WFI21 (jackknife 20 patches or bootstrap, the larger).

## 4. New masses
- DESI DR1 CIGALE catalogue v1.2, `IronPhysProp_v1.2.fits`, 7,322,716,800 bytes, sha256 8752fe4e...2cc9, matched by TARGETID. Kept: redshift the same within 0.001, LOGM finite and above 8, FLAG_MASSPDF within 1/5 to 5 (the catalogue's advice). If a TARGETID occurs twice: the row with the smaller CHI2.
- Put on H0 70, matter 0.3 from WMAP7 by twice the log ratio of luminosity distances. No other shift.
- **The old masses are used on the same matched lenses beside them.** Lenses are chosen by the old mass and weighed with the new one, so an upward scatter of the old mass that helped a galaxy into the sample does not enter the new prediction, but for errors the two sets share (same images, same redshift, same star mix).

## 5. Ordinary matter, recipe of Mistele et al. 2024 (2310.15248, eqs 11 to 13)
M = star mass, Msun. Blue: cold gas M x (11550 M^-0.46 + 0.07) / X, X = 0.75 - 38.2 (M / 1.5e24)^0.22. Red: hot gas M x 10^-5.414 M^0.47. All as a point. Main recipe: red star masses as catalogued (Q 1.0). Their red star masses times 1.4 (Q 1.4) are read beside it as a second, equally marked reading.

## 6. Measure
For a set of lenses, model light per ring = mean over the lenses, each with its own ordinary mass and its own source weight in that ring, of the excess surface density of g^2/(a0 + g) = g_N round a point, extra mass cut at 1 Mpc. Simulated surroundings are left out (1 per cent). **a0 is the one free number**, by least squares over the seven rings, weights from the cross shear, both skies together (each with its own weights), fitted in log a0. Shear calibration 3 per cent = 0.026 dex in a0, added to every error. **s = error of log a0 without the star-mass scale.** The scale is never hidden in it: every a0 is printed with "x 0.79 to 1.26 for +- 0.1 dex of star mass". The curve of McGaugh et al. 2016 (nu = 1/(1 - exp(-sqrt(g_N/a0)))) is read as a row.

## 7. Questions and words
**Q1, blue.** Against each mark: canonical 0.936, alt 1.131, SPARC 1.20 (e-10): **AGREES** within 2 s; **OFF** beyond 3 s; **BETWEEN** otherwise. If s > 0.12 dex: **CANNOT TELL** for all. If two marks agree, say so: the light does not choose.
**Q2, one a0 for both colours?** D = log a0(red) - log a0(blue), once for Q 1.0 and once for Q 1.4, error s_D without the calibration: **ONE a0 FOR BOTH** |D| <= 2 s_D and s_D <= 0.12; **RED NEEDS MORE** D > 3 s_D; **RED NEEDS LESS** D < -3 s_D; **CANNOT TELL** otherwise.
**Q3, what the masses do** (numbers, no word): shift of log a0 for blue and for red from old masses to CIGALE, same lenses; median and scatter of CIGALE minus old by colour and by class of old mass.
**Shape:** chi-square of the best a0 over the seven rings and two skies, per colour. Below p 0.01: the a0 of that colour is printed as DOES NOT FIT and gives no word.

**FRAGILE** if a counted row changes a word. Counted rows: KiDS alone; DECADE alone; DECADE's bins 1 and 2 left out; without the innermost ring; without 190 to 300 kpc; extra mass cut at 300 kpc; cut at 2 Mpc; no gas; McGaugh's curve; hot gas spread as 1/r^2 to 100 kpc; CHI2 below the median only; the lone rule run again with CIGALE masses (galaxies without one keep the old mass plus the median offset of their colour); old mass 10.6 to 11.0; 11.0 to 11.7. Reported, not counted: red and blue by CIGALE's own star formation (log SFR/M above or below -11). A row whose s (or s_D) is above 0.12 cannot make a word fragile; it is marked NO POWER.

## 8. Checks before the reading
(a) Planted light: the model with a0 1.131 on the old masses, put in ring by ring with each lens's weights, comes back within 0.01 dex. (b) Cross shear in place of the light: amplitude zero within 3 errors for each colour. (c) The old masses without gas give back WFI7 / WFI21's star masses for the law (blue near 1.0, red near 2.4 canonical, joined) within their errors. (d) At least 85 per cent of the lenses of each colour matched; if not, compare the light of matched and unmatched. (e) MUTATE: masses handed out at random among lenses must raise the shape chi-square or move a0; a0 planted 0.3 dex off must be called OFF. A failed (a), (b) or (c): NOT EVALUABLE until understood in the open.

## 9. Two programs
A second program is written blind from this page alone by another agent, with its own model, matching and fit; it recounts source pairs itself for 3,000 DECADE lenses to check the stored sums. Words are given only where both agree; otherwise both are printed.

## 10. What may be said
- **No win for the law in any outcome.** An ordinary halo matched to a galaxy's spin gives nearly the same light inside 300 kpc (LSP1), and beyond 300 kpc lone galaxies' light falls short of the law run on to 1 Mpc (WLS1). This lane asks whether one a0 can serve both colours, not whether halos can.
- An a0 from light holds only for the star masses it was made with. A choice between 0.936 and 1.20 needs that scale to better than 0.05 dex, which this lane does not deliver.
- RED NEEDS MORE counts against a law that sees only ordinary matter, unless red star masses or gas are too low by that factor.

**Expected, written now:** blue: two or more marks AGREE 0.55, CANNOT TELL 0.25; red against blue at Q 1.0 RED NEEDS MORE 0.55, CANNOT TELL 0.3; at Q 1.4 ONE a0 0.4, CANNOT TELL 0.35.

Termination line: CIG1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
