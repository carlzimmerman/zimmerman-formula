# CIG1 blind second program: departures and readings of the frozen page

Written 2026-12-23, before any CIGALE mass was on disk. Nothing here was chosen from a reading of Q1 or Q2; the only real tangential light read so far is in check (c).

## Departures

- **B1. Lone rule with CIGALE masses.** It can only take lenses away. Galaxies that become lone with the new masses have no stored sums, so they are not added.
- **B2. Check (e), planted 0.3 dex off.** Fails on one side. +0.3 dex is called OFF. -0.3 dex, with the real cross shear as noise, is read -0.239 +- 0.116 and called BETWEEN. s grows as a0 falls, so blue light cannot always tell 0.3 dex below; made-up skies call it OFF almost never (`b_forecast.out`). Without noise both sides are OFF, but that says little.
- **B3. Check (e), masses at random.** The page gives no size. Line used, set before the run: a0 moves by more than 0.01 dex or chi-square rises by more than 1. It passes on a0 only (0.03 to 0.04 dex within a colour); the shape chi-square does not react. So the shape test cannot see wrong masses.
- **B4. Check (c), by class.** My first run also had a line of my own, not the page's: every class within 1 error of WFI7 / WFI21. One set missed it (heavy red on KiDS, canonical, 3.4 against 3.8, 1.10 errors). Cause found: WFI7 weighs rings by the simulated halos' shape. With that weighing my model gives 3.91 against 3.8, and all 24 numbers agree to about 0.1. The line was then taken out of the pass or fail; the numbers stay printed. The page's own test, joined, passed before and after.
- **B5. Stand-in run.** Its light is made up too (model on the stand-in masses, on the real cross shear). Real light on masses close to the old ones would have shown the old masses' answer.

## Where the page reads two ways, and what this program does

1. **Q 1.4 and hot gas (matters).** The gas formula takes the star mass. Here: the mass after the 1.4. With the mass as catalogued, red a0 comes out about 0.10 dex higher, as large as s_D. Printed as a row that is not counted.
2. **CHI2 below the median:** the median of each colour's matched lenses, both skies together.
3. **TARGETID twice:** cuts first, then the smaller CHI2. The number that the other order would lose is printed.
4. **Jackknife on two skies:** 20 patches in each, variances added. Bootstrap 400, each sky on its own. In every redraw the model is worked out again with that redraw's lenses.
5. **"Changes a word":** for Q1 each mark's word stands for itself, so each has its own FRAGILE. A row that does not fit (chance below 0.01) counts as a changed word.
6. **Q2 when a colour does not fit:** no word for Q2.
7. **Median offset for galaxies without a CIGALE mass:** from all galaxies of the group catalogue with their own DESI redshift and that colour label, not from the lenses alone.
8. **Star formation row:** log SFR less log M as catalogued; FLAG_SFRPDF must also lie within 1/5 to 5.
9. **DECADE's bins 1 and 2 left out:** KiDS stays in.
10. **Extra sources round DECADE's lenses** are taken out with factors from all stored lenses, not from the matched ones only.
11. **Check (c), "within their errors":** within 2 of my errors on the joined number.

## Not independent of the earlier lanes

Lens lists, patches, random-point sums, the published response and shear bias, and the calibration factors are taken as stored. Source pairs were counted again for 3,000 DECADE lenses, not for KiDS and not round random points.

CIG1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
