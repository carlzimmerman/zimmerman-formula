# GAP1 FROZEN CRITERIA: do systems between the fastest galaxies and the slowest groups follow the law?

2026-12-21, committed alone before the measuring script and before any shear of these lenses was read. TEST lane: adopts nothing, moves no scorecard or gate word. kappa = 1/2, 5.41 and L* FITTED.
Footings canonical (a0 9.3603e-11) / alt (1.1312e-10), never pooled. Cold dark energy, never a particle.

## Question
FLP1: rotation-curve galaxies follow the law up to about 240 to 260 / 250 to 270 km/s in law speed (G a0 M_b)^(1/4); the slowest X-ray group, 405 / 425 km/s, is a factor 2 too heavy for it.
Nothing was measured between. Where do systems leave the law, how sharply, and is speed what sorts them?

## Not blind
Seen before writing: star masses, colours and counts of the lenses (no shear); FLP1; the record's KiDS result that early types at log M* < 11 sit above the law at fixed pull while late types do not;
CFG40 (23 super spirals, +0.107 +- 0.075 dex above the law, the nine fastest +0.17) and CFG41 (15 massive HI spirals, -0.03 +- 0.07 after a selection correction). Published lensing halo masses of
heavy red centrals (Mandelbaum+16, a table in this repository) are large, so I expect the heaviest lenses to be off the law.

## Data (all on disk, nothing fetched)
- Lenses: DESI DR1 BGS catalogue, measured redshifts only (Z_ASSIGNED_FLAG 0), 0.05 < z < 0.45, matched within 1 arcsec to an unmasked KiDS DR4 bright-sample galaxy. **The catalogue's halo masses,
  satellite flags and probabilities come from a standard-model group finder and are not used.**
- Central, own rule: no DESI galaxy with a higher L_GAL within 1 Mpc on the sky and 1000 km/s.
- Star mass: **mid** = mean of the logs of the two estimates (KiDS LePhare MASS_MED + 0.15, the record's flux correction; DESI LOGMSTAR). The two differ by 0.1 to 0.4 dex at the heavy end, so
  each alone is a bracket, and mid x 1.7 (a Salpeter-like star mix) is a third.
- Shear: KiDS DR4.1 SOM-gold, the record's estimator (KSY1's loop: z_B > z_l + 0.2, same weights and conventions).
- Distances use a flat 0.3 / 0.7, H0 70 background, as the record's estimator does; a geometry, not a halo model.

## Measurement
Bins in mid log M*: 10.6, 10.9, 11.1, 11.3, 11.5, 11.7, 12.2 (canonical law speed on stars alone 149, 177, 199, 223, 250, 281, 374 km/s). Excess surface density in R = 60 to 100, 100 to 160 and
160 to 250 kpc, minus the same around 10 uniform random points per lens (same redshifts, inside the shear footprint), times the pair-count boost. Errors: jackknife over 40 patches.
Outer rings (250 to 1000 kpc) reported only.

**N = baryons needed over star mass**: the one factor by which every lens's star mass must be multiplied for the law alone (g^2 / (a0 + g) = g_N, point mass, unscaled halo, cut at 1 Mpc; bracket 3 Mpc)
to match the three rings. N is fitted on each footing. No cold share and no halo model enters.

**What the baryons can be:** in the 20 Lovisari groups, gas plus all stars inside R2500 is 2.0 to 4.7 times the central galaxy's stars (the lightest ten: 2.0 to 3.5). Line: **N_max = 4**. This gives every
lens as much gas and as many companions as a real group.

## Words
Per bin, with the 2-sigma range of N, widened by 10 % for the shear scale:
- **OFF THE LAW**: lower end above 4. **ON THE LAW**: upper end at or below 4 and range reaching 1 or more. **CANNOT TELL**: anything else. **BELOW THE LAW**: upper end below 1.
- [FRAGILE]: the word changes with either star mass alone, with mid x 1.7, or with the 3 Mpc cut.

**Part 1, the flip in speed:** FLIP SEEN if the lowest decided bin is ON and every decided bin above some mass is OFF, with no ON above an OFF; the speed range quoted runs from the top ON bin on its stars
alone to the bottom OFF bin at N = 4 (its largest allowed law speed). NO FLIP IN REACH if all decided bins are ON. OFF ALREADY AT THE BOTTOM if the lowest bin is OFF. Otherwise NO VERDICT.
**Shape:** SHARP if log N rises by at least 70 % of its total rise across one bin edge, GRADUAL if no edge carries 50 %, only where the total rise is at least 3 sigma.

**Part 2, is it speed?** At matched star mass (each pair of samples weighted to the same mid log M* histogram in 0.05 dex steps, bins 1 to 3 together and 4 to 6 together):
(a) red against blue, split at rest-frame u - r = 2.2 below 11.3 and at the lens median above; (b) alone (no DESI galaxy with L > 0.3 L_lens within 1 Mpc and 1000 km/s) against in company, lenses with apparent
r < 18.2 only so that such a companion would be in the catalogue. **NOT SPEED ALONE** if any of the four ratios of N differs from 1 by more than 3 sigma and by more than a factor 1.5;
**SPEED IS ENOUGH** if none does and all four 2-sigma ranges lie inside a factor 2; otherwise CANNOT TELL.

**Part 3, information:** the record's super spirals and HI spirals read as N on their own curves, and the switches on file placed beside the flip: 353 / 372 (gas cooling, median), 668.5 / 807.9 (rule 6),
792 / 957 (capacity limit).

## Known answers and twins
KA1: KSY1's stored per-lens sums return on 300 of its lenses (1e-9). KA2: the law's own shear planted at N = 1 on these lenses returns N = 1 within 5 %, and at N = 6 within 5 %. KA3: the projection matches the
closed deep-field form v^2 / (4 G R) within 2 % for a halo cut at 100 Mpc. KA4: cross shear consistent with zero (chi-square p > 0.001) in every bin. KA5: KSY1's isolated lenses at log M* 10.6 to 11 give a
finite N, printed beside the DESI bins (no line: the record's level is known).
Twin 1: planted N = 1 below and 12 above 11.3 must read FLIP SEEN and SHARP. Twin 2: planted N = 12 for red and 1 for blue must read NOT SPEED ALONE. A failed KA1 to KA4 or a twin that does not bite: NO VERDICT.

If Part 1 or Part 2 returns a decided word, a separate agent re-measures it without seeing these numbers.

## What it cannot say
A lens stack is a mean, so a mixture of flipped and unflipped systems looks gradual. The hot gas of these lenses is not measured here; N = 4 stands in for it.

## Expectation
Part 1: OFF at and above 11.5 (85 %), flip below 353 / 372 km/s (60 %), GRADUAL (65 %). Part 2: NOT SPEED ALONE (65 %), through colour.
